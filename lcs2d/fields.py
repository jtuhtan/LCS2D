"""Velocity-field container and analytic test fields.

A :class:`VelocityField` holds a steady 2D velocity field sampled on a
regular (uniformly spaced) grid; an :class:`UnsteadyField` holds a
time series of such frames, uniformly spaced in time, and is sampled
linearly in time between them.  All LCS computations in this package
sample the field with bilinear interpolation, so the grid must be
regular; scattered data is first resampled onto a grid (see
:func:`lcs2d.io.load_field` and :meth:`VelocityField.from_scattered`).

Conventions
-----------
* ``x`` has shape ``(nx,)`` and ``y`` has shape ``(ny,)``, both strictly
  increasing and uniformly spaced.
* ``u`` and ``v`` have shape ``(ny, nx)``: row index selects ``y``,
  column index selects ``x`` (the ``numpy.meshgrid`` default).
* Units are whatever your data uses (e.g. metres and metres/second);
  FTLE/FSLE then come out in 1/time of those units.
* ``NaN`` velocity samples are treated as no-flow cells (land, masked
  PIV vectors, obstacles): they are replaced by zero and counted in
  :attr:`VelocityField.n_masked`.
"""

from __future__ import annotations

from dataclasses import dataclass, field as dataclass_field

import numpy as np

__all__ = ["VelocityField", "UnsteadyField", "double_gyre",
           "unsteady_double_gyre", "coastal_bay"]


def _check_uniform(coord: np.ndarray, name: str) -> float:
    """Validate a strictly increasing, uniformly spaced 1D coordinate array."""
    if coord.ndim != 1 or coord.size < 2:
        raise ValueError(f"{name} must be a 1D array with at least 2 entries, "
                         f"got shape {coord.shape}")
    steps = np.diff(coord)
    if np.any(steps <= 0):
        raise ValueError(f"{name} must be strictly increasing")
    mean_step = float(steps.mean())
    if not np.allclose(steps, mean_step, rtol=1e-6, atol=0.0):
        raise ValueError(
            f"{name} must be uniformly spaced (bilinear sampling assumes a "
            f"regular grid); spacing varies between {steps.min():.6g} and "
            f"{steps.max():.6g}. Resample your data first, e.g. with "
            f"VelocityField.from_scattered().")
    return mean_step


@dataclass
class VelocityField:
    """A steady 2D velocity field on a regular grid.

    Parameters
    ----------
    x, y : ndarray
        Grid coordinates, shapes ``(nx,)`` and ``(ny,)``.
    u, v : ndarray
        Velocity components, shape ``(ny, nx)``.
    name : str
        Free-form label used in printouts and plot titles.
    """

    x: np.ndarray
    y: np.ndarray
    u: np.ndarray
    v: np.ndarray
    name: str = "velocity field"
    n_masked: int = dataclass_field(default=0, init=False)

    def __post_init__(self) -> None:
        self.x = np.ascontiguousarray(self.x, dtype=np.float64)
        self.y = np.ascontiguousarray(self.y, dtype=np.float64)
        self.u = np.ascontiguousarray(self.u, dtype=np.float64)
        self.v = np.ascontiguousarray(self.v, dtype=np.float64)
        self._dx = _check_uniform(self.x, "x")
        self._dy = _check_uniform(self.y, "y")
        expected = (self.y.size, self.x.size)
        if self.u.shape != expected or self.v.shape != expected:
            raise ValueError(
                f"u and v must have shape (ny, nx) = {expected}; "
                f"got u {self.u.shape}, v {self.v.shape}")
        bad = ~(np.isfinite(self.u) & np.isfinite(self.v))
        self.n_masked = int(bad.sum())
        if self.n_masked:
            self.u[bad] = 0.0
            self.v[bad] = 0.0

    is_steady = True

    # -- basic geometry -------------------------------------------------
    @property
    def dx(self) -> float:
        return self._dx

    @property
    def dy(self) -> float:
        return self._dy

    @property
    def extent(self) -> tuple[float, float, float, float]:
        """(xmin, xmax, ymin, ymax) of the grid."""
        return float(self.x[0]), float(self.x[-1]), float(self.y[0]), float(self.y[-1])

    @property
    def shape(self) -> tuple[int, int]:
        """(ny, nx)."""
        return self.u.shape

    def speed(self) -> np.ndarray:
        """Velocity magnitude, shape ``(ny, nx)``."""
        return np.hypot(self.u, self.v)

    def max_speed(self) -> float:
        return float(self.speed().max())

    def cfl_dt(self, safety: float = 0.5) -> float:
        """Suggest an advection time step from the CFL condition.

        Returns ``safety * min(dx, dy) / max_speed`` — the largest step
        for which a particle cannot skip over a grid cell.  ``safety``
        of 0.5 is a comfortable default; use smaller values for strongly
        curved flows.
        """
        if not safety > 0.0:
            raise ValueError(f"safety must be positive, got {safety}")
        vmax = self.max_speed()
        if vmax <= 0.0:
            raise ValueError("field has zero velocity everywhere; "
                             "cannot suggest a time step")
        return safety * min(self._dx, self._dy) / vmax

    # -- constructors ---------------------------------------------------
    @classmethod
    def from_scattered(cls,
                       x: np.ndarray,
                       y: np.ndarray,
                       u: np.ndarray,
                       v: np.ndarray,
                       grid_res: float | None = None,
                       name: str = "resampled field") -> "VelocityField":
        """Build a regular-grid field from scattered ``(x, y, u, v)`` samples.

        This replaces the ``TriScatteredInterp`` workflow of the legacy
        MATLAB code: a Delaunay-based linear interpolation is done ONCE
        onto a regular grid, and the fast bilinear sampler is used from
        then on.

        Parameters
        ----------
        x, y, u, v : ndarray
            1D arrays of equal length: sample positions and velocities.
        grid_res : float, optional
            Grid spacing.  Default: an automatic estimate that gives the
            grid about as many nodes as there are scattered samples,
            ``sqrt(bounding_box_area / n_samples)``.
        """
        from scipy.interpolate import griddata

        x = np.asarray(x, dtype=np.float64).ravel()
        y = np.asarray(y, dtype=np.float64).ravel()
        u = np.asarray(u, dtype=np.float64).ravel()
        v = np.asarray(v, dtype=np.float64).ravel()
        if not (x.size == y.size == u.size == v.size):
            raise ValueError("x, y, u, v must all have the same length")
        if x.size < 4:
            raise ValueError("need at least 4 scattered samples")

        ok = np.isfinite(x) & np.isfinite(y)
        x, y, u, v = x[ok], y[ok], u[ok], v[ok]
        if x.size < 4:
            raise ValueError("need at least 4 scattered samples with "
                             "finite coordinates")

        xmin, xmax = float(x.min()), float(x.max())
        ymin, ymax = float(y.min()), float(y.max())
        if not (xmax > xmin and ymax > ymin):
            raise ValueError(
                "scattered samples span no area (all x or all y equal); "
                "a 2D field needs points spread over a plane")
        if grid_res is None:
            area = (xmax - xmin) * (ymax - ymin)
            grid_res = float(np.sqrt(area / x.size))
        if not (np.isfinite(grid_res) and grid_res > 0.0):
            raise ValueError(f"grid_res must be positive, got {grid_res}")
        nx = max(2, int(round((xmax - xmin) / grid_res)) + 1)
        ny = max(2, int(round((ymax - ymin) / grid_res)) + 1)
        gx = np.linspace(xmin, xmax, nx)
        gy = np.linspace(ymin, ymax, ny)
        mx, my = np.meshgrid(gx, gy)

        pts = np.column_stack([x, y])
        gu = griddata(pts, u, (mx, my), method="linear")
        gv = griddata(pts, v, (mx, my), method="linear")
        # outside the convex hull of the samples -> no-flow (NaN -> 0 in
        # __post_init__, counted in n_masked)
        return cls(gx, gy, gu, gv, name=name)

    # -- persistence ----------------------------------------------------
    def save(self, path: str) -> None:
        """Save to a compressed ``.npz`` with keys ``x, y, u, v, name``."""
        np.savez_compressed(path, x=self.x, y=self.y, u=self.u, v=self.v,
                            name=np.array(self.name))

    @classmethod
    def load(cls, path: str) -> "VelocityField":
        """Load a field saved with :meth:`save` (keys ``x, y, u, v``)."""
        with np.load(path, allow_pickle=False) as data:
            for key in ("x", "y", "u", "v"):
                if key not in data:
                    raise KeyError(
                        f"{path!s} is missing array {key!r}; a field .npz "
                        f"needs x (nx,), y (ny,), u (ny,nx), v (ny,nx)")
            name = str(data["name"]) if "name" in data else "velocity field"
            return cls(data["x"], data["y"], data["u"], data["v"], name=name)

    def summary(self) -> str:
        """A short human-readable description of the field."""
        xmin, xmax, ymin, ymax = self.extent
        ny, nx = self.shape
        lines = [
            f"field   : {self.name}",
            f"grid    : {nx} x {ny} nodes, spacing dx={self.dx:.6g}, dy={self.dy:.6g}",
            f"domain  : x in [{xmin:.6g}, {xmax:.6g}], y in [{ymin:.6g}, {ymax:.6g}]",
            f"speed   : max {self.max_speed():.6g}, mean {self.speed().mean():.6g}",
        ]
        if self.n_masked:
            frac = self.n_masked / self.u.size
            lines.append(f"masked  : {self.n_masked} no-flow nodes "
                         f"({frac:.1%} of grid; NaN input treated as zero velocity)")
        return "\n".join(lines)


@dataclass
class UnsteadyField:
    """A time-dependent 2D velocity field: frames on a regular grid.

    Velocity is bilinear in space and linear in time between frames,
    the usual reading of PIV recordings and model output.

    Parameters
    ----------
    x, y : ndarray
        Grid coordinates, shapes ``(nx,)`` and ``(ny,)``.
    t : ndarray
        Frame times, shape ``(nt,)``, at least 2, strictly increasing
        and uniformly spaced.
    u, v : ndarray
        Velocity components, shape ``(nt, ny, nx)``.  ``NaN`` marks
        no-flow nodes and may differ from frame to frame (e.g. a shore
        that wets and dries).
    name : str
        Free-form label.
    time_bounds : {"raise", "hold"}
        What happens when an integration needs times outside
        ``[t[0], t[-1]]``: ``"raise"`` (default) refuses with an error,
        ``"hold"`` freezes the first or last frame there.
    """

    x: np.ndarray
    y: np.ndarray
    t: np.ndarray
    u: np.ndarray
    v: np.ndarray
    name: str = "unsteady field"
    time_bounds: str = "raise"
    n_masked: int = dataclass_field(default=0, init=False)

    is_steady = False

    def __post_init__(self) -> None:
        self.x = np.ascontiguousarray(self.x, dtype=np.float64)
        self.y = np.ascontiguousarray(self.y, dtype=np.float64)
        self.t = np.ascontiguousarray(self.t, dtype=np.float64)
        self.u = np.ascontiguousarray(self.u, dtype=np.float64)
        self.v = np.ascontiguousarray(self.v, dtype=np.float64)
        self._dx = _check_uniform(self.x, "x")
        self._dy = _check_uniform(self.y, "y")
        self._fdt = _check_uniform(self.t, "t")
        expected = (self.t.size, self.y.size, self.x.size)
        if self.u.shape != expected or self.v.shape != expected:
            raise ValueError(
                f"u and v must have shape (nt, ny, nx) = {expected}; "
                f"got u {self.u.shape}, v {self.v.shape}")
        if self.time_bounds not in ("raise", "hold"):
            raise ValueError(f"time_bounds must be 'raise' or 'hold', "
                             f"got {self.time_bounds!r}")
        bad = ~(np.isfinite(self.u) & np.isfinite(self.v))
        self.n_masked = int(bad.sum())
        if self.n_masked:
            self.u[bad] = 0.0
            self.v[bad] = 0.0

    # -- geometry and time ----------------------------------------------
    @property
    def dx(self) -> float:
        return self._dx

    @property
    def dy(self) -> float:
        return self._dy

    @property
    def frame_dt(self) -> float:
        """Time between frames."""
        return self._fdt

    @property
    def n_frames(self) -> int:
        return self.t.size

    @property
    def t_range(self) -> tuple[float, float]:
        return float(self.t[0]), float(self.t[-1])

    @property
    def extent(self) -> tuple[float, float, float, float]:
        """(xmin, xmax, ymin, ymax) of the grid."""
        return float(self.x[0]), float(self.x[-1]), float(self.y[0]), float(self.y[-1])

    @property
    def shape(self) -> tuple[int, int]:
        """(ny, nx) of one frame."""
        return self.u.shape[1:]

    def speed(self) -> np.ndarray:
        """Velocity magnitude, shape ``(nt, ny, nx)``."""
        return np.hypot(self.u, self.v)

    def max_speed(self) -> float:
        """Largest speed over all frames."""
        return float(self.speed().max())

    def cfl_dt(self, safety: float = 0.5) -> float:
        """``safety * min(dx, dy) / max_speed`` over all frames."""
        if not safety > 0.0:
            raise ValueError(f"safety must be positive, got {safety}")
        vmax = self.max_speed()
        if vmax <= 0.0:
            raise ValueError("field has zero velocity everywhere; "
                             "cannot suggest a time step")
        return safety * min(self._dx, self._dy) / vmax

    # -- views ----------------------------------------------------------
    def frame(self, k: int) -> VelocityField:
        """Frame ``k`` as a steady :class:`VelocityField`."""
        return VelocityField(self.x, self.y, self.u[k], self.v[k],
                             name=f"{self.name} @ t={self.t[k]:.6g}")

    def at(self, t: float) -> VelocityField:
        """The field at time ``t`` (linear between frames, held beyond
        the recording) as a steady :class:`VelocityField`."""
        ft = np.clip((float(t) - self.t[0]) / self._fdt, 0.0,
                     self.n_frames - 1.0)
        k = min(int(ft), self.n_frames - 2)
        a = ft - k
        u = (1.0 - a) * self.u[k] + a * self.u[k + 1]
        v = (1.0 - a) * self.v[k] + a * self.v[k + 1]
        return VelocityField(self.x, self.y, u, v,
                             name=f"{self.name} @ t={float(t):.6g}")

    def mean(self) -> VelocityField:
        """Time-mean field (what a steady analysis would use)."""
        return VelocityField(self.x, self.y, self.u.mean(axis=0),
                             self.v.mean(axis=0),
                             name=f"{self.name} (time mean)")

    # -- persistence ----------------------------------------------------
    def save(self, path: str) -> None:
        """Save to ``.npz`` with keys ``x, y, t, u, v, name``."""
        np.savez_compressed(path, x=self.x, y=self.y, t=self.t, u=self.u,
                            v=self.v, name=np.array(self.name))

    @classmethod
    def from_frames(cls, frames, t, name: str = "unsteady field",
                    time_bounds: str = "raise") -> "UnsteadyField":
        """Stack steady frames sharing one grid into an unsteady field."""
        frames = list(frames)
        if len(frames) < 2:
            raise ValueError("an unsteady field needs at least 2 frames")
        x, y = frames[0].x, frames[0].y
        for k, f in enumerate(frames[1:], start=1):
            if f.x.shape != x.shape or f.y.shape != y.shape \
                    or not (np.allclose(f.x, x) and np.allclose(f.y, y)):
                raise ValueError(f"frame {k} is on a different grid from "
                                 f"frame 0; resample all frames to one "
                                 f"grid (e.g. pass grid_res)")
        # masked nodes were zeroed in each frame; keep them as zero
        u = np.stack([f.u for f in frames])
        v = np.stack([f.v for f in frames])
        return cls(x, y, t, u, v, name=name, time_bounds=time_bounds)

    def summary(self) -> str:
        xmin, xmax, ymin, ymax = self.extent
        ny, nx = self.shape
        t0, t1 = self.t_range
        sp = self.speed()
        lines = [
            f"field   : {self.name}",
            f"grid    : {nx} x {ny} nodes, spacing dx={self.dx:.6g}, dy={self.dy:.6g}",
            f"domain  : x in [{xmin:.6g}, {xmax:.6g}], y in [{ymin:.6g}, {ymax:.6g}]",
            f"time    : {self.n_frames} frames, t in [{t0:.6g}, {t1:.6g}], "
            f"frame dt={self.frame_dt:.6g} (outside: {self.time_bounds})",
            f"speed   : max {sp.max():.6g}, mean {sp.mean():.6g}",
        ]
        if self.n_masked:
            frac = self.n_masked / self.u.size
            lines.append(f"masked  : {self.n_masked} no-flow node-frames "
                         f"({frac:.1%}; NaN input treated as zero velocity)")
        return "\n".join(lines)


def double_gyre(nx: int = 401,
                ny: int = 201,
                amplitude: float = 0.1) -> VelocityField:
    """The classic steady double-gyre test field on [0, 2] x [0, 1].

    Streamfunction ``psi = A sin(pi x) sin(pi y)`` gives two
    counter-rotating gyres separated by the line ``x = 1``.  The forward
    FTLE field has its ridge along that separatrix, which makes this the
    standard smoke test for LCS codes (and matches the legacy
    ``gyrefield.m``, which built the same field via a numerical gradient
    of psi; here the derivatives are analytic).

    u = -d(psi)/dy = -pi A sin(pi x) cos(pi y)
    v = +d(psi)/dx = +pi A cos(pi x) sin(pi y)
    """
    x = np.linspace(0.0, 2.0, nx)
    y = np.linspace(0.0, 1.0, ny)
    mx, my = np.meshgrid(x, y)
    u = -np.pi * amplitude * np.sin(np.pi * mx) * np.cos(np.pi * my)
    v = np.pi * amplitude * np.cos(np.pi * mx) * np.sin(np.pi * my)
    return VelocityField(x, y, u, v, name="double gyre")


def unsteady_double_gyre(nx: int = 201,
                         ny: int = 101,
                         amplitude: float = 0.1,
                         epsilon: float = 0.25,
                         omega: float = 2.0 * np.pi / 10.0,
                         t_end: float = 30.0,
                         frame_dt: float = 0.25) -> UnsteadyField:
    """The time-periodic double gyre of Shadden et al. (2005), as frames.

    ``psi = A sin(pi f(x, t)) sin(pi y)`` with
    ``f = eps sin(w t) x^2 + (1 - 2 eps sin(w t)) x``: the separatrix
    between the gyres oscillates about ``x = 1`` with period
    ``2 pi / w`` (10 by default) and amplitude ``eps``, and the FTLE
    shows the classic folded ridges that no steady field produces.
    Frames span ``[0, t_end]`` every ``frame_dt``; velocities are
    analytic at each frame.
    """
    if not (t_end > 0.0 and frame_dt > 0.0):
        raise ValueError("t_end and frame_dt must be positive")
    x = np.linspace(0.0, 2.0, nx)
    y = np.linspace(0.0, 1.0, ny)
    n_frames = int(round(t_end / frame_dt)) + 1
    t = frame_dt * np.arange(n_frames)
    mx, my = np.meshgrid(x, y)
    st = np.sin(omega * t)[:, None, None]
    a = epsilon * st
    b = 1.0 - 2.0 * epsilon * st
    f = a * mx ** 2 + b * mx
    dfdx = 2.0 * a * mx + b
    u = -np.pi * amplitude * np.sin(np.pi * f) * np.cos(np.pi * my)
    v = np.pi * amplitude * np.cos(np.pi * f) * np.sin(np.pi * my) * dfdx
    return UnsteadyField(x, y, t, u, v,
                         name=f"unsteady double gyre (eps={epsilon:g})")


def _coastline(x: np.ndarray) -> np.ndarray:
    """Shoreline height y_c(x) [km] of :func:`coastal_bay`: a straight
    coast at y = 1 km with a cape at x = 4 km, a bay centred on
    x = 9.2 km and a smaller point at x = 13.4 km."""
    def bump(x0, width):
        return np.exp(-((x - x0) / width) ** 2)
    return (1.0 + 2.6 * bump(4.0, 0.9) - 0.6 * bump(9.2, 1.9)
            + 1.2 * bump(13.4, 0.8))


def coastal_bay(res: float = 0.05,
                current: float = 0.36) -> VelocityField:
    """An idealized coastal residual circulation: a cape, a bay and
    three eddies, on x in [-16, 30] km, y in [0, 8] km.

    Units are kilometres and hours: ``u, v`` in km/h (0.36 km/h =
    0.1 m/s), so FTLE/FSLE come out in 1/h and integration times are in
    hours.  The sea lies north of the shoreline :func:`_coastline`; land
    is NaN (no flow).

    The flow is the steady (tidally averaged) residual circulation that
    tides leave behind around headlands and in bays: a weak eastward
    alongshore current plus

    * a pair of counter-rotating headland eddies, anticlockwise west and
      clockwise east of the cape (the tidal residual eddies of
      Zimmerman 1981, observed e.g. off Portland Bill by Pingree and
      Maddock 1977), and
    * an anticlockwise gyre over the bay.

    The eddies are Gaussian vorticity patches ``omega(x, y)``; the
    streamfunction solves ``laplace(psi) = omega`` with ``psi = 0`` on
    the coast, so the shoreline is an exact streamline (no flow through
    land), and with the uniform alongshore current on the open
    boundaries.  ``u = -d(psi)/dy, v = d(psi)/dx`` as in
    :func:`double_gyre`.  The forward and backward FTLE then show the
    separatrices that fence each eddy off from the coastal current.

    Parameters
    ----------
    res : float
        Grid spacing [km]; the default gives a 921 x 161 grid and solves
        in a few seconds.
    current : float
        Speed of the far-field alongshore current [km/h].
    """
    import scipy.sparse as sparse
    import scipy.sparse.linalg as sparse_linalg

    res = float(res)
    if not (np.isfinite(res) and 0.0 < res <= 0.5):
        raise ValueError(f"res must be in (0, 0.5] km, got {res}")
    x = np.linspace(-16.0, 30.0, int(round(46.0 / res)) + 1)
    y = np.linspace(0.0, 8.0, int(round(8.0 / res)) + 1)
    h = x[1] - x[0]
    if not np.isclose(y[1] - y[0], h, rtol=1e-6):
        raise ValueError(f"res must divide both 46 and 8 km, got {res}")
    mx, my = np.meshgrid(x, y)
    land = my < _coastline(mx)

    def eddy(x0, y0, radius, strength):
        return strength * np.exp(-((mx - x0) ** 2 + (my - y0) ** 2)
                                 / radius ** 2)
    # vorticity [1/h]; positive = anticlockwise
    omega = (eddy(2.4, 2.0, 0.9, 4.0)       # west of the cape
             + eddy(5.6, 2.0, 0.9, -2.5)    # lee of the cape
             + eddy(9.3, 1.5, 1.3, 2.5))    # bay gyre
    omega[land] = 0.0

    # Dirichlet values: 0 on land, uniform current on the outer edge
    # (u = -d(psi)/dy = current, eastward)
    fixed = land.copy()
    fixed[0, :] = fixed[-1, :] = fixed[:, 0] = fixed[:, -1] = True
    psi = np.where(land, 0.0, -current * np.maximum(my - 1.0, 0.0))

    # 5-point Laplacian on the free (sea) nodes
    free = ~fixed
    index = np.full(free.shape, -1)
    index[free] = np.arange(free.sum())
    jj, ii = np.nonzero(free)
    k = index[jj, ii]
    rhs = omega[jj, ii] * h * h
    rows, cols, vals = [k], [k], [np.full(k.size, -4.0)]
    for dj, di in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        nk = index[jj + dj, ii + di]
        inner = nk >= 0
        rows.append(k[inner])
        cols.append(nk[inner])
        vals.append(np.ones(inner.sum()))
        np.add.at(rhs, k[~inner], -psi[jj + dj, ii + di][~inner])
    lap = sparse.csc_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(k.size, k.size))
    psi[free] = sparse_linalg.spsolve(lap, rhs)

    dpsi_dy, dpsi_dx = np.gradient(psi, h, h)
    u, v = -dpsi_dy, dpsi_dx
    u[land] = np.nan
    v[land] = np.nan
    return VelocityField(x, y, u, v, name="coastal bay (km, km/h)")
