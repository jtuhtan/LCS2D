"""Single-trajectory LCS diagnostics and Lagrangian descriptors.

Two families of scalar fields that need only the path of each particle,
not the separation of neighbouring particles:

**Quasi-objective single-trajectory diagnostics** (Haller, Aksamit and
Encinas-Bartos 2021; Encinas-Bartos, Aksamit and Haller 2022).  For a
trajectory sampled at times ``t_0 < t_1 < ... < t_N`` with velocities
``v_i = dx/dt (t_i)``:

* trajectory stretching exponent ::

      TSE     = 1/(t_N - t_0) * ln( |v_N| / |v_0| )

* its averaged (unsigned) version, a measure of hyperbolicity strength ::

      TSE_bar = 1/(t_N - t_0) * sum_i | ln( |v_{i+1}| / |v_i| ) |

* trajectory rotation average, a measure of material rotation ::

      TRA_bar = 1/(t_N - t_0) * sum_i arccos( <v_i, v_{i+1}> / (|v_i| |v_{i+1}|) )

TSE_bar ridges highlight hyperbolic (stretching) structures; local
maxima of TRA_bar surrounded by closed contours mark eddy centres
(elliptic LCS).  Both approximate objective (observer-independent)
quantities in frames where Lagrangian time scales dominate Eulerian
ones and trajectory accelerations dominate the rotation induced by the
spatial mean vorticity.  Their attraction for laboratory and field
work is that they work on *sparse* tracks: drifters, tagged fish,
tracked PIV particles; no neighbouring trajectory and no velocity field
are needed (:func:`track_diagnostics`).

**Lagrangian descriptors** (Mancho et al. 2013; the ``ldds`` package of
Aguilar-Sanjuan et al. 2021).  The arclength descriptor ::

    M(x0) = integral |v(x(s))| ds

and the p-norm descriptor ::

    M_p(x0) = integral ( |u|^p + |v|^p ) ds ,   0 < p <= 1

are integrated over a forward and/or a backward window.  Abrupt
changes (singular lines) of M mark stable (forward window) and unstable
(backward window) manifolds; Badza, Mattner and Balasuriya (2023) found
the arclength descriptor among the methods most robust to velocity
uncertainty.

All field functions advect the same uniform seed grid used by
:func:`lcs2d.ftle_field` and sample the velocity at every integrator
step, so the sums above converge to their continuous-time integrals as
``dt`` shrinks.  Particles that leave the domain freeze (the package's
boundary rule); their seeds are flagged in ``extra["exited"]``.
"""

from __future__ import annotations

import numpy as np

from . import _kernels
from .advect import (_check_dt, _exited, _field_args, _plan_steps,
                     _sample_uv_numpy, _start_time, _step_numpy,
                     resolve_backend)
from .fields import VelocityField
from .ftle import seed_grid
from .result import LCSResult

__all__ = ["trajectory_diagnostics_field", "lagrangian_descriptor_field",
           "track_diagnostics"]


def _accumulate(field, cx, cy, t, dt, integrator, backend, p_norm, t0):
    """Advect seeds and accumulate the single-trajectory sums.

    Returns an (8, n) array: speed at start, speed at end,
    sum |dlog speed|, sum of turning angles, arclength, p-norm LD,
    final x, final y.
    """
    if integrator not in ("rk4", "euler"):
        raise ValueError(f"unknown integrator {integrator!r}; "
                         "expected 'rk4' or 'euler'")
    use_rk4 = integrator == "rk4"
    backend = resolve_backend(backend)
    n_steps, sdt = _plan_steps(t, dt, field)
    args = _field_args(field)
    if backend == "numba":
        return _kernels.traj_diag_kernel(*args, cx, cy, t0, sdt, n_steps,
                                         use_rk4, float(p_norm))
    adt = abs(sdt)
    out = np.zeros((8, cx.size))
    px, py = cx.copy(), cy.copy()
    ua, va = _sample_uv_numpy(*args, px, py, t0)
    sa = np.hypot(ua, va)
    la = np.abs(ua) ** p_norm + np.abs(va) ** p_norm
    out[0] = sa
    for s in range(n_steps):
        px, py = _step_numpy(*args, px, py, t0 + s * sdt, sdt, use_rk4)
        ub, vb = _sample_uv_numpy(*args, px, py, t0 + (s + 1) * sdt)
        sb = np.hypot(ub, vb)
        lb = np.abs(ub) ** p_norm + np.abs(vb) ** p_norm
        moving = (sa > 0.0) & (sb > 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            dlog = np.abs(np.log(sb / sa))
            cosang = np.clip((ua * ub + va * vb) / (sa * sb), -1.0, 1.0)
        out[2] += np.where(moving, dlog, 0.0)
        out[3] += np.where(moving, np.arccos(cosang), 0.0)
        out[4] += 0.5 * (sa + sb) * adt
        out[5] += 0.5 * (la + lb) * adt
        ua, va, sa, la = ub, vb, sb, lb
    out[1] = sa
    out[6] = px
    out[7] = py
    return out


def _seeds(field, res, margin):
    if res is None:
        res = max(field.dx, field.dy)
    sx, sy = seed_grid(field, res=res, margin=margin)
    mx, my = np.meshgrid(sx, sy)
    return (res, sx, sy, np.ascontiguousarray(mx.ravel()),
            np.ascontiguousarray(my.ravel()))


def trajectory_diagnostics_field(field: VelocityField,
                                 t: float,
                                 dt: float | None = None,
                                 res: float | None = None,
                                 margin: float = 0.0,
                                 integrator: str = "rk4",
                                 backend: str = "auto",
                                 t0: float | None = None) -> dict:
    """TSE, TSE_bar and TRA_bar over a uniform seed grid.

    Parameters
    ----------
    field : VelocityField
    t : float
        Integration time (negative: backward in time).
    dt : float, optional
        Time step, also the trajectory sampling interval; default
        ``field.cfl_dt()`` (half a grid cell per step).
    res, margin, integrator, backend, t0
        As in :func:`lcs2d.ftle_field`.

    Returns
    -------
    dict of LCSResult
        Keys ``"tse"`` (1/time, signed), ``"tse_bar"`` (1/time) and
        ``"tra_bar"`` (radians/time).  Each carries
        ``extra["exited"]``: True where the particle left the domain
        (its values then cover only the time it spent inside).
        Seeds with zero speed at the start or end (stagnation points,
        land) get NaN TSE.
    """
    t = float(t)
    res, sx, sy, cx, cy = _seeds(field, res, margin)
    dt = _check_dt(dt, field)
    t0 = _start_time(field, t0, t)
    acc = _accumulate(field, cx, cy, t, dt, integrator, backend, 1.0, t0)
    span = abs(t)
    with np.errstate(divide="ignore", invalid="ignore"):
        tse = np.log(acc[1] / acc[0]) / span
    tse[~((acc[0] > 0.0) & (acc[1] > 0.0))] = np.nan
    exited = _exited(field, acc[6], acc[7], dt, t, t0 + t)
    shape = (sy.size, sx.size)
    params = {"t": t, "dt": dt, "res": res, "margin": margin,
              "integrator": integrator,
              "direction": "forward" if t > 0 else "backward",
              "n_exited": int(exited.sum())}
    if not field.is_steady:
        params["t0"] = t0
    extra = {"exited": exited.reshape(shape)}
    out = {}
    for kind, vals in (("tse", tse), ("tse_bar", acc[2] / span),
                       ("tra_bar", acc[3] / span)):
        out[kind] = LCSResult(kind=kind, x=sx, y=sy,
                              values=vals.reshape(shape),
                              params=dict(params), extra=dict(extra))
    return out


def lagrangian_descriptor_field(field: VelocityField,
                                tau: float,
                                p: float | None = None,
                                direction: str = "both",
                                dt: float | None = None,
                                res: float | None = None,
                                margin: float = 0.0,
                                integrator: str = "rk4",
                                backend: str = "auto",
                                t0: float | None = None) -> LCSResult:
    """Lagrangian descriptor M over a uniform seed grid.

    Parameters
    ----------
    tau : float
        Length of each integration window (positive).
    p : float, optional
        ``None`` (default): the arclength descriptor, integral of
        ``|v|``.  A number in (0, 1]: the p-norm descriptor, integral of
        ``|u|^p + |v|^p``.
    direction : {"both", "forward", "backward"}
        ``"forward"`` integrates over ``[0, tau]`` (singular lines are
        stable manifolds), ``"backward"`` over ``[-tau, 0]`` (unstable
        manifolds), ``"both"`` adds the two (the usual choice, showing
        both families).
    t0 : float, optional
        Time the windows meet (unsteady fields).  Default: the start of
        the recording for "forward", its end for "backward", and its
        middle for "both".

    Returns
    -------
    LCSResult
        ``kind = "ld"``; ``extra["forward"]`` / ``extra["backward"]``
        hold the window parts when both were computed;
        ``extra["exited"]`` flags seeds whose particle left the domain
        in any window.
    """
    tau = float(tau)
    if not (np.isfinite(tau) and tau > 0.0):
        raise ValueError(f"tau must be positive, got {tau}")
    if p is not None:
        p = float(p)
        if not 0.0 < p <= 1.0:
            raise ValueError(f"p must be in (0, 1], got {p}")
    if direction not in ("both", "forward", "backward"):
        raise ValueError(f"unknown direction {direction!r}; expected "
                         "'both', 'forward' or 'backward'")
    res, sx, sy, cx, cy = _seeds(field, res, margin)
    dt = _check_dt(dt, field)
    if t0 is None and not field.is_steady:
        t_first, t_last = field.t_range
        t0 = {"forward": t_first, "backward": t_last,
              "both": 0.5 * (t_first + t_last)}[direction]
    row = 4 if p is None else 5
    signs = {"forward": (1.0,), "backward": (-1.0,),
             "both": (1.0, -1.0)}[direction]
    shape = (sy.size, sx.size)
    parts = {}
    exited = np.zeros(cx.size, dtype=bool)
    for sign in signs:
        start = _start_time(field, t0, sign * tau)
        acc = _accumulate(field, cx, cy, sign * tau, dt, integrator,
                          backend, 1.0 if p is None else p, start)
        parts["forward" if sign > 0 else "backward"] = acc[row]
        exited |= _exited(field, acc[6], acc[7], dt, sign,
                          start + sign * tau)
    total = sum(parts.values())
    extra = {"exited": exited.reshape(shape)}
    if len(parts) == 2:
        extra.update({k: v.reshape(shape) for k, v in parts.items()})
    params = {"tau": tau, "p": "arclength" if p is None else p,
              "direction": direction, "dt": dt, "res": res,
              "margin": margin, "integrator": integrator,
              "n_exited": int(exited.sum())}
    if not field.is_steady:
        params["t0"] = start
    return LCSResult(kind="ld", x=sx, y=sy, values=total.reshape(shape),
                     params=params, extra=extra)


def track_diagnostics(t, x, y, track_id=None, u=None, v=None) -> dict:
    """Single-trajectory diagnostics for observed tracks.

    For drifters, tagged animals, tracked PIV/PTV particles or any other
    sampled trajectories.  Velocities are taken from ``u, v`` when given,
    otherwise from second-order finite differences of the positions
    (``numpy.gradient`` with the actual, possibly uneven, time stamps).

    Parameters
    ----------
    t, x, y : array_like, shape (n_samples,)
        Long-format samples: time and position of every fix.
    track_id : array_like, optional
        Which track each sample belongs to; omit for a single track.
        Samples are sorted by time within each track.
    u, v : array_like, optional
        Measured velocities at the samples.

    Returns
    -------
    dict of ndarray, one entry per track (sorted by id)
        ``id``, ``n`` (samples), ``t0``, ``t1``, ``x0``, ``y0``, ``x1``,
        ``y1``, ``tse``, ``tse_bar``, ``tra_bar`` (as in the module
        docstring), ``arclength`` (sum of |v| dt, the M function) and
        ``mean_speed``.  Tracks with fewer than 3 samples, or with a
        zero speed at an end, get NaN where a value is undefined.
    """
    t = np.asarray(t, dtype=np.float64).ravel()
    x = np.asarray(x, dtype=np.float64).ravel()
    y = np.asarray(y, dtype=np.float64).ravel()
    if not (t.size == x.size == y.size):
        raise ValueError("t, x and y must have the same length")
    if (u is None) != (v is None):
        raise ValueError("give both u and v, or neither")
    if u is not None:
        u = np.asarray(u, dtype=np.float64).ravel()
        v = np.asarray(v, dtype=np.float64).ravel()
        if not (u.size == v.size == t.size):
            raise ValueError("u and v must match t in length")
    ids = np.zeros(t.size) if track_id is None else np.asarray(track_id)
    if ids.size != t.size:
        raise ValueError("track_id must match t in length")

    keys = ("n", "t0", "t1", "x0", "y0", "x1", "y1", "tse", "tse_bar",
            "tra_bar", "arclength", "mean_speed")
    uniq = np.unique(ids)
    out = {k: np.full(uniq.size, np.nan) for k in keys}
    out["id"] = uniq
    for k, tid in enumerate(uniq):
        sel = np.flatnonzero(ids == tid)
        sel = sel[np.argsort(t[sel], kind="stable")]
        ts, xs, ys = t[sel], x[sel], y[sel]
        out["n"][k] = ts.size
        out["t0"][k], out["t1"][k] = ts[0], ts[-1]
        out["x0"][k], out["y0"][k] = xs[0], ys[0]
        out["x1"][k], out["y1"][k] = xs[-1], ys[-1]
        if ts.size < 3 or np.any(np.diff(ts) <= 0.0):
            continue  # too short, or repeated time stamps
        if u is None:
            us = np.gradient(xs, ts, edge_order=2)
            vs = np.gradient(ys, ts, edge_order=2)
        else:
            us, vs = u[sel], v[sel]
        span = ts[-1] - ts[0]
        sp = np.hypot(us, vs)
        dts = np.diff(ts)
        out["arclength"][k] = np.sum(0.5 * (sp[1:] + sp[:-1]) * dts)
        out["mean_speed"][k] = out["arclength"][k] / span
        if sp[0] > 0.0 and sp[-1] > 0.0:
            out["tse"][k] = np.log(sp[-1] / sp[0]) / span
        a, b = sp[:-1], sp[1:]
        ok = (a > 0.0) & (b > 0.0)
        out["tse_bar"][k] = np.sum(np.abs(np.log(b[ok] / a[ok]))) / span
        cosang = (us[:-1] * us[1:] + vs[:-1] * vs[1:])[ok] / (a[ok] * b[ok])
        out["tra_bar"][k] = np.sum(np.arccos(np.clip(cosang, -1.0, 1.0))) \
            / span
    out["n"] = out["n"].astype(int)
    return out
