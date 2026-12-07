"""Loading velocity fields from common file formats.

Supported inputs (dispatch is by file extension):

``.npz``
    NumPy archive with arrays ``x (nx,)``, ``y (ny,)``, ``u (ny, nx)``,
    ``v (ny, nx)`` — the package's native format, written by
    :meth:`lcs2d.fields.VelocityField.save` and ``lcs2d gyre``.

``.csv`` / ``.txt`` / ``.dat`` / ``.xyz``
    Plain-text table whose first four columns are ``x  y  u  v`` (comma
    or whitespace separated; lines starting with ``#`` and a single
    header row are skipped; further columns are ignored).  If the
    points form a complete regular grid they are used directly;
    otherwise they are treated as scattered samples and linearly
    resampled onto a regular grid (``grid_res`` sets the spacing).
    ``NaN`` velocities mark no-flow cells, exactly as in a ``.npz``.

``.mat``
    MATLAB file containing the variables named in ``mat_vars``
    (default ``x, y, u, v``).  Grid-shaped (``meshgrid`` or ``ndgrid``
    style 2D ``x``/``y``), vector-axis (``x (nx)``, ``y (ny)``,
    ``u (ny, nx)``) and column-vector (scattered) layouts are all
    handled.  A name may select one column of a matrix with
    ``name:k`` (1-based, as in MATLAB), e.g.
    ``("seedXY:1", "seedXY:2", "seedUV:1", "seedUV:2")``.  Old
    ``TriScatteredInterp`` objects cannot be read — save the raw
    coordinate and velocity arrays instead.

**Unsteady fields** (time-resolved frames, returned as
:class:`lcs2d.fields.UnsteadyField`):

* a ``.npz`` with a ``t (nt,)`` array and ``u, v`` of shape
  ``(nt, ny, nx)`` (written by :meth:`UnsteadyField.save`);
* a ``.mat`` file with a fifth variable name for time, e.g.
  ``mat_vars=("x", "y", "u", "v", "t")``, and 3D ``u, v`` with time
  along any axis (MATLAB stacks are usually ``(ny, nx, nt)``);
* a folder of per-frame files (any of the formats above, one frame
  each, e.g. a PIVlab or DaVis text export) via :func:`load_frames`.
"""

from __future__ import annotations

import glob
import os
import re
import warnings

import numpy as np

from .fields import UnsteadyField, VelocityField

__all__ = ["load_field", "load_frames", "load_tracks"]

_TEXT_EXTS = (".csv", ".txt", ".dat", ".xyz")


def _table_to_field(x, y, u, v, grid_res, name) -> VelocityField:
    """Turn x,y,u,v sample columns into a field, gridding if needed."""
    x = np.asarray(x, dtype=np.float64).ravel()
    y = np.asarray(y, dtype=np.float64).ravel()
    u = np.asarray(u, dtype=np.float64).ravel()
    v = np.asarray(v, dtype=np.float64).ravel()
    if not (x.size == y.size == u.size == v.size):
        raise ValueError(f"x, y, u, v must all have the same number of "
                         f"samples; got {x.size}, {y.size}, {u.size}, "
                         f"{v.size}")

    ux = np.unique(x)
    uy = np.unique(y)
    if ux.size * uy.size == x.size:
        # complete regular grid: sort rows into (ny, nx) arrays.  The
        # count alone is not proof (a duplicated point can stand in for
        # a missing one), so check that every node appears exactly once.
        order = np.lexsort((x, y))
        gx = x[order].reshape(uy.size, ux.size)
        gy = y[order].reshape(uy.size, ux.size)
        if (gx == ux[None, :]).all() and (gy == uy[:, None]).all():
            gu = u[order].reshape(uy.size, ux.size)
            gv = v[order].reshape(uy.size, ux.size)
            try:
                return VelocityField(ux, uy, gu, gv, name=name)
            except ValueError:
                pass  # e.g. non-uniform spacing -> fall through to resampling
    return VelocityField.from_scattered(x, y, u, v, grid_res=grid_res,
                                        name=name)


def _load_text(path: str, grid_res, name) -> VelocityField:
    table = None
    try:
        table = np.genfromtxt(path, delimiter=",", comments="#", ndmin=2)
        if table.shape[1] < 4 or np.isnan(table[:, :4]).all():
            table = None  # not comma separated
    except ValueError:
        table = None
    if table is None:
        table = np.genfromtxt(path, comments="#", ndmin=2)
    if table.ndim != 2 or table.shape[1] < 4:
        raise ValueError(
            f"{path}: expected at least 4 columns (x, y, u, v); "
            f"got shape {table.shape}")
    table = table[:, :4]
    if table.shape[0] and np.isnan(table[0]).all():
        table = table[1:]  # header row failed to parse as numbers
    # rows without coordinates are unusable; NaN velocities are kept and
    # become no-flow cells, as documented
    bad = np.isnan(table[:, :2]).any(axis=1)
    if bad.any():
        warnings.warn(f"{path}: dropped {int(bad.sum())} rows with "
                      f"non-numeric x or y", stacklevel=3)
        table = table[~bad]
    return _table_to_field(table[:, 0], table[:, 1], table[:, 2],
                           table[:, 3], grid_res, name)


def _mat_var(data, path: str, spec: str) -> np.ndarray:
    """Fetch ``name`` or one column ``name:k`` (1-based) from a .mat dict."""
    key, _, col = spec.partition(":")
    arr = np.asarray(data[key], dtype=np.float64)
    if not col:
        return arr
    try:
        k = int(col)
    except ValueError:
        raise ValueError(f"{path}: bad column in {spec!r}; use name:k with "
                         f"a 1-based column number") from None
    if arr.ndim != 2 or not 1 <= k <= arr.shape[1]:
        raise ValueError(f"{path}: {spec!r} asks for column {k}, but "
                         f"{key!r} has shape {arr.shape}")
    return arr[:, k - 1]


def _load_npz(path: str, time_bounds: str):
    with np.load(path, allow_pickle=False) as data:
        unsteady = "t" in data and "u" in data and data["u"].ndim == 3
        if not unsteady:
            return VelocityField.load(path)
        for key in ("x", "y", "u", "v"):
            if key not in data:
                raise KeyError(f"{path!s} is missing array {key!r}")
        name = str(data["name"]) if "name" in data else "unsteady field"
        return UnsteadyField(data["x"], data["y"], data["t"], data["u"],
                             data["v"], name=name, time_bounds=time_bounds)


def _mat_unsteady(path, x, y, u, v, t, name, time_bounds) -> UnsteadyField:
    t = np.asarray(t, dtype=np.float64).ravel()
    if u.ndim != 3 or v.shape != u.shape:
        raise ValueError(f"{path}: an unsteady .mat needs 3D u and v of "
                         f"equal shape; got u {u.shape}, v {v.shape}")
    axes = [k for k in range(3) if u.shape[k] == t.size]
    if not axes:
        raise ValueError(f"{path}: no axis of u {u.shape} matches the "
                         f"{t.size} time values")
    ax = 2 if 2 in axes else axes[0]  # MATLAB stacks frames last
    u = np.moveaxis(u, ax, 0)
    v = np.moveaxis(v, ax, 0)
    if x.ndim == 2:
        x = x[0, :] if np.ptp(x[0, :]) > 0 else x[:, 0]
    if y.ndim == 2:
        y = y[:, 0] if np.ptp(y[:, 0]) > 0 else y[0, :]
    x, y = x.ravel(), y.ravel()
    if u.shape[1:] == (x.size, y.size) and x.size != y.size:
        u = np.swapaxes(u, 1, 2)  # stored (nt, nx, ny)
        v = np.swapaxes(v, 1, 2)
    return UnsteadyField(x, y, t, u, v, name=name, time_bounds=time_bounds)


def _load_mat(path: str, mat_vars, grid_res, name,
              time_bounds: str = "raise"):
    from scipy.io import loadmat

    data = loadmat(path)
    missing = [spec for spec in mat_vars if spec.partition(":")[0] not in data]
    if missing:
        available = {k: np.shape(data[k]) for k in data
                     if not k.startswith("__")}
        raise KeyError(
            f"{path}: variable(s) {missing} not found. Available (with "
            f"shapes): {available}. Use --mat-vars to name the x,y,u,v "
            f"variables (name:k picks column k of a matrix).")
    if len(mat_vars) == 5:
        x, y, u, v, t = (_mat_var(data, path, spec) for spec in mat_vars)
        return _mat_unsteady(path, x, y, u, v, t, name, time_bounds)
    x, y, u, v = (_mat_var(data, path, spec) for spec in mat_vars)

    if u.ndim == 2 and min(u.shape) > 1 and v.shape == u.shape:
        if x.shape == u.shape and y.shape == u.shape:
            if np.ptp(x[0, :]) == 0 and np.ptp(y[:, 0]) == 0:
                # ndgrid-style: x varies down rows -> transpose to meshgrid
                x, y, u, v = x.T, y.T, u.T, v.T
            # meshgrid-style: rows share y, columns share x
            return VelocityField(x[0, :], y[:, 0], u, v, name=name)
        if x.size * y.size == u.size and min(x.shape) == 1 \
                and min(y.shape) == 1:
            # separate axis vectors
            x, y = x.ravel(), y.ravel()
            if u.shape == (x.size, y.size) and x.size != y.size:
                u, v = u.T, v.T  # stored as (nx, ny)
            return VelocityField(x, y, u, v, name=name)
    return _table_to_field(x, y, u, v, grid_res, name)


def load_field(path: str,
               grid_res: float | None = None,
               mat_vars=("x", "y", "u", "v"),
               time_bounds: str = "raise"):
    """Load a velocity field from ``.npz``, text, or ``.mat`` (see
    module docstring for the format details).

    Returns a :class:`VelocityField`, or an :class:`UnsteadyField` when
    the file holds a time axis (``time_bounds`` then sets what happens
    beyond the recording).  For a folder of per-frame files use
    :func:`load_frames`."""
    if len(mat_vars) not in (4, 5):
        raise ValueError("mat_vars needs 4 names (x,y,u,v) or 5 "
                         "(x,y,u,v,t)")
    if not os.path.exists(path):
        raise FileNotFoundError(f"velocity-field file not found: {path}")
    name = os.path.basename(path)
    ext = os.path.splitext(path)[1].lower()
    if ext == ".npz":
        return _load_npz(path, time_bounds)
    if ext in _TEXT_EXTS:
        return _load_text(path, grid_res, name)
    if ext == ".mat":
        return _load_mat(path, mat_vars, grid_res, name, time_bounds)
    raise ValueError(f"unrecognized field file type {ext!r} "
                     "(expected .npz, .csv, .txt, .dat, .xyz or .mat)")


def load_tracks(path: str, columns="id,t,x,y") -> dict:
    """Read observed tracks from a CSV/text table, in long format.

    One row per fix.  ``columns`` names the id, time, x, y (and
    optionally u, v) columns, either by header name or by 0-based
    column number, as a comma-separated string or a sequence.  Track
    ids may be text (``fish_07``) or numbers.  Comma, semicolon, tab
    or whitespace separated files are accepted; lines starting with
    ``#`` are skipped.

    Returns
    -------
    dict
        ``track_id, t, x, y`` (and ``u, v`` when named), ready for
        :func:`lcs2d.track_diagnostics`.
    """
    import csv

    if not os.path.exists(path):
        raise FileNotFoundError(f"track file not found: {path}")
    if isinstance(columns, str):
        columns = [c.strip() for c in columns.split(",")]
    columns = list(columns)
    if len(columns) not in (4, 6):
        raise ValueError("columns must name id,t,x,y or id,t,x,y,u,v")
    with open(path, newline="", encoding="utf-8-sig") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        raise ValueError(f"{path}: no data rows")
    try:
        dialect = csv.Sniffer().sniff(lines[0], delimiters=",;	 ")
        rows = list(csv.reader(lines, dialect))
    except csv.Error:
        rows = [ln.split() for ln in lines]
    rows = [[c.strip() for c in r if c.strip() != ""] for r in rows]

    def numeric(cell):
        try:
            float(cell)
            return True
        except ValueError:
            return False

    header = None
    if not all(numeric(c) for c in rows[0][1:]):
        header, rows = rows[0], rows[1:]
    index = []
    for c in columns:
        if c.isdigit():
            index.append(int(c))
        elif header is not None and c in header:
            index.append(header.index(c))
        else:
            raise KeyError(f"{path}: column {c!r} not found; header is "
                           f"{header}. Name columns with --columns")
    width = max(index) + 1
    rows = [r for r in rows if len(r) >= width]
    if not rows:
        raise ValueError(f"{path}: no rows with {width} columns")
    keys = ["track_id", "t", "x", "y", "u", "v"][:len(columns)]
    out = {}
    for key, k in zip(keys, index):
        cells = [r[k] for r in rows]
        if key == "track_id":
            out[key] = np.array(cells)
        else:
            out[key] = np.array([float(c) for c in cells])
    return out


def _natural_key(path: str):
    """Sort frame_2 before frame_10."""
    return [int(tok) if tok.isdigit() else tok.lower()
            for tok in re.split(r"(\d+)", os.path.basename(path))]


def load_frames(pattern, frame_dt: float | None = None,
                t: np.ndarray | None = None, t_start: float = 0.0,
                grid_res: float | None = None,
                mat_vars=("x", "y", "u", "v"),
                time_bounds: str = "raise") -> UnsteadyField:
    """Load a time series of per-frame files into an UnsteadyField.

    Parameters
    ----------
    pattern : str or sequence of str
        A glob pattern (``"piv/frame_*.txt"``) or an explicit list of
        files.  Files are ordered naturally (``frame_2`` before
        ``frame_10``) unless a list is given.
    frame_dt : float, optional
        Time between frames; frame ``k`` is at ``t_start + k*frame_dt``.
    t : ndarray, optional
        Explicit frame times instead of ``frame_dt`` (must be uniformly
        spaced).
    grid_res, mat_vars
        As in :func:`load_field`, applied to each frame.  Scattered
        frames are all resampled on the grid of the first one, so every
        frame shares it.
    """
    if isinstance(pattern, str):
        files = sorted(glob.glob(pattern), key=_natural_key)
        if not files:
            raise FileNotFoundError(f"no files match {pattern!r}")
    else:
        files = [str(p) for p in pattern]
    if len(files) < 2:
        raise ValueError(f"need at least 2 frames, found {len(files)}")
    if (t is None) == (frame_dt is None):
        raise ValueError("give exactly one of frame_dt and t")
    if t is None:
        if not frame_dt > 0.0:
            raise ValueError(f"frame_dt must be positive, got {frame_dt}")
        t = float(t_start) + float(frame_dt) * np.arange(len(files))
    t = np.asarray(t, dtype=np.float64)
    if t.size != len(files):
        raise ValueError(f"{t.size} times for {len(files)} frames")
    first = load_field(files[0], grid_res=grid_res, mat_vars=mat_vars)
    if not first.is_steady:
        raise ValueError(f"{files[0]} is already a time series")
    frames = [first]
    for path in files[1:]:
        f = load_field(path, grid_res=grid_res if grid_res is not None
                       else first.dx, mat_vars=mat_vars)
        frames.append(f)
    name = os.path.commonprefix([os.path.basename(f) for f in files]) \
        or "frames"
    return UnsteadyField.from_frames(frames, t, name=f"{name}* "
                                     f"({len(files)} frames)",
                                     time_bounds=time_bounds)
