"""Stochastic sensitivity: how uncertain is a particle's final position?

Balasuriya (2020) models velocity uncertainty by replacing the
trajectory equation with the stochastic differential equation ::

    dx = v(x, t) dt + eps * sigma dW

and defines the stochastic sensitivity ::

    S2(x0) = lim_{eps->0} max_phi Var[ e_phi . (x_T - F(x0)) / eps ] ,

the largest variance, over all directions, of the deviation of the
final position from the deterministic one.  Badza, Mattner and
Balasuriya (2023) compared LCS methods on uncertain, data-derived flows
and found the *robust sets* of S2 self-consistent under velocity noise.

To leading order in eps the deviation is Gaussian with covariance ::

    Sigma = integral_0^T A(s) sigma sigma^T A(s)^T ds ,
    A(s)  = grad F_s^T (x(s)) = J(T) J(s)^-1 ,

where J(s) is the flow-map Jacobian from time 0 to s along the
trajectory (the chain rule gives A(s) for steady and unsteady flows
alike).  With isotropic noise (sigma = identity, the default of both
papers) ::

    Sigma = J(T) K J(T)^T ,   K = integral_0^T J(s)^-1 J(s)^-T ds ,

and S2 = lambda_max(Sigma).  This module accumulates K while the
FTLE auxiliary-particle stencil is advected, so S2 costs the same as
one FTLE field and needs no Monte-Carlo sampling.

Scaling (Badza et al. 2023): with a spatial resolution ``h`` and a
velocity-uncertainty scale ``v_r``, take ``eps = sqrt(h v_r)``; then ::

    S_v(x0) = sqrt(h v_r S2(x0))

is a *length*: the standard deviation of where the particle ends up,
and the robust set at length scale L is ``{x0 : S_v(x0) < L}``.

Checked against the uniform-strain flow u = a x, v = -a y, where
S2 = (exp(2 a T) - 1) / (2 a) exactly.
"""

from __future__ import annotations

import numpy as np

from . import _kernels
from .advect import (_check_dt, _exited, _field_args, _plan_steps,
                     _start_time, _step_numpy, resolve_backend)
from .fields import VelocityField
from .ftle import seed_grid
from .result import LCSResult

__all__ = ["stochastic_sensitivity_field", "robust_set"]


def _s2_numpy(field, cx, cy, delta, t0, sdt, n_steps, use_rk4):
    args = _field_args(field)
    n = cx.size
    px = np.concatenate([cx, cx, cx - delta, cx + delta])
    py = np.concatenate([cy + delta, cy - delta, cy, cy])
    inv2d = 1.0 / (2.0 * delta)
    adt = abs(sdt)
    m11, m12, m22 = np.ones(n), np.zeros(n), np.ones(n)
    k11, k12, k22 = np.zeros(n), np.zeros(n), np.zeros(n)
    a, b, c, d = np.ones(n), np.zeros(n), np.zeros(n), np.ones(n)
    singular = np.zeros(n, dtype=bool)
    for s in range(n_steps):
        px, py = _step_numpy(*args, px, py, t0 + s * sdt, sdt, use_rk4)
        up_x, dn_x, lt_x, rt_x = px[:n], px[n:2 * n], px[2 * n:3 * n], px[3 * n:]
        up_y, dn_y, lt_y, rt_y = py[:n], py[n:2 * n], py[2 * n:3 * n], py[3 * n:]
        na = (rt_x - lt_x) * inv2d
        nb = (up_x - dn_x) * inv2d
        nc = (rt_y - lt_y) * inv2d
        nd = (up_y - dn_y) * inv2d
        det = na * nd - nb * nc
        live = ~singular & (det != 0.0)
        singular |= det == 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            idet2 = 1.0 / (det * det)
        n11 = (nd * nd + nb * nb) * idet2
        n12 = -(nc * nd + na * nb) * idet2
        n22 = (na * na + nc * nc) * idet2
        k11 = np.where(live, k11 + 0.5 * (m11 + n11) * adt, k11)
        k12 = np.where(live, k12 + 0.5 * (m12 + n12) * adt, k12)
        k22 = np.where(live, k22 + 0.5 * (m22 + n22) * adt, k22)
        m11 = np.where(live, n11, m11)
        m12 = np.where(live, n12, m12)
        m22 = np.where(live, n22, m22)
        a = np.where(live, na, a)
        b = np.where(live, nb, b)
        c = np.where(live, nc, c)
        d = np.where(live, nd, d)
    return np.vstack([a, b, c, d, k11, k12, k22, singular.astype(float),
                      px.reshape(4, n), py.reshape(4, n)])


def stochastic_sensitivity_field(field: VelocityField,
                                 t: float,
                                 dt: float | None = None,
                                 res: float | None = None,
                                 delta: float | None = None,
                                 margin: float = 0.0,
                                 h: float | None = None,
                                 v_r: float | None = None,
                                 integrator: str = "rk4",
                                 backend: str = "auto",
                                 t0: float | None = None) -> LCSResult:
    """Stochastic sensitivity S2 over a uniform seed grid.

    Parameters
    ----------
    t : float
        Integration time (negative: backward).
    dt, res, delta, margin, integrator, backend, t0
        As in :func:`lcs2d.ftle_field` (``delta`` defaults to
        ``res / 100``; ``dt`` to one grid cell per step).
    h, v_r : float, optional
        Spatial resolution and velocity-uncertainty scale of the data
        (e.g. the PIV vector spacing and its velocity error).  When both
        are given, ``extra["s_v"]`` holds the length scale
        ``S_v = sqrt(h v_r S2)``.

    Returns
    -------
    LCSResult
        ``kind = "s2"``, ``values`` = S2 in units of time (length^2 per
        unit eps^2, with eps^2 in length^2/time).  ``extra``:
        ``"exited"`` (a stencil particle left the domain: the value
        there covers the frozen, not the true, motion), ``"s_v"`` when
        ``h`` and ``v_r`` are given.
    """
    if integrator not in ("rk4", "euler"):
        raise ValueError(f"unknown integrator {integrator!r}; "
                         "expected 'rk4' or 'euler'")
    use_rk4 = integrator == "rk4"
    backend = resolve_backend(backend)
    if res is None:
        res = max(field.dx, field.dy)
    sx, sy = seed_grid(field, res=res, margin=margin)
    if delta is None:
        delta = res / 100.0
    if not delta > 0.0:
        raise ValueError(f"delta must be positive, got {delta}")
    if (h is None) != (v_r is None):
        raise ValueError("give both h and v_r, or neither")
    if h is not None and not (h > 0.0 and v_r > 0.0):
        raise ValueError("h and v_r must be positive")
    t = float(t)
    dt = _check_dt(dt, field, safety=1.0)
    n_steps, sdt = _plan_steps(t, dt, field)
    t0 = _start_time(field, t0, t)

    mx, my = np.meshgrid(sx, sy)
    cx = np.ascontiguousarray(mx.ravel())
    cy = np.ascontiguousarray(my.ravel())
    if backend == "numba":
        acc = _kernels.s2_kernel(*_field_args(field), cx, cy, delta, t0, sdt,
                                 n_steps, use_rk4)
    else:
        acc = _s2_numpy(field, cx, cy, delta, t0, sdt, n_steps, use_rk4)
    a, b, c, d, k11, k12, k22 = acc[:7]
    # Sigma = J K J^T with J = [[a, b], [c, d]], K = [[k11, k12], [k12, k22]]
    s11 = a * a * k11 + 2.0 * a * b * k12 + b * b * k22
    s12 = a * c * k11 + (a * d + b * c) * k12 + b * d * k22
    s22 = c * c * k11 + 2.0 * c * d * k12 + d * d * k22
    s2 = 0.5 * ((s11 + s22) + np.sqrt((s11 - s22) ** 2 + 4.0 * s12 * s12))
    s2[acc[7] > 0.0] = np.nan  # the Jacobian became singular

    shape = (sy.size, sx.size)
    exited = _exited(field, acc[8:12].ravel(), acc[12:16].ravel(),
                     dt, t, t0 + t).reshape(4, -1).any(axis=0)
    extra = {"exited": exited.reshape(shape)}
    if h is not None:
        extra["s_v"] = np.sqrt(h * v_r * s2).reshape(shape)
    params = {"t": t, "dt": dt, "res": res, "delta": delta,
              "margin": margin, "integrator": integrator,
              "h": h, "v_r": v_r,
              "direction": "forward" if t > 0 else "backward",
              "n_exited": int(exited.sum())}
    if not field.is_steady:
        params["t0"] = t0
    return LCSResult(kind="s2", x=sx, y=sy, values=s2.reshape(shape),
                     params=params, extra=extra)


def robust_set(result: LCSResult, length: float,
               h: float | None = None, v_r: float | None = None):
    """Boolean mask of the robust set ``{x0 : S_v(x0) < length}``.

    Uses ``result.extra["s_v"]`` when present, else ``h`` and ``v_r``.
    Seeds with NaN S2 are never robust.
    """
    if result.kind != "s2":
        raise ValueError("robust_set needs a stochastic-sensitivity result")
    if not length > 0.0:
        raise ValueError(f"length must be positive, got {length}")
    if h is not None and v_r is not None:
        s_v = np.sqrt(h * v_r * result.values)
    elif "s_v" in result.extra:
        s_v = result.extra["s_v"]
    else:
        raise ValueError("give h and v_r (or compute the field with them)")
    with np.errstate(invalid="ignore"):
        return np.nan_to_num(s_v, nan=np.inf) < length
