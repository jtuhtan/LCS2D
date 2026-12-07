"""Optional Numba-accelerated compute kernels.

When Numba is installed (``pip install lcs2d[fast]``) these kernels are
compiled to parallel machine code and used automatically.  Every kernel
has a pure-NumPy twin (in :mod:`lcs2d.advect`, :mod:`lcs2d.fsle`,
:mod:`lcs2d.trajectory`, :mod:`lcs2d.sensitivity`); the test suite
enforces agreement between the two backends, so Numba is a speed-up,
never a requirement.

The kernels compile with ``fastmath=True`` (fused multiply-add and
instruction reordering, measured ~12% faster).  Positions may therefore
differ from the NumPy backend at the last-few-ulp level (~1e-14 for the
double-gyre benchmark), orders of magnitude below the RK4 truncation
error, and bounded by the parity tests.

**Fields are frame stacks.**  Every kernel takes the velocity as arrays
of shape ``(nt, ny, nx)`` plus the time of the first frame ``t_first``
and the inverse frame spacing ``inv_fdt``.  A steady field is a stack of
one frame (``nt == 1``): time is then ignored and the arithmetic is
exactly that of the steady sampler.  With ``nt > 1`` the velocity is
bilinear in space and linear in time between frames; times beyond the
recording are clamped to the first or last frame (the caller decides
beforehand whether that is allowed).

The bilinear sampler treats any point outside the grid as having zero
velocity: particles that leave the domain freeze in place.  NaN input
velocities were already replaced by zero when the field was built, so
masked regions behave the same way.
"""

from __future__ import annotations

import math

import numpy as np

try:
    from numba import njit, prange
    NUMBA_AVAILABLE = True
except ImportError:  # pragma: no cover - exercised on numba-free installs
    NUMBA_AVAILABLE = False

__all__ = ["NUMBA_AVAILABLE"]

if NUMBA_AVAILABLE:

    @njit(cache=True, inline="always", fastmath=True)
    def _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                         px, py, t):
        nt, ny, nx = u.shape
        gx = (px - x0) * inv_dx
        gy = (py - y0) * inv_dy
        if gx < 0.0 or gy < 0.0 or gx > nx - 1.0 or gy > ny - 1.0:
            return 0.0, 0.0
        i = int(gx)
        j = int(gy)
        if i > nx - 2:
            i = nx - 2
        if j > ny - 2:
            j = ny - 2
        fx = gx - i
        fy = gy - j
        w00 = (1.0 - fx) * (1.0 - fy)
        w10 = fx * (1.0 - fy)
        w01 = (1.0 - fx) * fy
        w11 = fx * fy
        k = 0
        if nt > 1:
            ft = (t - t_first) * inv_fdt
            if ft < 0.0:
                ft = 0.0
            elif ft > nt - 1.0:
                ft = nt - 1.0
            k = int(ft)
            if k > nt - 2:
                k = nt - 2
        us = (w00 * u[k, j, i] + w10 * u[k, j, i + 1]
              + w01 * u[k, j + 1, i] + w11 * u[k, j + 1, i + 1])
        vs = (w00 * v[k, j, i] + w10 * v[k, j, i + 1]
              + w01 * v[k, j + 1, i] + w11 * v[k, j + 1, i + 1])
        if nt > 1:
            a = ft - k
            k += 1
            us1 = (w00 * u[k, j, i] + w10 * u[k, j, i + 1]
                   + w01 * u[k, j + 1, i] + w11 * u[k, j + 1, i + 1])
            vs1 = (w00 * v[k, j, i] + w10 * v[k, j, i + 1]
                   + w01 * v[k, j + 1, i] + w11 * v[k, j + 1, i + 1])
            us = us + a * (us1 - us)
            vs = vs + a * (vs1 - vs)
        return us, vs

    @njit(cache=True, inline="always", fastmath=True)
    def _step_point(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                    px, py, t, dt, use_rk4):
        if use_rk4:
            th = t + 0.5 * dt
            k1u, k1v = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                        t_first, inv_fdt, px, py, t)
            k2u, k2v = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                        t_first, inv_fdt,
                                        px + 0.5 * dt * k1u,
                                        py + 0.5 * dt * k1v, th)
            k3u, k3v = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                        t_first, inv_fdt,
                                        px + 0.5 * dt * k2u,
                                        py + 0.5 * dt * k2v, th)
            k4u, k4v = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                        t_first, inv_fdt,
                                        px + dt * k3u, py + dt * k3v,
                                        t + dt)
            return (px + dt * (k1u + 2.0 * (k2u + k3u) + k4u) / 6.0,
                    py + dt * (k1v + 2.0 * (k2v + k3v) + k4v) / 6.0)
        su, sv = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                  t_first, inv_fdt, px, py, t)
        return px + dt * su, py + dt * sv

    @njit(cache=True, parallel=True, fastmath=True)
    def advect_final_kernel(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                            px, py, t0, dt, n_steps, use_rk4):
        n = px.shape[0]
        out_x = np.empty(n, dtype=np.float64)
        out_y = np.empty(n, dtype=np.float64)
        for p in prange(n):
            xx = px[p]
            yy = py[p]
            for s in range(n_steps):
                xx, yy = _step_point(u, v, x0, y0, inv_dx, inv_dy,
                                     t_first, inv_fdt, xx, yy,
                                     t0 + s * dt, dt, use_rk4)
            out_x[p] = xx
            out_y[p] = yy
        return out_x, out_y

    @njit(cache=True, parallel=True, fastmath=True)
    def advect_record_kernel(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                             px, py, t0, dt, n_steps, save_every, use_rk4):
        n = px.shape[0]
        n_saved = n_steps // save_every + 1
        if n_steps % save_every != 0:
            n_saved += 1  # final step is always recorded
        tx = np.empty((n_saved, n), dtype=np.float64)
        ty = np.empty((n_saved, n), dtype=np.float64)
        for p in prange(n):
            xx = px[p]
            yy = py[p]
            tx[0, p] = xx
            ty[0, p] = yy
            k = 1
            for s in range(1, n_steps + 1):
                xx, yy = _step_point(u, v, x0, y0, inv_dx, inv_dy,
                                     t_first, inv_fdt, xx, yy,
                                     t0 + (s - 1) * dt, dt, use_rk4)
                if s % save_every == 0 or s == n_steps:
                    tx[k, p] = xx
                    ty[k, p] = yy
                    k += 1
        return tx, ty

    @njit(cache=True, parallel=True, fastmath=True)
    def fsle_kernel(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                    px, py, delta, df, t0, dt, max_steps, use_rk4):
        n = px.shape[0]
        tau_steps = np.zeros(n, dtype=np.int64)  # 0 means "never separated"
        df2 = df * df
        for p in prange(n):
            cx = px[p]
            cy = py[p]
            ox = np.empty(4, dtype=np.float64)
            oy = np.empty(4, dtype=np.float64)
            ox[0] = cx
            oy[0] = cy + delta  # up
            ox[1] = cx
            oy[1] = cy - delta  # down
            ox[2] = cx - delta
            oy[2] = cy          # left
            ox[3] = cx + delta
            oy[3] = cy          # right
            for s in range(1, max_steps + 1):
                ts = t0 + (s - 1) * dt
                cx, cy = _step_point(u, v, x0, y0, inv_dx, inv_dy,
                                     t_first, inv_fdt, cx, cy, ts, dt,
                                     use_rk4)
                crossed = False
                for o in range(4):
                    ox[o], oy[o] = _step_point(u, v, x0, y0, inv_dx, inv_dy,
                                               t_first, inv_fdt, ox[o],
                                               oy[o], ts, dt, use_rk4)
                    ddx = ox[o] - cx
                    ddy = oy[o] - cy
                    if ddx * ddx + ddy * ddy >= df2:
                        crossed = True
                if crossed:
                    tau_steps[p] = s
                    break
        return tau_steps

    @njit(cache=True, parallel=True, fastmath=True)
    def traj_diag_kernel(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                         px, py, t0, dt, n_steps, use_rk4, p_norm):
        """Single-trajectory accumulators, one particle per thread.

        Rows of the output: 0 speed at start, 1 speed at end,
        2 sum |log(speed ratio)| (TSE-bar), 3 sum of turning angles
        (TRA-bar), 4 arclength, 5 p-norm Lagrangian descriptor,
        6 final x, 7 final y.
        """
        n = px.shape[0]
        out = np.zeros((8, n), dtype=np.float64)
        adt = abs(dt)
        for q in prange(n):
            xx = px[q]
            yy = py[q]
            ua, va = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                      t_first, inv_fdt, xx, yy, t0)
            sa = math.sqrt(ua * ua + va * va)
            la = abs(ua) ** p_norm + abs(va) ** p_norm
            out[0, q] = sa
            tse = 0.0
            tra = 0.0
            arc = 0.0
            ld = 0.0
            for s in range(n_steps):
                xx, yy = _step_point(u, v, x0, y0, inv_dx, inv_dy,
                                     t_first, inv_fdt, xx, yy,
                                     t0 + s * dt, dt, use_rk4)
                ub, vb = _sample_uv_point(u, v, x0, y0, inv_dx, inv_dy,
                                          t_first, inv_fdt, xx, yy,
                                          t0 + (s + 1) * dt)
                sb = math.sqrt(ub * ub + vb * vb)
                lb = abs(ub) ** p_norm + abs(vb) ** p_norm
                if sa > 0.0 and sb > 0.0:
                    tse += abs(math.log(sb / sa))
                    c = (ua * ub + va * vb) / (sa * sb)
                    if c > 1.0:
                        c = 1.0
                    elif c < -1.0:
                        c = -1.0
                    tra += math.acos(c)
                arc += 0.5 * (sa + sb) * adt
                ld += 0.5 * (la + lb) * adt
                ua = ub
                va = vb
                sa = sb
                la = lb
            out[1, q] = sa
            out[2, q] = tse
            out[3, q] = tra
            out[4, q] = arc
            out[5, q] = ld
            out[6, q] = xx
            out[7, q] = yy
        return out

    @njit(cache=True, parallel=True, fastmath=True)
    def s2_kernel(u, v, x0, y0, inv_dx, inv_dy, t_first, inv_fdt,
                  px, py, delta, t0, dt, n_steps, use_rk4):
        """Stochastic-sensitivity accumulators, one seed per thread.

        Rows of the output: 0-3 the final flow-map Jacobian
        (j11, j12, j21, j22), 4-6 the integral K of J(s)^-1 J(s)^-T
        (k11, k12, k22), 7 = 1.0 where J(s) became singular, 8-11 the
        final x and 12-15 the final y of the up/down/left/right
        stencil particles.
        """
        n = px.shape[0]
        out = np.zeros((16, n), dtype=np.float64)
        adt = abs(dt)
        inv2d = 1.0 / (2.0 * delta)
        for q in prange(n):
            sx = np.empty(4, dtype=np.float64)
            sy = np.empty(4, dtype=np.float64)
            cx = px[q]
            cy = py[q]
            sx[0] = cx
            sy[0] = cy + delta  # up
            sx[1] = cx
            sy[1] = cy - delta  # down
            sx[2] = cx - delta
            sy[2] = cy          # left
            sx[3] = cx + delta
            sy[3] = cy          # right
            # J(0) = I, so J^-1 J^-T = I at s = 0
            m11 = 1.0
            m12 = 0.0
            m22 = 1.0
            k11 = 0.0
            k12 = 0.0
            k22 = 0.0
            a = 1.0
            b = 0.0
            c = 0.0
            d = 1.0
            singular = 0.0
            for s in range(n_steps):
                ts = t0 + s * dt
                for o in range(4):
                    sx[o], sy[o] = _step_point(u, v, x0, y0, inv_dx, inv_dy,
                                               t_first, inv_fdt, sx[o],
                                               sy[o], ts, dt, use_rk4)
                a = (sx[3] - sx[2]) * inv2d
                b = (sx[0] - sx[1]) * inv2d
                c = (sy[3] - sy[2]) * inv2d
                d = (sy[0] - sy[1]) * inv2d
                det = a * d - b * c
                if det == 0.0:
                    singular = 1.0
                    break
                idet2 = 1.0 / (det * det)
                n11 = (d * d + b * b) * idet2
                n12 = -(c * d + a * b) * idet2
                n22 = (a * a + c * c) * idet2
                k11 += 0.5 * (m11 + n11) * adt
                k12 += 0.5 * (m12 + n12) * adt
                k22 += 0.5 * (m22 + n22) * adt
                m11 = n11
                m12 = n12
                m22 = n22
            out[0, q] = a
            out[1, q] = b
            out[2, q] = c
            out[3, q] = d
            out[4, q] = k11
            out[5, q] = k12
            out[6, q] = k22
            out[7, q] = singular
            for o in range(4):
                out[8 + o, q] = sx[o]
                out[12 + o, q] = sy[o]
        return out
