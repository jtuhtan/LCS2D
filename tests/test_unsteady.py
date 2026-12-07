"""Unsteady (time-resolved) fields: exact flows, consistency with the
steady engine, time windows, loaders, series, backend parity."""

import numpy as np
import pytest
from scipy.io import savemat

from lcs2d import (NUMBA_AVAILABLE, UnsteadyField, VelocityField, advect,
                   double_gyre, fsle_field, ftle_field, ftle_series,
                   lagrangian_descriptor_field, load_field, load_frames,
                   stochastic_sensitivity_field, trajectory_diagnostics_field,
                   unsteady_double_gyre)
from lcs2d.cli import main

A, C = 0.5, 0.5


def drifting_saddle(time_bounds="raise"):
    """u = c + a (x - c t), v = -a y: a saddle moving at speed c.
    Linear in x and in t, so frame interpolation is exact."""
    x = np.linspace(-1.0, 3.0, 81)
    y = np.linspace(-1.0, 1.0, 41)
    t = np.linspace(0.0, 2.0, 21)
    mx, my = np.meshgrid(x, y)
    u = np.stack([C + A * (mx - C * tk) for tk in t])
    v = np.stack([-A * my for _ in t])
    return UnsteadyField(x, y, t, u, v, name="drifting saddle",
                         time_bounds=time_bounds)


def exact(px, py, t0, t1):
    return (C * t1 + (px - C * t0) * np.exp(A * (t1 - t0)),
            py * np.exp(-A * (t1 - t0)))


class TestField:
    def test_validation(self):
        x = np.linspace(0, 1, 5)
        t = np.array([0.0, 1.0])
        u = np.zeros((2, 5, 5))
        with pytest.raises(ValueError):
            UnsteadyField(x, x, t, np.zeros((2, 5, 4)), u)
        with pytest.raises(ValueError):
            UnsteadyField(x, x, np.array([0.0, 1.0, 3.0]),
                          np.zeros((3, 5, 5)), np.zeros((3, 5, 5)))
        with pytest.raises(ValueError):
            UnsteadyField(x, x, t, u, u, time_bounds="wrap")
        with pytest.raises(ValueError):
            UnsteadyField(x, x, np.array([0.0]), u[:1], u[:1])

    def test_masks_per_frame(self):
        x = np.linspace(0, 1, 5)
        u = np.ones((2, 5, 5))
        u[1, 2, 2] = np.nan
        f = UnsteadyField(x, x, [0.0, 1.0], u, np.zeros((2, 5, 5)))
        assert f.n_masked == 1 and f.u[1, 2, 2] == 0.0 and f.u[0, 2, 2] == 1

    def test_views(self):
        f = drifting_saddle()
        mid = f.at(0.55)  # between frames 5 and 6
        mx, _ = np.meshgrid(f.x, f.y)
        np.testing.assert_allclose(mid.u, C + A * (mx - C * 0.55),
                                   atol=1e-12)
        np.testing.assert_allclose(f.frame(3).u, f.u[3])
        assert f.mean().u.shape == f.shape
        assert "21 frames" in f.summary()

    def test_save_load_roundtrip(self, tmp_path):
        f = drifting_saddle()
        f.save(str(tmp_path / "f.npz"))
        g = load_field(str(tmp_path / "f.npz"), time_bounds="hold")
        assert isinstance(g, UnsteadyField) and g.time_bounds == "hold"
        np.testing.assert_array_equal(g.u, f.u)


class TestExactFlow:
    @pytest.mark.parametrize("backend", ["numpy"] + (["numba"]
                             if NUMBA_AVAILABLE else []))
    def test_trajectories_forward_and_backward(self, backend):
        f = drifting_saddle()
        px = np.array([0.1, -0.2, 0.3])
        py = np.array([0.2, 0.1, -0.3])
        ex, ey = advect(f, px, py, t=1.5, t0=0.25, dt=0.005,
                        backend=backend)
        wx, wy = exact(px, py, 0.25, 1.75)
        np.testing.assert_allclose(ex, wx, atol=1e-8)
        np.testing.assert_allclose(ey, wy, atol=1e-8)
        # backward from t0 = 2 to 0.5
        qx = np.array([1.2, 0.9])
        qy = np.array([0.05, -0.1])
        bx, by = advect(f, qx, qy, t=-1.5, t0=2.0, dt=0.005, backend=backend)
        wx, wy = exact(qx, qy, 2.0, 0.5)
        np.testing.assert_allclose(bx, wx, atol=1e-8)
        np.testing.assert_allclose(by, wy, atol=1e-8)

    def test_record_times_start_at_t0(self):
        tr = advect(drifting_saddle(), [0.0], [0.0], t=1.0, t0=0.5,
                    dt=0.1, record=True, backend="numpy")
        np.testing.assert_allclose(tr.t[[0, -1]], [0.5, 1.5])
        np.testing.assert_allclose(tr.x[-1], C * 1.5 + (0 - C * 0.5)
                                   * np.exp(A), atol=1e-8)

    def test_ftle_is_a_both_directions(self):
        f = drifting_saddle()
        fw = ftle_field(f, t=1.0, t0=0.5, dt=0.01, res=0.1, margin=0.6,
                        backend="numpy")
        # seeds far downstream leave the domain; all others are exact
        ok = ~fw.extra["exited"]
        assert fw.params["t0"] == 0.5 and 0 < fw.params["n_exited"]
        assert ok.sum() > 100
        np.testing.assert_allclose(fw.values[ok], A, rtol=1e-6)
        bw = ftle_field(f, t=-1.0, t0=1.5, dt=0.01, res=0.1, margin=0.6,
                        backend="numpy")
        ok = ~bw.extra["exited"]
        assert ok.sum() > 100
        np.testing.assert_allclose(bw.values[ok], A, rtol=1e-6)

    def test_time_interpolation_second_order(self):
        # u = a sin(w t) x, v = -a sin(w t) y: exact in space, curved in
        # time; x(t) = x0 exp(a (cos(w t0) - cos(w t)) / w)
        a, w = 0.8, 2.0
        x = np.linspace(-1, 1, 11)
        mx, my = np.meshgrid(x, x)
        errs = []
        for nt in (11, 21):
            t = np.linspace(0.0, 1.0, nt)
            s = np.sin(w * t)[:, None, None]
            f = UnsteadyField(x, x, t, a * s * mx, -a * s * my)
            ex, _ = advect(f, [0.1], [0.0], t=1.0, dt=1e-3,
                           backend="numpy")
            want = 0.1 * np.exp(a * (1.0 - np.cos(w)) / w)
            errs.append(abs(ex[0] - want))
        assert 3.5 < errs[0] / errs[1] < 4.5


class TestWindows:
    def test_defaults(self):
        f = drifting_saddle()
        fw = ftle_field(f, t=1.0, res=0.2, margin=0.6, backend="numpy")
        assert fw.params["t0"] == 0.0
        bw = ftle_field(f, t=-1.0, res=0.2, margin=0.6, backend="numpy")
        assert bw.params["t0"] == 2.0

    def test_outside_recording_raises(self):
        f = drifting_saddle()
        with pytest.raises(ValueError, match="leaves the recording"):
            ftle_field(f, t=1.0, t0=1.5, res=0.2, margin=0.6)
        with pytest.raises(ValueError, match="leaves the recording"):
            advect(f, [0.0], [0.0], t=-1.0, t0=0.5)

    def test_hold_freezes_end_frame(self):
        f = drifting_saddle(time_bounds="hold")
        ex, ey = advect(f, [0.0], [0.1], t=1.0, t0=1.5, dt=0.005,
                        backend="numpy")
        # until t = 2 the true flow; after it, the frame at t = 2 is
        # held: u = c + a (x - 2c), a steady saddle at x* = 2c - c/a
        x2, y2 = exact(np.array([0.0]), np.array([0.1]), 1.5, 2.0)
        xs = 2.0 * C - C / A
        wx = xs + (x2 - xs) * np.exp(A * 0.5)
        wy = y2 * np.exp(-A * 0.5)
        np.testing.assert_allclose(ex, wx, atol=1e-6)
        np.testing.assert_allclose(ey, wy, atol=1e-8)


class TestConsistencyWithSteady:
    @staticmethod
    def pair():
        s = double_gyre(nx=101, ny=51)
        u = UnsteadyField.from_frames([s, s], [0.0, 10.0])
        return s, u

    def test_ftle_fsle_identical(self):
        s, u = self.pair()
        for kw in (dict(t=6.0), dict(t=-6.0)):
            a = ftle_field(s, res=0.05, backend="numpy", **kw)
            b = ftle_field(u, res=0.05, backend="numpy", **kw)
            np.testing.assert_allclose(b.values, a.values, rtol=1e-12,
                                       atol=1e-12)
        a = fsle_field(s, t_max=8.0, res=0.1, backend="numpy")
        b = fsle_field(u, t_max=8.0, res=0.1, backend="numpy")
        np.testing.assert_array_equal(np.isnan(a.extra["tau"]),
                                      np.isnan(b.extra["tau"]))
        np.testing.assert_allclose(a.values, b.values, rtol=1e-12)

    def test_new_diagnostics_identical(self):
        s, u = self.pair()
        a = stochastic_sensitivity_field(s, t=4.0, res=0.1, backend="numpy")
        b = stochastic_sensitivity_field(u, t=4.0, res=0.1, backend="numpy")
        np.testing.assert_allclose(b.values, a.values, rtol=1e-10)
        a = trajectory_diagnostics_field(s, t=4.0, res=0.1, backend="numpy")
        b = trajectory_diagnostics_field(u, t=4.0, res=0.1, backend="numpy")
        np.testing.assert_allclose(b["tra_bar"].values, a["tra_bar"].values,
                                   rtol=1e-10)
        a = lagrangian_descriptor_field(s, tau=4.0, res=0.1, backend="numpy")
        b = lagrangian_descriptor_field(u, tau=4.0, res=0.1, backend="numpy")
        np.testing.assert_allclose(b.values, a.values, rtol=1e-10)

    def test_unsteady_gyre_eps0_is_steady_gyre(self):
        g = unsteady_double_gyre(nx=101, ny=51, epsilon=0.0, t_end=10.0,
                                 frame_dt=1.0)
        s = double_gyre(nx=101, ny=51)
        np.testing.assert_allclose(g.u[3], s.u, atol=1e-14)
        np.testing.assert_allclose(g.v[7], s.v, atol=1e-14)


class TestSeries:
    def test_matches_single_windows(self):
        g = unsteady_double_gyre(nx=81, ny=41, t_end=12.0, frame_dt=0.5)
        ser = ftle_series(g, t=4.0, t0s=[0.0, 2.5, 8.0], res=0.1,
                          backend="numpy")
        assert ser.values.shape == (3, ser.y.size, ser.x.size)
        one = ftle_field(g, t=4.0, t0=2.5, res=0.1, backend="numpy")
        np.testing.assert_allclose(ser.values[1], one.values)
        np.testing.assert_allclose(ser.extra["t0"], [0.0, 2.5, 8.0])
        # the oscillating separatrix moves the ridge between windows
        assert np.abs(ser.values[0] - ser.values[1]).max() > 0.05


class TestLoaders:
    def test_mat_stack_time_last(self, tmp_path):
        f = drifting_saddle()
        path = str(tmp_path / "piv.mat")
        savemat(path, {"X": f.x[None, :], "Y": f.y[:, None],
                       "U": np.moveaxis(f.u, 0, -1),
                       "V": np.moveaxis(f.v, 0, -1), "T": f.t})
        g = load_field(path, mat_vars=("X", "Y", "U", "V", "T"))
        assert isinstance(g, UnsteadyField)
        np.testing.assert_allclose(g.u, f.u)

    def test_frames_natural_order(self, tmp_path):
        f = drifting_saddle()
        mx, my = np.meshgrid(f.x, f.y)
        for k in range(12):
            table = np.column_stack([mx.ravel(), my.ravel(),
                                     f.u[k].ravel(), f.v[k].ravel()])
            np.savetxt(tmp_path / f"frame_{k}.csv", table, delimiter=",",
                       header="x,y,u,v", comments="")
        g = load_frames(str(tmp_path / "frame_*.csv"), frame_dt=0.1)
        assert g.n_frames == 12
        np.testing.assert_allclose(g.u, f.u[:12])  # frame_10 after frame_9
        with pytest.raises(ValueError):
            load_frames(str(tmp_path / "frame_*.csv"))  # no times

    def test_frames_need_one_grid(self, tmp_path):
        x = np.linspace(0, 1, 5)
        for k, n in enumerate((5, 6)):
            xx = np.linspace(0, 1, n)
            VelocityField(xx, x, np.ones((5, n)), np.ones((5, n))).save(
                str(tmp_path / f"f{k}.npz"))
        with pytest.raises(ValueError, match="different grid"):
            load_frames(str(tmp_path / "f*.npz"), frame_dt=1.0)


class TestCLI:
    def test_unsteady_gyre_ftle_and_series(self, tmp_path):
        path = str(tmp_path / "ug.npz")
        main(["gyre", "--unsteady", "--nx", "61", "--ny", "31",
              "--t-end", "6", "--frame-dt", "0.5", "-o", path, "--quiet"])
        out = str(tmp_path / "f")
        main(["ftle", path, "--t", "3", "--t0", "1", "--res", "0.1",
              "-o", out, "--quiet", "--no-plot"])
        out = str(tmp_path / "s")
        main(["ftle-series", path, "--t", "2", "--t0-start", "0",
              "--t0-end", "2", "--t0-step", "1", "--res", "0.1", "-o", out,
              "--quiet"])
        for ext in (".npz", ".csv", ".gif"):
            assert (tmp_path / f"s{ext}").exists()

    def test_window_error_is_one_line(self, tmp_path):
        path = str(tmp_path / "ug.npz")
        main(["gyre", "--unsteady", "--nx", "41", "--ny", "21",
              "--t-end", "2", "--frame-dt", "0.5", "-o", path, "--quiet"])
        with pytest.raises(SystemExit, match="leaves the recording"):
            main(["ftle", path, "--t", "5", "--res", "0.2", "-o",
                  str(tmp_path / "x"), "--quiet", "--no-plot"])
        main(["ftle", path, "--t", "5", "--res", "0.2", "--hold-ends",
              "-o", str(tmp_path / "x"), "--quiet", "--no-plot"])

    def test_frame_glob(self, tmp_path):
        f = drifting_saddle()
        for k in range(3):
            f.frame(k).save(str(tmp_path / f"fr{k}.npz"))
        main(["ftle", str(tmp_path / "fr*.npz"), "--frame-dt", "0.1",
              "--t", "0.2", "--res", "0.2", "--margin", "0.6", "-o",
              str(tmp_path / "o"), "--quiet", "--no-plot"])


@pytest.mark.skipif(not NUMBA_AVAILABLE, reason="numba not installed")
def test_backends_agree_on_unsteady_gyre():
    g = unsteady_double_gyre(nx=81, ny=41, t_end=10.0, frame_dt=0.5)
    kw = dict(res=0.1, t0=1.0)
    for fn, extra in ((ftle_field, dict(t=5.0)),
                      (stochastic_sensitivity_field, dict(t=5.0))):
        a = fn(g, backend="numpy", **kw, **extra)
        b = fn(g, backend="numba", **kw, **extra)
        np.testing.assert_allclose(a.values, b.values, rtol=1e-8)
    a = fsle_field(g, t_max=6.0, backend="numpy", **kw)
    b = fsle_field(g, t_max=6.0, backend="numba", **kw)
    np.testing.assert_allclose(a.values, b.values, rtol=1e-8)
    a = trajectory_diagnostics_field(g, t=5.0, backend="numpy", **kw)
    b = trajectory_diagnostics_field(g, t=5.0, backend="numba", **kw)
    np.testing.assert_allclose(a["tse_bar"].values, b["tse_bar"].values,
                               rtol=1e-8, atol=1e-12)
