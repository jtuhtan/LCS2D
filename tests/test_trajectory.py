"""Single-trajectory diagnostics (TSE, TSE-bar, TRA-bar) and
Lagrangian descriptors: analytic flows, observed tracks, parity."""

import numpy as np
import pytest

from lcs2d import (NUMBA_AVAILABLE, VelocityField, double_gyre,
                   lagrangian_descriptor_field, track_diagnostics,
                   trajectory_diagnostics_field)
from lcs2d.io import load_tracks


def grid(n=101):
    x = np.linspace(-1.0, 1.0, n)
    mx, my = np.meshgrid(x, x)
    return x, mx, my


def rotation(omega=1.0):
    x, mx, my = grid()
    return VelocityField(x, x, -omega * my, omega * mx, name="rotation")


def saddle(a=0.5):
    x, mx, my = grid()
    return VelocityField(x, x, a * mx, -a * my, name="saddle")


class TestFieldDiagnostics:
    def test_rotation(self):
        omega = 0.8
        d = trajectory_diagnostics_field(rotation(omega), t=3.0, dt=0.01,
                                         res=0.1, margin=0.35,
                                         backend="numpy")
        r = np.hypot(*np.meshgrid(d["tra_bar"].x, d["tra_bar"].y))
        ring = r > 0.05
        np.testing.assert_allclose(d["tra_bar"].values[ring], omega,
                                   rtol=1e-6)
        np.testing.assert_allclose(d["tse"].values[ring], 0.0, atol=1e-9)
        np.testing.assert_allclose(d["tse_bar"].values[ring], 0.0,
                                   atol=1e-9)
        # the centre does not move: speed 0, TSE undefined
        assert np.isnan(d["tse"].values[~ring]).all()

    def test_saddle_stretching(self):
        # on the unstable axis (y = 0) speed grows as e^{a t}: TSE = a
        a, T = 0.5, 1.0
        d = trajectory_diagnostics_field(saddle(a), t=T, dt=0.01, res=0.1,
                                         margin=0.5, backend="numpy")
        j0 = np.argmin(np.abs(d["tse"].y))
        assert abs(d["tse"].y[j0]) < 1e-12  # a seed row on the axis
        i = np.abs(d["tse"].x) > 0.05
        np.testing.assert_allclose(d["tse"].values[j0, i], a, rtol=1e-6)
        np.testing.assert_allclose(d["tse_bar"].values[j0, i], a,
                                   rtol=1e-6)
        # TSE-bar is the unsigned average: never below |TSE|
        assert np.all(d["tse_bar"].values + 1e-12
                      >= np.abs(np.nan_to_num(d["tse"].values)))

    def test_exited_flag(self):
        x = np.linspace(0.0, 1.0, 51)
        stream = VelocityField(x, x, np.ones((51, 51)), np.zeros((51, 51)))
        d = trajectory_diagnostics_field(stream, t=0.5, res=0.1,
                                         backend="numpy")
        ex = d["tse"].extra["exited"]
        sx = d["tse"].x
        # seeds starting downstream of x = 0.5 reach the outflow edge
        assert ex[:, sx > 0.5 + 1e-9].all()
        assert not ex[:, sx < 0.5 - 1e-9].any()


class TestLagrangianDescriptor:
    def test_arclength_rotation(self):
        ld = lagrangian_descriptor_field(rotation(1.0), tau=2.0, dt=0.01,
                                         res=0.1, margin=0.35,
                                         backend="numpy")
        r = np.hypot(*np.meshgrid(ld.x, ld.y))
        # speed r over two windows of length 2: M = 4 r
        np.testing.assert_allclose(ld.values, 4.0 * r, atol=1e-9)
        np.testing.assert_allclose(ld.extra["forward"],
                                   ld.extra["backward"], atol=1e-9)

    def test_p_norm_uniform_stream(self):
        x = np.linspace(0.0, 10.0, 101)
        u = np.full((101, 101), 0.3)
        v = np.full((101, 101), 0.4)
        f = VelocityField(x, x, u, v)
        ld = lagrangian_descriptor_field(f, tau=1.0, p=0.5,
                                         direction="forward", dt=0.05,
                                         res=1.0, margin=3.0,
                                         backend="numpy")
        np.testing.assert_allclose(ld.values, 0.3 ** 0.5 + 0.4 ** 0.5)
        arc = lagrangian_descriptor_field(f, tau=1.0, direction="forward",
                                          dt=0.05, res=1.0, margin=3.0,
                                          backend="numpy")
        np.testing.assert_allclose(arc.values, 0.5)

    def test_validation(self):
        f = rotation()
        with pytest.raises(ValueError):
            lagrangian_descriptor_field(f, tau=-1.0)
        with pytest.raises(ValueError):
            lagrangian_descriptor_field(f, tau=1.0, p=2.0)
        with pytest.raises(ValueError):
            lagrangian_descriptor_field(f, tau=1.0, direction="sideways")


class TestTracks:
    def test_circle_and_line(self):
        t = np.linspace(0.0, 10.0, 2001)
        omega = 0.7
        # track A: circle of radius 2 at angular speed omega
        # track B: straight line, accelerating (x = e^{0.3 t})
        tt = np.r_[t, t]
        xx = np.r_[2 * np.cos(omega * t), np.exp(0.3 * t)]
        yy = np.r_[2 * np.sin(omega * t), np.ones_like(t)]
        ids = np.r_[np.full(t.size, "A"), np.full(t.size, "B")]
        d = track_diagnostics(tt, xx, yy, track_id=ids)
        assert list(d["id"]) == ["A", "B"]
        np.testing.assert_allclose(d["tra_bar"], [omega, 0.0], atol=1e-4)
        np.testing.assert_allclose(d["tse"], [0.0, 0.3], atol=2e-3)
        np.testing.assert_allclose(d["tse_bar"][1], 0.3, atol=2e-3)
        np.testing.assert_allclose(d["arclength"][0], 2 * omega * 10.0,
                                   rtol=1e-5)

    def test_shuffled_rows_and_given_velocity(self):
        t = np.linspace(0.0, 5.0, 501)
        rng = np.random.default_rng(1)
        order = rng.permutation(t.size)
        d1 = track_diagnostics(t, np.cos(t), np.sin(t))
        d2 = track_diagnostics(t[order], np.cos(t)[order],
                               np.sin(t)[order])
        np.testing.assert_allclose(d1["tra_bar"], d2["tra_bar"])
        d3 = track_diagnostics(t, np.cos(t), np.sin(t),
                               u=-np.sin(t), v=np.cos(t))
        np.testing.assert_allclose(d3["tra_bar"], 1.0, rtol=1e-9)

    def test_short_track_blank(self):
        d = track_diagnostics([0.0, 1.0], [0.0, 1.0], [0.0, 0.0])
        assert np.isnan(d["tra_bar"][0]) and d["n"][0] == 2

    def test_load_tracks(self, tmp_path):
        path = tmp_path / "tracks.csv"
        path.write_text("# fish tracks\nfish;time;px;py\n"
                        "f1;0;0;0\nf1;1;1;0\nf1;2;2;0\nf2;0;5;5\n",
                        encoding="utf-8")
        cols = load_tracks(str(path), columns="fish,time,px,py")
        assert list(cols["track_id"]) == ["f1", "f1", "f1", "f2"]
        np.testing.assert_array_equal(cols["x"], [0, 1, 2, 5])
        with pytest.raises(KeyError):
            load_tracks(str(path), columns="id,t,x,y")


@pytest.mark.skipif(not NUMBA_AVAILABLE, reason="numba not installed")
def test_backends_agree():
    g = double_gyre(nx=101, ny=51)
    a = trajectory_diagnostics_field(g, t=6.0, res=0.05, backend="numpy")
    b = trajectory_diagnostics_field(g, t=6.0, res=0.05, backend="numba")
    for k in a:
        np.testing.assert_allclose(a[k].values, b[k].values, rtol=1e-8,
                                   atol=1e-12)
    la = lagrangian_descriptor_field(g, tau=4.0, p=0.5, res=0.05,
                                     backend="numpy")
    lb = lagrangian_descriptor_field(g, tau=4.0, p=0.5, res=0.05,
                                     backend="numba")
    np.testing.assert_allclose(la.values, lb.values, rtol=1e-8)
