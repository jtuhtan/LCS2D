"""Stochastic sensitivity: analytic saddle value, robust sets, parity."""

import numpy as np
import pytest

from lcs2d import (NUMBA_AVAILABLE, VelocityField, double_gyre, robust_set,
                   stochastic_sensitivity_field)


def saddle_field(a=0.5, n=101):
    x = np.linspace(-1.0, 1.0, n)
    mx, my = np.meshgrid(x, x)
    return VelocityField(x, x, a * mx, -a * my, name="saddle")


def exact_s2(a, T):
    # Sigma = diag((e^{2aT}-1)/(2a), (1-e^{-2aT})/(2a)); S2 = largest
    return (np.exp(2.0 * a * abs(T)) - 1.0) / (2.0 * a)


@pytest.mark.parametrize("T", [1.0, -1.0, 0.5])
def test_saddle_matches_analytic(T):
    a = 0.5
    res = stochastic_sensitivity_field(saddle_field(a), t=T, dt=0.005,
                                       res=0.1, margin=0.55, backend="numpy")
    # trapezoidal quadrature of K: O(dt^2) relative error
    np.testing.assert_allclose(res.values, exact_s2(a, T), rtol=1e-5)
    assert not res.extra["exited"].any()


def test_quadrature_converges_second_order():
    a, T = 0.5, 1.0
    errs = []
    for dt in (0.02, 0.01):
        res = stochastic_sensitivity_field(saddle_field(a), t=T, dt=dt,
                                           res=0.2, margin=0.55,
                                           backend="numpy")
        errs.append(abs(res.values.mean() - exact_s2(a, T)))
    assert 3.0 < errs[0] / errs[1] < 5.0


def test_rigid_rotation_is_pure_diffusion():
    # rotation preserves areas and distances: J(s) is a rotation, so
    # Sigma = T * I and S2 = T everywhere
    x = np.linspace(-1.0, 1.0, 101)
    mx, my = np.meshgrid(x, x)
    rot = VelocityField(x, x, -my, mx)
    res = stochastic_sensitivity_field(rot, t=2.0, dt=0.005, res=0.1,
                                       margin=0.4, backend="numpy")
    np.testing.assert_allclose(res.values, 2.0, rtol=1e-4)


def test_s_v_and_robust_set():
    a, T, h, v_r = 0.5, 1.0, 0.01, 0.02
    res = stochastic_sensitivity_field(saddle_field(a), t=T, dt=0.01,
                                       res=0.2, margin=0.55, h=h, v_r=v_r,
                                       backend="numpy")
    s_v = np.sqrt(h * v_r * exact_s2(a, T))
    np.testing.assert_allclose(res.extra["s_v"], s_v, rtol=1e-4)
    assert robust_set(res, 1.01 * s_v).all()
    assert not robust_set(res, 0.99 * s_v).any()
    # h, v_r given at call time instead
    assert robust_set(res, 1.01 * s_v, h=h, v_r=v_r).all()


def test_validation():
    f = saddle_field()
    with pytest.raises(ValueError):
        stochastic_sensitivity_field(f, t=1.0, h=0.1)
    with pytest.raises(ValueError):
        stochastic_sensitivity_field(f, t=1.0, delta=-1.0)
    res = stochastic_sensitivity_field(f, t=0.2, res=0.5, backend="numpy")
    with pytest.raises(ValueError):
        robust_set(res, 1.0)  # no h, v_r anywhere


@pytest.mark.skipif(not NUMBA_AVAILABLE, reason="numba not installed")
def test_backends_agree():
    g = double_gyre(nx=101, ny=51)
    a = stochastic_sensitivity_field(g, t=6.0, res=0.05, backend="numpy")
    b = stochastic_sensitivity_field(g, t=6.0, res=0.05, backend="numba")
    np.testing.assert_allclose(a.values, b.values, rtol=1e-8)
    np.testing.assert_array_equal(a.extra["exited"], b.extra["exited"])
