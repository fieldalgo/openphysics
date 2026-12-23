# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.moisture against a separate finite-volume solve, quadrature and registered values."""
import numpy as np
import pytest
from scipy.linalg import eigh_tridiagonal

from refsol import moisture

TWO = dict(thickness=(1e-3, .5e-3), diffusion_coefficient=(1e-12, 3e-12), saturated_moisture_concentration=(4., 10.))


@pytest.mark.parametrize("time, interface", [(2e4, .241937839), (5e4, .581374954), (2e5, .928295987)])
def test_two_layers_against_finite_volumes(time, interface):
    n1, n2 = 600, 300
    x = np.concatenate([np.linspace(0, 1e-3, n1 + 1), 1e-3 + np.linspace(0, .5e-3, n2 + 1)[1:]])
    h = np.diff(x)
    conductance = np.r_[np.full(n1, 4e-12), np.full(n2, 30e-12)] / h
    storage = np.r_[np.full(n1, 4.), np.full(n2, 10.)] * h / 2
    mass = np.zeros(len(x))
    mass[:-1] += storage
    mass[1:] += storage
    # exact in time: the modes of the symmetric semi-discrete problem of 1 - w
    root = np.sqrt(mass[1:-1])
    rates, modes = eigh_tridiagonal((conductance[:-1] + conductance[1:]) / root**2,
                                    -conductance[1:-1] / (root[:-1] * root[1:]))
    w = 1 - modes @ (np.exp(-rates * time) * (modes.T @ root)) / root
    exact = moisture.two_layer_uptake(x, time=time, **TWO)
    assert np.abs(exact[1:-1] - w).max() < 3e-6
    assert exact[n1] == pytest.approx(interface, abs=1e-9)


def test_layers_whose_series_would_lose_a_mode_are_refused():
    with pytest.raises(ValueError, match="commensurate"):
        moisture.two_layer_uptake(np.zeros(1), time=2e4, **{**TWO, "diffusion_coefficient": (1e-12, 4e-12)})


def test_steady_flux_and_continuity():
    w, flux = moisture.two_layer_steady(np.array([0, 1e-3, 1.5e-3]), relative_humidity=(1., .2), **TWO)
    assert w[[0, 2]] == pytest.approx([1, .2])
    assert 4e-12 * (w[0] - w[1]) / 1e-3 == pytest.approx(flux, rel=1e-13)
    assert 30e-12 * (w[1] - w[2]) / .5e-3 == pytest.approx(flux, rel=1e-13)


@pytest.mark.parametrize("time, curvature", [(1e5, .763569768), (2e5, .641767211), (4e5, .396141081)])
def test_one_sided_uptake(time, curvature):
    g, weights = np.polynomial.legendre.leggauss(200)
    x = (g + 1) / 2 * 1e-3
    w, bend = moisture.one_sided_uptake(x, thickness=1e-3, diffusion_coefficient=1e-12, time=time, strain=8e-4)
    assert -bend == pytest.approx(curvature, abs=1e-9)
    assert bend == pytest.approx(12 / 1e-9 * 8e-4 * (weights * .5e-3 * w) @ (x - .5e-3), rel=1e-10)
