# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Self-checks of refsol.homogenization: limits, bounds and two independent forms of the square array."""
import numpy as np
import pytest

from refsol import homogenization as h
from refsol.homogenization import _lattice_sums, _rayleigh


def _radius(f):
    return np.sqrt(f / np.pi)


def test_laminate_conductivity_is_series_across_and_parallel_along():
    k = h.laminate_conductivity(thermal_conductivity=[1.0, 10.0, 3.0], thickness=[2.0, 5.0, 3.0])
    assert k[0, 0] == pytest.approx(1 / (0.2 / 1 + 0.5 / 10 + 0.3 / 3), rel=1e-15)
    assert k[1, 1] == pytest.approx(0.2 + 5.0 + 0.9, rel=1e-15)
    assert k[0, 1] == 0.0


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_laminate_stiffness_limits(plane):
    one = h.laminate_plane_stiffness(youngs_modulus=[7e9, 7e9], poisson_ratio=[0.3, 0.3], thickness=[1, 2],
                                     plane=plane)
    d = h.plane_constitutive(youngs_modulus=7e9, poisson_ratio=0.3, plane=plane)
    assert np.allclose(one, d, rtol=1e-14, atol=0)
    c = h.laminate_plane_stiffness(youngs_modulus=[1e9, 10e9, 3e9], poisson_ratio=[0.3, 0.25, 0.4],
                                   thickness=[0.2, 0.5, 0.3], plane=plane)
    assert np.max(np.abs(c - c.T)) <= 1e-14 * np.max(np.abs(c))          # the two halves are built apart
    assert np.all(np.linalg.eigvalsh(c) > 0)
    reuss = np.linalg.inv(sum(f * np.linalg.inv(h.plane_constitutive(youngs_modulus=e, poisson_ratio=n, plane=plane))
                              for f, e, n in zip([0.2, 0.5, 0.3], [1e9, 10e9, 3e9], [0.3, 0.25, 0.4])))
    voigt = sum(f * h.plane_constitutive(youngs_modulus=e, poisson_ratio=n, plane=plane)
                for f, e, n in zip([0.2, 0.5, 0.3], [1e9, 10e9, 3e9], [0.3, 0.25, 0.4]))
    assert np.linalg.eigvalsh(c - reuss).min() > -1e-6 * np.linalg.norm(c)
    assert np.linalg.eigvalsh(voigt - c).min() > -1e-6 * np.linalg.norm(c)


def test_laminate_stiffness_decouples_without_poisson_effect():
    # nu = 0, plane stress: E in series across, in parallel along, shear in series
    c = h.laminate_plane_stiffness(youngs_modulus=[1e9, 10e9], poisson_ratio=[0.0, 0.0], thickness=[1, 1],
                                   plane="stress")
    assert np.allclose(np.diag(c), [1 / (0.5 / 1e9 + 0.5 / 10e9), 5.5e9, 1 / (0.5 / 0.5e9 + 0.5 / 5e9)], rtol=1e-14)
    assert np.max(np.abs(c - np.diag(np.diag(c)))) == 0.0


def test_checkerboard_lies_between_the_wiener_bounds():
    k = h.checkerboard_conductivity(thermal_conductivity=(1.0, 10.0))
    assert k[0, 0] == pytest.approx(np.sqrt(10.0), rel=1e-15) and k[0, 1] == 0
    assert 1 / (0.5 + 0.05) < k[0, 0] < 5.5


@pytest.mark.parametrize("f", [0.05, 0.2, 0.5, 0.6])
@pytest.mark.parametrize("ki", [10.0, 0.1, 100.0])
def test_bounds_nest_and_the_square_array_lies_inside(f, ki):
    kw = dict(thermal_conductivity=(1.0, ki), radius=_radius(f), length=1.0)
    wl, wu = h.wiener_conductivity_bounds(**kw)
    hl, hu = h.hashin_shtrikman_conductivity_bounds(**kw)
    k = h.rayleigh_square_array_conductivity(**kw)
    assert wl <= hl <= k <= hu <= wu


def test_lattice_sums_match_direct_summation():
    g = _lattice_sums(16)
    n = 300
    i, j = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1))
    p = (i + 1j * j).ravel()
    p = p[p != 0]
    for order, tol in ((4, 1e-5), (8, 1e-13), (12, 1e-13), (16, 1e-13)):
        assert g[order] == pytest.approx(np.sum(p ** -order).real, rel=tol)
    assert g[6] == 0.0


@pytest.mark.parametrize("f,ki,tol", [(0.2, 10.0, 4e-8), (0.2, 0.1, 4e-8), (0.5, 10.0, 2e-4), (0.5, 0.1, 2e-4)])
def test_rayleigh_against_the_perrins_mckenzie_mcphedran_approximant(f, ki, tol):
    kw = dict(thermal_conductivity=(1.0, ki), radius=_radius(f), length=1.0)
    assert h.rayleigh_square_array_conductivity(**kw) == pytest.approx(h.perrins_square_array_conductivity(**kw),
                                                                       rel=tol)


def test_rayleigh_small_fraction_is_maxwell_garnett_and_order_converged():
    f, ki = 1e-4, 10.0
    beta = (ki - 1) / (ki + 1)
    k = h.rayleigh_square_array_conductivity(thermal_conductivity=(1.0, ki), radius=_radius(f), length=1.0)
    assert k == pytest.approx((1 + f * beta) / (1 - f * beta), rel=1e-12)     # next term is O(f^4)
    assert _rayleigh(0.5, beta, 41) == pytest.approx(_rayleigh(0.5, beta, 61), rel=1e-13)


def test_rayleigh_scales_with_the_matrix_and_refuses_unconverged():
    k = h.rayleigh_square_array_conductivity(thermal_conductivity=(2.0, 20.0), radius=_radius(0.3), length=1.0)
    k1 = h.rayleigh_square_array_conductivity(thermal_conductivity=(1.0, 10.0), radius=_radius(0.3), length=1.0)
    assert k == pytest.approx(2 * k1, rel=1e-14)
    with pytest.raises(ValueError, match="not converged"):
        h.rayleigh_square_array_conductivity(thermal_conductivity=(1.0, 1e6), radius=0.4999, length=1.0)


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_equal_shear_formula(plane):
    mu = 1e9
    e_nu = [(mu * (3 * lam + 2 * mu) / (lam + mu), lam / (2 * (lam + mu))) for lam in (1e9, 10e9)]
    kw = dict(youngs_modulus=(e_nu[0][0], e_nu[1][0]), poisson_ratio=(e_nu[0][1], e_nu[1][1]),
              radius=_radius(0.3), length=1.0, plane=plane)
    c = h.equal_shear_plane_stiffness(**kw)
    reuss, voigt = h.voigt_reuss_plane_stiffness(**kw)
    scale = np.linalg.norm(c)        # the shear row is equal in all three: eigenvalue 0 there
    assert np.linalg.eigvalsh(c - reuss).min() > -1e-14 * scale and np.linalg.eigvalsh(voigt - c).min() > -1e-14 * scale
    same = h.equal_shear_plane_stiffness(youngs_modulus=(e_nu[0][0],) * 2, poisson_ratio=(e_nu[0][1],) * 2,
                                         radius=_radius(0.3), length=1.0, plane=plane)
    d = h.plane_constitutive(youngs_modulus=e_nu[0][0], poisson_ratio=e_nu[0][1], plane=plane)
    assert np.allclose(same, d, rtol=1e-14)
    with pytest.raises(ValueError, match="shear modulus"):
        h.equal_shear_plane_stiffness(youngs_modulus=(3e9, 70e9), poisson_ratio=(0.35, 0.22), radius=0.3, length=1.0,
                                      plane=plane)


def test_refusals():
    with pytest.raises(ValueError, match="inside the cell"):
        h.circle_area_fraction(radius=0.5, length=1.0)
    with pytest.raises(ValueError, match="plane"):
        h.plane_constitutive(youngs_modulus=1.0, poisson_ratio=0.3, plane="axisymmetric")
    with pytest.raises(TypeError):
        h.checkerboard_conductivity(thermal_conductivity=("1 W/(m K)", 2.0))


# ------------------------------------------------------------------------------------------- 3D
def test_laminate_3d_reduces_to_plane_strain_and_limits():
    kw = dict(youngs_modulus=[1e9, 10e9, 3e9], poisson_ratio=[0.3, 0.25, 0.4], thickness=[0.2, 0.5, 0.3])
    c = h.laminate_stiffness_3d(**kw)
    assert np.max(np.abs(c - c.T)) <= 1e-14 * np.max(np.abs(c))
    idx = [0, 1, 5]                                    # (xx, yy, xy) with eps_zz = 0: the plane strain laminate
    assert np.allclose(c[np.ix_(idx, idx)], h.laminate_plane_stiffness(**kw, plane="strain"), rtol=1e-14, atol=0)
    one = h.laminate_stiffness_3d(youngs_modulus=[7e9, 7e9], poisson_ratio=[0.3, 0.3], thickness=[1, 2])
    assert np.allclose(one, h.isotropic_stiffness_3d(youngs_modulus=7e9, poisson_ratio=0.3), rtol=1e-14)
    k = h.laminate_conductivity_3d(thermal_conductivity=[1.0, 10.0, 3.0], thickness=[0.2, 0.5, 0.3])
    assert k[1, 1] == k[2, 2] and k[0, 0] < k[1, 1]


def test_equal_shear_3d_and_bounds():
    mu = 1e9
    e_nu = [(mu * (3 * lam + 2 * mu) / (lam + mu), lam / (2 * (lam + mu))) for lam in (1e9, 10e9)]
    kw = dict(youngs_modulus=(e_nu[0][0], e_nu[1][0]), poisson_ratio=(e_nu[0][1], e_nu[1][1]), length=(1.0, 0.5))
    c = h.equal_shear_stiffness_3d(**kw)
    reuss, voigt = h.voigt_reuss_stiffness_3d(**kw)
    scale = np.linalg.norm(c)
    assert np.linalg.eigvalsh(c - reuss).min() > -1e-14 * scale and np.linalg.eigvalsh(voigt - c).min() > -1e-14 * scale
    assert np.allclose(c[3:, 3:], mu * np.eye(3), rtol=1e-14)
    assert h.cube_volume_fraction(length=(2.0, 1.0)) == 0.125
    lo, hi = h.wiener_conductivity_bounds_3d(thermal_conductivity=(1.0, 10.0), length=(1.0, 0.5))
    assert lo == pytest.approx(1 / (0.875 + 0.0125)) and hi == pytest.approx(0.875 + 1.25)
    with pytest.raises(ValueError, match="shear modulus"):
        h.equal_shear_stiffness_3d(youngs_modulus=(3e9, 70e9), poisson_ratio=(0.35, 0.22), length=(1.0, 0.5))
    with pytest.raises(ValueError, match="inside the cell"):
        h.cube_volume_fraction(length=(1.0, 1.0))
