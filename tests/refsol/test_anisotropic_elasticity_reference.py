# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.anisotropic_elasticity against equilibrium, known values and an independent radial solve."""
import numpy as np
import pytest
from scipy.integrate import solve_bvp

from refsol import anisotropic_elasticity as ref
from refsol import elasticity3d as iso

POINTS = np.random.default_rng(1).uniform(-0.5, 0.5, (40, 3))


def turn(axis, angle):
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    cross = np.cross(np.eye(3), k).T
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


TRICLINIC = ref.elasticity_tensor(youngs_modulus=(140e9, 20e9, 10e9), poisson_ratio=(.3, .25, .4),
                                  shear_modulus=(6e9, 5e9, 3.5e9), orientation=turn([1, 2, 3], .7))


def test_silicon_and_off_axis_moduli():
    silicon = np.zeros((6, 6))
    silicon[:3, :3] = 63.9e9
    silicon[np.arange(6), np.arange(6)] = [165.7e9] * 3 + [79.6e9] * 3
    for axis, modulus in (([1, 0, 0], 130.131968641e9), ([1, 1, 0], 169.101188921e9), ([1, 1, 1], 187.852586438e9)):
        n = np.array(axis) / np.linalg.norm(axis)
        assert ref.uniaxial_tension(POINTS, elasticity_tensor=silicon, direction=n, stress=1e6)[1] == pytest.approx(
            modulus, rel=1e-11)
    for degrees in (15, 30, 45, 60):
        a = np.radians(degrees)
        c, s = np.cos(a), np.sin(a)
        tensor = ref.elasticity_tensor(youngs_modulus=(140e9, 10e9, 10e9), poisson_ratio=(.3, .3, .45),
                                       shear_modulus=(5e9, 5e9, 3.4e9), orientation=turn([0, 0, 1], a))
        closed = 1 / (c**4 / 140e9 + (1 / 5e9 - .6 / 140e9) * (s * c)**2 + s**4 / 10e9)
        value = ref.uniaxial_tension(POINTS, elasticity_tensor=tensor, direction=(1, 0, 0), stress=1e6)[1]
        assert value == pytest.approx(closed, rel=1e-12)


@pytest.mark.parametrize("field, arguments", [
    (ref.pure_bending, dict(stress=(3e6, -1e6), length=1.)),
    (ref.stroh_exponential, dict(length=1.3, displacement=1e-3))])
def test_fields_are_in_equilibrium_with_consistent_gradients(field, arguments):
    at = lambda x: field(x, elasticity_tensor=TRICLINIC, **arguments)
    here, h = at(POINTS), 1e-4
    divergence, gradient = 0, []
    for j in range(3):
        step = h * np.eye(3)[j]
        up, down = at(POINTS + step), at(POINTS - step)
        divergence = divergence + (up.stress[:, :, j] - down.stress[:, :, j]) / (2 * h)
        gradient.append((up.displacement - down.displacement) / (2 * h))
    np.testing.assert_allclose(np.stack(gradient, axis=2), here.displacement_gradient, rtol=0,
                               atol=1e-7 * np.abs(here.displacement_gradient).max())
    assert np.abs(divergence).max() < 1e-6 * np.abs(here.stress).max()


def test_pure_bending_stress_and_all_components_of_the_stroh_field():
    f = ref.pure_bending(POINTS, elasticity_tensor=TRICLINIC, stress=(3e6, 0), length=1.)
    exact = np.zeros((len(POINTS), 3, 3))
    exact[:, 2, 2] = 3e6 * POINTS[:, 0]
    np.testing.assert_allclose(f.stress, exact, atol=1e-9 * 3e6)
    u = ref.stroh_exponential(POINTS, elasticity_tensor=TRICLINIC, length=1.3, displacement=1e-3).displacement
    assert np.all(np.abs(u).max(axis=0) > 1e-4)


def test_tube_against_a_numerical_radial_solve_and_the_isotropic_limit():
    c = ref.elasticity_tensor(youngs_modulus=(10e9, 40e9, 12e9), poisson_ratio=(.075, .25, .3),
                              shear_modulus=(4e9, 3.5e9, 4.5e9))
    r = np.linspace(1, 2, 11)
    line = np.column_stack([r, 0 * r, 0 * r])
    tube = ref.orthotropic_tube(line, elasticity_tensor=c, radius=(1, 2), gauge_pressure=(1e6, 0))
    assert tube.displacement[[0, -1], 0] == pytest.approx([6.399555249e-5, 2.631572657e-5], rel=1e-9)

    def slopes(r, y):                       # y = (1e4 u, sigma_rr / 1e6)
        du = (y[1] * 1e6 - c[0, 1] * y[0] * 1e-4 / r) / c[0, 0]
        hoop = c[0, 1] * du + c[1, 1] * y[0] * 1e-4 / r
        return np.array([1e4 * du, (hoop * 1e-6 - y[1]) / r])
    solved = solve_bvp(slopes, lambda a, b: np.array([a[1] + 1, b[1]]), np.linspace(1, 2, 40), np.zeros((2, 40)),
                       tol=1e-9, max_nodes=20000)
    np.testing.assert_allclose(solved.sol(r)[0] * 1e-4, tube.displacement[:, 0], rtol=1e-8)
    e, nu = 70e9, .3
    g = e / (2 * (1 + nu))
    same = ref.orthotropic_tube(line, elasticity_tensor=ref.elasticity_tensor(
        youngs_modulus=(e,) * 3, poisson_ratio=(nu,) * 3, shear_modulus=(g,) * 3), radius=(1, 2),
        gauge_pressure=(1e6, 2e5))
    lame = iso.thick_cylinder(line, radius=(1, 2), youngs_modulus=e, poisson_ratio=nu, gauge_pressure=(1e6, 2e5),
                              ends="plane strain")
    np.testing.assert_allclose(same.displacement, lame.displacement, atol=1e-12 * 1e-4)
    np.testing.assert_allclose(same.stress, lame.stress, atol=1e-9 * 1e6)


def test_refusals():
    with pytest.raises(ValueError, match="positive definite"):
        ref.elasticity_tensor(youngs_modulus=(1, 1, 1), poisson_ratio=(.6, .6, .6), shear_modulus=(1, 1, 1))
    with pytest.raises(ValueError, match="unit vector"):
        ref.uniaxial_tension(POINTS, elasticity_tensor=TRICLINIC, direction=(1, 1, 0), stress=1.)
    with pytest.raises(ValueError, match="orthotropic"):
        ref.orthotropic_tube(POINTS, elasticity_tensor=TRICLINIC, radius=(1, 2), gauge_pressure=(1, 0))
    with pytest.raises(TypeError, match="SI numbers"):
        ref.elasticity_tensor(youngs_modulus=("140 GPa", 1, 1), poisson_ratio=(0, 0, 0), shear_modulus=(1, 1, 1))
