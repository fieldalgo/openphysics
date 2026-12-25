# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The transverse shear stiffness from the equilibrium of the plies, and what the factor of a finished solve does to its answer."""
import numpy as np
import pytest

from galerkin import _laminate_common
from galerkin.kernels import buckles_below, layer_shear_effect
from galerkin.laminated_plate import (IsotropicPly, OrthotropicPly, equilibrium_shear_stiffness, laminate_stiffness,
                                      solve_laminated_plate)
from galerkin.mesh import Mesh, parametric_shell_mesh
from galerkin.plate_shell_buckling import solve_laminated_plate_buckling, solve_laminated_shell_buckling
from galerkin.plate_shell_modes import solve_laminated_plate_modes
from galerkin.shell import solve_laminated_shell

SIDES = ("left", "right", "bottom", "top")
CARBON = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9))


def ply(degrees, thickness=1e-3):
    return OrthotropicPly(thickness=thickness, rotation=np.deg2rad(degrees), **CARBON)


def panel(core):
    """1 mm aluminium on 30 mm of a core of Young's modulus ``core``."""
    skin = IsotropicPly(thickness=1e-3, youngs_modulus=70e9, poisson_ratio=0.33)
    return [skin, IsotropicPly(thickness=30e-3, youngs_modulus=core, poisson_ratio=0.3), skin]


def surface(nx=16, ny=16):
    return parametric_shell_mesh(lambda p: np.column_stack([p, 0.0 * p[:, 0]]), u_range=(0.0, 1.0), v_range=(0.0, 1.0),
                                 nx=nx, ny=ny)


def flat(n=16):
    mesh = surface(n, n)
    return Mesh(mesh.nodes[:, :2], mesh.triangles, {}, mesh.boundary_edges)


@pytest.mark.parametrize("layers", [
    [IsotropicPly(thickness=3e-3, youngs_modulus=70e9, poisson_ratio=0.33)],
    [IsotropicPly(thickness=t, youngs_modulus=70e9, poisson_ratio=0.33) for t in (1e-3, 0.4e-3, 1.6e-3)],
    [ply(30.0), ply(30.0, 2e-3)]])
def test_one_material_has_five_sixths_to_the_bit(layers):
    assert np.array_equal(equilibrium_shear_stiffness(layers), laminate_stiffness(
        layers, shear_correction_factor=5.0 / 6.0).transverse_shear_stiffness)
    assert np.linalg.inv(_laminate_common.shear_flexibility(layers)) == pytest.approx(
        laminate_stiffness(layers).transverse_shear_stiffness, rel=1e-12, abs=1e-3)


def test_a_soft_core_carries_the_shear():
    """Thin skins on a soft core: Gc d^2 / tc, d between the middles of the skins."""
    stiffness = equilibrium_shear_stiffness(panel(70e6))
    assert stiffness == pytest.approx(np.eye(2) * 70e6 / 2.6 * 0.031**2 / 0.030, rel=0.01, abs=1e-3)
    assert stiffness[0, 0] < 0.02 * laminate_stiffness(panel(70e6), shear_correction_factor=5.0 / 6.0).transverse_shear_stiffness[0, 0]


def test_a_known_cross_ply():
    """Cylindrical bending of [0/90/0] by hand: the shear stress of a ply is parabolic, and the integral of its square over G."""
    layers = [ply(0.0), ply(90.0), ply(0.0)]
    den = 1.0 - 0.3**2 * 10 / 140
    stiff, soft, t = 140e9 / den, 10e9 / den, 1e-3
    bending = (stiff * (3.0**3 - 1.0) + soft) * t**3 / 12.0
    z = np.linspace(-1.5e-3, 1.5e-3, 300001)
    modulus = np.where(np.abs(z) > 0.5e-3, stiff, soft)
    stress = np.concatenate([[0.0], np.cumsum((modulus * z)[:-1] + (modulus * z)[1:]) * (z[1] - z[0]) / 2.0]) / bending
    shear = np.where(np.abs(z) > 0.5e-3, 5e9, 3.5e9)
    expected = np.sum((stress**2 / shear)[:-1] + (stress**2 / shear)[1:]) * (z[1] - z[0]) / 2.0
    # the 90 degree direction's Poisson terms change the closed form by less than a percent
    assert _laminate_common.shear_flexibility(layers)[0, 0] == pytest.approx(expected, rel=0.01)


def test_a_turned_stack_has_the_turned_stiffness():
    angles, turn = (0.0, 45.0, -30.0, 90.0), 25.0
    c, s = np.cos(np.deg2rad(turn)), np.sin(np.deg2rad(turn))
    first = np.linalg.inv(equilibrium_shear_stiffness([ply(a) for a in angles]))
    second = np.linalg.inv(equilibrium_shear_stiffness([ply(a + turn) for a in angles]))
    # only a balance of two cylindrical bendings along the axes is assumed, which is not the same assumption when turned
    assert second == pytest.approx(np.array([[c, -s], [s, c]]) @ first @ np.array([[c, s], [-s, c]]), rel=0.05, abs=0.05 * first[0, 0])


@pytest.mark.parametrize("core", [70e6, 700e6])
def test_the_solvers_take_the_equilibrium(core):
    """``None`` for the factor: the same answer as the factor that gives the same stiffness, in every solver."""
    layers, mesh = panel(core), flat()
    kw = dict(layers=layers, supports=dict.fromkeys(SIDES, "simply_supported"))
    plain = laminate_stiffness(layers, shear_correction_factor=1.0).transverse_shear_stiffness[0, 0]
    k = equilibrium_shear_stiffness(layers)[0, 0] / plain
    for solve, name, more in ((solve_laminated_plate, "deflection", dict(gauge_pressure=1000.0)),
                              (solve_laminated_plate_modes, "frequency", dict(mass_density=[2700.0, 60.0, 2700.0])),
                              (solve_laminated_plate_buckling, "load_factor", dict(membrane_force_per_width=(-1.0, 0.0, 0.0)))):
        one, two = (getattr(solve(mesh, shear_correction_factor=f, **kw, **more), name) for f in (None, k))
        assert one == pytest.approx(two, rel=1e-9), name
    shell = dict(layers=layers, material_axis=(1.0, 0.0, 0.0), held=dict.fromkeys(SIDES, ("uz",)), gauge_pressure=1000.0,
                 held_vertices={0: ("ux", "uy"), 16: ("uy",)})
    one, two = (solve_laminated_shell(surface(), shear_correction_factor=f, **shell).displacement for f in (None, k))
    assert one == pytest.approx(two, rel=1e-9, abs=1e-15)


def test_a_panel_against_three_dimensional_elasticity():
    """1 mm aluminium, 30 mm foam of 70 MPa, 1 kPa on 1 m x 1 m: 0.1924 mm from the 3D solution in a Fourier series."""
    kw = dict(layers=panel(70e6), supports=dict.fromkeys(SIDES, "simply_supported"), gauge_pressure=1000.0)
    five_sixths, right = (np.abs(solve_laminated_plate(flat(32), shear_correction_factor=k, **kw).deflection).max()
                          for k in (5.0 / 6.0, None))
    assert right == pytest.approx(0.1924e-3, rel=0.01)
    assert five_sixths < 0.6 * right


def test_the_effect_of_the_factor_is_foretold():
    mesh = flat()
    kw = dict(layers=panel(70e6), supports=dict.fromkeys(SIDES, "simply_supported"), gauge_pressure=1000.0)
    old, new = (solve_laminated_plate(mesh, shear_correction_factor=k, **kw) for k in (5.0 / 6.0, None))
    (effect,) = layer_shear_effect(mesh, old, {**kw, "shear_correction_factor": 5.0 / 6.0})
    assert effect.change == pytest.approx(np.abs(new.deflection).max() / np.abs(old.deflection).max() - 1.0, rel=0.1)
    assert effect.factor == pytest.approx(0.0161, rel=0.01)
    assert effect.beyond < 0.01
    (none,) = layer_shear_effect(mesh, new, {**kw, "shear_correction_factor": None})
    assert none.change == pytest.approx(0.0, abs=1e-12)


def test_a_turned_shell_foretells_the_same():
    """The plies' axes against the facets': the same panel of cross plies, its material axis along x and along y."""
    layers = [ply(0.0, 0.01), ply(90.0, 0.02), ply(0.0, 0.01)]
    quarter = [ply(90.0, 0.01), ply(0.0, 0.02), ply(90.0, 0.01)]
    found = []
    for stack, axis in ((layers, (1.0, 0.0, 0.0)), (quarter, (0.0, 1.0, 0.0))):
        kw = dict(layers=stack, material_axis=axis, held={"left": "clamped"}, gauge_pressure=1000.0)
        found.append(layer_shear_effect(surface(), solve_laminated_shell(surface(), **kw), kw)[0])
    assert found[0].change == pytest.approx(found[1].change, rel=1e-6)
    assert found[0].factor == pytest.approx(found[1].factor, rel=1e-6)


def test_a_core_too_soft_for_the_theory():
    """The skins bend on their own: 3D elasticity is below first-order theory by about the part named."""
    kw = dict(layers=panel(0.2e6), supports=dict.fromkeys(SIDES, "simply_supported"), gauge_pressure=1000.0)
    solved = solve_laminated_plate(flat(), shear_correction_factor=None, **kw)
    assert layer_shear_effect(flat(), solved, {**kw, "shear_correction_factor": None})[0].beyond > 0.05
    one = dict(kw, layers=[IsotropicPly(thickness=0.2, youngs_modulus=70e9, poisson_ratio=0.3)])
    assert layer_shear_effect(flat(), solve_laminated_plate(flat(), **one), one)[0].beyond < 0.01


@pytest.mark.parametrize("shell", [False, True])
def test_a_load_is_known_to_lie_below_without_solving_for_it(shell):
    mesh, layers = surface() if shell else flat(), panel(7e6)
    kw = dict(layers=layers, shear_correction_factor=None)
    if shell:
        kw.update(material_axis=(1.0, 0.0, 0.0), membrane_force_per_width=np.diag([-1.0, 0.0, 0.0]),
                  held=dict.fromkeys(SIDES, ("ux", "uy", "uz")))
    else:
        kw.update(membrane_force_per_width=(-1.0, 0.0, 0.0), supports=dict.fromkeys(SIDES, "simply_supported"))
    load = (solve_laminated_shell_buckling if shell else solve_laminated_plate_buckling)(mesh, **kw).load_factor[0]
    assert [buckles_below(mesh, {**kw, "mode_count": 3}, part * load) for part in (0.5, 0.98, 1.02, 3.0)] == [False, False, True, True]
