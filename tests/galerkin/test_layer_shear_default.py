# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Without a shear correction factor every solver of layers takes the shear stiffness from their equilibrium, and one material keeps 5/6."""
import inspect
import time

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import (_laminate_common, _plate_mesh_error, _plate_shell_pencil, laminate_failure, laminated_plate, plate_shell_buckling,
                      plate_shell_modes, shell, shell_path)
from galerkin.laminate_crack_band import _Plies, solve_crack_band_shell
from galerkin.laminate_failure import PlyStrength, solve_progressive_shell
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, equilibrium_shear_stiffness, laminate_stiffness
from galerkin.mesh import rectangle_mesh, parametric_shell_mesh
from galerkin.shell import solve_laminated_shell

SIDES = ("left", "right", "bottom", "top")
CARBON = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9))
STRENGTH = PlyStrength(longitudinal_tensile_strength=1.5e9, longitudinal_compressive_strength=1.2e9, transverse_tensile_strength=5e7,
                       transverse_compressive_strength=2e8, in_plane_shear_strength=7e7)


def carbon(*degrees, thickness=2e-3):
    return [OrthotropicPly(thickness=thickness, rotation=np.deg2rad(a), **CARBON) for a in degrees]


def sandwich(core=70e6):
    skin = IsotropicPly(thickness=1e-3, youngs_modulus=70e9, poisson_ratio=0.33)
    return [skin, IsotropicPly(thickness=30e-3, youngs_modulus=core, poisson_ratio=0.3), skin]


def sheet(n=8):
    return parametric_shell_mesh(lambda p: np.column_stack([p, 0.0 * p[:, 0]]), u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=n, ny=n)


def test_every_solver_of_layers_has_the_same_default():
    functions = [laminated_plate.solve_laminated_plate, laminated_plate.laminate_stiffness, laminated_plate.stiffness_matrix,
                 shell.solve_laminated_shell, shell.laminate_stiffness_matrix, plate_shell_modes.solve_laminated_plate_modes,
                 plate_shell_modes.solve_laminated_shell_modes, plate_shell_buckling.solve_laminated_plate_buckling,
                 plate_shell_buckling.solve_laminated_shell_buckling, shell_path.solve_laminated_shell_path,
                 laminate_failure.solve_progressive_shell, solve_crack_band_shell]
    assert {inspect.signature(f).parameters["shear_correction_factor"].default for f in functions} == {None}
    assert np.array_equal(laminate_stiffness(sandwich()).transverse_shear_stiffness, equilibrium_shear_stiffness(sandwich()))


def test_one_material_keeps_five_sixths_to_the_bit():
    layers = [IsotropicPly(thickness=t, youngs_modulus=70e9, poisson_ratio=0.3) for t in (0.01, 0.02)]
    for stack in (layers, carbon(30, 30)):
        kw = dict(layers=stack, material_axis=(1.0, 0.0, 0.0), held={"left": "clamped"}, gauge_pressure=1e3)
        absent, given = solve_laminated_shell(sheet(), **kw), solve_laminated_shell(sheet(), shear_correction_factor=5.0 / 6.0, **kw)
        assert np.array_equal(absent.displacement, given.displacement)


@pytest.mark.parametrize("layers", [sandwich(), carbon(0, 90, 45, thickness=0.05)], ids=["sandwich", "carbon"])
def test_the_paths_start_from_the_linear_answer(layers):
    kw = dict(layers=layers, material_axis=(1.0, 0.0, 0.0), held=dict.fromkeys(SIDES, "clamped"), gauge_pressure=1e3)
    mesh = sheet()

    def largest(displacement):
        return np.linalg.norm(displacement, axis=-1).max()

    linear = largest(solve_laminated_shell(mesh, **kw).displacement)
    assert abs(linear / largest(solve_laminated_shell(mesh, shear_correction_factor=5 / 6, **kw).displacement) - 1) > 1e-3
    path = shell_path.solve_laminated_shell_path(mesh, load_factors=(1e-3,), pressure_load="fixed_direction", **kw)
    assert largest(path.displacement[-1]) * 1e3 == pytest.approx(linear, rel=1e-5)
    discount = solve_progressive_shell(mesh, strengths=STRENGTH, criterion="maximum_stress", matrix_stiffness_retention=0.3,
                                       fiber_stiffness_retention=0.01, step_limit=1, **kw)
    first = discount.steps[0]
    assert first.maximum_displacement / first.load_factor == pytest.approx(linear, rel=1e-9)
    ones = np.ones((2, len(layers)))
    assert _Plies(layers, None).section(ones, ones)[3] == pytest.approx(
        np.broadcast_to(equilibrium_shear_stiffness(layers), (2, 2, 2)), rel=1e-12, abs=1e-6)


def left(layers, *parts):
    """Each ply with its transverse shear stiffness times its part."""
    return np.array([part * _laminate_common.ply_matrices(ply)[1] for ply, part in zip(layers, parts)])


def test_a_failed_ply_takes_the_shear_that_it_carried():
    skin = OrthotropicPly(thickness=1e-3, **CARBON)
    layers = [skin, IsotropicPly(thickness=20e-3, youngs_modulus=70e6, poisson_ratio=0.3), skin]
    whole, shear = equilibrium_shear_stiffness(layers), _laminate_common.damaged_shear(layers)
    assert shear(left(layers, 1, 1, 1)) == pytest.approx(whole, rel=1e-12, abs=1e-6)
    kept = np.diag(shear(left(layers, 0.3, 1, 0.3))) / np.diag(whole)
    assert 1 - kept == pytest.approx([1.28e-4, 1.75e-4], rel=0.02)                       # cracked skins hardly matter
    assert np.diag(shear(left(layers, 1, 1e-3, 1))) / np.diag(whole) == pytest.approx([1.2e-3, 1.2e-3], rel=0.05)   # a lost core does
    layers = carbon(0, 90, 90, 0)
    whole, shear = equilibrium_shear_stiffness(layers), _laminate_common.damaged_shear(layers)
    assert shear(left(layers, *[0.3] * 4)) == pytest.approx(0.3 * whole, rel=1e-12, abs=1e-6)
    inner = np.diag(shear(left(layers, 1, 0, 0, 1))) / np.diag(whole)
    assert inner == pytest.approx([0.2105, 0.0286], rel=2e-3)                         # G of none; too stiff, as documented
    outer = np.diag(shear(left(layers, 0, 1, 1, 0))) / np.diag(whole)
    alone = np.diag(equilibrium_shear_stiffness(carbon(90, 90))) / np.diag(whole)
    assert outer == pytest.approx([0.7895, 0.9714], rel=2e-3) and alone == pytest.approx([0.441, 0.743], rel=2e-3)      # as documented
    outer, inner = (np.linalg.eigvalsh(shear(left(layers, *parts))) for parts in ((0, 1, 1, 0), (1, 0, 0, 1)))
    assert 0.0 < inner.min() < outer.min() < np.linalg.eigvalsh(whole).max()          # one that is gone does not take the others'
    assert np.array_equal(shear(np.zeros((3, 4, 2, 2))), np.zeros((3, 2, 2)))


@pytest.mark.parametrize("layers", [carbon(0, 90, 45), sandwich()], ids=["carbon", "sandwich"])
def test_ply_discount_and_crack_band_lower_it_alike(layers):
    matrix = np.linspace(0.2, 0.8, len(layers))
    damaged = [OrthotropicPly(thickness=p.thickness, youngs_modulus=(p.youngs_modulus[0], p.youngs_modulus[1] * f), poisson_ratio=0.3,
                              shear_modulus=tuple(g * f for g in p.shear_modulus), rotation=p.rotation)
               if hasattr(p, "shear_modulus") else IsotropicPly(thickness=p.thickness, youngs_modulus=p.youngs_modulus * f,
                                                                poisson_ratio=p.poisson_ratio) for p, f in zip(layers, matrix)]
    wanted = _laminate_common.damaged_shear(layers)(left(layers, *matrix))
    assert shell.layer_section(damaged, None, layers)[3] == pytest.approx(wanted, rel=1e-12, abs=1e-6)
    assert abs(wanted[0, 0] / shell.layer_section(damaged, 5 / 6)[3][0, 0] - 1) > 0.01
    assert _Plies(layers, None).section(np.ones((1, len(layers))), matrix[None])[3][0] == pytest.approx(wanted, rel=1e-12, abs=1e-6)


def test_one_material_that_fails_keeps_five_sixths_of_what_is_left():
    layers = carbon(30, 30, 30)
    soft = {**CARBON, "shear_modulus": (5e8, 5e8, 3.5e8)}
    damaged = [layers[0], OrthotropicPly(thickness=2e-3, rotation=np.deg2rad(30), **soft), layers[2]]
    assert np.array_equal(shell.layer_section(damaged, None, layers)[3], shell.layer_section(damaged, 5.0 / 6.0)[3])
    assert not np.allclose(shell.layer_section(damaged, None)[3], shell.layer_section(damaged, 5.0 / 6.0)[3])


def test_the_mesh_estimate_uses_the_layers_own_stiffness():
    layers = sandwich()
    assert np.array_equal(_plate_mesh_error._section(dict(layers=layers))[1], equilibrium_shear_stiffness(layers))
    given = _plate_mesh_error._section(dict(layers=layers, shear_correction_factor=5 / 6))[1]
    assert np.array_equal(given, laminate_stiffness(layers, shear_correction_factor=5 / 6).transverse_shear_stiffness)


@pytest.fixture
def crowded():
    """A pencil K x = lambda G x with 40 factors 1e-7 apart from 1 on, and others above."""
    factors = np.concatenate([1.0 + 1e-7 * np.arange(40), np.linspace(1.01, 5.0, 200)])
    stiffness = sp.diags(np.linspace(1.0, 3.0, len(factors))).tocsr()
    return sp.diags(stiffness.diagonal() / factors).tocsr(), stiffness, factors


def test_counting_brings_the_shift_just_below_the_lowest_load(crowded):
    other, stiffness, factors = crowded
    low = _plate_shell_pencil._just_below(other, stiffness, 1.004)
    assert 0.0 < factors[0] - low <= _plate_shell_pencil.CLOSE * 1.004
    assert _plate_shell_pencil._just_below(other, stiffness, 0.5) is None           # none below


def test_a_first_shift_that_gives_up_is_brought_closer(crowded, monkeypatch):
    other, stiffness, factors = crowded
    beside, shifts = _plate_shell_pencil._beside, []

    def once(other, stiffness, lu, shift, *rest):
        shifts.append(shift)
        return None if len(shifts) == 1 else beside(other, stiffness, lu, shift, *rest)
    monkeypatch.setattr(_plate_shell_pencil, "_beside", once)
    found, _ = _plate_shell_pencil._lowest_shifted(other, stiffness, 1.004, 1, 1e6)
    assert found[0] == pytest.approx(factors[0], rel=1e-9) and shifts[1] > factors[0] * (1 - 2e-7)


def test_buckling_loads_that_crowd_at_the_shear_stiffness_are_found_in_seconds():
    """Hundreds lie within a thousandth of the lowest one, 5e-6 of it apart. The first shift gives up; the search from zero load
    took more than five minutes."""
    skin = IsotropicPly(thickness=0.751580517e-3, youngs_modulus=70e9, poisson_ratio=0.33)
    layers = [skin, IsotropicPly(thickness=15.2136e-3, youngs_modulus=2.3239e6, poisson_ratio=0.3), skin]
    start = time.perf_counter()
    result = plate_shell_buckling.solve_laminated_plate_buckling(
        rectangle_mesh(1.0, 1.78, 32, 32), layers=layers, membrane_force_per_width=(-1.0, 0.0, 0.0),
        supports=dict.fromkeys(SIDES, "simply_supported"))
    assert time.perf_counter() - start < 60.0
    assert result.load_factor[0] == pytest.approx(equilibrium_shear_stiffness(layers)[0, 0], rel=2e-3)
