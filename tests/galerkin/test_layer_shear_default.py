# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Without a shear correction factor every solver of layers takes the shear stiffness from their equilibrium, and one material keeps 5/6."""
import inspect
import time

import numpy as np
import pytest

from galerkin import _laminate_common, laminate_failure, laminated_plate, plate_shell_buckling, plate_shell_modes, shell, shell_path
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


def test_damage_lowers_the_shear_stiffness_as_it_lowers_the_sum():
    layers = carbon(0, 90, 45)
    shear, whole = _laminate_common.damaged_shear(layers), _laminate_common.section(layers, 1.0)[3]
    assert shear(0.25 * whole) == pytest.approx(0.25 * equilibrium_shear_stiffness(layers), rel=1e-12)
    assert np.array_equal(shear(np.zeros((3, 2, 2))), np.zeros((3, 2, 2)))
    gone = np.ones((1, 3))
    gone[0, 1] = 0.0                                             # one ply without any: the others still carry the shear
    left = _Plies(layers, None).section(gone, gone)[3][0]
    assert 0.5 < np.linalg.eigvalsh(left).min() / np.linalg.eigvalsh(equilibrium_shear_stiffness(layers)).min() < 1.0
    given = _Plies(layers, 5 / 6).section(gone, gone)[3][0]
    assert given == pytest.approx(5 / 6 * _laminate_common.section([layers[0], layers[2]], 1.0)[3], rel=1e-12, abs=1e-3)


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
