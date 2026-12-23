# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.laminate_failure: input checks, refusals and the shapes of the recovered ply stresses."""
import numpy as np
import pytest

from galerkin.laminate_failure import PlyStrength, laminate_ply_stresses, recover_ply_stresses
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, solve_laminated_plate
from galerkin.mesh import rectangle_mesh
from galerkin.shell import planar_shell_mesh, solve_laminated_shell

STRENGTH = dict(longitudinal_tensile_strength=1500e6, longitudinal_compressive_strength=1200e6,
                transverse_tensile_strength=40e6, transverse_compressive_strength=200e6, in_plane_shear_strength=70e6)
PLY = dict(thickness=1e-3, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3e9),
           linear_expansion_coefficient=(0.0, 3e-5))
LAYERS = [OrthotropicPly(**PLY), OrthotropicPly(**PLY, rotation=0.7),
          IsotropicPly(thickness=2e-3, youngs_modulus=70e9, poisson_ratio=0.3)]
SIDES = ("left", "right", "bottom", "top")


@pytest.fixture(scope="module")
def plate():
    return solve_laminated_plate(rectangle_mesh(1.0, 1.0, 2, 2), layers=LAYERS, gauge_pressure=1e3,
                                 supports={s: "clamped" for s in SIDES}, membrane_supports={s: "fixed" for s in SIDES})


@pytest.fixture(scope="module")
def shell():
    return solve_laminated_shell(planar_shell_mesh(rectangle_mesh(1.0, 1.0, 2, 2)), layers=LAYERS,
                                 material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e3, held={s: "clamped" for s in SIDES})


@pytest.mark.parametrize("name", list(STRENGTH))
@pytest.mark.parametrize("bad", [0.0, -1.0, np.nan, np.inf, [1.0, 2.0]])
def test_strengths_are_positive_numbers(name, bad):
    with pytest.raises(ValueError, match=name):
        PlyStrength(**{**STRENGTH, name: bad})


@pytest.mark.parametrize("name", list(STRENGTH))
def test_every_basic_strength_is_required(name):
    with pytest.raises(TypeError, match=name):
        PlyStrength(**{k: v for k, v in STRENGTH.items() if k != name})


@pytest.mark.parametrize("extra, match", [
    ({"tsai_wu_interaction": 1.0}, "tsai_wu_interaction"), ({"tsai_wu_interaction": -1.0}, "tsai_wu_interaction"),
    ({"tsai_wu_interaction": np.nan}, "tsai_wu_interaction"), ({"transverse_shear_strength": 0.0}, "transverse_shear"),
    ({"shear_inclination_tension": -0.3}, "shear_inclination_tension"),
    ({"shear_inclination_tension": 2.0}, "must stay below"),
    ({"shear_inclination_compression": np.inf}, "shear_inclination_compression")])
def test_optional_values_are_checked(extra, match):
    with pytest.raises(ValueError, match=match):
        PlyStrength(**STRENGTH, **extra)


def test_optional_values_are_never_assumed():
    s = PlyStrength(**STRENGTH)
    assert (s.transverse_shear_strength, s.shear_inclination_tension, s.shear_inclination_compression) == (None,) * 3


@pytest.mark.parametrize("layers", [[], "ply", None, [1.0]])
def test_layers_are_plies(layers):
    with pytest.raises(ValueError, match="layers"):
        laminate_ply_stresses(layers, membrane_force_per_width=[1.0, 0.0, 0.0])


@pytest.mark.parametrize("kw, match", [
    ({"membrane_force_per_width": [1.0, 0.0]}, "length 3"), ({"moment_per_width": 1.0}, "length 3"),
    ({"moment_per_width": [np.nan, 0.0, 0.0]}, "finite"), ({"temperature_change": np.inf}, "finite"),
    ({"temperature_change": lambda p: p}, "callable"),
    ({"membrane_force_per_width": np.zeros((4, 3)), "temperature_change": np.zeros(5)}, "matching")])
def test_section_loads_are_checked(kw, match):
    with pytest.raises(ValueError, match=match):
        laminate_ply_stresses(LAYERS, **kw)


@pytest.mark.parametrize("shape", [(), (4,), (2, 4)])
def test_shapes_and_units(shape):
    r = laminate_ply_stresses(LAYERS, membrane_force_per_width=np.ones((*shape, 3)), temperature_change=-100.0)
    assert r.stress.shape == r.mechanical_stress.shape == r.thermal_stress.shape == (*shape, 3, 3, 3)
    assert np.array_equal(r.stress, r.mechanical_stress + r.thermal_stress)
    assert np.allclose(r.position, 1e-3 * np.array([[-2, -1.5, -1], [-1, -0.5, 0], [0, 1, 2]]), rtol=0, atol=1e-18)
    assert r.units["stress"] == "Pa" and r.units["position"] == "m"


def test_recovery_takes_solver_results(plate, shell):
    assert recover_ply_stresses(plate, LAYERS).stress.shape == (len(plate.curvature), 3, 3, 3)
    assert recover_ply_stresses(shell, LAYERS, material_axis=(1.0, 0.0, 0.0)).stress.shape == (len(shell.frame), 3, 3, 3)


def test_recovery_refusals(plate, shell):
    with pytest.raises(ValueError, match="needs the material_axis"):
        recover_ply_stresses(shell, LAYERS)
    with pytest.raises(ValueError, match="normal to a facet"):
        recover_ply_stresses(shell, LAYERS, material_axis=(0.0, 0.0, 1.0))
    with pytest.raises(ValueError, match="belongs to shells"):
        recover_ply_stresses(plate, LAYERS, material_axis=(1.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="LaminatedPlateResult or ShellResult"):
        recover_ply_stresses(object(), LAYERS)
    with pytest.raises(ValueError, match="one value per triangle"):
        recover_ply_stresses(plate, LAYERS, temperature_change=[1.0, 2.0])
