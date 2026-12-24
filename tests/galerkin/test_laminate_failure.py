# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.laminate_failure: input checks, refusals and the shapes of the results."""
import numpy as np
import pytest

from galerkin.laminate_failure import (CRITERIA, PlyStrength, laminate_ply_stresses, ply_failure, progressive_failure,
                                       recover_ply_stresses)
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, solve_laminated_plate
from galerkin.mesh import rectangle_mesh
from galerkin.shell import planar_shell_mesh, solve_laminated_shell

STRENGTH = dict(longitudinal_tensile_strength=1500e6, longitudinal_compressive_strength=1200e6,
                transverse_tensile_strength=40e6, transverse_compressive_strength=200e6, in_plane_shear_strength=70e6)
PLY = dict(thickness=1e-3, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3e9),
           linear_expansion_coefficient=(0.0, 3e-5))
LAYERS = [OrthotropicPly(**PLY), OrthotropicPly(**PLY, rotation=0.7),
          IsotropicPly(thickness=2e-3, youngs_modulus=70e9, poisson_ratio=0.3, linear_expansion_coefficient=0.0)]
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
    ({"shear_inclination_tension": 2.0, "shear_inclination_compression": 0.3}, "must stay below"),
    ({"shear_inclination_tension": 0.3}, "give both"), ({"shear_inclination_compression": 0.3}, "give both"),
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


LOAD = dict(membrane_force_per_width=[1e5, 0.0, 0.0])
PATH = dict(criterion="maximum_stress", matrix_stiffness_retention=0.3, fiber_stiffness_retention=1e-3)


def test_text_angle_is_refused():
    with pytest.raises(TypeError, match="rotation"):
        OrthotropicPly(**PLY, rotation="45 deg")


@pytest.mark.parametrize("criterion, name", [("hashin", "transverse_shear_strength"), ("puck", "shear_inclination")])
def test_a_criterion_names_the_input_it_lacks(criterion, name):
    s = laminate_ply_stresses(LAYERS, **LOAD)
    with pytest.raises(ValueError, match=name):
        ply_failure(s, PlyStrength(**STRENGTH), criterion=criterion)
    with pytest.raises(ValueError, match=name):
        progressive_failure(LAYERS, PlyStrength(**STRENGTH), **{**PATH, "criterion": criterion}, **LOAD)


def test_failure_refusals():
    s, k = laminate_ply_stresses(LAYERS, **LOAD), PlyStrength(**STRENGTH)
    with pytest.raises(ValueError, match="criterion must be one of"):
        ply_failure(s, k, criterion="tsai")
    with pytest.raises(ValueError, match="strengths must be"):
        ply_failure(s, [k, k], criterion="tsai_hill")
    with pytest.raises(ValueError, match="PlyStresses"):
        ply_failure(s.stress, k, criterion="tsai_hill")


@pytest.mark.parametrize("change, match", [
    ({"matrix_stiffness_retention": None}, "matrix_stiffness_retention is required.*Kaw.*Tuttle"),
    ({"fiber_stiffness_retention": None}, "fiber_stiffness_retention is required"),
    ({"fiber_stiffness_retention": 0.0}, "fiber_stiffness_retention must lie in"),
    ({"matrix_stiffness_retention": 1.5}, "matrix_stiffness_retention must lie in"),
    ({"discount": "all"}, "discount must be"), ({"discount": "ply"}, "has no effect"),
    ({"membrane_force_per_width": None}, "nonzero"), ({"membrane_force_per_width": np.ones((2, 3))}, "one section"),
    ({"temperature_change": np.zeros(2)}, "one section")])
def test_path_refusals(change, match):
    with pytest.raises(ValueError, match=match):
        progressive_failure(LAYERS, PlyStrength(**STRENGTH), **{**PATH, **LOAD, **change})


@pytest.mark.parametrize("criterion", CRITERIA)
def test_result_surface(criterion):
    k = PlyStrength(**STRENGTH, transverse_shear_strength=80e6, shear_inclination_tension=0.3,
                    shear_inclination_compression=0.25)
    f = ply_failure(laminate_ply_stresses(LAYERS, **LOAD), [k, k, k], criterion=criterion)
    assert f.failure_index.shape == f.mechanical_reserve_factor.shape == f.mode.shape == (3, 3)
    assert "thermal stresses are held fixed" in f.scaled_load
    assert bool(f.notes) == (criterion != "maximum_stress")
    assert ("unconservative" in " ".join(f.notes)) == (criterion == "puck")
    assert np.all(np.isnan(f.fracture_angle)) == (criterion != "puck")
    # an isotropic ply takes part in the path; a hot start that has already failed gives load factor 0
    p = progressive_failure(LAYERS, k, **{**PATH, "criterion": criterion}, **LOAD)
    assert 0 < p.first_ply_load_factor <= p.ultimate_load_factor < np.inf
    hot = progressive_failure(LAYERS, k, **{**PATH, "criterion": criterion}, **LOAD, temperature_change=-5000.0)
    assert hot.first_ply_load_factor == 0


def test_a_strength_in_mpa_warns():
    low = PlyStrength(**{k: v / 1e6 for k, v in STRENGTH.items()})
    s = laminate_ply_stresses(LAYERS, **LOAD)
    with pytest.warns(UserWarning, match="longitudinal_tensile_strength.*not given in MPa") as seen:
        ply_failure(s, low, criterion="maximum_stress")
    assert len(seen) == 1 and seen[0].filename == __file__
    with pytest.warns(UserWarning, match="MPa") as seen:
        progressive_failure(LAYERS, low, **PATH, **LOAD)
    assert len(seen) == 1 and seen[0].filename == __file__


def test_ordinary_strengths_do_not_warn(recwarn):
    ply_failure(laminate_ply_stresses(LAYERS, **LOAD), PlyStrength(**STRENGTH), criterion="tsai_wu")
    progressive_failure(LAYERS, PlyStrength(**STRENGTH), **PATH, **LOAD)
    assert not recwarn.list
