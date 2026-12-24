# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plastic_steps against the same solve with finer steps."""
import numpy as np
import pytest

from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.mesh3d import box_mesh
from galerkin.plastic_steps import LoadStepError, estimate_load_step_error
from galerkin.plasticity3d import solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

ELASTIC = {"youngs_modulus": 200e9, "poisson_ratio": .3}
STEEL = {**ELASTIC, "yield_stress": 250e6, "isotropic_hardening_modulus": 2e9}
CHABOCHE = {**ELASTIC, "yield_stress": 250e6, "back_stress_modulus": [60e9, 5e9], "back_stress_recovery": [400.0, 50.0]}
ROCK = {**ELASTIC, "friction_angle": np.radians(30), "dilation_angle": np.radians(10), "cohesion": 100e6}
SOLVERS = {"j2": (solve_j2_plasticity_3d, STEEL), "chaboche": (solve_chaboche_plasticity_3d, CHABOCHE),
           "drucker_prager": (solve_drucker_prager_3d, ROCK)}


def held(mesh, sides):
    return {(int(n), c): v for tag, components in sides.items() for n in np.unique(mesh.tagged_faces[tag]) for c, v in components.items()}


def finer(factors, parts):
    return [a + (b - a)*k/parts for a, b in zip([0, *factors], factors) for k in range(1, parts + 1)]


def bar(steps):
    mesh = box_mesh(.04, .01, .01, 4, 1, 1)
    return mesh, held(mesh, {"x0": {0: 0.0}, "y0": {1: 0.0}, "z0": {2: 0.0}}), [(k + 1)/steps for k in range(steps)]


@pytest.mark.parametrize("steps, low, high", [(5, .22, .33), (20, .05, .09)])
def test_a_bar_of_nonlinear_hardening(steps, low, high):
    mesh, fixed, factors = bar(steps)
    pull = {"traction": {"x1": np.array([380e6, 0.0, 0.0])}, "prescribed_displacement": fixed}
    coarse, fine = (solve_chaboche_plasticity_3d(mesh, load_factors=f, **pull, **CHABOCHE) for f in (factors, finer(factors, 16)))
    found = estimate_load_step_error(mesh, displacement=coarse.displacement_history, prescribed_displacement=fixed, **CHABOCHE)
    true = np.abs(fine.displacement - coarse.displacement).max()/np.abs(coarse.displacement).max()
    assert low < found.displacement < high and .9 < found.displacement/true < 1.6
    assert found.reaction < 1e-9                             # statics gives the reactions


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("model", SOLVERS)
def test_a_cube_pulled_then_sheared(model, order):
    solve, material = SOLVERS[model]
    mesh = box_mesh(.01, .01, .01, 2, 2, 2)
    mesh = mesh if order == 1 else QuadraticMesh3D(mesh)
    supports = held(mesh, {"x0": {0: 0.0, 1: 0.0, 2: 0.0}})
    cases = {"pull": {"prescribed_displacement": held(mesh, {"x1": {0: 5e-5}})}, "shear": {"prescribed_displacement": held(mesh, {"x1": {1: 1e-4}})}}
    paths = {"pull": [.5, 1, 1, 1], "shear": [0, 0, .5, 1]}
    given = dict(prescribed_displacement=supports, load_cases=cases, **material)
    coarse, fine = (solve(mesh, load_factors=f, relative_tolerance=1e-9, **given) for f in (paths, {k: finer(v, 8) for k, v in paths.items()}))
    found = estimate_load_step_error(mesh, displacement=coarse.displacement_history, **given)
    true = np.linalg.norm(fine.reaction_force - coarse.reaction_force)/max(map(np.linalg.norm, coarse.reaction_force_history))
    assert true > .03 and .5 < found.reaction/true < 1.4
    assert found.largest == max(found.displacement, found.reaction)


def test_a_straight_path_of_linear_hardening_has_no_error():
    mesh, fixed, factors = bar(2)
    fixed.update(held(mesh, {"x1": {0: 4e-4}}))
    result = solve_j2_plasticity_3d(mesh, prescribed_displacement=fixed, load_factors=factors, **STEEL)
    assert result.equivalent_plastic_strain.min() > 1e-3
    assert estimate_load_step_error(mesh, displacement=result.displacement_history, prescribed_displacement=fixed, **STEEL).largest < 1e-9


def test_a_singular_tangent_gives_no_estimate(monkeypatch):
    from galerkin import plastic_steps

    def singular(matrix):
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(plastic_steps, "splu", singular)
    mesh, fixed, factors = bar(3)
    result = solve_chaboche_plasticity_3d(mesh, prescribed_displacement=fixed, load_factors=factors, traction={"x1": np.array([380e6, 0, 0])}, **CHABOCHE)
    found = estimate_load_step_error(mesh, displacement=result.displacement_history, prescribed_displacement=fixed, **CHABOCHE)
    assert found == LoadStepError(None, None) and found.largest is None


def test_refusals():
    mesh, fixed, _ = bar(1)
    with pytest.raises(ValueError, match="one \\(N, 3\\) displacement per load factor"):
        estimate_load_step_error(mesh, displacement=np.zeros((1, 3, 3)), prescribed_displacement=fixed, **STEEL)
    with pytest.raises(ValueError, match="load_cases must map"):
        estimate_load_step_error(mesh, displacement=np.zeros((1, len(mesh.nodes), 3)), prescribed_displacement=fixed, load_cases=[1], **STEEL)
