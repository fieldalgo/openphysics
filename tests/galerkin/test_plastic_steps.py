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


def estimate(mesh, result, material, fixed, **cases):
    return estimate_load_step_error(mesh, displacement=result.displacement_history, load_factors=result.load_factor,
                                    applied_force=result.applied_force, prescribed_displacement=fixed, **material, **cases)


def bar(steps):
    mesh = box_mesh(.04, .01, .01, 4, 1, 1)
    return mesh, held(mesh, {"x0": {0: 0.0}, "y0": {1: 0.0}, "z0": {2: 0.0}}), [(k + 1)/steps for k in range(steps)]


@pytest.mark.parametrize("steps, low, high", [(5, .18, .25), (20, .05, .09)])
def test_a_bar_of_nonlinear_hardening(steps, low, high):
    mesh, fixed, factors = bar(steps)
    pull = {"traction": {"x1": np.array([380e6, 0.0, 0.0])}, "prescribed_displacement": fixed}
    coarse, fine = (solve_chaboche_plasticity_3d(mesh, load_factors=f, **pull, **CHABOCHE) for f in (factors, finer(factors, 16)))
    found = estimate(mesh, coarse, CHABOCHE, fixed)
    true = np.abs(fine.displacement - coarse.displacement).max()/np.abs(coarse.displacement).max()
    assert low < found.displacement < high and .9 < found.displacement/true < 1.6
    assert found.reaction < 1e-3                             # statics gives the reactions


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
    found = estimate(mesh, coarse, material, supports, load_cases=cases)
    true = np.linalg.norm(fine.reaction_force - coarse.reaction_force)/max(map(np.linalg.norm, coarse.reaction_force_history))
    assert true > .03 and .75 < found.reaction/true < 1.4
    assert found.largest == max(found.displacement, found.reaction)


@pytest.mark.parametrize("model", SOLVERS)
def test_a_path_that_turns_back_in_one_step(model):
    """The yielding spreads within the steps, which a straight strain path between their ends does not show."""
    solve, material = SOLVERS[model]
    mesh = box_mesh(.01, .01, .01, 2, 2, 2)
    fixed = held(mesh, {"x0": {0: 0.0, 1: 0.0, 2: 0.0}, "x1": {1: 2e-4}})
    coarse, fine = (solve(mesh, load_factors=f, prescribed_displacement=fixed, relative_tolerance=1e-9, **material) for f in ([1.0, -.5], finer([1.0, -.5], 16)))
    found = estimate(mesh, coarse, material, fixed)
    true = np.linalg.norm(fine.reaction_force - coarse.reaction_force)/max(map(np.linalg.norm, coarse.reaction_force_history))
    print(f"{model}: true {true:.3f}, estimate {found.reaction:.3f}")
    assert abs(found.reaction - true) < max(.4*true, .01)


def test_a_yield_late_in_the_only_step():
    """At the last factor alone the bar yields: half of the step says nothing, half of its plastic part does."""
    mesh, fixed, _ = bar(1)
    pull = {"traction": {"x1": np.array([265e6, 0.0, 0.0])}, "prescribed_displacement": fixed}
    material = {**CHABOCHE, "back_stress_modulus": [200e9], "back_stress_recovery": [8000.0]}
    coarse, fine = (solve_chaboche_plasticity_3d(mesh, load_factors=f, **pull, **material) for f in ([1.0], finer([1.0], 64)))
    found = estimate(mesh, coarse, material, fixed)
    true = np.abs(fine.displacement - coarse.displacement).max()/np.abs(coarse.displacement).max()
    print(f"true {true:.3f}, estimate {found.displacement:.3f}")
    assert true > .01 and .5 < found.displacement/true < 1.6


def test_a_straight_path_of_linear_hardening_has_no_error():
    mesh, fixed, factors = bar(2)
    fixed.update(held(mesh, {"x1": {0: 4e-4}}))
    result = solve_j2_plasticity_3d(mesh, prescribed_displacement=fixed, load_factors=factors, **STEEL)
    assert result.equivalent_plastic_strain.min() > 1e-3
    assert estimate(mesh, result, STEEL, fixed).largest < 1e-9


def test_a_singular_tangent_gives_no_estimate(monkeypatch):
    from galerkin import plastic_steps

    def singular(matrix):
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(plastic_steps, "splu", singular)
    mesh, fixed, factors = bar(3)
    result = solve_chaboche_plasticity_3d(mesh, prescribed_displacement=fixed, load_factors=factors, traction={"x1": np.array([380e6, 0, 0])}, **CHABOCHE)
    found = estimate(mesh, result, CHABOCHE, fixed)
    assert found == LoadStepError(None, None) and found.largest is None


def test_refusals():
    mesh, fixed, _ = bar(1)
    given = dict(prescribed_displacement=fixed, applied_force=np.zeros_like(mesh.nodes), **STEEL)
    still = np.zeros((1, len(mesh.nodes), 3))
    with pytest.raises(ValueError, match="one \\(N, 3\\) displacement per load factor"):
        estimate_load_step_error(mesh, displacement=np.zeros((1, 3, 3)), load_factors=[1.0], **given)
    with pytest.raises(ValueError, match="load_cases must map"):
        estimate_load_step_error(mesh, displacement=still, load_factors=[1.0], load_cases=[1], **given)
    with pytest.raises(ValueError, match="one column for each of the load_cases"):
        estimate_load_step_error(mesh, displacement=still, load_factors=[1.0, 2.0], **given)
