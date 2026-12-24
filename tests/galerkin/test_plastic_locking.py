# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plastic_locking against ten-node tetrahedra on the same mesh."""
import numpy as np
import pytest

from galerkin import plastic_locking
from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.plastic_locking import PlasticLocking, estimate_plastic_locking
from galerkin.plasticity3d import solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

STEEL = {"youngs_modulus": 200e9, "poisson_ratio": 0.3, "yield_stress": 250e6}
STEPS = [.25, .5, .75, 1.0]


def held(mesh, sides):
    return {(int(n), c): v for tag, components in sides.items() for n in np.unique(mesh.tagged_faces[tag]) for c, v in components.items()}


def estimate(mesh, sides, solve=solve_j2_plasticity_3d, traction=None, steps=STEPS, **hardening):
    fixed = held(mesh, sides)
    result = solve(mesh, prescribed_displacement=fixed, load_factors=steps, traction=traction, relative_tolerance=1e-8, **STEEL, **hardening)
    return result, estimate_plastic_locking(mesh, displacement=result.displacement_history, load_factors=result.load_factor, prescribed_displacement=fixed,
                                            applied_force=result.applied_force, **STEEL, **hardening,
                                            finite_strain=solve is solve_finite_strain_j2_plasticity_3d)


def pad(cells, squeeze):
    """An eighth of a 40 x 40 x 5 mm pad between rough platens."""
    return box_mesh(.02, .02, .0025, 4, 4, cells), {"x0": {0: 0.0}, "y0": {1: 0.0}, "z0": {2: 0.0},
                                                    "z1": {0: 0.0, 1: 0.0, 2: -squeeze/2}}


@pytest.mark.parametrize("solve", [solve_j2_plasticity_3d, solve_finite_strain_j2_plasticity_3d])
@pytest.mark.parametrize("squeeze, small, low, high", [(1e-5, .93, .93, .98), (2e-5, .85, .80, .90), (3e-5, .75, .72, .84)])
def test_a_pad_between_rough_platens(solve, squeeze, small, low, high):
    """The plastic strain stays below 10 yield strains (0.0125) in all of them. ``small``: the true ratio in small strain."""
    mesh, sides = pad(1, squeeze)
    result, found = estimate(mesh, sides, solve)
    assert result.equivalent_plastic_strain.max() < .0125
    assert low < found.ratio < high and found.ratio <= found.mildest
    if solve is solve_j2_plasticity_3d:
        second = QuadraticMesh3D(mesh)
        true = solve(second, prescribed_displacement=held(second, sides), load_factors=STEPS, relative_tolerance=1e-8, **STEEL)
        force = [np.asarray(r.reaction_force)[np.unique(m.tagged_faces["z1"]), 2].sum() for r, m in ((true, second), (result, mesh))]
        assert force[0]/force[1] == pytest.approx(small, abs=.015)


@pytest.mark.parametrize("solve", [solve_j2_plasticity_3d, solve_finite_strain_j2_plasticity_3d])
def test_a_uniform_state_does_not_lock(solve):
    """Pulled by 30 % on rollers; and cycled with both kinds of hardening."""
    mesh = box_mesh(.04, .01, .01, 4, 1, 1)
    sides = {"x0": {0: 0.0}, "y0": {1: 0.0}, "z0": {2: 0.0}, "x1": {0: .012}}
    assert estimate(mesh, sides, solve, isotropic_hardening_modulus=2e9)[1].ratio == pytest.approx(1.0, abs=1e-3)
    if solve is solve_j2_plasticity_3d:
        sides["x1"] = {0: 2e-4}
        _, found = estimate(mesh, sides, steps=[.5, 1, 0, -1, 0], isotropic_hardening_modulus=1e10, kinematic_hardening_modulus=5e9)
        assert found.ratio == pytest.approx(1.0, abs=1e-6) and found.bound_volume == 0


def test_a_bent_bar_under_a_load():
    """Two cells through: 0.47 of the ten-node deflection."""
    mesh = box_mesh(.1, .01, .01, 20, 2, 2)
    _, found = estimate(mesh, {"x0": {0: 0.0, 1: 0.0, 2: 0.0}}, traction={"x1": np.array([0, 0, -6e6])}, isotropic_hardening_modulus=2e9)
    assert found.ratio == pytest.approx(.5, abs=.05)


def test_cells_without_a_free_node_and_the_bound_on_unknowns(monkeypatch):
    """One cell between two rough platens: the estimate is too mild there, so the share of such cells is given."""
    mesh = box_mesh(.03, .006, .003, 10, 2, 1)
    sides = {"z0": {0: 0.0, 1: 0.0, 2: 0.0}, "z1": {0: 0.0, 1: 0.0, 2: -2e-5}}
    assert estimate(mesh, sides)[1].bound_volume == pytest.approx(1.0)
    monkeypatch.setattr(plastic_locking, "UNKNOWNS", 10)
    assert estimate(mesh, sides)[1] == PlasticLocking(None, None)
