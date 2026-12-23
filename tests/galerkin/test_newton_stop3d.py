# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nonlinear 3D solids whose residual stalls at the rounding of the displacements: accepted by the correction left.

From a length/thickness of 200 on, the free residual of a ten-node bar stays above 1e-10 of its loads whatever is
done, while the displacement is right to many digits. The rule must take those answers and no others.
"""
import itertools

import numpy as np
import pytest

from galerkin import _newton_stop, _plasticity3d_common
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d
from galerkin.hyperelasticity3d import MooneyRivlin, Ogden, StVenantKirchhoff, solve_hyperelastic_3d
from galerkin.mesh3d import Mesh3D
from galerkin.plasticity3d import PlasticityConvergenceError, solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU = 2.1e11, 0.3
WEIGHT = [0.0, 0.0, -7.7e4]


def bar(ratio, cells=40):
    """A 1 m cantilever of square section 1/ratio, one cell of ten-node tetrahedra across, and its supports."""
    square = np.array([(b, c) for b in (0.0, 1.0) for c in (0.0, 1.0)]) / ratio
    nodes = np.array([(x, *corner) for x in np.linspace(0, 1, cells + 1) for corner in square])
    tets = []
    for i in range(cells):
        for order in itertools.permutations(range(3)):
            step, tet = [0, 0, 0], [4 * i]
            for axis in order:
                step[axis] = 1
                tet.append(4 * (i + step[0]) + 2 * step[1] + step[2])
            if np.linalg.det(nodes[tet[1:]] - nodes[tet[0]]) < 0:
                tet[1], tet[2] = tet[2], tet[1]
            tets.append(tet)
    mesh = QuadraticMesh3D(Mesh3D(nodes=nodes, tets=np.array(tets)))
    return mesh, {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0) for c in range(3)}


SOLVERS = {
    "j2": lambda mesh, **k: solve_j2_plasticity_3d(mesh, yield_stress=1e13, load_factors=[1.0], **k),
    "chaboche": lambda mesh, **k: solve_chaboche_plasticity_3d(
        mesh, yield_stress=1e13, back_stress_modulus=[1e10], back_stress_recovery=[100.0], load_factors=[1.0], **k),
    "drucker-prager": lambda mesh, **k: solve_drucker_prager_3d(
        mesh, friction_angle=0.5, dilation_angle=0.3, cohesion=1e13, load_factors=[1.0], **k),
    "finite-strain": lambda mesh, **k: solve_finite_strain_j2_plasticity_3d(
        mesh, yield_stress=1e13, load_factors=[1.0], mean_dilatation=False, **k),
    "neo-hookean": lambda mesh, **k: solve_hyperelastic_3d(mesh, load_steps=1, **k),
    "mooney-rivlin": lambda mesh, **k: solve_hyperelastic_3d(mesh, load_steps=1, model=MooneyRivlin(c01_fraction=0.4), **k),
    "ogden": lambda mesh, **k: solve_hyperelastic_3d(mesh, load_steps=1, model=Ogden(((1.0, 1.3), (-0.5, -2.0))), **k),
    "st-venant-kirchhoff": lambda mesh, **k: solve_hyperelastic_3d(mesh, load_steps=1, model=StVenantKirchhoff(), **k),
}


@pytest.mark.parametrize("name", list(SOLVERS))
@pytest.mark.parametrize("ratio", [300, 1000])
def test_a_slender_bar_is_solved_and_says_how_well(name, ratio):
    mesh, held = bar(ratio)
    # a load so small that every law is linear elasticity
    inputs = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held,
                  body_force_density=[0.0, 0.0, -7.7e4 * 1e-12])
    result = SOLVERS[name](mesh, **inputs)
    displacement, strain = result.stopping_correction_history[-1]
    assert displacement <= 1e-6 and strain <= 1e-4
    linear = solve_elasticity_3d(mesh, **inputs).displacement
    error = np.abs(result.displacement - linear).max() / np.abs(linear).max()
    assert error <= 1e-9 + 10 * displacement


def test_a_step_that_meets_the_tolerance_is_not_measured():
    mesh, held = bar(20)
    result = SOLVERS["j2"](mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held, body_force_density=WEIGHT)
    assert result.stopping_correction_history == ((),)


def test_a_residual_stalled_above_rounding_is_refused(monkeypatch):
    # Forces with a random part of 1e-6 of the loads stall far above rounding in a bar this short, although the
    # correction they ask for is small: only the level of the residual tells it from a converged one.
    mesh, held = bar(20)
    inputs = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held, body_force_density=WEIGHT)
    internal, random = _plasticity3d_common._Body.internal, np.random.default_rng(0)

    def noisy(self, u, state, *, tangent=False):
        force, *rest = internal(self, u, state, tangent=tangent)
        size = 1e-6 * np.linalg.norm(self.applied) / np.sqrt(self.size)
        return (force + size * random.normal(size=self.size), *rest)
    monkeypatch.setattr(_plasticity3d_common._Body, "internal", noisy)
    with pytest.raises(PlasticityConvergenceError):
        SOLVERS["j2"](mesh, **inputs)
    monkeypatch.setattr(_newton_stop, "ROUNDING_RESIDUAL", np.inf)
    assert SOLVERS["j2"](mesh, **inputs).stopping_correction_history[-1]


def test_a_load_beyond_collapse_is_refused():
    # Perfect plasticity. This coarse mesh, one cell across, carries more than the collapse load of beam theory.
    ratio, yield_stress = 200, 2.5e8
    mesh, held = bar(ratio, cells=8)
    beam = yield_stress / ratio / 2
    solve = lambda factor: solve_j2_plasticity_3d(  # noqa: E731
        mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=yield_stress, load_factors=[1.0], iteration_limit=8,
        prescribed_displacement=held, body_force_density=[0.0, 0.0, -factor * beam])
    assert np.max(solve(1.3).equivalent_plastic_strain) > 0
    with pytest.raises(PlasticityConvergenceError):
        solve(8.0)


def test_slow_steps_counts_back_to_the_last_halving():
    assert _newton_stop.slow_steps([8.0, 1.0, 0.9, 0.8, 0.7]) == 3
    assert _newton_stop.slow_steps([8.0, 7.0, 3.0]) == 0
    assert _newton_stop.slow_steps([8.0]) == 0
