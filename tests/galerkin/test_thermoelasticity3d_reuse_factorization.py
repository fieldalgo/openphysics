# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""reuse_factorization: once an operator keeps a factorization, later solves use it at once."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d


def _layer():
    """A layer held on its lower face and warmed towards its upper one, 19 x 19 x 19 nodes: above 10,000 free
    unknowns, reach 1; its first run converges after more than 50 iterations."""
    mesh = box_mesh(0.01, 0.01, 0.01, 18, 18, 18)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(mesh.nodes[:, 2]) <= 1e-12) for c in range(3)}
    operator = dict(youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held)
    return mesh, operator


def _warm(mesh, rise):
    return 293.15 + rise * mesh.nodes[:, 2] / 0.01 + 0.3 * rise * mesh.nodes[:, 0] / 0.01


THERMAL = dict(stress_free_temperature=293.15, linear_expansion_coefficient=1.2e-5)
FACTORED_AT_ONCE = {"preconditioner": None, "iterations": 0, "factorized": True}


class Asked:
    def __init__(self, *answers):
        self.answers, self.calls = list(answers), []

    def __call__(self, norms, target):
        self.calls.append(len(norms))
        return self.answers[min(len(self.calls), len(self.answers)) - 1]


def test_a_later_solve_uses_the_kept_factorization_at_once_with_the_same_bits():
    mesh, a = _layer()
    asked = Asked(True)
    kept = ThermoelasticOperator3D(mesh, **a, first_pause=(50, Asked(True)))
    at_once = ThermoelasticOperator3D(mesh, **a, first_pause=(50, asked), reuse_factorization=True)
    for operator in (kept, at_once):
        operator.solve(temperature=_warm(mesh, 40.0), **THERMAL)
    expected = kept.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    built = at_once._system.factor._factor
    second = at_once.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    assert asked.calls == [50]                                           # the second solve is not asked
    assert dict(second.solver_path) == FACTORED_AT_ONCE and at_once._system.factor._factor is built
    assert np.array_equal(second.displacement, expected.displacement)    # iterated to 50, then the same factor
    assert np.array_equal(second.stress, expected.stress)


def test_where_the_later_iteration_would_be_accepted_the_answer_moves_within_its_tolerance():
    mesh, a = _layer()
    plain = ThermoelasticOperator3D(mesh, **a, first_pause=(50, Asked(True, False)))
    at_once = ThermoelasticOperator3D(mesh, **a, first_pause=(50, Asked(True, False)), reuse_factorization=True)
    for operator in (plain, at_once):
        operator.solve(temperature=_warm(mesh, 40.0), **THERMAL)
    iterated = plain.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    factored = at_once.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    assert iterated.solver_path["iterations"] > 50 and not iterated.solver_path["factorized"]
    assert dict(factored.solver_path) == FACTORED_AT_ONCE
    alone = solve_thermoelasticity_3d(mesh, temperature=_warm(mesh, 80.0), **THERMAL, **a,
                                      first_pause=(50, Asked(True)))
    assert np.array_equal(factored.displacement, alone.displacement)
    scale = np.abs(iterated.displacement).max()
    assert np.abs(factored.displacement - iterated.displacement).max() <= 1e-8 * scale


def test_without_a_kept_factorization_a_later_solve_iterates_as_before():
    mesh, a = _layer()
    plain = ThermoelasticOperator3D(mesh, **a)
    at_once = ThermoelasticOperator3D(mesh, **a, reuse_factorization=True)
    for operator in (plain, at_once):
        operator.solve(temperature=_warm(mesh, 40.0), **THERMAL)
    expected = plain.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    second = at_once.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    assert not second.solver_path["factorized"] and dict(second.solver_path) == dict(expected.solver_path)
    assert np.array_equal(second.displacement, expected.displacement)


def test_reuse_factorization_is_true_or_false():
    mesh, a = _layer()
    with pytest.raises(TypeError, match="reuse_factorization"):
        ThermoelasticOperator3D(mesh, **a, reuse_factorization=1)
