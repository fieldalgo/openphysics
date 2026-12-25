# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""first_pause with a temperature: one question per solve, at a fixed iteration of its first run, whether to factor."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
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


class Asked:
    def __init__(self, *answers):
        self.answers, self.calls = list(answers), []

    def __call__(self, norms, target):
        self.calls.append(len(norms))
        return self.answers[min(len(self.calls), len(self.answers)) - 1]


def test_going_on_is_the_thermoelastic_iteration_without_the_question():
    mesh, a = _layer()
    plain = solve_thermoelasticity_3d(mesh, temperature=_warm(mesh, 40.0), **THERMAL, **a)
    asked = Asked(False)
    paused = solve_thermoelasticity_3d(mesh, temperature=_warm(mesh, 40.0), **THERMAL, **a, first_pause=(50, asked))
    assert plain.solver_path["iterations"] > 50 and not plain.solver_path["factorized"]
    assert asked.calls == [50] and dict(paused.solver_path) == dict(plain.solver_path)
    assert np.array_equal(paused.displacement, plain.displacement) and np.array_equal(paused.stress, plain.stress)


def test_factoring_at_the_pause_with_a_temperature():
    mesh, a = _layer()
    plain = solve_thermoelasticity_3d(mesh, temperature=_warm(mesh, 40.0), **THERMAL, **a)
    factored = solve_thermoelasticity_3d(mesh, temperature=_warm(mesh, 40.0), **THERMAL, **a,
                                         first_pause=(50, Asked(True)))
    assert dict(factored.solver_path) == {"preconditioner": "diagonal", "iterations": 50, "factorized": True}
    scale = np.abs(plain.displacement).max()
    assert np.abs(factored.displacement - plain.displacement).max() <= 1e-8 * scale


def test_an_operator_asks_at_every_solve_and_keeps_one_factorization():
    mesh, a = _layer()
    asked = Asked(True)
    operator = ThermoelasticOperator3D(mesh, **a, first_pause=(50, asked))
    first = operator.solve(temperature=_warm(mesh, 40.0), **THERMAL)
    built = operator._system.factor._factor
    second = operator.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    assert asked.calls == [50, 50]
    assert dict(first.solver_path) == dict(second.solver_path) == {"preconditioner": "diagonal", "iterations": 50,
                                                                    "factorized": True}
    assert operator._system.factor._factor is built                     # factored once, kept for the second solve
    alone = solve_thermoelasticity_3d(mesh, temperature=_warm(mesh, 80.0), **THERMAL, **a,
                                      first_pause=(50, Asked(True)))
    assert np.array_equal(second.displacement, alone.displacement)


def test_an_answer_is_not_carried_to_the_next_solve():
    mesh, a = _layer()
    plain = ThermoelasticOperator3D(mesh, **a)
    plain.solve(temperature=_warm(mesh, 40.0), **THERMAL)
    expected = plain.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    asked = Asked(True, False)                                          # factor at the first solve, not at the second
    operator = ThermoelasticOperator3D(mesh, **a, first_pause=(50, asked))
    operator.solve(temperature=_warm(mesh, 40.0), **THERMAL)
    second = operator.solve(temperature=_warm(mesh, 80.0), **THERMAL)
    assert asked.calls == [50, 50] and not second.solver_path["factorized"]
    assert dict(second.solver_path) == dict(expected.solver_path)
    assert np.array_equal(second.displacement, expected.displacement)


def test_a_pause_with_a_temperature_is_for_four_node_tetrahedra():
    mesh, a = _layer()
    quadratic = QuadraticMesh3D.from_mesh(box_mesh(0.01, 0.01, 0.01, 2, 2, 2))
    held = {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(quadratic.nodes[:, 2]) <= 1e-12) for c in range(3)}
    with pytest.raises(ValueError, match="Mesh3D"):
        solve_thermoelasticity_3d(quadratic, temperature=np.full(len(quadratic.nodes), 300.0), **THERMAL,
                                  youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held,
                                  first_pause=(50, Asked(True)))
    with pytest.raises(ValueError, match="Mesh3D"):
        ThermoelasticOperator3D(quadratic, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held,
                                first_pause=(50, Asked(True)))
    with pytest.raises(TypeError):
        ThermoelasticOperator3D(mesh, **a, first_pause=(50,))
