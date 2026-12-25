# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""first_pause: one question, at a fixed iteration of an elastic system's first run, whether to factor there."""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh


def _held_on(mesh, axis, value=0.0):
    return {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(mesh.nodes[:, axis] - value) <= 1e-12) for c in range(3)}


def _layer(nu=0.3):
    """A layer held on its large face, 19 x 19 x 19 nodes: above 10,000 free unknowns, reach 1. Its first run at
    Poisson ratio 0.3 converges after about 300 iterations; at 0.4999 it does not converge."""
    mesh = box_mesh(0.01, 0.01, 0.01, 18, 18, 18)
    return mesh, dict(youngs_modulus=2e11, poisson_ratio=nu, prescribed_displacement=_held_on(mesh, 2),
                      traction={"z1": np.array([1e6, 0.0, -2e6])})


class Asked:
    def __init__(self, answer):
        self.answer, self.calls = answer, []

    def __call__(self, norms, target):
        self.calls.append((len(norms), norms[0], norms[-1], target))
        return self.answer


def test_going_on_is_the_iteration_without_the_question():
    mesh, a = _layer()
    plain = solve_elasticity_3d(mesh, **a)
    asked = Asked(False)
    paused = solve_elasticity_3d(mesh, **a, first_pause=(50, asked))
    assert plain.solver_path["iterations"] > 50 and not plain.solver_path["factorized"]
    assert dict(paused.solver_path) == dict(plain.solver_path)
    assert np.array_equal(paused.displacement, plain.displacement) and np.array_equal(paused.stress, plain.stress)
    (count, first, last, target), = asked.calls
    assert count == 50 and target > 0 and first > last > target


def test_factoring_at_the_pause_is_the_factorization():
    mesh, a = _layer()
    plain = solve_elasticity_3d(mesh, **a)
    factored = solve_elasticity_3d(mesh, **a, first_pause=(50, Asked(True)))
    assert dict(factored.solver_path) == {"preconditioner": "diagonal", "iterations": 50, "factorized": True}
    scale = np.abs(plain.displacement).max()
    assert np.abs(factored.displacement - plain.displacement).max() <= 1e-8 * scale


def test_no_question_where_the_run_ends_first_or_nothing_is_iterated():
    mesh, a = _layer()
    plain = solve_elasticity_3d(mesh, **a)
    late = Asked(True)
    out = solve_elasticity_3d(mesh, **a, first_pause=(10 ** 6, late))
    assert late.calls == [] and np.array_equal(out.displacement, plain.displacement)
    bar = box_mesh(0.1, 0.01, 0.01, 80, 8, 8)                   # a cantilever, reach 10: factored at once
    b = dict(youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=_held_on(bar, 0),
             traction={"x1": np.array([0.0, 0.0, -1e5])})
    far = Asked(True)
    out = solve_elasticity_3d(bar, **b, first_pause=(5, far))
    assert far.calls == [] and out.solver_path["iterations"] == 0 and out.solver_path["factorized"]
    alone = Asked(True)
    out = solve_elasticity_3d(mesh, **a, direct_fallback=False, first_pause=(50, alone))
    assert alone.calls == [] and np.array_equal(out.displacement, plain.displacement)


def test_factoring_at_the_pause_comes_before_amg():
    pytest.importorskip("pyamg")
    mesh, a = _layer(nu=0.4999)
    out = solve_elasticity_3d(mesh, **a, preconditioner="diagonal_then_amg", first_pause=(40, Asked(True)))
    assert out.solver_path["iterations"] == 40 and out.solver_path["factorized"]
    assert out.solver_path["preconditioner"] == "diagonal"


@pytest.mark.parametrize("value, error", [((0, Asked(True)), ValueError), ((True, Asked(True)), ValueError),
                                          ((10, None), TypeError), (10, TypeError), ((10,), TypeError)])
def test_a_pause_is_a_whole_number_and_a_question(value, error):
    mesh, a = _layer()
    with pytest.raises(error):
        solve_elasticity_3d(mesh, **a, first_pause=value)


def test_a_pause_is_for_four_node_tetrahedra():
    from galerkin import QuadraticMesh3D
    mesh, a = _layer()
    with pytest.raises(ValueError, match="Mesh3D"):
        solve_elasticity_3d(QuadraticMesh3D.from_mesh(mesh), **a, first_pause=(10, Asked(True)))
