# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``before_factorization`` of a ten-node elastic solve, the count of a Cholesky factorization's numbers, and the memory a refused
Cholesky factor gives back before the general factorization (galerkin._elasticity3d, _elimination, core.cholesky, core.heap)."""
import tracemalloc

import numpy as np
import pytest
from scipy import sparse

from galerkin import QuadraticMesh3D, _elasticity3d as e3, _elimination, _spd_solve as spd, buckling3d
from galerkin.core import heap
from galerkin.core.cholesky import CholeskyFactor, Fronts
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.kernels import node_factor_counts
from galerkin.mesh3d import box_mesh
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

LOAD = dict(youngs_modulus=2e11, poisson_ratio=0.3, body_force_density=(0.0, 3e4, -7.8e4))


def bar(length=0.05, cells=(20, 5, 5)):
    """A ten-node bar of 10 mm square held on x = 0: 13,068 free unknowns and a reach of 5 (above 3.5: factored at once)."""
    mesh = QuadraticMesh3D.from_mesh(box_mesh(length, 0.01, 0.01, *cells))
    held = np.flatnonzero(np.asarray(mesh.nodes)[:, 0] == 0.0)
    return mesh, {(int(n), c): 0.0 for n in held for c in range(3)}


@pytest.fixture
def dense(monkeypatch):
    """Dense fronts from the smallest section on, so that a small mesh takes them; the list of what was factored."""
    seen, factor, general = [], Fronts.factor, e3._scipy_splu
    monkeypatch.setattr(e3, "DEFINITE_COUPLINGS", 0)
    monkeypatch.setattr(Fronts, "factor", lambda self, matrix: seen.append("Cholesky") or factor(self, matrix))
    monkeypatch.setattr(e3, "_scipy_splu", lambda *a, **k: seen.append("general") or general(*a, **k))
    return seen


def refuse(monkeypatch):
    monkeypatch.setattr(_elimination, "NEAR_SINGULAR", 1.0)


def same(a, b):
    return all(np.array_equal(getattr(a, k), getattr(b, k)) for k in ("displacement", "strain", "stress", "reaction_force"))


def test_a_factorization_that_may_begin_keeps_its_bits(dense):
    mesh, held = bar()
    asked = []
    plain = solve_elasticity_3d(mesh, prescribed_displacement=held, **LOAD)
    given = solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: asked.append(n), **LOAD)
    assert dense == ["Cholesky", "Cholesky"] and asked == [3 * mesh.num_nodes - len(held)] and asked[0] > spd.ITERATIVE_ABOVE
    assert same(plain, given) and dict(given.solver_path) == dict(plain.solver_path) and given.solver_path["factorized"]


def test_a_body_that_reaches_far_is_iterated_where_the_factorization_may_not_begin(dense):
    mesh, held = bar()
    alone = solve_elasticity_3d(mesh, prescribed_displacement=held, direct_fallback=False, **LOAD)
    given = solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: False, **LOAD)
    assert dense == [] and same(alone, given) and not given.solver_path["factorized"]


def test_a_refused_cholesky_factor_is_followed_by_the_iteration_and_then_by_the_general_factor(dense, monkeypatch):
    mesh, held = bar()
    alone = solve_elasticity_3d(mesh, prescribed_displacement=held, direct_fallback=False, **LOAD)
    refuse(monkeypatch)
    given = solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: True, **LOAD)
    assert dense == ["Cholesky"] and not given.solver_path["factorized"]
    assert np.max(np.abs(given.displacement - alone.displacement)) <= 1e-9 * np.max(np.abs(alone.displacement))
    # an iteration that is not accepted either: the general factor, and no second Cholesky factor or question
    dense.clear()
    asked = []
    former = solve_elasticity_3d(mesh, prescribed_displacement=held, **LOAD)
    assert dense == ["Cholesky", "general"]
    dense.clear()
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 3)
    last = solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: asked.append(n), **LOAD)
    assert dense == ["Cholesky", "general"] and len(asked) == 1 and last.solver_path["factorized"] and same(last, former)


def test_after_a_failed_iteration_the_question_comes_before_the_cholesky_factor(dense, monkeypatch):
    mesh, held = bar(0.02, (10, 6, 6))                                 # a reach of 2: iterated first
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 3)
    plain = solve_elasticity_3d(mesh, prescribed_displacement=held, **LOAD)
    assert dense == ["Cholesky"]
    assert same(plain, solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: True, **LOAD))
    dense.clear()
    with pytest.raises(ValueError, match="iteration was not accepted .* direct_fallback is off, so nothing was factored"):
        solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: False, **LOAD)
    assert dense == []
    refuse(monkeypatch)
    solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: True, **LOAD)
    assert dense == ["Cholesky", "general"]


def test_a_mesh_too_thin_for_dense_fronts_is_factored_as_without_the_question(monkeypatch):
    """At the default limit of couplings this bar has too few: SuperLU's factor is the only one, not a refusal's."""
    mesh, held = bar()
    plain = solve_elasticity_3d(mesh, prescribed_displacement=held, **LOAD)
    given = solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=lambda n: True, **LOAD)
    assert same(plain, given) and given.solver_path["factorized"] and not given.solver_path["iterations"]


def test_the_question_with_a_temperature_and_where_it_does_not_belong(dense):
    mesh, held = bar()
    heat = dict(youngs_modulus=2e11, poisson_ratio=0.3, linear_expansion_coefficient=1.2e-5, stress_free_temperature=300.0,
                temperature=np.linspace(300.0, 400.0, mesh.num_nodes), prescribed_displacement=held)
    asked = []
    given = solve_thermoelasticity_3d(mesh, before_factorization=lambda n: asked.append(n), **heat)
    assert len(asked) == 1 and same(given, solve_thermoelasticity_3d(mesh, **heat))
    with pytest.raises(TypeError, match="before_factorization must be None or a callable"):
        solve_elasticity_3d(mesh, prescribed_displacement=held, before_factorization=True, **LOAD)
    with pytest.raises(ValueError, match="before_factorization is for ten-node tetrahedra"):
        solve_elasticity_3d(mesh.linear_mesh, prescribed_displacement=held, before_factorization=lambda n: True, **LOAD)


def matrix_of(cells):
    mesh = box_mesh(1.0, 1.0, 1.0, *cells)
    return mesh, (buckling3d.elastic_stiffness(mesh, 1.0, 0.3) + sparse.eye_array(3 * mesh.num_nodes)).tocsc()


def test_the_numbers_of_the_fronts_are_what_the_factorization_holds():
    """tracemalloc sees NumPy's arrays: what a factorization keeps is the stored blocks, and the largest sum of what it makes is
    the count with a few per cent for its shorter-lived copies: within the 8.9 bytes per number that Studio's bound of its
    memory takes (simcase.studio.cad_fill)."""
    mesh, matrix = matrix_of((12, 12, 12))
    fronts = Fronts(matrix, mesh.nodes[np.arange(matrix.shape[0]) // 3], np.arange(matrix.shape[0]) // 3)
    stored, held = fronts.numbers()
    values = matrix.data[fronts.standing]
    tracemalloc.start()
    steps = CholeskyFactor._eliminated(fronts, values)
    kept, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert stored == sum(d.size + (0 if b is None else b.size) for _at, d, b, _rows in steps)
    assert kept == pytest.approx(8 * stored, rel=0.02)
    assert 0.95 * 8 * held <= peak <= 8.9 * held


def test_the_count_on_the_nodes_is_that_of_the_elastic_matrix(monkeypatch):
    mesh, matrix = matrix_of((6, 5, 4))
    owner = np.arange(matrix.shape[0]) // 3
    size = mesh.num_nodes
    graph = sparse.csc_matrix((np.ones(matrix.nnz), (owner[matrix.indices], owner[np.repeat(np.arange(3 * size), np.diff(matrix.indptr))])),
                              shape=(size, size))
    graph.sum_duplicates()
    assert node_factor_counts(graph, mesh.nodes) is None              # too few couplings for dense fronts
    monkeypatch.setattr(_elimination, "DEFINITE_COUPLINGS", 0)
    counts = node_factor_counts(graph, mesh.nodes)
    assert counts["numbers"] == Fronts(matrix, mesh.nodes[owner], owner).numbers()[1]
    assert counts["matrix_entries"] == 9 * graph.nnz >= matrix.nnz


def test_a_refused_factor_leaves_no_fronts_and_the_same_general_factor(dense, monkeypatch):
    mesh, held = bar()
    given_back, former = [], heap.give_back
    refuse(monkeypatch)
    monkeypatch.setattr(_elimination, "give_back", lambda: given_back.append(former()))
    released = solve_elasticity_3d(mesh, prescribed_displacement=held, **LOAD)
    monkeypatch.setattr(_elimination.Elimination, "release", lambda self: None)
    assert same(released, solve_elasticity_3d(mesh, prescribed_displacement=held, **LOAD))
    assert len(given_back) == 1


@pytest.mark.parametrize("platform", ["linux", "darwin", "win32", "sunos5"])
def test_a_system_without_the_call_changes_nothing(platform, monkeypatch):
    """glibc, macOS and Windows have a call each; on any other C library (musl) there is none, and nothing happens."""
    import ctypes

    class Bare:
        def __init__(self, name):
            pass
    monkeypatch.setattr(ctypes, "CDLL", Bare)
    monkeypatch.setattr(heap.sys, "platform", platform)
    assert heap.give_back() is False

    def absent(name):
        raise OSError("no such library")
    monkeypatch.setattr(ctypes, "CDLL", absent)
    assert heap.give_back() is False
