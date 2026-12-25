# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The dense fronts that factor the elastic matrix of hexahedra, where they are used, and the way back to the former solve
(galerkin.hexahedra, galerkin._elimination)."""
import numpy as np
import pytest
from scipy import sparse

from galerkin import _elimination, _spd_solve
from galerkin import hexahedra as hx
from galerkin.core.cholesky import NotPositive


def _solve(cells, order, lengths=(1.0, 1.0, 1.0), **options):
    mesh = hx.box_hex_mesh(*(np.linspace(0.0, length, n + 1) for length, n in zip(lengths, cells)))
    mesh = hx.QuadraticHexMesh3D(mesh) if order == 2 else mesh
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0.0) for c in range(3)}
    return hx.solve_elasticity_hex_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held,
                                      body_force_density=(0.0, 2e4, -1e5), **options).displacement


def _watch(monkeypatch, refuse=False):
    """Records what was made: "fronts", "SuperLU", "iteration"."""
    seen, factor, superlu, iteration = [], _elimination.Fronts.factor, hx.factor_operator, _spd_solve.RepeatedSolve

    def fronts(self, matrix):
        seen.append("fronts")
        if refuse:
            raise NotPositive("a pivot of the matrix is at rounding level")
        return factor(self, matrix)

    def former(operator):
        seen.append("SuperLU")
        return superlu(operator)

    class Iteration(iteration):
        def __init__(self, *args, **options):
            seen.append("iteration")
            super().__init__(*args, **options)
    monkeypatch.setattr(_elimination.Fronts, "factor", fronts)
    monkeypatch.setattr(hx, "factor_operator", former)
    monkeypatch.setattr(_spd_solve, "RepeatedSolve", Iteration)
    return seen


def _former(monkeypatch, *args):
    with monkeypatch.context() as patch:
        patch.setattr(hx, "FRONT_COUPLINGS", np.inf)
        return _solve(*args)


def test_a_flat_body_is_factored_by_fronts_and_agrees(monkeypatch):
    case = ((13, 13, 5), 2, (12.0, 12.0, 1.0))                                    # reaches far from its support: factored
    before = _former(monkeypatch, *case)
    seen = _watch(monkeypatch)
    after = _solve(*case)
    assert seen == ["fronts"]
    assert np.abs(after - before).max() <= 1e-9*np.abs(before).max()


def test_27_node_cells_are_factored_before_they_are_iterated(monkeypatch):
    before = _former(monkeypatch, (8, 8, 8), 2)
    seen = _watch(monkeypatch)
    after = _solve((8, 8, 8), 2)
    assert seen == ["fronts"]
    assert np.abs(after - before).max() <= 1e-10*np.abs(before).max()
    seen.clear()
    monkeypatch.setattr(hx, "FRONT_ENTRIES", 1_000_000)                            # too large to hold: iterated as before
    assert np.array_equal(_solve((8, 8, 8), 2), before) and seen == ["iteration"]


@pytest.mark.parametrize("case", [((13, 13, 5), 2, (2.0, 2.0, 1.0)), ((8, 8, 8), 2)])
def test_without_the_direct_fallback_nothing_is_factored(case, monkeypatch):
    seen = _watch(monkeypatch)
    after = _solve(*case, direct_fallback=False)
    assert seen == ["iteration"]
    before = _solve(*case)
    assert seen[1:] == ["fronts"]
    assert np.abs(after - before).max() <= hx.CORRECTION_LIMIT*np.abs(before).max()


def test_the_entries_counted_on_the_nodes_are_those_of_the_factor():
    mesh = hx.QuadraticHexMesh3D(hx.box_hex_mesh(*(np.linspace(0.0, length, n + 1) for length, n in ((1.0, 4), (1.5, 6), (0.7, 5)))))
    free = np.arange(3*mesh.num_nodes)[mesh.nodes.repeat(3, axis=0)[:, 0] > 0.0]
    pairs = sparse.coo_matrix((np.ones(mesh.hexes.size), (np.repeat(np.arange(len(mesh.hexes)), 27), mesh.hexes.ravel())))
    graph = (pairs.T @ pairs).tocsr()
    matrix = (sparse.kron(graph, np.ones((3, 3))) + 1e4*sparse.identity(3*mesh.num_nodes)).tocsr()[free][:, free].tocsc()
    assert hx._front_entries(mesh, free) == _elimination.of_components(mesh.nodes, free, 0, definite=True)(None, matrix).nnz


def test_small_thin_and_8_node_meshes_keep_the_former_solve(monkeypatch):
    seen = _watch(monkeypatch)
    _solve((4, 4, 4), 2)
    _solve((18, 18, 2), 2, (18.0, 18.0, 1.0))
    assert seen == ["SuperLU"]*2
    _solve((16, 16, 16), 1)
    assert seen[2:] == ["iteration"]


@pytest.mark.parametrize("case", [((13, 13, 5), 2, (12.0, 12.0, 1.0)), ((8, 8, 8), 2)])
def test_a_matrix_the_fronts_refuse_goes_the_former_way_bit_for_bit(case, monkeypatch):
    before = _former(monkeypatch, *case)
    seen = _watch(monkeypatch, refuse=True)
    assert np.array_equal(_solve(*case), before)
    assert seen == ["fronts", "SuperLU" if len(case) == 3 else "iteration"]


def test_the_entries_are_known_before_the_factor_and_the_pattern_is_completed():
    nodes = np.stack(np.meshgrid(*[np.arange(9.0)]*3, indexing="ij"), axis=-1).reshape(-1, 3)
    line = sparse.diags([-1.0, 2.1, -1.0], [-1, 0, 1], shape=(9, 9))
    one = sparse.identity(9)
    scalar = sum(sparse.kron(sparse.kron(a, b), c) for a, b, c in ((line, one, one), (one, line, one), (one, one, line)))
    matrix = sparse.kron(scalar, sparse.identity(3)).tocsc()
    free = np.arange(matrix.shape[0])
    fronts = _elimination.of_components(nodes, free, 0, definite=True)
    entries = fronts.entries(matrix)
    assert entries == fronts(None, matrix).nnz
    lost = matrix.copy()
    lost.data[lost.indptr[4]] = 0.0                                                # above the diagonal of column 4 only
    lost.eliminate_zeros()
    assert _elimination.of_components(nodes, free, 0, definite=True).entries(lost) is None
    completed = hx._symmetric_pattern(lost)
    assert completed.nnz == matrix.nnz and completed.has_canonical_format and abs(completed - lost).max() == 0.0
    assert np.array_equal(completed.indices, matrix.indices) and np.all(np.isfinite(completed.data))
    assert hx._symmetric_pattern(matrix) is matrix
    assert _elimination.of_components(nodes, free, np.inf, definite=True).entries(matrix) is None
