# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""core.cholesky.IndefiniteFactor: L D L^T of a symmetric indefinite matrix by dense fronts, and its inertia."""
import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse as sp

from galerkin import _elasticity3d
from galerkin._solid_operators3d import SolidOperators
from galerkin.core.cholesky import Fronts, IndefiniteFactor, NotPositive
from galerkin.mesh3d import box_mesh


@pytest.fixture(scope="module")
def pencil():
    """A held steel cube's K and M on the free components, the fronts of K, and the dense eigenvalues of K x = l M x."""
    mesh = box_mesh(0.1, 0.1, 0.1, 6, 6, 6)
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] <= 1e-12) for c in range(3)}
    solid = SolidOperators(mesh, 2e11, 0.3, 7850.0)
    _, free = _elasticity3d.supported_dofs(mesh, held)
    k, m = (solid.stiffness[free][:, free].tocsc(), solid.mass[free][:, free].tocsc())
    for a in (k, m):
        a.sum_duplicates()
        a.sort_indices()
    fronts = Fronts(k, mesh.nodes[free // 3], free // 3)
    return k, m, fronts, la.eigh(k.toarray(), m.toarray(), eigvals_only=True)


def shifted(k, m, cut):
    """K - cut M on K's pattern (M lies within it)."""
    n = k.shape[0]

    def keys(a):
        return np.repeat(np.arange(n, dtype=np.int64), np.diff(a.indptr)) * n + a.indices
    values = k.data.copy()
    values[np.searchsorted(keys(k), keys(m))] -= cut * m.data
    return sp.csc_matrix((values, k.indices, k.indptr), shape=k.shape)


@pytest.mark.parametrize("between", [(0, 1), (5, 6), (19, 20), (60, 61)])
def test_the_inertia_is_the_count_of_eigenvalues_below_the_cut(pencil, between):
    k, m, fronts, values = pencil
    cut = values[between[0]] + 0.5 * (values[between[1]] - values[between[0]]) if between[0] else 0.5 * values[0]
    factor = IndefiniteFactor(shifted(k, m, cut), fronts=fronts)
    assert factor.negative == int(np.count_nonzero(values < cut))


def test_it_solves_the_shifted_matrix(pencil):
    k, m, fronts, values = pencil
    a = shifted(k, m, 0.5 * (values[10] + values[11]))
    factor = IndefiniteFactor(a, fronts=fronts)
    x = np.random.default_rng(0).standard_normal((k.shape[0], 2))
    assert np.linalg.norm(factor.solve(a @ x) - x) <= 1e-8 * np.linalg.norm(x)


def test_a_definite_matrix_has_no_negative_pivot_and_the_cholesky_factor_answers_alike(pencil):
    k, m, fronts, _ = pencil
    factor = IndefiniteFactor(k, fronts=fronts)
    assert factor.negative == 0
    b = np.random.default_rng(1).standard_normal(k.shape[0])
    np.testing.assert_allclose(factor.solve(b), fronts.factor(k).solve(b), rtol=1e-9, atol=0)


def test_a_cut_on_an_eigenvalue_is_refused_or_counted_within_one(pencil):
    """On an eigenvalue the matrix is singular: the factor is refused (a pivot at rounding level, or a check solve off)
    or, where rounding leaves the pivot above that, the count is one of the two counts beside it."""
    k, m, fronts, values = pencil
    try:
        factor = IndefiniteFactor(shifted(k, m, values[7]), fronts=fronts)
    except NotPositive:
        return
    assert factor.negative in (7, 8)


def test_the_pattern_must_be_that_of_the_fronts(pencil):
    k, m, fronts, _ = pencil
    with pytest.raises(ValueError):
        IndefiniteFactor(m, fronts=fronts)


def solid(dims, cells, held_axis=0):
    mesh = box_mesh(*dims, *cells)
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, held_axis] <= 1e-12) for c in range(3)}
    operators = SolidOperators(mesh, 2e11, 0.3, 7850.0)
    _, free = _elasticity3d.supported_dofs(mesh, held)
    return (operators.stiffness[free][:, free], operators.mass[free][:, free], np.asarray(mesh.nodes)[free // 3],
            free // 3)


def test_the_second_search_of_a_compact_solid_factors_on_dense_fronts(monkeypatch):
    """resolved_modes with the positions of a compact solid's unknowns takes neither of _pencil3d.factorize's factors, and
    its frequencies are those of the reverse Cuthill-McKee order within ten times their rounding estimate."""
    from galerkin import _pencil3d, _structural_eigen
    k, m, points, node = solid((0.1, 0.1, 0.1), (12, 12, 12))
    before, _ = _structural_eigen.resolved_modes((k,), m, 6)
    estimate = _structural_eigen.rounding((k,), m, *_structural_eigen.resolved_modes((k,), m, 6))[1]
    monkeypatch.setattr(_pencil3d, "factorize", lambda *a, **kw: pytest.fail("factored in reverse Cuthill-McKee order"))
    after, _ = _structural_eigen.resolved_modes((k,), m, 6, points, node)
    assert np.all(np.abs(after - before) <= np.maximum(1e-9, 10 * estimate) * before)


def test_the_second_search_of_a_slender_solid_keeps_its_order():
    """Below the dissection threshold the positions change nothing, to the bit."""
    from galerkin import _structural_eigen
    k, m, points, node = solid((0.5, 0.01, 0.01), (100, 2, 2))
    plain, with_points = (_structural_eigen.resolved_modes((k,), m, 4),
                          _structural_eigen.resolved_modes((k,), m, 4, points, node))
    assert all(np.array_equal(a, b) for a, b in zip(plain, with_points))


def tiny(values, points):
    """A small symmetric CSC matrix (dense ``values``) with the pattern of its nonzero entries and the diagonal, and its fronts."""
    dense = np.asarray(values, dtype=float)
    pattern = (dense != 0) | np.eye(len(dense), dtype=bool)
    rows, cols = np.nonzero(pattern.T)
    matrix = sp.csc_matrix((dense.T[rows, cols], (cols, rows)), shape=dense.shape)
    matrix.sum_duplicates()
    matrix.sort_indices()
    return matrix, Fronts(matrix, np.asarray(points, dtype=float))


def test_a_zero_diagonal_takes_a_two_by_two_pivot_without_a_warning():
    """[[0, 1], [1, 0]] has no 1 x 1 pivot: one 2 x 2 pivot, one negative eigenvalue, and no division by zero."""
    import warnings
    matrix, fronts = tiny([[0.0, 1.0, 0.0], [1.0, 0.0, 2.0], [0.0, 2.0, 3.0]], [[0, 0, 0], [1, 0, 0], [2, 0, 0]])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        factor = IndefiniteFactor(matrix, fronts=fronts)
    assert factor.negative == int(np.count_nonzero(np.linalg.eigvalsh(matrix.toarray()) < 0))
    assert factor.pairs >= 1
    b = np.array([1.0, -2.0, 0.5])
    np.testing.assert_allclose(matrix @ factor.solve(b), b, rtol=1e-12)


def test_a_singular_block_is_refused_without_a_warning():
    import warnings
    matrix, fronts = tiny([[1.0, 1.0], [1.0, 1.0]], [[0, 0, 0], [1, 0, 0]])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(NotPositive):
            IndefiniteFactor(matrix, fronts=fronts)


def test_a_stiffness_stored_on_one_side_only_is_searched_and_not_refused(monkeypatch):
    """An assembled K can keep an entry on one side of its diagonal that rounding made exactly 0, and so dropped, on the
    other: the fronts take the pattern of both sides, and the modes are those of the route before them."""
    from galerkin import _structural_eigen
    from galerkin.core import cholesky
    mesh = box_mesh(0.1, 0.1, 0.1, 12, 12, 12)
    held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] <= 1e-12) for c in range(3)}
    operators = SolidOperators(mesh, 2e11, 0.3, 7850.0)
    _, free = _elasticity3d.supported_dofs(mesh, held)
    k, m = operators.stiffness[free][:, free].tocsc(), operators.mass[free][:, free].tocsc()
    k.sum_duplicates()
    k.sort_indices()
    column = 100
    row = next(int(r) for r in k.indices[k.indptr[column]:k.indptr[column + 1]] if r != column)
    k[row, column] = 0.0                                                 # one side only, then dropped
    k.eliminate_zeros()
    pattern = k.copy()
    pattern.data[:] = 1.0
    assert k[column, row] != 0 and (pattern - pattern.T).nnz == 2       # (row, column) missing, (column, row) kept
    plain = _structural_eigen.lowest_modes(k, m, 6, nodes=mesh.nodes, free=free)[0]

    def refused(self, matrix):
        raise cholesky.NotPositive("the route before the fronts")
    monkeypatch.setattr(cholesky.Fronts, "factor", refused)
    monkeypatch.setattr(cholesky.IndefiniteFactor, "__init__", lambda self, matrix, *, fronts: refused(self, matrix))
    before = _structural_eigen.lowest_modes(k, m, 6, nodes=mesh.nodes, free=free)[0]
    np.testing.assert_allclose(plain, before, rtol=1e-9)


def test_only_the_fronts_refusals_take_the_old_route():
    from galerkin import _structural_eigen
    _structural_eigen._pattern_or_raise(NotPositive("a pivot"))
    _structural_eigen._pattern_or_raise(ValueError("the pattern of the matrix must be symmetric: give both triangles"))
    with pytest.raises(ValueError, match="something else"):
        _structural_eigen._pattern_or_raise(ValueError("something else"))
