# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin's one entry to SciPy's SuperLU (galerkin.core.solve: splu, spilu, spsolve, factorized).

A structurally singular matrix (a row or a column of zeros, two rows whose only entry is in the same column) is refused
before SuperLU sees it, as SciPy's own function refuses an exactly singular one: SuperLU can end the process on such a
matrix (a segmentation fault on Linux, Accelerate's exit on macOS). Every other answer is SciPy's, bit for bit.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from galerkin import kernels
from galerkin.core import solve

ZERO_ROW = np.array([[2., 1, 0, 0], [0, 0, 0, 0], [0, 1, 3, 0], [1, 0, 0, 4]])
ZERO_COLUMN = ZERO_ROW.T.copy()
SAME_COLUMN = np.array([[2., 1, 0, 0], [0, 0, 5, 0], [0, 0, 3, 0], [1, 0, 0, 4]])    # rows 1 and 2: column 2 only
SINGULAR = {"a row of zeros": ZERO_ROW, "a column of zeros": ZERO_COLUMN, "one column for two rows": SAME_COLUMN}


def _stored_zeros(dense):
    """``dense`` as CSC with every entry of its zero row stored as a zero: SuperLU's supernodes hold them, the structure
    does not."""
    full = dense.copy()
    full[1] = 1.0
    matrix = sp.csc_matrix(full)
    matrix.data[matrix.indices == 1] = 0.0
    return matrix


def _never_called(monkeypatch):
    for name in ("splu", "spilu", "spsolve", "factorized"):
        monkeypatch.setattr(spla, name, lambda *a, _name=name, **k: pytest.fail(f"SciPy's {_name} was called"))


@pytest.mark.parametrize("name", SINGULAR)
@pytest.mark.parametrize("fmt", ["csc", "csr", "coo"])
def test_a_structurally_singular_matrix_is_refused_before_superlu_sees_it(monkeypatch, name, fmt):
    matrix = sp.csc_matrix(SINGULAR[name]).asformat(fmt)
    _never_called(monkeypatch)
    for factor in (solve.splu, solve.factorized):
        with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
            factor(matrix)
    with pytest.raises(RuntimeError, match="^matrix is singular$"):
        solve.spilu(matrix)
    with pytest.warns(spla.MatrixRankWarning, match="^Matrix is exactly singular$"):
        assert np.isnan(solve.spsolve(matrix, np.ones(4))).all()


def test_stored_zeros_do_not_count_as_entries(monkeypatch):
    matrix = _stored_zeros(ZERO_ROW)
    assert matrix.nnz == np.count_nonzero(ZERO_ROW) + 4 and solve.structurally_singular(matrix)
    _never_called(monkeypatch)
    with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
        solve.splu(matrix)


def _crashing(kind, seed):
    """Matrices that end the process in SciPy 1.18.1's splu on Linux (segmentation fault, every time with
    MALLOC_PERTURB_=165): ``row``, rows of zeros; ``pair``, no row or column of zeros but the first and last rows' only
    entries in one column."""
    r = np.random.default_rng(seed)
    if kind == "row":
        n = int(r.integers(2, 60))
        a = (sp.random(n, n, density=r.uniform(.05, .5), random_state=seed) + sp.eye(n) * r.uniform(0, 5)).tocsc()
        d = np.ones(n)
        d[r.choice(n, min(n, int(r.integers(1, 4))), False)] = 0
        a = (sp.diags(d) @ a).tocsc()
    else:
        n = int(r.integers(4, 60))
        a = (sp.random(n, n, density=r.uniform(.05, .5), random_state=seed) + sp.eye(n) * 3).tolil()
        c = int(r.integers(n))
        for i in (0, n - 1):
            a[i] = 0
            a[i, c] = 1. + i
        a = a.tocsc()
    a.eliminate_zeros()
    return a


@pytest.mark.parametrize("kind, seed", [("row", 196), ("pair", 737)])
def test_matrices_that_end_the_process_in_superlu_are_refused_first(monkeypatch, kind, seed):
    matrix = _crashing(kind, seed)
    zero_rows = int((np.asarray(abs(matrix).sum(axis=1)).ravel() == 0).sum())
    assert (matrix.shape, zero_rows) == (((16, 16), 3) if kind == "row" else ((21, 21), 0))
    _never_called(monkeypatch)
    with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
        solve.splu(matrix)


@pytest.mark.parametrize("name", SINGULAR)
def test_the_refusals_are_scipys_own(name):
    """SciPy refuses these small matrices itself (on Linux): the same class and text, spsolve's warning and NaN of the
    same shape and type; spilu's text is the first part of SuperLU's, which then names its source line."""
    matrix = sp.csc_matrix(SINGULAR[name])
    for ours, theirs in ((solve.splu, spla.splu), (solve.factorized, spla.factorized)):
        with pytest.raises(RuntimeError) as mine:
            ours(matrix)
        with pytest.raises(RuntimeError) as scipys:
            theirs(matrix)
        assert str(mine.value) == str(scipys.value)
    with pytest.raises(RuntimeError) as scipys:
        spla.spilu(matrix)
    assert "matrix is singular" in str(scipys.value)
    for rhs in (np.ones(4), np.ones((4, 1)), np.ones((4, 2)), np.ones(4, dtype=complex), sp.csc_matrix(np.ones((4, 1)))):
        with warnings.catch_warnings(record=True) as mine:
            warnings.simplefilter("always")
            ours = solve.spsolve(matrix, rhs)
        with warnings.catch_warnings(record=True) as scipys:
            warnings.simplefilter("always")
            theirs = spla.spsolve(matrix, rhs)
        assert [(w.category, str(w.message)) for w in mine] == [(w.category, str(w.message)) for w in scipys]
        assert type(ours) is type(theirs) and ours.shape == theirs.shape and ours.dtype == theirs.dtype
        assert np.isnan(ours).all() and np.isnan(theirs).all()
    with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
        solve.spsolve(matrix, sp.csc_matrix(np.ones((4, 2))))
    with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
        spla.spsolve(matrix, sp.csc_matrix(np.ones((4, 2))))


def _matrices():
    rng = np.random.default_rng(7)
    for n, density, dtype in ((30, 0.2, float), (200, 0.03, float), (60, 0.1, complex)):
        a = sp.random(n, n, density, random_state=rng, format="csc", dtype=float)
        if dtype is complex:
            a = a + 1j * sp.random(n, n, density, random_state=rng, format="csc")
        yield (a + sp.eye(n, format="csc")).tocsc()


def test_every_other_answer_is_scipys_bit_for_bit():
    for matrix in _matrices():
        rhs = np.arange(1.0, matrix.shape[0] + 1)
        options = dict(permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.1)
        assert np.array_equal(solve.splu(matrix, **options).solve(rhs), spla.splu(matrix, **options).solve(rhs))
        assert np.array_equal(solve.spilu(matrix, drop_tol=1e-3).solve(rhs), spla.spilu(matrix, drop_tol=1e-3).solve(rhs))
        assert np.array_equal(solve.factorized(matrix)(rhs), spla.factorized(matrix)(rhs))
        assert np.array_equal(solve.spsolve(matrix, rhs), spla.spsolve(matrix, rhs))


def test_a_numerically_singular_matrix_is_left_to_superlu():
    matrix = sp.csc_matrix(np.array([[1.0, 2.0], [2.0, 4.0]]))
    assert not solve.structurally_singular(matrix)
    with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
        solve.splu(matrix)


def test_scipys_function_is_looked_up_at_each_call(monkeypatch):
    """A test that replaces scipy.sparse.linalg.splu still sees every factor."""
    seen = []
    original = spla.splu
    monkeypatch.setattr(spla, "splu", lambda *a, **k: seen.append(a[0].shape) or original(*a, **k))
    solve.splu(sp.eye(3, format="csc"))
    assert seen == [(3, 3)]


def test_anything_but_a_square_sparse_matrix_is_left_to_scipy():
    for matrix in (np.eye(3), sp.csc_matrix((0, 0)), sp.csc_matrix(np.ones((2, 3)))):
        assert not solve.structurally_singular(matrix)
    with pytest.raises(ValueError), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solve.splu(sp.csc_matrix(np.ones((2, 3))))


def test_simcase_and_sipi_reach_it_through_kernels():
    assert (kernels.splu, kernels.spilu, kernels.spsolve, kernels.factorized) == \
        (solve.splu, solve.spilu, solve.spsolve, solve.factorized)


@pytest.mark.parametrize("rhs", [np.ones(3), np.ones((5, 1)), np.ones((3, 2))])
def test_a_right_hand_side_of_the_wrong_length_is_scipys_to_refuse(rhs):
    """A structurally singular matrix with a right-hand side whose length is not its own: SciPy's ValueError, not NaN."""
    matrix = sp.csc_matrix(ZERO_ROW)
    with pytest.raises(ValueError) as ours:
        solve.spsolve(matrix, rhs)
    with pytest.raises(ValueError) as theirs:
        spla.spsolve(matrix, rhs)
    assert str(ours.value) == str(theirs.value)


def _pencil(fmt):
    rng = np.random.default_rng(3)
    n = 240
    a = sp.random(n, n, 0.02, random_state=4)
    a = (a + a.T + 10 * sp.eye(n)).asformat(fmt)
    m = (sp.eye(n) + 0.1 * sp.diags(rng.random(n))).asformat(fmt)
    return a, m, rng.standard_normal(n)


@pytest.mark.parametrize("fmt", ["csr", "csc"])
@pytest.mark.parametrize("solver, hermitian", [(spla.eigsh, True), (spla.eigs, False)])
@pytest.mark.parametrize("shift, with_mass", [(2.0, True), (0.0, True), (-1e-3, False), (0.0, False), (None, True)])
def test_the_arpack_inverse_gives_scipys_eigenvalues_bit_for_bit(fmt, solver, hermitian, shift, with_mass):
    """The operator eigs and eigsh make themselves (a shift without OPinv, M without Minv), through the entry."""
    a, m, v0 = _pencil(fmt)
    mass = m if with_mass else None
    theirs = dict(M=mass) if shift is None else dict(M=mass, sigma=shift)
    if shift is None:
        ours = dict(theirs, Minv=solve.arpack_inverse(M=m, hermitian=hermitian))
    else:
        ours = dict(theirs, OPinv=solve.arpack_inverse(a, M=mass, sigma=shift, hermitian=hermitian))
    which = dict(which="LA") if solver is spla.eigsh and shift is None else {}
    expected = solver(a, k=4, v0=v0, return_eigenvectors=False, **theirs, **which)
    assert np.array_equal(solver(a, k=4, v0=v0, return_eigenvectors=False, **ours, **which), expected)


def test_the_arpack_inverse_of_a_structurally_singular_matrix_is_refused_first(monkeypatch):
    _never_called(monkeypatch)
    with pytest.raises(RuntimeError, match="^Factor is exactly singular$"):
        solve.arpack_inverse(sp.csc_matrix(ZERO_ROW), sigma=0.0, hermitian=True)
    assert kernels.arpack_inverse is solve.arpack_inverse


class _Stop(Exception):
    pass


def _actuation_matrices(count):
    """The first ``count`` matrices the entry judges in the cantilever of electrostatic actuation's B3 at h/L = 1/40: 3,379
    and 3,380 unknowns, about two thirds of the diagonal zero, an unsymmetric pattern. SciPy's structural_rank did not
    finish on the first in 35 minutes."""
    import test_electrostatic_actuation as b3
    seen, original = [], solve.structural_check

    def spy(matrix):
        seen.append(matrix.copy())
        if len(seen) == count:
            raise _Stop
        return original(matrix)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(solve, "structural_check", spy)
        with pytest.raises(_Stop):
            b3.beam_ratio(b3.cantilever, b3.CANTILEVER, 40, 1)
    return seen


def test_the_actuation_matrices_are_matched_within_a_few_looks_per_entry():
    """Judged by the entries looked at, not by time: the check stays far below its bound of MATCHING_WORK per entry."""
    matrices = _actuation_matrices(3)
    assert matrices[0].shape == (3379, 3379) and int((matrices[0].diagonal() == 0).sum()) > 2000
    for matrix in matrices:
        verdict, how, work = solve.structural_check(matrix)
        assert (verdict, how) in (("regular", "paths"), ("regular", "diagonal"))
        assert work <= 2 * matrix.nnz, (matrix.shape, work / matrix.nnz)


def test_a_matching_that_looks_too_long_leaves_the_matrix_to_scipy(monkeypatch):
    """Past MATCHING_WORK per entry the check gives up: the matrix is not called singular and SciPy factors it as before."""
    rng = np.random.default_rng(5)
    n = 2000
    rows = np.concatenate([np.arange(n), np.repeat(np.arange(n), 2)])
    cols = np.concatenate([rng.permutation(n), rng.integers(0, n, 2 * n)])
    matrix = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    assert solve.structural_check(matrix)[0] == "regular"
    monkeypatch.setattr(solve, "MATCHING_WORK", 0.01)
    verdict, how, work = solve.structural_check(matrix)
    assert (verdict, how) == ("unknown", "limit") and work <= (0.01 + 1) * matrix.nnz + n     # the greedy pass: one look each
    assert not solve.structurally_singular(matrix)


@pytest.mark.parametrize("kind", ["permuted chain", "permuted chain without its last row's entries but one"])
def test_a_chain_whose_rows_and_columns_are_permuted_apart_is_judged(kind):
    rng = np.random.default_rng(2)
    n = 20001
    chain = sp.diags([np.ones(n), np.ones(n - 1)], [0, 1], format="lil")
    if kind != "permuted chain":
        chain[n - 2, n - 2] = 0.0                          # rows n-2 and n-1 keep only column n-1
    p, q = rng.permutation(n), rng.permutation(n)
    matrix = sp.csr_matrix(chain)[p][:, q]
    matrix.eliminate_zeros()
    verdict, how, work = solve.structural_check(matrix)
    assert verdict == ("regular" if kind == "permuted chain" else "singular") and work <= 2 * matrix.nnz


@pytest.mark.parametrize("form", ["csr", "csc", "coo"])
def test_the_check_leaves_a_matrix_with_stored_zeros_as_it_was(form):
    """A CSR matrix hands its own index arrays to the check, which drops the stored zeros on a copy."""
    rng = np.random.default_rng(3)
    for seed in range(20):
        matrix = (sp.random(20, 20, density=0.2, random_state=seed) + sp.diags(rng.uniform(2, 4, 20))).tocoo()
        matrix.data[(matrix.row != matrix.col) & (rng.random(matrix.nnz) < 0.3)] = 0.0
        matrix = matrix.asformat(form)
        assert (matrix.data == 0).any()
        names = ("data", "row", "col") if form == "coo" else ("data", "indices", "indptr")
        before = [getattr(matrix, name).copy() for name in names]
        rhs = rng.random(20)
        expected = spla.spsolve(matrix.tocsc(copy=True), rhs)
        solution = solve.spsolve(matrix, rhs)
        assert all(np.array_equal(getattr(matrix, name), old) for name, old in zip(names, before))
        assert np.allclose(solution, expected, rtol=1e-10, atol=0)
