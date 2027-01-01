# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Cholesky factor by dense fronts (``galerkin.core.cholesky``)."""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin.core import blas_threads, dissection
from galerkin.core.cholesky import CholeskyFactor, Fronts, NotPositive
from galerkin.core.solve import spd_options


def laplacian(nx, ny, nz):
    """A seven-point grid operator with three unknowns a node, coupled there: (matrix, points, groups)."""
    line = lambda n: sp.diags([-np.ones(n - 1), 2.1 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1])
    one = sp.eye
    grid = (sp.kron(sp.kron(line(nx), one(ny)), one(nz)) + sp.kron(sp.kron(one(nx), line(ny)), one(nz))
            + sp.kron(sp.kron(one(nx), one(ny)), line(nz)))
    block = np.array([[2.0, 0.5, 0.1], [0.5, 3.0, 0.2], [0.1, 0.2, 1.0]])
    x = np.stack(np.meshgrid(*(np.arange(n, dtype=float) for n in (nx, ny, nz)), indexing="ij"), axis=-1).reshape(-1, 3)
    owner = np.repeat(np.arange(len(x)), 3)
    return sp.csc_matrix(sp.kron(grid, block)), x[owner], owner


@pytest.mark.parametrize("cells", [(1, 1, 1), (2, 3, 1), (9, 8, 7), (40, 4, 2)])
@pytest.mark.parametrize("scale", [1e-9, 1.0, 1e12])
def test_it_solves_what_superlu_solves(cells, scale):
    matrix, points, groups = laplacian(*cells)
    matrix = matrix * scale
    factor = CholeskyFactor(matrix, points, groups)
    b = np.cos(np.arange(matrix.shape[0] * 2.0)).reshape(-1, 2) * scale
    x, reference = factor.solve(b), splu(matrix, **spd_options()).solve(b)
    assert x.shape == b.shape and np.abs(x - reference).max() <= 1e-13 * np.abs(reference).max()
    assert np.abs(factor.solve(b[:, 0]) - x[:, 0]).max() <= 1e-13 * np.abs(x).max() and factor.shape == matrix.shape
    assert np.array_equal(factor.solve(b[:, 0], trans="T"), factor.solve(b[:, 0]))


def test_the_tree_holds_every_coupling():
    """An unknown is coupled to its own part, to those below and to the separators above alone: no other fill can arise."""
    matrix, points, groups = laplacian(9, 8, 7)
    order, ends, parent = dissection.separator_tree(matrix, points, groups)
    assert np.array_equal(order, dissection.nested_dissection(matrix, points, groups)) and np.array_equal(np.sort(order), np.arange(len(order)))
    assert parent[-1] == -1 and all(up == -1 or up > i for i, up in enumerate(parent)) and ends[0] == 0 and ends[-1] == len(order)
    part = np.searchsorted(ends, np.argsort(order), side="right") - 1
    above = []
    for i in range(len(parent)):
        line, up = {i}, parent[i]
        while up >= 0:
            line.add(up)
            up = parent[up]
        above.append(line)
    entries = matrix.tocoo()
    assert all(part[b] in above[part[a]] or part[a] in above[part[b]] for a, b in zip(entries.row, entries.col))


def test_one_order_serves_every_matrix_of_the_pattern():
    matrix, points, groups = laplacian(6, 5, 4)
    fronts = Fronts(matrix, points, groups)
    b = np.cos(np.arange(matrix.shape[0]))
    for part in (1.0, 3.0):
        other = matrix.copy()
        other.data = matrix.data * (1 + 0.1 * part * (matrix.data > 0))
        factor, own = fronts.factor(other), CholeskyFactor(other, points, groups)
        assert np.array_equal(factor.solve(b), own.solve(b)) and factor.nnz == own.nnz
        assert np.array_equal(factor.pivots, own.pivots) and factor.pivots.shape == b.shape and factor.pivots.min() > 0
    with pytest.raises(ValueError, match="pattern"):
        fronts.factor(sp.csc_matrix(sp.eye(matrix.shape[0])))
    twice = sp.csc_matrix((np.ones(2), np.zeros(2, dtype=int), [0, 2]), shape=(1, 1))
    with pytest.raises(ValueError, match="each entry once"):
        Fronts(twice, np.zeros((1, 3)))


@pytest.mark.parametrize("scale", [1e-12, 1.0, 1e12])
@pytest.mark.parametrize("off", ["free", "rounding", "indefinite"])
def test_a_matrix_without_a_solution_is_left_to_the_caller(scale, off):
    """A chain of springs without a support, one held by a spring at rounding level, and one pushed below zero: SuperLU answers all three."""
    n = 60
    chain = sp.diags([-np.ones(n - 1), np.r_[1.0, 2 * np.ones(n - 2), 1.0], -np.ones(n - 1)], [-1, 0, 1]).tolil()
    chain[n // 2, n // 2] += {"free": 0.0, "rounding": 1e-15, "indefinite": -0.5}[off]
    matrix, points = sp.csc_matrix(chain) * scale, np.arange(n)[:, None] * [1.0, 0.0, 0.0]
    with pytest.raises(NotPositive):
        CholeskyFactor(matrix, points)
    held = matrix + scale * sp.csc_matrix(([1.0], ([0], [0])), shape=(n, n))
    if off != "indefinite":
        assert np.isfinite(CholeskyFactor(held, points).solve(np.ones(n))).all()


def test_an_indefinite_matrix_is_told():
    matrix, points, groups = laplacian(6, 5, 4)
    with pytest.raises(NotPositive):
        CholeskyFactor(matrix - 5.0 * sp.eye(matrix.shape[0], format="csc"), points, groups)
    empty = CholeskyFactor(sp.csc_matrix((0, 0)), np.zeros((0, 3)))
    assert empty.solve(np.zeros(0)).shape == (0,)


def test_a_complex_right_hand_side_keeps_both_parts():
    matrix, points, groups = laplacian(6, 5, 4)
    factor, angle = CholeskyFactor(matrix, points, groups), np.arange(matrix.shape[0] * 2.0).reshape(-1, 2)
    b = np.exp(1j * angle)
    x = factor.solve(b)
    assert np.abs(x.real - factor.solve(b.real)).max() <= 1e-14 and np.abs(matrix @ x - b).max() <= 1e-13
    one = factor.solve(b[:, 0])
    assert one.shape == b[:, 0].shape and np.abs(one - x[:, 0]).max() <= 1e-14
    assert factor.solve(np.ones(len(b), dtype=int)).dtype == float
    for wrong in (b[1:], b[:, :, None], 1.0):
        with pytest.raises(ValueError, match="b must have shape"):
            factor.solve(wrong)


def test_what_is_no_symmetric_matrix_is_told():
    matrix, points, groups = laplacian(5, 4, 3)
    for half in (sp.tril, sp.triu):
        with pytest.raises(ValueError, match="both triangles"):
            CholeskyFactor(sp.csc_matrix(half(matrix)), points, groups)
    with pytest.raises(ValueError, match="square"):
        CholeskyFactor(matrix[:, 1:], points, groups)
    with pytest.raises(ValueError, match="finite"):
        CholeskyFactor(matrix, points * np.nan, groups)


def test_each_check_refuses_on_its_own():
    """A negative pivot by LAPACK's word, a rounding pivot by its size, and a matrix whose upper triangle has other values by the check solve."""
    matrix, points, groups = laplacian(5, 4, 3)
    with pytest.raises(NotPositive, match="not positive definite"):
        CholeskyFactor(matrix - 5.0 * sp.eye(matrix.shape[0], format="csc"), points, groups)
    free = sp.csc_matrix([[1.0, -1.0], [-1.0, 1.0 + 4 * np.finfo(float).eps]])
    with pytest.raises(NotPositive, match="rounding level"):
        CholeskyFactor(free, np.array([[0.0, 0, 0], [1, 0, 0]]))
    other = (matrix + 1e-3 * sp.triu(matrix, 1)).tocsc()
    with pytest.raises(NotPositive, match="does not solve"):
        CholeskyFactor(other, points, groups)


def test_the_bits_do_not_depend_on_the_threads_of_blas():
    controls = blas_threads._controls()
    if controls is None:
        pytest.skip("this BLAS does not let its threads be set")
    get, put = controls
    matrix, points, groups = laplacian(12, 11, 10)
    b, before, found = np.cos(np.arange(matrix.shape[0])), get(), []
    try:
        for threads in (1, 4):
            put(threads)
            found.append(CholeskyFactor(matrix, points, groups).solve(b))
            assert get() == threads
        with blas_threads.one_blas_thread(), blas_threads.one_blas_thread():
            assert get() == 1
        assert get() == 4
        with blas_threads.blas_threads_of_before():                                      # outside of any: nothing to change
            assert get() == 4
            with blas_threads.one_blas_thread():
                assert get() == 1
                with blas_threads.blas_threads_of_before():
                    assert get() == 4
                assert get() == 1
        assert get() == 4 and blas_threads._depth == 0
        with pytest.raises(NotPositive):
            CholeskyFactor(-matrix, points, groups)
        assert get() == 4
    finally:
        put(before)
    assert np.array_equal(*found)
