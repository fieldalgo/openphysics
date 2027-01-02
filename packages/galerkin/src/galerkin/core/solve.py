# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A sparse linear solve that JAX and PyTorch can differentiate.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

``solve(A, b)`` solves ``A x = b`` for a square ``CooMatrix`` with SciPy's
sparse LU on every array library, so the forward result is the NumPy one. JAX
and PyTorch cannot differentiate SciPy, so the derivative is supplied by hand
(the adjoint): for a cotangent ``g`` of ``x``,

    lam = A^{-T} g,   gradient for b = lam,   gradient for A[r, c] = -lam[r] x[c],

one more solve with the same matrix, whatever the number of parameters. Only
the entries in A's pattern get a gradient, which is all a CooMatrix has.

Complex systems follow each library's convention: JAX passes cotangents through
the transpose (``A^{-T}``), PyTorch through the conjugate transpose
(``A^{-H}``, gradient ``-lam[r] conj(x[c])``). A real input fed into a complex
solve receives the real part of its gradient, as both libraries define it.

First derivatives in reverse mode only. JAX forward mode (``jvp``, ``jacfwd``)
through this solve is refused by ``jax.custom_vjp`` itself. A PyTorch backward
pass that builds a graph (``create_graph=True``) is refused at the solve, and a
second pass through a cotangent that requires grad by ``once_differentiable``;
neither returns a silently wrong number.
"""
import functools
import sys
import warnings

import numpy as np
import scipy.sparse as sp

from .factor_notes import note as _note

from .backend import Backend, backend_of, lift, live_namespace, scatter_add
from .dissection import backward_error, dissected_factor
from .sparse import CooMatrix
import scipy.sparse.linalg as spla


def spd_options():
    """SuperLU options for a symmetric positive definite matrix (a new dict each call).

    A symmetric minimum-degree ordering of A + A^T (``MMD_AT_PLUS_A``) in SuperLU's symmetric mode, with
    the diagonal taken as the pivots (``diag_pivot_thresh=0``). SciPy's default (COLAMD, partial pivoting)
    orders the columns of an unsymmetric matrix and fills a symmetric one more. Only for matrices known to
    be symmetric positive definite: without pivoting an indefinite matrix can lose digits or fail.
    """
    return {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}


def out_of_memory(failure):
    """Whether ``failure``, raised by a SuperLU factorization, says that its memory could not be allocated. SuperLU reports
    some failed allocations not as a MemoryError but as SystemError("gstrf was called with invalid arguments")."""
    return isinstance(failure, MemoryError) or isinstance(failure, SystemError) and "gstrf" in str(failure)


def factored(factor, matrix, **options):
    """``factor(matrix, **options)``, a failed allocation always a MemoryError (:func:`out_of_memory`); every other
    exception, another SystemError included, passes through.

    A matrix with a row or a column of zeros only is exactly singular: it raises SuperLU's own RuntimeError ("Factor
    is exactly singular") before the factor is called. SuperLU meets such a row with BLAS calls whose arguments are
    illegal (dtrsv with lda < n): OpenBLAS prints that and goes on to the singular factor, but Apple's Accelerate ends
    the process (macOS, a phase-field body cut by a band of damage 1 with residual_stiffness 0)."""
    _refuse_zero_rows(matrix)
    try:
        return factor(matrix, **options)
    except SystemError as failure:
        if not out_of_memory(failure):
            raise
        raise MemoryError(f"not enough memory to factor the {matrix.shape[0]:,} equations") from failure


def _refuse_zero_rows(matrix):
    """RuntimeError, as SuperLU's for an exactly singular factor, when a row or a column of a square sparse ``matrix``
    holds zeros only (one pass over its entries)."""
    if not hasattr(matrix, "tocsr") or matrix.shape[0] != matrix.shape[1] or matrix.shape[0] == 0:
        return
    size = abs(matrix)
    if (np.asarray(size.sum(axis=1)).ravel() == 0).any() or (np.asarray(size.sum(axis=0)).ravel() == 0).any():
        raise RuntimeError("Factor is exactly singular")


# SciPy's SuperLU, all through here. SuperLU may end the process on a structurally singular matrix instead of refusing
# it: a square matrix with fewer independent places for pivots than rows, such as one with a row or a column of zeros,
# or two rows whose only entry is in the same column. On Linux (SciPy 1.18.1) some small unsymmetric such matrices end in
# a segmentation fault; on macOS a row of zeros makes SuperLU call BLAS with illegal arguments and Apple's Accelerate
# ends the process. Each function below refuses such a matrix as SciPy's own function refuses an exactly singular one,
# then calls that function (looked up on scipy.sparse.linalg at each call) with the same arguments, so every answer of
# a structurally regular matrix is SciPy's, bit for bit. A structurally singular matrix that SciPy did factor (236 of
# 3,506 random ones with its default options) gave no usable answer to a general right-hand side (a residual above 1 %,
# or NaN), but 235 of those 236 met a right-hand side in their range to 1e-8: a multiplier equation that holds
# one constraint twice was answered, by rounding, and is now always refused. The check is a matching of its own
# (:func:`structural_check`) with a bound on its work: past the bound the matrix goes to SciPy as before. SciPy's eigs and eigsh factor with SuperLU themselves when given a shift and no OPinv, or M and no Minv:
# :func:`arpack_inverse` builds that operator through here. tools/check_superlu_entry.py keeps every other call off
# SciPy's.

#: the matching below gives up, and leaves the matrix to SciPy as before, once its paths have looked at this many entries
#: per stored entry (its greedy start looks at each at most once more). The matrices of galerkin's tests took at most
#: 1.22; a random matrix of 300,000 unknowns with three entries per row took 43 (17 s)
MATCHING_WORK = 10


def structural_check(matrix):
    """("singular" | "regular" | "unknown", how, entries looked at) for a square SciPy sparse ``matrix``: whether its
    nonzero entries admit a matching of every row to its own column (stored zeros do not count). How: "zero row" or "zero
    column" (singular), "diagonal" (every diagonal entry nonzero: regular), "paths" (the diagonal and a greedy choice,
    then the shortest augmenting path, breadth first, for each row left; the first row without one makes the matrix
    singular, since a full matching would give it a path), or "limit" (more than ``MATCHING_WORK`` entries per stored entry looked at: unknown).
    SciPy's own matching (csgraph.structural_rank) did not finish in 35 minutes on an electrostatic actuation matrix of
    3,379 unknowns that this matches in 2 ms (its factor: 12 ms); a saddle point of 234,641 unknowns takes 0.28 s, 2.7 %
    of its factor."""
    n = matrix.shape[0]
    a = matrix.tocsr()
    nonzero = a.data != 0
    if not nonzero.all():
        # copies: dropping the zeros rewrites the index arrays, which a CSR matrix shares with the caller
        a = sp.csr_matrix((nonzero.astype(np.int8), a.indices, a.indptr), shape=a.shape, copy=True)
        a.eliminate_zeros()
    indptr, indices = a.indptr, a.indices
    if np.any(np.diff(indptr) == 0):
        return "singular", "zero row", 0
    if np.any(np.bincount(indices, minlength=n) == 0):
        return "singular", "zero column", 0
    rows = np.repeat(np.arange(n), np.diff(indptr))
    on_diagonal = np.zeros(n, dtype=bool)
    on_diagonal[rows[indices == rows]] = True
    if on_diagonal.all():
        return "regular", "diagonal", 0
    limit = MATCHING_WORK * len(indices)
    match_col = np.where(on_diagonal, np.arange(n), -1).tolist()       # the row that holds each column
    left = np.flatnonzero(~on_diagonal).tolist()
    indptr, indices = indptr.tolist(), indices.tolist()
    work = 0
    unmatched = []
    for r in left:                                                    # a greedy first choice
        for k in range(indptr[r], indptr[r + 1]):
            work += 1
            if match_col[indices[k]] < 0:
                match_col[indices[k]] = r
                break
        else:
            unmatched.append(r)
    seen, reached_from, match_row = [0] * n, [0] * n, [-1] * n
    for c, r in enumerate(match_col):
        if r >= 0:
            match_row[r] = c
    for stamp, r in enumerate(unmatched, start=1):                   # breadth first: the shortest path from each row
        queue, head, free = [r], 0, -1
        while head < len(queue) and free < 0:
            row = queue[head]
            head += 1
            for k in range(indptr[row], indptr[row + 1]):
                c = indices[k]
                work += 1
                if seen[c] == stamp:
                    continue
                seen[c], reached_from[c] = stamp, row
                if match_col[c] < 0:
                    free = c
                    break
                queue.append(match_col[c])
            if work > limit:
                return "unknown", "limit", work
        if free < 0:
            return "singular", "paths", work
        c = free
        while True:                                                   # shift the path along, back to its row
            row = reached_from[c]
            before = match_row[row]
            match_col[c], match_row[row] = row, c
            if row == r:
                break
            c = before
    return "regular", "paths", work


def structurally_singular(matrix):
    """Whether a square SciPy sparse ``matrix`` is singular whatever its nonzero values (:func:`structural_check`); a
    matrix the check gives up on is not called singular and goes to SciPy as before. Anything else (not sparse, not
    square, empty) is False and left to SciPy."""
    if not sp.issparse(matrix) or matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or matrix.shape[0] == 0:
        return False
    return structural_check(matrix)[0] == "singular"


def splu(A, *args, **kwargs):
    """``scipy.sparse.linalg.splu(A, ...)``; RuntimeError("Factor is exactly singular"), SuperLU's own refusal, for a
    structurally singular ``A`` (:func:`structurally_singular`)."""
    if structurally_singular(A):
        raise RuntimeError("Factor is exactly singular")
    return spla.splu(A, *args, **kwargs)


def spilu(A, *args, **kwargs):
    """``scipy.sparse.linalg.spilu(A, ...)``; RuntimeError("matrix is singular"), as SuperLU's incomplete factor refuses
    one (its text then names SuperLU's source line), for a structurally singular ``A``."""
    if structurally_singular(A):
        raise RuntimeError("matrix is singular")
    return spla.spilu(A, *args, **kwargs)


def factorized(A):
    """``scipy.sparse.linalg.factorized(A)``; RuntimeError("Factor is exactly singular") for a structurally singular
    ``A``, as its SuperLU factor refuses an exactly singular one."""
    if structurally_singular(A):
        raise RuntimeError("Factor is exactly singular")
    return spla.factorized(A)


def spsolve(A, b, *args, **kwargs):
    """``scipy.sparse.linalg.spsolve(A, b, ...)``. For a structurally singular ``A`` what SciPy's spsolve does with an
    exactly singular one: a dense ``b`` gives MatrixRankWarning("Matrix is exactly singular") and NaN in the shape and
    type spsolve returns; a sparse ``b`` of more than one column gives its factor's RuntimeError. A ``b`` whose length is
    not A's is SciPy's to refuse."""
    rhs = b if sp.issparse(b) else np.asarray(b)
    if structurally_singular(A) and rhs.ndim in (1, 2) and rhs.shape[0] == A.shape[0]:   # else SciPy's own ValueError
        vector = rhs.ndim == 1 or (rhs.ndim == 2 and rhs.shape[1] == 1)
        if sp.issparse(rhs) and not vector:
            raise RuntimeError("Factor is exactly singular")
        warnings.warn("Matrix is exactly singular", spla.MatrixRankWarning, stacklevel=2)
        x = np.full(rhs.shape, np.nan, dtype=np.promote_types(factor_dtype(A.dtype), rhs.dtype))
        return x.ravel() if vector else x
    return spla.spsolve(A, b, *args, **kwargs)


class _Inverse(spla.LinearOperator):
    """SciPy's own ``SpLuInv`` (the inverse eigs and eigsh build), its factor made by :func:`splu`."""

    def __init__(self, matrix):
        self.M_lu = splu(matrix)
        super().__init__(dtype=matrix.dtype, shape=matrix.shape)
        self.isreal = not np.issubdtype(self.dtype, np.complexfloating)

    def _matvec(self, x):
        x = np.asarray(x)
        if self.isreal and np.issubdtype(x.dtype, np.complexfloating):     # splu.solve drops the imaginary part
            return self.M_lu.solve(np.real(x).astype(self.dtype)) + 1j * self.M_lu.solve(np.imag(x).astype(self.dtype))
        return self.M_lu.solve(x.astype(self.dtype))


def _arpack_csc(matrix, hermitian):
    """The CSC matrix SciPy's eigs and eigsh factor: a real CSR matrix of a hermitian problem is taken transposed."""
    if matrix.format == "csr" and hermitian and not np.issubdtype(matrix.dtype, np.complexfloating):
        return matrix.T
    return matrix.tocsc()


def arpack_inverse(A=None, *, M=None, sigma=None, hermitian):
    """The operator SciPy's eigsh (``hermitian=True``) or eigs (``hermitian=False``) makes itself, and factors with
    SuperLU, when it is not given one; here its factor goes through :func:`splu`. With ``sigma``, the ``OPinv`` of the
    shift: (A - sigma M)^-1, M the identity when None, A^-1 when sigma is 0. Without it, the ``Minv`` of a generalized
    problem: M^-1, built as both build it (hermitian). The same matrix by the same operations as SciPy's
    ``get_OPinv_matvec`` and ``get_inv_matvec`` for sparse matrices, so the eigenvalues are SciPy's bit for bit."""
    if sigma is None:
        return _Inverse(_arpack_csc(M, True))
    if sigma == 0:
        return _Inverse(_arpack_csc(A, hermitian))
    shifted = A - sigma * (sp.eye_array(A.shape[0]) if M is None else M)
    return _Inverse(_arpack_csc(shifted, hermitian))


def spd_factor(factor, matrix):
    """``factor(matrix, **spd_options())``; if SuperLU reports that factor exactly singular, the factor
    with SciPy's default ordering and partial pivoting (``factor(matrix, permc_spec=DEFAULT_ORDERING)``).

    Without pivoting, a matrix that is singular to working precision can meet an exactly zero pivot where
    partial pivoting meets a rounding-sized one, depending on the platform's floating-point order (a
    conductance of 1e300 over 1e-9 s on macOS arm64). The retry gives such a matrix the factor and the
    refusals it had before the symmetric ordering; a RuntimeError from the retry propagates. A failed
    allocation is a MemoryError (:func:`factored`).
    """
    try:
        return factored(factor, matrix, **spd_options())
    except RuntimeError:
        return factored(factor, matrix, permc_spec=DEFAULT_ORDERING)


def spd_splu(matrix):
    """SuperLU's factor of a symmetric positive definite CSC ``matrix`` with :func:`spd_options`, retried
    with SciPy's default ordering and pivoting if exactly singular (:func:`spd_factor`)."""
    return spd_factor(splu, matrix)


class RefinedFactor:
    """A factor of a symmetric ``matrix`` whose every solve takes one step of iterative refinement.

    Without pivoting a solve with a 2D stiffness can lose digits that SciPy's default factor keeps; the step gives them
    back for one more solve and one product, which cost less than the symmetric ordering saves."""

    def __init__(self, lu, matrix):
        self.lu, self.matrix, self.shape, self.nnz = lu, matrix, lu.shape, lu.nnz

    def solve(self, rhs):
        x = self.lu.solve(rhs)
        return x + self.lu.solve(rhs - self.matrix @ x)


#: no elimination order given: SciPy's default ordering with partial pivoting
NO_ORDER = np.zeros(0, dtype=np.int32)
#: SciPy's own default column ordering, named where a factor keeps it explicitly
DEFAULT_ORDERING = "COLAMD"

#: ``diagonal_pivot_factor`` accepts a factor whose largest entry of U is at most this times the matrix's
DIAGONAL_PIVOT_GROWTH = 1e8
#: ... and that solves a seeded random right-hand side to this normwise backward error
DIAGONAL_PIVOT_RESIDUAL = 1e-10


class DiagonalPivotFactor:
    """The result of :func:`diagonal_pivot_factor`: ``lu`` (SuperLU, or None when the factorization failed),
    ``pivots`` the diagonal of U (None unless accepted), ``accepted`` and ``reason`` (why not, or "accepted")."""

    def __init__(self, lu, pivots, accepted, reason):
        self.lu, self.pivots, self.accepted, self.reason = lu, pivots, accepted, reason


def diagonal_pivot_factor(matrix, growth=DIAGONAL_PIVOT_GROWTH, residual=DIAGONAL_PIVOT_RESIDUAL):
    """An LDLᵀ of a sparse symmetric (possibly indefinite) CSC ``matrix`` by SuperLU with :func:`spd_options`.

    With the symmetric ordering and diagonal pivots, P A Pᵀ = L U with U = D Lᵀ when SuperLU kept the diagonal
    (``perm_r == perm_c``), so by Sylvester's law the number of negative eigenvalues of A is the number of negative
    entries of diag(U). Accepted only when perm_r == perm_c (SuperLU still takes an off-diagonal pivot where the
    diagonal is exactly zero), no pivot is 0 or non-finite, max|U| ≤ ``growth`` max|A|, and a seeded random
    right-hand side solves to a normwise backward error ‖Ax − b‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞) ≤ ``residual``. A factor
    that SuperLU reports exactly singular (which a pivot-free factor of a near-singular matrix can meet on some
    platforms) is not accepted either: the caller falls back. The checks catch pivot growth and a bad solve; they
    are not a proof that the signs of the pivots are right. U is copied once for its diagonal and its largest
    entry, then released."""
    try:
        lu = splu(matrix, **spd_options())
    except RuntimeError as exc:
        return DiagonalPivotFactor(None, None, False, f"the factorization failed ({exc})")
    if not np.array_equal(lu.perm_r, lu.perm_c):
        return DiagonalPivotFactor(lu, None, False, "SuperLU pivoted off the diagonal (perm_r != perm_c)")
    u = lu.U
    pivots = u.diagonal()
    largest = float(abs(u.data).max()) if u.nnz else 0.0
    del u
    if not np.all(np.isfinite(pivots)) or np.any(pivots == 0):
        return DiagonalPivotFactor(lu, None, False, "a pivot is zero or not finite")
    scale = float(abs(matrix.data).max()) if matrix.nnz else 0.0
    if not largest <= growth * scale:
        return DiagonalPivotFactor(lu, None, False, f"pivot growth {largest / scale:.3g} above {growth:g}")
    n = matrix.shape[0]
    b = np.random.default_rng(0).standard_normal(n)
    x = lu.solve(b)
    norm = float(abs(matrix).sum(axis=1).max())
    err = float(np.max(np.abs(matrix @ x - b))) / (norm * float(np.max(np.abs(x))) + float(np.max(np.abs(b))))
    if not err <= residual:
        return DiagonalPivotFactor(lu, None, False, f"backward error {err:.3g} above {residual:g}")
    return DiagonalPivotFactor(lu, pivots, True, "accepted")


#: The largest backward error of a check solve with which ``pencil_factor`` keeps diagonal pivots; rounding gives
#: 1e-15 to 1e-13 near an eigenvalue.
PENCIL_BACKWARD_ERROR = 1e-12


def pencil_factor(matrix):
    """The factor of a CSC block of a mode pencil, whose pattern is symmetric: SuperLU's symmetric mode with diagonal
    pivots preferred (threshold 0.01) in the minimum-degree order of A^T + A, half the entries of the default order's
    factor and so a faster solve in every Arnoldi step. A zero pivot, or a check solve whose backward error is above
    ``PENCIL_BACKWARD_ERROR``, gives the default factor with partial pivoting (RuntimeError when that is singular)."""
    try:
        lu = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options={"SymmetricMode": True})
        if backward_error(matrix, lu) <= PENCIL_BACKWARD_ERROR:
            return lu
    except RuntimeError:
        pass
    return splu(matrix)


def _factor(rows, cols, values, shape, order=NO_ORDER):
    matrix = sp.coo_array((np.asarray(values), (rows, cols)), shape=shape).tocsc()
    if len(order):
        lu = dissected_factor(splu, matrix, None, order=np.asarray(order))
        if lu is not None:
            return _note(lu)
    try:
        return _note(splu(matrix))
    except RuntimeError as exc:
        raise ValueError(f"singular sparse matrix: {exc}") from exc


def factor_dtype(dtype):
    """The dtype of SciPy's ``splu`` factor of a matrix of ``dtype``: the first of float32, float64, complex64 and
    complex128 that holds it. Reading it from the factor (``lu.L.dtype``) copies all of L and U."""
    return next(np.dtype(c) for c in "fdFD" if np.can_cast(dtype, c))


def _apply(lu, values, rhs, trans="N"):
    """``lu.solve`` that also takes a complex right-hand side for a real factor; ``values``: the factored entries."""
    rhs = np.asarray(rhs)
    dtype = factor_dtype(np.asarray(values).dtype)
    if dtype.kind == "c":
        return lu.solve(rhs.astype(dtype, copy=False), trans=trans)
    if np.iscomplexobj(rhs):
        return lu.solve(np.ascontiguousarray(rhs.real), trans=trans) \
            + 1j * lu.solve(np.ascontiguousarray(rhs.imag), trans=trans)
    return lu.solve(rhs.astype(np.float64, copy=False), trans=trans)


def _check(A, b):
    n, m = A.shape
    if n != m:
        raise ValueError(f"solve needs a square matrix, got {A.shape}")
    if b.ndim not in (1, 2) or b.shape[0] != n:
        raise ValueError(f"right-hand side must have shape ({n},) or ({n}, k), got {tuple(b.shape)}")


def solve(A: CooMatrix, b, order=None):
    """``x`` with ``A x = b``; ``b`` has shape (n,) or (n, k) in the library of ``A.values``.

    Duplicate (row, col) entries add, as in :meth:`CooMatrix.to_dense`. A
    singular matrix raises ValueError. order: for a symmetric A, the order in
    which to eliminate the unknowns with diagonal pivots, in the solve and in its
    adjoint (:func:`galerkin.core.dissection.dissected_factor`); a factor that
    fails its checks, and None, take SciPy's default ordering and pivoting.
    """
    order = NO_ORDER if order is None else np.asarray(order, dtype=np.int32)
    _check(A, b)
    xp = live_namespace(A.values, b)
    backend = backend_of(xp)
    if backend is Backend.NUMPY:
        return _apply(_factor(A.rows, A.cols, A.values, A.shape, order), A.values, b)
    values, b = lift(xp, A.values), lift(xp, b)
    if backend is Backend.JAX:
        return _jax_solve(A.rows, A.cols, A.shape, values, b, order)
    return _torch_function().apply(A.rows, A.cols, A.shape, order, values, b)


def solve_dirichlet(terms, b, dirichlet, order=None):
    """``x`` with ``(sum of terms) x = b`` on free nodes and ``x = g`` on fixed ones.

    ``terms`` is a CooMatrix or a sequence of them, summed. ``dirichlet`` maps a
    tuple of node indices to a scalar or a matching array, as for
    :func:`galerkin.solver.solve_dirichlet`; a node listed twice takes its last
    value. On NumPy the terms are converted to SciPy CSR arrays (``csr_array``) and added left to right,
    and that function's body solves them with SuperLU's ``splu``: the same
    numbers as its ``spsolve`` with SuperLU, and an exactly singular block raises
    ValueError without a warning, so no caller changes the process-wide warning
    filters to catch one. With JAX or PyTorch values the free block is solved
    with :func:`solve`, and the derivative reaches the matrix entries, ``b`` and
    the prescribed values. ``order(pattern, free)``, for a symmetric matrix with JAX or PyTorch
    values: the elimination order of the free block or None, from its pattern (a CSC matrix of
    ones) and the free nodes.
    """
    terms = [terms] if isinstance(terms, CooMatrix) else list(terms)
    values = [v for v in dirichlet.values()]
    xp = live_namespace(b, *(t.values for t in terms), *values)
    if backend_of(xp) is Backend.NUMPY:
        matrix = terms[0].to_scipy_array()
        for term in terms[1:]:
            matrix = matrix + term.to_scipy_array()
        return scipy_solve_dirichlet(matrix, b, dirichlet, factor=True)
    A = terms[0]
    for term in terms[1:]:
        A = A + term
    A, b = CooMatrix(A.rows, A.cols, lift(xp, A.values), A.shape), lift(xp, b)
    n = A.shape[0]
    dtype = xp.result_type(A.values.dtype, b.dtype)
    nodes, prescribed = [], []
    for key, value in dirichlet.items():
        index = np.asarray(key, dtype=int).reshape(-1)
        nodes.append(index)
        prescribed.append(xp.broadcast_to(lift(xp, value, dtype), index.shape))
    if nodes:
        nodes, prescribed = np.concatenate(nodes), xp.concat(prescribed)
        _, last = np.unique(nodes[::-1], return_index=True)
        keep = len(nodes) - 1 - last
        fixed, prescribed = nodes[keep], prescribed[keep]
    else:
        fixed, prescribed = np.zeros(0, dtype=int), xp.zeros(0, dtype=dtype)
    is_fixed = np.zeros(n, dtype=bool)
    is_fixed[fixed] = True
    free = np.flatnonzero(~is_fixed)
    position = np.full(n, -1)
    position[free] = np.arange(len(free))
    given = scatter_add(xp, n, fixed, prescribed)
    if not len(free):
        return given
    free_row = ~is_fixed[A.rows]
    ff = np.flatnonzero(free_row & ~is_fixed[A.cols])
    fd = np.flatnonzero(free_row & is_fixed[A.cols])
    block = CooMatrix(position[A.rows[ff]], position[A.cols[ff]], A.values[ff], (len(free), len(free)))
    coupling = scatter_add(xp, len(free), position[A.rows[fd]], A.values[fd] * given[A.cols[fd]])
    if order is not None:
        order = order(sp.csc_array((np.ones(len(ff)), (block.rows, block.cols)), shape=block.shape), free)
    x = solve(block, xp.astype(b, dtype)[free] - coupling, order)
    return scatter_add(xp, n, free, x, base=given)


# -- JAX -----------------------------------------------------------------------
#
# One custom_vjp function and two host callbacks for the whole session, with the
# pattern passed as integer arrays: JAX caches what it traces by function
# identity, so functions created per call would be traced and kept anew at every
# solve (memory growing with the number of solves, e.g. time steps).

def _host_solve(trans):
    def call(rows, cols, order, values, rhs):
        n = rhs.shape[0]
        dtype = np.result_type(values.dtype, rhs.dtype)
        return _apply(_factor(np.asarray(rows), np.asarray(cols), values, (n, n), order), values, rhs, trans).astype(dtype)
    return call


_HOST_SOLVE = {"N": _host_solve("N"), "T": _host_solve("T")}
_JAX_SOLVE = None


def _jax_solve(rows, cols, shape, values, b, order):
    global _JAX_SOLVE
    jnp = sys.modules["jax"].numpy
    if _JAX_SOLVE is None:
        _JAX_SOLVE = _build_jax_solve()
    return _JAX_SOLVE(jnp.asarray(rows, dtype=jnp.int32), jnp.asarray(cols, dtype=jnp.int32),
                      jnp.asarray(order, dtype=jnp.int32), values, b)


def _build_jax_solve():
    jax = sys.modules["jax"]
    jnp = jax.numpy

    def run(rows, cols, order, v, rhs, trans):
        dtype = jnp.result_type(v.dtype, rhs.dtype)
        return jax.pure_callback(_HOST_SOLVE[trans], jax.ShapeDtypeStruct(rhs.shape, dtype),
                                 rows, cols, order, v, rhs, vmap_method="sequential")

    @jax.custom_vjp
    def solve_jax(rows, cols, order, v, rhs):
        return run(rows, cols, order, v, rhs, "N")

    def forward(rows, cols, order, v, rhs):
        x = run(rows, cols, order, v, rhs, "N")
        return x, (rows, cols, order, v, rhs, x)

    def backward(residuals, g):
        rows, cols, order, v, rhs, x = residuals
        lam = run(rows, cols, order, v, g, "T")                  # A^T lam = g
        lam2, x2 = (lam, x) if lam.ndim == 2 else (lam[:, None], x[:, None])
        grad_values = -jnp.sum(lam2[rows] * x2[cols], axis=1)
        return None, None, None, _jax_like(jnp, grad_values, v.dtype), _jax_like(jnp, lam, rhs.dtype)

    solve_jax.defvjp(forward, backward)
    return solve_jax


def _jax_like(jnp, grad, dtype):
    if jnp.iscomplexobj(grad) and not jnp.issubdtype(dtype, jnp.complexfloating):
        grad = jnp.real(grad)
    return grad.astype(dtype)


# -- PyTorch -------------------------------------------------------------------

_TORCH_FUNCTION = None


def _torch_function():
    global _TORCH_FUNCTION
    if _TORCH_FUNCTION is not None:
        return _TORCH_FUNCTION
    torch = sys.modules["torch"]
    once_differentiable = torch.autograd.function.once_differentiable

    def like(grad, dtype):
        if grad.is_complex() and not dtype.is_complex:
            grad = grad.real
        return grad.to(dtype)

    @once_differentiable
    def _backward(ctx, g):
        values, x = ctx.saved_tensors
        entries = values.detach().cpu().numpy()
        lu = _factor(ctx.rows, ctx.cols, entries, ctx.shape, ctx.order)
        lam = torch.as_tensor(_apply(lu, entries, g.detach().cpu().numpy(), "H"), device=g.device)
        lam2, x2 = (lam, x) if lam.ndim == 2 else (lam[:, None], x[:, None])
        rows = torch.as_tensor(ctx.rows, device=g.device)
        cols = torch.as_tensor(ctx.cols, device=g.device)
        grad_values = -torch.sum(lam2[rows] * x2[cols].conj(), dim=1)
        value_dtype, rhs_dtype = ctx.dtypes
        return None, None, None, None, like(grad_values, value_dtype), like(lam, rhs_dtype)

    class SparseSolve(torch.autograd.Function):
        # The factor is not kept between the passes: it is computed again in
        # backward from the saved values, as on JAX. A factor held on the graph
        # (a Python attribute, not a saved tensor) would stay in memory for every
        # solve, even under torch.utils.checkpoint.
        @staticmethod
        def forward(ctx, rows, cols, shape, order, values, b):
            entries = values.detach().cpu().numpy()
            lu = _factor(rows, cols, entries, shape, order)
            dtype = torch.promote_types(values.dtype, b.dtype)
            x = torch.as_tensor(_apply(lu, entries, b.detach().cpu().numpy()), device=b.device).to(dtype)
            ctx.rows, ctx.cols, ctx.shape, ctx.order = rows, cols, shape, order
            ctx.dtypes = (values.dtype, b.dtype)
            ctx.save_for_backward(values, x)
            return x

        @staticmethod
        def backward(ctx, g):
            # PyTorch runs backward with grad mode on exactly when create_graph=True. The
            # cotangents below carry no graph, so a second pass through them would return
            # a partial (wrong) number whenever the assembly is nonlinear in the inputs;
            # once_differentiable alone catches only a cotangent that requires grad.
            if torch.is_grad_enabled():
                raise RuntimeError("galerkin.core.solve: second derivatives (create_graph=True) are not "
                                   "supported; the adjoint solve gives first derivatives only")
            return _backward(ctx, g)

    _TORCH_FUNCTION = SparseSolve
    return _TORCH_FUNCTION


# -- Derivatives that do not exist -----------------------------------------------

_NAN_DERIVATIVE = {}


def nan_derivative(xp, value, inputs):
    """``value`` (NumPy numbers) in ``xp``, with a NaN derivative for every live input.

    For outputs whose derivative is undefined (a degenerate eigenvalue): the
    value is exact, and a backward pass that uses it yields NaN instead of a
    silently wrong number. A zero cotangent (the output does not enter the
    objective) contributes zero, so other outputs keep their derivatives.
    Built once per library, as for the solve.
    """
    backend = backend_of(xp)
    inputs = tuple(inputs)
    if backend is Backend.NUMPY or not inputs:
        return lift(xp, value)
    if backend not in _NAN_DERIVATIVE:
        _NAN_DERIVATIVE[backend] = (_build_nan_jax() if backend is Backend.JAX else _build_nan_torch())
    return _NAN_DERIVATIVE[backend](lift(xp, value), inputs)


def _build_nan_jax():
    jax = sys.modules["jax"]
    jnp = jax.numpy

    @jax.custom_vjp
    def through(value, inputs, active):
        return value

    def forward(value, inputs, active):
        return value, (inputs, active)

    def backward(kept, g):
        # Each derivative goes through the same rule, active where this one is NaN: a higher derivative of an undefined
        # one is NaN too, not the zero that JAX takes for a constant.
        inputs, active = kept
        used = active & jnp.any(g != 0)
        return jnp.zeros_like(g), tuple(through(jnp.where(used, jnp.nan, jnp.zeros_like(i)), inputs, used)
                                        for i in inputs), None

    through.defvjp(forward, backward)
    return lambda value, inputs: through(value, inputs, jnp.asarray(True))


def _build_nan_torch():
    torch = sys.modules["torch"]

    class Through(torch.autograd.Function):
        @staticmethod
        def forward(ctx, value, active, *inputs):
            ctx.active = active
            ctx.save_for_backward(*inputs)
            return value.clone()

        @staticmethod
        def backward(ctx, g):
            # Through the same rule, as in JAX.
            used, inputs = ctx.active and bool((g != 0).any()), ctx.saved_tensors
            return (None, None, *(Through.apply(torch.full_like(i, float("nan") if used else 0.0), used, *inputs)
                                  for i in inputs))

    return lambda value, inputs: Through.apply(value, True, *inputs)


def scipy_solve_dirichlet(K, f, dirichlet, factor=False, cache=None, spd=False, ordered=None, refined=False):
    """``galerkin.solver.solve_dirichlet`` on SciPy CSR and NumPy data (its body).

    By default SciPy's ``spsolve`` solves the free block: an exactly singular
    block warns MatrixRankWarning and gives NaN. ``factor=True`` (the NumPy path
    of :func:`solve_dirichlet`) factors it with SuperLU's ``splu`` instead, also
    when scikit-umfpack is installed, and raises ValueError for an exactly
    singular block.

    ``cache`` (with ``factor=True``): a dict a caller keeps for several solves
    with this same ``K`` object, e.g. one column per conductor. The free/fixed
    blocks and the SuperLU factor of each fixed node set and dtype are kept in
    it and reused, so every solve gives the numbers of a fresh call. The caller
    must not change ``K`` while the dict is in use.

    ``spd=True``: the caller knows the free block to be symmetric positive definite; it is factored with
    :func:`spd_splu` (a symmetric ordering, no pivoting), and an exactly singular block raises ValueError.
    Used by the 3D steady heat direct solves and, with ``factor`` and ``cache``, by the 3D electrostatic
    solve of a real permittivity. A ``cache`` belongs to callers that give the same ``spd`` and ``refined``.

    ``refined=True`` (with ``factor`` and ``spd``): every solve takes one step of iterative refinement
    (:class:`RefinedFactor`). Used by 2D magnetostatics, but for its planar solves.

    ``ordered`` (with ``cache``): ``ordered(free)`` gives a function of ``splu`` and the free block, a CSC matrix, that
    returns its factor in an order of the caller's or None (``galerkin._elimination.Elimination``); after None the block
    is factored as without it.

    A SciPy sparse matrix (``csr_matrix`` and the other ``*_matrix`` classes) is
    viewed as the sparse array of the same format, sharing its data, before the
    blocks are cut: the same entries and the same products, without building the
    matrix classes SciPy is deprecating.
    """
    key_matrix = K
    K = _as_sparse_array(K)
    n = K.shape[0]
    # Complex support: solve in complex arithmetic if K, f, or any boundary
    # value is complex.
    dtype = np.result_type(K.dtype, np.asarray(f).dtype,
                           *[np.asarray(v).dtype for v in dirichlet.values()])
    V = np.zeros(n, dtype=dtype)
    is_fixed = np.zeros(n, dtype=bool)

    for nodes, value in dirichlet.items():
        idx = np.asarray(nodes, dtype=int)
        V[idx] = value  # scalar, or an array of the same length as idx
        is_fixed[idx] = True

    free = np.where(~is_fixed)[0]
    fixed = np.where(is_fixed)[0]

    if factor and cache is not None:
        key = (id(key_matrix), fixed.tobytes())
        if key not in cache:
            K_F = K[free]
            cache[key] = (key_matrix, K_F[:, free], K_F[:, fixed], {})
        _, K_FF, K_FD, factors = cache[key]
        rhs = f[free] - K_FD @ V[fixed]
        # _superlu_solve, with the factor of each dtype made once.
        lu_dtype = np.promote_types(K_FF.dtype, rhs.dtype)
        if lu_dtype.str not in factors:
            lu = None if ordered is None else ordered(free)(functools.partial(factored, splu),
                                                            K_FF.astype(lu_dtype).tocsc())
            factors[lu_dtype.str] = _superlu_factor(K_FF, lu_dtype, spd=spd, refined=refined) if lu is None else _note(lu)
        V[free] = factors[lu_dtype.str].solve(np.asarray(rhs, dtype=lu_dtype))
        return V

    K_FF = K[free][:, free]
    K_FD = K[free][:, fixed]
    rhs = f[free] - K_FD @ V[fixed]

    if factor:
        V[free] = _superlu_solve(K_FF, rhs, spd=spd, refined=refined)
    elif spd:
        dtype = np.promote_types(K_FF.dtype, rhs.dtype)
        try:
            lu = spd_splu(K_FF.astype(dtype).tocsc())
        except RuntimeError as exc:
            raise ValueError(f"singular sparse matrix: {exc}") from exc
        V[free] = lu.solve(np.asarray(rhs, dtype=dtype))
    else:
        V[free] = spsolve(K_FF.tocsc(), rhs)
    return V


def scipy_solve_dirichlet_columns(K, loads, fixed, values):
    """Several :func:`scipy_solve_dirichlet` solves with one ``K``, one fixed node set and one factor.

    ``loads`` is (n, k), ``fixed`` the (m,) distinct fixed node indices and
    ``values`` their (m, k) prescribed values. Column j of the (n, k) result is
    ``scipy_solve_dirichlet(K, loads[:, j], {tuple(fixed): values[:, j]}, factor=True)``
    bit for bit, which is also ``spsolve``'s SuperLU result: the free block is
    factored once and every column is solved on its own, because one SuperLU
    solve of several columns rounds differently. An exactly singular free block
    raises ValueError. NumPy and SciPy data only.
    """
    loads, values, fixed = np.asarray(loads), np.asarray(values), np.asarray(fixed, dtype=int)
    n = K.shape[0]
    if loads.ndim != 2 or loads.shape[0] != n:
        raise ValueError(f"loads must have shape ({n}, k), got {loads.shape}")
    if fixed.ndim != 1 or values.shape != (len(fixed), loads.shape[1]):
        raise ValueError(f"values must have shape ({fixed.size}, {loads.shape[1]}) for "
                         f"{fixed.size} fixed nodes, got {values.shape}")
    nodes, cache = tuple(fixed.tolist()), {}
    columns = [scipy_solve_dirichlet(K, loads[:, j], {nodes: values[:, j]}, factor=True, cache=cache)
               for j in range(loads.shape[1])]
    return np.stack(columns, axis=1) if columns else np.zeros((n, 0), dtype=np.result_type(K.dtype, loads, values))


def _as_sparse_array(K):
    """``K`` as the SciPy sparse array of its format (sharing the data) if it is a sparse matrix."""
    if isinstance(K, sp.spmatrix):
        return getattr(sp, f"{K.format}_array")(K)
    return K


def _superlu_factor(A, dtype, spd=False, refined=False):
    """SuperLU's factor of ``A`` in ``dtype``, with :func:`spd_splu` if the caller knows ``A`` to be symmetric
    positive definite (``spd``), as a :class:`RefinedFactor` if ``refined``; ValueError for an exactly
    singular ``A``."""
    A = A.astype(dtype).tocsc()
    try:
        lu = _note(factored(spd_splu if spd else splu, A))
        return RefinedFactor(lu, A) if refined else lu
    except RuntimeError as exc:
        raise ValueError(f"singular sparse matrix: {exc}") from exc


def _superlu_solve(A, rhs, spd=False, refined=False):
    """``spsolve(A, rhs)`` with SuperLU, raising ValueError for an exactly singular ``A``.

    The dtype promotion is spsolve's, so the numbers are the same (``spd``: up to the rounding of another ordering).
    """
    dtype = np.promote_types(A.dtype, rhs.dtype)
    return _superlu_factor(A, dtype, spd=spd, refined=refined).solve(np.asarray(rhs, dtype=dtype))
