# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: the modes a shift-invert search has skipped.

One Lanczos start vector meets the second copy of a repeated eigenvalue, or a mode of another symmetry than its own, by
rounding alone. A search can then return the next higher mode in its place and say nothing.
"""
import numpy as np
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh
from .core.solve import splu

from ._pivot_check import PIVOT_TOLERANCE
from .core.dissection import backward_error
from .core.eigen import arpack_rng, stalled
from .core.solve import spd_options

#: the modes are counted this far below the highest returned one, relative to it and a hundredth of the shift: the shift can be
#: many times the lowest modes of a thin mesh, and zero modes come out at about 1e-10 of it
MARGIN = 1e-6
#: largest backward error of a check solve with a factor whose pivots are counted
BACKWARD_ERROR = 1e-10
#: searches in a row that may find none of the missing modes
FRUITLESS = 3
#: modes looked for in one search, and its iterations
AT_ONCE, ITERATIONS = 3, 200
#: the Krylov vectors after one that ARPACK could not restart (its error 3)
WIDER = 60


class Skipped(ValueError):
    """Modes below the highest returned one are missing, or may be."""


class Uncounted(Skipped):
    """Rounding hides how many modes lie below the highest returned one."""


def negative_eigenvalues(matrix, order=None):
    """How many eigenvalues of a sparse symmetric matrix are negative, or None if a pivot vanished or is what rounding left
    of its diagonal entry: with diagonal pivots only, the signs of U's diagonal are the inertia (Sylvester). ``order``: a fill-reducing one (``core.dissection``)."""
    options = spd_options()
    if order is not None:
        matrix, options["permc_spec"] = matrix.tocsr()[order][:, order], "NATURAL"
    try:
        factor = splu(matrix.tocsc(), **options)
    except RuntimeError:
        return None
    if not backward_error(matrix.tocsc(), factor) <= BACKWARD_ERROR:       # a small pivot on the way spoils those after it
        return None
    pivots, given = factor.U.diagonal(), np.abs(matrix.diagonal())[np.argsort(factor.perm_c)]
    if not np.array_equal(factor.perm_r, factor.perm_c) or np.any(np.abs(pivots) <= PIVOT_TOLERANCE * given):
        return None
    return int(np.sum(pivots < 0))


def complete(values, vectors, *, mass, shift, inverse, count_below, margin=MARGIN):
    """The ``len(values)`` lowest eigenpairs, given those that a search about ``shift`` <= 0 returned, ascending.

    ``inverse(x)`` applies (K - shift M)^-1 and ``count_below(cut)`` counts the eigenvalues of K x = lambda M x below
    ``cut`` (None: unknown). A complete set is returned as it came. Otherwise the search is repeated with the modes found
    so far deflated, a few at a time: a start vector meets the copies of one eigenvalue only one by one. ``vectors`` are
    M-orthonormal columns. The count is taken ``margin`` below the highest one, relative to it."""
    count, size = len(values), len(vectors)
    highest = values[count - 1]
    for margin in (margin, 2 * margin, 5 * margin):                  # another cut where a pivot vanishes
        cut = highest - margin * (highest - 0.01 * shift)
        below = count_below(cut)
        if below is not None:
            break
    else:
        raise Uncounted("the modes below the highest returned frequency could not be counted; ask for another mode_count")
    rng = np.random.default_rng(1)
    fruitless, space = 0, {}
    while (missing := below - int(np.sum(values < cut))) > 0:
        wanted = min(missing, AT_ONCE, size - 2 - vectors.shape[1])
        if fruitless == FRUITLESS or wanted < 1:
            raise Skipped(f"{missing} mode(s) below the highest returned frequency were not found")
        weighted = mass @ vectors

        def deflated(x, found=vectors, weighted=weighted):
            y = inverse(np.ravel(x))
            return y - found @ (weighted.T @ y)
        operator = LinearOperator((size, size), matvec=deflated, dtype=float)
        try:
            more, new = eigsh(operator, k=wanted, M=mass, sigma=shift, which="LM", OPinv=operator, maxiter=ITERATIONS,
                              v0=deflated(rng.standard_normal(size)), **space, **arpack_rng("eigsh"))
        except ArpackError as stopped:                               # what has converged is kept
            if not stalled(stopped):
                raise
            if not hasattr(stopped, "eigenvalues"):                  # nothing has: a wider space from here on
                space = {"ncv": min(size, WIDER)}
            more = getattr(stopped, "eigenvalues", np.empty(0))
            new = getattr(stopped, "eigenvectors", np.empty((size, 0)))
        fruitless = 0 if np.any(more < cut) else fruitless + 1
        values, vectors = np.concatenate([values, more]), np.column_stack([vectors, new])
        order = np.argsort(values, kind="stable")
        values, vectors = values[order], vectors[:, order]
    # everything below the cut is there, so the lowest ``count`` are
    return values[:count], vectors[:, :count]
