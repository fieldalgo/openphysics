# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: the modes a shift-invert search has skipped.

One Lanczos start vector meets the second copy of a repeated eigenvalue, or a mode of another symmetry than its own, by
rounding alone. A search can then return the next higher mode in its place and say nothing.
"""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh, splu

from .core.eigen import arpack_rng
from .core.solve import spd_options

#: the modes are counted this far (relative to the distance from the shift) below the highest returned one
MARGIN = 1e-6
#: searches in a row that may find none of the missing modes
FRUITLESS = 3


def negative_eigenvalues(matrix, order=None):
    """How many eigenvalues of a sparse symmetric matrix are negative, or None if a pivot vanished: with diagonal pivots
    only, the signs of U's diagonal are the inertia (Sylvester). ``order``: a fill-reducing one (``core.dissection``)."""
    options = spd_options()
    if order is not None:
        matrix, options["permc_spec"] = matrix.tocsr()[order][:, order], "NATURAL"
    try:
        factor = splu(matrix.tocsc(), **options)
    except RuntimeError:
        return None
    return int(np.sum(factor.U.diagonal() < 0)) if np.array_equal(factor.perm_r, factor.perm_c) else None


def complete(values, vectors, *, mass, shift, inverse, count_below):
    """The ``len(values)`` lowest eigenpairs, given those that a search about ``shift`` < 0 returned, ascending.

    ``inverse(x)`` applies (K - shift M)^-1 and ``count_below(cut)`` counts the eigenvalues of K x = lambda M x below
    ``cut`` (None: unknown). A complete set is returned as it came. Otherwise the search is repeated with the modes found
    so far deflated. ``vectors`` are M-orthonormal columns."""
    count, size = len(values), len(vectors)
    rng = np.random.default_rng(1)
    fruitless = 0
    while True:
        highest = values[count - 1]
        if highest <= abs(shift):                              # zero modes only: any of them will do
            return values[:count], vectors[:, :count]
        for margin in (MARGIN, 2 * MARGIN, 5 * MARGIN):              # another cut where a pivot vanishes
            cut = highest - margin * (highest - shift)
            below = count_below(cut)
            if below is not None:
                break
        else:
            raise ValueError("the modes below the highest returned frequency could not be counted; ask for another mode_count")
        missing = below - int(np.sum(values < cut))
        if missing <= 0:
            return values[:count], vectors[:, :count]
        if fruitless == FRUITLESS or vectors.shape[1] + missing >= size - 1:
            raise ValueError(f"{missing} mode(s) below the highest returned frequency were not found")
        weighted = mass @ vectors

        def deflated(x, found=vectors, weighted=weighted):
            y = inverse(np.ravel(x))
            return y - found @ (weighted.T @ y)
        operator = LinearOperator((size, size), matvec=deflated, dtype=float)
        more, new = eigsh(operator, k=missing, M=mass, sigma=shift, which="LM", OPinv=operator,
                          v0=deflated(rng.standard_normal(size)), **arpack_rng("eigsh"))
        fruitless = 0 if np.min(more) < highest else fruitless + 1
        values, vectors = np.concatenate([values, more]), np.column_stack([vectors, new])
        order = np.argsort(values, kind="stable")
        values, vectors = values[order], vectors[:, order]
