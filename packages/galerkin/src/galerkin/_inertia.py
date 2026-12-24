# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The number of negative eigenvalues of a sparse symmetric matrix, from one factorization.

Internal module, consistent units: not part of galerkin's public API. With pivots taken from the diagonal alone,
P A P^T = L D L^T, and by Sylvester's law of inertia the negative entries of D are as many as the negative eigenvalues
of A. SuperLU returns U = D L^T, whose diagonal is D. A factor with pivots from off the diagonal, which ``splu``
makes by default, does not have this property: its count is wrong (14 for 2 in one tangent).
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from ._memory import available_memory
from .core.dissection import backward_error

#: eigenvalues above minus this part of the diagonal count as zero, not as negative. The rounding of a converged solve,
#: which differs between machines and numbers of threads, moves an eigenvalue by much less, so a matrix that is singular
#: but for rounding is not called indefinite
ZERO = 1e-9
#: the largest backward error of the check solve of a factor whose pivots were not chosen by size
TOLERANCE = 1e-8
#: bytes that reading U takes for each stored entry of the factor: SciPy copies L with it
COPY_BYTES = 20


def _room(size):
    """Whether ``size`` bytes are available, as far as the system says."""
    available = available_memory()
    return available is None or size < available


def negative_eigenvalues(matrix, order=None):
    """How many eigenvalues of the symmetric CSC ``matrix`` are negative; None when it cannot be told: the memory
    does not suffice, or the factor without pivoting by size is not accurate.

    order: an elimination order of the unknowns that suits the pattern; None for minimum degree. The eigenvalues
    are those relative to the diagonal, whose signs are the matrix's own, and ``ZERO`` is the limit for them."""
    if matrix.shape[0] == 0:
        return 0
    shifted = (matrix + sparse.diags(ZERO*np.abs(matrix.diagonal()))).tocsc()
    if order is not None:
        shifted = shifted[order][:, order].tocsc()
    try:
        lu = splu(shifted, permc_spec="MMD_AT_PLUS_A" if order is None else "NATURAL", diag_pivot_thresh=0.0,
                  options={"SymmetricMode": True})
        if (not np.array_equal(lu.perm_r, lu.perm_c) or not backward_error(shifted, lu) <= TOLERANCE
                or not _room(COPY_BYTES*lu.nnz)):
            return None
        return int(np.count_nonzero(lu.U.diagonal() < 0))
    except (RuntimeError, MemoryError):                       # an exactly zero pivot, or no room
        return None
