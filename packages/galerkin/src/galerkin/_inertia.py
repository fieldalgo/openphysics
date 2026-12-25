# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The number of negative eigenvalues of a sparse symmetric matrix, from one factorization.

Internal module, consistent units: not part of galerkin's public API. With pivots taken from the diagonal alone,
P A P^T = L D L^T, and by Sylvester's law of inertia the negative entries of D are as many as the negative eigenvalues
of A. SuperLU returns U = D L^T, whose diagonal is D. A factor with pivots from off the diagonal, which ``splu``
makes by default, does not have this property: its count is wrong (14 for 2 in one tangent).
"""
import numpy as np
from scipy.sparse.linalg import splu

from ._memory import available_memory
from .core.dissection import backward_error

#: no sign is given when an eigenvalue relative to the diagonal is closer to zero than this. In converged tangents of slender
#: bars, up to 1,000 times as long as thick, rounding moved the lowest one by at most 2e-16. The limit cannot be much larger:
#: at 1.1 times its buckling load the eigenvalue of a bar 300 times as long as thick is -3e-11, and it falls with the fourth power
NEAR_ZERO = 1e-14
#: steps of inverse iteration that find the eigenvalue nearest to zero
STEPS = 4
#: the largest backward error of the check solve of a factor whose pivots were not chosen by size
TOLERANCE = 1e-8
#: bytes that reading U takes for each stored entry of the factor: SciPy copies L with it
COPY_BYTES = 20
#: why a count was not given
MEMORY = "the memory left does not suffice for reading the factor of the tangent stiffness"
ACCURACY = "the factor of the tangent stiffness is not accurate enough"
CRITICAL = "the state is within rounding of a critical load, where a stable equilibrium turns unstable"


def _room(size):
    """Whether ``size`` bytes are available, as far as the system says."""
    available = available_memory()
    return available is None or size < available


def _nearest_to_zero(matrix, lu):
    """The size of the eigenvalue of ``matrix``, relative to its diagonal, that is nearest to zero; never too small."""
    scale = np.sqrt(np.abs(matrix.diagonal()))
    x = np.random.default_rng(0).standard_normal(len(scale))
    size = np.inf
    with np.errstate(all="ignore"):
        for _ in range(STEPS):
            y = scale * lu.solve(scale * (x / np.linalg.norm(x)))
            growth = float(np.linalg.norm(y))
            if not np.isfinite(growth) or growth == 0:
                return 0.0
            size, x = min(size, 1 / growth), y
    return size


def negative_eigenvalues(matrix, order=None):
    """(how many eigenvalues of the symmetric CSC ``matrix`` are negative, ""), or (None, why it cannot be told): one of
    ``MEMORY``, ``ACCURACY`` and ``CRITICAL``.

    order: an elimination order of the unknowns that suits the pattern; None for minimum degree."""
    if matrix.shape[0] == 0:
        return 0, ""
    if order is not None:
        matrix = matrix[order][:, order].tocsc()
    try:
        lu = splu(matrix, permc_spec="MMD_AT_PLUS_A" if order is None else "NATURAL", diag_pivot_thresh=0.0,
                  options={"SymmetricMode": True})
        if not _nearest_to_zero(matrix, lu) > NEAR_ZERO:
            return None, CRITICAL
        if not np.array_equal(lu.perm_r, lu.perm_c) or not backward_error(matrix, lu) <= TOLERANCE:
            return None, ACCURACY
        if not _room(COPY_BYTES*lu.nnz):
            return None, MEMORY
        return int(np.count_nonzero(lu.U.diagonal() < 0)), ""
    except MemoryError:
        return None, MEMORY
    except RuntimeError:                                      # an exactly zero pivot
        return None, CRITICAL
