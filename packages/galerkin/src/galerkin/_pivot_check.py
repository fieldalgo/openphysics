# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The resonance check of the 3D wave solvers' sparse factors, without copying the factor when the system is regular.

Internal module, consistent units: not part of galerkin's public API. A frequency on a resonance shows as a pivot at
rounding level of the largest one, min |u_kk| <= PIVOT_TOLERANCE max |u_kk|. SciPy gives U only as a copy, and reading
it copies L as well (20 bytes per stored entry, more than SuperLU itself holds), so a system whose factor fitted in
memory could fail on the check. ``pivots_accepted`` therefore reads the pivots only when the system may be singular:
||A^-1|| is estimated from below by three solves from a fixed vector (A^-1, A^-H, A^-1, each normalized), and the
pivots are read when 1 / (||A||_inf ||A^-1||) is at most SCREEN, or not finite. The refusal itself is decided by the
pivots alone, with the threshold unchanged. A pivot at 2e-13 of the largest means a condition number of about its
inverse, up to the growth in L; SCREEN lies more than three decades above that.

``frame3d`` uses it on its Jacobi-scaled stiffness with its own tolerance, 1e-12, three decades below SCREEN.
``vibroacoustics3d`` does not: its coupled, scaled systems have estimates near SCREEN away from any resonance, so its
pivots were read anyway and no memory was saved.
"""
import numpy as np

PIVOT_TOLERANCE = 1e3*np.finfo(float).eps
SCREEN = 1e-9
#: A factor without partial pivoting is not trusted for a system this near singular. Of 252 acoustic solves beside and
#: away from resonances, those that partial pivoting refuses have an estimate of 1.3e-16 at most, and from 1e-12 on the two
#: factors agree to 2e-6.
NEAR_SINGULAR = 1e-12


def reciprocal_condition(matrix, lu):
    """1 / (||A||_inf s), s the estimate of ||A^-1||_2 from three solves with ``lu``; 0.0 when it is not finite."""
    n = matrix.shape[0]
    with np.errstate(all="ignore"):
        x = (np.exp(1j*np.arange(n)) if matrix.dtype.kind == "c" else np.cos(np.arange(n)))/np.sqrt(n)
        for trans in ("N", "H", "N"):
            x = lu.solve(x, trans=trans)
            growth = float(np.linalg.norm(x))
            if not (np.isfinite(growth) and growth > 0.0):
                return 0.0
            x = x/growth
        value = 1.0/(float(abs(matrix).sum(axis=1).max())*growth)
    return value if np.isfinite(value) else 0.0


def pivots_accepted(matrix, lu, tolerance=PIVOT_TOLERANCE):
    """Whether ``lu``, the factor of ``matrix``, has no pivot at or below ``tolerance`` times its largest."""
    if matrix.shape[0] and reciprocal_condition(matrix, lu) > SCREEN:
        return True
    return _no_rounding_pivot(lu, tolerance)


def _no_rounding_pivot(lu, tolerance):
    pivots = np.abs(lu.U.diagonal())
    return bool(pivots.size) and bool(pivots.min() > tolerance*pivots.max())


def clearly_regular(matrix, lu):
    """Whether ``lu``, a factor of ``matrix`` made without partial pivoting, may stand: not when the system is within
    NEAR_SINGULAR of singular, nor when a pivot is at rounding level (``pivots_accepted``).

    Beside a resonance the smallest pivot depends on the elimination order, and a factor in another order can pass the
    pivot test where the one with partial pivoting is refused: solutions of 1e13 Pa and more were returned for acoustic
    systems refused before. The caller then factors with partial pivoting, whose own test decides as it always did."""
    if not matrix.shape[0]:
        return pivots_accepted(matrix, lu)
    condition = reciprocal_condition(matrix, lu)
    if condition > SCREEN:
        return True
    return condition > NEAR_SINGULAR and _no_rounding_pivot(lu, PIVOT_TOLERANCE)
