# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The direct solve of a 3D Taylor-Hood saddle-point system by nested dissection (``_saddle_point.Elimination``).

Package-private: galerkin.stokes3d and the 3D Navier-Stokes solvers share it.
"""
import numpy as np

from ._saddle_point import Elimination, unresolved
from ._stokes_common import EnclosedFactor


def factor(splu, system, elimination, velocities, mean=None):
    """The factor of the CSC ``system`` [[A, B^T], [B, 0]] of ``velocities`` free velocities, with the row and column of
    the zero-mean pressure condition ``mean`` when the flow is enclosed; RuntimeError when it is singular. splu: SciPy's,
    as the calling module names it."""
    if mean is None:
        return elimination.factor(splu, system)
    return EnclosedFactor(system, velocities, mean, lambda matrix: elimination.factor(splu, matrix))


def elimination_of(nodes, free, pressures, enclosed):
    """The Elimination of a flow on the P2 ``nodes`` (n, 3), the pressure nodes first: ``free`` are the free velocities
    3 * node + component, ``pressures`` the number of pressures, the first of which an enclosed flow drops."""
    owner = np.concatenate([free // 3, np.arange(1 if enclosed else 0, pressures)])
    return Elimination(nodes[owner], owner, np.arange(len(owner)) >= len(free))


def solve(splu, system, b, elimination, velocities, pressures, mean, refinements):
    """x with ``system @ x = b`` after ``refinements`` steps of iterative refinement; None when the factor is singular or
    x does not satisfy the momentum and the continuity equations (``_saddle_point.unresolved``), and for every system
    after that. The caller then factors with partial pivoting and says so (``elimination.pivoted``)."""
    if elimination.failed:
        return None
    try:
        with np.errstate(all="ignore"):                            # a wrong factor may overflow
            lu = factor(splu, system, elimination, velocities, mean)
            x = lu.solve(b)
            for _ in range(refinements):
                x += lu.solve(b - system @ x)
            if unresolved(system, x, b, velocities, pressures) is None:
                return x
    except RuntimeError:
        pass
    elimination.failed = True
    return None
