# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The direct solve of a 3D Taylor-Hood saddle-point system by nested dissection (``_saddle_point.Elimination``).

Package-private: galerkin.stokes3d and the 3D Navier-Stokes solvers share it.
"""
import numpy as np

from ._saddle_point import Elimination, unresolved
from ._stokes_common import EnclosedFactor


def factor(splu, system, nodes, free, pressures, mean=None, elimination=None):
    """(lu, elimination) of the CSC ``system`` [[A, B^T], [B, 0]], with the row and column of the zero-mean pressure
    condition ``mean`` when the flow is enclosed; RuntimeError when it is singular.

    nodes: (n, 3) the P2 nodes, the pressure nodes first; free: the free velocities 3 * node + component; pressures:
    their number. splu: SciPy's, as the calling module names it. elimination: that of an earlier system of the same
    pattern."""
    if elimination is None:
        first = 0 if mean is None else 1                           # an enclosed flow drops its first pressure
        owner = np.concatenate([free // 3, np.arange(first, pressures)])
        elimination = Elimination(nodes[owner], owner, np.arange(len(owner)) >= len(free))
    if mean is None:
        return elimination.factor(splu, system), elimination
    return EnclosedFactor(system, len(free), mean, lambda matrix: elimination.factor(splu, matrix)), elimination


def solve(splu, system, b, nodes, free, pressures, mean, refinements, elimination=None):
    """(x, elimination) with ``system @ x = b`` after ``refinements`` steps of iterative refinement; x is None when the
    factor is singular or x does not satisfy the momentum and the continuity equations (``_saddle_point.unresolved``),
    and the caller then factors with partial pivoting."""
    try:
        lu, elimination = factor(splu, system, nodes, free, pressures, mean, elimination)
    except RuntimeError:
        return None, elimination
    with np.errstate(all="ignore"):                                # a wrong factor may overflow
        x = lu.solve(b)
        for _ in range(refinements):
            x += lu.solve(b - system @ x)
        return (x if unresolved(system, x, b, len(free), pressures) is None else None), elimination
