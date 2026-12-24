# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The direct solve of a 3D Taylor-Hood saddle-point system by nested dissection with diagonal pivots.

Package-private: galerkin.stokes3d and the 3D Navier-Stokes solvers share it. Within every part of the dissection the
velocities are eliminated before the pressures, so a pressure's zero diagonal has been filled by the velocities around
it when its turn comes, and SuperLU needs no row exchanges, which would fill the factor. The velocity block need not be
symmetric; its pattern is. Nothing bounds the pivots from below, so the solution is checked, not the factor.
"""
import numpy as np

from ._saddle_point import unresolved
from ._stokes_common import EnclosedFactor
from .core.dissection import OrderedFactor, nested_dissection


def factor(splu, system, nodes, free, pressures, mean=None, order=None):
    """(lu, order) of the CSC ``system`` [[A, B^T], [B, 0]], with the row and column of the zero-mean pressure
    condition ``mean`` when the flow is enclosed; RuntimeError when it is singular.

    nodes: (n, 3) the P2 nodes, the pressure nodes first; free: the free velocities 3 * node + component; pressures:
    their number. splu: SciPy's, as the calling module names it. order: that of an earlier system of the same pattern."""
    first = 0 if mean is None else 1                               # an enclosed flow drops its first pressure
    owner = np.concatenate([free // 3, np.arange(first, pressures)])
    made = [order]

    def ordered(matrix):
        if made[0] is None:
            made[0] = nested_dissection(matrix, nodes[owner], owner, last=np.arange(len(owner)) >= len(free))
        lu = splu(matrix[made[0]][:, made[0]].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0,
                  options={"SymmetricMode": True})
        return OrderedFactor(lu, made[0])

    lu = ordered(system) if mean is None else EnclosedFactor(system, len(free), mean, ordered)
    return lu, made[0]


def solve(splu, system, b, nodes, free, pressures, mean, refinements, order=None):
    """(x, order) with ``system @ x = b`` after ``refinements`` steps of iterative refinement; x is None when the
    factor is singular or x does not satisfy the momentum and the continuity equations (``_saddle_point.unresolved``),
    and the caller then factors with partial pivoting."""
    try:
        lu, order = factor(splu, system, nodes, free, pressures, mean, order)
    except RuntimeError:
        return None, order
    with np.errstate(all="ignore"):                                # a wrong factor may overflow
        x = lu.solve(b)
        for _ in range(refinements):
            x += lu.solve(b - system @ x)
        return (x if unresolved(system, x, b, len(free), pressures) is None else None), order
