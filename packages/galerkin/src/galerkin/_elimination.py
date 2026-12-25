# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nested-dissection factors of the symmetric matrices of one solve, which share a pattern.

Internal module, consistent units: not part of galerkin's public API. The order (``core.dissection``) is made from the
first matrix and used for all; a small, thin or slender mesh, where making it takes longer than it saves, gets none.
With ``definite`` the matrix is factored by dense fronts in that order (``core.cholesky``), else by SuperLU. The fronts of
scalar problems are small and their solves slower than SuperLU's, so transient heat, with a solve for every step, does
without: 100 steps on 41,650 nodes took 19 s against 16 s.
"""
import numpy as np

from ._pivot_check import NEAR_SINGULAR, clearly_regular, reciprocal_condition
from .core.cholesky import Fronts
from .core.dissection import cross_section, dissected_factor, nested_dissection

#: The couplings in a section of the mesh from which the dense fronts of a definite matrix pay, made for one factor and
#: for many (measured 2026-12-24 on one thread, elasticity on cubes, plates and bars of linear and ten-node elements: order,
#: fronts and factor take 0.03 to 0.92 of the time of SuperLU's minimum degree from 8,000 on, but for 1.15 on a thin plate
#: of linear elements at 11,500; a factor with the fronts at hand takes 0.4 of it at 4,000).
DEFINITE_COUPLINGS, REPEATED_COUPLINGS = 8000, 4000


class Elimination:
    """``Elimination(points, couplings)(factor, matrix)``: the factor of a symmetric CSC matrix, or None.

    points: (N, 3), the positions of the unknowns; groups: equal integers for the unknowns of one node (None: one
    each). couplings: the fewest couplings in a section of the mesh (``core.dissection.cross_section``) for which the
    order pays, a limit measured for each kind of matrix. definite: the matrices are real and should be positive
    definite; one that is not gives None. refine: one step of iterative refinement in every solve, for
    matrices that are not positive definite. None is returned below the limit and when the factor fails its checks (a
    nearly singular matrix, a pivot at rounding level, or a check solve that is off); the caller then factors as it would
    without this module.
    ``factor`` is SciPy's ``splu``, as the calling module names it."""

    def __init__(self, points, couplings, *, groups=None, refine=False, definite=False):
        self.points, self.couplings, self.groups, self.refine = points, couplings, groups, refine
        self.definite, self.pays, self.order, self.fronts = definite, None, None, None

    def __call__(self, factor, matrix):
        if self.pays is None:
            self.pays = cross_section(matrix, self.points)[1] >= self.couplings
        if not self.pays:
            return None
        if self.definite:
            return self._cholesky(matrix)
        if self.order is None:
            self.order = nested_dissection(matrix, self.points, self.groups)
        return dissected_factor(factor, matrix, None, order=self.order, refine=self.refine, accepted=clearly_regular)


    def entries(self, matrix):
        """The numbers the dense fronts of ``matrix`` will hold, known before they are computed; None below the limit of
        couplings, and for a pattern the fronts refuse. The fronts are kept for the factor."""
        if self.pays is None:
            self.pays = cross_section(matrix, self.points)[1] >= self.couplings
        if not self.pays:
            return None
        try:
            self.fronts = Fronts(matrix, self.points, self.groups)
        except ValueError:
            return None
        own = np.diff(self.fronts.ends)
        return int(sum(n * (n + len(front[0])) for n, front in zip(own.tolist(), self.fronts.fronts)))

    def _cholesky(self, matrix):
        if not matrix.has_canonical_format:
            matrix = matrix.copy()
            matrix.sum_duplicates()
        try:
            if self.fronts is None or not all(map(np.array_equal, self.fronts.pattern, (matrix.indptr, matrix.indices))):
                self.fronts = Fronts(matrix, self.points, self.groups)
            lu = self.fronts.factor(matrix)
        except ValueError:                       # NotPositive, or a pattern that rounding left unsymmetric (an exact zero)
            return None
        return lu if reciprocal_condition(matrix, lu) > NEAR_SINGULAR else None


def of_components(nodes, free, couplings, *, refine=False, definite=False):
    """The Elimination of a vector problem in space: ``free`` holds the unknowns' indices ``3 * node + component``."""
    owner = free // 3
    return Elimination(nodes[owner], couplings, groups=owner, refine=refine, definite=definite)
