# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Nested-dissection factors of the symmetric matrices of one solve, which share a pattern.

Internal module, consistent units: not part of galerkin's public API. The order (``core.dissection``) is made from the
first matrix and used for all; a small, thin or slender mesh, where making it takes longer than it saves, gets none.
"""
from ._pivot_check import clearly_regular
from .core.dissection import cross_section, dissected_factor, nested_dissection


class Elimination:
    """``Elimination(points, couplings)(factor, matrix)``: the factor of a symmetric CSC matrix, or None.

    points: (N, 3), the positions of the unknowns; groups: equal integers for the unknowns of one node (None: one
    each). couplings: the fewest couplings in a section of the mesh (``core.dissection.cross_section``) for which the
    order pays, a limit measured for each kind of matrix. refine: one step of iterative refinement in every solve, for
    matrices that are not positive definite. None is returned below the limit and when the factor fails its checks (a
    nearly singular matrix, a pivot at rounding level, or a check solve that is off); the caller then factors as it would
    without this module.
    ``factor`` is SciPy's ``splu``, as the calling module names it."""

    def __init__(self, points, couplings, *, groups=None, refine=False):
        self.points, self.couplings, self.groups, self.refine = points, couplings, groups, refine
        self.order, self.asked = None, False

    def __call__(self, factor, matrix):
        if not self.asked:
            self.asked = True
            if cross_section(matrix, self.points)[1] >= self.couplings:
                self.order = nested_dissection(matrix, self.points, self.groups)
        if self.order is None:
            return None
        return dissected_factor(factor, matrix, None, order=self.order, refine=self.refine, accepted=clearly_regular)


def of_components(nodes, free, couplings, *, refine=False):
    """The Elimination of a vector problem in space: ``free`` holds the unknowns' indices ``3 * node + component``."""
    owner = free // 3
    return Elimination(nodes[owner], couplings, groups=owner, refine=refine)
