# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A fill-reducing order of a sparse symmetric matrix from the positions of its unknowns.

Internal module, consistent units: not part of galerkin's public API. Geometric nested dissection: the unknowns
are split by a plane, those on one side that the matrix couples to the other side form a separator, and the two
halves are ordered before it, recursively. In three dimensions the factor fills less than with SuperLU's minimum
degree (second-order edge elements, 149,264 unknowns: 1.2e8 factor entries and 32 s against 162 s).
"""
import numpy as np
import scipy.sparse as sp

#: Parts of at most this many groups are not split further.
LEAF = 20
#: The planes tried along each axis: these quantiles of the part's coordinates.
QUANTILES = (0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65)


def nested_dissection(matrix, points, groups=None):
    """The order (N,) in which to eliminate the unknowns: ``matrix[order][:, order]`` is factored as it stands.

    matrix: square and sparse with a symmetric pattern; only the pattern is read. points: (N, 3) positions.
    groups: (N,) integers, equal for unknowns that sit at one point and are kept together (None: each alone).
    The planes are chosen in coordinates rounded to 1e-9 of the extent, so rounding does not move them."""
    points = np.asarray(points, dtype=float)
    size = matrix.shape[0]
    if points.shape != (size, 3):
        raise ValueError(f"points must have shape ({size}, 3)")
    if not size:
        return np.zeros(0, dtype=int)
    _, first, group = np.unique(np.arange(size) if groups is None else groups, return_index=True, return_inverse=True)
    low = points.min(axis=0)
    extent = max(float(np.max(points.max(axis=0) - low)), np.finfo(float).tiny)
    position = np.round((points[first] - low) / extent * 1e9)
    entries = matrix.tocoo()
    count = len(first)
    graph = sp.csr_array((np.ones(entries.nnz), (group[entries.row], group[entries.col])), shape=(count, count))
    parts, stack = [], [np.arange(count)]
    # depth first, the separator eliminated last: the parts are collected in reverse
    while stack:
        part = stack.pop()
        split = _split(graph, position, part) if len(part) > LEAF else None
        if split is None:
            parts.append(part)
        else:
            separator, halves = split
            parts.append(separator)
            stack.extend(halves)
    rank = np.empty(count, dtype=int)
    rank[np.concatenate(parts[::-1])] = np.arange(count)
    return np.argsort(rank[group], kind="stable")


def _split(graph, position, part):
    """(separator, (half, half)) of the groups ``part`` with the smallest separator, uneven halves counted worse;
    None when no plane leaves a fifth of the groups on each side."""
    size, best = len(part), None
    local = graph[part][:, part]
    for axis in range(position.shape[1]):
        value = position[part, axis]
        for plane in np.unique(np.quantile(value, QUANTILES, method="lower")):
            below = value < plane
            if not 0.2 * size <= below.sum() <= 0.8 * size:
                continue
            for side in (below, ~below):
                separator = side & (local @ (~side).astype(float) > 0)
                cut = int(separator.sum())
                rest = size - cut
                larger = max(int((side & ~separator).sum()), int((~side).sum()))
                cost = cut * (1.0 + max(0.0, larger / rest - 0.5))
                if best is None or cost < best[0]:
                    best = (cost, separator, side)
    if best is None:
        return None
    _, separator, side = best
    return part[separator], (part[side & ~separator], part[~side])


class OrderedFactor:
    """SuperLU's factor of ``matrix[order][:, order]``, solving in the original order of the unknowns.

    refined: the matrix, when every solve is to be followed by one step of iterative refinement: x + F(b - A x)."""

    def __init__(self, lu, order, refined=None):
        self.lu, self.order, self.refined = lu, order, refined

    @property
    def shape(self):
        return self.lu.shape

    @property
    def nnz(self):
        return self.lu.nnz

    @property
    def L(self):                                                            # noqa: E743 - SuperLU's own name
        return self.lu.L

    @property
    def U(self):
        """SuperLU's U, its rows and columns in the elimination order."""
        return self.lu.U

    def solve(self, b, trans="N"):
        x = self._solve(b, trans)
        if self.refined is None:
            return x
        matrix = {"N": self.refined, "T": self.refined.T, "H": self.refined.conj().T}[trans]
        return x + self._solve(b - matrix @ x, trans)

    def _solve(self, b, trans):
        x = np.empty_like(b)
        x[self.order] = self.lu.solve(b[self.order], trans=trans)
        return x
