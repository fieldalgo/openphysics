# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elimination order of the 3D liquid-metal systems, and their direct solve without pivoting (package-private).

SuperLU's own order (COLAMD, with row exchanges) fills the factors of these systems two to three times more than nested
dissection: the body is halved again and again, and the unknowns that couple the halves are eliminated after both.
Every part ends with its pressures. A pressure has no diagonal entry, and only the elimination of velocities that it
couples to gives it a pivot; with that no rows need to be exchanged. Nothing proves this for every system, so the
solution counts only if its residual passes ``RESIDUAL`` in every row, and otherwise the factorization with pivoting
answers and ``MhdFactorizationWarning`` says so.
"""
import numpy as np
from scipy.sparse import csc_array, csr_array
from scipy.sparse.linalg import splu

__all__ = ["DISSECTION", "PIVOTING", "MhdFactorizationWarning", "Ordering", "row_residual"]

DISSECTION, PIVOTING = "nested dissection", "partial pivoting"
#: the largest |b - K x|/(|K| |x| + |b|) over the rows that a solution without pivoting may leave
RESIDUAL = 1e-13
#: refinement steps at least and at most
REFINEMENTS = (2, 5)
#: above this many equations there is no second try with pivoting: its factors do not fit in 14 GB
PIVOTING_LIMIT = 120_000
#: parts of at most this many places are not cut
LEAF = 60
#: a cut leaves at most this share of the unknowns on one side
BALANCE = 0.7


class MhdFactorizationWarning(UserWarning):
    """The fast factorization failed its residual test and the slower one with pivoting gave the result.

    ``residual`` is the one that failed, or None where the factorization itself did.
    """

    def __init__(self, message, residual=None):
        super().__init__(message)
        self.residual = residual


def row_residual(system, x, right):
    """The largest |b - K x|/(|K| |x| + |b|) over the rows; infinite if x is not finite."""
    if not np.all(np.isfinite(x)):
        return np.inf
    size = abs(system)@abs(x)+abs(right)
    gap = abs(right-system@x)
    return float(np.max(gap[size > 0]/size[size > 0], initial=0.0))


def _separate(graph, ranks, weight):
    """The places (P,) of ``graph`` as parts in the order of elimination: half, other half, what joins them."""
    side = np.zeros(len(weight), dtype=np.int8)

    def cut(part):
        best, total = None, weight[part].sum()
        for rank in ranks[part].T:
            middle = np.median(rank)
            for level in (middle, middle-1):
                low = rank <= level
                if low.all() or not low.any():
                    continue
                side[part] = np.where(low, 1, 2)
                inside = part[low]
                rows = graph[inside]
                touching = np.zeros(len(inside), dtype=bool)
                touching[np.repeat(np.arange(len(inside)), np.diff(rows.indptr))[side[rows.indices] == 2]] = True
                side[part] = 0
                joint, rest, other = inside[touching], inside[~touching], part[~low]
                size = weight[joint].sum()
                if max(weight[rest].sum(), weight[other].sum()) <= BALANCE*total and (best is None or size < best[0]):
                    best = size, rest, other, joint
        return best

    out, waiting = [], [np.arange(len(weight))]
    while waiting:                                    # backwards: what is found first is eliminated last
        part = waiting.pop()
        best = cut(part) if len(part) > LEAF else None
        if best is None:
            out.append(part)
            continue
        _size, rest, other, joint = best
        out.append(joint)
        waiting += [rest, other]
    return out[::-1]


def elimination_order(system, places, pressure):
    """(n,) the unknowns of ``system`` in the order of elimination; ``places`` (n, 3), ``pressure`` (n,) bool."""
    system = csr_array(system)
    grid = np.round((places-places.min(axis=0))/max(np.ptp(places, axis=0).max(), np.finfo(float).tiny), 9)
    grid, place = np.unique(grid, axis=0, return_inverse=True)
    place = place.ravel()
    row, column = system.tocoo().coords
    graph = csr_array((np.ones(len(row)), (place[row], place[column])), shape=(len(grid),)*2)
    ranks = np.column_stack([np.unique(line, return_inverse=True)[1].ravel() for line in grid.T])
    part, position = np.empty(len(grid), dtype=int), np.empty(len(grid), dtype=int)
    start = 0
    for number, members in enumerate(_separate(graph, ranks, np.bincount(place, minlength=len(grid)))):
        part[members], position[members] = number, np.arange(start, start+len(members))
        start += len(members)
    return np.lexsort((position[place], pressure, part[place]))


class Ordering:
    """How the systems of one 3D flow are solved; ``nodes`` are those of the quadratic mesh, vertices first.

    ``used`` tells which factorization gave the last solution and ``failed`` the residual of the one without pivoting
    when it did not pass (infinite when it broke down), else None.
    """

    def __init__(self, nodes):
        self.nodes = nodes
        self.used, self.failed = DISSECTION, None
        self._order = None

    def factor(self, system, places, pressure):
        """``solve`` of the system without its dense gauge row; the order is that of the first system."""
        if self._order is None or len(self._order) != system.shape[0]:
            self._order = elimination_order(system, places, pressure)
        order = self._order
        factor = splu(csc_array(csr_array(system)[order][:, order]), permc_spec="NATURAL", diag_pivot_thresh=0.0,
                      options={"SymmetricMode": True})

        def solve(right):
            out = np.empty_like(right)
            out[order] = factor.solve(right[order])
            return out
        return solve
