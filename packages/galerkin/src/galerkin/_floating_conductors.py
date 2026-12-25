# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Good conductors that no terminal touches, for galerkin.electric3d: a check of their net current, and their potentials.

Package-private. The potential of a conductor inside an insulator is set by the current that crosses the insulator, and
that current must add up to zero. Beside a conductor that carries current it can be 1e16 times smaller than what the
largest node sees, so no residual shows that it does not, and in the assembled matrix the conductor's own entries have
rounded it away: a factorization then takes any potential for it. Each such conductor is one unknown here, solved for from
the currents across its surface alone.
"""
from itertools import combinations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree
from scipy.sparse.linalg import LinearOperator, cg

from ._potential_differences import exact_differences

#: a conductor is better by this factor than all that touches it
GAP = 1e3
#: conductivities that differ by less than this factor, as with the temperature in one body, are one material
ALIKE = 1.01
#: the net current of a conductor over the sum of the magnitudes that cross its surface: above START its potential is
#: solved for, and a solution above ACCEPT is refused
START, ACCEPT = 1e-8, 1e-10
#: rounds of ``corrected`` at most, and the change of the field in any part (``alike``), over the field there, that ends them.
#: In thin elements the rounding of a round is more: a change below STALLED that no longer halves ends them too, and one
#: below LAST is accepted from the last round
ROUNDS, SETTLED, STALLED, LAST = 24, 1e-11, 1e-9, 1e-7
_PAIRS = tuple(combinations(range(4), 2))


def alike(tets, sigma, size):
    """(T,) a number for each element: one for the elements that are connected and whose conductivities differ by less than
    ``ALIKE``. The field in such a part can be any factor smaller than in the others, those of the same material too."""
    values, at = np.unique(sigma, return_inverse=True)
    band, first = np.zeros(len(values), dtype=int), values[0]
    for number, value in enumerate(values[1:], 1):
        apart = value > ALIKE*first
        first = value if apart else first
        band[number] = band[number - 1] + apart
    parts, count = np.empty(len(tets), dtype=int), 0
    for elements in (np.flatnonzero(band[at] == number) for number in range(band[-1] + 1)):
        mine = tets[elements]
        edges = np.concatenate([mine[:, [0, corner]] for corner in (1, 2, 3)])
        graph = sp.coo_array((np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(size, size))
        label = connected_components(graph, directed=False)[1][mine[:, 0]]
        parts[elements] = count + np.unique(label, return_inverse=True)[1]
        count = parts[elements].max() + 1
    return parts


def _loose(tets, sigma, fixed):
    """The nodes of every conductor that no ``fixed`` node touches, an array for each.

    The best path between two nodes runs along a spanning tree of the best edges. With its edges taken from the best on, the
    connected parts grow, and the edge that joins a part to another is the best that leads out of it."""
    size, found = len(fixed), []
    if not sigma.max() >= GAP*sigma.min():
        return found
    ends, along = np.sort(np.stack([np.repeat(tets[:, 0], 3), tets[:, 1:].ravel()]), axis=0), np.repeat(sigma, 3)
    pair = ends[0]*np.int64(size) + ends[1]
    order = np.lexsort((-along, pair))                                          # of the edges between two nodes the best
    order = order[np.append(True, np.diff(pair[order]) > 0)]
    levels, rank = np.unique(-along[order], return_inverse=True)
    tree = minimum_spanning_tree(sp.csr_array((rank + 1.0, (ends[0][order], ends[1][order])), shape=(size, size))).tocoo()
    order = np.argsort(tree.data, kind="stable")
    best = -levels[tree.data[order].astype(int) - 1]
    root, nodes, least, held = list(range(size)), [[node] for node in range(size)], [np.inf]*size, fixed.tolist()
    for one, other, value in zip(tree.row[order].tolist(), tree.col[order].tolist(), best.tolist()):
        parts = []
        for node in (one, other):
            while root[node] != node:
                root[node] = root[root[node]]
                node = root[node]
            parts.append(node)
            if not held[node] and len(nodes[node]) > 1 and least[node] >= GAP*value:
                found.append(np.sort(nodes[node]))
        small, large = sorted(parts, key=lambda part: len(nodes[part]))
        root[small], least[large], held[large] = large, value, held[small] or held[large]
        nodes[large] += nodes[small]
        nodes[small] = []
    return found


class FloatingConductors:
    """The conductors of a mesh that no ``fixed`` node touches; ``count`` of them.

    Each is connected through elements of some conductivity or better, and what touches it from outside is poorer by ``GAP``.
    One can lie in another: copper in a plastic in the ground."""

    def __init__(self, tets, sigma, fixed):
        self.tets, self.sigma, size = tets, sigma, len(fixed)
        members = _loose(tets, sigma, fixed)
        self.count = len(members)
        self.innermost, self.pins = np.full(size, -1), np.empty(self.count, dtype=int)
        if not self.count:
            return
        members.sort(key=len, reverse=True)                        # a conductor inside another comes after it
        self.inside = sp.csr_array((np.ones(sum(map(len, members))), (np.concatenate(members), np.repeat(
            np.arange(self.count), [len(group) for group in members]))), shape=(size, self.count))
        chains = []                                                # of every conductor: those around it, then itself
        for number, group in enumerate(members):
            around = self.innermost[group[0]]
            chains.append([*(chains[around] if around >= 0 else ()), number])
            self.innermost[group] = number
        self.depth = max(map(len, chains))
        self.chains = np.array([chain + [number]*(self.depth - len(chain)) for number, chain in enumerate(chains)])
        self.depths = np.array([len(chain) for chain in chains])
        # the node of each that a solve holds: one of its own, not of a conductor inside it, if it has one
        taken = set()
        for number, group in enumerate(members):
            own = group[self.innermost[group] == number]
            self.pins[number] = next(node for node in [*own.tolist(), *group.tolist()] if node not in taken)
            taken.add(int(self.pins[number]))

    def prepare(self, gradients, volumes):
        """The conductances (S) of the edges that cross a surface; the others carry no net current."""
        if not self.count:
            return
        ends, conductance = [], []
        for a, b in _PAIRS:
            crossing = np.flatnonzero(self.innermost[self.tets[:, a]] != self.innermost[self.tets[:, b]])
            ends.append(self.tets[crossing][:, [a, b]])
            conductance.append(-self.sigma[crossing]*volumes[crossing]*np.einsum(
                "tj,tj->t", gradients[crossing, a], gradients[crossing, b]))
        self.ends, self.conductance = np.concatenate(ends), np.concatenate(conductance)
        self.leaving = (self.inside[self.ends[:, 0]] - self.inside[self.ends[:, 1]]).tocsr()
        self.leaving.eliminate_zeros()

    def net_current(self, parts):
        """(count,) A: the current out of each conductor, and the sums of the magnitudes, for the potential ``sum(parts)``."""
        current = self.conductance*exact_differences(parts, self.ends[:, 0], self.ends[:, 1])
        return self.leaving.T @ current, abs(self.leaving).T @ np.abs(current)

    def excess(self, parts):
        """The largest net current of a conductor, over the sum of the magnitudes that cross its surface."""
        if not self.count:
            return 0.0
        net, magnitude = self.net_current(parts)
        return float(np.max(np.abs(net)/np.maximum(magnitude, np.finfo(float).tiny)))

    def corrected(self, parts, solve, currents, free, field):
        """``parts`` and what corrects them, or None when the corrections do not settle.

        ``solve(rates, at_pins)`` solves for a potential that is zero at the terminals and ``at_pins`` at ``pins``;
        ``currents(parts)`` (N,) is the current out of every node into its elements, and ``field(parts)`` the largest
        field in each part of ``alike``."""
        nowhere, unmoved, before = np.zeros(len(free)), np.zeros(self.count), np.inf
        potentials = self._potentials(solve, nowhere) if self.count else None
        for left in reversed(range(ROUNDS)):
            change = [solve(np.where(free, -currents(parts), 0.0), unmoved)]
            if potentials is not None:
                change += potentials([*parts, *change])
            parts = [*parts, *change]
            moved = float(np.max(field(change)/np.maximum(field(parts), np.finfo(float).tiny)))
            if not np.isfinite(moved):
                return None
            if moved <= SETTLED or before/2.0 <= moved <= STALLED or not left and moved <= LAST:
                return parts if self.excess(parts) <= ACCEPT else None
            before = moved
        return None

    def _potentials(self, solve, nowhere):
        """The function that gives, for the potential ``sum(parts)``, what to add to it so that no conductor has a net
        current: a potential for each, and the rest of the mesh with them."""
        diagonal = self.leaving.T @ sp.diags_array(self.conductance) @ self.leaving
        weight = 1.0/np.sqrt(diagonal.diagonal())
        inverse = np.linalg.inv(diagonal.toarray()*weight*weight[:, None])

        def following(steps):
            """Each conductor raised by ``steps`` V with all that is in it, and the rest of the mesh with them: an array for
            the outermost, one for those in them, and so on, exactly constant on its conductors. Steps, not potentials,
            make the net currents a symmetric function of them."""
            parts = []
            for level in range(self.depth):
                step = np.where(self.depths > level, steps[self.chains[:, level]], 0.0)
                within = (self.innermost >= 0) & (self.depths[self.innermost] > level)
                parts.append(np.where(within, step[self.innermost], solve(nowhere, step)))
            return parts

        def scaled(values):
            return weight*self.net_current(following(weight*np.ravel(values)))[0]

        shape = (self.count, self.count)
        response = LinearOperator(shape, matvec=scaled, dtype=float)
        near = LinearOperator(shape, matvec=lambda values: inverse @ np.ravel(values), dtype=float)

        def correction(parts):
            values, _ = cg(response, -weight*self.net_current(parts)[0], rtol=1e-12, atol=0.0, maxiter=10*self.count + 100, M=near)
            return following(weight*values)
        return correction
