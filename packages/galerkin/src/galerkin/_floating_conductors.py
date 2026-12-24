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
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, cg

from ._potential_differences import exact_differences

#: conductivities apart by this factor, with none between them, are a conductor and an insulator
GAP = 1e3
#: the net current of a conductor over the sum of the magnitudes that cross its surface: above START its potential is
#: solved for, and a solution above ACCEPT is refused
START, ACCEPT = 1e-8, 1e-10
#: rounds of ``corrected`` at most, and the change of the field in any material, over the field there, that ends them
ROUNDS, SETTLED = 12, 1e-11
_PAIRS = tuple(combinations(range(4), 2))


class FloatingConductors:
    """The conductors of a mesh that no ``fixed`` node touches; ``count`` of them.

    For every gap in the conductivities the elements above it are joined to connected conductors. One can lie in another:
    copper in a plastic in the ground."""

    def __init__(self, tets, sigma, fixed):
        self.tets, self.sigma, size = tets, sigma, len(fixed)
        values = np.unique(sigma)
        members, seen = [], set()
        for poor in values[:-1][values[1:] >= GAP*values[:-1]]:
            good = tets[sigma > poor]
            edges = np.concatenate([good[:, [0, corner]] for corner in (1, 2, 3)])
            graph = sp.coo_array((np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(size, size))
            count, label = connected_components(graph, directed=False)
            floats = np.zeros(count, dtype=bool)
            floats[label[good[:, 0]]] = True
            floats[label[fixed]] = False
            nodes = np.flatnonzero(floats[label])
            nodes = nodes[np.argsort(label[nodes], kind="stable")]
            for group in np.split(nodes, np.flatnonzero(np.diff(label[nodes])) + 1) if len(nodes) else ():
                if (key := group.tobytes()) not in seen:
                    seen.add(key)
                    members.append(group)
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
        field in each material."""
        nowhere, unmoved = np.zeros(len(free)), np.zeros(self.count)
        potentials = self._potentials(solve, nowhere) if self.count else None
        for _ in range(ROUNDS):
            change = [solve(np.where(free, -currents(parts), 0.0), unmoved)]
            if potentials is not None:
                change += potentials([*parts, *change])
            parts = [*parts, *change]
            moved, there = field(change), field(parts)
            if not np.all(np.isfinite(moved)):
                return None
            if np.all(moved <= SETTLED*there):
                return parts if self.excess(parts) <= ACCEPT else None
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
