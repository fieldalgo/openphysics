# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks of a finished mortar contact solve, shared by contact2d and contact3d; they change no result.

The gap is enforced as a weighted mean around each slave node. A curved body can enter the middle of a slave edge or
triangle that is much larger than the contact patch without closing any mean: the force is then exactly 0. With one or
two nodes in the patch there is a force, but it can be several times too small or too large.
"""
from __future__ import annotations

import warnings

import numpy as np
import scipy.sparse as sp

#: an overlap below these fractions of the shortest slave edge and of the approach is rounding
OVERLAP_ROUNDING = (1e-9, 1e-6)
_REFINE = ("refine both surfaces there until several slave nodes lie inside the contact patch, and compare two meshes. On curved "
           "surfaces the overlap can also be the facets' own error, larger than a small clearance: then the bodies may not touch "
           "at all, and refining only one surface gives a false force")


class MissedContactWarning(UserWarning):
    """A contact pair carries no force although its surfaces overlap between the slave nodes."""


class CoarseContactWarning(UserWarning):
    """A contact pair carries its force on a patch of fewer than three slave nodes across."""


class MissedContactError(ValueError):
    """A contact pair carries no force although the load presses its surfaces into each other between the slave nodes."""


class PatchCheck:
    """Collects the state of every pair at every step; ``report`` refuses or warns once per pair."""

    def __init__(self, count):
        self.missed = [[] for _ in range(count)]
        self.largest = [(0.0, None, None)]*count             # force, step, nodes of the patches that are too thin

    def add(self, pair, step, *, nodes, active, force, edges, shortest, least_gap):
        """nodes: slave nodes with a multiplier; active, force (N or N/m, >= 0): one value per node; edges: (E, 2) slave
        node pairs of the whole slave surface; least_gap() gives (pointwise gap, approach there, position)."""
        if np.any(active):
            total = float(force.sum())
            if total > self.largest[pair][0]:
                self.largest[pair] = (total, step, _thin_patch(nodes, active, force, edges))
            return
        gap, closing, where = least_gap()
        overlap = -gap
        if not np.isfinite(gap) or overlap <= max(OVERLAP_ROUNDING[0]*shortest, OVERLAP_ROUNDING[1]*closing):
            return
        at = ", ".join(f"{v:.4g}" for v in where)
        self.missed[pair].append((step, overlap >= closing/2 and closing >= overlap/2, (
            f"the contact force is 0 N, but the surfaces overlap by {overlap:.3g} m near ({at}) m, between the slave nodes, "
            f"after closing by {closing:.3g} m there")))

    def report(self, path=True, stacklevel=3):
        """path: the solver takes load steps, which the messages then name."""
        for pair, (found, (total, step, thin)) in enumerate(zip(self.missed, self.largest)):
            worst = next((entry for entry in found if entry[1]), None)
            if worst is not None and not total > 0:
                raise MissedContactError(f"contact pair {pair}{f', step {worst[0]}' if path else ''}: {worst[2]}"
                                         f"{'; no step finds contact' if path else ''}. The mesh is too coarse for this "
                                         f"contact: {_REFINE}")
            if found:
                steps = f" (steps without force but with an overlap: {', '.join(str(e[0]) for e in found)})" if path else ""
                warnings.warn(f"contact pair {pair}{f', step {found[0][0]}' if path else ''}: {found[0][2]}{steps}. The "
                              f"mesh is too coarse for this contact: {_REFINE}", MissedContactWarning, stacklevel=stacklevel)
            if thin is not None:
                warnings.warn(f"contact pair {pair}{f', step {step}' if path else ''}: the contact patch is fewer than 3 slave "
                              f"nodes across ({thin} active node{'s' if thin > 1 else ''}). Its force, or under a given force "
                              f"its pressure and approach, can be several times too small or too large: {_REFINE}",
                              CoarseContactWarning, stacklevel=stacklevel)


def pair_force(offset, count, dim, *terms):
    """Force of one pair on its slave body, (dim,): the sum over the body's ``count`` DOFs from ``offset`` of B^T lambda for
    every (B, lambda) in terms. A body in several pairs feels their sum, which is not the force of any one of them."""
    total = sum(coupling.T @ multiplier for coupling, multiplier in terms)
    return total[offset:offset + count].reshape(-1, dim).sum(axis=0)


def _thin_patch(nodes, active, force, edges):
    """None, or the active nodes of the patches without a node whose neighbours are all active, when these patches carry
    more than half of the force."""
    index = np.full(int(max(edges.max(), nodes.max())) + 1, -1)
    index[nodes[active]] = np.arange(int(active.sum()))
    a, b = index[edges[:, 0]], index[edges[:, 1]]
    inside = np.ones(int(active.sum()), dtype=bool)
    inside[a[(a >= 0) & (b < 0)]] = False
    inside[b[(b >= 0) & (a < 0)]] = False
    both = (a >= 0) & (b >= 0)
    count, patch = sp.csgraph.connected_components(
        sp.coo_array((np.ones(int(both.sum())), (a[both], b[both])), shape=(len(inside),)*2), directed=False)
    thin = np.bincount(patch, inside, count) == 0
    if np.bincount(patch, force[active], count)[thin].sum() <= force.sum()/2:
        return None
    return int(np.sum(thin[patch]))
