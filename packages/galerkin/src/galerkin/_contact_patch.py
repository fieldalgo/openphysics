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
#: with a force, the part of the overlap without contact that is left between the nodes from which part of the contact is missed
LEFTOVER = 1/3
#: a surface that turns by more than this (rad) from one facet to the next has a real edge there, not a curve
SHARP = np.pi/6
_REFINE = ("refine both surfaces there until several slave nodes lie inside the contact patch, and compare two meshes. Refining only "
           "one of two curved surfaces can give a false force")


class MissedContactWarning(UserWarning):
    """The surfaces of a contact pair overlap between the slave nodes, with no force or with one that misses part of the
    contact, or they do not face each other at all."""


class CoarseContactWarning(UserWarning):
    """A contact pair carries its force on a patch of fewer than three slave nodes across, or may owe it to the flat facets of
    a hollow surface."""


class MissedContactError(ValueError):
    """A contact pair carries no force although the load presses its surfaces into each other between the slave nodes."""


class PatchCheck:
    """Collects the state of every pair at every step; ``report`` refuses or warns once per pair."""

    def __init__(self, count):
        self.missed = [[] for _ in range(count)]
        self.largest = [(0.0, None, None, None, None)]*count     # force, step, nodes of too thin patches, texts on a leftover
        #                                                       overlap and on a force that the facets may have made
        self.faces = [False]*count                           # some slave face is paired at some step

    def add(self, pair, step, *, nodes, active, force, edges, shortest, least_gap):
        """nodes: slave nodes with a multiplier; active, force (N or N/m, >= 0): one value per node; edges: (E, 2) slave
        node pairs of the whole slave surface; least_gap() gives (pointwise gap, approach there, position, the
        facet_error of both surfaces there, the pair's largest overlap without contact and the facet_error at that place). An
        overlap no deeper than the facets may be the mesh's and is never refused; one left beside a force is compared with the
        largest one without contact."""
        if not len(nodes):
            return
        self.faces[pair] = True
        touching, total = bool(np.any(active)), float(force.sum())
        if touching and not total > self.largest[pair][0]:
            return
        gap, closing, where, facets, largest, free_facets = least_gap()
        overlap = -gap
        found = np.isfinite(gap) and overlap > max(OVERLAP_ROUNDING[0]*shortest, OVERLAP_ROUNDING[1]*closing)
        at = ", ".join(f"{v:.4g}" for v in where)
        faceted = ("" if overlap > facets else f". This overlap is no deeper than the flat facets of the hollow surface there "
                   f"(about {facets:.2g} m), so the bodies may have clearance and the force may be the mesh's error, or rightly 0")
        if touching:
            left = (f"part of the contact is missed: with {int(np.sum(active))} active slave node{'s' if np.sum(active) > 1 else ''}, "
                    f"the surfaces still overlap by {overlap:.3g} m near ({at}) m, against at most "
                    f"{largest:.3g} m without contact{faceted}") if found and overlap >= LEFTOVER*largest else None
            false = (f"without contact the surfaces would overlap by at most {largest:.3g} m, no deeper than the flat facets of the "
                     f"hollow surface (about {free_facets:.2g} m), so the whole force may be the mesh's error"
                     ) if 0 < largest <= free_facets else None
            self.largest[pair] = (total, step, _thin_patch(nodes, active, force, edges), left, false)
            return
        if not found:
            return
        self.missed[pair].append((step, overlap >= closing/2 and closing >= overlap/2 and not faceted, (
            f"the contact force is 0 N, but the surfaces overlap by {overlap:.3g} m near ({at}) m, where no slave node finds "
            f"contact, after closing by {closing:.3g} m there{faceted}")))

    def report(self, path=True, stacklevel=3):
        """path: the solver takes load steps, which the messages then name."""
        for pair, (found, (total, step, thin, left, false)) in enumerate(zip(self.missed, self.largest)):
            if not self.faces[pair]:
                warnings.warn(f"contact pair {pair}: no part of the slave surface faces the master surface along its normal, so the "
                              "pair cannot carry a force. Check the position of the two surfaces and their tags, and that the "
                              "triangles of a rigid surface are wound with their normals toward the elastic body",
                              MissedContactWarning, stacklevel=stacklevel)
            worst = next((entry for entry in found if entry[1]), None)
            if worst is not None and not total > 0:
                raise MissedContactError(f"contact pair {pair}{f', step {worst[0]}' if path else ''}: {worst[2]}"
                                         f"{'; no step finds contact' if path else ''}. The mesh is too coarse for this "
                                         f"contact: {_REFINE}")
            if found:
                steps = f" (steps without force but with an overlap: {', '.join(str(e[0]) for e in found)})" if path else ""
                warnings.warn(f"contact pair {pair}{f', step {found[0][0]}' if path else ''}: {found[0][2]}{steps}. The "
                              f"mesh is too coarse for this contact: {_REFINE}", MissedContactWarning, stacklevel=stacklevel)
            if left is not None:
                warnings.warn(f"contact pair {pair}{f', step {step}' if path else ''}: {left}. Its force, or under a given force its "
                              f"pressure and approach, can be far off: {_REFINE}", MissedContactWarning, stacklevel=stacklevel)
            elif false is not None:
                warnings.warn(f"contact pair {pair}{f', step {step}' if path else ''}: {false}: {_REFINE}", CoarseContactWarning,
                              stacklevel=stacklevel)
            elif thin is not None:
                warnings.warn(f"contact pair {pair}{f', step {step}' if path else ''}: the contact patch is fewer than 3 slave "
                              f"nodes across ({thin} active node{'s' if thin > 1 else ''}). Its force, or under a given force "
                              f"its pressure and approach, can be several times too small or too large: {_REFINE}",
                              CoarseContactWarning, stacklevel=stacklevel)


def facet_error(nodes, facets, k, outward):
    """How deep (m) the flat facet ``k`` of a hollow surface lies before the curve that its neighbours suggest, 0 for a flat or
    bulging one. The facets of a bore cut into the bore, so a shaft that has clearance can overlap them; those of the shaft
    stay inside it. facets: (F, 2) edges or (F, 3) triangles; outward: a vector out of the body at the facet."""
    own, dim = facets[k], facets.shape[1]
    shared = np.isin(facets, own)
    deepest = 0.0
    for other, common in zip(facets[shared.sum(axis=1) == dim - 1], shared[shared.sum(axis=1) == dim - 1]):
        hinge = nodes[other[common]]
        axis = (hinge[-1] - hinge[0])/np.linalg.norm(hinge[-1] - hinge[0]) if dim == 3 else np.zeros(2)
        arms = []
        for tip in (nodes[own[~np.isin(own, other)][0]], nodes[other[~common][0]]):
            arm = tip - hinge[0]
            arms.append(arm - (arm @ axis)*axis)
        width, next_width = (np.linalg.norm(arm) for arm in arms)
        along = -arms[0]/width
        normal = outward - (outward @ axis)*axis - (outward @ along)*along
        height = arms[1] @ normal/max(np.linalg.norm(normal), np.finfo(float).tiny)
        turn = np.arctan2(height, arms[1] @ along)
        if 0 < turn < SHARP:
            # an edge turns by its length over the radius and lies length^2/(8 radius) deep; the middles of two triangles
            # are a third of both heights apart, and an equilateral one lies height^2/(4.5 radius) deep
            deepest = max(deepest, turn*width**2/(4*(width + next_width)) if dim == 2
                          else 3*turn*width**2/(4*(width + next_width)))
    return float(deepest)


def pair_force(offset, count, dim, *terms):
    """Force of one pair on its slave body, (dim,): the sum over the body's ``count`` DOFs from ``offset`` of B^T lambda for
    every (B, lambda) in terms. A body in several pairs feels their sum, which is not the force of any one of them."""
    total = sum(coupling.T @ multiplier for coupling, multiplier in terms)
    return total[offset:offset + count].reshape(-1, dim).sum(axis=0)


def _thin_patch(nodes, active, force, edges):
    """None, or the active nodes of the patches without a node whose neighbours all belong to the patch, when these patches
    carry more than half of the force. Gaps of one node are bridged first (a dilation, then an erosion): inside the edge of a
    flat punch the pressure oscillates, and a band of one node drops out of the active set on every mesh."""
    size = int(max(edges.max(), nodes.max())) + 1
    a, b = np.concatenate([edges, edges[:, ::-1]]).T

    def reached(marked):
        out = marked.copy()
        out[a[marked[b]]] = True
        return out
    found = np.zeros(size, dtype=bool)
    found[nodes[active]] = True
    patch = ~reached(~reached(found))
    inside = ~reached(~patch)
    joined = patch[a] & patch[b]
    count, label = sp.csgraph.connected_components(
        sp.coo_array((np.ones(int(joined.sum())), (a[joined], b[joined])), shape=(size, size)), directed=False)
    thin = np.bincount(label, inside, count) == 0
    if np.bincount(label[nodes[active]], force[active], count)[thin].sum() <= force.sum()/2:
        return None
    return int(np.sum(thin[label[nodes[active]]]))
