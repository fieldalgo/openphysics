# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks of a finished mortar contact solve, shared by contact2d and contact3d; they change no result.

The gap is enforced as a weighted mean around each slave node. A curved body can enter the middle of a slave edge or
triangle that is much larger than the contact patch without closing any mean: the force is then exactly 0. With one or
two nodes in the patch there is a force, but it can be several times too small or too large. The largest pressure needs more
nodes than the force does.
"""
from __future__ import annotations

import warnings

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

#: an overlap below these fractions of the shortest slave edge and of the approach is rounding
OVERLAP_ROUNDING = (1e-9, 1e-6)
#: with a force, the part of the overlap without contact that is left between the nodes from which part of the contact is missed
LEFTOVER = 1/3
#: a surface that turns by more than this (rad) from one facet to the next has a real edge there, not a curve
SHARP = np.pi/6
#: elements from the middle of a patch to its edge below which its force, and below which only its largest pressure, is reported
FORCE_ELEMENTS, PRESSURE_ELEMENTS = 3.0, 6.0
#: elements below the middle of a patch, to the depth of its half-width, below which the same two things are reported
FORCE_LAYERS, PRESSURE_LAYERS = 1.0, 2.0
#: a count this close (relative) to a limit is at the limit: on a regular mesh it is a whole number but for rounding
AT_LIMIT = 1e-9
#: points on the line into a body at which the depth of its elements is read
_SAMPLES = 16
#: how far the largest nodal pressure may stand above the largest average around a node, as a fraction
ALTERNATING = 0.12
_REFINE = ("refine both surfaces there, and both bodies to a depth of half the contact width, until several slave nodes lie inside the "
           "contact patch, and compare two meshes. Refining only one of two curved surfaces can give a false force")


class MissedContactWarning(UserWarning):
    """The surfaces of a contact pair overlap between the slave nodes, with no force or with one that misses part of the
    contact, or they do not face each other at all."""


class CoarseContactWarning(UserWarning):
    """A contact pair carries its force on a patch of fewer than three slave nodes across, fewer than three elements from its
    middle to its edge or less than one element to that depth, or may owe it to the flat facets of a hollow surface."""


class ContactPressureWarning(UserWarning):
    """The mesh is fine enough for the force of a contact pair but not for its largest pressure."""


class MissedContactError(ValueError):
    """A contact pair carries no force although the load presses its surfaces into each other between the slave nodes."""


class PatchCheck:
    """Collects the state of every pair at every step; ``report`` refuses or warns once per pair."""

    def __init__(self, count):
        self.missed = [[] for _ in range(count)]
        self.largest = [(0.0, None, None, None, None, None)]*count     # force, step, nodes of too thin patches, texts on a
        #                                    leftover overlap and on a force that the facets may have made, patch_elements
        self.faces = [False]*count                           # some slave face is paired at some step
        self.elastic = [False]*count                         # the master is elastic too, with a mesh of its own

    def add(self, pair, step, *, nodes, active, force, pressure, points, facets, edges, shortest, least_gap,
            bodies=()):
        """nodes: slave nodes with a multiplier; active, force (N or N/m, >= 0): one value per node; edges: (E, 2) slave
        node pairs of the whole slave surface; pressure, points, facets, bodies: as in ``patch_elements``; least_gap() gives (pointwise gap, approach there, position, the
        facet_error of both surfaces there, the pair's largest overlap without contact and the facet_error at that place). An
        overlap no deeper than the facets may be the mesh's and is never refused; one left beside a force is compared with the
        largest one without contact."""
        if not len(nodes):
            return
        self.faces[pair], self.elastic[pair] = True, len(bodies) > 1
        touching, total = bool(np.any(active)), float(force.sum())
        if touching and not total > self.largest[pair][0]:
            return
        gap, closing, where, hollow, largest, free_facets = least_gap()
        overlap = -gap
        found = np.isfinite(gap) and overlap > max(OVERLAP_ROUNDING[0]*shortest, OVERLAP_ROUNDING[1]*closing)
        at = ", ".join(f"{v:.4g}" for v in where)
        faceted = ("" if overlap > hollow else f". This overlap is no deeper than the flat facets of the hollow surface there "
                   f"(about {hollow:.2g} m), so the bodies may have clearance and the force may be the mesh's error, or rightly 0")
        if touching:
            left = (f"part of the contact is missed: with {int(np.sum(active))} active slave node{'s' if np.sum(active) > 1 else ''}, "
                    f"the surfaces still overlap by {overlap:.3g} m near ({at}) m, against at most "
                    f"{largest:.3g} m without contact{faceted}") if found and overlap >= LEFTOVER*largest else None
            false = (f"without contact the surfaces would overlap by at most {largest:.3g} m, no deeper than the flat facets of the "
                     f"hollow surface (about {free_facets:.2g} m), so the whole force may be the mesh's error"
                     ) if 0 < largest <= free_facets else None
            self.largest[pair] = (total, step, _thin_patch(nodes, active, force, edges), left, false,
                                  patch_elements(points, facets, nodes, active, force, pressure, bodies))
            return
        if not found:
            return
        self.missed[pair].append((step, overlap >= closing/2 and closing >= overlap/2 and not faceted, (
            f"the contact force is 0 N, but the surfaces overlap by {overlap:.3g} m near ({at}) m, where no slave node finds "
            f"contact, after closing by {closing:.3g} m there{faceted}")))

    def report(self, path=True, stacklevel=3):
        """path: the solver takes load steps, which the messages then name."""
        for pair, (found, (total, step, thin, left, false, elements)) in enumerate(zip(self.missed, self.largest)):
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
            elif thin is not None or elements is not None:
                for category, message in patch_warnings(f"contact pair {pair}{f', step {step}' if path else ''}", thin,
                                                        elements, self.elastic[pair]):
                    warnings.warn(message, category, stacklevel=stacklevel)

def patch_warnings(at, thin, elements, elastic=False):
    """``[(category, message)]``, at most one: what the size of a pressing contact patch against its elements says about
    its force and its largest pressure (``CoarseContactWarning`` or ``ContactPressureWarning``). at: the start of the
    message, naming the pair (and the step); thin: ``_thin_patch``'s count or None; elements: ``patch_elements``' tuple
    or None; elastic: the master is elastic too, with a mesh of its own. The rules of ``PatchCheck.report``, which uses
    it; ``warn_patch`` applies them to a finished solve on matching meshes."""
    if thin is not None:
        return [(CoarseContactWarning, f"{at}: the contact patch is fewer than 3 slave "
                 f"nodes across ({thin} active node{'s' if thin > 1 else ''}). Its force, or under a given force "
                 f"its pressure and approach, can be several times too small or too large: {_REFINE}")]
    if elements is None:
        return []
    carrying, highest, above, layers = elements
    edge = "from its middle to its edge" + (", on the coarser of its two surfaces" if elastic else "")
    often = ("about three times too high (more between two elastic bodies whose meshes differ)" if elastic
             else "about three times too high")
    range_ = ("0 to 70 % too high, and up to three times where the meshes of the two bodies differ" if elastic
              else "0 to 70 % too high")
    if below(carrying, FORCE_ELEMENTS):
        return [(CoarseContactWarning, f"{at}: the contact patch has only about {carrying:.2g} elements {edge}. Its "
                 "force, or under a given force its approach, can be 5 to 40 % off (more at a Poisson's ratio near 0.5), and "
                 f"its largest pressure up to {often}. {FORCE_ELEMENTS:g} are enough for the force and "
                 f"{PRESSURE_ELEMENTS:g} for the pressure: {_REFINE}")]
    if below(layers, FORCE_LAYERS):
        return [(CoarseContactWarning, f"{at}: the elements below the contact patch are deeper than half its width "
                 f"({layers:.2g} elements to that depth). Its force, or under a given force its approach, can be 5 to 40 % "
                 "off, and its largest pressure up to about three times too high. "
                 f"{FORCE_LAYERS:g} is enough for the force and {PRESSURE_LAYERS:g} for the pressure: {_REFINE}")]
    if below(highest, PRESSURE_ELEMENTS):
        return [(ContactPressureWarning, f"{at}: the contact patch has about {highest:.2g} elements {edge}. That is enough "
                 "for the stiffness of the contact itself (not for bending elsewhere in the bodies) but not for the "
                 f"largest pressure, which can be {range_} (at a Poisson's ratio of 0.45 and more it can be "
                 f"twice too high, and the force up to about 16 %); {PRESSURE_ELEMENTS:g} are enough. Do not use the largest "
                 f"pressure, or {_REFINE}")]
    if below(layers, PRESSURE_LAYERS):
        return [(ContactPressureWarning, f"{at}: the surface is fine enough, but the bodies have only about {layers:.2g} "
                 "elements below it to the depth of half the contact width. The largest pressure can be up to about 40 % "
                 f"too high; {PRESSURE_LAYERS:g} are enough. Do not use the largest pressure, or {_REFINE}")]
    if above > ALTERNATING and np.isfinite(highest):     # an edge of the bodies has its own high pressure
        return [(ContactPressureWarning, f"{at}: the largest pressure is {100*above:.2g} % above the average around its "
                 "node: the pressures of neighbouring nodes alternate, as they do with linear elements at a Poisson's ratio "
                 "near 0.5. The largest pressure is too high by about that much or more")]
    return []


def warn_patch(pair, points, facets, nodes, active, force, pressure, bodies=(), stacklevel=3, rim=None):
    """Warns as ``PatchCheck.report`` does on a pressing patch (``patch_warnings``), for a solve whose pairs are found
    before it and cannot be missed (meshes that match vertex for vertex): pair, the pair's index; points, facets,
    nodes, active, force (N, >= 0, one per node), pressure, bodies and rim as in ``patch_elements``; the slave's edges
    are those of its facets."""
    nodes, active = np.asarray(nodes, dtype=int), np.asarray(active, dtype=bool)
    facets = np.asarray(facets, dtype=int)
    if not active.any():
        return
    force = np.asarray(force, dtype=float)
    edges = np.unique(np.sort(np.concatenate([facets[:, [i, (i + 1) % facets.shape[1]]]
                                              for i in range(facets.shape[1])]), axis=1), axis=0)
    thin = _thin_patch(nodes, active, force, edges)
    elements = None if thin is not None else patch_elements(points, facets, nodes, active, force, pressure, bodies,
                                                            rim=rim)
    for category, message in patch_warnings(f"contact pair {pair}", thin, elements, len(bodies) > 1):
        warnings.warn(message, category, stacklevel=stacklevel)

def below(elements, limit):
    """Whether a count of elements lies below a limit; the same in every length unit."""
    return elements < limit*(1 - AT_LIMIT)


def _layers(points, cells, start, inward, depth):
    """The elements of a body from ``start`` along the unit vector ``inward`` to ``depth``: depth over the mean extent, along
    that line, of the elements it passes; infinite when it passes none."""
    points, cells, dim = np.asarray(points, dtype=float), np.asarray(cells, dtype=int), points.shape[1]
    line = start + np.outer((np.arange(_SAMPLES) + 0.5)*depth/_SAMPLES, inward)
    x = points[cells]
    low, high = x.min(axis=1), x.max(axis=1)
    near = np.flatnonzero(np.all((low <= line.max(axis=0)) & (high >= line.min(axis=0)), axis=1))
    if not len(near):
        return np.inf
    x = x[near]
    shares = np.einsum("tij,stj->sti", np.linalg.inv(np.swapaxes(x[:, 1:] - x[:, :1], 1, 2)), line[:, None] - x[None, :, 0])
    least = np.minimum(shares.min(axis=2), 1 - shares.sum(axis=2))                          # >= 0 inside an element
    best = least.argmax(axis=1)
    held = least[np.arange(_SAMPLES), best] > -1e-9
    along = x @ inward
    extent = (along.max(axis=1) - along.min(axis=1))[best[held]]
    return float(depth/extent.mean()) if len(extent) else np.inf


def _facet_size(points, facets):
    """(F,): the length of an edge, or the leg of a triangle (the root of twice its area)."""
    side = points[facets[:, 1:]] - points[facets[:, :1]]
    if facets.shape[1] == 2:
        return np.linalg.norm(side[:, 0], axis=1)
    return np.sqrt(np.linalg.norm(np.cross(side[:, 0], side[:, 1]), axis=1))


def patch_elements(points, facets, nodes, active, force, pressure, bodies=(), rim=None):
    """``(carrying, highest, above, layers)`` of one pair, or None without contact. carrying, highest: the elements from the middle of the
    contact patch to its edge, that is the largest distance of its nodes from the nearest open one over the element size (of the slave
    surface, or of an elastic master's when that is larger), for
    the patch with most of the force and for the one with the largest pressure; infinite for a patch without an open node.
    above: how far the largest pressure stands above the largest average around a node (weighted by the node's shape function), as
    a fraction. points: (N, d) of the slave body; facets: its (F, d) slave edges or triangles; nodes: the nodes with a
    multiplier; active, force, pressure: one value per node of them. Gaps of one node
    inside a patch are bridged, as in ``_thin_patch``. layers: the fewest elements of the ``bodies`` below the middle of the first
    patch, to a depth equal to its half-width; infinite without bodies. bodies: ``(points, cells, facets)`` of the slave body and,
    if it is elastic, of the master body: current positions, triangles or tetrahedra, contact facets. rim: the nodes on
    the rim of the pair's faces, or None: an open node there is the patch's edge and never bridged as a gap inside it
    (a coarse face of a few facets can otherwise have all its open nodes bridged, and the patch no edge). Pairs found
    during the solve (contact2d, contact3d) give none: their slave surface reaches past the contact."""
    points, facets, nodes = np.asarray(points, dtype=float), np.asarray(facets, dtype=int), np.asarray(nodes, dtype=int)
    active, dim = np.asarray(active, dtype=bool), facets.shape[1]
    if not active.any():
        return None
    a, b = np.concatenate([facets[:, [i, j]] for i in range(dim) for j in range(dim) if i != j]).T
    patch = np.zeros(len(points), dtype=bool)
    patch[nodes[active]] = True

    def reached(marked):
        out = marked.copy()
        out[a[marked[b]]] = True
        return out

    def parts(marked):
        joined = marked[a] & marked[b]
        return sp.csgraph.connected_components(sp.coo_array(
            (np.ones(int(joined.sum())), (a[joined], b[joined])), shape=(len(points),)*2), directed=False)
    count, label = parts(~patch)                            # a gap goes only if it lies inside the patch: at the patch's edge
    closed = ~reached(~reached(patch))                      # the same bridging would count open nodes in
    if rim is not None:
        closed[np.asarray(rim, dtype=int)] = False           # an open node on the faces' rim is the patch's edge
    patch |= ~patch & (np.bincount(label, ~closed, count) == 0)[label]
    size = _facet_size(points, facets)
    count, label = parts(patch)
    p, share = np.zeros(len(points)), np.zeros(len(points))
    p[nodes], share[nodes] = pressure, force
    still = points[nodes[~patch[nodes]]]

    def reach(which):
        inside = patch & (label == which)
        if not len(still):
            return np.inf, None, None
        far = cKDTree(still).query(points[inside])[0]
        middle, half = int(np.flatnonzero(inside)[far.argmax()]), float(far.max())
        largest = size[inside[facets].any(axis=1)].mean()
        if len(bodies) > 1:
            y, _, theirs = bodies[1]
            away = np.linalg.norm(y[theirs] - bodies[0][0][middle], axis=2).min(axis=1)
            largest = max(largest, _facet_size(y, theirs[away <= max(half, away.min()*(1 + 1e-9))]).mean())
        return float(half/largest), middle, half
    top = nodes[int(np.argmax(np.where(active, p[nodes], -np.inf)))]
    carrying = int(np.argmax(np.bincount(label[nodes[active]], np.maximum(share[nodes[active]], 0.0), count)))
    first, middle, half = reach(carrying)
    layers = np.inf
    if middle is not None and len(bodies):
        x, held, own = bodies[0]
        at = x[own[np.any(own == middle, axis=1)]]
        normals = (np.stack([at[:, 1, 1] - at[:, 0, 1], at[:, 0, 0] - at[:, 1, 0]], axis=1) if dim == 2
                   else np.cross(at[:, 1] - at[:, 0], at[:, 2] - at[:, 0]))                      # as long as the facet is large
        into = x[held[np.any(held == middle, axis=1)]].mean(axis=(0, 1)) - x[middle]             # edges come in either direction
        outward = (normals*-np.sign(normals @ into)[:, None]).sum(axis=0)
        outward /= np.linalg.norm(outward)
        for (y, cells, theirs), inward in zip(bodies, (-outward, outward)):
            surface = np.unique(theirs)
            start = x[middle] if inward is not outward else y[surface[np.argmin(np.linalg.norm(y[surface] - x[middle], axis=1))]]
            layers = min(layers, _layers(y, cells, start, inward, half))
    area, total, weight = size**(dim - 1), np.zeros(len(points)), np.zeros(len(points))
    for i in range(dim):                                   # proportional to the integrals of phi_i p and of phi_i on a facet
        np.add.at(total, facets[:, i], area*(p[facets].sum(axis=1) + p[facets[:, i]])/(dim + 1))
        np.add.at(weight, facets[:, i], area)
    average = float((total[weight > 0]/weight[weight > 0]).max())
    return (first, first if label[top] == carrying else reach(label[top])[0],
            float(p[top]/average - 1.0) if average > 0 else 0.0, layers)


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
