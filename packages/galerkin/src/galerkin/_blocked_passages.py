# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Passages of a 3D flow mesh that carry no flow, or whose flow hangs on a few velocity nodes.

Package-private: the 3D flow solvers call ``notice`` and warn with its text. It joins this check to that of
galerkin._cells_across, which looks at the gap between facing walls; this one needs no walls that face each other, so it
also judges triangular ducts. It reads the mesh and the prescribed velocity and changes nothing.

On a P2 triangle the corner functions integrate to zero and those of the edge midpoints to a third of the area. The net
flux through a face is therefore area/3 times the sum of u . n at its three midpoints, and a face whose midpoints are all
held, with no velocity through it, passes none. Inside the fluid such a face has its three edges on walls: alone it plugs
the passage. (Taylor-Hood conserves mass only weakly, so the flow rate reported at the ends need not be zero.)

- ``Sections.stopped(False)``: plugs join the pieces of fluid between them into a graph, in which the openings are tied to
  one outside node. A plug on a cycle stops a flow that should exist; one that is a bridge closes a dead-end pocket.
- ``Sections.stopped(True)``: the same for sections with one free midpoint, made of the faces around it that have no other.
  A section that only closes a pocket by an opening is left out: the cells it cuts off lie among those that share a
  vertex with the cells around its node, reach no other cell, and join the rest of the fluid through an opening that
  the rest also reaches. Where an inlet with a prescribed velocity meets two walls, a corner of a few cells fed by one
  inlet face is such a pocket; the flow through it is the inlet's, not that of a passage.
- ``Sections.fewest``: the minimum cut between each opening and the others counts the free midpoints of the narrowest
  section the whole flow crosses, up to ``NODES``.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import breadth_first_order, connected_components, maximum_flow

from . import _cells_across
from .mesh3d import OUTWARD_FACES

#: fewer free velocity nodes than this in the narrowest section: flow rates 5 to 52 % low (post hoc, 2026-12-23)
NODES = 4
#: with more openings than this the narrowest section is not looked for (one minimum cut per opening)
OPENINGS = 64
#: a normal component below this, or a prescribed velocity through a face below this share of the largest, is none
_NONE = 1e-9
_NEVER = 10**6


def _groups(count, a, b):
    """The number of the connected group of each of ``count`` things, joined in the pairs (a, b)."""
    return connected_components(sp.coo_matrix((np.ones(len(a)), (a, b)), shape=(count, count)), directed=False)[1]


def _on_a_cycle(count, ends):
    """Whether each edge (E, 2) of a multigraph lies on a cycle (Tarjan's bridges, without recursion)."""
    beside = {}
    for edge, (a, b) in enumerate(ends.tolist()):
        beside.setdefault(a, []).append((b, edge))
        beside.setdefault(b, []).append((a, edge))
    order, low = {}, {}
    cycle = np.ones(len(ends), dtype=bool)
    for root in beside:
        if root in order:
            continue
        order[root] = low[root] = len(order)
        stack = [(root, -1, iter(beside[root]))]
        while stack:
            here, came, left = stack[-1]
            for there, edge in left:
                if edge == came:
                    continue
                if there in order:
                    low[here] = min(low[here], order[there])
                else:
                    order[there] = low[there] = len(order)
                    stack.append((there, edge, iter(beside[there])))
                    break
            else:
                stack.pop()
                if stack:
                    before = stack[-1][0]
                    low[before] = min(low[before], low[here])
                    cycle[came] = low[here] <= order[before]
    return cycle


class Sections:
    """The faces of a QuadraticMesh3D between its tetrahedra and at its openings. ``a`` and ``b`` are the two sides of each: a
    tetrahedron, or an opening numbered after them. ``middle`` holds the three midpoints, ``free`` whether the solve can
    make each of them pass, ``given`` whether a prescribed velocity passes the face."""

    def __init__(self, mesh, prescribed, tags, velocities):
        tets = mesh.linear_mesh.tets
        across = _cells_across.neighbours(tets)
        slot = np.flatnonzero((across < 0) | (np.arange(len(across)) < across))
        faces = mesh.lift_faces(tets[slot[:, None]//4, OUTWARD_FACES[slot % 4]])
        corner, middle = mesh.nodes[faces[:, :3]], faces[:, 3:]
        normal = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        loose = np.ones(3*mesh.num_nodes, dtype=bool)
        loose[prescribed] = False
        loose = loose.reshape(-1, 3)
        free = np.any(loose[middle] & (np.abs(normal[:, None, :]) > _NONE), axis=2)
        given = np.zeros(len(faces), dtype=bool)
        for u in velocities:
            held = np.where(loose, 0.0, np.asarray(u).reshape(-1, 3))
            top = np.abs(held).max()
            if top > 0:
                given |= np.any(np.abs(np.einsum("fmi,fi->fm", held[middle], normal)) > _NONE*top, axis=1)

        exterior = across[slot] < 0
        named = np.zeros(len(faces), dtype=bool)
        listed = [np.asarray(mesh.tagged_faces[tag])[:, 3:] for tag in tags]
        if listed:                                                         # three midpoints name a face
            _, number = np.unique(np.sort(np.concatenate([middle, *listed]), axis=1), axis=0, return_inverse=True)
            number = number.ravel()
            named = np.isin(number[:len(faces)], number[len(faces):])
        passes = free.any(axis=1) | given
        opening = np.flatnonzero(exterior & (~named | passes))
        slip = np.flatnonzero(exterior & named & ~passes & np.any(loose[middle], axis=(1, 2)))
        self.planes = _planes(normal[slip], corner[slip, 0], np.ptp(mesh.nodes, axis=0).max())

        rim = middle[opening].ravel()
        order = np.argsort(rim, kind="stable")
        same = np.flatnonzero(rim[order][1:] == rim[order][:-1])
        owner = order//3
        patch = _groups(len(opening), owner[same], owner[same + 1]) if len(opening) else np.zeros(0, dtype=int)
        self.tets = tets
        self.cells, self.openings = len(tets), int(patch.max()) + 1 if len(patch) else 0
        self.outside = self.cells + self.openings
        b = np.where(exterior, 0, across[slot]//4)
        b[opening] = self.cells + patch
        keep = ~exterior
        keep[opening] = True
        self.nodes, self.faces, self.middle = mesh.nodes, faces[keep], middle[keep]
        self.a, self.b, self.free, self.given = (slot//4)[keep], b[keep], free[keep], given[keep]

    def stopped(self, one_node):
        """The place of a passage's section that no velocity node crosses (``one_node``: that at most one crosses) although
        the fluid could flow through the passage, or None."""
        count = self.free.sum(axis=1)
        plug = (count == 0) & ~self.given
        gone = plug.copy()
        shut = np.flatnonzero(plug)
        section = [np.repeat(np.arange(len(shut)), 2)]                    # which section closes which side
        side = [np.column_stack([self.a[shut], self.b[shut]]).ravel()]
        place = [self.nodes[self.faces[shut, :3]].mean(axis=1)]
        single = (count == 1) & ~self.given
        if one_node and single.any():
            only = np.full(len(count), -1, dtype=np.int64)
            only[single] = self.middle[single][self.free[single]]
            asked = np.zeros(len(self.nodes), dtype=bool)
            asked[only[single]] = True
            face, column = np.nonzero(asked[self.middle] & self.free)
            node, size = self.middle[face, column].astype(np.int64), self.outside + 1
            both, at = np.unique(np.concatenate([node*size + self.a[face], node*size + self.b[face]]), return_inverse=True)
            strong = ~single[face]                          # the ring of cells around a node, cut at its single faces
            part = _groups(len(both), at[:len(face)][strong], at[len(face):][strong])
            _, first = np.unique(part, return_index=True)
            around, piece = both[first]//size, both[first] % size
            cut = np.bincount(around, minlength=len(self.nodes)) >= 2
            if cut.any():
                held = gone | (single & cut[only])
                untied = _groups(self.outside, self.a[~held], self.b[~held])     # the openings apart, not one outside
                where = np.flatnonzero(cut)
                cut[where[self._pockets(where, single, plug, untied)]] = False
            gone |= single & cut[only]
            number = np.cumsum(cut) - 1 + len(shut)
            section.append(number[around[cut[around]]])
            side.append(piece[cut[around]])
            place.append(self.nodes[cut])
        section, side, place = np.concatenate(section), np.concatenate(side), np.concatenate(place)
        if not len(place):
            return None
        ways = self.cells + np.arange(self.openings)
        piece = _groups(self.outside + 1, np.concatenate([self.a[~gone], ways]),
                        np.concatenate([self.b[~gone], np.full(self.openings, self.outside)]))
        pieces = int(piece.max()) + 1
        cycle = _on_a_cycle(pieces + len(place), np.column_stack([piece[side], pieces + section]))
        return place[section[cycle][0]] if cycle.any() else None

    def _pockets(self, nodes, single, plug, untied):
        """Whether each one-node section at ``nodes`` only closes a pocket by an opening (the module's text). ``untied``
        numbers the pieces of cells and openings with every section's faces left out and the openings kept apart."""
        if not hasattr(self, "_touching"):
            count = int(self.tets.max()) + 1
            rows = np.repeat(np.arange(self.cells), 4)
            self._touching = sp.csr_matrix((np.ones(len(rows), dtype=bool), (self.tets.ravel(), rows)),
                                           shape=(count, self.cells))                 # vertex -> its cells
            inner = np.flatnonzero(self.b < self.cells)
            faces = np.concatenate([np.arange(len(self.a)), inner])
            self._faces_of = sp.csr_matrix((np.ones(len(faces), dtype=bool), (np.concatenate([self.a, self.b[inner]]),
                                                                              faces)), shape=(self.cells, len(self.a)))
        local = np.full(self.outside, -1)
        out = np.zeros(len(nodes), dtype=bool)
        for k, node in enumerate(nodes):
            ring = np.flatnonzero(np.any((self.middle == node) & self.free, axis=1))
            sides = np.concatenate([self.a[ring], self.b[ring]])
            sides = np.unique(sides[sides < self.cells])
            near = np.unique(self._touching[np.unique(self.tets[sides])].indices)
            faces = np.unique(self._faces_of[near].indices)
            faces = faces[~plug[faces] & ~np.isin(faces, ring[single[ring]])]
            a, b = self.a[faces], self.b[faces]
            local[near] = np.arange(len(near))
            a_in, b_in = local[a] >= 0, (b < self.cells) & (local[b] >= 0)
            group = _groups(len(near), local[a[a_in & b_in]], local[b[a_in & b_in]])
            leaking = np.zeros(len(near), dtype=bool)
            leaking[group[local[a[a_in & (b < self.cells) & ~b_in]]]] = True
            leaking[group[local[b[~a_in]]]] = True
            mine = np.unique(group[local[sides]])
            out[k] = len(mine) >= 2 and not leaking[mine].all() and len(np.unique(untied[sides])) == 1
            local[near] = -1
        return out

    def fewest(self):
        """``(free velocity nodes, place)`` of the narrowest section between an opening and the others when it has fewer than
        ``NODES``, else None. A node counts half for each of its two faces in the section, and the section of a model
        with symmetry planes counts for all its mirror images."""
        if not 2 <= self.openings <= OPENINGS:
            return None
        images = 2**min(self.planes, 3)
        cost = np.where(self.given, _NEVER, self.free.sum(axis=1))
        ways = self.cells + np.arange(self.openings)
        found = None
        for way in ways[:1] if self.openings == 2 else ways:            # the cut between two is the same from either
            rest = ways[ways != way]
            start = self.outside + 1                                 # feeds the opening no more than matters
            row = np.concatenate([self.a, self.b, rest, [start]])
            column = np.concatenate([self.b, self.a, np.full(len(rest), self.outside), [way]])
            limit = np.concatenate([cost, cost, np.full(len(rest), _NEVER), [2*NODES]]).astype(np.int32)
            graph = sp.csr_matrix((limit, (row, column)), shape=(start + 1,)*2)
            solved = maximum_flow(graph, start, self.outside)
            nodes = 0.5*solved.flow_value*images
            if nodes < NODES and (found is None or nodes < found[0]):
                left = graph - solved.flow
                left.data[left.data < 0] = 0
                left.eliminate_zeros()
                near = np.zeros(start + 1, dtype=bool)
                near[breadth_first_order(left, start, return_predecessors=False)] = True
                section = near[self.a] != near[self.b]
                found = nodes, self.nodes[self.faces[section, :3]].mean(axis=(0, 1))
        return found


def _planes(normal, point, size):
    """How many different planes the faces with these unit normals through these points lie in."""
    if not len(normal):
        return 0
    first = np.argmax(np.abs(normal) > 0.5, axis=1)                      # some component is above 1/sqrt(3)
    normal = normal*np.sign(normal[np.arange(len(normal)), first])[:, None]
    offset = np.einsum("fi,fi->f", normal, point)/size
    return len(np.unique(np.round(np.column_stack([normal, offset]), 6), axis=0))


def _at(place):
    return "({:.4g}, {:.4g}, {:.4g}) m".format(*place)


def notice(mesh, prescribed, tags, velocities):
    """The text of the solver's warning about passages the mesh does not resolve, or None. ``prescribed`` lists the
    velocity components held, on the faces of ``tags``; ``velocities`` (S, 3 n2) holds their values, a row per instant."""
    sections = Sections(mesh, prescribed, tags, velocities)
    place = sections.stopped(False)
    if place is not None:
        return (f"a passage is blocked by the mesh near {_at(place)}: every velocity node of a section across it lies on a "
                "wall, so no net flow passes there whatever the pressure, and flow rates and pressures along it mean "
                "nothing; put at least 3 cells across every passage and compare with a finer mesh")
    found = _cells_across.coarse_passage(mesh, prescribed, velocities)
    if found:
        return _cells_across.message(found)
    found = sections.fewest()
    if found is None:
        place = sections.stopped(True)
        found = None if place is None else (1, place)
    if found is None:
        return None
    return (f"the whole flow through a passage crosses a section with only {found[0]:g} free velocity "
            f"node{'' if found[0] == 1 else 's'} near {_at(found[1])}, fewer than {NODES}: the flow rate or the pressure drop can be "
            "wrong by tens of per cent (a right-angled triangular duct: flow rate -14 % with 1 node); put at least 3 cells "
            "across every passage and compare with a finer mesh")
