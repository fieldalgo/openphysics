# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record's optional ``contacts_without_area`` (cad_document_v17.md section 13): two conductors that meet along an edge or at
a point only, where the elements carry a current across. The judgement is ``simcase.contact_without_area``'s, as the documents
``electric.steady3d`` and ``joule.steady3d`` have it; here it gets the conducting tetrahedra of a study's split mesh."""
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components

KEY = "contacts_without_area"


class Look:
    """The electric solves of one run on ``mesh`` (``cad_study.Mesh``). Every one is looked at, as no interval of a transient stands
    for the others, and ``note`` tells of the one in which the largest share of a terminal's current goes over such contacts."""

    def __init__(self, mesh, inputs):
        e = inputs["electric"]
        conducting = np.array([e["sigma"][b] is not None for b in mesh.bodies])[mesh.regions]
        self.conducting = conducting
        self.keep, self.inside = _layer(mesh, conducting)
        self.terminals = {cid: np.unique(np.concatenate([mesh.exposed[f].ravel() for f in faces])) for cid, faces in (
            (cid, [f for f in c["faces"] if f in mesh.exposed]) for cid, c in e["potentials"].items()) if faces}
        self.mesh, self.contacts, self.found, self.last = mesh, None, None, None

    def see(self, sigma, electric):
        """One solve: ``sigma`` S/m, by body or one per tetrahedron, and its solution."""
        from simcase import ContactsWithoutArea
        if isinstance(sigma, dict):
            sigma = np.array([np.nan if sigma[b] is None else float(sigma[b]) for b in self.mesh.bodies])[self.mesh.regions]
        sigma = _by_body(np.asarray(sigma, dtype=float), self.mesh.regions, self.conducting)[self.keep]
        current = np.asarray(electric.current_density, dtype=float)[self.keep]
        if self.last is not None and all(map(np.array_equal, self.last, (sigma, current))):
            return
        self.last = sigma, current
        if self.contacts is None:
            self.contacts = ContactsWithoutArea(SimpleNamespace(
                nodes=self.mesh.nodes, num_nodes=len(self.mesh.nodes), region_names=self.mesh.bodies,
                tets=self.mesh.cells[self.keep], regions=self.mesh.regions[self.keep]))
        found = self.contacts.weight(sigma, current, self.terminals, skip=self.inside)
        if found is not None and (self.found is None or found[0] > self.found[0]):
            self.found = found

    def note(self):
        """``{"bodies": [one or two], "at_mm": [x, y, z], "share"}``, or None. One body: two parts of it meet so, or
        it and an electrode."""
        from simcase import CONTACT_WITHOUT_AREA_SHARE
        if self.found is None or not self.found[0] > CONTACT_WITHOUT_AREA_SHARE:
            return None
        share, one, other, at, _electrode = self.found
        bodies = [b for b in self.mesh.bodies if b in (one, other)]
        return dict(bodies=bodies, at_mm=[float(v) * 1e3 for v in at], share=float(share))


def _graph(cells, size):
    """The nodes that share a tetrahedron, each tied to the first of its tetrahedron."""
    return coo_matrix((np.ones(3 * len(cells), dtype=np.int8), (np.repeat(cells[:, 0], 3), cells[:, 1:].ravel())), shape=(size, size))


def _layer(mesh, conducting):
    """``(cells, nodes)``: which of the ``conducting`` tetrahedra the judgement needs, and the nodes that it must pass over.

    Conductors part only on a side of a body, and a node there keeps all its tetrahedra when every one with a node on a side is
    kept. That is a layer of the mesh, which makes the look shorter; the nodes further in have lost some of theirs. Where the
    layer of a body falls apart, as around a cavity, the tetrahedra along a way from piece to piece are kept too: the pieces
    would be taken for conductors of their own, which a terminal may not reach."""
    size = len(mesh.nodes)
    on_side = np.zeros(size, dtype=bool)
    for sides in mesh.sides.values():
        for triangles in sides.values():
            on_side[np.asarray(triangles)] = True
    layer = conducting & on_side[mesh.cells].any(axis=1)
    corners = mesh.cells[layer] + size * mesh.regions[layer][:, None]
    used, at = np.unique(corners, return_inverse=True)
    _, first = np.unique(connected_components(_graph(at.reshape(corners.shape), len(used)), directed=False)[1], return_index=True)
    starts = used[first]                                                                  # one node of each piece, with its body
    for body in np.flatnonzero(np.bincount(starts // size) > 1):
        mine = conducting & (mesh.regions == body)
        home, *others = (starts[starts // size == body] % size).tolist()
        before = breadth_first_order(_graph(mesh.cells[mine], size), home, directed=False)[1]
        way = np.zeros(size, dtype=bool)
        for node in others:
            while node >= 0 and not way[node]:
                way[node], node = True, int(before[node])
        layer |= mine & way[mesh.cells].any(axis=1)
    return layer, np.flatnonzero(~on_side)


def _by_body(sigma, regions, conducting):
    """``sigma`` with each conducting body's geometric mean on all its tetrahedra. The judgement compares the bodies by that mean,
    and takes it over the tetrahedra it is given, which are not all of them."""
    count = np.bincount(regions[conducting], minlength=int(regions.max()) + 1)
    logs = np.bincount(regions[conducting], weights=np.log(sigma[conducting]), minlength=len(count))
    return np.exp(logs / np.maximum(count, 1))[regions]


def noted(result, note):
    """A solve's answer with ``note``, when there is one."""
    if note is not None:
        result[KEY] = note
    return result
