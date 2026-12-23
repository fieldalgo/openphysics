# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Every tetrahedron of a 3D document mesh split in eight, for the mesh check: the finer mesh keeps the nodes of the coarser
one, so the two are compared node by node.

Each corner keeps a tetrahedron of half the size, and the octahedron left inside is cut in four along its shortest diagonal,
which keeps the shapes. A new node on an edge in a cylinder or sphere face of the document goes onto that surface; every other
boundary stays as meshed. ``fine_counts`` gives the size of the finer mesh without building it."""

from __future__ import annotations

from dataclasses import dataclass
import copy

import numpy as np

EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
#: tetrahedra handled at once where only a count is wanted
CHUNK = 500_000
#: a tetrahedron that a move onto a curved surface leaves below this fraction of its volume keeps its edges straight
LEAST_VOLUME = 0.1


def _edge_keys(cells, pairs, n):
    e = np.sort(np.asarray(cells, dtype=np.int64)[:, pairs].reshape(-1, 2), axis=1)
    return e[:, 0] * n + e[:, 1]


def fine_counts(mesh) -> tuple[int, int]:
    """(nodes, tetrahedra) of the split mesh: N + the number of distinct edges, and 8 T."""
    tets, n = np.asarray(mesh.tets), int(mesh.num_nodes)
    keys = np.empty(0, dtype=np.int64)
    for i in range(0, len(tets), CHUNK):
        keys = np.union1d(keys, np.unique(_edge_keys(tets[i:i + CHUNK], EDGES, n)))
    return n + len(keys), 8 * len(tets)


@dataclass(frozen=True)
class Surface:
    """A cylinder (``axis`` 2, its axis along z) or sphere (``axis`` None) face of the document: its centre and radius in m
    and the (F, 3) mesh faces on it."""
    centre: tuple
    radius: float
    axis: int | None
    faces: np.ndarray

    def offset(self, p):
        """From the axis or the centre to the points ``p``."""
        d = np.asarray(p, dtype=float) - np.asarray(self.centre)
        if self.axis is not None:
            d = d.copy()
            d[:, self.axis] = 0.0
        return d


def document_surfaces(component, built) -> list:
    """The ``Surface``s of a component's cylinders and spheres on its mesh ``built`` (a ``Mesh3DResult``; None: none)."""
    if built is None:
        return []
    out = []
    for f in component.features:
        part = {"cylinder": "side", "sphere": "surface"}.get(f.type)
        faces = built.provenance_faces.get(f"{f.id}.{part}") if part else None
        if faces is None or not len(faces):
            continue
        d, m = f.data, (lambda v: float(v) * 1e-12)
        centre = (m(d["cx"]), m(d["cy"]), m(d["cz"]) if f.type == "sphere" else 0.0)
        out.append(Surface(centre, m(d["r"]), None if f.type == "sphere" else 2, np.asarray(faces, dtype=np.int64)))
    return out


def _volumes(p, t):
    q = p[t]
    return np.einsum("ti,ti->t", q[:, 1] - q[:, 0], np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 0])) / 6


#: the octahedron cut along each of its three diagonals (edge numbers): the diagonal, then the other four around it, so that
#: (diagonal, i, i + 1) has the parent's orientation
_DIAGONALS = (((0, 5), (1, 2, 4, 3)), ((1, 4), (0, 3, 5, 2)), ((2, 3), (0, 1, 5, 4)))


class Split:
    """The split of one mesh: ``nodes``, ``tets`` (tetrahedron t of the mesh gives t, t + T, ... t + 7 T), ``straight``, the
    number of nodes kept off a curved surface, and ``faces``, which splits any (F, 3) faces of the mesh in four."""

    def __init__(self, nodes, tets, surfaces=()):
        p, t = np.asarray(nodes, dtype=float), np.asarray(tets, dtype=np.int64)
        self.n = n = len(p)
        self.keys, inverse = np.unique(_edge_keys(t, EDGES, n), return_inverse=True)
        m = np.asarray(inverse).reshape(-1, 6)
        ends = np.column_stack([self.keys // n, self.keys % n])
        straight = p[ends].mean(axis=1)
        lengths = np.stack([np.linalg.norm(straight[m[:, a]] - straight[m[:, b]], axis=1) for (a, b), _ in _DIAGONALS], 1)
        cut = lengths.argmin(axis=1)
        mid = n + m
        a, b, c, d = t.T
        ab, ac, ad, bc, bd, cd = mid.T
        parts = [np.stack(x, 1) for x in ((a, ab, ac, ad), (ab, b, bc, bd), (ac, bc, c, cd), (ad, bd, cd, d))]
        inner = np.empty((4, len(t), 4), dtype=np.int64)
        for k, ((x, y), ring) in enumerate(_DIAGONALS):
            s = cut == k
            for i in range(4):
                inner[i, s] = np.stack([mid[s, x], mid[s, y], mid[s, ring[i]], mid[s, ring[(i + 1) % 4]]], 1)
        self.tets = np.concatenate([*parts, *inner])
        moved = self._onto_surfaces(p, straight, ends, surfaces)
        self.straight = 0
        rows = np.flatnonzero(np.any(moved != straight, axis=1))
        if len(rows):
            touched = np.zeros(len(self.keys), dtype=bool)
            touched[rows] = True
            own = np.flatnonzero(touched[m].any(axis=1))                  # the tetrahedra with a moved node
            whole = _volumes(p, t[own])
            while True:
                q = np.vstack([p, moved])
                small = np.min([_volumes(q, self.tets[own + k * len(t)]) / whole for k in range(8)], axis=0)
                bad = small < LEAST_VOLUME / 8
                if not bad.any():
                    break
                back = np.unique(m[own[bad]])
                back = back[touched[back]]
                if not len(back):
                    raise ValueError("splitting the mesh gave a tetrahedron without volume")
                moved[back] = straight[back]
                touched[back] = False
                self.straight += len(back)
        self.nodes = np.vstack([p, moved])

    def _rows(self, keys):
        found = np.searchsorted(self.keys, keys)
        if np.any(found >= len(self.keys)) or np.any(self.keys[np.minimum(found, len(self.keys) - 1)] != keys):
            raise ValueError("a face is no face of the mesh")
        return found

    def _onto_surfaces(self, p, straight, ends, surfaces):
        moved = straight.copy()
        for s in surfaces:
            rows = np.unique(self._rows(_edge_keys(s.faces, np.array([[0, 1], [1, 2], [2, 0]]), self.n)))
            d = s.offset(straight[rows])
            length = np.linalg.norm(d, axis=1)
            ok = length > 0.5 * s.radius
            moved[rows[ok]] = straight[rows[ok]] + d[ok] * (s.radius / length[ok] - 1)[:, None]
        return moved

    def faces(self, faces):
        f = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        if not len(f):
            return f
        ij, jk, ki = (self.n + self._rows(_edge_keys(f, np.array([e]), self.n)) for e in ((0, 1), (1, 2), (2, 0)))
        i, j, k = f.T
        return np.concatenate([np.stack(x, 1) for x in ((i, ij, ki), (ij, j, jk), (ki, jk, k), (ij, jk, ki))])


def split_mesh3d(mesh, surfaces=()):
    """``(galerkin.Mesh3D, Split)`` of a mesh split in eight, with its regions, face tags, interfaces and provenance faces."""
    from galerkin.mesh3d import Mesh3D
    s = Split(mesh.nodes, mesh.tets, surfaces)
    regions = None if mesh.regions is None else np.tile(np.asarray(mesh.regions), 8)
    fine = Mesh3D(s.nodes, s.tets, regions=regions, region_names=mesh.region_names,
                  tagged_faces={k: s.faces(f) for k, f in mesh.tagged_faces.items()},
                  interfaces={k: s.faces(f) for k, f in mesh.interfaces.items()},
                  interface_names=dict(mesh.interface_names))
    if getattr(mesh, "provenance_faces", None) is not None:
        fine.provenance_faces = {k: s.faces(f) for k, f in mesh.provenance_faces.items()}
    return fine, s


def split_built(mesh, built, surfaces=()):
    """``(mesh, built, Split)`` of ``thermal3d.build``'s mesh and ``Mesh3DResult`` (None on the extrude route)."""
    fine, s = split_mesh3d(mesh, surfaces)
    if built is None:
        return fine, None, s
    out = copy.copy(built)
    out.mesh = fine
    out.provenance_faces = {k: s.faces(f) for k, f in built.provenance_faces.items()}
    out.facet_faces = [s.faces(f) for f in built.facet_faces]
    t = len(mesh.tets)
    out.selections, out.selection_nodes = {}, {}
    for name, (kind, chosen) in built.selections.items():
        if kind == "region":
            chosen = np.asarray(chosen, dtype=np.int64)
            new = np.concatenate([chosen + k * t for k in range(8)])
            nodes = np.unique(s.tets[new]) if len(new) else new
        else:
            new = s.faces(chosen)
            nodes = np.unique(new)
        out.selections[name], out.selection_nodes[name] = (kind, new), nodes
    out.diagnostics, out.raw = [], None
    return fine, out, s
