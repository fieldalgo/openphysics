# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Every triangle of a 2D region mesh split in four, for the mesh check: the finer mesh keeps the nodes of the coarser one.

Meshing again with half the size would hide the error of a peak: a small hole keeps its first sides (``I-CIRCLE-SIDES``), and the
two meshes would share few nodes. A new node on an edge along a circle or an arc of the document goes onto it; every other
boundary stays as meshed."""

from __future__ import annotations

import math

import numpy as np

#: two lengths closer than this fraction of the mesh's diagonal are one
SAME = 1e-9


def document_circles(rc) -> list:
    """[(centre, radius, arcs)] in m of the circles of a region map; ``arcs`` the (start, turn) angles in rad of the pieces of a
    cut circle, None for a whole one."""
    at = [(float(x), float(y)) for x, y in rc.vertices]
    out: dict = {}
    for k in rc.curves:
        if k.kind == "line":
            continue
        c = tuple(float(v) for v in k.params["center"])
        r = math.sqrt(float(k.params["r2"]))
        arcs = out.setdefault((c, r), [])
        if k.kind == "arc":
            a, b = (math.atan2(at[v][1] - c[1], at[v][0] - c[0]) for v in (k.a, k.b))
            arcs.append((a, (b - a) % (2 * math.pi)))
    return [((c[0] * 1e-12, c[1] * 1e-12), r * 1e-12, arcs or None) for (c, r), arcs in out.items()]


def _borders(mesh, edges, inverse) -> np.ndarray:
    """Whether each edge borders the exterior, lies between two regions or carries a selection."""
    count = np.bincount(inverse, minlength=len(edges))
    regions = np.tile(np.asarray(mesh.regions), 3)
    low, high = np.full(len(edges), np.iinfo(np.int64).max), np.full(len(edges), -1)
    np.minimum.at(low, inverse, regions)
    np.maximum.at(high, inverse, regions)
    named = np.zeros(len(edges), dtype=bool)
    for table in (mesh.boundary_edges, mesh.selection_edges or {}, mesh.provenance_edges or {}):
        for e in table.values():
            if len(e):
                named[_index(edges, e)] = True
    return (count == 1) | (low != high) | named


def _index(edges, wanted) -> np.ndarray:
    """The rows of the sorted unique ``edges`` that hold the node pairs ``wanted``."""
    n = int(edges.max()) + 1
    wanted = np.sort(np.asarray(wanted, dtype=np.int64).reshape(-1, 2), axis=1)
    keys = edges[:, 0].astype(np.int64) * n + edges[:, 1]
    found = np.searchsorted(keys, wanted[:, 0] * n + wanted[:, 1])
    if np.any(found >= len(keys)) or np.any(keys[np.minimum(found, len(keys) - 1)] != wanted[:, 0] * n + wanted[:, 1]):
        raise ValueError("a tagged edge is no edge of the mesh")
    return found


def split_mesh(mesh, circles=()):
    """The ``galerkin.Mesh`` with every triangle of ``mesh`` split in four, its first nodes those of ``mesh``; regions, boundary
    and selection tags pass to the halves. ``circles`` are ``document_circles``."""
    from galerkin.mesh import Mesh
    t, p = np.asarray(mesh.triangles, dtype=np.int64), np.asarray(mesh.nodes, dtype=float)
    pairs = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
    inverse = np.asarray(inverse).ravel()
    middle = p[edges].mean(axis=1)
    if circles:
        tol = SAME * float(np.hypot(*np.ptp(p, axis=0)))
        border = _borders(mesh, edges, inverse)
        for centre, radius, arcs in circles:
            c = np.asarray(centre)
            on = np.abs(np.hypot(*(p - c).T) - radius) <= tol
            rows = np.flatnonzero(border & on[edges].all(axis=1))
            d = middle[rows] - c
            length = np.hypot(*d.T)
            keep = length > 0.5 * radius                                       # not a diameter or a long chord
            if arcs is not None:
                angle = np.arctan2(d[:, 1], d[:, 0])
                keep &= np.any([(angle - a) % (2 * math.pi) < turn for a, turn in arcs], axis=0)
            rows, d, length = rows[keep], d[keep], length[keep]
            middle[rows] = c + d * (radius / length)[:, None]
    ab, bc, ca = len(p) + inverse.reshape(3, -1)
    a, b, c = t.T
    fine = np.concatenate([np.column_stack(x) for x in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])
    nodes = np.vstack([p, middle])
    q = nodes[fine]
    area = (q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1]) - (q[:, 1, 1] - q[:, 0, 1]) * (q[:, 2, 0] - q[:, 0, 0])
    if not np.all(area > 0):
        raise ValueError("splitting the mesh turned a triangle over; use a finer mesh along the arcs")

    def halves(table):
        out = {}
        for name, e in (table or {}).items():
            e = np.asarray(e, dtype=np.int64).reshape(-1, 2)
            m = len(p) + _index(edges, e) if len(e) else np.empty(0, dtype=np.int64)
            out[name] = np.concatenate([np.column_stack([e[:, 0], m]), np.column_stack([m, e[:, 1]])])
        return out
    boundary = {}
    for name, own in mesh.boundary.items():
        source = mesh.boundary_edges.get(name)
        source = (mesh.selection_edges or {}).get(name) if source is None else source
        e = np.empty((0, 2), dtype=np.int64) if source is None else np.asarray(source, dtype=np.int64).reshape(-1, 2)
        boundary[name] = np.unique(np.concatenate([np.asarray(own, dtype=np.int64), len(p) + _index(edges, e)])) if len(e) else \
            np.asarray(own)
    return Mesh(nodes, fine, boundary=boundary, boundary_edges=halves(mesh.boundary_edges),
                regions=np.tile(np.asarray(mesh.regions), 4), region_names=list(mesh.region_names),
                provenance_edges=None if mesh.provenance_edges is None else halves(mesh.provenance_edges),
                selection_edges=None if mesh.selection_edges is None else halves(mesh.selection_edges))
