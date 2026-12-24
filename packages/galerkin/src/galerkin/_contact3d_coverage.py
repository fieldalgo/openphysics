# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How well a solved 3D contact pair is resolved by its slave surface (package-private).

The mortar conditions hold at the slave nodes. A master surface whose contact lies between slave nodes, on a slave
face none of whose nodes is active, is not felt: a rigid sphere pressed into a coarse block can come out with no
contact force at all while it is inside the block. ``coverage`` measures, at the final positions, the deepest master
vertex inside such a face (over the face's size) and the size of each patch of active slave nodes.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

_CHUNK = 2 ** 22


def coverage(slave_points, faces, master_points, active_nodes):
    """(deepest, patches): deepest is the largest depth, over the size sqrt(2 area) of the face, of a master vertex
    that projects inside a slave face away from every active node and lies behind it (inside the slave body) by less than one
    face size; patches lists the number of nodes of each connected patch of active slave nodes (connected through the
    edges of the slave faces) that is not the whole slave surface."""
    xs = np.asarray(slave_points, float)
    faces = np.asarray(faces, int)
    ym = np.asarray(master_points, float)
    active = np.zeros(len(xs), bool)
    active[np.asarray(active_nodes, int)] = True
    a, b, c = (xs[faces[:, k]] for k in range(3))
    n = np.cross(b - a, c - a)
    area2 = np.linalg.norm(n, axis=1)
    keep = area2 > 0
    n[keep] /= area2[keep, None]
    size = np.sqrt(area2)
    # faces away from every active node: none of their nodes is active or shares a face with an active node (the
    # ring next to a patch carries the master's curvature between the nodes of a resolved contact)
    near = active.copy()
    near[faces[active[faces].any(axis=1)].ravel()] = True
    open_face = keep & ~near[faces].any(axis=1)
    deepest = 0.0
    idx = np.flatnonzero(open_face)
    if len(idx) and len(ym):
        step = max(1, _CHUNK // max(len(ym), 1))
        for s in range(0, len(idx), step):
            f = idx[s:s + step]
            e0, e1 = b[f] - a[f], c[f] - a[f]
            rel = ym[None, :, :] - a[f][:, None, :]                                  # (F, M, 3)
            depth = -np.einsum("fmk,fk->fm", rel, n[f])                               # > 0 behind the face
            d00, d01, d11 = (np.einsum("fk,fk->f", u, v) for u, v in ((e0, e0), (e0, e1), (e1, e1)))
            r0, r1 = np.einsum("fmk,fk->fm", rel, e0), np.einsum("fmk,fk->fm", rel, e1)
            det = d00 * d11 - d01 * d01
            v = (d11[:, None] * r0 - d01[:, None] * r1) / det[:, None]
            w = (d00[:, None] * r1 - d01[:, None] * r0) / det[:, None]
            inside = (v >= 0) & (w >= 0) & (v + w <= 1) & (depth > 0) & (depth < size[f][:, None])
            if inside.any():
                deepest = max(deepest, float((np.where(inside, depth, 0.0) / size[f][:, None]).max()))
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    edges = edges[active[edges].all(axis=1)]
    nodes = np.flatnonzero(active)
    patches = []
    if len(nodes):
        pos = -np.ones(len(xs), int)
        pos[nodes] = np.arange(len(nodes))
        graph = sp.csr_array((np.ones(len(edges)), (pos[edges[:, 0]], pos[edges[:, 1]])),
                             shape=(len(nodes), len(nodes)))
        count, label = connected_components(graph, directed=False)
        patches = np.bincount(label, minlength=count).tolist()
    # a patch that is the whole slave surface (a face pressed flat) is not a small contact on a larger surface
    whole = len(np.unique(faces))
    patches = [n for n in patches if n < whole]
    return deepest, patches


def mean_rotation(nodes, tets, displacement):
    """The angle (rad) of the rotation part of a body's volume-weighted mean deformation gradient I + mean(grad u)."""
    p = np.asarray(nodes, float)
    t = np.asarray(tets, int)
    u = np.asarray(displacement, float)
    E = np.stack([p[t[:, k]] - p[t[:, 0]] for k in (1, 2, 3)], axis=2)        # (T, 3, 3) columns: edges
    U = np.stack([u[t[:, k]] - u[t[:, 0]] for k in (1, 2, 3)], axis=2)
    vol = np.abs(np.linalg.det(E)) / 6
    grad = U @ np.linalg.inv(E)                                                   # du/dX per tetrahedron
    F = np.eye(3) + np.einsum("t,tij->ij", vol, grad) / vol.sum()
    w, _, vt = np.linalg.svd(F)
    R = w @ vt
    if np.linalg.det(R) < 0:
        return np.pi
    return float(np.arccos(np.clip((np.trace(R) - 1) / 2, -1.0, 1.0)))
