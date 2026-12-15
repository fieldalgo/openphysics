# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Structured coax tetrahedra and the P1 Laplace TEM port mode, for the modal-port Maxwell tests.

Nodes (r_i cos t_j, r_i sin t_j, z_k) with r_i = a + (b - a) i / nr, t_j = 2 pi j / nt, z_k = length k / nz,
id k (nr + 1) nt + i nt + j. Annulus quads (i, j)-(i+1, j)-(i+1, j+1)-(i, j+1) split along (i, j)-(i+1, j+1);
each prism with bottom ids v0 < v1 < v2 and top w = v + (nr + 1) nt splits into (v0 v1 v2 w0), (v1 v2 w0 w1),
(v2 w0 w1 w2), which is conforming. Faces z = 0 and z = length are tagged "near" and "far", the rest "wall".
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from galerkin.core.spaces import EdgeSpace3D
from galerkin.mesh3d import Mesh3D


def coax(a, b, length, nr, nt, nz, regions=None):
    """(Mesh3D, annulus triangles, nodes per layer); regions: optional (region ids, names) per tetrahedron."""
    r = a + (b - a) * np.arange(nr + 1) / nr
    t = 2 * np.pi * np.arange(nt) / nt
    z = length * np.arange(nz + 1) / nz
    k, i, j = np.meshgrid(np.arange(nz + 1), np.arange(nr + 1), np.arange(nt), indexing="ij")
    nodes = np.column_stack([(r[i] * np.cos(t[j])).ravel(), (r[i] * np.sin(t[j])).ravel(), z[k].ravel()])
    layer = (nr + 1) * nt
    tri = []
    for p in range(nr):
        for q in range(nt):
            n00, n10 = p * nt + q, (p + 1) * nt + q
            n11, n01 = (p + 1) * nt + (q + 1) % nt, p * nt + (q + 1) % nt
            tri += [(n00, n10, n11), (n00, n11, n01)]
    tri = np.sort(np.array(tri), axis=1)
    tets = []
    for level in range(nz):
        v = tri + level * layer
        w = v + layer
        tets += [np.column_stack([v[:, 0], v[:, 1], v[:, 2], w[:, 0]]),
                 np.column_stack([v[:, 1], v[:, 2], w[:, 0], w[:, 1]]),
                 np.column_stack([v[:, 2], w[:, 0], w[:, 1], w[:, 2]])]
    tets = np.vstack(tets)
    plain = Mesh3D(nodes, tets)
    faces = plain.outward_boundary_faces()
    height = nodes[faces, 2]
    near, far = np.all(height == z[0], axis=1), np.all(height == z[-1], axis=1)
    tagged = {"near": faces[near], "far": faces[far], "wall": faces[~(near | far)]}
    if regions is None:
        mesh = Mesh3D(nodes, plain.tets, tagged_faces=tagged)
    else:
        ids, names = regions(nodes[plain.tets].mean(axis=1))
        mesh = Mesh3D(nodes, plain.tets, tagged_faces=tagged, regions=ids, region_names=names)
    return mesh.check(), tri, layer


def tem_mode(mesh, tri, layer, level, a):
    """Edge values phi(lower id) - phi(higher id) of the P1 Laplace potential on one port annulus, 0 off it.

    phi = 1 on r = a, 0 on the outer circle; ``level`` is the node layer of the port (0 or nz).
    """
    xy = mesh.nodes[:layer, :2]
    p = xy[tri]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    g = np.linalg.solve(np.stack([d1, d2], axis=1), np.eye(2)[None])          # (T, 2, 2) inverse rows
    grads = np.stack([-g[:, :, 0] - g[:, :, 1], g[:, :, 0], g[:, :, 1]], axis=1)   # (T, 3, 2)
    local = area[:, None, None] * np.einsum("tad,tbd->tab", grads, grads)
    k = coo_matrix((local.ravel(), (np.repeat(tri, 3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel())),
                   shape=(layer, layer)).tocsr()
    radius = np.hypot(*xy.T)
    inner, outer = np.isclose(radius, a, rtol=1e-12, atol=0), np.isclose(radius, radius.max(), rtol=1e-12, atol=0)
    phi = inner.astype(float)
    free = np.flatnonzero(~(inner | outer))
    fixed = np.flatnonzero(inner | outer)
    phi[free] = spsolve(k[free][:, free].tocsc(), -(k[free][:, fixed] @ phi[fixed]))
    edges = EdgeSpace3D(mesh).edges
    potential = np.full(mesh.num_nodes, np.nan)
    potential[level * layer:(level + 1) * layer] = phi
    on_port = np.all((edges >= level * layer) & (edges < (level + 1) * layer), axis=1)
    out = np.zeros(len(edges))
    out[on_port] = potential[edges[on_port, 0]] - potential[edges[on_port, 1]]
    return out
