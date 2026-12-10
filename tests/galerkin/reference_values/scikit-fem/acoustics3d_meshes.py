# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered meshes of the 3D acoustics references, built with NumPy only, and their canonical hash.

M-box (Lx, Ly, Lz; nx, ny, nz): vertices from np.linspace(0, L, n + 1) along each axis; every box
cell split into 6 tetrahedra around its diagonal (i, j, k)-(i+1, j+1, k+1) (Kuhn: one tetrahedron per
order of the three axis steps).

M-oct(a, R; N, M): the 1/8 spherical shell a <= r <= R in x, y, z >= 0. Three patches of the unit
cube's faces x = 1, y = 1, z = 1, each an N x N grid of np.linspace(0, 1, N + 1) in its two other
coordinates (in x, y, z order), map to the sphere by q -> q / np.linalg.norm(q); radial layers
r_m = a + (R - a) * m / M, m = 0..M (computed in that order). Vertex numbering: layer by layer from
m = 0; within a layer the patches in the order x = 1, y = 1, z = 1, each grid point (first coordinate
outer, second inner), a point already numbered on an earlier patch keeping its number. Every
hexahedron (patch cell x layer) gets its centroid (mean of its 8 vertices) as a new node, numbered
after all vertices; each of its 6 faces is split along the diagonal through the face's smallest global
vertex number, and each of the 12 triangles with the centroid is a tetrahedron.

Canonical hash: per tetrahedron its 4 vertex coordinates sorted lexicographically by (x, y, z), 12
values; the rows sorted lexicographically; SHA-256 of the (T, 12) float64 C-order bytes.
"""
import hashlib
from itertools import permutations

import numpy as np


def box(lengths, divisions):
    """(nodes (n, 3), tetrahedra (T, 4)) of M-box."""
    axes = [np.linspace(0.0, L, n + 1) for L, n in zip(lengths, divisions)]
    nx, ny, nz = divisions
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def index(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k
    tets = []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for order in permutations(range(3)):
                    v = np.array([i, j, k])
                    path = [index(*v)]
                    for axis in order:
                        v = v.copy()
                        v[axis] += 1
                        path.append(index(*v))
                    tets.append(path)
    return nodes, np.array(tets, dtype=np.int64)


def octant_shell(a, R, N, M):
    """(nodes (n, 3), tetrahedra (T, 4)) of M-oct(a, R; N, M)."""
    t = np.linspace(0.0, 1.0, N + 1)
    patches = []
    for axis in range(3):                         # the cube faces x = 1, y = 1, z = 1
        others = [d for d in range(3) if d != axis]
        grid = np.empty((N + 1, N + 1, 3))
        grid[..., axis] = 1.0
        grid[..., others[0]] = t[:, None]
        grid[..., others[1]] = t[None, :]
        patches.append(grid)
    # unique surface points in numbering order, and each patch grid's point index
    surface, key_index, patch_ids = [], {}, []
    for grid in patches:
        ids = np.empty((N + 1, N + 1), dtype=np.int64)
        for i in range(N + 1):
            for j in range(N + 1):
                q = grid[i, j]
                key = tuple(q)
                if key not in key_index:
                    key_index[key] = len(surface)
                    surface.append(q / np.linalg.norm(q))
                ids[i, j] = key_index[key]
        patch_ids.append(ids)
    surface = np.array(surface)
    S = len(surface)
    radii = [a + (R - a) * m / M for m in range(M + 1)]
    vertices = np.vstack([surface * r for r in radii])

    def node(m, s):
        return m * S + s
    hexes = []
    for ids in patch_ids:
        for i in range(N):
            for j in range(N):
                quad = [ids[i, j], ids[i + 1, j], ids[i + 1, j + 1], ids[i, j + 1]]
                for m in range(M):
                    hexes.append([node(m, s) for s in quad] + [node(m + 1, s) for s in quad])
    hexes = np.array(hexes, dtype=np.int64)
    # the six faces of a hexahedron (0-3 the inner quad, 4-7 the outer one), each a cycle
    faces = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    centroids = vertices[hexes].mean(axis=1)
    tets = []
    for h, hexa in enumerate(hexes):
        c = len(vertices) + h
        for face in faces:
            cycle = [hexa[f] for f in face]
            start = int(np.argmin(cycle))
            p0, p1, p2, p3 = (cycle[(start + k) % 4] for k in range(4))
            tets.append([p0, p1, p2, c])
            tets.append([p0, p2, p3, c])
    return np.vstack([vertices, centroids]), np.array(tets, dtype=np.int64)


def canonical_hash(nodes, tets):
    coords = nodes[tets]                                          # (T, 4, 3)
    rows = np.empty((len(tets), 12))
    for k, tet in enumerate(coords):
        order = np.lexsort((tet[:, 2], tet[:, 1], tet[:, 0]))
        rows[k] = tet[order].ravel()
    rows = rows[np.lexsort(rows.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(rows, dtype=np.float64).tobytes(order="C")).hexdigest()


def oriented(nodes, tets):
    """Tetrahedra with positive volume (swaps two vertices where needed)."""
    p = nodes[tets]
    volume = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    tets = tets.copy()
    flip = volume < 0
    tets[flip, 1], tets[flip, 2] = tets[flip, 2].copy(), tets[flip, 1].copy()
    return tets
