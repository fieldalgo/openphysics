# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mesh helpers of the magnet and force tests: nested red refinement that keeps circles round, and the
r >= 0 half of a polar disk mesh as an (r, z) mesh."""
import numpy as np

from galerkin.mesh import Mesh, disk_mesh


def refine(mesh, circles=(), tol=1e-9):
    """Red refinement, every triangle into four. The midpoint of an edge whose two ends lie on one of
    ``circles`` ((center, radius)) is moved onto that circle. Regions and boundary_edges tags carry over."""
    p, t = mesh.nodes, mesh.triangles
    n = len(p)
    local = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    edges, inverse = np.unique(local, axis=0, return_inverse=True)
    middle = p[edges].mean(axis=1)
    for center, radius in circles:
        center = np.asarray(center, dtype=float)
        da = np.hypot(*(p[edges[:, 0]] - center).T)
        db = np.hypot(*(p[edges[:, 1]] - center).T)
        on = (np.abs(da - radius) < tol*radius) & (np.abs(db - radius) < tol*radius)
        v = middle[on] - center
        middle[on] = center + radius*v/np.hypot(*v.T)[:, None]
    nodes = np.concatenate([p, middle])
    k = n + inverse.reshape(3, -1).T                                    # midpoints of (0 1), (1 2), (2 0)
    a, b, c = t[:, 0], t[:, 1], t[:, 2]
    triangles = np.concatenate([np.stack([a, k[:, 0], k[:, 2]], 1), np.stack([k[:, 0], b, k[:, 1]], 1),
                                np.stack([k[:, 2], k[:, 1], c], 1), np.stack([k[:, 0], k[:, 1], k[:, 2]], 1)])
    regions = None if mesh.regions is None else np.tile(mesh.regions, 4)
    lookup = {tuple(e): n + i for i, e in enumerate(edges)}
    tagged = {}
    for tag, pairs in mesh.boundary_edges.items():
        out = []
        for u, v in np.asarray(pairs).reshape(-1, 2):
            mid = lookup[tuple(sorted((int(u), int(v))))]
            out += [[u, mid], [mid, v]]
        tagged[tag] = np.array(out, dtype=int)
    return Mesh(nodes, triangles, {tag: np.unique(v) for tag, v in tagged.items()}, tagged, regions,
                mesh.region_names)


def half_disk(radii, n_r, n_theta, names, zc=0.0):
    """The r >= 0 half of galerkin.mesh.disk_mesh (n_theta a multiple of 4), centred at (0, zc): an (r, z)
    mesh with the tags 'outer' (the arc) and 'axis' (r = 0)."""
    if n_theta % 4:
        raise ValueError("n_theta must be a multiple of 4")
    disk = disk_mesh(radii, n_r, n_theta, names)
    p = disk.nodes.copy()
    p[np.abs(p[:, 0]) < 1e-12*max(radii), 0] = 0.0
    keep = p[disk.triangles].mean(axis=1)[:, 0] > 0
    used = np.unique(disk.triangles[keep])
    new = -np.ones(len(p), dtype=int)
    new[used] = np.arange(len(used))
    nodes = p[used]
    nodes[:, 1] += zc
    triangles = new[disk.triangles[keep]]
    outer = disk.boundary_edges["outer"]
    outer = new[outer[np.all(new[outer] >= 0, axis=1)]]
    local = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    local, counts = np.unique(local, axis=0, return_counts=True)
    exterior = local[counts == 1]
    axis = exterior[np.all(nodes[exterior, 0] == 0, axis=1)]
    tagged = {"outer": outer, "axis": axis}
    return Mesh(nodes, triangles, {tag: np.unique(v) for tag, v in tagged.items()}, tagged,
                disk.regions[keep], disk.region_names)
