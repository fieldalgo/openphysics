# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How well a solved large-sliding 3D contact pair is resolved by its slave surface (package-private).

The mortar conditions hold at the slave nodes. A master surface whose contact lies between slave nodes, on a slave
face none of whose nodes is active, is not felt: a rigid sphere pressed into a coarse block can come out with no
contact force at all while it is inside the block. ``penetration`` measures, at the final positions, how deep a master
triangle lies behind such a face (over the face's size), at the vertices of their clipped overlap, so a master edge or
a partly covering triangle counts as well as a vertex. ``thin_patches`` finds the patches of active nodes that are no
more than one node wide. ``rotations`` gives the rotation of each element.
"""
import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import scipy.sparse as sp


def _clip(poly, tri):
    """Sutherland-Hodgman: the polygon (k, 2) clipped by the counterclockwise triangle (3, 2)."""
    for e in range(3):
        a, b = tri[e], tri[(e + 1) % 3]
        if not len(poly):
            break
        edge = b - a
        side = edge[0] * (poly[:, 1] - a[1]) - edge[1] * (poly[:, 0] - a[0])
        out = []
        for i in range(len(poly)):
            j = (i + 1) % len(poly)
            if side[i] >= 0:
                out.append(poly[i])
            if (side[i] >= 0) != (side[j] >= 0):
                t = side[i] / (side[i] - side[j])
                out.append(poly[i] + t * (poly[j] - poly[i]))
        poly = np.array(out).reshape(-1, 2)
    return poly


def _near_active(faces, active):
    """Nodes that are active or share a slave face with an active node."""
    near = active.copy()
    near[faces[active[faces].any(axis=1)].ravel()] = True
    return near


def penetration(slave_points, faces, master_points, master_faces, active):
    """The largest depth, over the size sqrt(2 area) of the slave face, at which a master triangle facing a slave face
    lies behind it (inside the slave body: by less than one face size, or crossing the face, where the depth is capped
    just below one face size), over the slave faces away from every active
    node (none of their nodes is active or shares a face with an active node: the ring next to a resolved patch
    carries the master's curvature between the nodes). The depth is taken at the vertices of the overlap of the master
    triangle and the slave face, clipped in the slave face's plane."""
    xs = np.asarray(slave_points, float)
    ym = np.asarray(master_points, float)
    faces, mfaces = np.asarray(faces, int), np.asarray(master_faces, int)
    if not len(mfaces):
        return 0.0
    a, b, c = (xs[faces[:, k]] for k in range(3))
    n = np.cross(b - a, c - a)
    area2 = np.linalg.norm(n, axis=1)
    keep = area2 > 0
    n[keep] /= area2[keep, None]
    size = np.sqrt(area2)
    candidates = np.flatnonzero(keep & ~_near_active(faces, active)[faces].any(axis=1))
    if not len(candidates):
        return 0.0
    mp = ym[mfaces]                                                                # (M, 3, 3)
    mn = np.cross(mp[:, 1] - mp[:, 0], mp[:, 2] - mp[:, 0])
    mn_len = np.linalg.norm(mn, axis=1)
    mcen = mp.mean(axis=1)
    mrad = np.linalg.norm(mp - mcen[:, None], axis=2).max(axis=1)
    tree = cKDTree(mcen)
    scen = (a + b + c) / 3
    srad = np.maximum.reduce([np.linalg.norm(p - scen, axis=1) for p in (a, b, c)])
    deepest = 0.0
    for f in candidates:
        near = tree.query_ball_point(scen[f], srad[f] + mrad.max() + size[f])
        if not near:
            continue
        near = np.asarray(near)
        near = near[(mn_len[near] > 0) & (np.einsum("mk,k->m", mn[near], n[f]) < 0)]  # master faces facing the slave
        if not len(near):
            continue
        e1 = (b[f] - a[f]) / np.linalg.norm(b[f] - a[f])
        e2 = np.cross(n[f], e1)
        basis = np.column_stack([e1, e2])
        tri = np.array([[0.0, 0.0], (b[f] - a[f]) @ basis, (c[f] - a[f]) @ basis])
        for m in near:
            rel = mp[m] - a[f]
            q, height = rel @ basis, rel @ n[f]                                     # height > 0 outside the slave
            if -height.max() >= size[f] or height.min() >= 0:
                continue
            area_q = (q[1, 0] - q[0, 0]) * (q[2, 1] - q[0, 1]) - (q[2, 0] - q[0, 0]) * (q[1, 1] - q[0, 1])
            if abs(area_q) <= 1e-14 * size[f] ** 2:
                continue
            if area_q < 0:
                q, height = q[[0, 2, 1]], height[[0, 2, 1]]
                area_q = -area_q
            poly = _clip(tri, q)
            if not len(poly):
                continue
            # the master's height at the polygon's vertices (linear over the master triangle)
            d0, d1, d2 = q[0], q[1] - q[0], q[2] - q[0]
            rel2 = poly - d0
            det = d1[0] * d2[1] - d1[1] * d2[0]
            v = (rel2[:, 0] * d2[1] - rel2[:, 1] * d2[0]) / det
            w = (d1[0] * rel2[:, 1] - d1[1] * rel2[:, 0]) / det
            h = height[0] + v * (height[1] - height[0]) + w * (height[2] - height[0])
            depth = -h.min()
            if h.max() >= 0.0:                  # the overlap crosses the slave face: deeper entries count, capped
                depth = min(depth, 0.999 * size[f])
            if 0 < depth < size[f]:
                deepest = max(deepest, float(depth / size[f]))
    return deepest


def thin_patches(slave_points, faces, active, pressure):
    """(count of active nodes in thin patches, share of the force they carry, the patch sizes): a patch of active
    slave nodes (connected through the edges of the slave faces) is thin when none of its nodes has all its neighbours
    on the slave surface active. The force of a node is its pressure times a third of the area of its faces; a patch
    that is the whole slave surface is never thin."""
    xs = np.asarray(slave_points, float)
    faces = np.asarray(faces, int)
    nodes = np.flatnonzero(active)
    if not len(nodes):
        return 0, 0.0, []
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    nbr_open = np.zeros(len(xs), bool)                                  # a neighbour on the surface is not active
    nbr_open[edges[~active[edges[:, 1]], 0]] = True
    nbr_open[edges[~active[edges[:, 0]], 1]] = True
    inner = edges[active[edges].all(axis=1)]
    pos = -np.ones(len(xs), int)
    pos[nodes] = np.arange(len(nodes))
    graph = sp.csr_array((np.ones(len(inner)), (pos[inner[:, 0]], pos[inner[:, 1]])), shape=(len(nodes), len(nodes)))
    count, label = connected_components(graph, directed=False)
    a, b, c = (xs[faces[:, k]] for k in range(3))
    third = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1) / 3
    area = np.zeros(len(xs))
    for k in range(3):
        np.add.at(area, faces[:, k], third)
    force = np.asarray(pressure, float) * area
    total = float(force[nodes].sum())
    thin_count, thin_force, sizes = 0, 0.0, []
    whole = len(np.unique(faces))
    for p in range(count):
        members = nodes[label == p]
        sizes.append(len(members))
        if len(members) < whole and nbr_open[members].all():
            thin_count += len(members)
            thin_force += float(force[members].sum())
    return thin_count, (thin_force / total if total > 0 else 0.0), sizes


def rotations(nodes, tets, displacement):
    """(volume-weighted 95th percentile, mean) of the element rotation angles (rad): the rotation part of each
    tetrahedron's deformation gradient I + grad u, and that of the body's volume-weighted mean gradient."""
    p = np.asarray(nodes, float)
    t = np.asarray(tets, int)
    u = np.asarray(displacement, float)
    E = np.stack([p[t[:, k]] - p[t[:, 0]] for k in (1, 2, 3)], axis=2)
    U = np.stack([u[t[:, k]] - u[t[:, 0]] for k in (1, 2, 3)], axis=2)
    vol = np.abs(np.linalg.det(E)) / 6
    F = np.eye(3) + U @ np.linalg.inv(E)

    def angle(Fm):
        w, _, vt = np.linalg.svd(Fm)
        R = w @ vt
        trace = np.trace(R, axis1=-2, axis2=-1)
        return np.arccos(np.clip((trace - 1) / 2, -1.0, 1.0))

    per = angle(F)
    order = np.argsort(per)
    cum = np.cumsum(vol[order]) / vol.sum()
    p95 = float(per[order][np.searchsorted(cum, 0.95)])
    mean = float(angle(np.einsum("t,tij->ij", vol, F) / vol.sum()))
    return p95, mean
