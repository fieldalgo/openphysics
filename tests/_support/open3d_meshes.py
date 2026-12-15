# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes for the open-boundary 3D electrostatic tests.

``shell_mesh``: concentric spherical shells, structured: a geodesic sphere of frequency ``n``
(meshloom.builder.sphere_patch, pure Python) copied at radii spaced geometrically, so each prism is about as
deep as it is wide, and each prism split into three tetrahedra by the vertex order of the surface (the rule
the engine's image mesh uses, written again here). ``plc_mesh``: meshloom's unstructured mesher on sphere
patches, an optional flat disk (an interior facet) and an optional cube, inside the outer sphere ``"outer"``.
"""
import math

import numpy as np

from galerkin import Mesh3D, from_mesher


def _geodesic(n):
    from meshloom import builder
    patch = builder.sphere_patch((0.0, 0.0, 0.0), 1.0, frequency=n)
    return np.asarray(patch["points"]), np.asarray(patch["triangles"])


def shell_radii(radii, n):
    """Geometric radial levels through every radius in ``radii`` with step ratio about 1 + 1.2/n."""
    levels = [radii[0]]
    for lo, hi in zip(radii[:-1], radii[1:]):
        m = max(1, math.ceil(math.log(hi / lo) / math.log(1 + 1.2 / n)))
        levels += [lo * (hi / lo) ** (k / m) for k in range(1, m + 1)]
        levels[-1] = hi
    return np.array(levels)


def shell_mesh(radii, n, names, center=(0.0, 0.0, 0.0)):
    """Concentric shells between ``radii[0] < radii[1] < ...``; region ``names[i]`` between radii i and i+1.

    Returns (Mesh3D, levels) with faces tagged ``"inner"`` (the sphere ``radii[0]``) and ``"outer"``.
    """
    unit, tri = _geodesic(n)
    levels = shell_radii(list(radii), n)
    S = len(unit)
    center = np.asarray(center, float)
    nodes = np.vstack([center + r * unit for r in levels])
    a, b, c = np.sort(tri, axis=1).T
    tets, regions = [], []
    bounds = list(radii)
    for k in range(len(levels) - 1):
        o, i = (k + 1) * S, k * S          # o: the outer level, i: the inner level (the rule's two copies)
        block = np.vstack([np.c_[a + o, b + o, c + o, c + i], np.c_[a + o, b + o, b + i, c + i],
                           np.c_[a + o, a + i, b + i, c + i]])
        mid = 0.5 * (levels[k] + levels[k + 1])
        region = next(j for j in range(len(bounds) - 1) if bounds[j] <= mid <= bounds[j + 1])
        tets.append(block)
        regions += [region] * len(block)
    tets = np.vstack(tets)
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    outward = tri.copy()                                   # geodesic triangles are wound outward
    last = (len(levels) - 1) * S
    faces = {"inner": outward[:, [0, 2, 1]], "outer": outward + last}
    mesh = Mesh3D(nodes, tets, regions=np.array(regions), region_names=list(names), tagged_faces=faces)
    mesh.check()
    return mesh, levels


def region_nodes(mesh, name):
    return np.unique(mesh.tets[mesh.regions == list(mesh.region_names).index(name)])


def plc_mesh(h, *, R, balls=(), disk=None, cube=None, outer_center=(0.0, 0.0, 0.0)):
    """meshloom mesh of the ball ``|x - outer_center| < R`` holding sphere patches ``balls`` ((centre, radius),
    tagged ``"ball<i>"``), an optional disk ``(radius,)`` in the plane z = 0 at the origin (interior facet
    ``"disk"``) and an optional cube of side ``cube`` at the origin (faces ``"cube"``). Returns (Mesh3D, out)."""
    import meshloom
    from meshloom import builder
    pts, facets, tags, locked = [], [], [], []
    count = 0

    def add(points, polygons, tag, lock):
        nonlocal count
        for poly in polygons:
            if lock:
                locked.append(len(facets))
            facets.append([[int(v) + count for v in poly]])
            tags.append(tag)
        pts.append(np.asarray(points, float))
        count += len(points)
    for k, (centre, radius) in enumerate(balls):
        patch = builder.sphere_patch(centre, radius, h)
        add(patch["points"], patch["triangles"], f"ball{k}", True)
    if disk is not None:
        m = builder.circle_segments(disk, h)
        t = 2 * np.pi * np.arange(m) / m
        add(np.c_[disk * np.cos(t), disk * np.sin(t), np.zeros(m)], [list(range(m))], "disk", False)
    if cube is not None:
        s = cube / 2
        corners = np.array([[x, y, z] for x in (-s, s) for y in (-s, s) for z in (-s, s)])
        quads = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
        add(corners, quads, "cube", False)
    patch = builder.sphere_patch(outer_center, R, h)
    add(patch["points"], patch["triangles"], "outer", True)
    out = meshloom.generate3d(np.vstack(pts), facets, h=h, facet_tags=tags, locked_facets=locked)
    return from_mesher(out), out


def tag_nodes(out, tag):
    """Node ids of every face (exterior or interior) of facet tag ``tag``."""
    return np.unique(np.asarray(out["facet_faces_by_tag"][tag]))
