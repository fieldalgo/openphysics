# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Slit meshes for the 3D crack tests, built with NumPy: 2D rings around the front, extruded and cut into tets."""
import numpy as np

from galerkin.mesh3d import Mesh3D


def graded(first, length, growth):
    """Coordinates 0..length whose steps start at ``first`` and grow by ``growth``."""
    x, step = [0.0], first
    while x[-1] + step < length:
        x.append(x[-1] + step)
        step *= growth
    if len(x) > 1 and length - x[-1] < step / 2:
        x[-1] = length
    else:
        x.append(length)
    return np.array(x)


def _extrude(points, triangles, z, mirrored=False, reverse=False):
    """(nodes, tets): prisms over the triangles, each cut into three along its vertices' order in the plane.

    ``mirrored`` turns the cut of every second layer upside down, ``reverse`` that of every layer."""
    n, low = len(points), np.sort(triangles, axis=1)
    nodes = np.column_stack([np.tile(points, (len(z), 1)), np.repeat(z, n)])
    tets = []
    for k in range(len(z) - 1):
        a, b, c = (low + k * n).T
        d, e, f = (low + (k + 1) * n).T
        if reverse or (mirrored and k % 2):
            a, b, c, d, e, f = d, e, f, a, b, c
        tets += [np.column_stack(t) for t in ((a, b, c, f), (a, b, e, f), (a, d, e, f))]
    return nodes, np.vstack(tets)


def joined(mesh, axis):
    """The mesh and its mirror image in the plane where coordinate ``axis`` is 0, welded there; that face's tag goes."""
    n, flip = mesh.num_nodes, np.ones(3)
    flip[axis] = -1.0
    on = mesh.nodes[:, axis] == 0
    image = np.where(on, np.arange(n), n + np.cumsum(~on) - 1)
    nodes = np.vstack([mesh.nodes, mesh.nodes[~on] * flip])
    faces = {tag: np.vstack([f, image[f][:, ::-1]]) for tag, f in mesh.tagged_faces.items() if tag != f"{'xyz'[axis]}0"}
    return Mesh3D(nodes, np.vstack([mesh.tets, image[mesh.tets]]), tagged_faces=faces).check()


def _tagged(nodes, tets, tag_of):
    mesh = Mesh3D(nodes, tets)
    faces = mesh.outward_boundary_faces()
    tags = np.array([tag_of(f, nodes[f]) for f in faces])
    return Mesh3D(nodes, mesh.tets, tagged_faces={str(t): faces[tags == t] for t in np.unique(tags)}).check()


def cylinder(h, sectors, *, radius=1.0, thickness=0.3, layers=3, growth=1.3, mirrored=False):
    """A straight front on the z axis in a cylinder; the crack is y = 0, x < 0. Tags: outer, z0, z1, upper, lower."""
    r = graded(h, 1.0, growth)[1:]
    theta = np.linspace(-np.pi, np.pi, sectors + 1)
    points = np.vstack([[[0.0, 0.0]], *(np.column_stack([v * np.cos(theta), v * np.sin(theta)]) for v in r)])
    points[1 + np.arange(len(r)) * (sectors + 1), 1] = 0.0
    points[1 + np.arange(len(r)) * (sectors + 1) + sectors, 1] = 0.0
    at = lambda i, j: 1 + i * (sectors + 1) + j
    tri = [(0, at(0, j), at(0, j + 1)) for j in range(sectors)]
    for i in range(len(r) - 1):
        for j in range(sectors):
            tri += [(at(i, j), at(i + 1, j), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i, j + 1))]
    nodes, tets = _extrude(points, np.array(tri), np.linspace(0.0, thickness, layers + 1), mirrored)
    plane = nodes[:, 2]
    side = np.zeros(len(points), dtype=int)
    side[1:] = np.where((np.arange(len(points) - 1) % (sectors + 1)) == 0, -1,
                        np.where((np.arange(len(points) - 1) % (sectors + 1)) == sectors, 1, 0))
    side = np.tile(side, layers + 1)

    def tag_of(f, p):
        if np.ptp(plane[f]) == 0:
            return "z0" if plane[f[0]] == 0 else "z1"
        if np.all(p[:, 1] == 0) and np.all(p[:, 0] <= 0):
            return "upper" if side[f].max() == 1 else "lower"
        return "outer"
    return _tagged(radius * nodes, tets, tag_of)


def quarter_ellipse(h, sectors, *, a=1.0, c=1.0, width=8.0, height=8.0, depth=None, growth=1.5, core=0.8,
                    other_diagonal=False, reverse=False):
    """The quarter x, y > 0 of a body with the crack z = 0 inside (x/c)^2 + (y/a)^2 = 1.

    The body is 0 <= x <= width, 0 <= y <= depth (default width), |z| <= height. ``h`` is the first element size
    along y at the front. Tags: x0, x1, y0, y1, z0, z1, upper, lower.
    """
    depth = width if depth is None else depth
    phi = np.linspace(0.0, np.pi / 2, sectors + 1)
    cos, sin = np.cos(phi), np.sin(phi)
    cos[-1] = sin[0] = 0.0
    ellipse = np.column_stack([c * cos, a * sin])
    outer = np.column_stack([width * cos, depth * sin]) / np.maximum(cos, sin)[:, None]
    rings = [v * ellipse for v in 1 - graded(h / a, core, growth)[::-1]]
    front = len(rings) - 1
    gap = min(depth - a, width - c)
    steps = graded(h, gap, growth)[1:]
    rings += [ellipse * (1 + s / a) if s < 0.3 * min(gap, a) else None for s in steps]
    last = max(i for i, ring in enumerate(rings) if ring is not None)
    s0 = steps[last - front - 1] if last > front else 0.0
    for i in range(last + 1, len(rings)):
        w = (steps[i - front - 1] - s0) / (gap - s0)
        rings[i] = (1 - w) * rings[last] + w * outer
    points = np.vstack([[[0.0, 0.0]], *rings])
    n = sectors + 1
    at = lambda i, j: 1 + i * n + j
    tri = [(0, at(0, j), at(0, j + 1)) for j in range(sectors)]
    for i in range(len(rings) - 1):
        for j in range(sectors):
            if other_diagonal:
                tri += [(at(i, j), at(i + 1, j), at(i, j + 1)), (at(i + 1, j), at(i + 1, j + 1), at(i, j + 1))]
            else:
                tri += [(at(i, j), at(i + 1, j), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i, j + 1))]
    half = graded(h, height, growth)
    z = np.concatenate([-half[::-1], half[1:]])
    middle = len(half) - 1
    nodes, tets = _extrude(points, np.array(tri), z, reverse=reverse)
    inside = middle * len(points) + np.arange(1 + front * n)
    return _slit(nodes, tets, inside, (width, depth, height))


def quarter_disc(path):
    """The stored unstructured body 0 <= x, y <= 8, |z| <= 8 with a quarter circular crack of radius 1."""
    with np.load(path) as data:
        nodes, tets = data["nodes"], data["tets"].astype(int)
    radius = np.hypot(nodes[:, 0], nodes[:, 1])
    return _slit(nodes, tets, np.flatnonzero((nodes[:, 2] == 0) & (radius < 1 - 1e-9)), (8.0, 8.0, 8.0))


def _slit(nodes, tets, inside, size):
    """The body cut open at the vertices ``inside`` of the plane z = 0: they get a second copy for the lower side."""
    width, depth, height = size
    copy = np.arange(len(nodes))
    copy[inside] = len(nodes) + np.arange(len(inside))
    below = nodes[tets, 2].mean(axis=1) < 0
    tets[below] = copy[tets[below]]
    total = len(nodes)
    nodes = np.vstack([nodes, nodes[inside]])
    limits = (("x0", 0, 0.0), ("x1", 0, width), ("y0", 1, 0.0), ("y1", 1, depth), ("z0", 2, -height), ("z1", 2, height))

    def tag_of(f, p):
        for name, axis, value in limits:
            if np.all(np.abs(p[:, axis] - value) < 1e-12 * max(width, depth, height)):
                return name
        return "lower" if f.max() >= total else "upper"
    return _tagged(nodes, tets, tag_of)
