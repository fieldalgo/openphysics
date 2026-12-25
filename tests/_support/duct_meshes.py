# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes of ducts and expansion chambers along x with the ports "a" (low x) and "b" (high x), for the tests of galerkin.acoustic_ports."""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D


def tagged(nodes, tets, **where):
    """The mesh with its outer faces wound outwards; ``where``: {tag: a function of the faces' centres}, the rest is "wall"."""
    faces = tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    faces, opposite = faces[first[count == 1]], tets.ravel()[first[count == 1]]
    a, b, c = np.moveaxis(nodes[faces], 1, 0)
    inward = np.sum(np.cross(b - a, c - a) * (a - nodes[opposite]), axis=1) < 0
    faces[inward] = faces[inward][:, ::-1]
    centre, left, tags = nodes[faces].mean(axis=1), np.ones(len(faces), dtype=bool), {}
    for tag, inside in where.items():
        mine = inside(centre)
        tags[tag], left = faces[mine], left & ~mine
    return Mesh3D(nodes, tets, tagged_faces={**tags, "wall": faces[left]})


def between(ends, edges, h, growth, top):
    """Planes on ``ends`` with all ``edges`` among them; cells of ``h`` at the edges that grow by ``growth`` to at most ``top``."""
    ends, edges = ({round(float(v), 10) for v in values} for values in (ends, edges))
    out, places = [], sorted({*ends, *edges})
    for a, b in zip(places[:-1], places[1:]):
        left, right = a in edges, b in edges
        if not left and not right:
            out += list(np.linspace(a, b, int(np.ceil((b - a) / top)) + 1))
            continue
        far, steps, size = (b - a) / (2 if left and right else 1), [0.0], h
        while steps[-1] < far - 1e-12:
            steps.append(steps[-1] + size)
            size = min(size * growth, top)
        steps = np.array(steps) * far / steps[-1]
        out += list(a + steps) * left + list(b - steps[::-1]) * right
    return np.unique(np.round(out, 10))


def duct(length, width, height, cells, order=2, section=None):
    """A straight duct of ``cells`` (along, across, across); ``section`` moves the points (N, 2) of [-1, 1]^2 in the place of a rectangle."""
    if section is None:
        box = box_mesh(length, width, height, *cells)
        nodes = box.nodes
    else:
        box = box_mesh(length, 2.0, 2.0, *cells)
        nodes = np.column_stack([box.nodes[:, 0], section(box.nodes[:, 1:] - 1)])
    mesh = tagged(nodes, box.tets.copy(), a=lambda c: c[:, 0] < 1e-9, b=lambda c: c[:, 0] > length - 1e-9)
    return QuadraticMesh3D(mesh) if order == 2 else mesh


def disc(radius, turn=0.0):
    """The map of [-1, 1]^2 onto a disc, turned by ``turn`` rad about its middle."""
    def onto(p):
        shell, away = np.abs(p).max(axis=1), np.hypot(*p.T)
        c, s = np.cos(turn), np.sin(turn)
        return radius * (p * np.divide(shell, away, out=np.ones(len(p)), where=away > 0)[:, None]) @ np.array([[c, s], [-s, c]])
    return onto


def chamber(section, length, inlet, outlet, pipes, h, top, order=2, foam=None, growth=1.7):
    """A chamber [0, section[0]] x [0, section[1]] with pipes (y, z, width in y, width in z) of the lengths ``pipes`` at its ends; 0: the
    port lies in the chamber's end wall. ``foam``: the region "foam" lies beyond this y, and "cloth" names the faces between."""
    edges = [sorted({v for o in (inlet, outlet) for v in (o[k], o[k] + o[k + 2]) if 1e-12 < v < section[k] - 1e-12}) for k in (0, 1)]
    if foam:
        edges[0].append(foam)
    planes = [between((-pipes[0], length + pipes[1]), (0.0, length), h, growth, top), *(between((0.0, section[k]), edges[k], h, growth, top) for k in (0, 1))]
    count = [len(p) - 1 for p in planes]
    box = box_mesh(1.0, 1.0, 1.0, *count)
    at = np.rint(box.nodes * count).astype(int)
    nodes = np.column_stack([p[at[:, k]] for k, p in enumerate(planes)])
    x, *side = nodes[box.tets].mean(axis=1).T

    def within(o, y, z):
        return (y > o[0]) & (y < o[0] + o[2]) & (z > o[1]) & (z < o[1] + o[3])
    keep = (x > 0) & (x < length) | (x < 0) & within(inlet, *side) | (x > length) & within(outlet, *side)
    used, tets = np.unique(box.tets[keep], return_inverse=True)
    nodes, tets = nodes[used], tets.reshape(-1, 4)
    mesh = tagged(nodes, tets, a=lambda c: (c[:, 0] < 1e-9 - pipes[0]) & within(inlet, *c[:, 1:].T), b=lambda c: (c[:, 0] > length + pipes[1] - 1e-9) & within(outlet, *c[:, 1:].T))
    if foam:
        middle = nodes[mesh.tets].mean(axis=1)
        full = (middle[:, 0] > 0) & (middle[:, 0] < length) & (middle[:, 1] > foam)
        every, both = mesh.faces()
        inner = every[both == 2]
        p = nodes[inner]
        cloth = np.all(np.abs(p[:, :, 1] - foam) < 1e-9, axis=1) & np.all((p[:, :, 0] > -1e-9) & (p[:, :, 0] < length + 1e-9), axis=1)
        mesh = Mesh3D(nodes, mesh.tets.copy(), tagged_faces=dict(mesh.tagged_faces), regions=full.astype(int), region_names=["gas", "foam"], interior_faces={"cloth": inner[cloth]})
    return QuadraticMesh3D(mesh) if order == 2 else mesh
