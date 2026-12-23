# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and cases for the galerkin.fsi3d tests (written before results).

- ``slab``: a 2D FSI1 mesh of fsi_cases extruded one layer by ``meshine.extrude`` and converted by
  ``galerkin.from_mesher`` (tags z0 and z1 on the front and back).
- ``plate_in_duct``: Richter's elastic plate in a duct, half domain (Th. Richter, CMAME 223-224 (2012) 28-42): duct
  (0, 1.5) x (0, 0.4) x (-0.4, 0), plate (0.4, 0.5) x (0, 0.2) x (-0.2, 0) clamped to the floor, symmetry on z = 0;
  structured hexahedra split into six tetrahedra (Kuhn), graded on each axis.
"""
from itertools import permutations

import numpy as np

import fsi_cases as fc
from galerkin import from_mesher
from galerkin.mesh3d import Mesh3D

DEPTH = 0.05
RHO, MU = 1000.0, 1.0                        # FSI1 fluid
FSI1_YOUNGS, FSI1_NU = fc.lame_to_youngs(0.5e6, 0.4), 0.4
RICHTER_RHO, RICHTER_MU = 1000.0, 1.0        # nu_f = 1e-3
RICHTER_YOUNGS, RICHTER_NU = fc.lame_to_youngs(5e5, 0.4), 0.4
RICHTER_POINT_A = (0.45, 0.15, -0.15)
RICHTER_REFERENCE = {"ux_A": 5.998e-5, "drag": 1.3325}   # the verification study's extrapolation (peak 0.2 m/s)


def slab(mesh2d, depth=DEPTH):
    """The 2D mesh extruded one layer of ``depth`` by meshine.extrude, as a galerkin Mesh3D."""
    from meshine import extrude
    from meshine.mesh import TriMesh
    footprint = TriMesh(np.asarray(mesh2d.nodes, dtype=float), np.asarray(mesh2d.triangles, dtype=np.int64),
                        np.asarray(mesh2d.regions, dtype=np.int64), list(mesh2d.region_names),
                        {k: np.asarray(v, dtype=np.int64) for k, v in mesh2d.boundary_edges.items()})
    return from_mesher(extrude(footprint, [0.0, depth]))


def slab_flow_conditions(mean_velocity):
    """FSI1's inflow, walls and cylinder in 3D, slip (u_z = 0) on the front and back."""
    profile = fc.inflow(mean_velocity)

    def inflow(points):
        u = np.asarray(profile(points[:, 0], points[:, 1]))[..., 0]
        return np.column_stack([u, np.zeros(len(points)), np.zeros(len(points))])
    return {"inflow": inflow, "wall": (0.0, 0.0, 0.0), "cylinder": (0.0, 0.0, 0.0),
            "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


SLAB_SOLID_SUPPORTS = {"cylinder": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


def kuhn_grid(xs, ys, zs):
    """(nodes, tets) of the tensor grid xs x ys x zs, every cell split into six tetrahedra (Kuhn)."""
    xs, ys, zs = (np.asarray(a, dtype=float) for a in (xs, ys, zs))
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k
    I, J, K = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    cells = nx * ny * nz
    tets = np.empty((6 * cells, 4), dtype=np.int64)
    for p, order in enumerate(permutations(range(3))):
        step = np.zeros((4, 3), dtype=int)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=int)[axis]
        for v, d in enumerate(step):
            tets[p * cells:(p + 1) * cells, v] = nid(I + d[0], J + d[1], K + d[2])
    return nodes, tets


def _orient(nodes, tets):
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    tets = tets.copy()
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    return tets


def _split_locked(nodes, tets, regions, fluid, locked):
    """Split every fluid tetrahedron whose four vertices are all ``locked`` (fully prescribed velocity) into four
    around its centroid: Taylor-Hood needs a vertex off that boundary. Faces are unchanged."""
    bad = np.flatnonzero((regions == fluid) & locked[tets].all(axis=1))
    if not len(bad):
        return nodes, tets, regions
    c = len(nodes) + np.arange(len(bad))
    t = tets[bad]
    new = np.concatenate([np.column_stack([t[:, 1], t[:, 2], t[:, 3], c]), np.column_stack([t[:, 0], t[:, 3], t[:, 2], c]),
                          np.column_stack([t[:, 0], t[:, 1], t[:, 3], c]), np.column_stack([t[:, 0], t[:, 2], t[:, 1], c])])
    keep = np.setdiff1d(np.arange(len(tets)), bad)
    nodes = np.vstack([nodes, nodes[t].mean(axis=1)])
    return nodes, np.concatenate([tets[keep], new]), np.concatenate([regions[keep], np.full(len(new), fluid)])


def tagged_box_mesh(xs, ys, zs, solid_box, plane_tags, full_tags):
    """A Mesh3D of the tensor grid with regions "fluid" and "solid" (cells inside ``solid_box`` ((x0, x1), (y0, y1),
    (z0, z1))) and every exterior face tagged by the plane it lies on: ``plane_tags`` {(axis, value): tag}.
    ``full_tags`` are the tags with a fully prescribed fluid velocity (with the interface, for the split)."""
    nodes, tets = kuhn_grid(xs, ys, zs)
    centre = nodes[tets].mean(axis=1)
    (x0, x1), (y0, y1), (z0, z1) = solid_box
    inside = ((centre[:, 0] > x0) & (centre[:, 0] < x1) & (centre[:, 1] > y0) & (centre[:, 1] < y1)
              & (centre[:, 2] > z0) & (centre[:, 2] < z1))
    regions = inside.astype(np.int64)                       # 0 fluid, 1 solid
    tets = _orient(nodes, tets)
    probe = Mesh3D(nodes, tets)
    faces = probe.outward_boundary_faces()
    tagged = {}
    for (axis, value), tag in plane_tags.items():
        on = np.all(np.abs(nodes[faces][:, :, axis] - value) <= 1e-12, axis=1)
        tagged.setdefault(tag, []).append(faces[on])
    tagged = {k: np.concatenate(v) for k, v in tagged.items()}
    locked = np.zeros(len(nodes), dtype=bool)
    for tag in full_tags:
        locked[tagged[tag].ravel()] = True
    shared = np.intersect1d(np.unique(tets[regions == 0]), np.unique(tets[regions == 1]))
    locked[shared] = True
    nodes, tets, regions = _split_locked(nodes, tets, regions, 0, locked)
    tets = _orient(nodes, tets)
    return Mesh3D(nodes, tets, regions=regions, region_names=["fluid", "solid"], tagged_faces=tagged)


def graded(lo, hi, fine_lo, fine_hi, fine, coarse):
    """Grid lines from lo to hi with spacing ``fine`` in [fine_lo, fine_hi] and ``coarse`` outside."""
    pieces = []
    if fine_lo > lo:
        pieces.append(np.linspace(lo, fine_lo, int(round((fine_lo - lo) / coarse)) + 1))
    pieces.append(np.linspace(fine_lo, fine_hi, int(round((fine_hi - fine_lo) / fine)) + 1))
    if hi > fine_hi:
        pieces.append(np.linspace(fine_hi, hi, int(round((hi - fine_hi) / coarse)) + 1))
    return np.unique(np.round(np.concatenate(pieces), 12))


def plate_in_duct(level):
    """Richter's half duct at level 1 (spacing 0.05 for x in [0.3, 0.7], y <= 0.3, z >= -0.3, 0.1 elsewhere) or a
    level halving it."""
    h = 0.05 / 2 ** (level - 1)
    H = 0.1 / 2 ** (level - 1)
    xs = graded(0.0, 1.5, 0.3, 0.7, h, H)
    ys = graded(0.0, 0.4, 0.0, 0.3, h, H)
    zs = graded(-0.4, 0.0, -0.3, 0.0, h, H)
    tags = {(0, 0.0): "inflow", (0, 1.5): "outflow", (1, 0.0): "wall", (1, 0.4): "wall", (2, -0.4): "wall",
            (2, 0.0): "symmetry"}
    return tagged_box_mesh(xs, ys, zs, ((0.4, 0.5), (0.0, 0.2), (-0.2, 0.0)), tags, ("inflow", "wall"))


def richter_flow_conditions(peak):
    """Bi-parabolic inflow peak y (0.4 - y) (0.4^2 - z^2) / (0.2^2 0.4^2) on the half z <= 0; walls no-slip;
    symmetry u_z = 0 on z = 0; the outflow traction free."""
    def inflow(points):
        y, z = points[:, 1], points[:, 2]
        u = peak * y * (0.4 - y) * (0.4 ** 2 - z ** 2) / (0.2 ** 2 * 0.4 ** 2)
        return np.column_stack([u, np.zeros(len(points)), np.zeros(len(points))])
    return {"inflow": inflow, "wall": (0.0, 0.0, 0.0), "symmetry": (None, None, 0.0)}


RICHTER_SOLID_SUPPORTS = {"wall": (0.0, 0.0, 0.0), "symmetry": (None, None, 0.0)}


def vertex_at(mesh, point):
    """The vertex of a (Quadratic)Mesh3D at ``point`` (within 1e-9 m)."""
    nodes = np.asarray(mesh.nodes)
    k = int(np.argmin(np.linalg.norm(nodes - np.asarray(point), axis=1)))
    if np.linalg.norm(nodes[k] - np.asarray(point)) > 1e-9:
        raise ValueError(f"no vertex at {point}")
    return k


def small_channel(nx=6, ny=3, nz=2):
    """A small duct (0, 0.6) x (0, 0.3) x (0, 0.1) with a solid block (0.2, 0.3) x (0, 0.1) x (0, 0.1) on its floor,
    for quick tests: tags inflow, outflow, wall (floor and ceiling), side (z = 0 and z = 0.1)."""
    xs = np.linspace(0.0, 0.6, nx + 1)
    ys = np.linspace(0.0, 0.3, ny + 1)
    zs = np.linspace(0.0, 0.1, nz + 1)
    tags = {(0, 0.0): "inflow", (0, 0.6): "outflow", (1, 0.0): "wall", (1, 0.3): "wall", (2, 0.0): "side",
            (2, 0.1): "side"}
    return tagged_box_mesh(xs, ys, zs, ((0.2, 0.3), (0.0, 0.1), (0.0, 0.1)), tags, ("inflow", "wall"))


def small_channel_conditions(mean=0.01):
    def inflow(points):
        y = points[:, 1]
        u = 6 * mean * y * (0.3 - y) / 0.3 ** 2
        return np.column_stack([u, np.zeros(len(points)), np.zeros(len(points))])
    return {"inflow": inflow, "wall": (0.0, 0.0, 0.0), "side": (None, None, 0.0)}
