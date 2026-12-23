# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Models of the 3D electrostatic actuation tests: boxes of six tetrahedra per cell, lengths in metres."""
from functools import cache

import numpy as np

from galerkin import Mesh3D, QuadraticMesh3D


def boxes(xs, ys, zs, solid, tags):
    """A tensor mesh of regions "solid" (where solid(x, y, z) of a cell's centre holds) and "gap"; tags {name: planes} of exterior
    faces, a plane being (axis, value)."""
    axes = [np.asarray(a, dtype=float) for a in (xs, ys, zs)]
    shape = [len(a) for a in axes]
    X = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
    i = np.arange(len(X)).reshape(shape)
    c = [i[a:shape[0] - 1 + a, b:shape[1] - 1 + b, d:shape[2] - 1 + d].ravel() for a in (0, 1) for b in (0, 1) for d in (0, 1)]
    tets = np.stack([np.stack([c[0], c[p], c[q], c[7]], 1) for p, q in ((4, 6), (6, 2), (2, 3), (3, 1), (1, 5), (5, 4))], 1)
    middle = X[np.stack(c, 1)].mean(axis=1)
    regions = np.repeat(np.where(solid(*middle.T), 0, 1), 6)
    plain = Mesh3D(X, tets.reshape(-1, 4))
    faces = plain.outward_boundary_faces()
    p = X[faces]
    small = 1e-9*min(np.min(np.diff(a)) for a in axes)
    tagged = {name: faces[np.any([np.all(np.abs(p[..., k] - v) < small, axis=1) for k, v in planes], axis=0)]
              for name, planes in tags.items()}
    named = {tuple(f) for tag in tagged.values() for f in tag.tolist()}
    rest = np.array([f for f in faces.tolist() if tuple(f) not in named], dtype=int).reshape(-1, 3)
    if len(rest):
        tagged["free"] = rest
    return QuadraticMesh3D(Mesh3D(X, plain.tets, regions=regions, region_names=("solid", "gap"), tagged_faces=tagged))


def column(H, g, width, n=(1, 1, 2, 2)):
    """An elastic column (height H, rollers on its sides, held at the top) over a gap g: exact in P2."""
    nx, ny, ng, ns = n
    zs = np.concatenate([np.linspace(-g, 0, ng + 1), np.linspace(0, H, ns + 1)[1:]])
    mesh = boxes(np.linspace(0, width, nx + 1), np.linspace(0, width, ny + 1), zs, lambda x, y, z: z > 0, {
        "x": [(0, 0), (0, width)], "y": [(1, 0), (1, width)], "top": [(2, H)], "ground": [(2, -g)]})
    return mesh, dict(ground="ground", sliding_boundary=("x", "y"),
                      prescribed_displacement={"x": (0, None, None), "y": (None, 0, None), "top": (0, 0, 0)})


def narrow_beam(level=1, stress=0.0, half=12.5, side=6.0, scale=1e-6):
    """A quarter of the clamped beam of Batra, Porfiri and Spinello, J. Sound Vib. 309 (2008) 600: length 25, width 0.25, thickness 0.5,
    1 above the ground (um), in a block 25 x 12 x 6; planes of symmetry at mid-span and mid-width. (mesh, keywords)"""
    def refine(points):
        for _ in range(level - 1):
            points = np.sort(np.concatenate([points, 0.5*(points[1:] + points[:-1])]))
        return np.asarray(points)*scale
    xs = refine(half*np.array([0, 0.03, 0.09, 0.19, 0.33, 0.49, 0.66, 0.83, 1.0]))
    ys = refine(np.array([0, 0.125, 0.24, 0.45, 0.85, 1.6, 3.0, side]))
    zs = refine(np.array([0, 0.4, 0.75, 1.0, 1.25, 1.5, 1.75, 2.2, 3.2, 6.0]))
    a, b, lo, hi, L, W, T = (scale*v for v in (0, 0.125, 1.0, 1.5, half, side, 6.0))
    mesh = boxes(xs, ys, zs, lambda x, y, z: (y < b) & (z > lo) & (z < hi),
                 {"clamp": [(0, 0)], "middle": [(0, L)], "centre": [(1, 0)], "far": [(1, W), (2, T)], "ground": [(2, 0)]})
    S = None if not stress else np.diag([stress, 0.0, 0.0])
    return mesh, dict(youngs_modulus=169e9, poisson_ratio=0.066, ground="ground", sliding_boundary=("middle", "centre"), initial_stress=S,
                      prescribed_displacement={"clamp": (0, 0, 0), "middle": (0, None, None), "centre": (None, 0, None)})


def slice_of_beam(n, m, length=40.0, thickness=1.0, gap=1.0):
    """Half a clamped beam one element deep, held in y: plane strain."""
    half, width = length/2, length/(2*n)
    zs = np.concatenate([np.linspace(-gap, 0, m + 1), np.linspace(0, thickness, m + 1)[1:]])
    mesh = boxes(np.linspace(0, half, n + 1), [0, width], zs, lambda x, y, z: z > 0,
                 {"clamp": [(0, 0)], "middle": [(0, half)], "side": [(1, 0), (1, width)], "ground": [(2, -gap)]})
    return mesh, dict(ground="ground", sliding_boundary=("middle", "side"),
                      prescribed_displacement={"clamp": (0, 0, 0), "middle": (0, None, None), "side": (None, 0, None)})


@cache
def plane_strain_beam():
    """The beam of slice_of_beam(length=20) in the 2D engine: (mesh, keywords, its voltage maximum), solved once."""
    from electrostatic_actuation_cases import clamped_beam

    from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d
    mesh, conditions = clamped_beam(1/20, 1/20, 60, 3, 3, scale=20.0)
    keywords = dict(youngs_modulus=1e11, poisson_ratio=0.3, arc_step=0.1, **conditions)
    return mesh, keywords, electrostatic_actuation_path_2d(mesh, maximum_travel=0.5, **keywords).pull_in_electric_potential


def stub(level=1, scale=1.0, sides=("middle", "centre")):
    """A quarter of a short clamped beam (20 x 2 x 1, 1 above the ground) with a fringe field."""
    def refine(points):
        points = np.asarray(points, dtype=float)
        return np.unique(np.concatenate([points] + [points[:-1] + (points[1:] - points[:-1])*k/level for k in range(1, level)]))*scale
    mesh = boxes(refine([0, 1.5, 4, 7, 10]), refine([0, 1, 2, 4]), refine([0, 1, 2, 4]), lambda x, y, z: (y < scale) & (z > scale) & (z < 2*scale),
                 {"clamp": [(0, 0)], "middle": [(0, 10*scale)], "centre": [(1, 0)], "far": [(1, 4*scale), (2, 4*scale)], "ground": [(2, 0)]})
    held = {"clamp": (0, 0, 0), "middle": (0, None, None), "centre": (None, 0, None)}
    return mesh, dict(youngs_modulus=1e11, poisson_ratio=0.3, ground="ground", sliding_boundary=sides, prescribed_displacement=held)


def plate_on_a_post(planes=()):
    """A plate (12 x 12 x 2, 1 above the ground) hanging from a thin post (2 x 2 x 6): it tilts. planes: which of "x" and "y" cut it."""
    half = np.array([0.0, 1, 6, 8])
    whole = np.concatenate([-half[:0:-1], half])
    tags, held = {"top": [(2, 9)], "ground": [(2, 0)]}, {"top": (0, 0, 0)}
    for k, name in enumerate("xy"):
        if name in planes:
            tags[name], held[name] = [(k, 0)], tuple(0 if j == k else None for j in range(3))
    mesh = boxes(half if "x" in planes else whole, half if "y" in planes else whole, [0, 1, 3, 9], lambda x, y, z: (
        (abs(x) < 6) & (abs(y) < 6) & (z > 1) & (z < 3)) | ((abs(x) < 1) & (abs(y) < 1) & (z > 3)), tags)
    return mesh, dict(youngs_modulus=1.6e11, poisson_ratio=0.22, ground="ground", sliding_boundary=tuple(planes), prescribed_displacement=held)


def mirrored(mesh, axis, plane):
    """The mesh and its mirror image across the plane, whose faces are no longer exterior."""
    linear = mesh.linear_mesh
    X, n = np.asarray(linear.nodes), linear.num_nodes
    on = np.abs(X[:, axis] - plane) < 1e-12*np.ptp(X)
    image = X.copy()
    image[:, axis] = 2*plane - X[:, axis]
    ids = np.where(on, np.arange(n), n + np.cumsum(~on) - 1)
    faces = {}
    for tag, f in linear.tagged_faces.items():
        f = f[~np.all(on[f], axis=1)]
        if len(f):
            faces[tag] = np.concatenate([f, ids[f][:, [0, 2, 1]]])
    whole = Mesh3D(np.concatenate([X, image[~on]]), np.concatenate([linear.tets, ids[linear.tets][:, [0, 2, 1, 3]]]),
                   regions=np.tile(linear.regions, 2), region_names=linear.region_names, tagged_faces=faces)
    return QuadraticMesh3D(whole)
