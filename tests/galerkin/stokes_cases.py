# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and exact solutions of the pre-registered Stokes cases S1-S4 (test support).

Cases and criteria were fixed before the solver's results (pre-registration of 2026-12-07 in the
project's private research notes; summarized in docs/packages/galerkin/stokes.md).

``box_mesh`` triangulates [0, lx] x [0, ly] with nx x ny cells whose diagonals alternate with
(i + j) % 2, so for even nx, ny no corner triangle has all three vertices on the boundary (the
Taylor–Hood refusal rule); its exterior edges are tagged 'left', 'right', 'bottom', 'top'.
"""
import numpy as np

from galerkin.mesh import Mesh


def box_mesh(lx, ly, nx, ny, *, layers=None):
    """Regions: 'fluid', or with ``layers=y0`` 'lower' (y < y0) and 'upper' (y > y0)."""
    xs, ys = np.linspace(0.0, lx, nx + 1), np.linspace(0.0, ly, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    n00 = (i * (ny + 1) + j).ravel()
    n10, n01, n11 = n00 + ny + 1, n00 + 1, n00 + ny + 2
    flip = ((i + j) % 2).ravel().astype(bool)
    t1 = np.where(flip[:, None], np.stack([n00, n10, n01], 1), np.stack([n00, n10, n11], 1))
    t2 = np.where(flip[:, None], np.stack([n10, n11, n01], 1), np.stack([n00, n11, n01], 1))
    triangles = np.concatenate([t1, t2])
    node = lambda a, b: a * (ny + 1) + b                                        # noqa: E731
    edges = {"bottom": np.array([[node(a, 0), node(a + 1, 0)] for a in range(nx)]),
             "top": np.array([[node(a, ny), node(a + 1, ny)] for a in range(nx)]),
             "left": np.array([[node(0, b), node(0, b + 1)] for b in range(ny)]),
             "right": np.array([[node(nx, b), node(nx, b + 1)] for b in range(ny)])}
    boundary = {k: np.unique(v) for k, v in edges.items()}
    if layers is None:
        regions, names = np.zeros(len(triangles), dtype=int), ["fluid"]
    else:
        centre = nodes[triangles].mean(axis=1)
        regions, names = (centre[:, 1] > layers).astype(int), ["lower", "upper"]
    return Mesh(nodes, triangles, boundary, edges, regions, names)


def p2_points(mesh, edges):
    """Coordinates of the P2 degrees of freedom: the nodes, then the midpoints of ``edges``."""
    return np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]])])


# S1: Poiseuille u = (G/(2 mu)) y (h - y), p = -G x + c -------------------------------------------

def poiseuille(G, mu, h):
    velocity = lambda x, y: np.stack([G / (2 * mu) * y * (h - y), 0 * x], axis=-1)      # noqa: E731
    pressure = lambda x, y: -G * x                                                     # noqa: E731
    return velocity, pressure


# S3: manufactured, mu = 1 --------------------------------------------------------------------

PI = np.pi


def s3_velocity(x, y):
    return np.stack([PI * np.sin(PI * x) ** 2 * np.sin(2 * PI * y),
                     -PI * np.sin(2 * PI * x) * np.sin(PI * y) ** 2], axis=-1)


def s3_velocity_gradient(x, y):
    """(..., 2, 2) with [c, d] = du_c/dx_d."""
    a = PI ** 2 * np.sin(2 * PI * x) * np.sin(2 * PI * y)
    b = 2 * PI ** 2 * np.sin(PI * x) ** 2 * np.cos(2 * PI * y)
    c = -2 * PI ** 2 * np.cos(2 * PI * x) * np.sin(PI * y) ** 2
    return np.stack([np.stack([a, b], -1), np.stack([c, -a], -1)], -2)


def s3_pressure(x, y):
    return np.cos(PI * x) * np.cos(PI * y)


def s3_force(mu=1.0):
    """f = -mu Laplacian(u) + grad p (div u = 0, so -div(2 mu eps(u)) = -mu Laplacian(u))."""
    def force(x, y):
        sx, cx, sy, cy = np.sin(PI * x), np.cos(PI * x), np.sin(PI * y), np.cos(PI * y)
        s2x, c2x, s2y, c2y = np.sin(2 * PI * x), np.cos(2 * PI * x), np.sin(2 * PI * y), np.cos(2 * PI * y)
        # u1 = pi sx^2 s2y: Lap = pi (2 pi^2 cos(2 pi x) s2y - 4 pi^2 sx^2 s2y)
        lap1 = PI * (2 * PI ** 2 * c2x * s2y - 4 * PI ** 2 * sx ** 2 * s2y)
        # u2 = -pi s2x sy^2: Lap = -pi (-4 pi^2 s2x sy^2 + 2 pi^2 s2x c2y)
        lap2 = -PI * (-4 * PI ** 2 * s2x * sy ** 2 + 2 * PI ** 2 * s2x * c2y)
        return np.stack([-mu * lap1 - PI * sx * cy, -mu * lap2 - PI * cx * sy], axis=-1)
    return force


# the interpolation errors computed before any solve (pre-registration), n = 8, 16, 32, 64
S3_INTERPOLATION = {"velocity_l2": (1.047e-2, 1.332e-3, 1.672e-4, 2.093e-5),
                    "velocity_h1": (6.273e-1, 1.595e-1, 4.005e-2, 1.002e-2),
                    "pressure_l2": (1.555e-2, 3.923e-3, 9.830e-4, 2.459e-4)}
S3_THRESHOLD = {"velocity_l2": 5.6e-4, "velocity_h1": 3.0e-2, "pressure_l2": 6.95e-2}
INF_SUP = (0.4443, 0.4410, 0.4387, 0.4370)
