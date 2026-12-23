# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, tensors and the rotated closed form of the tensor conductivity tests (registered 2026-12-23)."""
import numpy as np

from galerkin.anisotropic_material import principal_tensor
from galerkin.mesh3d import box_mesh


def rotation(z_degrees, x_degrees):
    """Rz(z) Rx(x): its columns are the material axes."""
    (a, b) = np.deg2rad([z_degrees, x_degrees])
    rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    rx = np.array([[1, 0, 0], [0, np.cos(b), -np.sin(b)], [0, np.sin(b), np.cos(b)]])
    return rz @ rx


AXES = rotation(30, 40)
PRINCIPAL = (4.0, 1.0, 0.25)
TENSOR = principal_tensor(principal_values=PRINCIPAL, orientation=AXES)


def harmonic(points):
    """T with div(TENSOR grad T) = 0, a product along the material axes: 4 (-1/4) + 1 (2) + 0.25 (-4) = 0."""
    x1, x2, x3 = (np.asarray(points) @ AXES).T
    return np.cos(x1 / 2) * np.cosh(np.sqrt(2) * x2) * np.cos(2 * x3)


def two_regions(n, size=1.0):
    """A cube of n^3 cells, region a below the middle and b above it."""
    mesh = box_mesh(size, size, size, n, n, n)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > size / 2).astype(int)
    mesh.region_names = ["a", "b"]
    return mesh


def outer(mesh, value):
    """{exterior node: value(points)}."""
    nodes = np.unique(mesh.boundary_faces())
    return dict(zip(nodes.tolist(), np.asarray(value(mesh.nodes[nodes]), dtype=float).tolist()))


def face(mesh, axis, at, value):
    return {int(i): value for i in np.flatnonzero(np.isclose(mesh.nodes[:, axis], at))}


def l2_error(mesh, values, exact):
    """The L2 norm of a P1 field minus ``exact(points)``, over that of ``exact``: a degree 3 rule."""
    weight = np.array([-0.8, 0.45, 0.45, 0.45, 0.45])
    bary = np.vstack([np.full(4, 0.25), np.full((4, 4), 1 / 6) + np.eye(4) / 3])
    corners, volumes = mesh.nodes[mesh.tets], mesh.volumes()
    error = norm = 0.0
    for w, b in zip(weight, bary):
        want = exact(np.einsum("n,tnd->td", b, corners))
        error += w * float(volumes @ (values[mesh.tets] @ b - want) ** 2)
        norm += w * float(volumes @ want ** 2)
    return np.sqrt(error / norm)
