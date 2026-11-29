# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2, 10-node) Lagrange tetrahedra for 3D heat on straight-sided meshes.

Internal module, consistent units: not part of galerkin's public API.

Degrees of freedom are the mesh nodes (0..N-1) followed by one per mesh edge (N..N+E-1, the edge
midpoints), the edges sorted by their endpoint pair, as galerkin's 2D quadratic space numbers
them. Element tables are (T, 10): the four vertices, then the edges (v0 v1), (v1 v2), (v2 v0),
(v0 v3), (v1 v3), (v2 v3). A face table is (F, 6): its three vertices, then (v0 v1), (v1 v2),
(v2 v0), keeping the face's winding. Basis functions in barycentric coordinates:
lambda_i (2 lambda_i - 1) at the vertices and 4 lambda_i lambda_j at the edges.

The mesh stays the P1 mesh: straight edges and flat faces. On a curved boundary the geometry is
the polygonal body, as for P1.

The stiffness integrand (a product of two linear gradients) has degree 2 and is integrated by the
symmetric four-point rule, exact for it; the load of a constant source is closed-form, so both are
exact for coefficients constant on each tetrahedron.
"""
from typing import NamedTuple

import numpy as np

from .core.tets import tet_gradients

LOCAL_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
_FACE_EDGES = LOCAL_EDGES[:3]
# the symmetric four-point rule on a tetrahedron, exact to degree 2 (weights 1/4 of the volume)
_A, _B = (5 + 3 * np.sqrt(5.0)) / 20, (5 - np.sqrt(5.0)) / 20
_QUAD_BARY = np.full((4, 4), _B) + (_A - _B) * np.eye(4)
#: the element load of a unit source over the volume: vertices, then edges
_LOAD_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])


class Tet10Space(NamedTuple):
    """The P2 degrees of freedom of a ``Mesh3D``: ``edges`` (E, 2) sorted node pairs in sorted
    order, ``cells`` (T, 10) dof table, ``nodes`` N and ``size`` N + E."""
    edges: np.ndarray
    cells: np.ndarray
    nodes: int
    size: int


def space(mesh) -> Tet10Space:
    tets = np.asarray(mesh.tets)
    n = len(mesh.nodes)
    local = np.sort(np.stack([tets[:, list(pair)] for pair in LOCAL_EDGES], axis=1), axis=2)   # (T, 6, 2)
    edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
    cells = np.concatenate([tets, n + inverse.reshape(-1, 6)], axis=1)
    return Tet10Space(edges, cells, n, n + len(edges))


def dof_points(mesh, space_) -> np.ndarray:
    """(size, 3) coordinates of every dof: the nodes, then the edge midpoints."""
    nodes = np.asarray(mesh.nodes)
    return np.concatenate([nodes, nodes[space_.edges].mean(axis=1)])


def lift_faces(space_, faces) -> np.ndarray:
    """(F, 6) dof table of the triangles ``faces`` (F, 3): the vertices, then the edge dofs of
    (v0 v1), (v1 v2), (v2 v0). Every pair must be an edge of the mesh."""
    faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    pairs = np.sort(np.stack([faces[:, list(pair)] for pair in _FACE_EDGES], axis=1), axis=2)     # (F, 3, 2)
    n = np.int64(space_.nodes)
    keys = space_.edges[:, 0].astype(np.int64) * n + space_.edges[:, 1]              # increasing: edges are sorted
    wanted = pairs[..., 0] * n + pairs[..., 1]
    found = np.searchsorted(keys, wanted)
    if np.any(found >= len(keys)) or np.any(keys[np.minimum(found, len(keys) - 1)] != wanted):
        raise ValueError("a face holds a pair of nodes that is not an edge of the mesh")
    return np.concatenate([faces, space_.nodes + found], axis=1)


def basis(bary) -> np.ndarray:
    """(Q, 10) values of the P2 basis at barycentric points (Q, 4)."""
    lam = np.asarray(bary, dtype=float)
    vertex = lam * (2 * lam - 1)
    edge = np.stack([4 * lam[:, i] * lam[:, j] for i, j in LOCAL_EDGES], axis=1)
    return np.concatenate([vertex, edge], axis=1)


def basis_gradients(grad, bary) -> np.ndarray:
    """(T, Q, 10, 3) gradients of the P2 basis at barycentric points (Q, 4), from the barycentric
    gradients ``grad`` (T, 4, 3)."""
    lam = np.asarray(bary, dtype=float)[None, :, :, None]                         # (1, Q, 4, 1)
    g = grad[:, None, :, :]                                                      # (T, 1, 4, 3)
    vertex = (4 * lam - 1) * g
    edge = [4 * (lam[:, :, j] * g[:, :, i] + lam[:, :, i] * g[:, :, j]) for i, j in LOCAL_EDGES]
    return np.concatenate([np.broadcast_to(vertex, (grad.shape[0], lam.shape[1], 4, 3)),
                           np.stack(edge, axis=2)], axis=2)


def unit_stiffness(mesh) -> np.ndarray:
    """(T, 10, 10) integral of grad phi_i . grad phi_j over each tetrahedron, per unit conductivity."""
    grad, volume = tet_gradients(mesh)
    g = basis_gradients(grad, _QUAD_BARY)
    return np.einsum("t,tqid,tqjd->tij", volume / 4, g, g)


def unit_load(mesh) -> np.ndarray:
    """(T, 10) integral of phi_i over each tetrahedron, per unit source density."""
    return mesh.volumes()[:, None] * _LOAD_WEIGHTS
