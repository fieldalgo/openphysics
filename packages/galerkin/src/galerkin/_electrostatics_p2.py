# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) Lagrange space for galerkin.electrostatics on straight-sided triangles.

Internal module, consistent units: not part of galerkin's public API.

Degrees of freedom are the mesh nodes (0..N-1) followed by one per mesh edge
(N..N+E-1, the edge midpoints). Element tables are (T, 6): the three vertices,
then the edges (v0 v1), (v1 v2), (v2 v0). Basis functions in barycentric
coordinates: lambda_i (2 lambda_i - 1) at the vertices, 4 lambda_i lambda_j at the
edges. The element integrals use galerkin.core.quadrature's 6x6 Gauss Duffy
product rule, exact for the polynomial integrands here (grad.grad of degree 2,
times the linear 2 pi r of the axisymmetric measure; the load phi_i times 2 pi r,
degree 3), so stiffness and load are exact for piecewise-constant coefficients.
"""
from typing import NamedTuple

import numpy as np

from .core.backend import is_live, namespace, scatter_add
from .core.quadrature import triangle_product_rule

_LOCAL_EDGES = ((0, 1), (1, 2), (2, 0))


class P2Space(NamedTuple):
    """The P2 degrees of freedom of a mesh: ``edges`` (E, 2) sorted node pairs, ``cells``
    (T, 6) dof table, ``nodes`` N, ``size`` N + E, ``edge_dof`` {(i, j): dof}."""
    edges: np.ndarray
    cells: np.ndarray
    nodes: int
    size: int
    edge_dof: dict


def space(mesh):
    tri = np.asarray(mesh.triangles)
    n = len(mesh.nodes)
    local = np.sort(np.stack([tri[:, list(pair)] for pair in _LOCAL_EDGES], axis=1), axis=2)   # (T, 3, 2)
    edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
    cells = np.concatenate([tri, n + inverse.reshape(-1, 3)], axis=1)
    edge_dof = {(int(a), int(b)): n + k for k, (a, b) in enumerate(edges)}
    return P2Space(edges, cells, n, n + len(edges), edge_dof)


def labels(space_, node_labels):
    """The connected component of every dof (an edge takes its endpoints')."""
    return np.concatenate([node_labels, node_labels[space_.edges[:, 0]]])


def extend(space_, nodes):
    """A conductor's dofs: its nodes and every edge whose two endpoints are among them."""
    member = np.zeros(space_.nodes, dtype=bool)
    member[nodes] = True
    inside = np.flatnonzero(member[space_.edges[:, 0]] & member[space_.edges[:, 1]])
    return np.concatenate([np.asarray(nodes, dtype=int), space_.nodes + inside])


def _geometry(mesh):
    """Barycentric gradients (T, 3, 2), areas (T,), quadrature barycentrics (Q, 3), weights (Q,) and the
    physical quadrature points (T, Q, 2)."""
    p = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    inv = np.stack([np.stack([d2[:, 1], -d1[:, 1]], axis=1), np.stack([-d2[:, 0], d1[:, 0]], axis=1)],
                   axis=1)/det[:, None, None]                                  # rows: d(xi, eta)/dx, /dy
    grad_xi, grad_eta = inv[:, :, 0], inv[:, :, 1]
    grad = np.stack([-grad_xi - grad_eta, grad_xi, grad_eta], axis=1)            # (T, 3, 2)
    bary, weights = triangle_product_rule()
    points = np.einsum("qa,tad->tqd", bary, p)
    return grad, np.abs(det)/2, bary, weights, points


def _basis(bary):
    """(Q, 6) values of the P2 basis at barycentric points (Q, 3)."""
    lam = bary
    vertex = lam*(2*lam - 1)
    edge = np.stack([4*lam[:, i]*lam[:, j] for i, j in _LOCAL_EDGES], axis=1)
    return np.concatenate([vertex, edge], axis=1)


def _basis_gradients(grad, bary):
    """(T, Q, 6, 2) gradients of the P2 basis at barycentric points (Q, 3)."""
    lam = bary[None, :, :, None]                                                 # (1, Q, 3, 1)
    g = grad[:, None, :, :]                                                      # (T, 1, 3, 2)
    vertex = (4*lam - 1)*g
    edge = [4*(lam[:, :, j]*g[:, :, i] + lam[:, :, i]*g[:, :, j]) for i, j in _LOCAL_EDGES]
    return np.concatenate([np.broadcast_to(vertex, (grad.shape[0], bary.shape[0], 3, 2)),
                           np.stack(edge, axis=2)], axis=2)


def _measure(points, axisymmetric):
    return 2*np.pi*points[..., 0] if axisymmetric else np.ones(points.shape[:-1])


def unit_stiffness(mesh, axisymmetric):
    """(T, 6, 6) int grad phi_i . grad phi_j (times 2 pi r when axisymmetric), per unit coefficient."""
    grad, area, bary, weights, points = _geometry(mesh)
    g = _basis_gradients(grad, bary)
    w = weights[None, :]*area[:, None]*_measure(points, axisymmetric)
    return np.einsum("tq,tqid,tqjd->tij", w, g, g)


def unit_load(mesh, axisymmetric):
    """(T, 6) int phi_i (times 2 pi r when axisymmetric), per unit density."""
    _, area, bary, weights, points = _geometry(mesh)
    w = weights[None, :]*area[:, None]*_measure(points, axisymmetric)
    return np.einsum("tq,qi->ti", w, _basis(bary))


def centroid_gradient(mesh, space_, values):
    """(T, 2) gradient of the P2 field ``values`` (size,) at each triangle's centroid, in its library."""
    grad = _geometry(mesh)[0]
    g = _basis_gradients(grad, np.full((1, 3), 1/3))[:, 0]                       # (T, 6, 2)
    if is_live(values):
        xp = namespace(values)
        return xp.einsum("tid,ti->td", xp.asarray(g), values[space_.cells])
    return np.einsum("tid,ti->td", g, np.asarray(values)[space_.cells])


def lump(space_, values):
    """(N,) node values of a dof vector of charges: each edge dof's value split half to each endpoint,
    so the sum over any set of nodes and its edges is kept."""
    n = space_.nodes
    if is_live(values):
        xp = namespace(values)
        half = 0.5*values[n:]
        out = scatter_add(xp, n, space_.edges[:, 0], half, base=values[:n])
        return scatter_add(xp, n, space_.edges[:, 1], half, base=out)
    values = np.asarray(values)
    out = values[:n].copy()
    np.add.at(out, space_.edges[:, 0], 0.5*values[n:])
    np.add.at(out, space_.edges[:, 1], 0.5*values[n:])
    return out


def edge_shape(s):
    """(3, Q) quadratic shape functions on an edge at s in [0, 1]: start, end, midpoint."""
    return np.stack([(1 - s)*(1 - 2*s), s*(2*s - 1), 4*s*(1 - s)])

