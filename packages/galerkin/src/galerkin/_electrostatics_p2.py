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
    (T, 6) dof table, ``nodes`` N, ``size`` N + E, ``edge_dof`` {(i, j): dof}; with curved
    edges, ``moved`` {dof: point} and ``geometry`` (T, 6, 2) the isoparametric element nodes
    (None for straight-sided triangles)."""
    edges: np.ndarray
    cells: np.ndarray
    nodes: int
    size: int
    edge_dof: dict
    moved: dict = None
    geometry: np.ndarray = None

    def curved(self, moved, geometry):
        """This space with its curved-edge midpoints and isoparametric element nodes set."""
        return self._replace(moved=moved, geometry=geometry)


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


basis = _basis          # the P2 basis values, for callers outside this module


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


def curve(space_, mesh, curved_edges):
    """The space with ``curved_edges`` applied (unchanged for None)."""
    if curved_edges is None:
        return space_
    if isinstance(curved_edges, str):
        if curved_edges != "from-mesh":
            raise ValueError('curved_edges must be a mapping of tags to circles or "from-mesh"')
        curved_edges = getattr(mesh, "boundary_curves", None)
        if not curved_edges:
            raise ValueError('curved_edges="from-mesh" needs a mesh with boundary_curves (a meshine mesh '
                             "with Circle boundaries, through galerkin.from_mesher)")
    moved = curved_midpoints(mesh, space_, curved_edges)
    return space_.curved(moved, element_nodes(mesh, space_, moved))


def stiffness_of(mesh, space_, axisymmetric):
    return unit_stiffness(mesh, axisymmetric) if space_.geometry is None else \
        iso_unit_stiffness(space_.geometry, axisymmetric)


def load_of(mesh, space_, axisymmetric):
    return unit_load(mesh, axisymmetric) if space_.geometry is None else iso_unit_load(space_.geometry, axisymmetric)


def gradient_of(mesh, space_, values):
    return centroid_gradient(mesh, space_, values) if space_.geometry is None else \
        iso_centroid_gradient(space_.geometry, space_, values)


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



# -- curved (isoparametric) edges ----------------------------------------------------------

_CURVE_TOLERANCE = 1e-8


def curved_midpoints(mesh, space_, curved_edges):
    """{dof: (2,) point}: the midpoint node of every edge of the tagged circular arcs, moved onto
    its circle at the angle bisecting the edge's endpoints.

    ``curved_edges`` maps tags of mesh.boundary_edges to ``(center, radius)`` in metres: the
    circle (in (x, y), or (r, z) when axisymmetric) on which the tagged edges' nodes lie, to
    1e-8 of the radius. An edge must subtend less than a half turn."""
    from collections.abc import Mapping
    if not isinstance(curved_edges, Mapping) or not curved_edges:
        raise ValueError("curved_edges must map tags of mesh.boundary_edges to (center, radius) circles")
    nodes = np.asarray(mesh.nodes)
    moved = {}
    for tag, spec in curved_edges.items():
        if not isinstance(tag, str) or tag not in mesh.boundary_edges:
            raise ValueError(f"curved_edges tag {tag!r} is not a tag of mesh.boundary_edges")
        try:
            center, radius = spec
            center = np.asarray(center, dtype=float).reshape(2)
            radius = float(radius)
        except (TypeError, ValueError):
            raise ValueError(f"curved_edges[{tag!r}] must be (center (2,), radius) in metres") from None
        if not np.all(np.isfinite(center)) or not np.isfinite(radius) or not radius > 0:
            raise ValueError(f"curved_edges[{tag!r}] needs a finite center and a radius > 0")
        edges = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        offset = nodes[np.unique(edges)] - center
        if np.max(np.abs(np.hypot(offset[:, 0], offset[:, 1]) - radius)) > _CURVE_TOLERANCE*radius:
            raise ValueError(f"the nodes of curved_edges[{tag!r}] must lie on its circle")
        for a, b in edges:
            dof = space_.edge_dof.get((int(a), int(b)))
            if dof is None:
                raise ValueError(f"curved_edges[{tag!r}] lists a pair of nodes that is not a mesh edge")
            u, v = (nodes[a] - center)/radius, (nodes[b] - center)/radius
            bisector = u + v                    # towards the minor arc that the edge spans
            if u @ v <= -1 + 1e-9:
                raise ValueError(f"an edge of curved_edges[{tag!r}] subtends a half turn or more")
            point = center + radius*bisector/np.hypot(*bisector)
            if dof in moved and np.max(np.abs(moved[dof] - point)) > _CURVE_TOLERANCE*radius:
                raise ValueError("an edge is listed on two different circles")
            moved[dof] = point
    return moved


def element_nodes(mesh, space_, moved):
    """(T, 6, 2) geometric nodes of every triangle: vertices, then edge midpoints (moved ones curved)."""
    nodes = np.asarray(mesh.nodes)
    points = np.concatenate([nodes, nodes[space_.edges].mean(axis=1)])
    for dof, point in moved.items():
        points[dof] = point
    return points[space_.cells]


def _reference_gradients(bary):
    """(Q, 6, 2) gradients of the P2 basis with respect to the reference coordinates (xi, eta)."""
    dlam = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])                    # d lambda_k / d(xi, eta)
    vertex = (4*bary - 1)[:, :, None]*dlam[None]
    edge = np.stack([4*(bary[:, j, None]*dlam[i] + bary[:, i, None]*dlam[j]) for i, j in _LOCAL_EDGES], axis=1)
    return np.concatenate([vertex, edge], axis=1)


def _iso(X, bary):
    """Physical points (T, Q, 2), basis gradients (T, Q, 6, 2) and |det J| (T, Q) of the quadratic map."""
    ref = _reference_gradients(bary)
    J = np.einsum("tka,qkb->tqab", X, ref)                                       # d x_a / d xi_b
    det = J[..., 0, 0]*J[..., 1, 1] - J[..., 0, 1]*J[..., 1, 0]
    sign = np.sign(det[:, :1])
    if np.any(det*sign <= 0):
        raise ValueError("a curved edge folds its triangle (refine the mesh along the curve)")
    inv = np.stack([np.stack([J[..., 1, 1], -J[..., 0, 1]], axis=-1),
                    np.stack([-J[..., 1, 0], J[..., 0, 0]], axis=-1)], axis=-2)/det[..., None, None]
    grad = np.einsum("qkb,tqba->tqka", ref, inv)
    points = np.einsum("qk,tka->tqa", _basis(bary), X)
    return points, grad, np.abs(det)


def iso_unit_stiffness(X, axisymmetric):
    bary, weights = triangle_product_rule()
    points, grad, det = _iso(X, bary)
    w = weights[None, :]*det/2*_measure(points, axisymmetric)                    # the reference area is 1/2
    return np.einsum("tq,tqid,tqjd->tij", w, grad, grad)


def iso_unit_load(X, axisymmetric):
    bary, weights = triangle_product_rule()
    points, _, det = _iso(X, bary)
    w = weights[None, :]*det/2*_measure(points, axisymmetric)
    return np.einsum("tq,qi->ti", w, _basis(bary))


def iso_centroid_gradient(X, space_, values):
    grad = _iso(X, np.full((1, 3), 1/3))[1][:, 0]                                # (T, 6, 2)
    if is_live(values):
        xp = namespace(values)
        return xp.einsum("tid,ti->td", xp.asarray(grad), values[space_.cells])
    return np.einsum("tid,ti->td", grad, np.asarray(values)[space_.cells])
