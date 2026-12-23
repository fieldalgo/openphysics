# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) Lagrange solve pieces for galerkin.electrostatics and galerkin.magnetostatics.

Internal module, consistent units: not part of galerkin's public API. The P2 space and the
straight-sided or curved triangle geometry are in galerkin._p2_geometry.

Degrees of freedom are the mesh nodes (0..N-1) followed by one per mesh edge
(N..N+E-1, the edge midpoints). Element tables are (T, 6): the three vertices,
then the edges (v0 v1), (v1 v2), (v2 v0). Basis functions in barycentric
coordinates: lambda_i (2 lambda_i - 1) at the vertices, 4 lambda_i lambda_j at the
edges. The element integrals use galerkin.core.quadrature's 6x6 Gauss Duffy
product rule, exact for the polynomial integrands here (grad.grad of degree 2,
times the linear 2 pi r of the axisymmetric measure; the load phi_i times 2 pi r,
degree 3), so stiffness and load are exact for piecewise-constant coefficients.
"""
import numpy as np

from .core.backend import is_live, namespace, scatter_add
from .core.quadrature import triangle_product_rule, triangle_symmetric_rule
from ._p2_geometry import (CURVE_TOLERANCE, LOCAL_EDGES, P2Space, affine_geometry, barycentric_gradients, basis,
                           basis_gradients, curve, curved_midpoints, edge_shape, element_nodes, iso_geometry, measure,
                           reference_gradients, space)

# The geometry lives in galerkin._p2_geometry (shared with the heat and elasticity P2 solves); these
# names keep this module's former spellings.
_measure = measure
_reference_gradients = reference_gradients
_CURVE_TOLERANCE = CURVE_TOLERANCE


def labels(space_, node_labels):
    """The connected component of every dof (an edge takes its endpoints')."""
    return np.concatenate([node_labels, node_labels[space_.edges[:, 0]]])


def extend(space_, nodes):
    """A conductor's dofs: its nodes and every edge whose two endpoints are among them."""
    member = np.zeros(space_.nodes, dtype=bool)
    member[nodes] = True
    inside = np.flatnonzero(member[space_.edges[:, 0]] & member[space_.edges[:, 1]])
    return np.concatenate([np.asarray(nodes, dtype=int), space_.nodes + inside])


def stiffness_of(mesh, space_, axisymmetric):
    return unit_stiffness(mesh, axisymmetric) if space_.geometry is None else \
        iso_unit_stiffness(space_.geometry, axisymmetric)


def load_of(mesh, space_, axisymmetric):
    return unit_load(mesh, axisymmetric) if space_.geometry is None else iso_unit_load(space_.geometry, axisymmetric)


def gradient_of(mesh, space_, values):
    return centroid_gradient(mesh, space_, values) if space_.geometry is None else \
        iso_centroid_gradient(space_.geometry, space_, values)


def centroid_basis_gradients(mesh, space_):
    """(T, 6, 2) gradients of the P2 basis at each triangle's centroid."""
    centre = np.full((1, 3), 1/3)
    return (basis_gradients(affine_geometry(mesh)[0], centre) if space_.geometry is None
            else iso_geometry(space_.geometry, centre)[1])[:, 0]


def integration_basis_gradients(mesh, space_, axisymmetric):
    """(T, Q) weights (times 2 pi r when axisymmetric) and (T, Q, 6, 2) P2 basis gradients at the points of a rule for
    the product of two gradients: exact on straight triangles (three points for degree 2, six with r), the stiffness's
    own rule on curved."""
    if space_.geometry is None:
        grad, area = affine_geometry(mesh)[:2]
        bary, weights = (triangle_symmetric_rule(4) if axisymmetric else
                         (np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]]), np.full(3, 1/3)))
        points = np.einsum("qa,tad->tqd", bary, np.asarray(mesh.nodes)[np.asarray(mesh.triangles)])
        return weights[None, :]*area[:, None]*_measure(points, axisymmetric), basis_gradients(grad, bary)
    bary, weights = triangle_product_rule()
    points, gradients, det = iso_geometry(space_.geometry, bary)
    return weights[None, :]*det/2*_measure(points, axisymmetric), gradients


def unit_stiffness(mesh, axisymmetric):
    """(T, 6, 6) int grad phi_i . grad phi_j (times 2 pi r when axisymmetric), per unit coefficient."""
    grad, area, bary, weights, points = affine_geometry(mesh)
    g = basis_gradients(grad, bary)
    w = weights[None, :]*area[:, None]*_measure(points, axisymmetric)
    return np.einsum("tq,tqid,tqjd->tij", w, g, g)


def unit_load(mesh, axisymmetric):
    """(T, 6) int phi_i (times 2 pi r when axisymmetric), per unit density."""
    _, area, bary, weights, points = affine_geometry(mesh)
    w = weights[None, :]*area[:, None]*_measure(points, axisymmetric)
    return np.einsum("tq,qi->ti", w, basis(bary))


def centroid_gradient(mesh, space_, values):
    """(T, 2) gradient of the P2 field ``values`` (size,) at each triangle's centroid, in its library."""
    grad = affine_geometry(mesh)[0]
    g = basis_gradients(grad, np.full((1, 3), 1/3))[:, 0]                       # (T, 6, 2)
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


def iso_unit_stiffness(X, axisymmetric):
    bary, weights = triangle_product_rule()
    points, grad, det = iso_geometry(X, bary)
    w = weights[None, :]*det/2*_measure(points, axisymmetric)                    # the reference area is 1/2
    return np.einsum("tq,tqid,tqjd->tij", w, grad, grad)


def iso_unit_load(X, axisymmetric):
    bary, weights = triangle_product_rule()
    points, _, det = iso_geometry(X, bary)
    w = weights[None, :]*det/2*_measure(points, axisymmetric)
    return np.einsum("tq,qi->ti", w, basis(bary))


def iso_centroid_gradient(X, space_, values):
    grad = iso_geometry(X, np.full((1, 3), 1/3))[1][:, 0]                                # (T, 6, 2)
    if is_live(values):
        xp = namespace(values)
        return xp.einsum("tid,ti->td", xp.asarray(grad), values[space_.cells])
    return np.einsum("tid,ti->td", grad, np.asarray(values)[space_.cells])
