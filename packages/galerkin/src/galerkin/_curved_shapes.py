# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shape functions of ten-node tetrahedra and six-node triangles, and what a mesh with curved edges (``CurvedMesh3D``) gives
at integration points."""
import numpy as np

from .quadratic_mesh3d import TET10_EDGES

# the degree of the rule of every face integral: exact for the area vector times two shape functions of a flat face
FACE_DEGREE = 6
# d(barycentric k) / d(xi, eta, zeta) of the reference tetrahedron: x = p0 + xi (p1 - p0) + ...
_REFERENCE = np.vstack((-np.ones(3), np.eye(3)))


def shape_derivatives(barycentric):
    """(Q, 10, 3) derivatives of the ten shape functions along the reference coordinates."""
    start, end = TET10_EDGES.T
    deriv = np.zeros((len(barycentric), 10, 4))
    deriv[:, np.arange(4), np.arange(4)] = 4 * barycentric - 1
    deriv[:, np.arange(4, 10), start] = 4 * barycentric[:, end]
    deriv[:, np.arange(4, 10), end] = 4 * barycentric[:, start]
    return deriv @ _REFERENCE


def face_shapes(barycentric):
    """(Q, 6) values and (Q, 6, 2) derivatives of the six-node triangle's shape functions."""
    lam = barycentric
    pairs = TET10_EDGES[:3]
    values = np.column_stack((lam * (2 * lam - 1), 4 * lam[:, pairs[:, 0]] * lam[:, pairs[:, 1]]))
    deriv = np.zeros((len(lam), 6, 3))
    deriv[:, np.arange(3), np.arange(3)] = 4 * lam - 1
    deriv[:, np.arange(3, 6), pairs[:, 0]] = 4 * lam[:, pairs[:, 1]]
    deriv[:, np.arange(3, 6), pairs[:, 1]] = 4 * lam[:, pairs[:, 0]]
    return values, deriv @ np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])


def gradients(mesh, selected, derivatives):
    """Gradients (t, Q, 10, 3) of the shape functions and the Jacobian determinant (t, Q) of the tetrahedra
    ``selected``, at the points of ``derivatives`` (``shape_derivatives``)."""
    jacobian = np.einsum("tni,qnj->tqij", mesh.nodes[mesh.tets[selected]], derivatives)
    return derivatives @ np.linalg.inv(jacobian), np.linalg.det(jacobian)


def face_points(mesh, faces, barycentric):
    """Points (F, Q, 3) of the six-node ``faces`` (F, 6), and their area vectors (F, Q, 3): twice the area per
    unit of a rule whose weights sum to 1 over the triangle, along the normal of the faces' winding."""
    values, deriv = face_shapes(barycentric)
    nodes = mesh.nodes[faces]
    tangent = np.einsum("fni,qnj->fqij", nodes, deriv)
    return np.einsum("qn,fni->fqi", values, nodes), np.cross(tangent[..., 0], tangent[..., 1]) / 2
