# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Element and face integrals of 3D heat on curved ten-node tetrahedra (``CurvedMesh3D``): the counterparts of
``_thermal3d_p2``'s closed forms for straight edges, whose solve uses them."""
import numpy as np

from ._curved_bulk3d import _BARY, _FACE_DEGREE, _WEIGHTS
from .core.quadrature import triangle_symmetric_rule
from .curved_mesh3d import face_shapes, shape_derivatives

_CHUNK = 256
_CENTROID = shape_derivatives(np.full((1, 4), 0.25))


def unit_stiffness(mesh):
    """(T, 10, 10) integral of grad phi_i . grad phi_j over each tetrahedron, per unit conductivity."""
    derivatives = shape_derivatives(_BARY)
    out = np.empty((mesh.num_tets, 10, 10))
    for first in range(0, mesh.num_tets, _CHUNK):
        s = slice(first, first + _CHUNK)
        grad, det = mesh._gradients(s, derivatives)
        out[s] = np.einsum("tq,tqid,tqjd->tij", det * _WEIGHTS / 6, grad, grad, optimize=True)
    return out


def centroid_gradients(mesh):
    """(T, 10, 3) gradients of the shape functions at the centroid of the reference element."""
    return mesh._gradients(slice(None), _CENTROID)[0][:, 0]


def _face_measure(mesh, faces):
    bary, weights = triangle_symmetric_rule(_FACE_DEGREE)
    return face_shapes(bary)[0], weights * np.linalg.norm(mesh._face_points(faces, bary)[1], axis=2)


def face_loads(mesh, faces):
    """(F, 6) integrals of the six shape functions over each curved face (m^2); a row sums to the face's area."""
    shape, measure = _face_measure(mesh, faces)
    return measure @ shape


def face_masses(mesh, faces):
    """(F, 6, 6) integrals of the products of two shape functions over each curved face (m^2)."""
    shape, measure = _face_measure(mesh, faces)
    return np.einsum("fq,qi,qj->fij", measure, shape, shape)
