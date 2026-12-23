# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Element integrals of 3D heat on curved ten-node tetrahedra (``CurvedMesh3D``): the counterparts of
``_thermal3d_p2``'s closed forms for straight edges, whose solve uses them."""
import numpy as np

from ._curved_bulk3d import BARY, WEIGHTS
from ._curved_shapes import gradients, shape_derivatives

_CHUNK = 256


def unit_stiffness(mesh):
    """(T, 10, 10) integral of grad phi_i . grad phi_j over each tetrahedron, per unit conductivity."""
    derivatives = shape_derivatives(BARY)
    out = np.empty((mesh.num_tets, 10, 10))
    for first in range(0, mesh.num_tets, _CHUNK):
        s = slice(first, first + _CHUNK)
        grad, det = gradients(mesh, s, derivatives)
        out[s] = np.einsum("tq,tqid,tqjd->tij", det * WEIGHTS / 6, grad, grad, optimize=True)
    return out


def element_stiffness(mesh, k):
    """(T, 10, 10) integral of (k grad phi_i) . grad phi_j over each tetrahedron; k (T,) or (T, 3, 3)."""
    if k.ndim == 1:
        return k[:, None, None] * unit_stiffness(mesh)
    derivatives = shape_derivatives(BARY)
    out = np.empty((mesh.num_tets, 10, 10))
    for first in range(0, mesh.num_tets, _CHUNK):
        s = slice(first, first + _CHUNK)
        grad, det = gradients(mesh, s, derivatives)
        out[s] = np.einsum("tq,tqid,tde,tqje->tij", det * WEIGHTS / 6, grad, k[s], grad, optimize=True)
    return out


def centroid_gradients(mesh):
    """(T, 10, 3) gradients of the shape functions at the centroid of the reference element."""
    return gradients(mesh, slice(None), shape_derivatives(np.full((1, 4), 0.25)))[0][:, 0]
