# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Element integrals of 3D heat on curved ten-node tetrahedra (``CurvedMesh3D``): the counterparts of
``_thermal3d_p2``'s closed forms for straight edges, whose solve uses them."""
import numpy as np

from ._curved_bulk3d import _BARY, _WEIGHTS
from .curved_mesh3d import shape_derivatives

_CHUNK = 256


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
    return mesh._gradients(slice(None), shape_derivatives(np.full((1, 4), 0.25)))[0][:, 0]
