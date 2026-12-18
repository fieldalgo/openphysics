# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P1 tetrahedron element data shared by the 3D assembly modules and core kernels.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).
"""
import numpy as np

from ..mesh3d import Mesh3D


#: tetrahedra per chunk of ``tet_gradients``
_CHUNK = 1 << 16


def _edge_matrix(nodes, tets):
    p = nodes[tets]
    return np.stack([p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]], axis=1)


def edge_matrix(mesh: Mesh3D):
    """(T, 3, 3) with rows p1-p0, p2-p0, p3-p0 of each tetrahedron."""
    return _edge_matrix(mesh.nodes, mesh.tets)


def refuse_subnormal_volumes(volumes):
    """Raise ValueError when a positive volume (m^3) is below the smallest normal float.

    Below ``np.finfo(float).tiny`` (2.2250738585072014e-308) a volume keeps fewer significant digits
    than a normal float. The assembled operator and loads carry that rounding, and no residual or
    balance check sees it: every entry of one element is scaled by the same rounded volume. The
    volume, a cube of lengths, is the first quantity of a tetrahedron to lose precision as coordinates
    shrink: areas and gradients stay normal down to edges of about 1e-154 m. Volumes at or below zero
    are left to the caller's own check.
    """
    small = (volumes > 0) & (volumes < np.finfo(float).tiny)
    if np.any(small):
        raise ValueError(f"{int(np.count_nonzero(small))} of {len(volumes)} tetrahedron volumes are below the "
                         f"smallest normal floating-point number, {float(np.finfo(float).tiny)!r} m^3 (the "
                         f"smallest is {float(np.min(volumes[small])):.3g} m^3), and have lost precision; the "
                         "mesh is too small to solve in metres")


def tet_gradients(mesh: Mesh3D):
    """Barycentric gradients (T, 4, 3) and volumes (T,).

    With E the matrix whose rows are p1-p0, p2-p0, p3-p0, a point satisfies
    x - p0 = (lam1, lam2, lam3) E, so grad lam_{i+1} is column i of E^-1 and
    grad lam_0 = -(grad lam_1 + grad lam_2 + grad lam_3).
    """
    count = mesh.num_tets
    vol = np.empty(count)
    grads = np.empty((count, 4, 3))
    for start in range(0, count, _CHUNK):               # a chunk at a time: (C, 4, 3) temporaries only
        stop = min(start + _CHUNK, count)
        E = _edge_matrix(mesh.nodes, mesh.tets[start:stop])   # (C, 3, 3)
        vol[start:stop] = np.abs(np.linalg.det(E)) / 6.0
        grads[start:stop, 1:, :] = np.transpose(np.linalg.inv(E), (0, 2, 1))
        grads[start:stop, 0, :] = -grads[start:stop, 1:, :].sum(axis=1)
    return grads, vol
