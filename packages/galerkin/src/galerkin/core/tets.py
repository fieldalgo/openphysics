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


def cofactor_determinant(E):
    """``det E`` of stacked 3x3 matrices E (C, 3, 3) in closed form, a . (b x c) of its rows."""
    return np.einsum("ti,ti->t", E[:, 0], np.cross(E[:, 1], E[:, 2]))


def cofactor_inverse(E):
    """``((E^-1)^T, det E)`` of stacked 3x3 matrices E (C, 3, 3), in closed form.

    With rows a, b, c of E, det E = a . (b x c) and the rows of (E^-1)^T are (b x c, c x a, a x b) / det E
    (the cofactor matrix over the determinant). Elementwise arithmetic only: unlike ``np.linalg.inv`` and
    ``np.linalg.det`` on stacked matrices, it releases the interpreter lock, so chunks run in parallel on
    worker threads, and it is faster on one thread. It agrees with LAPACK's inverse to rounding
    (relative 6.1e-12 at most on a jittered 80^3 box). A singular E raises LinAlgError, as
    ``np.linalg.inv`` did.
    """
    a, b, c = E[:, 0], E[:, 1], E[:, 2]
    bc, ca, ab = np.cross(b, c), np.cross(c, a), np.cross(a, b)
    det = np.einsum("ti,ti->t", a, bc)
    if np.any(det == 0.0):
        raise np.linalg.LinAlgError("Singular matrix")    # as np.linalg.inv raised for a degenerate tetrahedron
    with np.errstate(divide="ignore", invalid="ignore"):
        inverse_t = np.stack([bc, ca, ab], axis=1) / det[:, None, None]
    return inverse_t, det


def tet_gradients(mesh: Mesh3D):
    """Barycentric gradients (T, 4, 3) and volumes (T,).

    With E the matrix whose rows are p1-p0, p2-p0, p3-p0, a point satisfies
    x - p0 = (lam1, lam2, lam3) E, so grad lam_{i+1} is column i of E^-1 and
    grad lam_0 = -(grad lam_1 + grad lam_2 + grad lam_3). E^-1 and det E are the
    closed forms of ``cofactor_inverse``; chunks run on worker threads when
    OPENPHYSICS_GALERKIN_THREADS asks for them (galerkin.core.threads), each written to
    its own rows, so the result is the same for any thread count.
    """
    from . import threads as _parallel
    count = mesh.num_tets
    vol = np.empty(count)
    grads = np.empty((count, 4, 3))

    def chunk(start):                                   # a chunk at a time: (C, 4, 3) temporaries only
        stop = min(start + _CHUNK, count)
        inverse_t, det = cofactor_inverse(_edge_matrix(mesh.nodes, mesh.tets[start:stop]))
        vol[start:stop] = np.abs(det) / 6.0
        grads[start:stop, 1:, :] = inverse_t
        grads[start:stop, 0, :] = -grads[start:stop, 1:, :].sum(axis=1)
    for _ in _parallel.ordered_stream(chunk, range(0, count, _CHUNK)):
        pass
    return grads, vol
