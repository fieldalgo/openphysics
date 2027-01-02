# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The inertia of a quadratic velocity field, integrated over the fluid: what a creeping-flow solve leaves out.

Package-private; ``galerkin.kernels`` hands ``flow_inertia`` to simcase, which judges a finished Stokes solve with it. The points are those
of the convection terms of the Navier-Stokes solves, so that the integrals are the ones those solves would meet.
"""
import numpy as np

from . import _electrostatics_p2 as _p2
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._p2_geometry import LOCAL_EDGES, space

#: tetrahedra per block: 64 points each, so the work arrays stay small
_CHUNK = 2048


def flow_inertia(mesh, velocity, weight=None, axisymmetric=False, edges=None):
    """``(power, size)`` at unit density: the integrals over the fluid of ``w u . (u . grad) u`` and ``w |(u . grad) u| |u|``.

    ``mesh``: a ``Mesh`` (per metre of depth, or over the full revolution when ``axisymmetric``) or a ``QuadraticMesh3D``; ``velocity``
    (N + E, d) at its P2 nodes, the vertices first. ``weight(cells, points)`` gives w, (t, Q), at the ``points`` (t, Q, d) of the
    cells with those indices; None is 1. ``edges`` (E, 2): on triangles, the edges of the solve whose midpoints ``velocity``
    holds, when the caller has them, so that the P2 numbering is read from them instead of being built again (the same
    numbering: checked, and built again when it is not)."""
    velocity = np.asarray(velocity, dtype=float)
    power = size = 0.0
    for cells, gradients, values, deriv, measure, points, dofs in (_triangles(mesh, axisymmetric, edges) if velocity.shape[1] == 2 else _tetrahedra(mesh)):
        t, d, (q, count, k) = len(cells), velocity.shape[1], deriv.shape
        local = velocity[dofs]                                                              # (t, A, d)
        u = np.matmul(values, local)                                                       # (t, Q, d)
        # the slopes along the barycentric coordinates, as one product for all points; then u . grad of each coordinate
        slope = np.matmul(deriv.transpose(0, 2, 1).reshape(q * k, count), local).reshape(t, q, k, d)
        toward = np.matmul(u, np.swapaxes(gradients, 1, 2))                                # (t, Q, k)
        along = np.einsum("tqk,tqkd->tqd", toward, slope)                                  # (u . grad) u
        if weight is not None:
            measure = measure * weight(cells, points())
        power += float(np.einsum("tq,tqd,tqd->", measure, along, u, optimize=["einsum_path", (1, 2), (0, 1)]))
        size += float(np.einsum("tq,tq->", measure, np.sqrt(np.einsum("tqd,tqd->tq", along, along) * np.einsum("tqd,tqd->tq", u, u))))
    return power, size


def _cells(mesh, edges):
    """The P2 dofs (T, 6) of the triangles, the vertices then ``n`` + the index of each local edge in ``edges``, when
    ``edges`` are the solve's (sorted, once each, as ``space`` makes them); else ``space(mesh).cells``."""
    tri = np.asarray(mesh.triangles)
    n = len(mesh.nodes)
    if edges is not None:
        edges = np.asarray(edges, dtype=np.int64)
        local = np.sort(np.stack([tri[:, list(pair)] for pair in LOCAL_EDGES], axis=1), axis=2).reshape(-1, 2)
        keys, wanted = edges[:, 0] * n + edges[:, 1], local[:, 0] * n + local[:, 1]
        at = np.searchsorted(keys, wanted)
        if (len(edges) and np.all(keys[1:] > keys[:-1]) and np.all(at < len(keys))
                and np.array_equal(keys[np.minimum(at, len(keys) - 1)], wanted)):
            return np.concatenate([tri, n + at.reshape(-1, 3)], axis=1)
    return space(mesh).cells


def _triangles(mesh, axisymmetric, edges=None):
    """One block: the cells, grad of the barycentric coordinates (T, 3, 2), values (Q, 6) and derivatives (Q, 6, 3) of the basis, the measure at the
    points, a function that gives the points, and the dofs."""
    grad, area, bary, weights, points = _p2.affine_geometry(mesh)
    measure = area[:, None] * weights[None, :]
    if axisymmetric:
        measure = measure * (2 * np.pi * points[..., 0])
    deriv = np.zeros((len(bary), 6, 3))
    for a in range(3):
        deriv[:, a, a] = 4 * bary[:, a] - 1
    for e, (i, j) in enumerate(LOCAL_EDGES):
        deriv[:, 3 + e, i], deriv[:, 3 + e, j] = 4 * bary[:, j], 4 * bary[:, i]
    yield np.arange(len(area)), grad, _p2.basis(bary), deriv, measure, lambda: points, _cells(mesh, edges)


def _tetrahedra(mesh):
    """As ``_triangles``, in blocks: (t, 4, 3), (Q, 10), (Q, 10, 4)."""
    bary, weights = common.duffy(4)
    values, deriv = adapter.tet10_basis(bary)
    gradients, volumes = adapter.geometry(mesh.linear_mesh)
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
    for start in range(0, len(tets), _CHUNK):
        cells = np.arange(start, min(start + _CHUNK, len(tets)))
        dofs = tets[cells]
        yield (cells, gradients[cells], values, deriv, 6 * volumes[cells][:, None] * weights[None, :],
               lambda dofs=dofs: np.matmul(bary, nodes[dofs[:, :4]]), dofs)
