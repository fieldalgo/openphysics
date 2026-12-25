# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the mesh of a vibrating solid in an unbounded fluid moves its response, to first order, on the same mesh.

Private numerical core of galerkin.vibroacoustics3d_exterior. The solved system is A u = f, A the solid's dynamic
stiffness and the fluid's force. A coarse mesh makes both too large, which shifts the resonances and, near one, changes
the answer by far more than its own share. With dA an estimate of that error, the response moves by du = A^-1 dA u:

- the solid: every tetrahedron's stiffness is too large by the share of its strain energy in the difference between
  its strain and the average of the strains about its nodes, of the same region;
- the fluid: its force, the force of an incident wave and the sound are computed again on the same surface with every
  triangle split in four, which takes the solid's motion as it is instead of its mean on every triangle.
"""
import numpy as np
import scipy.sparse as sp

from ._quadratic_bulk3d import STIFFNESS_POINTS, tet10_basis
from .acoustics3d_boundary import ClosedSurface3D

#: the largest share of a tetrahedron's stiffness taken as error
LARGEST_SHARE = 0.5
#: the four parts of a six-node triangle (0, 1, 2 and the middles of 01, 12, 20)
_PARTS = np.array([(0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)])


def _part_shares():
    """(4, 6): the mean of the six-node functions over each part, from the middles of its edges."""
    corner = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, .5, 0], [0, .5, .5], [.5, 0, .5]])
    out = np.empty((4, 6))
    for n, part in enumerate(_PARTS):
        a, b, c = 0.5 * (corner[part] + corner[np.roll(part, -1)]).T
        out[n] = np.mean([a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1), 4 * a * b, 4 * b * c, 4 * c * a], axis=1)
    return out


class MeshError:
    """dA of one solid and its wet surface; ``solid`` is the _Solid of galerkin.vibroacoustics3d_exterior."""

    def __init__(self, solid, split):
        self.solid = solid
        self.gradients, self.volumes = solid.gradients, solid.volumes
        count = len(solid.linear.tets)
        self.shear, self.lame = (np.broadcast_to(v, count) for v in (solid.shear, solid.lame))
        regions = np.zeros(count, dtype=np.int64) if solid.linear.regions is None else np.asarray(solid.linear.regions)
        keys = solid.linear.tets + solid.linear.num_nodes * regions[:, None].astype(np.int64)
        self.nodes = np.unique(keys, return_inverse=True)[1].reshape(-1, 4)            # a node once per region
        self.surface, self.normal = self._split(solid.wet_faces) if split else (solid.surface, solid.normal)

    def _split(self, faces):
        """The surface with its triangles split in four, and the (4T, dof) mean normal displacement of its triangles."""
        solid, size = self.solid, len(faces)
        if solid.quad is None:
            middles = np.unique(np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0, return_inverse=True)
            points = np.concatenate([solid.linear.nodes, solid.linear.nodes[middles[0]].mean(axis=1)])
            six = np.column_stack([faces, solid.linear.num_nodes + middles[1].reshape(-1, 3)])
            corner = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, .5, 0], [0, .5, .5], [.5, 0, .5]])
            carried, shares = faces, corner[_PARTS].mean(axis=1)
        else:
            six = carried = solid.quad.lift_faces(faces)
            points, shares = solid.quad.nodes, _part_shares()
        ids, triangles = np.unique(six[:, _PARTS].reshape(-1, 3), return_inverse=True)
        split = ClosedSurface3D(points[ids], triangles.reshape(-1, 3))
        per = carried.shape[1]
        rows = np.repeat(np.arange(4 * size), 3 * per)
        cols = (3 * np.repeat(carried, 4, axis=0)[:, :, None] + np.arange(3)).reshape(4 * size, -1).ravel()
        values = (np.tile(shares, (size, 1))[:, :, None] * split.geometry.normal[:, None, :]).ravel()
        return split, sp.csr_matrix((values, (rows, cols)), shape=(4 * size, 3 * solid.num_nodes))[:, solid.free]

    def stiffness_force(self, displacement):
        """dK u on the free unknowns, for the complex ``displacement`` of them."""
        solid = self.solid
        full = np.zeros(3 * solid.num_nodes, dtype=complex)
        full[solid.free] = displacement
        space = solid.linear if solid.quad is None else solid.quad
        values = full.reshape(-1, 3)[space.tets]
        identity = np.eye(3)
        if solid.quad is None:
            at_corners, inside = np.broadcast_to(np.eye(4), (4, 4, 4)), np.eye(4)[None]
        else:
            at_corners, inside = tet10_basis(np.eye(4))[1], tet10_basis(STIFFNESS_POINTS)[1]

        def strain(functions):
            slope = np.einsum("qna,tad->tqnd", functions, self.gradients, optimize=True)
            h = np.einsum("tqnd,tnj->tqjd", slope, values, optimize=True)
            return slope, 0.5 * (h + h.swapaxes(-1, -2))

        def stress(e, share=1.0):
            return share * (2.0 * self.shear[:, None, None, None] * e
                            + (self.lame[:, None] * np.trace(e, axis1=-2, axis2=-1))[:, :, None, None] * identity)

        def energy(e):
            joined = stress(e + e.sum(axis=1, keepdims=True))                           # the mass matrix of the corners
            return self.volumes / 20.0 * (np.einsum("tqij,tqij->t", joined.real, e.real) + np.einsum("tqij,tqij->t", joined.imag, e.imag))

        _, corner = strain(at_corners)
        size = self.nodes.max() + 1
        weight = np.bincount(self.nodes.ravel(), np.repeat(self.volumes, 4), minlength=size)
        total = np.zeros((size, 3, 3), dtype=complex)
        np.add.at(total, self.nodes, self.volumes[:, None, None, None] * corner)
        whole = energy(corner)
        share = np.divide(energy(corner - (total / weight[:, None, None])[self.nodes]), whole, out=np.zeros_like(whole),
                          where=whole > 0)
        slope, e = strain(inside)
        s = stress(e, np.minimum(share, LARGEST_SHARE)[:, None, None, None])
        force = np.einsum("tqnd,tqjd->tnj", slope, s, optimize=True) * (self.volumes / slope.shape[1])[:, None, None]
        out = np.zeros((solid.num_nodes, 3), dtype=complex)
        np.add.at(out, space.tets, force)
        return out.ravel()[solid.free]
