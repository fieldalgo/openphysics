# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The one place where galerkin.stokes3d reads galerkin's P2 tetrahedron internals (read only).

- ``tet10_basis``: P2 shape values and barycentric derivatives (ten-node numbering of QuadraticMesh3D).
- ``viscous_matrix``: int 2 mu eps(phi_a e_i) : eps(phi_b e_j) in node-major 3 x 3 blocks, the quadratic
  elasticity stiffness with shear modulus mu and zero Lame lambda (degree-two exact rule).
- ``geometry``: barycentric gradients (T, 4, 3) and volumes (T,) of the linear tetrahedra.
"""
import numpy as np

from ._elasticity3d import element_geometry
from ._quadratic_bulk3d import bulk_stiffness, tet10_basis

__all__ = ["geometry", "tet10_basis", "viscous_matrix"]


def geometry(linear_mesh):
    return element_geometry(linear_mesh)


def viscous_matrix(mesh, gradients, volumes, viscosity):
    return bulk_stiffness(mesh, gradients, volumes, np.asarray(viscosity, dtype=float), np.zeros(len(volumes)))
