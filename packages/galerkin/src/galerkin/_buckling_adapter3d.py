# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The internal 3D elasticity functions linear buckling relies on, gathered in one place.

Private. galerkin.linear_buckling3d imports only this module, so a change to the signatures of
_elasticity3d, _quadratic_bulk3d or quadratic_mesh3d is fixed here alone.
"""
import numpy as np

from . import _elasticity3d
from ._quadratic_bulk3d import _stiffness as _quadratic_stiffness, tet10_basis
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

# Degree-three tetrahedron rule (Keast): the integrand grad N_a . sigma grad N_b of P2 is cubic.
GAUSS3 = np.vstack((np.full(4, 1/4), (1 + 2*np.eye(4))/6))
WEIGHTS3 = np.array([-4/5, 9/20, 9/20, 9/20, 9/20])


class Discretisation:
    """Element geometry, moduli, stiffness and shape-function gradients of a P1 or P2 mesh."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio):
        if isinstance(mesh, QuadraticMesh3D):
            self.order, linear = 2, mesh.linear_mesh
        elif isinstance(mesh, Mesh3D):
            self.order, linear = 1, mesh
        else:
            raise TypeError("linear buckling takes a galerkin.Mesh3D or a galerkin.QuadraticMesh3D")
        self.mesh = mesh
        self.gradients, self.volumes = _elasticity3d.element_geometry(linear)       # (T, 4, 3), (T,)
        _, _, self.shear, self.lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        self.tets = np.asarray(mesh.tets)
        self.num_nodes = mesh.num_nodes

    def stiffness(self):
        if self.order == 1:
            return _elasticity3d.stiffness_matrix(self.mesh, self.gradients, self.volumes, self.shear, self.lame)
        return _quadratic_stiffness(self.mesh, self.gradients, self.volumes, self.shear, self.lame)

    def shape_gradients(self):
        """(T, Q, A, 3) Cartesian shape-function gradients at the degree-3 points, and weights (Q,)."""
        if self.order == 1:
            grad = np.broadcast_to(self.gradients[:, None], (len(self.tets), len(WEIGHTS3), 4, 3))
        else:
            _, deriv = tet10_basis(GAUSS3)                                        # (Q, 10, 4)
            grad = np.einsum("qab,tbi->tqai", deriv, self.gradients)
        return grad, WEIGHTS3

    def constrained(self, prescribed):
        """Indices of the prescribed Cartesian components; refuses supports that leave rigid motions."""
        fixed = _elasticity3d.constrained_dofs(self.mesh, prescribed)
        return np.fromiter(fixed, dtype=int)
