# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: the operators of linear elastic dynamics on either tetrahedron.

``SolidOperators`` holds the stiffness, the consistent mass, the nodal loads and the element stress of a solid on
a ``Mesh3D`` (linear tetrahedra) or a straight-sided ``QuadraticMesh3D`` (ten-node tetrahedra).
"""
import numpy as np

from . import _elasticity3d, _pencil3d
from ._quadratic_bulk3d import applied_load as _quadratic_load, bulk_stiffness, tet10_basis
from ._tetra_materials import region_property
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

#: the derivatives of the ten shape functions at the centroid. The displacement gradient is linear in a
#: straight-sided element, so its value there is its volume mean
_CENTROID = tet10_basis(np.full((1, 4), 0.25))[1][0]


class SolidOperators:
    """The (3N, 3N) ``stiffness`` and ``mass`` of the solid, and the loads and element fields of its space."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio, mass_density):
        self.mesh = mesh
        self.quadratic = isinstance(mesh, QuadraticMesh3D)
        linear = self.linear = mesh.linear_mesh if self.quadratic else mesh
        self.gradients, self.volumes = _elasticity3d.element_geometry(linear)
        self.young, self.poisson, self.shear, self.lame = _elasticity3d.elastic_moduli(
            linear, youngs_modulus, poisson_ratio)
        density = region_property(linear, mass_density, "mass_density", positive=True)
        if self.quadratic:
            self.stiffness = bulk_stiffness(mesh, self.gradients, self.volumes, self.shear, self.lame)
            self.mass = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, mass_density))
        else:
            self.stiffness = _elasticity3d.stiffness_matrix(mesh, self.gradients, self.volumes, self.shear, self.lame)
            self.mass = _elasticity3d.mass_matrix(mesh, density)

    def load(self, body_force_density, traction, *, complex_amplitude=False):
        """(N, 3) consistent nodal forces of a constant body force and constant face tractions."""
        assemble = _quadratic_load if self.quadratic else _elasticity3d.applied_load
        return assemble(self.mesh, self.volumes, body_force_density, traction, complex_amplitude=complex_amplitude)

    def stress(self, displacement):
        """(T, 3, 3) Cauchy stress of an (N, 3) real or complex displacement: the volume mean of each element."""
        if not self.quadratic:
            return _elasticity3d.strain_stress(self.mesh, displacement, self.gradients, self.shear, self.lame)[1]
        values = displacement[self.mesh.tets]
        gradient = np.einsum("tai,taj->tij", values - values[:, :1], _CENTROID @ self.gradients)
        return _elasticity3d.stress_from_gradient(gradient, self.shear, self.lame, None)[1]


def accepts(mesh, what):
    """Refuse a mesh that is neither of the two."""
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError(f"{what} takes a galerkin.Mesh3D or a QuadraticMesh3D")
