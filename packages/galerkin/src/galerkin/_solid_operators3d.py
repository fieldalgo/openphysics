# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: the operators of linear elastic dynamics on either tetrahedron.

``SolidOperators`` holds the stiffness, the consistent mass, the nodal loads and the element stress of a solid on
a ``Mesh3D`` (linear tetrahedra) or a straight-sided ``QuadraticMesh3D`` (ten-node tetrahedra).
"""
import numpy as np

from . import _elasticity3d, _pencil3d
from ._quadratic_bulk3d import STIFFNESS_POINTS, applied_load as _quadratic_load, bulk_stiffness, tet10_basis
from ._tetra_materials import region_property
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

#: the derivatives of the ten shape functions at the centroid. The displacement gradient is linear in a
#: straight-sided element, so its value there is its volume mean
_CENTROID = tet10_basis(np.full((1, 4), 0.25))[1][0]
#: the derivatives at the four points of the stiffness's degree-two rule (equal weights), exact for the energy
_FOUR_POINTS = tet10_basis(STIFFNESS_POINTS)[1]
#: the share of a constant load that each local node takes: a tetrahedron, a face
QUADRATIC_BODY_SHARES = np.repeat([-1 / 20, 1 / 5], [4, 6])
QUADRATIC_FACE_SHARES = np.repeat([0.0, 1 / 3], [3, 3])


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

    def forces(self, displacement):
        """(N, 3) nodal forces of the element stresses at an (N, 3) real or complex displacement: what the stiffness gives, without the
        rounding of its assembly, which in a slender body is large beside the forces of bending."""
        values = displacement[self.mesh.tets]
        differences = values - values[:, :1]
        if self.quadratic:
            slope = np.einsum("tai,qak,tkj->tqij", differences, _FOUR_POINTS, self.gradients, optimize=True)
            shear, lame, share = self.shear[:, None, None, None], self.lame[:, None], self.volumes / len(_FOUR_POINTS)
        else:
            slope = np.einsum("tai,taj->tij", differences, self.gradients)
            shear, lame, share = self.shear[:, None, None], self.lame, self.volumes
        stress = shear * (slope + slope.swapaxes(-1, -2)) + (lame * np.trace(slope, axis1=-2, axis2=-1))[..., None, None] * np.eye(3)
        if self.quadratic:
            local = np.einsum("t,tqij,qak,tkj->tai", share, stress, _FOUR_POINTS, self.gradients, optimize=True)
        else:
            local = np.einsum("t,tij,taj->tai", share, stress, self.gradients)
        nodes, local = self.mesh.tets.ravel(), local.reshape(-1, 3)

        def summed(part):
            return np.stack([np.bincount(nodes, weights=part[:, c], minlength=len(displacement)) for c in range(3)], axis=1)
        return summed(local.real) + 1j * summed(local.imag) if np.iscomplexobj(local) else summed(local)

    def slopes(self, part, values):
        """Displacement gradients of the elements ``part`` from their vertex values less the first: on ten-node tetrahedra those of
        the straight element with the same vertices, for ``_elasticity3d.correction_sizes``."""
        return np.einsum("tai,taj->tij", values[:, 1:], self.gradients[part, 1:])

    def similar_elements(self):
        """``_elasticity3d.similar_elements`` of the mesh."""
        bodies = _elasticity3d.solid_components(self.linear)[1][self.linear.tets[:, 0]]
        return _elasticity3d.similar_elements(self.volumes, self.linear.regions, bodies)

    def energy_and_stress(self, displacement):
        """(J, (T, 3, 3) Pa): the strain energy of a real displacement on ten-node tetrahedra, from squares of the
        strain, and the volume mean of the stress."""
        values = displacement[self.mesh.tets]
        gradient = np.einsum("tai,qak,tkj->tqij", values - values[:, :1], _FOUR_POINTS, self.gradients, optimize=True)
        strain = (gradient + gradient.swapaxes(-1, -2)) / 2
        trace = np.trace(strain, axis1=-2, axis2=-1)
        deviator = strain - (trace / 3)[..., None, None] * np.eye(3)
        bulk = self.young / (3 * (1 - 2 * self.poisson))
        density = self.shear[:, None] * np.einsum("tqij,tqij->tq", deviator, deviator) + bulk[:, None] / 2 * trace ** 2
        mean = strain.mean(axis=1)
        trace = np.trace(mean, axis1=-2, axis2=-1)
        stress = (2 * self.shear[:, None, None] * mean + (self.lame * trace)[:, None, None] * np.eye(3))
        return float(self.volumes @ density.mean(axis=1)), stress


def accepts(mesh, what):
    """Refuse a mesh that is neither of the two."""
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError(f"{what} takes a galerkin.Mesh3D or a QuadraticMesh3D")
