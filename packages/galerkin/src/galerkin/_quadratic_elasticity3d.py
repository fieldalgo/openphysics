# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Static equilibrium of ten-node tetrahedra, straight-sided with optional interfaces, or curved."""
from . import _anisotropic3d
from ._elastic_interface3d import interface_geometry
from ._elasticity3d import (ElasticEquilibrium, before_factorization_option, direct_fallback_option, element_geometry,
                             preconditioner_option, refuse_mechanical_text)
from ._curved_bulk3d import CurvedBulk
from ._quadratic_bulk3d import QuadraticBulk, tet10_basis
from ._solid_section_field3d import SectionSpace


class QuadraticEquilibrium(ElasticEquilibrium):
    """Reuse the tie, spring and support equations with quadratic bulk and face integrals."""

    def __init__(self, mesh, *, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
                 prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None,
                 interface_normal_stiffness=None, interface_tangential_stiffness=None, preconditioner="diagonal",
                 direct_fallback=True, before_factorization=None):
        refuse_mechanical_text(youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction)
        self.preconditioner = preconditioner_option(preconditioner)
        self.mesh = mesh
        self.direct_fallback = direct_fallback_option(direct_fallback)
        self.before_factorization = before_factorization_option(before_factorization)
        self.bulk = QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                  elasticity_tensor=elasticity_tensor, body_force_density=body_force_density, traction=traction)
        self.tensor = self.bulk.tensor
        self.section_space = SectionSpace(mesh, self.bulk.gradients, self.bulk.shear, self.bulk.lame, tet10_basis,
                                          tensor=self.tensor)
        self.applied, self.stiffness = self.bulk.applied, self.bulk.stiffness
        geometry = interface_geometry(mesh, bonded_interfaces, interface_normal_stiffness,
                                      interface_tangential_stiffness, traction, lift_faces=mesh.lift_faces)
        self._prepare(mesh, prescribed_displacement, geometry, refine_unbonded=True)

    def _load(self, thermal_strain):
        if thermal_strain is None:
            return self.applied
        return self.applied + self.bulk.thermal_load(thermal_strain)

    def _bonded_fields(self, independent, thermal_strain):
        displacement = independent[self.dofs].reshape(-1, 3)
        if self.spring is None:
            strain, stress, internal = self.bulk.fields(displacement, thermal_strain)
            magnitudes = None
        else:
            strain, stress, internal, magnitudes = self.bulk.fields(displacement, thermal_strain, force_scale=True)
        return displacement, strain, stress, internal - self.applied, magnitudes

    def _add_internal_magnitudes(self, force_scale, magnitudes):
        # QuadraticBulk accumulates absolute local forces in bounded batches.
        force_scale += magnitudes


def _no_sections(_barycentric):
    raise ValueError("section resultants are not available on a CurvedMesh3D")


class CurvedEquilibrium(QuadraticEquilibrium):
    """The same equations on a ``CurvedMesh3D``. Its interfaces must share nodes: tied or elastic interfaces between
    separate faces, section resultants, and an anisotropic solid (elasticity_tensor) are refused."""

    def __init__(self, mesh, *, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
                 prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None,
                 interface_normal_stiffness=None, interface_tangential_stiffness=None, preconditioner="diagonal",
                 direct_fallback=True, before_factorization=None):
        if elasticity_tensor is not None:
            raise ValueError("elasticity_tensor applies to linear and straight-sided quadratic tetrahedra: a "
                             "CurvedMesh3D takes youngs_modulus and poisson_ratio")
        _anisotropic3d.require_one_material(youngs_modulus, poisson_ratio, elasticity_tensor)
        refuse_mechanical_text(youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction)
        if bonded_interfaces or interface_normal_stiffness or interface_tangential_stiffness:
            raise ValueError("a CurvedMesh3D takes no bonded_interfaces or interface stiffness")
        self.preconditioner = preconditioner_option(preconditioner)
        self.mesh = mesh
        self.direct_fallback = direct_fallback_option(direct_fallback)
        self.before_factorization = before_factorization_option(before_factorization)
        self.bulk = CurvedBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                               body_force_density=body_force_density, traction=traction)
        linear = mesh.linear_mesh
        self.section_space = SectionSpace(linear, element_geometry(linear)[0], self.bulk.shear, self.bulk.lame,
                                          _no_sections)
        self.applied, self.stiffness = self.bulk.applied, self.bulk.stiffness
        geometry = interface_geometry(mesh, None, None, None, traction, lift_faces=mesh.lift_faces)
        self._prepare(mesh, prescribed_displacement, geometry, refine_unbonded=True)
