# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Recover physical Cauchy stress inside an original, undeformed tetrahedron."""
from dataclasses import dataclass

import numpy as np

from . import _anisotropic3d
from .core.checks import readonly_copy
from .quadratic_mesh3d import QuadraticMesh3D


@dataclass(frozen=True, eq=False)
class SectionMesh:
    nodes: np.ndarray
    tets: np.ndarray
    regions: np.ndarray | None
    region_names: tuple | None


def snapshot_geometry(mesh):
    """Private immutable copy of just the corner geometry and region labels for clipping."""
    linear = mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh
    return SectionMesh(readonly_copy(linear.nodes), readonly_copy(linear.tets),
                       None if linear.regions is None else readonly_copy(linear.regions),
                       None if linear.region_names is None else tuple(linear.region_names))


class SectionSpace:
    """Geometry and constitutive data shared across a static or thermal history."""

    def __init__(self, mesh, gradients, shear, lame, basis=None, *, tensor=None):
        self.mesh = snapshot_geometry(mesh)
        self.basis = basis
        self.tets = self.mesh.tets if basis is None else readonly_copy(mesh.tets)
        # The solver owns these arrays. No element matrices or factors are retained.
        self.gradients = gradients
        self.shear = shear
        self.lame = lame
        self.tensor = tensor


@dataclass(frozen=True, eq=False)
class SectionField:
    space: SectionSpace
    displacement: np.ndarray
    temperature_delta: np.ndarray | None
    expansion: np.ndarray | None
    swelling: tuple | None = None       # (nodal field, coefficient per tetrahedron) of a second free strain

    @property
    def mesh(self):
        return self.space.mesh

    def stress_at(self, element_ids, barycentric):
        """Return one world Cauchy tensor (Pa) at each (tetrahedron ID, barycentric point)."""
        space = self.space
        nodes = space.tets[element_ids]
        gradients = space.gradients[element_ids]
        shape = barycentric
        if space.basis is not None:
            shape, derivative = space.basis(barycentric)
            gradients = derivative @ gradients
        u = self.displacement[nodes]
        grad_u = np.einsum("nai,naj->nij", u - u[:, :1], gradients)
        elastic = (grad_u + grad_u.swapaxes(1, 2)) / 2
        if space.tensor is not None:
            return self._anisotropic_stress(element_ids, elastic, nodes, shape, barycentric)
        if self.temperature_delta is not None:
            if len(self.temperature_delta) == len(space.mesh.nodes):
                nodes, shape = nodes[:, :4], barycentric
            local = self.expansion[element_ids, None] * self.temperature_delta[nodes]
            theta = local[:, 0] + np.einsum("na,na->n", shape[:, 1:], local[:, 1:] - local[:, :1])
            elastic -= theta[:, None, None] * np.eye(3)
        elif self.expansion is not None:                    # the thermal strain itself, given per tetrahedron
            elastic -= self.expansion[element_ids, None, None] * np.eye(3)
        if self.swelling is not None:
            elastic -= self._nodal_strain(self.swelling, element_ids, barycentric)[:, None, None] * np.eye(3)
        return (2 * space.shear[element_ids, None, None] * elastic
                + (space.lame[element_ids] * np.trace(elastic, axis1=1, axis2=2))[:, None, None] * np.eye(3))

    def _anisotropic_stress(self, element_ids, strain, nodes, shape, barycentric):
        """The stress of an anisotropic solid; ``expansion`` is (T, 6), and without ``temperature_delta`` it is
        the thermal strain itself (one given per tetrahedron)."""
        elastic = _anisotropic3d.components(strain)
        if self.expansion is not None:
            theta = 1.0
            if self.temperature_delta is not None:
                if len(self.temperature_delta) == len(self.space.mesh.nodes):
                    nodes, shape = nodes[:, :4], barycentric
                local = self.temperature_delta[nodes]
                theta = local[:, 0] + np.einsum("na,na->n", shape[:, 1:], local[:, 1:] - local[:, :1])
                theta = theta[:, None]
            elastic = elastic - theta * self.expansion[element_ids]
        if self.swelling is not None:
            elastic = elastic - self._nodal_strain(self.swelling, element_ids, barycentric)
        return _anisotropic3d.stress_tensor(self.space.tensor[element_ids], elastic)

    def _nodal_strain(self, term, element_ids, barycentric):
        """Coefficient times the interpolated nodal field, (n,) or (n, 6); a vertex field on ten-node tetrahedra is
        linear in each of them."""
        field, coefficient = term
        space = self.space
        nodes, shape = space.tets[element_ids], barycentric
        if space.basis is not None and len(field) != len(space.mesh.nodes):
            shape, _ = space.basis(barycentric)
        else:
            nodes = nodes[:, :4]
        local = field[nodes]
        value = local[:, 0] + np.einsum("na,na->n", shape[:, 1:], local[:, 1:] - local[:, :1])
        scale = coefficient[element_ids]
        return value * scale if scale.ndim == 1 else value[:, None] * scale
