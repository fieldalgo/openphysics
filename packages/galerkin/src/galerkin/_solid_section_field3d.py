# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Recover physical Cauchy stress inside an original, undeformed tetrahedron."""
from dataclasses import dataclass

import numpy as np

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

    def __init__(self, mesh, gradients, shear, lame, basis=None):
        self.mesh = snapshot_geometry(mesh)
        self.basis = basis
        self.tets = self.mesh.tets if basis is None else readonly_copy(mesh.tets)
        # The solver owns these arrays. No element matrices or factors are retained.
        self.gradients = gradients
        self.shear = shear
        self.lame = lame


@dataclass(frozen=True, eq=False)
class SectionField:
    space: SectionSpace
    displacement: np.ndarray
    temperature_delta: np.ndarray | None
    expansion: np.ndarray | None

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
        if self.temperature_delta is not None:
            if len(self.temperature_delta) == len(space.mesh.nodes):
                nodes, shape = nodes[:, :4], barycentric
            local = self.expansion[element_ids, None] * self.temperature_delta[nodes]
            theta = local[:, 0] + np.einsum("na,na->n", shape[:, 1:], local[:, 1:] - local[:, :1])
            elastic -= theta[:, None, None] * np.eye(3)
        return (2 * space.shear[element_ids, None, None] * elastic
                + (space.lame[element_ids] * np.trace(elastic, axis1=1, axis2=2))[:, None, None] * np.eye(3))
