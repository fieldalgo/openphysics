# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain isotropic linear elasticity on linear and quadratic tetrahedra in SI units."""
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

from . import _solid_elasticity3d
from ._public import ResultSurface, refuse_text
from .core.checks import real_array

__all__ = ["BondResultant3D", "Elasticity3DResult", "solve_elasticity_3d"]


@dataclass(frozen=True, eq=False)
class BondResultant3D(ResultSurface):
    """Force on the selected bond side and its right-handed moment about position."""

    area: float
    outward_normal: np.ndarray
    force: np.ndarray
    normal_force: float
    tangential_force: np.ndarray
    moment: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"area": "m^2", "outward_normal": "1", "force": "N",
                              "normal_force": "N", "tangential_force": "N", "moment": "N m"})


@dataclass(frozen=True, eq=False)
class Elasticity3DResult(ResultSurface):
    """Nodal displacement (N, 3) and total element strain and stress (T, 3, 3).

    Quadratic solids report element-volume means for strain and stress.
    Force arrays are (N, 3) in N. Applied force includes body and surface loads.
    Residual force is internal minus applied force. Reaction force is the
    external support force on prescribed components. For a perfect or finite
    interface, bond_force gives the net force exerted on each original node by
    its neighbors. It is zero off the coupled traces and None without interfaces.
    """

    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    bond_force: np.ndarray | None = None
    _bond_sides: dict | None = field(default=None, repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa",
                              "applied_force": "N", "reaction_force": "N", "residual_force": "N", "bond_force": "N"})

    def bond_resultant(self, face_tag, *, position, face_indices=None):
        """Measure a planar side of a perfect or elastic interface at its original coordinates.

        Give the world-space moment reference position (3,) in m. face_indices
        selects distinct zero-based rows of mesh.tagged_faces[face_tag], in any
        order. Omit it to integrate the whole tag. For finite stiffness the
        result integrates the P1 traction and its moment over the selected
        triangles. On a perfect bond, each node contributes the fraction of
        its tributary area on the selected triangles, with its original nodal
        moment arm. For varying perfect-bond traction this approximates the
        continuum patch integrals. Perfect-bond triangles touching a shared
        bond junction have ambiguous pairwise forces and cannot be selected.
        """
        if not isinstance(face_tag, str) or self._bond_sides is None or face_tag not in self._bond_sides:
            raise ValueError("face_tag must name a side of a solved mechanical bond")
        refuse_text("position", position)
        reference = real_array(position, "position")
        if reference.shape != (3,):
            raise ValueError("position must be a Cartesian vector of three coordinates in metres")
        with np.errstate(over="ignore", invalid="ignore"):
            values = self._bond_sides[face_tag].measure(self.bond_force, reference, face_indices)
        return BondResultant3D(**values)


def solve_elasticity_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
                        body_force_density=None, traction=None, bonded_interfaces=None,
                        interface_normal_stiffness=None, interface_tangential_stiffness=None):
    """Solve static 3D elasticity on a Mesh3D or a straight-sided QuadraticMesh3D in metres.

    Give E in Pa and Poisson ratio in (-1, 0.5), as scalars or mappings from
    region names. Prescribe displacement with {(node, component): metres},
    where the Cartesian components are indexed 0, 1, 2. Each disconnected
    component must have all six rigid modes constrained. Body force density
    is a constant Cartesian vector in N/m^3. Traction maps exterior face
    tags to constant Cartesian vectors in Pa. All quantities are SI numbers.
    For linear, reversible springs on matching split triangular surfaces,
    map each ordered tag pair to both a positive normal and a positive
    tangential stiffness in Pa/m. Their displacement difference sets the
    traction on each side, including constrained nodes. Other face pairs
    can share displacement exactly through bonded_interfaces.
    """
    system = _solid_elasticity3d.equilibrium(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prescribed_displacement=prescribed_displacement, body_force_density=body_force_density,
        traction=traction, bonded_interfaces=bonded_interfaces, interface_normal_stiffness=interface_normal_stiffness,
        interface_tangential_stiffness=interface_tangential_stiffness)
    return Elasticity3DResult(**system.fields())
