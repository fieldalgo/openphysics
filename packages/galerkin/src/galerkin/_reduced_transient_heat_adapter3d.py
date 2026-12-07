# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The one place where galerkin.reduced_transient_heat3d touches the internal 3D heat assembly.

The steady affine pieces come from galerkin.reduced_heat3d's adapter (region stiffnesses, convection face
masses and loads, the fixed load, the lift from the first prescribed temperature). This adds the consistent
P1 capacity matrix, int rho c phi_m phi_n dV, with region heat capacities.
"""
import scipy.sparse as sp

from ._reduced_heat_adapter3d import AffineHeat3D
from ._tetra_materials import region_property
from .assembly3d import assemble_mass_3d

__all__ = ["AffineHeat3D", "capacity_matrix"]


def capacity_matrix(mesh, volumetric_heat_capacity):
    """Consistent capacity matrix (all nodes) of a scalar or {region: J/(m^3 K)} heat capacity > 0."""
    capacity = region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=True)
    return sp.csr_matrix(assemble_mass_3d(mesh, capacity))
