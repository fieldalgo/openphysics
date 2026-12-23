# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Undamped natural frequencies and mass-normalized modes of a supported 3D solid."""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _elasticity3d, _structural_eigen
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from ._structural_eigen import FrequencyRoundingWarning, LockingWarning
from .core.checks import positive_integer

__all__ = ["FrequencyRoundingWarning", "LockingWarning", "StructuralModes3DResult", "solve_structural_modes_3d"]


@dataclass(frozen=True, eq=False)
class StructuralModes3DResult(ResultSurface):
    """Ascending frequencies, nodal Cartesian modes (mode, node, xyz), the residual of each pair on the free components relative to
    the nodal forces |K| |v|, and ``relative_rounding_estimate``, how far rounding can move each frequency (relative, not of its
    square); it grows with the slenderness of the body."""

    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    relative_residual: np.ndarray
    relative_rounding_estimate: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)",
                              "relative_residual": "1", "relative_rounding_estimate": "1"})


def solve_structural_modes_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density,
                              prescribed_displacement, mode_count=1):
    """Solve K u = (2 pi f)^2 M u on the free DOFs of a tetrahedral Mesh3D in metres.

    E (Pa), Poisson ratio and density (kg/m^3) are scalars or region mappings.
    Use zero prescribed displacements to remove the six rigid motions of each
    component. Modes have unit generalized mass. Their sign and the basis of a
    repeated frequency have no physical significance. Very slender bodies: a ``FrequencyRoundingWarning`` above a
    rounding estimate of 1 %, a refusal above 10 %. That estimate does not contain the error of the mesh: linear tetrahedra are
    far too stiff in bending, and a ``LockingWarning`` tells when. For slender bodies use ``solve_prestressed_modes_3d`` without a load
    on a ``QuadraticMesh3D``.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("mode_count", mode_count)):
        refuse_text(name, value)
    count = positive_integer(mode_count, "mode_count")
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    density = region_property(mesh, mass_density, "mass_density", positive=True)
    _, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    if count > free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free.size})")
    stiffness = _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame)[free][:, free]
    mass = _elasticity3d.mass_matrix(mesh, density)[free][:, free]

    dilatation = (mesh.nodes - mesh.nodes.mean(axis=0)).ravel()[free]
    try:
        values, vectors, residual, estimate = _structural_eigen.judged_modes(
            (stiffness,), mass, count, lambda: _structural_eigen.lowest_modes(stiffness, mass, count), dilatation)
    except _structural_eigen.Inseparable as exc:
        raise ValueError(f"{exc}: {_structural_eigen.CAUSES}") from None
    _structural_eigen.warn_rounding(estimate)
    shapes = np.zeros((count, 3 * mesh.num_nodes))
    shapes[:, free] = vectors.T
    shapes = shapes.reshape(count, mesh.num_nodes, 3)
    _structural_eigen.warn_locking(mesh, shapes, youngs_modulus, poisson_ratio)
    return StructuralModes3DResult(np.sqrt(values) / (2 * np.pi), shapes, residual, estimate)
