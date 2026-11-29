# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain isotropic thermoelasticity from prescribed Mesh3D temperatures."""
import numpy as np

from ._public import refuse_tagged_text, refuse_text
from .core.checks import real_array
from . import _elasticity3d
from .elasticity3d import Elasticity3DResult
from .mesh3d import Mesh3D

__all__ = ["solve_thermoelasticity_3d"]


def solve_thermoelasticity_3d(
    mesh, *, temperature, stress_free_temperature, linear_expansion_coefficient,
    youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density=None, traction=None,
    bonded_interfaces=None, interface_normal_stiffness=None, interface_tangential_stiffness=None,
):
    """Solve the 3D elastic problem with isotropic free expansion on P1 tetrahedra.

    Temperatures are nonnegative K in mesh node order, with a scalar reference.
    Expansion (1/K), Young's modulus (Pa) and Poisson's ratio can be scalars or
    tables keyed by material region name. The elastic solver takes component
    displacements in m, body-force densities in N/m³ and total tractions in Pa.
    Its result carries the total strain, physical stress and support reactions.
    bonded_interfaces is a sequence of exterior tag pairs with exactly matching
    triangles and separate node numbers. They share displacement and retain
    their original temperatures. Prescribe each tied displacement component on
    at most one copy. bond_force (N, 3) gives the net force in N on each copy.
    For a finite elastic interface, map the same ordered tag pairs to positive
    normal and tangential stiffnesses in Pa/m. Both copies can be prescribed
    independently. Each triangle uses its undeformed normal.
    """
    for name, value in (
        ("temperature", temperature), ("stress_free_temperature", stress_free_temperature),
        ("linear_expansion_coefficient", linear_expansion_coefficient),
        ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
        ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
    ):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_thermoelasticity_3d takes a galerkin.Mesh3D")

    nodal = real_array(temperature, "temperature")
    if nodal.shape != (mesh.num_nodes,):
        raise ValueError(f"temperature must have shape ({mesh.num_nodes},) in mesh node order")
    if np.any(nodal < 0):
        raise ValueError("temperature must be nonnegative in K")
    fields, = _elasticity3d.thermoelastic_snapshots(
        mesh, (nodal,), stress_free_temperature=stress_free_temperature,
        linear_expansion_coefficient=linear_expansion_coefficient,
        youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prescribed_displacement=prescribed_displacement, body_force_density=body_force_density,
        traction=traction, bonded_interfaces=bonded_interfaces, interface_normal_stiffness=interface_normal_stiffness,
        interface_tangential_stiffness=interface_tangential_stiffness,
    )
    return Elasticity3DResult(**fields)
