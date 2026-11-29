# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Select the displacement space for static and prescribed-temperature solids."""
import numpy as np

from . import _elasticity3d
from ._quadratic_elasticity3d import QuadraticEquilibrium
from ._tetra_materials import region_property
from .core.checks import finite_scalar, real_array
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D


def equilibrium(mesh, **options):
    if isinstance(mesh, QuadraticMesh3D):
        return QuadraticEquilibrium(mesh, **options)
    return _elasticity3d.ElasticEquilibrium(mesh, **options)


def temperature_field(mesh, temperature, time_count=None):
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("3D thermoelasticity requires a Mesh3D or QuadraticMesh3D")
    counts = (mesh.num_nodes,)
    if isinstance(mesh, QuadraticMesh3D):
        counts = (mesh.linear_mesh.num_nodes, mesh.num_nodes)
    prefix = () if time_count is None else (time_count,)
    shapes = [prefix + (count,) for count in counts]
    nodal = real_array(temperature, "temperature")
    if nodal.shape not in shapes:
        expected = " or ".join(map(str, shapes))
        raise ValueError(f"temperature must have shape {expected} in mesh node order")
    if np.any(nodal < 0):
        raise ValueError("temperature must be nonnegative in K")
    return nodal


def thermoelastic_snapshots(mesh, temperatures, *, stress_free_temperature, linear_expansion_coefficient, **options):
    if not isinstance(mesh, QuadraticMesh3D):
        yield from _elasticity3d.thermoelastic_snapshots(
            mesh, temperatures, stress_free_temperature=stress_free_temperature,
            linear_expansion_coefficient=linear_expansion_coefficient, **options)
        return
    reference = finite_scalar(stress_free_temperature, "stress_free_temperature")
    if reference < 0:
        raise ValueError("stress_free_temperature must be nonnegative in K")
    alpha = region_property(mesh.linear_mesh, linear_expansion_coefficient, "linear_expansion_coefficient",
                            positive=False)
    system = QuadraticEquilibrium(mesh, **options)
    for nodal in temperatures:
        yield system.fields(system.bulk.thermal_strain(nodal, reference, alpha))
