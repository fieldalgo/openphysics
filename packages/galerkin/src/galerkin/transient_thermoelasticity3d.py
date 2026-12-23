# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quasistatic 3D elastic response to a prescribed nodal temperature history."""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from . import _solid_elasticity3d
from .core.checks import real_array, sample_indices as _sample_indices
from .elasticity3d import Elasticity3DResult
from .slender_solid3d import warn_slender_solids

__all__ = ["ThermoelasticityHistory3DResult", "solve_thermoelasticity_history_3d"]


@dataclass(frozen=True)
class ThermoelasticityHistory3DResult(ResultSurface):
    """Selected times (s), their input row indices and corresponding elastic results."""

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s"})

    time: np.ndarray
    sample_indices: tuple[int, ...]
    steps: tuple[Elasticity3DResult, ...]


def solve_thermoelasticity_history_3d(
    mesh, *, time, temperature, sample_indices=None, stress_free_temperature,
    linear_expansion_coefficient, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
    prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None,
    interface_normal_stiffness=None, interface_tangential_stiffness=None,
):
    """Solve static elasticity at each selected time in a same-mesh temperature history.

    The time array (S,) holds finite, strictly increasing seconds. Temperature
    (S, N) holds finite nonnegative kelvin values in the given mesh's node order.
    A quadratic solid accepts either its original vertices or all quadratic nodes.
    By default all rows are solved, including the first. Explicit sample indices
    select exact stored rows in increasing order. Material and load arguments
    have the same meaning and SI units as in solve_thermoelasticity_3d (elasticity_tensor for an
    anisotropic solid included).
    Each snapshot reports net nodal interface forces on the original mesh
    for both perfect bonds and finite linear elastic interfaces.
    """
    for name, value in (
        ("time", time), ("temperature", temperature), ("stress_free_temperature", stress_free_temperature),
        ("linear_expansion_coefficient", linear_expansion_coefficient), ("youngs_modulus", youngs_modulus),
        ("poisson_ratio", poisson_ratio), ("elasticity_tensor", elasticity_tensor), ("prescribed_displacement", prescribed_displacement),
        ("body_force_density", body_force_density),
    ):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    times = real_array(time, "time")
    if times.ndim != 1 or not times.size or np.any(times[1:] <= times[:-1]):
        raise ValueError("time must be a nonempty one-dimensional strictly increasing array")
    nodal = _solid_elasticity3d.temperature_field(mesh, temperature, times.size)
    indices = _sample_indices(sample_indices, times.size)
    snapshots = _solid_elasticity3d.thermoelastic_snapshots(
        mesh, (nodal[index] for index in indices), stress_free_temperature=stress_free_temperature,
        linear_expansion_coefficient=linear_expansion_coefficient, youngs_modulus=youngs_modulus,
        poisson_ratio=poisson_ratio, elasticity_tensor=elasticity_tensor, prescribed_displacement=prescribed_displacement,
        body_force_density=body_force_density, traction=traction, bonded_interfaces=bonded_interfaces,
        interface_normal_stiffness=interface_normal_stiffness, interface_tangential_stiffness=interface_tangential_stiffness,
    )
    steps = tuple(Elasticity3DResult(**fields) for fields in snapshots)
    warn_slender_solids(mesh, prescribed_displacement)
    selected_times = times[list(indices)]
    selected_times.flags.writeable = False
    return ThermoelasticityHistory3DResult(selected_times, indices, steps)
