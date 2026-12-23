# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of a supported 3D solid that carries the stress of static loads.

    (K + K_sigma(sigma0)) phi = omega^2 M phi,    K_sigma = int grad(N)^T sigma0 grad(N) dV (per component),

on the free components of ``prescribed_displacement``. sigma0 is the linear static solution of the given
loads (tractions, a constant body force, a temperature change) under ``prestress_displacement``; it and
K_sigma are those of :mod:`galerkin.buckling3d`, so a load at which the lowest frequency vanishes is a
buckling load there. The modes vibrate about the undeformed geometry.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _elasticity3d, _pencil3d, _structural_eigen, buckling3d
from ._public import ResultSurface, refuse_text
from .core.checks import positive_integer
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .slender_solid3d import warn_slender_solids

__all__ = ["PrestressedModes3DResult", "solve_prestressed_modes_3d"]


@dataclass(frozen=True, eq=False)
class PrestressedModes3DResult(ResultSurface):
    """Ascending frequencies, nodal Cartesian modes (mode, node, xyz) with unit generalized mass, and the
    residual of each pair relative to the nodal forces |K| |v| + |K_sigma| |v|. ``relative_rounding_estimate`` is how far rounding can
    move each frequency (relative, not of its square), without the error of the static stress; it grows with the slenderness of
    the body and towards the buckling load.

    ``unstable_static_modes`` counts the modes in which the loaded solid has already buckled on the supports of the
    static solve, before the vibration's supports hold it. Above 0 the linear static stress is not a state that the
    solid can keep, and the frequencies belong to no real one.

    ``static_displacement`` (node, xyz) and ``static_stress`` (tetrahedron, 3, 3; the volume mean of each element on
    ten-node tetrahedra) are the static solution that gives the stress, both zero without a load."""

    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    relative_residual: np.ndarray
    relative_rounding_estimate: np.ndarray
    unstable_static_modes: int
    static_displacement: np.ndarray
    static_stress: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)",
                              "relative_residual": "1", "relative_rounding_estimate": "1", "static_displacement": "m", "static_stress": "Pa"})


def solve_prestressed_modes_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                               traction=None, body_force_density=None, temperature=None,
                               stress_free_temperature=None, linear_expansion_coefficient=None,
                               prestress_displacement=None, mode_count=1):
    """The lowest natural frequencies and modes of a supported solid under the stress of the given loads.

    ``mesh`` is a ``Mesh3D`` (linear tetrahedra; they lock in bending) or a straight-sided
    ``QuadraticMesh3D``, in metres. E (Pa), Poisson's ratio and the density (kg/m^3) are scalars or region
    mappings; tractions, a body force and temperatures are those of ``solve_elasticity_3d`` and
    ``solve_thermoelasticity_3d``. The static stress is solved with ``prestress_displacement`` (default:
    ``prescribed_displacement``), the vibration with the zero values of ``prescribed_displacement``. Without
    a load the frequencies are those of the unstressed solid. Refused: loads at or above the buckling load,
    where the stiffness is no longer positive definite and an undamped frequency does not exist; and bodies so slender, or loads so
    close to buckling, that rounding could move a frequency by more than 10 % (above 1 % a ``FrequencyRoundingWarning``).
    Loads that buckle the solid on ``prestress_displacement`` alone are not refused; the result counts the unstable modes.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("mode_count", mode_count)):
        refuse_text(name, value)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("prestressed modes take a galerkin.Mesh3D or a QuadraticMesh3D")
    count = positive_integer(mode_count, "mode_count")
    fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    if count > free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free.size})")
    warn_slender_solids(mesh, prescribed_displacement, four_node=False)   # four-node tetrahedra: LockingWarning
    mass = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, mass_density))[free][:, free]
    elastic_all = buckling3d.elastic_stiffness(mesh, youngs_modulus, poisson_ratio)
    elastic = elastic_all[free][:, free]
    static = _pencil3d.static_geometric_stiffness(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prestress_displacement=prescribed_displacement if prestress_displacement is None else prestress_displacement,
        traction=traction, body_force_density=body_force_density, temperature=temperature,
        stress_free_temperature=stress_free_temperature, linear_expansion_coefficient=linear_expansion_coefficient)
    if geometric is None:                   # a load can hold such a part by its stress, as a pendulum's weight does
        _elasticity3d.refuse_free_parts(mesh, fixed)
    geometric_all = None if static is None else static[0]
    geometric = None if static is None else geometric_all[free][:, free]
    tangent = elastic if geometric is None else elastic + geometric

    loaded = geometric is not None
    above = ("the solid under these loads has no positive definite stiffness: the loads are at or above the buckling load "
             "(solve_linear_buckling_3d gives it)")

    def first():
        scale, (k, m) = _pencil3d.scaled(elastic, (tangent, mass))
        unit = float(np.max(m.diagonal()))
        try:
            values, vectors = _pencil3d.lowest_modes(k, m / unit, count)
        except _pencil3d.Singular as exc:
            if loaded:
                raise ValueError(f"{above} ({exc})") from None
            raise
        return values / unit, scale[:, None] * vectors / np.sqrt(unit)

    dilatation = (mesh.nodes - mesh.nodes.mean(axis=0)).ravel()[free]
    try:
        values, vectors, residual, estimate = _structural_eigen.judged_modes(
            (elastic, geometric) if loaded else (elastic,), mass, count, first, dilatation)
    except _structural_eigen.Inseparable as exc:
        raise ValueError(f"{exc}: {_structural_eigen.CAUSES}" + (
            ", or a load so close to the buckling load that rounding decides the frequency" if loaded else "")) from None
    _structural_eigen.warn_rounding(estimate)
    shapes = np.zeros((count, 3 * mesh.num_nodes))
    shapes[:, free] = vectors.T
    shapes = shapes.reshape(count, mesh.num_nodes, 3)
    _structural_eigen.warn_locking(mesh, shapes, youngs_modulus, poisson_ratio)
    displacement, stress = ((np.zeros((mesh.num_nodes, 3)), np.zeros((len(mesh.tets), 3, 3))) if geometric is None
                            else static[1:])
    unstable = _pencil3d.unstable_static_modes(mesh, elastic_all, geometric_all, prestress_displacement, free)
    return PrestressedModes3DResult(np.sqrt(values) / (2 * np.pi), shapes, residual, estimate, unstable, displacement, stress)
