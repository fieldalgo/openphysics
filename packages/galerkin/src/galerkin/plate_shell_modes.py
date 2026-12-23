# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Undamped natural frequencies of supported plates, laminated plates and shells.

K x = (2 pi f)^2 M x with the stiffness of galerkin.mindlin_plate, galerkin.laminated_plate and galerkin.shell
and a consistent mass: rho h on every displacement component (the normal one P1 at the vertices, the in-plane
ones P2) and the rotary inertia rho h^3/12 on beta. A shell's drilling rotation carries no mass, so a soft
drilling stiffness cannot put a mode among the low ones.

A held point is a real support here. In statics, holding one point against a rigid motion takes no force when the
loads balance; in dynamics the inertia forces act on it, so it changes every mode that would move that point. Hold a
rigid motion where the wanted modes do not move.

SI units, keyword-only registry names. docs/packages/galerkin/plate_shell_modes.md holds the contract.
"""
from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _plate_shell_pencil as _p
from . import laminated_plate as _lp, shell as _sh
from ._plate_common import element_values
from ._public import ResultSurface
from .core.checks import positive_integer

__all__ = ["PlateModesResult", "ShellModesResult", "solve_plate_modes", "solve_laminated_plate_modes",
           "solve_shell_modes", "solve_laminated_shell_modes"]


@dataclass(frozen=True, eq=False)
class PlateModesResult(ResultSurface):
    """Ascending frequency (Hz) and modes scaled so that the largest displacement component is +1.

    mode_displacement (mode, N + E, 3) [u_x, u_y, w] at the vertices, then the midpoints of ``edges`` (w is linear
    along an edge; u is zero when it is not an unknown); mode_rotation (mode, N + E, 2) beta (1/m); modal_mass
    (kg) of each mode on that scale. relative_residual: |K x - w^2 M x| / (|K x| + |w^2 M x|); it can be large for a very
    thin structure, whose forces are small differences, while the frequency is right. rounding_error_estimate: what rounding
    leaves in the squared frequency, relative; it says nothing about the mesh."""
    UNITS = MappingProxyType({"frequency": "Hz", "mode_displacement": "1", "mode_rotation": "1/m",
                              "modal_mass": "kg", "relative_residual": "1", "rounding_error_estimate": "1"})
    BASIS = "3d"

    frequency: np.ndarray
    mode_displacement: np.ndarray
    mode_rotation: np.ndarray
    modal_mass: np.ndarray
    edges: np.ndarray
    relative_residual: np.ndarray
    rounding_error_estimate: np.ndarray


@dataclass(frozen=True, eq=False)
class ShellModesResult(ResultSurface):
    """As PlateModesResult, in global axes: mode_displacement and mode_rotation (mode, N + E, 3), the rotation a
    rotation vector."""
    UNITS = PlateModesResult.UNITS
    BASIS = "3d"

    frequency: np.ndarray
    mode_displacement: np.ndarray
    mode_rotation: np.ndarray
    modal_mass: np.ndarray
    edges: np.ndarray
    relative_residual: np.ndarray
    rounding_error_estimate: np.ndarray


def _solve(model, density, inertia, count):
    """``inertia``: scaled I0, I1, I2 (density over ``density``)."""
    squared, x, residual, estimate = _p.frequencies(model, _p.mass_matrix(model, *inertia), count)
    frequency = np.sqrt(squared) * np.sqrt(model.modulus / density) / model.length / (2 * np.pi)
    displacement, rotation, scale = model.fields(x)
    # the solved modes have unit scaled mass; the scaled unit of mass is density length^3
    kind = ShellModesResult if model.kind == "shell" else PlateModesResult
    return kind(frequency, displacement, rotation, scale ** 2 * density * model.length ** 3, model.geo.edges.copy(),
                residual, estimate)


def _layer_inertia(layers, densities, density, length):
    """Scaled I0, I1, I2 = sum of int rho (1, z, z^2) dz about the middle of the stack."""
    t = np.array([float(p.thickness) for p in layers]) / length
    z = np.concatenate([[0.0], np.cumsum(t)]) - 0.5 * np.sum(t)
    rho = np.asarray(densities) / density
    return tuple(float(np.sum(rho * (z[1:] ** n - z[:-1] ** n) / n)) for n in (1, 2, 3))


def solve_plate_modes(mesh, *, youngs_modulus, poisson_ratio, thickness, mass_density,
                      shear_correction_factor=5.0 / 6.0, supports=None, mode_count=1) -> PlateModesResult:
    """The lowest bending frequencies of an isotropic Reissner-Mindlin plate on a galerkin.Mesh (m).

    youngs_modulus (Pa), poisson_ratio, thickness (m) and mass_density (kg/m^3) are scalars or {region: value};
    ``supports`` as in galerkin.mindlin_plate.solve_mindlin_plate."""
    _p.refuse("solve_plate_modes", youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
              mass_density=mass_density, shear_correction_factor=shear_correction_factor, mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    model, t = _p.plate_model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
                              shear_correction_factor=shear_correction_factor, supports=supports)
    rho = element_values(mesh, mass_density, "mass_density", lambda v: np.all(v > 0))
    density = float(np.max(rho))
    return _solve(model, density, (rho / density * t, 0.0, rho / density * t ** 3 / 12), count)


def solve_laminated_plate_modes(mesh, *, layers, mass_density, shear_correction_factor=5.0 / 6.0, supports=None,
                                membrane_supports=None, held=None, mode_count=1) -> PlateModesResult:
    """The lowest frequencies of a laminated plate (plies and supports of galerkin.laminated_plate).

    mass_density (kg/m^3): one number, or one per ply. The in-plane displacement is an unknown, and must then be
    supported, when the stack couples it to bending (B, or a density that is not symmetric about the middle) or
    when ``membrane_supports`` or ``held`` name it; otherwise only bending modes are returned. A vertex in ``held`` is
    a real support in dynamics: it changes every mode that would move it."""
    _p.refuse("solve_laminated_plate_modes", mass_density=mass_density,
              shear_correction_factor=shear_correction_factor, mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    _lp.laminate_section(layers, shear_correction_factor)
    rho = _p.layer_densities(layers, mass_density)
    density = max(rho)
    i0, i1, _ = _layer_inertia(layers, rho, density, 1.0)
    model = _p.laminated_plate_model(mesh, layers=layers, shear_correction_factor=shear_correction_factor,
                                     supports=supports, membrane_supports=membrane_supports, held=held,
                                     coupled=abs(i1) > 1e-14 * i0 * sum(float(p.thickness) for p in layers))
    return _solve(model, density, _layer_inertia(layers, rho, density, model.length), count)


def solve_shell_modes(mesh, *, youngs_modulus, poisson_ratio, thickness, mass_density,
                      shear_correction_factor=5.0 / 6.0, held=None, held_vertices=None,
                      mode_count=1) -> ShellModesResult:
    """The lowest frequencies of an isotropic shell on a galerkin.mesh.ShellMesh (m); the scalars and ``held``,
    ``held_vertices`` as in galerkin.shell.solve_shell, mass_density in kg/m^3. A held vertex is a real support in
    dynamics, not only a stop for a rigid motion: it changes every mode that would move it."""
    _p.refuse("solve_shell_modes", youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
              mass_density=mass_density, shear_correction_factor=shear_correction_factor, mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    e, nu, h = _p.positive(youngs_modulus, "youngs_modulus"), _p.poisson(poisson_ratio), _p.positive(thickness, "thickness")
    density = _p.positive(mass_density, "mass_density")
    k = _p.positive(shear_correction_factor, "shear_correction_factor")
    model = _p.shell_model(mesh, held=held, held_vertices=held_vertices, isotropic=(e, nu, h, k))
    t = h / model.length
    return _solve(model, density, (t, 0.0, t ** 3 / 12), count)


def solve_laminated_shell_modes(mesh, *, layers, material_axis, mass_density, shear_correction_factor=5.0 / 6.0,
                                held=None, held_vertices=None, mode_count=1) -> ShellModesResult:
    """The lowest frequencies of a laminated shell (``layers``, ``material_axis`` and holds of
    galerkin.shell.solve_laminated_shell); mass_density (kg/m^3) is one number, or one per ply. A held vertex is a
    real support in dynamics: it changes every mode that would move it."""
    _p.refuse("solve_laminated_shell_modes", material_axis=material_axis, mass_density=mass_density,
              shear_correction_factor=shear_correction_factor, mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    _sh.layer_section(layers, shear_correction_factor)
    rho = _p.layer_densities(layers, mass_density)
    density = max(rho)
    model = _p.shell_model(mesh, held=held, held_vertices=held_vertices,
                           laminate=(layers, material_axis, shear_correction_factor))
    return _solve(model, density, _layer_inertia(layers, rho, density, model.length), count)
