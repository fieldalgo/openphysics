# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Random vibration of a supported 3D solid under a uniform base-acceleration PSD.

The supports move together with one rigid base translation along a fixed direction.
The response is found by superposing the lowest mass-normalized elastic modes of the
P1 tetrahedral model with the consistent mass of ``structural_modes3d``.
"""
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu

from . import _elasticity3d, _structural_eigen
from ._public import ResultSurface, refuse_text
from ._solid_operators3d import SolidOperators, accepts
from .core.checks import optional_nonnegative_scalar, positive_integer, real_array
from .slender_solid3d import warn_slender_solids

__all__ = ["RandomVibration3DResult", "solve_random_vibration_3d"]

_GRID_LIMIT = 2_000_000
_DENSITY_STEP = 0.2    # the largest change of ln(density) from one grid point to the next: its power within 0.4 %
_GRID_RATIO = 0.1    # with 8 points per bandwidth, RMS of one mode within 1e-4 of the closed form from here to a ratio of 50


@dataclass(frozen=True, eq=False)
class RandomVibration3DResult(ResultSurface):
    """Modal data, one-sided response PSDs at the requested points and RMS fields over the band.

    Spectral densities have the frequency grid as leading axis: displacement and
    acceleration (F, P, 3) at ``response_nodes``, stress (F, E, 3, 3) at
    ``response_elements``. RMS fields cover every node (N, 3) and tetrahedron (T, 3, 3).
    Displacement is relative to the moving base; acceleration is absolute.
    ``missing_mode_change`` is an estimate, not a part of the RMS fields: the largest relative
    change of the largest RMS displacement and RMS stress if every mode left out followed the base
    as a spring does, amplified as a mode at the highest natural frequency found would be.
    """

    frequency: np.ndarray
    base_acceleration_spectral_density: np.ndarray
    natural_frequency: np.ndarray
    modal_damping_ratio: np.ndarray
    participation_factor: np.ndarray
    effective_mass: np.ndarray
    total_mass: float
    all_mode_effective_mass: float
    response_nodes: np.ndarray
    response_elements: np.ndarray
    displacement_spectral_density: np.ndarray
    acceleration_spectral_density: np.ndarray
    stress_spectral_density: np.ndarray
    rms_displacement: np.ndarray
    rms_acceleration: np.ndarray
    rms_stress: np.ndarray
    input_rms_acceleration: float
    #: how much the largest RMS displacement or stress would change with the static response of the modes left out
    missing_mode_change: float = 0.0

    BASIS = "3d"
    UNITS = MappingProxyType({
        "frequency": "Hz", "base_acceleration_spectral_density": "(m/s^2)^2/Hz", "natural_frequency": "Hz",
        "modal_damping_ratio": "1", "participation_factor": "kg^(1/2)", "effective_mass": "kg",
        "total_mass": "kg", "all_mode_effective_mass": "kg", "displacement_spectral_density": "m^2/Hz",
        "acceleration_spectral_density": "(m/s^2)^2/Hz", "stress_spectral_density": "Pa^2/Hz",
        "rms_displacement": "m", "rms_acceleration": "m/s^2", "rms_stress": "Pa",
        "input_rms_acceleration": "m/s^2"})


def _spectrum(frequency, spectral_density):
    knots = real_array(frequency, "frequency")
    values = real_array(spectral_density, "base_acceleration_spectral_density")
    if knots.ndim != 1 or knots.size < 2 or values.shape != knots.shape:
        raise ValueError("frequency and base_acceleration_spectral_density must be 1D arrays "
                         "of the same length, at least two breakpoints")
    if not np.all(np.isfinite(knots)) or knots[0] <= 0 or np.any(np.diff(knots) <= 0):
        raise ValueError("frequency must be finite, positive and strictly increasing (Hz)")
    if not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("base_acceleration_spectral_density must be finite and positive at every breakpoint")
    return knots, values


def _interpolate_loglog(knots, values, frequency):
    """Straight lines between the breakpoints on log-log axes; exact at the breakpoints."""
    result = np.exp(np.interp(np.log(frequency), np.log(knots), np.log(values)))
    position = np.searchsorted(knots, frequency)
    hit = (position < knots.size) & (knots[np.minimum(position, knots.size - 1)] == frequency)
    result[hit] = values[position[hit]]
    return result


def _automatic_grid(knots, smallest_ratio, points, values=None):
    # A wide response still has to be resolved over its decades: above this ratio the grid stays as fine as at it.
    smallest_ratio = min(smallest_ratio, _GRID_RATIO)
    ratio = 1 + 2 * smallest_ratio / points
    count = int(np.ceil(np.log(knots[-1] / knots[0]) / np.log1p(2 * smallest_ratio / points)))
    if count > _GRID_LIMIT:
        raise ValueError(f"the automatic frequency grid would need {count} points; integrate on the given "
                         "frequency points (points_per_half_power_bandwidth=None) or raise the smallest damping ratio")
    grid = knots[0] * ratio ** np.arange(count + 1)
    # Where the density climbs or falls steeply the response follows it: more points between those two breakpoints.
    climb = np.zeros(knots.size - 1) if values is None else np.abs(np.diff(np.log(values)))
    steep = climb * np.minimum(1.0, np.log(ratio) / np.diff(np.log(knots))) > _DENSITY_STEP
    extra = [np.geomspace(knots[k], knots[k + 1], int(np.ceil(climb[k] / _DENSITY_STEP)) + 1)[1:-1] for k in np.flatnonzero(steep)]
    grid = np.concatenate([grid[grid < knots[-1]], knots, *extra])
    return np.unique(grid)


def _trapezoid_weights(frequency):
    weights = np.zeros_like(frequency)
    steps = np.diff(frequency)
    weights[:-1] += steps / 2
    weights[1:] += steps / 2
    return weights


def _index_array(value, size, name):
    if value is None:
        return np.zeros(0, dtype=int)
    array = np.asarray(value)
    if array.dtype.kind not in "iu" and array.size:
        raise ValueError(f"{name} must hold integer indices")
    array = array.astype(int).ravel()
    if np.any((array < 0) | (array >= size)):
        raise ValueError(f"{name} must lie in [0, {size})")
    return array


def _damping(omega, ratio, alpha, beta):
    if ratio is not None:
        if alpha is not None or beta is not None:
            raise ValueError("give either modal_damping_ratio or the Rayleigh coefficients, not both")
        values = real_array(ratio, "modal_damping_ratio")
        if values.ndim == 0:
            values = np.full(omega.size, float(values))
        if values.shape != omega.shape:
            raise ValueError("modal_damping_ratio must be a scalar or one value per mode")
        if not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("modal_damping_ratio must be finite and positive")
        if np.any(values >= 1):
            # The formulas hold for overdamped modes, so this is a warning: the usual cause is a percentage.
            warnings.warn(f"modal_damping_ratio {values.max():.6g} is critical damping or more: the ratio is a fraction, so "
                          "write 2 % as 0.02", stacklevel=3)
        return values
    alpha = optional_nonnegative_scalar(alpha, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(beta, "stiffness_proportional_damping_coefficient")
    if not alpha and not beta:
        raise ValueError("give modal_damping_ratio or a positive Rayleigh coefficient; "
                         "an undamped random response is unbounded")
    return alpha / (2 * omega) + beta * omega / 2


def _missing_mode_change(solid, free, rest, highest_mode, frequency, weighted, transfer, fields):
    """The largest relative change of the largest value of each of ``fields``, ((modal shapes, RMS), ...) of displacement
    and stress, when the static response ``rest`` (free components, m per m/s^2) of the modes left out is added."""
    r = frequency / highest_mode
    amplification = 1 / np.maximum(np.abs(1 - r ** 2), 0.05)              # at least 5 % away from that mode's resonance
    follow = weighted * amplification
    square, cross = float(follow @ amplification), (transfer @ follow).real
    full = np.zeros(3 * fields[0][1].shape[0])
    full[free] = -rest
    displacement = full.reshape(-1, 3)
    change = 0.0
    for (modes, rms), missing in zip(fields, (displacement, solid.stress(displacement))):
        added = rms ** 2 + 2 * missing * np.tensordot(cross, modes, axes=(0, 0)) + missing ** 2 * square
        largest = float(rms.max())
        with np.errstate(divide="ignore", invalid="ignore"):
            change = max(change, abs(float(np.sqrt(np.maximum(added, 0).max()) / largest) - 1) if largest > 0 else np.inf)
    return change


def _quadratic_form(left, weights, right):
    """sum_ij left[i, ...] weights[i, j] right[j, ...] for real weights."""
    return np.einsum("i...,i...->...", np.tensordot(weights, left, axes=(0, 0)), right)


def solve_random_vibration_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                              excitation_direction, frequency, base_acceleration_spectral_density, mode_count,
                              modal_damping_ratio=None, mass_proportional_damping_coefficient=None,
                              stiffness_proportional_damping_coefficient=None, points_per_half_power_bandwidth=8,
                              response_nodes=None, response_elements=None):
    """Response PSDs and RMS of a supported solid whose supports share one random base acceleration.

    Every prescribed (zero) displacement component moves with the base, a rigid
    translation along ``excitation_direction`` (normalized here) with one-sided
    acceleration PSD in (m/s^2)^2/Hz given at the ``frequency`` breakpoints (Hz)
    and interpolated log-log between them; it is zero outside them. The lowest
    ``mode_count`` modes are superposed with modal damping ratios, or with Rayleigh
    damping alpha (1/s), beta (s). Damping acts on the motion relative to the base.
    RMS values integrate over the band with the trapezoid rule on an automatic
    geometric grid with ``points_per_half_power_bandwidth`` points per half-power
    bandwidth 2 zeta f of the least damped mode, or on the breakpoints as given when
    it is None.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("excitation_direction", excitation_direction), ("frequency", frequency),
                        ("base_acceleration_spectral_density", base_acceleration_spectral_density),
                        ("mode_count", mode_count), ("modal_damping_ratio", modal_damping_ratio),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)):
        refuse_text(name, value)
    count = positive_integer(mode_count, "mode_count")
    points = (None if points_per_half_power_bandwidth is None
              else positive_integer(points_per_half_power_bandwidth, "points_per_half_power_bandwidth"))
    direction = real_array(excitation_direction, "excitation_direction")
    if direction.shape != (3,) or not np.all(np.isfinite(direction)) or not np.linalg.norm(direction):
        raise ValueError("excitation_direction must be a finite nonzero Cartesian 3-vector")
    direction = direction / np.linalg.norm(direction)
    knots, values = _spectrum(frequency, base_acceleration_spectral_density)
    accepts(mesh, "random vibration")
    solid = SolidOperators(mesh, youngs_modulus, poisson_ratio, mass_density)
    nodes = _index_array(response_nodes, mesh.num_nodes, "response_nodes")
    elements = _index_array(response_elements, mesh.num_tets, "response_elements")
    fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    _elasticity3d.refuse_free_parts(mesh, fixed)
    if count > free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free.size})")
    warn_slender_solids(mesh, prescribed_displacement)
    mass_full = solid.mass
    stiffness = solid.stiffness[free][:, free]
    mass = mass_full[free][:, free]

    # Rigid influence vector: the base direction at every node component. The free
    # rows of M r include the consistent coupling to the moving supported components.
    influence = np.tile(direction, mesh.num_nodes)
    inertia = mass_full @ influence
    total_mass = float(influence @ inertia)
    load = inertia[free]
    all_mode_mass = float(load @ splu(mass.tocsc()).solve(load))

    eigenvalues, vectors, static = _structural_eigen.lowest_modes(stiffness, mass, count, load, nodes=mesh.nodes, free=free)
    if not np.all(np.isfinite(eigenvalues) & (eigenvalues > 0)):
        raise ValueError("expected finite positive eigenvalues for a supported solid")
    elastic = stiffness @ vectors
    inertial = (mass @ vectors) * eigenvalues
    residual = np.linalg.norm(elastic - inertial, axis=0) / (
        np.linalg.norm(elastic, axis=0) + np.linalg.norm(inertial, axis=0))
    if not np.all(np.isfinite(residual) & (residual <= 1e-6)):
        raise ValueError(_structural_eigen.RESIDUAL_REFUSAL)
    omega_n = np.sqrt(eigenvalues)
    ratio = _damping(omega_n, modal_damping_ratio, mass_proportional_damping_coefficient,
                     stiffness_proportional_damping_coefficient)
    participation = vectors.T @ load

    grid = knots if points is None else _automatic_grid(knots, float(ratio.min()), points, values)
    psd = _interpolate_loglog(knots, values, grid)
    weighted = _trapezoid_weights(grid) * psd

    # Modal coordinate per unit base acceleration under exp(-i omega t):
    # (omega_i^2 - omega^2 - 2 i zeta_i omega_i omega) q_i = -Gamma_i a_b.
    omega = 2 * np.pi * grid
    denominator = (eigenvalues[:, None] - omega[None, :] ** 2
                   - 2j * (ratio * omega_n)[:, None] * omega[None, :])
    transfer = -participation[:, None] / denominator
    accel_transfer = -(omega ** 2)[None, :] * transfer

    shapes = np.zeros((count, 3 * mesh.num_nodes))
    shapes[:, free] = vectors.T
    shapes = shapes.reshape(count, mesh.num_nodes, 3)
    _structural_eigen.warn_locking(mesh, shapes, youngs_modulus, poisson_ratio)
    modal_stress = np.empty((count, mesh.num_tets, 3, 3))
    for i in range(count):
        modal_stress[i] = solid.stress(shapes[i])

    covariance = ((transfer * weighted) @ transfer.conj().T).real
    accel_covariance = ((accel_transfer * weighted) @ accel_transfer.conj().T).real
    accel_mean = (accel_transfer @ weighted).real
    input_mean_square = float(weighted.sum())
    rms_displacement = np.sqrt(np.maximum(_quadratic_form(shapes, covariance, shapes), 0))
    rms_stress = np.sqrt(np.maximum(_quadratic_form(modal_stress, covariance, modal_stress), 0))
    accel_square = (direction ** 2 * input_mean_square
                    + 2 * direction * np.tensordot(accel_mean, shapes, axes=(0, 0))
                    + _quadratic_form(shapes, accel_covariance, shapes))
    rms_acceleration = np.sqrt(np.maximum(accel_square, 0))

    change = _missing_mode_change(solid, free, static - vectors @ (participation / eigenvalues), omega_n[-1] / (2 * np.pi),
                                  grid, weighted, transfer, ((shapes, rms_displacement), (modal_stress, rms_stress)))

    displacement = np.einsum("inc,if->fnc", shapes[:, nodes], transfer)
    acceleration = direction + np.einsum("inc,if->fnc", shapes[:, nodes], accel_transfer)
    stress = np.einsum("iexy,if->fexy", modal_stress[:, elements], transfer)
    results = (np.abs(displacement) ** 2 * psd[:, None, None], np.abs(acceleration) ** 2 * psd[:, None, None],
               np.abs(stress) ** 2 * psd[:, None, None, None])
    if not all(np.all(np.isfinite(field)) for field in (*results, rms_displacement, rms_acceleration, rms_stress)):
        raise ValueError("random vibration response produced nonfinite values")
    return RandomVibration3DResult(
        grid, psd, omega_n / (2 * np.pi), ratio, participation, participation ** 2, total_mass, all_mode_mass,
        nodes, elements, *results, rms_displacement, rms_acceleration, rms_stress,
        float(np.sqrt(input_mean_square)), change)
