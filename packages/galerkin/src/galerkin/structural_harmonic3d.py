# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady-state harmonic response of a supported tetrahedral solid in SI units."""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d
from ._dynamic_stiffness import inverse_one_norm as _inverse_one_norm
from ._public import ResultSurface, refuse_text
from ._resonant_correction import correction
from ._tetra_materials import region_property
from .core.checks import optional_nonnegative_scalar, real_array

__all__ = ["StructuralHarmonic3DResult", "solve_structural_harmonic_3d"]

#: a solution is returned as solved when the correction it still asks for is at most this, of the largest displacement
#: and of the largest strain among similar elements
_UNCORRECTED = np.array([1e-8, 1e-6])
_CORRECTIONS = 8
_ADVICE = ("The frequency is close to a resonance with little damping, or the body is too slender for double precision: move the "
           "frequency, give the damping, or use a frame, plate or shell model")


@dataclass(frozen=True, eq=False)
class StructuralHarmonic3DResult(ResultSurface):
    """Input frequencies, complex nodal displacements, elastic stresses and support forces.

    The leading axis follows the input frequency order. Displacements and reactions
    have shape (F, N, 3), stresses (F, T, 3, 3), and free-equation residuals (F,).
    rounding_correction is () when no frequency needed a correction against the element stresses: every solution asked for
    one of at most 1e-8 of its largest displacement and 1e-6 of its strain. Otherwise it has one entry per frequency: ()
    without one, else how far rounding can still have moved the displacement and the strain, relative. The residual of a
    corrected frequency may be above 1e-6: the displacement's own last digits unbalance it that much.
    """

    frequency: np.ndarray
    displacement: np.ndarray
    stress: np.ndarray
    reaction_force: np.ndarray
    relative_residual: np.ndarray
    rounding_correction: tuple = ()

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "displacement": "m", "stress": "Pa",
                              "reaction_force": "N", "relative_residual": "1", "rounding_correction": "1"})


def _factor_free(stiffness, mass, k_weight, m_weight, hz):
    """The solve of the free block by its factor."""
    dynamic = k_weight * stiffness + m_weight * mass
    # Scale with the *uncancelled* stiffness and inertia. At a one-DOF
    # resonance a rounded K - omega² M may be nonzero and have condition
    # number one, even though all its significant digits have cancelled.
    diagonal = abs(k_weight) * stiffness.diagonal() + abs(m_weight) * mass.diagonal()
    if not np.all(np.isfinite(diagonal) & (diagonal > 0)) or not np.all(np.isfinite(dynamic.data)):
        raise ValueError(f"nonfinite or degenerate structural dynamic stiffness at {hz:g} Hz")
    scale = 1 / np.sqrt(diagonal)
    scaling = sparse.diags(scale)
    matrix = (scaling @ dynamic @ scaling).tocsc()
    try:
        factor = splu(matrix)
    except RuntimeError as exc:
        raise ValueError(f"singular structural dynamic stiffness at {hz:g} Hz") from exc

    # With real weights, check uniqueness independently of loading, including
    # unloaded resonant modes. The diagonal scaling also handles mixed materials.
    if (k_weight.imag == 0 and m_weight.imag == 0
            and _inverse_one_norm(factor) * (64 * np.finfo(float).eps) >= 1):
        raise ValueError(f"numerically singular structural dynamic stiffness at {hz:g} Hz")
    return lambda force: scale * factor.solve(scale * force)


class _ElementForces:
    """The elastic forces of the element stresses, and the correction of a solution against them."""

    def __init__(self, mesh, free, gradients, volumes, shear, lame):
        self.mesh, self.free, self.elements = mesh, free, (gradients, volumes, shear, lame)
        bodies = _elasticity3d.solid_components(mesh)[1][mesh.tets[:, 0]]
        self.similar = _elasticity3d.similar_elements(volumes, mesh.regions, bodies)

    def nodal(self, values):
        field = np.zeros(3 * self.mesh.num_nodes, dtype=complex)
        field[self.free] = values
        return field.reshape(-1, 3)

    def __call__(self, values):
        return _elasticity3d.stress_forces(self.mesh, self.nodal(values), *self.elements).ravel()

    def rounding(self, u, moved):
        """What the rounding of the element stresses themselves can still move, as sizes of a correction.

        The gradients of the shape functions are rounded, so a rotation leaves eps of itself as a strain: a relative error
        eps |slope| / |strain| of the elastic forces, about eps times the slenderness. ``moved``: the solution for the elastic
        forces of u as the load, which is how far that error is amplified near a resonance."""
        field = self.nodal(u)
        values = field[self.mesh.tets]
        slope = _elasticity3d.vertex_slopes(self.elements[0])(slice(None), values - values[:, :1])
        strain = np.max(np.abs(slope + slope.swapaxes(1, 2))) / 2
        turning = np.max(np.abs(slope)) / strain if strain else 1.0
        return np.finfo(float).eps * turning * _elasticity3d.correction_sizes(
            self.nodal(moved), field, np.max(np.abs(u)), self.mesh.tets, self.similar,
            _elasticity3d.vertex_slopes(self.elements[0]))

    def corrected(self, u, solve, mass, k_weight, m_weight, force, hz, balanced):
        """``u`` corrected until it settles, and the size of what is left; refused when it does not settle.

        ``u`` itself and () when it is ``balanced`` and the first correction is small. The balance alone says little near
        an undamped resonance: there it hides an error larger by the frequency over its distance to the resonance."""
        def operator(values):
            return solve((k_weight * self(values) + m_weight * (mass @ values))[self.free])

        def missing(values):
            return solve((k_weight * self(values) + m_weight * (mass @ values) - force)[self.free])

        def sizes(step):
            return _elasticity3d.correction_sizes(self.nodal(step), self.nodal(u), np.max(np.abs(u)), self.mesh.tets,
                                                  self.similar, _elasticity3d.vertex_slopes(self.elements[0]))

        step = missing(u)
        if balanced and np.all(sizes(step) <= _UNCORRECTED):
            return u, ()
        for _ in range(_CORRECTIONS):
            step = correction(operator, step)
            u = u - step
            left = sizes(step)
            if not np.any(left > _elasticity3d.ROUNDING_SETTLED):
                break
            step = missing(u)
        left = left + self.rounding(u, solve(k_weight * self(u)[self.free]))
        return u, _elasticity3d.accepted_rounding(left, f"structural harmonic response at {hz:g} Hz", advice=_ADVICE)


def _relative_residual(elastic, inertial, force, free, hz):
    """The free residual over the sizes of its three terms."""
    residual = elastic + inertial - force
    if not np.all(np.isfinite(residual)):
        raise ValueError(f"structural harmonic solve produced nonfinite results at {hz:g} Hz")
    denominator = linalg.norm(elastic[free]) + linalg.norm(inertial[free]) + linalg.norm(force[free])
    if not np.isfinite(denominator):
        raise ValueError(f"structural harmonic force norm exceeds floating-point range at {hz:g} Hz")
    return linalg.norm(residual[free]) / denominator if denominator else 0.0


def solve_structural_harmonic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density,
                                 prescribed_displacement, frequency, body_force_density=None,
                                 traction=None, mass_proportional_damping_coefficient=None,
                                 stiffness_proportional_damping_coefficient=None):
    """Solve [K - omega² M - i omega (alpha M + beta K)] u = f on free components.

    Use a Mesh3D in metres and a nonempty 1D sequence of nonnegative frequencies
    in Hz. Young's modulus (Pa), Poisson ratio and density (kg/m³) may be scalars
    or region mappings. Prescribe zero displacement for enough (node, component)
    pairs to remove the rigid motions of each connected solid.

    The constant volume load (N/m³) and the traction (Pa) on each exterior face
    tag are Cartesian phasors under exp(-i omega t). The Rayleigh coefficients
    alpha (1/s) and beta (s) are nonnegative; None means zero damping for that
    coefficient. Stress is the elastic Cauchy stress.
    Reactions include damping, inertia and external loads on constrained components.
    An undamped frequency with a numerically singular system raises ValueError.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("frequency", frequency), ("body_force_density", body_force_density),
                        ("traction", traction),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)):
        refuse_text(name, value)
    frequencies = real_array(frequency, "frequency")
    if frequencies.ndim != 1 or not frequencies.size or np.any(frequencies < 0):
        raise ValueError("frequency must be a nonempty 1D array of nonnegative frequencies in Hz")
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient, "stiffness_proportional_damping_coefficient")
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    density = region_property(mesh, mass_density, "mass_density", positive=True)
    fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    force = _elasticity3d.applied_load(mesh, volumes, body_force_density, traction, complex_amplitude=True).ravel()
    stiffness = _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame)[:, free]
    mass = _elasticity3d.mass_matrix(mesh, density)[:, free]
    k_free, m_free, f_free = stiffness[free], mass[free], force[free]

    count = frequencies.size
    displacement = np.zeros((count, mesh.num_nodes, 3), dtype=complex)
    stress = np.empty((count, mesh.num_tets, 3, 3), dtype=complex)
    reaction = np.zeros_like(displacement)
    relative = np.zeros(count)
    left, by_elements = [()] * count, _ElementForces(mesh, free, gradients, volumes, shear, lame)
    for j, hz in enumerate(frequencies):
        omega = 2 * np.pi * hz
        k_weight = 1 - 1j * (omega * beta)
        m_weight = -omega * omega - 1j * (omega * alpha)
        if not np.isfinite(k_weight) or not np.isfinite(m_weight):
            raise ValueError(f"frequency or damping exceeds floating-point range at {hz:g} Hz")
        if free.size:
            solve = _factor_free(k_free, m_free, k_weight, m_weight, hz)
            u = solve(f_free)
            displacement[j].ravel()[free] = u
        else:
            u = np.empty(0, dtype=complex)
        limit = 1e-6
        elastic, inertial = k_weight * (stiffness @ u), m_weight * (mass @ u)
        relative[j] = _relative_residual(elastic, inertial, force, free, hz)
        if np.any(u):
            # The rounding of the assembled stiffness alone leaves more than this in a slender body, and less than this near
            # an undamped resonance, where the displacement is wrong all the same: judge the solution, and correct it, by
            # the forces of the element stresses.
            u, left[j] = by_elements.corrected(u, solve, mass, k_weight, m_weight, force, hz, relative[j] <= limit)
        if left[j]:
            displacement[j].ravel()[free] = u
            elastic, inertial = k_weight * by_elements(u), m_weight * (mass @ u)
            relative[j] = _relative_residual(elastic, inertial, force, free, hz)
            # the floor below which the last digits of the displacement explain the residual
            explained = (abs(k_weight) * (abs(k_free) @ np.abs(u)) + abs(m_weight) * (abs(m_free) @ np.abs(u)) + np.abs(f_free))
            size = linalg.norm(elastic[free]) + linalg.norm(inertial[free]) + linalg.norm(f_free)
            limit = max(limit, _elasticity3d.ROUNDING_RESIDUAL * linalg.norm(explained) / size)
        residual = elastic + inertial - force
        reaction[j].ravel()[fixed] = residual[fixed]
        _, stress[j] = _elasticity3d.strain_stress(mesh, displacement[j], gradients, shear, lame)
        if not all(np.all(np.isfinite(field)) for field in (u, residual, stress[j])):
            raise ValueError(f"structural harmonic solve produced nonfinite results at {hz:g} Hz")
        if not np.isfinite(relative[j]) or relative[j] > limit:
            raise ValueError(f"structural harmonic residual exceeds 1e-6 at {hz:g} Hz")
    return StructuralHarmonic3DResult(frequencies, displacement, stress, reaction, relative,
                                      tuple(left) if any(left) else ())
