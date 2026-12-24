# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady-state harmonic response of a supported tetrahedral solid in SI units."""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d, _structural_eigen
from ._dynamic_stiffness import SYMMETRIC_ORDERING, inverse_one_norm as _inverse_one_norm
from ._elimination import of_components
from ._public import ResultSurface, refuse_text
from ._solid_operators3d import SolidOperators, accepts
from .core.checks import optional_nonnegative_scalar, real_array
from .slender_solid3d import warn_slender_solids

__all__ = ["StructuralHarmonic3DResult", "solve_structural_harmonic_3d"]


@dataclass(frozen=True, eq=False)
class StructuralHarmonic3DResult(ResultSurface):
    """Input frequencies, complex nodal displacements, elastic stresses and support forces.

    The leading axis follows the input frequency order. Displacements and reactions
    have shape (F, N, 3), stresses (F, T, 3, 3), and free-equation residuals (F,).
    N counts the nodes of the mesh's space, edge midpoints included for a QuadraticMesh3D.
    """

    frequency: np.ndarray
    displacement: np.ndarray
    stress: np.ndarray
    reaction_force: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "displacement": "m", "stress": "Pa",
                              "reaction_force": "N", "relative_residual": "1"})


#: The dynamic stiffness is factored by nested dissection (``_elimination``) from this many couplings in a section on.
DISSECTION_COUPLINGS = 8000


def _solve_free(stiffness, mass, k_weight, m_weight, force, hz, ordering, dissected=lambda factor, matrix: None):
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
        factor = dissected(splu, matrix)
        if factor is None:
            factor = splu(matrix, **ordering)
    except RuntimeError as exc:
        raise ValueError(f"singular structural dynamic stiffness at {hz:g} Hz") from exc

    # With real weights, check uniqueness independently of loading, including
    # unloaded resonant modes. The diagonal scaling also handles mixed materials.
    if (k_weight.imag == 0 and m_weight.imag == 0
            and _inverse_one_norm(factor) * (64 * np.finfo(float).eps) >= 1):
        raise ValueError(f"numerically singular structural dynamic stiffness at {hz:g} Hz")
    return scale * factor.solve(scale * force)


def solve_structural_harmonic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density,
                                 prescribed_displacement, frequency, body_force_density=None,
                                 traction=None, mass_proportional_damping_coefficient=None,
                                 stiffness_proportional_damping_coefficient=None):
    """Solve [K - omega² M - i omega (alpha M + beta K)] u = f on free components.

    Use a Mesh3D (linear tetrahedra, which lock in bending) or a straight-sided
    QuadraticMesh3D in metres, and a nonempty 1D sequence of nonnegative frequencies
    in Hz. Young's modulus (Pa), Poisson ratio and density (kg/m³) may be scalars
    or region mappings. Prescribe zero displacement for enough (node, component)
    pairs to remove the rigid motions of each connected solid.

    The constant volume load (N/m³) and the traction (Pa) on each exterior face
    tag are Cartesian phasors under exp(-i omega t). The Rayleigh coefficients
    alpha (1/s) and beta (s) are nonnegative; None means zero damping for that
    coefficient. Stress is the elastic Cauchy stress, on a QuadraticMesh3D its volume
    mean in each element.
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
    accepts(mesh, "the harmonic response")
    solid = SolidOperators(mesh, youngs_modulus, poisson_ratio, mass_density)
    fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    warn_slender_solids(mesh, prescribed_displacement)
    force = solid.load(body_force_density, traction, complex_amplitude=True).ravel()
    stiffness, mass = solid.stiffness[:, free], solid.mass[:, free]
    solid.stiffness = solid.mass = None              # not held through the factorizations
    k_free, m_free, f_free = stiffness[free], mass[free], force[free]

    ordering = SYMMETRIC_ORDERING if solid.quadratic else {}
    dissected = of_components(mesh.nodes, free, DISSECTION_COUPLINGS, refine=True)
    count = frequencies.size
    displacement = np.zeros((count, mesh.num_nodes, 3), dtype=complex)
    stress = np.empty((count, mesh.num_tets, 3, 3), dtype=complex)
    reaction = np.zeros_like(displacement)
    relative = np.zeros(count)
    energy, work = np.zeros((count, 2)), np.zeros(count)
    for j, hz in enumerate(frequencies):
        omega = 2 * np.pi * hz
        k_weight = 1 - 1j * (omega * beta)
        m_weight = -omega * omega - 1j * (omega * alpha)
        if not np.isfinite(k_weight) or not np.isfinite(m_weight):
            raise ValueError(f"frequency or damping exceeds floating-point range at {hz:g} Hz")
        if free.size:
            u = _solve_free(k_free, m_free, k_weight, m_weight, f_free, hz, ordering, dissected)
            displacement[j].ravel()[free] = u
        else:
            u = np.empty(0, dtype=complex)
        spring = stiffness @ u
        energy[j] = u.real @ spring[free].real, u.imag @ spring[free].imag
        work[j] = abs(f_free @ u)
        elastic = k_weight * spring
        inertial = m_weight * (mass @ u)
        residual = elastic + inertial - force
        reaction[j].ravel()[fixed] = residual[fixed]
        stress[j] = solid.stress(displacement[j])
        if not all(np.all(np.isfinite(field)) for field in (u, residual, stress[j])):
            raise ValueError(f"structural harmonic solve produced nonfinite results at {hz:g} Hz")
        denominator = linalg.norm(elastic[free]) + linalg.norm(inertial[free]) + linalg.norm(f_free)
        if not np.isfinite(denominator):
            raise ValueError(f"structural harmonic force norm exceeds floating-point range at {hz:g} Hz")
        if denominator:
            relative[j] = linalg.norm(residual[free]) / denominator
        if not np.isfinite(relative[j]) or relative[j] > 1e-6:
            raise ValueError(f"structural harmonic residual exceeds 1e-6 at {hz:g} Hz")
    if not solid.quadratic:
        _structural_eigen.warn_response_locking(frequencies, *_structural_eigen.response_error(
            _structural_eigen.jump_energy(mesh, np.concatenate([displacement.real, displacement.imag]), youngs_modulus, poisson_ratio)[0],
            energy, work))
    return StructuralHarmonic3DResult(frequencies, displacement, stress, reaction, relative)
