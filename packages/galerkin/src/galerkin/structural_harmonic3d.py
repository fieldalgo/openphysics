# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady-state harmonic response of a supported tetrahedral solid in SI units."""
import warnings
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

__all__ = ["SkippedResonance", "StructuralHarmonic3DResult", "skipped_resonance", "solve_structural_harmonic_3d"]

#: how many of the lowest modes ``skipped_resonance`` looks at
RESONANCE_MODES = 20
#: a mode with this damping ratio or more has no peak worth a frequency of its own
_NO_PEAK = 0.7
#: a resonance counts when its mode alone would reach this share of the largest amplitude of the response there; without damping, when
#: its static part is at least this share of the largest static part of a mode (a mesh that is not symmetric loads every mode a little)
_NOTABLE, _LOADED = 0.1, 1e-3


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
            mesh, displacement, youngs_modulus, poisson_ratio, energy, work))
    return StructuralHarmonic3DResult(frequencies, displacement, stress, reaction, relative)


@dataclass(frozen=True)
class SkippedResonance:
    """The strongest resonance between the frequencies of a harmonic response."""

    #: Hz, the natural frequency, and the frequencies of the response on either side of it
    frequency: float
    below: float
    above: float
    #: of critical, at ``frequency``
    damping_ratio: float
    #: m, the largest |u| over the nodes at ``frequency``; None without damping, where it has no limit
    displacement_amplitude: float | None
    #: how many resonances that count, by the load on them, lie between the lowest and the highest frequency of the response
    count: int
    #: Hz, how far up the resonances were looked for; None when that is past the highest frequency
    searched_to: float | None


def _largest_amplitude(displacement):
    """The largest |u| over the nodes and frequencies of (F, N, 3) amplitudes."""
    return float(np.sqrt((np.abs(displacement) ** 2).sum(axis=-1)).max())


def skipped_resonance(mesh, *, response, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                      body_force_density=None, traction=None, mass_proportional_damping_coefficient=None,
                      stiffness_proportional_damping_coefficient=None):
    """``SkippedResonance`` of a ``StructuralHarmonic3DResult``, or None without one between its frequencies.

    The other arguments are those the ``response`` was solved with. The resonances are natural frequencies of the lowest 20 modes. The
    one whose mode alone would move most is solved for, so its amplitude is that of the whole body there and comparable with the
    response. It takes about as long as two frequencies of the response and changes nothing.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)):
        refuse_text(name, value)
    if not isinstance(response, StructuralHarmonic3DResult):
        raise ValueError("response must be a StructuralHarmonic3DResult")
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient") or 0.0
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient, "stiffness_proportional_damping_coefficient") or 0.0
    accepts(mesh, "the search for resonances")
    given = np.unique(response.frequency)
    _fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    if len(given) < 2 or not free.size:
        return None
    solid = SolidOperators(mesh, youngs_modulus, poisson_ratio, mass_density)
    force = solid.load(body_force_density, traction, complex_amplitude=True).ravel()[free]
    count = min(RESONANCE_MODES, free.size)
    values, vectors = _structural_eigen.lowest_modes(solid.stiffness.tocsr()[free][:, free], solid.mass.tocsr()[free][:, free], count)
    omega = np.sqrt(np.maximum(values, 0.0))
    hz = omega / (2 * np.pi)
    ratio = np.array([alpha / (2 * w) + beta * w / 2 if w else np.inf for w in omega])
    shapes = np.zeros((count, 3 * mesh.num_nodes))
    shapes[:, free] = vectors.T
    moved = np.abs(vectors.T @ force) * np.sqrt((shapes.reshape(count, -1, 3) ** 2).sum(axis=2).max(axis=1))
    static = np.divide(moved, values, out=np.zeros(count), where=values > 0)
    largest = _largest_amplitude(response.displacement)
    listed = (np.abs(hz[:, None] - given) <= 1e-9 * hz[:, None]).any(axis=1)           # a resonance that the response has
    between = (hz > given[0]) & (hz < given[-1]) & ~listed & (ratio < _NO_PEAK)
    if alpha or beta:
        alone = static / (2 * ratio)
        between &= alone > _NOTABLE * largest
    else:
        alone = static
        between &= static > _LOADED * static.max()
    if not between.any():
        return None
    k = int(np.argmax(np.where(between, alone, 0.0)))
    amplitude = None
    if ratio[k] > 0:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", _structural_eigen.LockingWarning)          # said of the response already
            peak = solve_structural_harmonic_3d(
                mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, mass_density=mass_density,
                prescribed_displacement=prescribed_displacement, frequency=hz[k:k + 1], body_force_density=body_force_density,
                traction=traction, mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta)
        amplitude = _largest_amplitude(peak.displacement)
    after = int(np.searchsorted(given, hz[k]))
    whole = count == free.size or hz[-1] >= given[-1]
    return SkippedResonance(float(hz[k]), float(given[after - 1]), float(given[after]), float(ratio[k]), amplitude,
                            int(between.sum()), None if whole else float(hz[-1]))
