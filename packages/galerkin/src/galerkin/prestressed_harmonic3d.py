# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady harmonic response of a supported 3D solid that carries the stress of static loads.

    [K + K_sigma(sigma0) - omega^2 M - i omega (alpha M + beta K)] u = f,    fields exp(-i omega t),

on the free components of ``prescribed_displacement``. sigma0 is the linear static solution of ``static_load`` under
``prestress_displacement``; it and K_sigma are those of :mod:`galerkin.buckling3d` and :mod:`galerkin.prestressed_modes3d`.
f holds the amplitudes of the harmonic loads. The body vibrates by small amounts about the undeformed geometry.

beta multiplies the elastic stiffness alone: a loss inside the material comes from its strain, and the restoring force
that a static stress gives has none.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import splu

from . import _elasticity3d, _pencil3d, _quadratic_bulk3d, buckling3d
from ._dynamic_stiffness import inverse_one_norm
from ._public import ResultSurface, refuse_text
from .core.checks import optional_nonnegative_scalar, real_array
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .slender_solid3d import warn_slender_solids

__all__ = ["PrestressedHarmonic3DResult", "solve_prestressed_harmonic_3d"]

#: what ``static_load`` may hold: the load arguments of ``solve_prestressed_modes_3d``
STATIC_KEYS = ("traction", "body_force_density", "temperature", "stress_free_temperature", "linear_expansion_coefficient")


@dataclass(frozen=True, eq=False)
class PrestressedHarmonic3DResult(ResultSurface):
    """The complex response at each input frequency, in input order, and the static state it stands on.

    ``displacement`` (F, N, 3), ``stress`` (F, T, 3, 3; the volume mean of each element on ten-node tetrahedra) and
    ``reaction_force`` (F, N, 3) are those of the vibration alone: the static ones are ``static_displacement`` (N, 3) and
    ``static_stress`` (T, 3, 3), zero without a static load, and are not added.

    ``unstable_static_modes`` counts the modes in which the loaded solid has already buckled on the supports of the
    static solve. Above 0 the linear static stress is not a state that the solid can keep, and the response belongs to
    no real one."""

    frequency: np.ndarray
    displacement: np.ndarray
    stress: np.ndarray
    reaction_force: np.ndarray
    relative_residual: np.ndarray
    unstable_static_modes: int
    static_displacement: np.ndarray
    static_stress: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "displacement": "m", "stress": "Pa", "reaction_force": "N",
                              "relative_residual": "1", "static_displacement": "m", "static_stress": "Pa"})


def _static_arguments(static_load):
    if static_load is None:
        return dict.fromkeys(STATIC_KEYS)
    if not isinstance(static_load, Mapping) or not set(static_load) <= set(STATIC_KEYS):
        raise ValueError(f"static_load is a mapping of the static loads: {', '.join(STATIC_KEYS)}")
    return {key: static_load.get(key) for key in STATIC_KEYS}


def _amplitude(mesh, volumes, body_force_density, traction):
    """The nodal force amplitudes (3N,), complex."""
    if isinstance(mesh, Mesh3D):
        return _elasticity3d.applied_load(mesh, volumes, body_force_density, traction, complex_amplitude=True).ravel()
    if traction is not None and not isinstance(traction, Mapping):
        raise ValueError("traction must map exterior face tags to Cartesian vectors")
    if any(callable(v) for v in (traction or {}).values()):
        raise ValueError("traction callbacks are not taken by harmonic solves; give constant amplitudes")
    body = None if body_force_density is None else _elasticity3d.load_vector(body_force_density, "body_force_density", True)
    faces = {tag: _elasticity3d.load_vector(v, "traction", True) for tag, v in (traction or {}).items()}
    parts = [_quadratic_bulk3d.applied_load(mesh, volumes, None if body is None else part(body),
                                             {tag: part(v) for tag, v in faces.items()}) for part in (np.real, np.imag)]
    return (parts[0] + 1j * parts[1]).ravel()


def _stress(mesh, displacement, bulk, moduli):
    """The elastic stress (T, 3, 3) of a complex nodal displacement."""
    if bulk is None:
        gradients, shear, lame = moduli
        return _elasticity3d.strain_stress(mesh, displacement, gradients, shear, lame)[1]
    real, imag = (bulk.fields(np.ascontiguousarray(part))[1] for part in (displacement.real, displacement.imag))
    return real + 1j * imag


class _Dynamic:
    """The dynamic stiffness on the free components, factored in one fill-reducing order at every frequency."""

    def __init__(self, elastic, geometric, mass):
        self.elastic, self.geometric, self.mass = elastic, geometric, mass
        pattern = elastic + mass if geometric is None else elastic + geometric + mass
        self.order = reverse_cuthill_mckee(pattern.tocsr(), symmetric_mode=True)

    def solve(self, k_weight, m_weight, force, hz):
        matrix = k_weight * self.elastic + m_weight * self.mass
        # scaled with the stiffness and inertia before they cancel: at a resonance the difference has no digits left
        size = abs(k_weight) * self.elastic.diagonal() + abs(m_weight) * self.mass.diagonal()
        if self.geometric is not None:
            matrix = matrix + self.geometric
            size = size + np.abs(self.geometric.diagonal())
        if not np.all(np.isfinite(size) & (size > 0)) or not np.all(np.isfinite(matrix.data)):
            raise ValueError(f"nonfinite or degenerate structural dynamic stiffness at {hz:g} Hz")
        scale = 1 / np.sqrt(size)
        scaling = sparse.diags(scale)
        scaled = (scaling @ matrix @ scaling).tocsr()[self.order][:, self.order].tocsc()
        try:
            factor = splu(scaled, permc_spec="NATURAL")
        except RuntimeError as exc:
            raise ValueError(f"singular structural dynamic stiffness at {hz:g} Hz") from exc
        if (k_weight.imag == 0 and m_weight.imag == 0                          # an undamped resonance, loaded or not
                and inverse_one_norm(factor) * (64 * np.finfo(float).eps) >= 1):
            raise ValueError(f"numerically singular structural dynamic stiffness at {hz:g} Hz")
        right = (scale * force)[self.order]
        x = factor.solve(right)
        x += factor.solve(right - scaled @ x)                                  # one step of refinement
        out = np.empty_like(x)
        out[self.order] = x
        return scale * out


def solve_prestressed_harmonic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                                  frequency, static_load=None, prestress_displacement=None, traction=None,
                                  body_force_density=None, mass_proportional_damping_coefficient=None,
                                  stiffness_proportional_damping_coefficient=None):
    """The harmonic response, at each given frequency, of a supported solid under the stress of static loads.

    ``mesh`` is a ``Mesh3D`` (linear tetrahedra; they lock in bending) or a straight-sided ``QuadraticMesh3D``, in
    metres. E (Pa), Poisson's ratio and the density (kg/m^3) are scalars or region mappings; ``frequency`` is a nonempty
    1D sequence of nonnegative values in Hz.

    ``static_load`` is a mapping of the loads that stay constant and give the stress: ``traction``,
    ``body_force_density``, ``temperature``, ``stress_free_temperature`` and ``linear_expansion_coefficient``, as
    ``solve_prestressed_modes_3d`` takes them. The static solve holds ``prestress_displacement`` (default:
    ``prescribed_displacement``), the vibration the zero values of ``prescribed_displacement``.

    ``traction`` (Pa, per exterior face tag) and ``body_force_density`` (N/m^3) are the harmonic loads: Cartesian
    amplitudes, real or complex, under exp(-i omega t). alpha (1/s) and beta (s) are the Rayleigh coefficients; beta
    multiplies the elastic stiffness and not the stress stiffness.

    Refused: static loads at or above the buckling load on ``prescribed_displacement``, and an undamped frequency at
    which the system is numerically singular. Static loads that buckle the solid on ``prestress_displacement`` alone are
    not refused; the result counts the unstable modes.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio), ("mass_density", mass_density),
                        ("prescribed_displacement", prescribed_displacement), ("prestress_displacement", prestress_displacement),
                        ("frequency", frequency),
                        ("traction", traction), ("body_force_density", body_force_density),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)):
        refuse_text(name, value)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("a prestressed harmonic response takes a galerkin.Mesh3D or a QuadraticMesh3D")
    frequencies = real_array(frequency, "frequency")
    if frequencies.ndim != 1 or not frequencies.size or np.any(frequencies < 0):
        raise ValueError("frequency must be a nonempty 1D array of nonnegative frequencies in Hz")
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient, "stiffness_proportional_damping_coefficient")
    loads = _static_arguments(static_load)

    fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    warn_slender_solids(mesh, prescribed_displacement)
    mass_all = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, mass_density))
    if isinstance(mesh, Mesh3D):
        bulk, (gradients, volumes) = None, _elasticity3d.element_geometry(mesh)
        _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
        elastic_all, moduli = _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame), (gradients, shear, lame)
    else:
        bulk, moduli = _quadratic_bulk3d.QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio), None
        elastic_all, volumes = bulk.stiffness, bulk.volumes
    force = _amplitude(mesh, volumes, body_force_density, traction)
    static = _pencil3d.static_geometric_stiffness(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prestress_displacement=prescribed_displacement if prestress_displacement is None else prestress_displacement, **loads)
    geometric_all, static_displacement, static_stress = (
        (None, np.zeros((mesh.num_nodes, 3)), np.zeros((mesh.num_tets, 3, 3))) if static is None else static)
    unstable = 0
    if geometric_all is not None and free.size:
        _check_stable(elastic_all, geometric_all, free)
        unstable = _pencil3d.unstable_static_modes(mesh, elastic_all, geometric_all, prestress_displacement, free)

    k, m = elastic_all[:, free].tocsr(), mass_all[:, free].tocsr()
    g = None if geometric_all is None else geometric_all[:, free].tocsr()
    system = _Dynamic(k[free], None if g is None else g[free], m[free]) if free.size else None
    count = frequencies.size
    displacement = np.zeros((count, mesh.num_nodes, 3), dtype=complex)
    stress = np.empty((count, mesh.num_tets, 3, 3), dtype=complex)
    reaction = np.zeros_like(displacement)
    relative = np.zeros(count)
    for j, hz in enumerate(frequencies):
        omega = 2 * np.pi * hz
        k_weight, m_weight = 1 - 1j * (omega * beta), -omega * omega - 1j * (omega * alpha)
        if not np.isfinite(k_weight) or not np.isfinite(m_weight):
            raise ValueError(f"frequency or damping exceeds floating-point range at {hz:g} Hz")
        u = system.solve(k_weight, m_weight, force[free], hz) if free.size else np.empty(0, dtype=complex)
        displacement[j].ravel()[free] = u
        parts = [k_weight * (k @ u), m_weight * (m @ u)] + ([] if g is None else [g @ u])
        residual = sum(parts) - force
        reaction[j].ravel()[fixed] = residual[fixed]
        stress[j] = _stress(mesh, displacement[j], bulk, moduli)
        if not all(np.all(np.isfinite(field)) for field in (u, residual, stress[j])):
            raise ValueError(f"prestressed harmonic solve produced nonfinite results at {hz:g} Hz")
        size = sum(np.linalg.norm(part[free]) for part in parts) + np.linalg.norm(force[free])
        if size:
            relative[j] = np.linalg.norm(residual[free]) / size
        if not np.isfinite(relative[j]) or relative[j] > 1e-6:
            raise ValueError(f"prestressed harmonic residual exceeds 1e-6 at {hz:g} Hz")
    return PrestressedHarmonic3DResult(frequencies, displacement, stress, reaction, relative, unstable,
                                       static_displacement, static_stress)


def _check_stable(elastic, geometric, free):
    """Refuse static loads at or above the buckling load on the supports of the vibration."""
    _, (tangent,) = _pencil3d.scaled(elastic[free][:, free], ((elastic + geometric)[free][:, free],))
    try:
        found = _pencil3d.factorize(tangent)[1]
        why = f"{found} negative eigenvalue(s)" if found else None
    except _pencil3d.Singular as exc:
        why = str(exc)
    if why:
        raise ValueError("the solid under these static loads has no positive definite stiffness: they are at or above the "
                         f"buckling load (solve_linear_buckling_3d gives it) ({why})")
