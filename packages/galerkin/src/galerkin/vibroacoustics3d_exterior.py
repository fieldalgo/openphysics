# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Time-harmonic vibration of a 3D elastic solid in an unbounded fluid, both ways coupled, SI units.

The solid is a tetrahedral mesh (``Mesh3D``, P1, or ``QuadraticMesh3D``, P2, straight-sided); the fluid outside needs no
mesh: the pressure on the wet surface comes from the boundary elements of galerkin.acoustics3d_boundary. Time dependence
exp(-i omega t). With n the normal of the wet surface into the fluid:

    solid:  [K (1 - i omega beta) - (omega^2 + i omega alpha) M] u = f - int_wet N n p dS
    fluid:  Helmholtz outside, radiation condition, dp/dn = rho_f omega^2 u . n, plus an incident plane wave.

The wet surface is every closed boundary of the mesh that faces the unbounded outside; the walls of inner cavities face
a vacuum. The solid's matrix is factored by a sparse LU, the fluid's dense one by LU, and the coupling is iterated by
GMRES on the normal displacement per triangle. The part of the fluid's force that takes energy is computed from the far
field (galerkin._fluid_impedance3d), so that the fluid never gives energy to the solid and the power fed in, less the
solid's own loss, is the power radiated. ``dissipation_correction`` tells how much that changed the fluid's force: a
discretization error, not a tuning.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from . import _boundary_elements3d as elements
from . import _elasticity3d
from ._acoustics3d_common import P2_UNIT_MASS, space as _space
from ._complex_gmres import gmres
from ._fluid_impedance3d import FluidImpedance, workspace_bytes
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import bulk_stiffness
from ._tetra_materials import region_property
from ._thermal3d_p2 import FACE_LOAD as P2_FACE_LOAD, assemble as assemble_p2
from .acoustics3d_boundary import AcousticExterior3DResult, ClosedSurface3D, PlaneWave, incident_load, surface_power
from .acoustics3d_boundary import warn_resolution
from .assembly3d import assemble_mass_3d as _assemble_mass_3d
from .core.checks import optional_nonnegative_scalar, positive_real, readonly_copy, real_array
from ._wording import told_apart

__all__ = ["VibroacousticExterior3DResult", "solve_vibroacoustic_exterior_3d"]

#: GMRES: the tolerances of the two passes, the residual accepted, the restart length and the cap of iterations a pass
_TOLERANCES, _ACCEPTED, _RESTART, _CAP = (1e-10, 1e-5), 1e-9, 100, 500
#: iterations above which the solver warns
MANY_ITERATIONS = 100
#: the share of the fluid's force changed by its far-field dissipation above which the solver warns
LARGE_CORRECTION = 0.1
#: a free body whose shear wavelengths are all longer than this many times its size moves rigidly but for rounding
RIGID_WAVELENGTHS = 1000.0
#: fewest longest edges per shear wavelength of the solid before the solver warns: P1, then P2 tetrahedra
SOLID_ELEMENTS_PER_WAVELENGTH = (6.0, 3.0)


@dataclass(frozen=True, eq=False)
class VibroacousticExterior3DResult(ResultSurface):
    """The response at every input frequency (F,), Hz.

    displacement: (F, N, 3) complex, m, on the nodes of the mesh's space (with the edge midpoints of a
    QuadraticMesh3D); surface: the wet ClosedSurface3D, and wet_nodes (Ns,) the mesh vertex of each of its nodes;
    acoustic_pressure: (F, Ns) complex, Pa, the total pressure on the wet surface; exterior: one AcousticExterior3DResult
    per frequency, whose acoustic_pressure_at and far_field_amplitude give the sound in the fluid.

    Powers, W, (F,): input_power of the tractions and body forces, dissipated_power of the solid's damping, and
    radiated_power, which the wet surface gives to the fluid (negative where an incident wave drives the solid).
    power_balance: (input - dissipated - radiated) over the sum of the parts' sizes; dissipation_correction: the share
    of the fluid's force that its far-field dissipation changed, which falls as the surface is refined;
    iteration_count of the coupling and its relative_residual.
    """
    frequency: np.ndarray
    displacement: np.ndarray
    surface: ClosedSurface3D
    wet_nodes: np.ndarray
    acoustic_pressure: np.ndarray
    exterior: tuple
    input_power: np.ndarray
    dissipated_power: np.ndarray
    radiated_power: np.ndarray
    power_balance: np.ndarray
    dissipation_correction: np.ndarray
    iteration_count: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "displacement": "m", "acoustic_pressure": "Pa", "input_power": "W",
                              "dissipated_power": "W", "radiated_power": "W", "power_balance": "1",
                              "dissipation_correction": "1", "iteration_count": "1", "relative_residual": "1"})


def _wet_surface(linear):
    """(ClosedSurface3D, (Ns,) mesh vertices, (T, 3) mesh faces) of the boundaries that face the outside."""
    faces = np.asarray(linear.outward_boundary_faces())
    count = len(faces)
    ends = np.sort(np.stack([faces, np.roll(faces, -1, axis=1)], axis=2).reshape(-1, 2), axis=1)
    _, edge = np.unique(ends, axis=0, return_inverse=True)
    owner = np.repeat(np.arange(count), 3)
    meets = sp.csr_matrix((np.ones(3 * count), (owner, edge.ravel())))
    parts, part = connected_components(meets @ meets.T, directed=False)
    corners = linear.nodes[faces] - linear.nodes[faces].mean(axis=(0, 1))
    volume = np.bincount(part, np.einsum("fi,fi->f", corners[:, 0], np.cross(corners[:, 1], corners[:, 2])) / 6.0,
                         minlength=parts)
    wet = faces[volume[part] > 0.0]
    nodes, triangles = np.unique(wet, return_inverse=True)
    return ClosedSurface3D(linear.nodes[nodes], triangles.reshape(-1, 3)), nodes, wet


class _Solid:
    """Matrices, supports and the mean normal displacement of the wet triangles."""

    def __init__(self, mesh, mass_density, youngs_modulus, poisson_ratio, prescribed_displacement):
        self.linear, self.quad, _ = _space(mesh)
        linear, quad = self.linear, self.quad
        gradients, volumes = _elasticity3d.element_geometry(linear)
        self.volumes = volumes
        _, _, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        density = region_property(linear, mass_density, "mass_density", positive=True)
        self.shear_speed = np.broadcast_to(np.sqrt(np.asarray(shear) / density), len(linear.tets))
        if quad is None:
            self.num_nodes = linear.num_nodes
            stiffness = _elasticity3d.stiffness_matrix(linear, gradients, volumes, shear, lame)
            mass = _assemble_mass_3d(linear, density)
        else:
            self.num_nodes = quad.num_nodes
            stiffness = bulk_stiffness(quad, gradients, volumes, shear, lame)
            mass = assemble_p2(quad, (volumes * density)[:, None, None] * P2_UNIT_MASS)
        held = {} if prescribed_displacement is None else prescribed_displacement
        _, self.free = _elasticity3d.supported_dofs(quad or linear, held, allow_rigid_modes=True)
        if not self.free.size:
            raise ValueError("every displacement is held; use galerkin.acoustics3d_boundary for a rigid body")
        self.stiffness = stiffness.tocsr()[self.free][:, self.free]
        self.mass = sp.kron(mass, sp.eye(3), format="csr")[self.free][:, self.free]
        self.surface, self.wet_nodes, faces = _wet_surface(linear)
        normal = self.surface.geometry.normal
        if quad is None:
            space_faces, share = faces, np.full(3, 1.0 / 3.0)
        else:
            space_faces, share = quad.lift_faces(faces), P2_FACE_LOAD
        size, per_face = len(faces), space_faces.shape[1]
        rows = np.repeat(np.arange(size), 3 * per_face)
        cols = (3 * space_faces[:, :, None] + np.arange(3)).reshape(size, -1).ravel()
        values = (np.asarray(share)[None, :, None] * normal[:, None, :]).ravel()
        self.normal = sp.csr_matrix((values, (rows, cols)), shape=(size, 3 * self.num_nodes))[:, self.free]

    def warn_resolution(self, hz, stacklevel):
        """Compare every tetrahedron's longest edge with the shear wavelength of its region at ``hz``."""
        corner = self.linear.nodes[self.linear.tets]
        longest = np.max([np.linalg.norm(corner[:, i] - corner[:, j], axis=1) for i in range(4) for j in range(i)],
                         axis=0)
        wavelength = self.shear_speed / hz
        needed = SOLID_ELEMENTS_PER_WAVELENGTH[self.quad is not None]
        n = int(np.argmax(longest / wavelength))
        if longest[n] * needed > wavelength[n]:
            kind = "linear" if self.quad is None else "quadratic"
            warnings.warn(f"the solid's longest edge, {longest[n]:.3g} m, is over 1/{needed:g} of its shear wavelength there, "
                          f"{wavelength[n]:.3g} m at {hz:g} Hz, too coarse for {kind} tetrahedra; refine the solid or lower "
                          "the frequency", stacklevel=stacklevel)

    def soft(self, hz):
        """Why the iteration is slow and what helps, as far as the solid's shear wavelength tells: each region of each
        body is compared with its own size."""
        tets, nodes = self.linear.tets, self.linear.nodes
        pairs = sp.coo_matrix((np.ones(3 * len(tets)), (np.repeat(tets[:, 0], 3), tets[:, 1:].ravel())),
                              shape=(len(nodes),) * 2)
        body = connected_components(pairs, directed=False)[1][tets[:, 0]]
        region = np.zeros(len(tets), dtype=int) if self.linear.regions is None else self.linear.regions
        parts, part = np.unique(np.stack([body, region]), axis=1, return_inverse=True)
        part, count = part.ravel(), parts.shape[1]
        low, high, speed = np.full((count, 3), np.inf), np.full((count, 3), -np.inf), np.full(count, np.inf)
        corner = nodes[tets]
        np.minimum.at(low, part, corner.min(axis=1))
        np.maximum.at(high, part, corner.max(axis=1))
        np.minimum.at(speed, part, self.shear_speed)
        size = (high - low).max(axis=1)
        n = int(np.argmax(size * hz / speed))
        if self.free.size == 3 * self.num_nodes and speed[n] > RIGID_WAVELENGTHS * size[n] * hz:
            return (f"nothing holds the body and at {hz:.3g} Hz it moves almost rigidly: the rounding of its stiffness hides "
                    "its inertia. Raise the frequency, or hold the body")
        if speed[n] < size[n] * hz:
            where = "the body" if count == 1 else "the part of the solid it is in"
            return (f"the solid's shear wavelength, {speed[n] / hz:.3g} m, is shorter than {where}, {size[n]:.3g} m, so that "
                    "many of its resonances lie close together. More damping of the solid shortens the iteration; a finer "
                    "mesh does not")
        return "the frequency may be close to a lightly damped resonance. Damping of the solid shortens the iteration"

    def load(self, body_force_density, traction):
        linear, quad = self.linear, self.quad
        if quad is None:
            return _elasticity3d.applied_load(linear, self.volumes, body_force_density, traction,
                                              complex_amplitude=True).ravel()[self.free]
        force = np.zeros((quad.num_nodes, 3), dtype=complex)
        if body_force_density is not None:
            body = _elasticity3d.load_vector(body_force_density, "body_force_density", complex_amplitude=True)
            np.add.at(force, quad.tets, self.volumes[:, None, None] * P2_UNIT_MASS.sum(axis=1)[None, :, None] * body)
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to Cartesian vectors")
            for tag, value in traction.items():
                faces, area = _elasticity3d.traction_geometry(linear, tag)
                if callable(value):
                    raise ValueError("traction callbacks are not taken by harmonic solves; give constant amplitudes")
                vector = _elasticity3d.load_vector(value, "traction", complex_amplitude=True)
                np.add.at(force, quad.lift_faces(faces), area[:, None, None] * P2_FACE_LOAD[None, :, None] * vector)
        return force.ravel()[self.free]

    def factor(self, omega, alpha, beta, hz, spring=None):
        """A function that solves the solid, scaled as solve_structural_harmonic_3d scales it; ``spring`` (T,) adds a
        normal force ``spring`` times the mean normal displacement on every wet triangle."""
        k_weight, m_weight = 1.0 - 1j * omega * beta, -omega * omega - 1j * omega * alpha
        dynamic = k_weight * self.stiffness + m_weight * self.mass
        if spring is not None:
            dynamic = dynamic + self.normal.T @ sp.diags(spring) @ self.normal
        diagonal = abs(k_weight) * self.stiffness.diagonal() + abs(m_weight) * self.mass.diagonal()
        if not np.all(np.isfinite(diagonal) & (diagonal > 0)):
            raise ValueError(f"nonfinite or degenerate structural dynamic stiffness at {hz:g} Hz")
        scale = 1.0 / np.sqrt(diagonal)
        scaling = sp.diags(scale)
        try:
            # the pattern is symmetric; small pivots off the diagonal are kept for the indefinite matrix
            factor = splu((scaling @ dynamic @ scaling).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01,
                          options={"SymmetricMode": True})
        except RuntimeError as exc:
            raise ValueError(f"singular structural dynamic stiffness at {hz:g} Hz") from exc

        def solve(force, refine=False):
            u = scale * factor.solve(scale * force)
            return u + scale * factor.solve(scale * (force - dynamic @ u)) if refine else u
        return solve


def _solve_one(solid, force, hz, rho, c, alpha, beta, wave, loading, quadrature, dissipation=True):
    omega = 2.0 * np.pi * hz
    k = omega / c
    surface, geometry = solid.surface, solid.surface.geometry
    fluid = FluidImpedance(geometry, k, quadrature, dissipation)
    weight = rho * omega * omega
    # The solid alone is singular at its resonances in a vacuum, where the coupled problem is not. Each wet triangle's
    # force in a spherical wave, p = q/(i k - 1/a), is factored with it; the iteration carries the rest of the fluid's.
    local = geometry.area / (1j * k - 1.0 / geometry.equivalent_radius) if loading else None
    solve = solid.factor(omega, alpha, beta, hz, weight * local if loading else None)
    held = np.zeros(surface.num_nodes, dtype=complex)
    if wave is not None:
        held = fluid.blocked(incident_load(geometry, k, fluid.alpha, wave))
    driving = force - solid.normal.T @ (fluid.gather @ held)
    start = solve(driving, refine=True)
    normal = solid.normal @ start
    count, residual = 0, 0.0
    if loading and np.any(normal):
        def apply(x, refine=False):
            rest = fluid.force(weight * x)[0] - local * weight * x
            return x + solid.normal @ solve(solid.normal.T @ rest, refine)

        # the second pass removes the factor's own rounding: the powers rest on small differences of large forces
        first, normal = normal, np.zeros_like(normal)
        left = first
        for tolerance in _TOLERANCES:
            step, steps = gmres(apply, lambda x: x, left, tolerance, _RESTART, _CAP)
            normal, count = normal + step, count + steps
            left = first - apply(normal, refine=True)
        residual = float(np.linalg.norm(left) / np.linalg.norm(first))
        if not residual <= _ACCEPTED:
            raise ValueError(f"the fluid-solid iteration did not converge at {hz:g} Hz: {count} iterations, relative "
                             f"residual {residual:.1e}; {solid.soft(hz)}")
    derivative = weight * normal                                            # dp/dn into the fluid
    forced, raw = fluid.force(derivative)
    displacement = solve(driving - solid.normal.T @ (forced - local * derivative), refine=True) if loading else start
    radiated = fluid.pressure(derivative)
    pressure = radiated + held
    amplitude = fluid.amplitude(radiated, derivative)
    own = float(np.sum(fluid.weights * np.abs(amplitude) ** 2)) / (2.0 * rho * c)
    outward = 1j * omega * normal                                    # positive leaves the fluid, as in the registry
    work = surface_power(surface, held, outward) if wave is not None else 0.0
    velocity = -1j * omega * displacement
    fed = 0.5 * float(np.vdot(velocity, force).real)
    lost = 0.5 * omega * omega * float((beta * np.vdot(displacement, solid.stiffness @ displacement)
                                        + alpha * np.vdot(displacement, solid.mass @ displacement)).real)
    size = abs(fed) + lost + own + abs(work)
    balance = (fed - lost - own - work) / size if size else 0.0
    norm = float(np.linalg.norm(forced))
    correction = float(np.linalg.norm(forced - raw)) / norm if norm else 0.0
    exterior = AcousticExterior3DResult(surface, hz, rho, c, wave, readonly_copy(pressure), readonly_copy(outward),
                                        own + work, readonly_copy(derivative))
    return displacement, exterior, fed, lost, own + work, balance, correction, count, residual


def solve_vibroacoustic_exterior_3d(mesh, *, frequency, mass_density, youngs_modulus, poisson_ratio, fluid_mass_density,
                                    speed_of_sound, prescribed_displacement=None, body_force_density=None,
                                    traction=None, mass_proportional_damping_coefficient=None,
                                    stiffness_proportional_damping_coefficient=None, incident=None, fluid_loading=True,
                                    memory_limit=4 * 2 ** 30):
    """The forced vibration of the solid ``mesh`` in an unbounded fluid, and the sound around it.

    frequency: Hz, a positive number or a 1D array. mass_density (kg/m^3), youngs_modulus (Pa) and poisson_ratio of the
    solid: scalars or {region name: value}. fluid_mass_density (kg/m^3) and speed_of_sound (m/s) of the fluid.
    prescribed_displacement: {(node, component): 0}, none needed, since inertia holds a free body.
    body_force_density: (3,) complex N/m^3. traction: {face tag: (3,) complex Pa}, on any face.
    The damping coefficients alpha (1/s) and beta (s) are those of solve_structural_harmonic_3d.
    incident: a PlaneWave of galerkin.acoustics3d_boundary.
    fluid_loading: False leaves out the force of the radiated sound on the solid (one-way coupling): the solid moves as
    in a vacuum, under its loads and the incident wave's pressure on the body held rigid, and then radiates.
    memory_limit: bytes, compared with the estimate of the fluid's dense matrices, about 48 bytes per pair of wet nodes,
    before they are allocated; a larger problem raises MemoryError. The solid's sparse factor is not in it.

    Returns VibroacousticExterior3DResult. Use a QuadraticMesh3D where the solid bends: P1 is far too stiff there.
    Warns as solve_acoustic_exterior_3d does; when a tetrahedron's longest edge exceeds a sixth (P1) or a third (P2) of
    the solid's shear wavelength; and when dissipation_correction exceeds 0.1 or the iteration 100 steps.
    """
    for name, value in (("frequency", frequency), ("mass_density", mass_density), ("youngs_modulus", youngs_modulus),
                        ("poisson_ratio", poisson_ratio), ("fluid_mass_density", fluid_mass_density),
                        ("speed_of_sound", speed_of_sound), ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)):
        refuse_text(name, value)
    frequencies = np.atleast_1d(real_array(frequency, "frequency"))
    if frequencies.ndim != 1 or not frequencies.size or not np.all(np.isfinite(frequencies) & (frequencies > 0)):
        raise ValueError("frequency must be a positive number or a nonempty 1D array of positive frequencies in Hz")
    rho = positive_real(fluid_mass_density, "fluid_mass_density")
    c = positive_real(speed_of_sound, "speed_of_sound")
    limit = positive_real(memory_limit, "memory_limit")
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient,
                                       "stiffness_proportional_damping_coefficient")
    if incident is not None and not isinstance(incident, PlaneWave):
        raise TypeError("incident must be a PlaneWave or None")
    if not isinstance(fluid_loading, (bool, np.bool_)):
        raise TypeError("fluid_loading must be True or False")
    solid = _Solid(mesh, mass_density, youngs_modulus, poisson_ratio, prescribed_displacement)
    force = solid.load(body_force_density, traction)
    if incident is None and not np.any(force):
        raise ValueError("nothing to solve: give a traction, a body force or an incident wave")
    top = 2.0 * np.pi * float(frequencies.max()) / c
    needed = workspace_bytes(solid.surface.geometry, top)
    if needed > limit:
        told = told_apart(needed / 2 ** 30, limit / 2 ** 30, spec=".2f")
        raise MemoryError(f"{solid.surface.num_nodes} wet nodes need about {told[0]} GiB for the fluid, over "
                          f"memory_limit = {told[1]} GiB; coarsen the surface, "
                          "lower the highest frequency (it sets the number of far-field directions) or raise memory_limit")
    warn_resolution(solid.surface, top, stacklevel=3)
    solid.warn_resolution(float(frequencies.max()), stacklevel=3)
    rows = [_solve_one(solid, force, float(hz), rho, c, alpha, beta, incident, bool(fluid_loading), elements.DEFAULT)
            for hz in frequencies]
    displacement = np.zeros((len(rows), 3 * solid.num_nodes), dtype=complex)
    for n, row in enumerate(rows):
        displacement[n, solid.free] = row[0]
    fed, lost, radiated, balance, correction, count, residual = (np.array(v) for v in zip(*(row[2:] for row in rows)))
    if np.any(correction > LARGE_CORRECTION):
        warnings.warn(f"the fluid's dissipation from the far field changed its force by up to {correction.max():.0%}: the "
                      "wet surface is too coarse; refine it", stacklevel=2)
    if np.any(count > MANY_ITERATIONS):
        worst = int(np.argmax(count))
        warnings.warn(f"the fluid-solid iteration converged, but took {count[worst]} steps at {frequencies[worst]:g} Hz; "
                      f"{solid.soft(frequencies[worst])}", stacklevel=2)
    return VibroacousticExterior3DResult(
        readonly_copy(frequencies), displacement.reshape(len(rows), -1, 3), solid.surface, readonly_copy(solid.wet_nodes),
        np.array([row[1].acoustic_pressure for row in rows]), tuple(row[1] for row in rows), fed, lost, radiated, balance,
        correction, count, residual)
