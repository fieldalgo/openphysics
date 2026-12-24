# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit finite-strain dynamics of a compressible hyperelastic solid on linear tetrahedra, in SI units.

Total Lagrangian central difference (velocity Verlet) with the row-sum lumped mass, one integration point per
linear tetrahedron and the hyperelastic laws of ``galerkin.hyperelasticity3d`` (Neo-Hookean by default,
Mooney-Rivlin, Ogden). With r(u, t) = f_ext(t) - f_int(u) and mass-proportional damping alpha:

    (1 + alpha dt/4) v_{n+1/2} = (1 - alpha dt/4) v_n       + dt/2 M^-1 r(u_n, t_n)
    u_{n+1} = u_n + dt v_{n+1/2}
    (1 + alpha dt/4) v_{n+1}   = (1 - alpha dt/4) v_{n+1/2} + dt/2 M^-1 r(u_{n+1}, t_{n+1})

The stable step is estimated from the element eigenvalue bound: omega^2 <= max_e lambda_max(K_e(u), M_e) with
K_e the element's current tangent (material and geometric) and M_e its lumped mass, dt_est = 2/omega. See
docs/packages/galerkin/explicit_dynamics3d.md.
"""
import warnings
from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass, field
from math import isfinite
from pathlib import Path
from types import MappingProxyType
from typing import Any

import numpy as np
from scipy import sparse

from . import _elasticity3d, _structural_eigen
from ._finite_strain_j2 import jacobian_excess
from ._finite_strain_j2 import point_update as _implicit_point_update
from ._public import ResultSurface, refuse_text
from ._structural_eigen import LockingWarning
from . import _wave_resolution
from ._wave_resolution import WavelengthWarning
from ._tetra_materials import region_property
from .core.checks import optional_nonnegative_scalar, real_array, refuse_live
from .hyperelasticity3d import (MooneyRivlin, NeoHookean, Ogden, mooney_rivlin_stress, neo_hookean_stress,
                                ogden_stress)
from . import _explicit_plasticity as _xp
from . import _pair_contact
from ._explicit_plasticity import J2Plasticity, LinearHardening, TabularHardening, VoceHardening
from .mesh3d import Mesh3D
from ._wording import told_apart

__all__ = ["ArtificialViscosity", "ContactResolutionWarning", "ContactStepWarning", "EdgeCrossingWarning", "EnergyBalanceWarning", "UndeclaredContactWarning", "ENERGY_BALANCE_LEVEL", "ExplicitDynamics3DResult", "ExplicitDynamicsError", "J2Plasticity",
           "LinearHardening", "RigidPlane3D", "RigidSphere3D", "SurfacePair3D", "TabularHardening", "VoceHardening",
           "LockingWarning", "PairResolutionWarning", "PlasticLockingWarning", "StressHistory", "WavelengthWarning",
           "contact_step_cap", "nodal_average", "solve_explicit_dynamics_3d"]

#: largest supported Poisson ratio (linear tetrahedra lock volumetrically as nu -> 0.5)
MAX_POISSON_RATIO = 0.45
#: contact_penalty_factor above which ContactStepWarning names the cost (the step falls by about sqrt(kappa))
CONTACT_PENALTY_WARNING = 100.0
#: steps between re-estimations of the stable step (also at every output time)
ESTIMATE_INTERVAL = 20
#: EnergyBalanceWarning: the largest |energy_balance_error| over the steps of a run above this fraction of the run's
#: energy scale, the largest stored energy K + W + E_c over its steps (the works are left out: a driven run's |W_ext|
#: grows without bound). An error of a fraction r of it changes the energies, and what follows from them, by about
#: r (review of 2026-12-23, V1); the simcase document kind uses the same
ENERGY_BALANCE_LEVEL = 1e-2
#: part of the energy scale that the strain energy must reach for the check of too stiff elements: a body that all but moves as a rigid one
#: does not depend on them
ELASTIC_PART = 0.1
#: the energy balance is not judged when the run's energy scale is below the strain energy, (lambda + 2 mu)/2 e^2 V
#: over the mesh, of the strain e that rounding of the positions makes, ENERGY_BALANCE_ROUNDING_MARGIN times
#: eps (the largest |coordinate|) / (the smallest element height): a body at rest has error and scale of that size
ENERGY_BALANCE_ROUNDING_MARGIN = 100.0
#: rollbacks allowed in a row when the step used exceeded a later estimate
ROLLBACK_LIMIT = 8
#: the default largest omega_c dt of the contact penalty springs (contact_step_limit)
DEFAULT_CONTACT_STEP_LIMIT = 0.5
#: prescribed components whose histories are looked at for the waves they send
MOTIONS = 12
_CHUNK = 4096
#: elements per batch of the screened stable-step search
_SCREEN = 1024
#: an element whose bound is proved below this part of the largest one found is left out of the stable-step search; the
#: margin covers the rounding of the proof and of the eigenvalue, about 1e-14
_BELOW = 1.0 - 1e-10
_EYE = np.eye(3)
_NONE = np.zeros(0)


def _voigt(sigma):
    """(E, 3, 3) -> (E, 6) in the order xx, yy, zz, yz, xz, xy."""
    return np.stack([sigma[:, 0, 0], sigma[:, 1, 1], sigma[:, 2, 2], sigma[:, 1, 2], sigma[:, 0, 2], sigma[:, 0, 1]],
                    axis=-1)


def _von_mises(voigt):
    """sqrt(3/2 s:s) of stresses (..., 6) in the order xx, yy, zz, yz, xz, xy."""
    xx, yy, zz, yz, xz, xy = np.moveaxis(voigt, -1, 0)
    return np.sqrt(0.5*((xx - yy)**2 + (yy - zz)**2 + (zz - xx)**2) + 3.0*(yz*yz + xz*xz + xy*xy))


@dataclass(frozen=True, eq=False)
class StressHistory:
    """The stress at chosen points at every step a run kept (stress_points=). points (P, 3) are the reference
    positions given, elements (P,) the tetrahedra holding them, time (K,) the steps (s; the start included),
    cauchy_stress (K, P, 6) the Cauchy stress (Pa) of those elements in the order xx, yy, zz, yz, xz, xy (current
    configuration, global axes) and von_mises_stress (K, P) its sqrt(3/2 s:s)."""

    points: np.ndarray
    elements: np.ndarray
    time: np.ndarray
    cauchy_stress: np.ndarray
    von_mises_stress: np.ndarray


def nodal_average(mesh, values):
    """Nodal values (N, ...) of element values (T, ...) by the volume-weighted mean of the tetrahedra around each
    node (Mesh3D; values such as cauchy_stress[s] or von_mises_stress[s] of an ExplicitDynamics3DResult). This is
    smoothing, not recovery: exact for a homogeneous field, first order otherwise, and one-sided at a surface,
    where the largest stress usually is."""
    values = np.asarray(values, dtype=float)
    if values.shape[:1] != (mesh.num_tets,):
        raise ValueError(f"values must have one row per tetrahedron ({mesh.num_tets}), got shape {values.shape}")
    _, volumes = _elasticity3d.element_geometry(mesh)
    weight = np.zeros(mesh.num_nodes)
    np.add.at(weight, mesh.tets, np.repeat(volumes[:, None], 4, axis=1))
    out = np.zeros((mesh.num_nodes,) + values.shape[1:])
    flat = (volumes.reshape((-1,) + (1,)*(values.ndim - 1))*values)
    for a in range(4):
        np.add.at(out, mesh.tets[:, a], flat)
    return out/np.where(weight > 0, weight, 1.0).reshape((-1,) + (1,)*(values.ndim - 1))


def _elements_holding(mesh, points):
    """The tetrahedron (P,) holding each reference point (P, 3); a point in none is refused."""
    refuse_text("stress_points", points)
    refuse_live(points, "stress_points")
    p = real_array(points, "stress_points")
    if p.ndim != 2 or p.shape[1] != 3 or not len(p):
        raise ValueError(f"stress_points must be a (P, 3) array of reference positions, got shape {p.shape}")
    x = mesh.nodes[mesh.tets]
    m = np.stack([x[:, 1] - x[:, 0], x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]], axis=2)
    inverse = np.linalg.inv(m)
    out = []
    for k, q in enumerate(p):
        lam = np.einsum("tij,tj->ti", inverse, q - x[:, 0])
        bary = np.concatenate([1.0 - lam.sum(axis=1, keepdims=True), lam], axis=1)
        hold = np.flatnonzero(np.all(bary >= -1e-12, axis=1))
        if not hold.size:
            raise ValueError(f"stress_points[{k}] = {q.tolist()} lies in no tetrahedron of the mesh")
        out.append(int(hold[0]))
    return np.array(out, dtype=np.int64)


class ExplicitDynamicsError(RuntimeError):
    """An explicit run that cannot continue: an inverted element, or a step above the stable estimate.

    result is the ExplicitDynamics3DResult of the output times reached, with the last valid state appended as
    its final entry when that state is later than the last output time (result.time[-1] is then the time of the
    last valid state); element is the inverted tetrahedron, or None when the step was refused.
    """

    def __init__(self, message, *, result, element=None):
        super().__init__(message)
        self.result, self.element = result, element


@dataclass(frozen=True, eq=False)
class ExplicitDynamics3DResult(ResultSurface):
    """The state at each output time, with the energy and momentum records.

    displacement and velocity are (S, N, 3). Energies (J) are (S,): kinetic_energy (1/2 v^T M v), strain_energy
    (sum V W(F)), external_work (applied loads and reactions on prescribed components, trapezoidal in time),
    dissipated_energy (mass-proportional damping), and energy_balance_error = K + W + E_c - W_ext - W_s + D + D_f -
    (K + W + E_c)(t0) with the contact terms below (zero without contact). linear_momentum (kg m/s) and
    angular_momentum (kg m^2/s, about the origin, in the current configuration) are (S, 3); impulse (N s) is the
    accumulated impulse of the applied, reaction and contact forces, without the damping forces, so it equals the
    change of linear_momentum only without damping. stable_time_step is the estimate at each output and
    time_step the step of the last step before it (s). reaction_force (S, N, 3) holds the force (N) the
    prescribed components exert at each output time (zero elsewhere): M a - (f_ext - f_int) there, a from the
    last half-step. step_count counts the steps taken and rollback_count the returns to a checked state.

    With model=J2Plasticity, plastic_dissipated_energy (S,) is the accumulated plastic work (J; all of it counts
    as dissipated), equivalent_plastic_strain (S, T) the accumulated equivalent plastic strain per tetrahedron and
    pressure (S, T) its Cauchy mean stress (Pa, tension positive; the element's mean nodal value with
    nodal_volume). Without plasticity they are zeros (S,) and empty (S, 0) arrays.

    interpolated (S,) marks the outputs that fall between two steps of the integrator: they are post-processed
    states, not states of the integrator. Their displacement and velocity are the cubic Hermite interpolation of
    the two bracketing steps (fourth order in the step for u, third for v; prescribed displacements take their
    history); their kinetic and strain energies and momenta are those of that state, while external_work,
    dissipated_energy, impulse, reaction_force and energy_balance_error are interpolated linearly between the two
    steps, so energy_balance_error at an interpolated output lies between two values of the integrator's own.

    With stress_output=True, cauchy_stress (S, T, 6) is the Cauchy (true) stress (Pa) of each tetrahedron in the
    current configuration on the global axes, in the order xx, yy, zz, yz, xz, xy, and von_mises_stress (S, T) its
    sqrt(3/2 s:s). A linear tetrahedron has one integration point: the value is the element's. With J2Plasticity it
    is tau/J of the return (the model's yield stress is a Kirchhoff stress, so in compression the Cauchy von Mises
    lies above it by 1/J), the mean stress the nodal-volume pressure. Neither holds the bulk viscosity's pressure
    nor the damping. At an interpolated output the tensor is interpolated linearly between the two steps and the von
    Mises stress taken from it. equivalent_plastic_strain is then given for elastic runs too (zeros). Without
    stress_output both are (S, 0, 6) and (S, 0). nodal_average(mesh, values) gives nodal values by smoothing.
    stress_history (with stress_points) holds the stress at chosen points at every step kept: StressHistory.

    With contact: contact_force (S, N, 3) is the force (N) of the rigid surfaces on each node, contact_energy E_c
    (J) the energy of the closed penalty springs, frictional_dissipated_energy D_f (J) the work of the tangential
    forces on the relative slip, rigid_surface_work W_s (J) the work of the moving surfaces on the body, and
    minimum_gap (m) the smallest gap of the contact nodes (negative while one penetrates; NaN without contact).
    contact_step_limited marks the outputs whose last step was set by the contact step cap, and
    contact_step_product is omega_c dt of that step.
    contact_impulse (S, 3) is the accumulated impulse (N s) of the contact forces alone, trapezoidal per step:
    its change over a time divided by that time is the mean contact force, which the sampled contact_force (it
    chatters at the penalty frequency) is not.
    """

    time: np.ndarray
    displacement: np.ndarray
    velocity: np.ndarray
    kinetic_energy: np.ndarray
    strain_energy: np.ndarray
    external_work: np.ndarray
    dissipated_energy: np.ndarray
    energy_balance_error: np.ndarray
    linear_momentum: np.ndarray
    angular_momentum: np.ndarray
    impulse: np.ndarray
    stable_time_step: np.ndarray
    time_step: np.ndarray
    reaction_force: np.ndarray
    interpolated: np.ndarray
    contact_force: np.ndarray
    contact_energy: np.ndarray
    frictional_dissipated_energy: np.ndarray
    rigid_surface_work: np.ndarray
    minimum_gap: np.ndarray
    plastic_dissipated_energy: np.ndarray
    viscous_dissipated_energy: np.ndarray
    equivalent_plastic_strain: np.ndarray
    pressure: np.ndarray
    contact_step_limited: np.ndarray
    contact_step_product: np.ndarray
    contact_frequency: np.ndarray
    contact_impulse: np.ndarray
    largest_energy_balance_error: float
    largest_energy_balance_error_time: float
    energy_scale: float
    energy_balance_status: str
    step_count: int
    rollback_count: int
    cauchy_stress: np.ndarray = field(default_factory=lambda: np.zeros((0, 0, 6)))
    von_mises_stress: np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))
    stress_history: "StressHistory | None" = None

    BASIS = "3d"
    UNITS = MappingProxyType({
        "time": "s", "displacement": "m", "velocity": "m/s", "kinetic_energy": "J", "strain_energy": "J",
        "external_work": "J", "dissipated_energy": "J", "energy_balance_error": "J",
        "linear_momentum": "kg m/s", "angular_momentum": "kg m^2/s", "impulse": "N s", "stable_time_step": "s",
        "time_step": "s", "reaction_force": "N", "contact_force": "N", "contact_energy": "J",
        "frictional_dissipated_energy": "J", "rigid_surface_work": "J", "minimum_gap": "m",
        "plastic_dissipated_energy": "J", "viscous_dissipated_energy": "J", "equivalent_plastic_strain": "1",
        "pressure": "Pa", "cauchy_stress": "Pa", "von_mises_stress": "Pa",
        "contact_step_product": "1", "contact_frequency": "rad/s", "contact_impulse": "N s",
        "largest_energy_balance_error": "J",
        "largest_energy_balance_error_time": "s", "energy_scale": "J"})



def _point(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    out = real_array(value, name)
    if out.shape != (3,) or not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be a finite vector of three components")
    return out.astype(float)


def _friction(value):
    refuse_text("friction_coefficient", value)
    refuse_live(value, "friction_coefficient")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
            or not np.isfinite(value) or value < 0:
        raise ValueError("friction_coefficient must be a finite number >= 0")
    return float(value)


def _displacement_history(value, name):
    """The translation of a rigid surface: None, a (3,) vector in m, or a callable t -> (3,) in m."""
    if value is None:
        return lambda t: np.zeros(3)
    if callable(value):
        def history(t, value=value):
            out = value(float(t))
            refuse_text(name, out)
            refuse_live(out, name)
            out = np.asarray(out, dtype=float) if not isinstance(out, (bool, np.bool_)) else None
            if out is None or out.shape != (3,) or not np.all(np.isfinite(out)):
                raise ValueError(f"{name} must return a finite vector of three components in m")
            return out
        return history
    shift = _point(value, name)
    return lambda t, shift=shift: shift


@dataclass(frozen=True)
class RigidPlane3D:
    """A rigid plane through point (3,) m with normal (3,) toward the body, translated by displacement.

    displacement is None, a (3,) vector in m or a callable t -> (3,) in m; friction_coefficient is Coulomb's mu
    (0, the default, is frictionless). The body is on the side the normal points to: gap = (x - p - d(t)) . n.
    """
    point: Any
    normal: Any
    _: KW_ONLY
    displacement: Any = None
    friction_coefficient: float = 0.0

    def __post_init__(self):
        point = _point(self.point, "point")
        normal = _point(self.normal, "normal")
        length = float(np.linalg.norm(normal))
        if not length > 0:
            raise ValueError("RigidPlane3D normal must not be zero")
        refuse_text("displacement", self.displacement)
        refuse_live(self.displacement, "displacement")
        object.__setattr__(self, "point", point)
        object.__setattr__(self, "normal", normal/length)
        object.__setattr__(self, "friction_coefficient", _friction(self.friction_coefficient))
        _displacement_history(self.displacement, "displacement")


@dataclass(frozen=True)
class RigidSphere3D:
    """A rigid sphere about center (3,) m with radius= (m), translated by displacement; the body is outside it.

    gap = |x - c - d(t)| - R with the normal (x - c - d(t))/|x - c - d(t)| pointing away from the centre.
    """
    center: Any
    _: KW_ONLY
    radius: float
    displacement: Any = None
    friction_coefficient: float = 0.0

    def __post_init__(self):
        center = _point(self.center, "center")
        refuse_text("radius", self.radius)
        refuse_live(self.radius, "radius")
        if isinstance(self.radius, (bool, np.bool_)) or not isinstance(self.radius, (int, float, np.integer,
                                                                                    np.floating)) \
                or not np.isfinite(self.radius) or not self.radius > 0:
            raise ValueError("RigidSphere3D radius must be a positive finite length in m")
        refuse_text("displacement", self.displacement)
        refuse_live(self.displacement, "displacement")
        object.__setattr__(self, "center", center)
        object.__setattr__(self, "radius", float(self.radius))
        object.__setattr__(self, "friction_coefficient", _friction(self.friction_coefficient))
        _displacement_history(self.displacement, "displacement")


class _CenterReached(Exception):
    def __init__(self, node):
        super().__init__(node)
        self.node = node


def contact_step_cap(omega0_squared, pairs_per_node, *, contact_penalty_factor,
                     contact_step_limit=DEFAULT_CONTACT_STEP_LIMIT):
    """``(omega_c, cap)`` of the contact step cap: omega_c^2 = kappa omega_0^2 max_a p_a, the contact springs' term
    of the stable-step bound (omega_0^2 the element bound at the initial state, 1/s^2; p_a the declared pairs of
    node a), and cap = contact_step_limit / omega_c (s), the largest step the solve takes while contact is declared.
    The cap is infinite when contact_step_limit is None or no node has a pair; omega_c is NaN without pairs.
    contact_penalty_factor and contact_step_limit are keyword-only and refuse text, as in the solve."""
    refuse_text("contact_penalty_factor", contact_penalty_factor)
    refuse_text("contact_step_limit", contact_step_limit)
    if not pairs_per_node:
        return float("nan"), float("inf")
    omega_c = float(np.sqrt(float(contact_penalty_factor)*float(omega0_squared)*int(pairs_per_node)))
    cap = float("inf") if contact_step_limit is None else float(contact_step_limit)/omega_c
    return omega_c, cap
@dataclass(frozen=True)
class SurfacePair3D:
    """Contact between two exterior face tags of the mesh, which belong to different bodies (or regions).

    Declared as contact={("tag_a", "tag_b"): SurfacePair3D(...)}. friction_coefficient is Coulomb's mu (0, the
    default, is frictionless). Two-pass penalty node-to-face contact at half weight per pass: the nodes of each tag
    against the triangles of the other, the springs kappa omega_0^2 (m/A)_min A_s / 2 (A_s the node's tributary
    area, (m/A)_min the smallest lumped mass per tributary area of both tags). A tag paired with itself, or two tags
    of one connected body (tags that share a node are), is self-contact on that tag (or their union): each
    node against the triangles of the tag it looks toward, at half weight, paired only where it is inside the body
    (galerkin._pair_contact).
    """
    _: KW_ONLY
    friction_coefficient: float = 0.0

    def __post_init__(self):
        object.__setattr__(self, "friction_coefficient", _friction(self.friction_coefficient))


@dataclass(frozen=True)
class ArtificialViscosity:
    """Bulk (artificial) viscosity for shocks, off unless given: solve_explicit_dynamics_3d(artificial_viscosity=
    ArtificialViscosity()). Per element, from the volumetric strain rate of the step d = Delta ln J / Delta t, a
    pressure q = rho0/J l (C_q^2 l d^2 - C_l c d) in compression (d < 0; q = 0 otherwise), l the element's smallest
    current height and c its dilatational wave speed sqrt((lambda + 2 mu)/rho0), added as -q J F^-T to the first Piola
    stress at the next force evaluation. Its work is dissipated (viscous_dissipated_energy). The step is cut by the
    damping of the highest mode: (2/omega)(sqrt(1 + xi^2) - xi), xi = C_l + 2 C_q^2 l |d| / c. C_l =
    linear_bulk_viscosity_coefficient (default 0.06), C_q = quadratic_bulk_viscosity_coefficient (default 1.2), both
    dimensionless, finite and >= 0; text and live values are refused."""
    _: KW_ONLY
    linear_bulk_viscosity_coefficient: Any = 0.06
    quadratic_bulk_viscosity_coefficient: Any = 1.2

    def __post_init__(self):
        for name in ("linear_bulk_viscosity_coefficient", "quadratic_bulk_viscosity_coefficient"):
            value = getattr(self, name)
            refuse_text(name, value)
            refuse_live(value, name)
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
                    or not np.isfinite(value) or value < 0:
                raise ValueError(f"ArtificialViscosity {name} must be a finite number >= 0")
            object.__setattr__(self, name, float(value))


class _Viscosity:
    """The bulk viscosity of a body: the viscous nodal force of a step and the damping ratio of the step bound."""

    def __init__(self, body, record):
        self.body = body
        body.keep_kinematics = True
        self.c_l = record.linear_bulk_viscosity_coefficient
        self.c_q = record.quadratic_bulk_viscosity_coefficient
        self.wave = np.sqrt((body.lame + 2.0*body.shear)/body.density)
        # the reference area vectors A0 N0 of each element's four faces (T, 4, 3): the current ones are cof F A0 N0
        x = body.nodes[body.tets]
        faces = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))
        self.area0 = np.ascontiguousarray(np.stack(
            [0.5*np.cross(x[:, q] - x[:, p], x[:, r] - x[:, p]) for p, q, r in faces]).transpose(0, 2, 1))  # (4, 3, T)
        self._last = None

    def step(self, u0, u1, dt):
        """(nodal force (3 N,), xi) of the step u0 -> u1 (both (N, 3)): the force at u1 from the step's rate. Called
        right after body.internal(u1), whose (cof F, J) it uses."""
        b = self.body
        cof, j1 = b.kinematics
        if self._last is not None and np.array_equal(self._last[0], u0):
            j0 = self._last[1]
        else:
            j0 = _cofactor(_EYE + np.matmul(np.swapaxes(u0[b.tets], 1, 2), b.gradients))[1]
        self._last = (u1.copy(), j1)
        d = (np.log(j1) - np.log(j0))/dt
        compress = d < 0
        if not compress.any():
            return np.zeros(3*len(b.nodes)), self.c_l
        # the smallest current height: 3 V / the largest face area, V = J V0 and the face areas cof F A0 N0 (Nanson),
        # written out by components on T-long arrays
        k = cof.reshape(-1, 9).T.copy()
        largest = None
        for ax, ay, az in self.area0:
            square = 0.0
            for i in range(3):
                a = k[3*i]*ax + k[3*i + 1]*ay + k[3*i + 2]*az
                square = square + a*a
            largest = square if largest is None else np.maximum(largest, square)
        length = 3.0*j1*b.volumes/np.maximum(np.sqrt(largest), 1e-300)
        # only the elements in compression carry a pressure
        d = np.where(compress, d, 0.0)
        q = b.density/j1*length*(self.c_q**2*length*d*d - self.c_l*self.wave*d)
        xi = float(np.max(self.c_l + 2.0*self.c_q**2*length*np.abs(d)/self.wave))
        local = np.matmul(-(q*b.volumes)[:, None, None]*cof, b.gradients_t)     # V0 (-q J F^-T) g = -q V0 cof g
        return (b.scatter @ np.swapaxes(local, 1, 2).reshape(-1, 3)).ravel(), xi


def _viscous_factor(xi):
    """The step factor of a highest mode damped at ratio xi: sqrt(1 + xi^2) - xi."""
    return float(np.sqrt(1.0 + xi*xi) - xi)


#: a curved contact patch with fewer formed nodes than this (about five across) is too coarse for its stiffness
PATCH_NODES = 20
#: the angle (rad) the reference normals of a patch's nodes must span for it to count as curved (a flat face spans 0;
#: a Hertz patch about a/R): a rigid sphere is always curved
PATCH_CURVATURE = 0.01


class ContactResolutionWarning(UserWarning):
    """A curved contact resolved by too few nodes: at its largest force a rigid surface's contact patch, or a pair's
    (PairResolutionWarning), has fewer than PATCH_NODES formed nodes (and face points) and is curved: a rigid sphere,
    or reference normals of its nodes spanning more than PATCH_CURVATURE. Such a patch is far stiffer than the
    continuum (a Hertz contact with three cells inside its radius: peak force +21 %, contact time -18 %); refine the
    faces where they touch. A flat contact is silent at any size."""


class PairResolutionWarning(ContactResolutionWarning):
    """ContactResolutionWarning of a declared pair of face tags (SurfacePair3D)."""


def _patch(depths, normals, spans, sphere=False):
    """(N, curved) of a contact patch: the number of its formed points (depth > 0) and whether it is curved: a
    sphere, a formed node whose incident faces bend by more than PATCH_CURVATURE/2, or reference normals of the formed
    nodes spanning more than PATCH_CURVATURE (all in the reference configuration)."""
    formed = np.asarray(depths, dtype=float) > 0
    n = int(np.count_nonzero(formed))
    if sphere:
        return n, True
    if not n:
        return 0, False
    if float(np.max(np.asarray(spans)[formed])) > PATCH_CURVATURE/2:
        return n, True
    v = np.asarray(normals)[formed]
    v = v[np.linalg.norm(v, axis=1) > 0]
    if len(v) < 2:
        return n, False
    mean = v.sum(axis=0)
    mean /= max(float(np.linalg.norm(mean)), 1e-300)
    spread = float(np.arccos(np.clip(np.min(v @ mean), -1.0, 1.0)))
    return n, spread > PATCH_CURVATURE/2


def _coarse_patch(n, curved):
    return 0 < n < PATCH_NODES and curved


def _conforming(slave_normals, other_normals):
    """Whether every formed node's reference normal is antiparallel to the other side's normal within
    PATCH_CURVATURE (rows of nonzero normals only): flat faces pressed face to face. A body landing on its edge or
    corner is not conforming."""
    a, b = np.asarray(slave_normals), np.asarray(other_normals)
    keep = (np.linalg.norm(a, axis=1) > 0) & (np.linalg.norm(b, axis=1) > 0)
    if not keep.any():
        return True
    cos = -np.einsum("ki,ki->k", a[keep], b[keep])
    return bool(np.all(cos >= np.cos(PATCH_CURVATURE)))


def _patch_peaks(peaks, touch, faces_on, pairs, pstate, t):
    """The patch of each rigid surface and declared pair at its largest total normal force so far:
    {key: (force, N, curved, t)}. A new dict, so that a checkpoint keeps the old one."""
    out = dict(peaks)

    def offer(key, force, depths, normals, spans, sphere=False):
        if force > 0 and force > out.get(key, (0.0,))[0]:
            out[key] = (force, *_patch(depths, normals, spans, sphere), t)
    if touch is not None and getattr(touch, "last_depth", None) is not None:
        for s in range(len(touch.surfaces)):
            on = touch.surface == s
            depths = touch.last_depth[on]
            normals, spans = touch.ref_normal[on], touch.ref_span[on]
            force = float(np.sum(touch.k[on]*depths))
            if faces_on and s in getattr(touch, "last_face", {}):
                extra, extra_force = touch.last_face[s]
                depths, force = np.concatenate([depths, extra]), force + extra_force
                normals = np.concatenate([normals, np.zeros((len(extra), 3))])
                spans = np.concatenate([spans, np.zeros(len(extra))])
            sphere = isinstance(touch.surfaces[s], RigidSphere3D)
            formed_nodes = touch.last_depth[on] > 0
            # a plane pressed by a face it is not parallel to (an edge or a corner) is concentrated as a curved one
            tilted = (not sphere and formed_nodes.any()
                      and not _conforming(touch.ref_normal[on][formed_nodes], touch.normal[on][formed_nodes]))
            offer(("surface", s), force, depths, normals, spans, sphere or tilted)
    if pairs is not None and pstate is not None:
        formed = pstate["status"] == _pair_contact.PAIRED
        depth = np.where(formed, -pstate["gap"], 0.0)
        for p in range(len(pairs.passes)//2):
            # the smaller nonzero formed patch of the pair's two passes (a pass with no formed node does not hide the
            # other: a coarse ball on a plate forms its pairs in one pass only)
            sides = [pairs.slices[2*p], pairs.slices[2*p + 1]]
            counts = [int(np.count_nonzero(formed[sl])) for sl in sides]
            nonzero = [c for c in counts if c > 0]
            n_pick = min(nonzero) if nonzero else 0
            springs = pstate["k"] if "k" in pstate else pairs.k
            force = float(sum(np.sum(springs[sl]*depth[sl]) for sl in sides))
            # curved if either side's formed nodes are, or if the faces do not press face to face (an edge or a
            # corner on a face): the slave nodes' reference normals against their master faces' reference normals
            curved = any(_patch(depth[sl], pairs.slot_normal[sl], pairs.slot_span[sl])[1] for sl in sides)
            for sl in sides:
                on = formed[sl]
                if curved or not on.any():
                    continue
                tri = pstate["masters"][sl][on]
                xr = pairs.nodes_ref
                cross = np.cross(xr[tri[:, 1]] - xr[tri[:, 0]], xr[tri[:, 2]] - xr[tri[:, 0]])
                face_n = cross/np.maximum(np.linalg.norm(cross, axis=1), 1e-300)[:, None]
                curved = not _conforming(pairs.slot_normal[sl][on], face_n)
            if force > 0 and force > out.get(("pair", p), (0.0,))[0]:
                out[("pair", p)] = (force, n_pick, curved, t)
    return out


def _warn_crossings(times, counts, pairs):
    """One EdgeCrossingWarning per declared pair whose edges passed through the other tag's faces at an output."""
    by_pair = {}
    for t, row in zip(times, counts):
        for (slave, master), k in zip(pairs.passes, row):
            if k:
                key = tuple(sorted((slave, master)))
                first, most = by_pair.get(key, (t, 0))
                by_pair[key] = (first, max(most, k))
    for (a, b), (first, most) in by_pair.items():
        what = (f"edges of the self-contact tag {a!r} pass through its body's faces" if a == b else
                f"edges of the pair ({a!r}, {b!r}) pass through the other body's faces")
        warnings.warn(f"{what} with no node in contact, "
                      f"first at the output t = {first:.9g} s, up to {most} edge(s) at an output: the bodies pass "
                      "through each other between their nodes (node-to-face contact does not see edge-to-edge "
                      "crossings); refine the faces so that nodes fall inside the overlap", EdgeCrossingWarning,
                      stacklevel=4)


def _warn_coarse_patches(peaks, touch, pairs):
    """ContactResolutionWarning (PairResolutionWarning for pairs) once for each coarse curved patch at its peak."""
    for key in sorted(peaks, key=str):
        force, n, curved, t = peaks[key]
        if not _coarse_patch(n, curved):
            continue
        advice = ("a curved contact resolved by fewer than about five nodes across is too stiff (a Hertz contact with "
                  "three cells inside its radius: peak force +21 %, contact time -18 %); refine the faces where they "
                  "touch, to about 10 cells across the contact radius for 5 % on the peak force")
        if key[0] == "surface":
            s = key[1]
            kind = "sphere" if isinstance(touch.surfaces[s], RigidSphere3D) else "plane"
            warnings.warn(f"the contact patch of rigid surface {s} ({kind}) on contact[{touch.surface_tag[s]!r}] is "
                          f"below about five nodes across: {n} formed nodes and face points at its largest force "
                          f"(t = {t:.9g} s); {advice}",
                          ContactResolutionWarning, stacklevel=4)
        else:
            a, b = pairs.passes[2*key[1]]
            what = f"the self-contact tag {a!r}" if a == b else f"the pair ({a!r}, {b!r})"
            warnings.warn(f"the contact patch of {what} has {n} formed nodes at its largest force "
                          f"(t = {t:.9g} s): {advice}",
                          PairResolutionWarning, stacklevel=4)


class EnergyBalanceWarning(UserWarning):
    """The energy balance of a run is off: its largest |energy_balance_error| over the steps is above
    ENERGY_BALANCE_LEVEL of the run's energy scale (the largest stored energy K + W + E_c over the steps)."""


class EdgeCrossingWarning(UserWarning):
    """Edges of one tag of a declared pair pass through faces of the other with no formed pair at either end: the
    bodies pass through each other between their nodes, which node-to-face contact does not see (checked at the
    output times)."""


class UndeclaredContactWarning(UserWarning):
    """A node of one body lies in another body, deeper below its surface than DEPTH of the nearest face's reference
    length (more than it did at the start), with no formed pair holding it there: contact that nobody declared gives
    no force, so the bodies pass through each other (registration UW; checked at every step). Also given once when
    the bodies overlap at the start by more than that. Attributes: bodies (the two names), node, depth and limit (m),
    time (s; the step of the first detection, or the start), start (True for the starting overlap)."""


def _overlap_warning(message, bodies, node, depth, limit, time, start=False):
    """An UndeclaredContactWarning carrying its numbers."""
    w = UndeclaredContactWarning(message)
    w.bodies, w.node, w.depth, w.limit, w.time, w.start = (
        tuple(bodies), int(node), float(depth), float(limit), float(time), bool(start))
    return w


def _body_names(mesh, labels):
    """A name for each connected body, from what the user wrote: its regions, else its face tags, else a node and its
    position."""
    count = int(labels.max()) + 1
    names = []
    regions = getattr(mesh, "regions", None)
    region_names = getattr(mesh, "region_names", None)
    owner = labels[np.asarray(mesh.tets)[:, 0]]
    for b in range(count):
        name = None
        if regions is not None and region_names is not None and len(region_names) > 1:
            here = sorted({region_names[int(r)] for r in np.unique(np.asarray(regions)[owner == b])})
            name = "the body of region" + ("s " if len(here) > 1 else " ") + ", ".join(repr(r) for r in here)
        if name is None:
            tags = sorted(k for k, faces in mesh.tagged_faces.items()
                          if len(faces) and np.all(labels[np.asarray(faces).ravel()] == b))
            if tags:
                name = "the body with face tag" + ("s " if len(tags) > 1 else " ") + ", ".join(repr(k) for k in tags)
        if name is None:
            k = int(np.flatnonzero(labels == b)[0])
            p = mesh.nodes[k]
            name = f"the body holding node {k} at ({p[0]:.6g}, {p[1]:.6g}, {p[2]:.6g}) m"
        names.append(name)
    return names


def _first_overlaps(first, hits, t, labels):
    """first (a tuple of (time, node, body of the node, body, depth, limit), one per pair of bodies) with the hits of
    the step at t added for the pairs of bodies not yet in it."""
    seen = {tuple(sorted((a, b))) for _, _, a, b, _, _ in first}
    out = list(first)
    for k, b, d, lim in sorted(hits, key=lambda h: -(h[2] - h[3])):
        a = int(labels[k])
        key = tuple(sorted((a, b)))
        if key not in seen:
            seen.add(key)
            out.append((float(t), int(k), a, int(b), float(d), float(lim)))
    return tuple(out)


def _warn_overlaps(first, start, names, stacklevel):
    """The UndeclaredContactWarnings of a run: the starting overlap, then one per pair of bodies."""
    if start is not None:
        k, a, b, d, lim, t = start
        warnings.warn(_overlap_warning(
            f"{names[a]} and {names[b]} overlap at the start by {d:.6g} m (node {k}), more than "
            f"{_pair_contact.DEPTH:g} of the nearest face's reference length ({lim:.6g} m), with no pair holding it: "
            "if this overlap is meant (a bar embedded in a block, say), nothing is wrong; a node going deeper than "
            "it was at the start is still named", (names[a], names[b]), k, d, lim, t, start=True),
            stacklevel=stacklevel)
    for t, k, a, b, d, lim in first:
        warnings.warn(_overlap_warning(
            f"{names[a]} passes into {names[b]} where no contact holds it: node {k} is {d:.12g} m below its surface, "
            f"deeper than {_pair_contact.DEPTH:g} of the nearest face's reference length ({lim:.12g} m), first at "
            f"the step t = {t:.12g} s. Contact gives force only between declared face tags, so the bodies pass "
            "through each other there; declare a SurfacePair3D between face tags of both bodies where they can touch "
            "(and check that its faces reach that far). If this overlap is meant (a bar embedded in a block, say), "
            "nothing is wrong", (names[a], names[b]), k, d, lim, t), stacklevel=stacklevel)


class PlasticLockingWarning(UserWarning):
    """J2Plasticity(nodal_volume=False) with plastic flow: the element volume ratio locks linear tetrahedra in
    isochoric flow (the volumetric-locking study of the page; on the Taylor bar a review found a foot spread of
    1.59 mm against 4.18 mm with the nodal volume)."""


class ContactStepWarning(UserWarning):
    """A contact setting that the step does not resolve: a penalty factor far above its default (the contact step cap
    then shrinks the step by sqrt(kappa)), or a rigid surface that moves farther in one step than the shortest edge
    of its contact faces, so it can pass nodes without a force."""


class _Contact:
    """Node-to-surface penalty contact of the declared (node, surface) pairs, with Coulomb friction.

    The normal spring of a pair is k = kappa m_a omega_0^2 (m_a the lumped mass of its node), the stick spring has
    the same stiffness; a node with p declared pairs adds at most p k I to the stiffness, so the stable-step bound
    adds kappa omega_0^2 max_a p_a (Weyl's inequality on M^-1/2 (K + C) M^-1/2).
    """

    def __init__(self, mesh, body, contact, kappa, omega0_sq, prescribed_nodes):
        if not isinstance(contact, Mapping) or not contact:
            raise ValueError("contact must map exterior face tags to RigidPlane3D or RigidSphere3D surfaces "
                             "(or lists of them)")
        nodes, surface_of, shortest = [], [], []
        self.surfaces = []
        self.surface_tag = []
        self.jump_warned = False
        #: the text of the jump warning once given (a resumed run gives it again)
        self.jump_message = None
        self.face_checks = []
        for tag, value in contact.items():
            if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                raise ValueError(f"contact requires a nonempty exterior face tag, got {tag!r}")
            on = np.unique(np.asarray(mesh.tagged_faces[tag]).ravel())
            items = list(value) if isinstance(value, (list, tuple)) else [value]
            if not items:
                raise ValueError(f"contact[{tag!r}] holds no surface")
            faces = np.asarray(mesh.tagged_faces[tag])
            corners = mesh.nodes[faces]
            lengths = np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2)
            edge = float(np.max(lengths))
            for surface in items:
                if not isinstance(surface, (RigidPlane3D, RigidSphere3D)):
                    raise TypeError(f"contact[{tag!r}] must hold RigidPlane3D or RigidSphere3D surfaces")
                if isinstance(surface, RigidSphere3D) and surface.radius < 2*edge:
                    # a sphere smaller than twice the largest edge can enter between the nodes: its faces are
                    # checked too (the closest point of each triangle to the centre)
                    self.face_checks.append((len(self.surfaces), faces))
                nodes.append(on)
                surface_of.append(np.full(len(on), len(self.surfaces)))
                self.surface_tag.append(tag)
                self.surfaces.append(surface)
                shortest.append(float(np.min(lengths)))
        self.node = np.concatenate(nodes)
        self.surface = np.concatenate(surface_of)
        #: per pair, the reference normal of its node on its contact tag, for the patch check
        frames = [_pair_contact.vertex_normals(mesh.tagged_faces[tag], mesh.nodes) for tag in self.surface_tag]
        self.ref_normal = np.concatenate([f[0][on] for f, on in zip(frames, nodes)])
        self.ref_span = np.concatenate([f[1][on] for f, on in zip(frames, nodes)])
        #: per surface, the shortest edge of its contact faces: a surface moving farther in one step can pass nodes
        self.shortest_edge = np.array(shortest)
        # a node with all three components prescribed cannot respond to contact; one with some prescribed
        # components (a symmetry plane) takes the contact force on them into its reaction
        nodes_held, counts = np.unique(np.asarray(prescribed_nodes, dtype=int), return_counts=True)
        held = nodes_held[counts == 3]
        both = np.intersect1d(self.node, held)
        if both.size:
            raise ValueError(f"contact node(s) {', '.join(str(int(k)) for k in both[:10])} have all three components "
                             "prescribed")
        self.multiplicity = int(np.bincount(self.node).max())
        self.k = kappa*body.mass[self.node]*omega0_sq
        self.extra = kappa*omega0_sq*self.multiplicity
        self.reference = body.nodes[self.node]
        self.reference_nodes = body.nodes
        self.mu = np.array([s.friction_coefficient for s in self.surfaces])[self.surface]
        self.sphere = np.array([isinstance(s, RigidSphere3D) for s in self.surfaces])[self.surface]
        self.origin = np.array([s.center if isinstance(s, RigidSphere3D) else s.point
                                for s in self.surfaces])[self.surface]
        self.normal = np.array([np.zeros(3) if isinstance(s, RigidSphere3D) else s.normal
                                for s in self.surfaces])[self.surface]
        self.radius = np.array([s.radius if isinstance(s, RigidSphere3D) else 0.0
                                for s in self.surfaces])[self.surface]
        self.histories = [_displacement_history(s.displacement, f"contact surface {i} displacement")
                          for i, s in enumerate(self.surfaces)]
        self.n = body.n
        # the face checks: per small sphere, its triangles, their edges and the spring of a face point,
        # kappa omega_0^2 times the mean lumped mass of the triangle's nodes
        self.faces = []
        for index, faces in self.face_checks:
            tri = np.asarray(faces, dtype=np.int64)
            edges = np.sort(np.stack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]], axis=1), axis=2).reshape(-1, 2)
            _, edge_id = np.unique(edges, axis=0, return_inverse=True)
            self.faces.append(dict(surface=index, tri=tri, edge_id=edge_id.reshape(-1, 3),
                                   k=kappa*omega0_sq*body.mass[tri].mean(axis=1)))
        self.mass = body.mass

    def surface_shift(self, t):
        """The translations of the surfaces at t, (S, 3)."""
        return np.array([h(t) for h in self.histories])

    def face_step(self, u, shift):
        """Face points of the small spheres at the displacement u (N, 3) and surface translations shift (S, 3).

        A triangle contributes a point where its closest point to the centre is inside the sphere, lies in its
        interior or on an edge (a vertex is the node check's), and none of its vertices is inside (so the node
        check does not hold it already); points on a shared edge count once (the lowest triangle). Frictionless.
        Returns the nodal force (3 N,), the energy, the force on the body per surface (S, 3), the Gershgorin
        omega^2 of the points and the smallest gap (inf if none)."""
        from ._pair_contact import closest_points
        nodal = np.zeros((self.n, 3))
        per_surface = np.zeros((len(self.surfaces), 3))
        energy, omega_sq, least = 0.0, 0.0, np.inf
        x = self.reference_nodes + u
        rows = np.zeros(self.n)
        #: per surface, the depths of its formed face points (for the patch check)
        self.last_face = {}
        for item in self.faces:
            sphere = self.surfaces[item["surface"]]
            centre = sphere.center + shift[item["surface"]]
            tri = item["tri"]
            a, b, c = x[tri[:, 0]], x[tri[:, 1]], x[tri[:, 2]]
            w, feature = closest_points(np.broadcast_to(centre, a.shape), a, b, c)
            xc = w[:, :1]*a + w[:, 1:2]*b + w[:, 2:]*c
            r = xc - centre
            dist = np.linalg.norm(r, axis=1)
            depth = sphere.radius - dist
            vertex_in = np.any(np.linalg.norm(x[tri] - centre, axis=2) < sphere.radius, axis=1)
            active = (depth > 0) & ((feature == 0) | (feature >= 4)) & ~vertex_in & (dist > 0)
            if not active.any():
                continue
            # a point on an edge shared by two triangles counts once: the lowest triangle of that edge
            on_edge = active & (feature >= 4)
            if on_edge.any():
                eid = item["edge_id"][np.arange(len(tri)), np.clip(feature - 4, 0, 2)]
                ids = np.flatnonzero(on_edge)
                order = np.lexsort((ids, eid[ids]))
                first = np.concatenate([[True], eid[ids][order][1:] != eid[ids][order][:-1]])
                drop = np.ones(len(ids), bool)
                drop[order[first]] = False
                active[ids[drop]] = False
            ids = np.flatnonzero(active)
            n = r[ids]/dist[ids, None]
            k = item["k"][ids]
            force = (k*depth[ids])[:, None]*n                       # on the body, away from the centre
            np.add.at(nodal, tri[ids].ravel(), (w[ids][:, :, None]*force[:, None, :]).reshape(-1, 3))
            per_surface[item["surface"]] += force.sum(axis=0)
            depths, total = self.last_face.get(item["surface"], (np.zeros(0), 0.0))
            self.last_face[item["surface"]] = (np.concatenate([depths, depth[ids]]),
                                               total + float(np.sum(k*depth[ids])))
            energy += float(np.sum(0.5*k*depth[ids]**2))
            least = min(least, float(-depth[ids].max()))
            # Gershgorin of the rank-one springs k (phi phi^T) against the lumped masses
            root = np.sqrt(self.mass[tri[ids]])
            scaled = w[ids]/root
            np.add.at(rows, tri[ids].ravel(), (k[:, None]*scaled*scaled.sum(axis=1)[:, None]).ravel())
        if rows.any():
            omega_sq = float(rows.max())
        return nodal.ravel(), energy, per_surface, omega_sq, least

    def shift(self, t):
        """The surface translations at t, per pair (P, 3)."""
        return np.array([h(t) for h in self.histories])[self.surface]

    def geometry(self, u, shift):
        """Gap (P,) and unit normal (P, 3) of every pair for the nodal displacement u (N, 3)."""
        r = self.reference + u[self.node] - self.origin - shift
        plane_gap = np.einsum("pi,pi->p", r, self.normal)
        if not self.sphere.any():
            return plane_gap, self.normal
        length = np.linalg.norm(r, axis=1)
        reached = self.sphere & ~(length > 0)
        if reached.any():
            raise _CenterReached(int(self.node[np.flatnonzero(reached)[0]]))
        safe = np.where(self.sphere, length, 1.0)
        gap = np.where(self.sphere, length - self.radius, plane_gap)
        normal = np.where(self.sphere[:, None], r/safe[:, None], self.normal)
        return gap, normal

    def step(self, u0, u1, shift0, shift1, stick):
        """Pair forces (P, 3), new stick forces, friction dissipation and contact energy of the step u0 -> u1.

        The stick force of the last step is projected on the new tangent plane, loaded by the relative tangential
        increment and returned to the Coulomb cone. The dissipation is the work of the tangential forces on the
        relative motion (trapezoidal in the step, as the integrator applies them) less the change of the stick
        energy: 0 while sticking, mu f_N |slide| in steady sliding; it includes the stick energy a separating pair
        releases and the energy the projection drops on a curved surface.
        """
        gap, normal = self.geometry(u1, shift1)
        active = gap < 0
        k = self.k
        normal_force = np.where(active, -k*gap, 0.0)
        projected = stick - normal*np.einsum("pi,pi->p", stick, normal)[:, None]
        held = np.einsum("pi,pi->p", stick, stick)
        slide = (u1 - u0)[self.node] - (shift1 - shift0)
        slide = slide - normal*np.einsum("pi,pi->p", slide, normal)[:, None]
        trial = projected - k[:, None]*slide
        size = np.sqrt(np.einsum("pi,pi->p", trial, trial))
        limit = self.mu*normal_force
        slipping = size > limit
        scale = np.where(slipping, limit/np.where(size > 0, size, 1.0), 1.0)
        new_stick = np.where(active[:, None], trial*scale[:, None], 0.0)
        # the dissipation of the step from the work the friction force does on the relative slide (trapezoidal, as
        # every other force) less the change of the stick energy: exactly 0 while sticking, mu f_N |slide| in
        # steady sliding, and closing the energy balance when f_N changes from step to step
        relative = (u1 - u0)[self.node] - (shift1 - shift0)
        work = -0.5*np.einsum("pi,pi->p", stick + new_stick, relative)
        stored = (np.einsum("pi,pi->p", new_stick, new_stick) - held)/(2*k)
        dissipated = work - stored
        forces = normal_force[:, None]*normal + new_stick
        #: the penetration of each pair at the end of the step (0 if open), for the patch check
        self.last_depth = np.where(active, -gap, 0.0)
        energy = float(np.sum(0.5*k*np.minimum(gap, 0.0)**2 + np.einsum("pi,pi->p", new_stick, new_stick)/(2*k)))
        return forces, new_stick, float(np.sum(dissipated)), energy, float(np.min(gap))

    def nodal(self, forces):
        out = np.zeros((self.n, 3))
        np.add.at(out, self.node, forces)
        return out.ravel()


def _least_gap(a, b):
    """The smaller of two gaps, NaN meaning none."""
    a = np.inf if a is None or np.isnan(a) else a
    b = np.inf if b is None or np.isnan(b) else b
    return min(a, b)


def _bodies(mesh):
    """The connected part of the mesh (an int label) of each node."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets = np.asarray(mesh.tets)
    rows = np.repeat(tets, 4, axis=1).ravel()
    cols = np.tile(tets, (1, 4)).ravel()
    n = len(mesh.nodes)
    return connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)), directed=False)[1]


def _split_contact(contact, mesh):
    """The rigid-surface entries (str keys), the declared pairs ({(tag_a, tag_b): mu}) and the self-contact tags
    ({name: (faces, mu)}: a tag paired with itself, or the union of two tags of one connected body, named
    "tag_a+tag_b") of contact."""
    if contact is None:
        return None, None, None
    if not isinstance(contact, Mapping) or not contact:
        raise ValueError("contact must map exterior face tags to RigidPlane3D or RigidSphere3D surfaces (or lists of "
                         "them), or pairs of tags (tag_a, tag_b) to SurfacePair3D")
    rigid, declared, selfs, seen = {}, {}, {}, set()
    label = None
    for key, value in contact.items():
        if isinstance(key, tuple):
            if len(key) != 2 or not all(isinstance(k, str) for k in key):
                raise ValueError(f"a contact pair must be a tuple of two face tags, got {key!r}")
            if not isinstance(value, SurfacePair3D):
                raise TypeError(f"contact[{key!r}] must be a SurfacePair3D")
            a, b = key
            for tag in key:
                if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                    raise ValueError(f"contact requires a nonempty exterior face tag, got {tag!r}")
            canonical = tuple(sorted(key))
            if canonical in seen:
                raise ValueError(f"contact pair {key!r} is declared twice")
            seen.add(canonical)
            mu = float(value.friction_coefficient)
            if a == b:
                selfs[a] = (np.asarray(mesh.tagged_faces[a]), mu)
                continue
            if label is None:
                label = _bodies(mesh)
            if np.intersect1d(label[np.asarray(mesh.tagged_faces[a]).ravel()],
                              label[np.asarray(mesh.tagged_faces[b]).ravel()]).size:
                # two tags of one connected body: self-contact on their union
                faces = np.unique(np.concatenate([np.asarray(mesh.tagged_faces[t]) for t in canonical]), axis=0)
                selfs[f"{canonical[0]}+{canonical[1]}"] = (faces, mu)
                continue
            declared[key] = mu
        else:
            rigid[key] = value
    # a face in two self-contact entries would be pressed twice against itself
    names = sorted(selfs)
    for i, p in enumerate(names):
        for q in names[i + 1:]:
            fp = {tuple(f) for f in np.sort(selfs[p][0], axis=1)}
            if any(tuple(f) in fp for f in np.sort(selfs[q][0], axis=1)):
                raise ValueError(f"the self-contact entries {p!r} and {q!r} share faces: declare each face's "
                                 "self-contact once")
    return rigid, declared, selfs


def _stress_function(model):
    """The first Piola stress function of a hyperelastic model (None is neo-Hookean)."""
    if model is None or type(model) is NeoHookean:
        return neo_hookean_stress
    if isinstance(model, MooneyRivlin):
        r = model.c01_fraction
        return lambda f, mu, lam, *, tangent=False: mooney_rivlin_stress(f, mu, lam, r, tangent=tangent)
    if isinstance(model, Ogden):
        return lambda f, mu, lam, *, tangent=False: ogden_stress(f, mu, lam, model, tangent=tangent)
    raise TypeError("model must be None, NeoHookean(), MooneyRivlin(...), Ogden(...) or J2Plasticity(...)")


class _Body:
    """Reference geometry, material, lumped mass and the element force, energy and stable-step bound."""

    #: set by the bulk viscosity: internal() then keeps (cof F, J) of its evaluation in self.kinematics
    keep_kinematics = False

    def __init__(self, mesh, youngs_modulus, poisson_ratio, mass_density, model):
        self.gradients, self.volumes = _elasticity3d.element_geometry(mesh)
        _, poisson, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
        if np.any(poisson > MAX_POISSON_RATIO):
            raise ValueError(f"poisson_ratio above {MAX_POISSON_RATIO} is not supported: linear tetrahedra lock "
                             "volumetrically as the material approaches incompressibility")
        self.shear = np.broadcast_to(np.asarray(shear, dtype=float), (mesh.num_tets,)).copy()
        self.lame = np.broadcast_to(np.asarray(lame, dtype=float), (mesh.num_tets,)).copy()
        self.density = region_property(mesh, mass_density, "mass_density", positive=True)
        self.stress = _stress_function(model)
        # the default law has a componentwise force kernel and a cheap screening bound for the stable step
        self.neo_hookean = self.stress is neo_hookean_stress
        self.tets = mesh.tets
        self.nodes = mesh.nodes
        self.n = mesh.num_nodes
        unused = np.flatnonzero(np.bincount(self.tets.ravel(), minlength=self.n) == 0)
        if unused.size:
            shown = ", ".join(str(int(k)) for k in unused[:10]) + (", ..." if unused.size > 10 else "")
            raise ValueError(f"{unused.size} mesh node(s) belong to no tetrahedron and would have no mass: {shown}; "
                             "remove them from the mesh")
        self.gradients_t = np.ascontiguousarray(np.swapaxes(self.gradients, 1, 2))
        # scatter of the (4 T) element-node forces onto the nodes, one sparse product per force evaluation
        count = 4*len(self.tets)
        self.scatter = sparse.csr_matrix((np.ones(count), (self.tets.ravel(), np.arange(count))),
                                         shape=(self.n, count))
        element_mass = self.density*self.volumes
        self.mass = np.zeros(self.n)
        np.add.at(self.mass, self.tets, np.repeat(element_mass[:, None]/4, 4, axis=1))
        # the square root of G = sum_a g_a g_a^T per element, for the 9 x 9 stable-step bound
        g = np.einsum("taj,tak->tjk", self.gradients, self.gradients)
        w, q = np.linalg.eigh(g)
        self.g_half = np.einsum("tjk,tk,tlk->tjl", q, np.sqrt(np.maximum(w, 0.0)), q)
        self.g_max = np.maximum(w[:, -1], 0.0)
        self.g = g

    def deformation(self, u, part):
        return _EYE + np.matmul(np.swapaxes(u[self.tets[part]], 1, 2), self.gradients[part])

    def _parts(self):
        for first in range(0, len(self.tets), _CHUNK):
            yield slice(first, first + _CHUNK)

    def internal(self, u):
        """(N, 3) internal force, strain energy (J); raises _Inverted with the first inverted element."""
        # in chunks whose arrays stay in the cache; the sums over all elements are taken at the end
        forces, density, kinematics = np.empty((len(self.tets), 4, 3)), np.empty(len(self.tets)), []
        for part in self._parts():
            local, density[part], *rest = self._element_forces(u, part)
            forces[part] = np.swapaxes(local, 1, 2)
            kinematics.append(rest)
        if self.keep_kinematics:
            # F, cof F and J of this evaluation, for the bulk viscosity
            self.kinematics = tuple(np.concatenate(values) for values in zip(*kinematics))
        return self.scatter @ forces.reshape(-1, 3), float(self.volumes @ density)

    def _element_forces(self, u, part):
        """V P g_a (T, 3, 4) and the energy density of the elements ``part``, with cof F and J (cof F None where not needed)."""
        f = np.matmul(np.swapaxes(u[self.tets[part]], 1, 2), self.gradients[part])
        f[:, 0, 0] += 1.0
        f[:, 1, 1] += 1.0
        f[:, 2, 2] += 1.0
        mu, lam = self.shear[part], self.lame[part]
        cof, j = _cofactor(f) if self.neo_hookean else (None, np.linalg.det(f))
        bad = np.flatnonzero(~(j > 0))
        if bad.size:
            raise _Inverted(int(part.start + bad[0]))
        if self.neo_hookean:
            # W = mu/2 (F:F - 3) - mu ln J + lambda/2 ln^2 J and P = mu (F - F^-T) + lambda ln J F^-T, F^-T = cof/J
            log_j = np.log(j)
            w = 0.5*mu*(np.einsum("tij,tij->t", f, f) - 3.0) - mu*log_j + 0.5*lam*log_j*log_j
            p = mu[:, None, None]*f + ((lam*log_j - mu)/j)[:, None, None]*cof
        else:
            w, p = self.stress(f, mu, lam)
            if self.keep_kinematics:
                cof = _cofactor(f)[0]
        return np.matmul(p*self.volumes[part, None, None], self.gradients_t[part]), w, cof, j

    def cauchy(self, u, elements=None, pending=False):
        """The Cauchy stress (E, 3, 3) (Pa; current configuration, global axes) of the elements (all by default) at u
        (N, 3): sigma = P F^T / J of the elastic law. pending is for the plastic body."""
        tets = self.tets if elements is None else self.tets[elements]
        grads = self.gradients if elements is None else self.gradients[elements]
        f = np.matmul(np.swapaxes(u[tets], 1, 2), grads)
        f[:, 0, 0] += 1.0
        f[:, 1, 1] += 1.0
        f[:, 2, 2] += 1.0
        mu = self.shear if elements is None else self.shear[elements]
        lam = self.lame if elements is None else self.lame[elements]
        if self.neo_hookean:
            # sigma = (mu (B - I) + lambda ln J I)/J, the form of the force kernel
            j = _cofactor(f)[1]
            b = np.matmul(f, np.swapaxes(f, 1, 2))
            b[:, 0, 0] -= 1.0
            b[:, 1, 1] -= 1.0
            b[:, 2, 2] -= 1.0
            out = mu[:, None, None]*b
            diagonal = lam*np.log(j)
            out[:, 0, 0] += diagonal
            out[:, 1, 1] += diagonal
            out[:, 2, 2] += diagonal
            return out/j[:, None, None]
        j = np.linalg.det(f)
        _, p = self.stress(f, mu, lam)
        return np.einsum("tik,tjk->tij", p, f)/j[:, None, None]

    def element_bounds(self, u, part=slice(None)):
        """omega_e^2 = lambda_max(K_e(u), M_e) of the elements ``part`` by the 9 x 9 route of the estimate."""
        return np.linalg.eigvalsh(self._bound_matrix(u, part))[:, -1]*4.0/self.density[part]

    def _bound_matrix(self, u, part, factors=None):
        """The symmetric 9 x 9 matrices of ``element_bounds``; ``factors``: _bound_factors at u of every element."""
        if self.neo_hookean:
            c = self._neo_hookean_bound_matrix(None if factors else self.deformation(u, part), part, factors)
        else:
            f = self.deformation(u, part)
            a = self.stress(f, self.shear[part], self.lame[part], tangent=True)[2]
            s = self.g_half[part]
            c = np.einsum("tLN,tiMkL->tiMkN", s, np.einsum("tMJ,tiJkL->tiMkL", s, a)).reshape(-1, 9, 9)
        return 0.5*(c + np.swapaxes(c, 1, 2))

    def _bound_factors(self, f, part):
        """B = G^1/2 F^-1 and c2 = mu - lambda ln J of the Neo-Hookean tangent A = mu I + c2 T + lambda a a^T."""
        cof, j = _cofactor(f)
        bad = np.flatnonzero(~(j > 0))
        if bad.size:
            raise _Inverted(int(np.arange(len(self.tets))[part][bad[0]]))
        b = np.matmul(self.g_half[part], np.swapaxes(cof, 1, 2)/j[:, None, None])
        return b, self.shear[part] - self.lame[part]*np.log(j)

    def _neo_hookean_bound_matrix(self, f, part, factors=None):
        """(I x G^1/2) A (I x G^1/2) in closed form: mu d_ik G_MN + c2 B_Mk B_Ni + lambda B_Mi B_Nk."""
        b, c2 = self._bound_factors(f, part) if factors is None else (factors[0][part], factors[1][part])
        mu, lam = self.shear[part], self.lame[part]
        bt = np.swapaxes(b, 1, 2)                                           # bt[t, i, M] = B[t, M, i]
        c = c2[:, None, None, None, None]*(b[:, None, :, :, None]*bt[:, :, None, None, :])
        c += lam[:, None, None, None, None]*(bt[:, :, :, None, None]*bt[:, None, None, :, :])
        g = mu[:, None, None]*self.g[part]
        for i in range(3):
            c[:, i, :, i, :] += g
        return c.reshape(-1, 9, 9)

    def _may_exceed(self, largest, factors, part):
        """Which elements of ``part`` are not proved to have a bound below ``largest``: theta I - C is formed from the closed form of
        ``_neo_hookean_bound_matrix`` for all of them together, its upper triangle alone, and its pivots are looked at."""
        b, c2 = np.ascontiguousarray(np.moveaxis(factors[0][part], 0, 2)), factors[1][part]
        g = np.moveaxis(self.g[part], 0, 2)
        mu, lam = self.shear[part], self.lame[part]
        twice, volumetric = c2*b, lam*b
        a = np.empty((9, 9, len(part)))
        for row in range(9):
            i, m = divmod(row, 3)
            for column in range(row, 9):
                k, n = divmod(column, 3)
                a[row, column] = -(twice[m, k]*b[n, i] + volumetric[m, i]*b[n, k])
                if i == k:
                    a[row, column] -= mu*g[m, n]
            a[row, row] += _BELOW*largest*self.density[part]/4.0
        return ~_positive_definite(a)

    def energy(self, u):
        return self.internal(u)[1]

    def element_force(self, u_element, element):
        """The (4, 3) internal force of one element for its (4, 3) nodal displacements (for checks)."""
        f = _EYE + np.einsum("ai,aj->ij", u_element, self.gradients[element])
        _, p = self.stress(f[None], self.shear[element:element + 1], self.lame[element:element + 1])
        return self.volumes[element]*np.einsum("iJ,aJ->ai", p[0], self.gradients[element])

    def stable_step(self, u, extra=0.0):
        """dt_est = 2/omega_bound, omega_bound^2 = max_e (4/rho) lambda_max((I x G^1/2) A (I x G^1/2)).

        For the default law the maximum is found without evaluating every element: a cheap upper bound of each
        element's value (``screening_bounds``) orders the elements, and the 9 x 9 bound is evaluated in that order
        until the next cheap bound is below the largest value found. Every element left out has a value at most
        its cheap bound, hence at most that largest value, so the result is the maximum over all elements. extra
        (1/s^2) is added to that maximum: the bound of the contact springs.
        """
        if self.neo_hookean:
            factors = self._bound_factors(self.deformation(u, slice(None)), slice(None))
            cheap = self.screening_bounds(u, factors)
            order = np.argsort(-cheap, kind="stable")
            largest = 0.0
            for first in range(0, len(order), _SCREEN):
                if first and cheap[order[first]] <= largest:
                    break
                part = np.sort(order[first:first + _SCREEN])
                if largest > 0:
                    part = part[self._may_exceed(largest, factors, part)]
                if len(part):
                    largest = max(largest, float(np.max(np.linalg.eigvalsh(self._bound_matrix(u, part, factors))[:, -1]
                                                        *4.0/self.density[part])))
        else:
            largest = 0.0
            for part in self._parts():
                j = np.linalg.det(self.deformation(u, part))
                if not np.all(j > 0):
                    raise _Inverted(int(part.start + np.flatnonzero(~(j > 0))[0]))
                largest = _largest_bound(largest, self._bound_matrix(u, part), self.density[part])
        largest += extra
        if not largest > 0:
            return np.inf
        return 2.0/np.sqrt(largest)

    def screening_bounds(self, u, factors=None):
        """An upper bound of each element's omega_e^2 for the Neo-Hookean law (raises _Inverted); ``factors``: _bound_factors at u
        of every element.

        The 9 x 9 matrix is mu (I x G) + c2 P + lambda b b^T with B = G^1/2 F^-1, c2 = mu - lambda ln J,
        P X = B^T X^T B^T in the index pairs (iM), (kN) (norm at most sigma_max(B)^2) and b = vec B^T, so
        lambda_max <= mu lambda_max(G) + |c2| sigma_max(B)^2 + max(lambda, 0) |B|_F^2. sigma_max(B)^2 =
        lambda_max(B^T B) is bounded by its largest absolute row sum (Gershgorin). A relative margin of 1e-9
        covers the rounding of this bound against the 9 x 9 eigenvalue.
        """
        b, c2 = self._bound_factors(self.deformation(u, slice(None)), slice(None)) if factors is None else factors
        btb = np.matmul(np.swapaxes(b, 1, 2), b)
        sigma2 = np.max(np.sum(np.abs(btb), axis=2), axis=1)
        frob2 = np.einsum("tij,tij->t", b, b)
        top = self.shear*self.g_max + np.abs(c2)*sigma2 + np.maximum(self.lame, 0.0)*frob2
        return (1.0 + 1e-9)*4.0/self.density*top

    def element_tangent(self, u, element):
        """The 12 x 12 tangent of one element at u (for checks): V g_aJ A_iJkL g_bL."""
        f = self.deformation(u, slice(element, element + 1))
        a = self.stress(f, self.shear[element:element + 1], self.lame[element:element + 1], tangent=True)[2][0]
        g = self.gradients[element]
        k = self.volumes[element]*np.einsum("aJ,iJkL,bL->aibk", g, a, g)
        return k.reshape(12, 12)


def _positive_definite(a):
    """Whether each symmetric matrix a[:, :, e] has positive pivots only; ``a`` (n, n, E), of which the upper triangle is read
    and overwritten."""
    n = len(a)
    positive = np.ones(a.shape[2], dtype=bool)
    with np.errstate(all="ignore"):                                         # past a pivot that is not positive nothing counts
        for i in range(n):
            positive &= a[i, i] > 0
            row = a[i, i + 1:]/a[i, i]
            for k in range(i + 1, n):
                a[k, k:] -= a[i, k]*row[k - i - 1:]
    return positive


def _largest_bound(largest, c, density):
    """max(largest, 4 lambda_max(c_e)/density_e) over the symmetric 9 x 9 matrices ``c``, to the bit.

    An eigenvalue is computed only where it can matter: where theta I - c_e is positive definite, every eigenvalue of c_e is
    below theta, here ``largest`` less the margin of _BELOW.
    """
    if largest > 0:
        n = c.shape[1]
        a = -np.moveaxis(c, 0, 2)
        a[range(n), range(n)] += _BELOW*largest*density/4.0
        below = _positive_definite(a)
        c, density = c[~below], density[~below]
        if not len(c):
            return largest
    return max(largest, float(np.max(np.linalg.eigvalsh(c)[:, -1]*4.0/density)))


def _hermite(u0, v0, u1, v1, dt, q):
    """Cubic Hermite interpolation at t0 + q dt of a state given by (u, v) at t0 and t0 + dt: (u, du/dt)."""
    h00, h10, h01, h11 = 2*q**3 - 3*q**2 + 1, q**3 - 2*q**2 + q, -2*q**3 + 3*q**2, q**3 - q**2
    d00, d10, d01, d11 = 6*q**2 - 6*q, 3*q**2 - 4*q + 1, -6*q**2 + 6*q, 3*q**2 - 2*q
    return (h00*u0 + h10*dt*v0 + h01*u1 + h11*dt*v1,
            (d00*u0 + d10*dt*v0 + d01*u1 + d11*dt*v1)/dt)


def _cofactor(f):
    """The cofactor matrix det(F) F^-T and det F of (T, 3, 3) deformation gradients, written out."""
    cof = np.empty_like(f)
    cof[:, 0, 0] = f[:, 1, 1]*f[:, 2, 2] - f[:, 1, 2]*f[:, 2, 1]
    cof[:, 0, 1] = f[:, 1, 2]*f[:, 2, 0] - f[:, 1, 0]*f[:, 2, 2]
    cof[:, 0, 2] = f[:, 1, 0]*f[:, 2, 1] - f[:, 1, 1]*f[:, 2, 0]
    cof[:, 1, 0] = f[:, 0, 2]*f[:, 2, 1] - f[:, 0, 1]*f[:, 2, 2]
    cof[:, 1, 1] = f[:, 0, 0]*f[:, 2, 2] - f[:, 0, 2]*f[:, 2, 0]
    cof[:, 1, 2] = f[:, 0, 1]*f[:, 2, 0] - f[:, 0, 0]*f[:, 2, 1]
    cof[:, 2, 0] = f[:, 0, 1]*f[:, 1, 2] - f[:, 0, 2]*f[:, 1, 1]
    cof[:, 2, 1] = f[:, 0, 2]*f[:, 1, 0] - f[:, 0, 0]*f[:, 1, 2]
    cof[:, 2, 2] = f[:, 0, 0]*f[:, 1, 1] - f[:, 0, 1]*f[:, 1, 0]
    return cof, np.einsum("tij,tij->t", f, cof)/3.0


class _Inverted(Exception):
    def __init__(self, element):
        super().__init__(element)
        self.element = element


class _InvertedNode(_Inverted):
    """A nodal volume ratio J_a <= 0 of the nodal-volume plasticity (amendment 1)."""

    def __init__(self, node):
        super().__init__(-1)
        self.node = node


def _inversion(exc):
    """The words of an inversion failure: an element with det F <= 0 or a node with J_a <= 0."""
    if isinstance(exc, _InvertedNode):
        return f"node {exc.node} has a nodal volume ratio J_a <= 0"
    return f"element {exc.element} inverted (det F <= 0)"


class _PlasticBody(_Body):
    """The body with J2 plasticity: per-element plastic state (Cp^-1 - I, ep), committed once per step.

    internal(u) returns the force and the elastic energy of the trial return from the committed state and keeps the
    returned state as pending; commit() makes it the state and returns the plastic work of the step. With
    nodal_volume the volumetric energy is sum_a V0_a U(J_a), U = K/2 ln^2 J, over (node, region) groups, and each
    element takes the mean of U'(J_a) over its four corners (average nodal pressure).
    """

    def __init__(self, mesh, youngs_modulus, poisson_ratio, mass_density, law):
        super().__init__(mesh, youngs_modulus, poisson_ratio, mass_density, None)
        self.neo_hookean = False
        self.law = law
        self.flow = _xp.FlowStress(law)
        self.bulk = self.lame + 2.0*self.shear/3.0
        T = len(self.tets)
        self.deviation = np.zeros((T, 3, 3))
        self.ep = np.zeros(T)
        self.kirchhoff = np.zeros((T, 3, 3))
        self.mean_stress = np.zeros(T)
        self.volume_ratio = np.ones(T)
        self.pending = None
        self.nodal = law.nodal_volume
        if self.nodal:
            regions = np.zeros(T, dtype=int) if mesh.regions is None else np.asarray(mesh.regions, dtype=int)
            key = self.tets.astype(np.int64)*(int(regions.max()) + 1) + regions[:, None]
            groups, inverse = np.unique(key.ravel(), return_inverse=True)
            self.corner = inverse.reshape(T, 4)
            self.group_node = (groups//(int(regions.max()) + 1)).astype(int)
            self.group_volume = np.bincount(self.corner.ravel(), weights=np.repeat(self.volumes/4, 4),
                                            minlength=len(groups))
            # every element of a group has the same bulk modulus only within a region; take the volume mean
            self.group_bulk = np.bincount(self.corner.ravel(), weights=np.repeat(self.volumes*self.bulk/4, 4),
                                          minlength=len(groups))/self.group_volume

    def _gradient(self, u):
        h = np.matmul(np.swapaxes(u[self.tets], 1, 2), self.gradients)
        return h

    def _volumetric(self, j):
        """Kirchhoff pressure J p (T,), the volumetric energy and, for the bound, (p_bar, U'' mean) per element."""
        if not self.nodal:
            log_j = np.log(j)
            p = self.bulk*log_j/j
            second = np.maximum(self.bulk*(1.0 - log_j)/(j*j), 0.0)
            return p*j, float(self.volumes @ (0.5*self.bulk*log_j*log_j)), p, second
        ratio = np.bincount(self.corner.ravel(), weights=np.repeat(self.volumes*j/4, 4),
                            minlength=len(self.group_volume))/self.group_volume
        bad = np.flatnonzero(~(ratio > 0))
        if bad.size:
            raise _InvertedNode(int(self.group_node[bad[0]]))
        log_r = np.log(ratio)
        pa = self.group_bulk*log_r/ratio
        p = pa[self.corner].mean(axis=1)
        second = np.maximum(self.group_bulk*(1.0 - log_r)/(ratio*ratio), 0.0)[self.corner].mean(axis=1)
        energy = float(self.group_volume @ (0.5*self.group_bulk*log_r*log_r))
        return p*j, energy, p, second

    def internal(self, u, keep=True):
        """(N, 3) internal force and the elastic energy (J) of the return from the committed state."""
        h = self._gradient(u)
        bad = np.flatnonzero(~(jacobian_excess(h) > -1.0))
        if bad.size:
            raise _Inverted(int(bad[0]))
        tau, deviation, ep, j_excess, w_dev, _ = _xp.point_update(h, self.deviation, self.ep, self.shear, self.flow)
        j = 1.0 + j_excess
        kirchhoff_pressure, w_vol, _, _ = self._volumetric(j)
        f_inv_t = np.swapaxes(np.linalg.inv(_EYE + h), 1, 2)
        p = (tau + kirchhoff_pressure[:, None, None]*_EYE) @ f_inv_t
        energy = float(self.volumes @ w_dev) + w_vol
        if self.keep_kinematics:
            self.kinematics = (j[:, None, None]*f_inv_t, j)
        if keep:
            # for the stress output: the Kirchhoff deviator, the Cauchy mean stress and the volume ratio the model
            # feels (with nodal_volume the element's mean nodal ratio: the element's own swings between neighbours)
            self.pending = (deviation, ep, tau, kirchhoff_pressure/j, self._felt_ratio(j))
        local = np.matmul(p*self.volumes[:, None, None], self.gradients_t)
        return self.scatter @ np.swapaxes(local, 1, 2).reshape(-1, 3), energy

    def energy(self, u):
        return self.internal(u, keep=False)[1]

    def step_work(self):
        """The plastic work (J) of the pending return: sum V0 int_ep^ep_new sigma_f, exact for each rule."""
        return float(self.volumes @ self.flow.work(self.ep, self.pending[1]))

    def commit(self):
        """Make the pending state the state."""
        deviation, ep, self.kirchhoff, self.mean_stress, self.volume_ratio = self.pending
        self.deviation, self.ep, self.pending = deviation, ep, None

    def _felt_ratio(self, j):
        """The volume ratio of each element that the model feels: with nodal_volume the mean of its corners' nodal
        ratios (the one behind the pressure), else its own J."""
        if not self.nodal:
            return j
        ratio = np.bincount(self.corner.ravel(), weights=np.repeat(self.volumes*j/4, 4),
                            minlength=len(self.group_volume))/self.group_volume
        return ratio[self.corner].mean(axis=1)

    def cauchy(self, u, elements=None, pending=False):
        """The Cauchy stress (E, 3, 3) (Pa; current configuration, global axes) of the committed state, or of the
        pending one: sigma = p I + dev(tau)/J_n, p the (nodal-volume) mean stress of `pressure` and J_n the volume
        ratio the model feels (amendment of 2026-12-25: the element's own J swings from 0.6 to 1.3 between neighbours
        under nodal volumes, and dividing by it put that noise into the von Mises stress). u is not read: the stress
        is the integrator's own, kept with its state."""
        tau, p, j = ((self.pending[2], self.pending[3], self.pending[4]) if pending else
                     (self.kirchhoff, self.mean_stress, self.volume_ratio))
        if elements is not None:
            tau, p, j = tau[elements], p[elements], j[elements]
        return tau/j[:, None, None] + p[:, None, None]*_EYE

    def pressure(self, u):
        """The Cauchy mean stress (Pa, tension positive) per element at u: K ln J / J, or the mean nodal value."""
        j = 1.0 + jacobian_excess(self._gradient(u))
        return self._volumetric(j)[2]

    def snapshot(self):
        return (self.deviation.copy(), self.ep.copy(), self.kirchhoff.copy(), self.mean_stress.copy(),
                self.volume_ratio.copy())

    def restore(self, saved):
        self.deviation, self.ep = saved[0].copy(), saved[1].copy()
        self.kirchhoff, self.mean_stress, self.volume_ratio = saved[2].copy(), saved[3].copy(), saved[4].copy()
        self.pending = None

    def _bound_fields(self, u):
        """The displacement gradient, J and the volumetric (p_bar, U'' mean) of every element at u, once per
        estimate: the nodal volume ratio couples the elements, so it is formed on the whole mesh."""
        h = self._gradient(u)
        j = 1.0 + jacobian_excess(h)
        _, _, p_bar, second = self._volumetric(j)
        return h, j, p_bar, second

    def element_bounds(self, u, part=slice(None), fields=None):
        """omega_e^2 bound with the elastic Hencky tangent at the committed plastic state: the deviatoric part from
        the trial return without yielding, the volumetric part from p_bar and the mean nodal U'' (section 3).
        fields: _bound_fields(u), when the caller evaluates several parts at the same u."""
        return np.linalg.eigvalsh(self._bound_matrix(u, part, fields))[:, -1]*4.0/self.density[part]

    def _bound_matrix(self, u, part, fields=None):
        """The symmetric 9 x 9 matrices of ``element_bounds``."""
        h, j, p_bar, second = self._bound_fields(u) if fields is None else fields
        h, j, p_bar, second = h[part], j[part], p_bar[part], second[part]
        mu = self.shear[part]
        a = _implicit_point_update(h, self.deviation[part], self.ep[part], -2.0*mu/3.0, mu, np.inf, 0.0,
                              tangent=True)[6][0]
        f_inv_t = np.swapaxes(np.linalg.inv(_EYE + h), 1, 2)
        first = (second*j + p_bar)*j
        a = a + first[:, None, None, None, None]*np.einsum("tij,tkl->tijkl", f_inv_t, f_inv_t)
        a = a - (p_bar*j)[:, None, None, None, None]*np.einsum("til,tkj->tijkl", f_inv_t, f_inv_t)
        s = self.g_half[part]
        c = np.einsum("tLN,tiMkL->tiMkN", s, np.einsum("tMJ,tiJkL->tiMkL", s, a)).reshape(-1, 9, 9)
        return 0.5*(c + np.swapaxes(c, 1, 2))

    def screening_bounds(self, u, fields):
        """An upper bound of each element's omega_e^2 of element_bounds, from 3 x 3 quantities (registered
        2026-12-23, piece E). element_bounds takes lambda_max of C_iMkN = S_MJ A_iJkL S_LN, S = G^1/2, A the tangent of
        P = (tau_dev + J p I) F^-T at the committed plastic state, tau_dev = 2 mu dev eps_e, eps_e = 1/2 ln be,
        be = F Cp^-1 F^T. With B = S F^-1 (so F^-1_Jk S_JM... enters as B_Mk) its four parts are bounded by their
        operator norms on 3 x 3 matrices X (C X is X -> S-weighted dF = X S):
          - material, d tau_dev F^-T S: the divided differences of ln are at most 1/lambda_min(be) and
            |d be| <= 2 |X| |S Cp^-1 F^T|_2, so |d eps_e| <= |S Cp^-1 F^T|_2 |X| / lambda_min(be) and the part is at
            most 2 mu |S Cp^-1 F^T|_2 |B|_2 / lambda_min(be);
          - geometric, -tau_il B_Mk B_Nl: |tau_dev|_2 |B|_2^2;
          - volumetric, first b b^T with b = vec B (rank one): |first| |B|_F^2; and -p_bar J B_Mk B_Ni (a
            transposition sandwiched by B): |p_bar J| |B|_2^2.
        The spectral norms are the square roots of the largest eigenvalues of the 3 x 3 Gram matrices. A relative
        margin of 1e-9 covers the rounding against the 9 x 9 eigenvalue, as for the Neo-Hookean screen."""
        h, j, p_bar, second = fields
        f = _EYE + h
        f_inv = np.linalg.inv(f)
        b = np.matmul(self.g_half, f_inv)                                       # B = S F^-1
        b2 = np.linalg.eigvalsh(np.matmul(np.swapaxes(b, 1, 2), b))[:, -1]     # |B|_2^2
        bf2 = np.einsum("tij,tij->t", b, b)                                     # |B|_F^2
        cp_inv = _EYE + self.deviation
        cft = np.matmul(cp_inv, np.swapaxes(f, 1, 2))
        scft = np.matmul(self.g_half, cft)
        scft2 = np.linalg.eigvalsh(np.matmul(np.swapaxes(scft, 1, 2), scft))[:, -1]
        be = np.matmul(f, cft)
        lam = np.linalg.eigvalsh(0.5*(be + np.swapaxes(be, 1, 2)))
        if not np.all(lam[:, 0] > 0):
            raise _Inverted(int(np.flatnonzero(~(lam[:, 0] > 0))[0]))
        eps = 0.5*np.log(lam)
        tau = 2.0*self.shear[:, None]*(eps - eps.mean(axis=1, keepdims=True))
        tau_max = np.max(np.abs(tau), axis=1)
        first = (second*j + p_bar)*j
        top = (2.0*self.shear*np.sqrt(np.maximum(scft2, 0.0)*np.maximum(b2, 0.0))/lam[:, 0] + tau_max*b2
               + np.abs(first)*bf2 + np.abs(p_bar*j)*b2)
        return (1.0 + 1e-9)*4.0/self.density*top

    def stable_step(self, u, extra=0.0):
        h = self._gradient(u)
        j = 1.0 + jacobian_excess(h)
        bad = np.flatnonzero(~(j > 0))
        if bad.size:
            raise _Inverted(int(bad[0]))
        # the gradient and the nodal volume ratio of the whole mesh once; then the 9 x 9 bound of the elements in
        # the order of their cheap bounds, until the next cheap bound is below the largest value found: every
        # element left out is at most its cheap bound, hence at most that value (the same maximum, to the bit)
        _, _, p_bar, second = self._volumetric(j)
        fields = (h, j, p_bar, second)
        cheap = self.screening_bounds(u, fields)
        order = np.argsort(-cheap, kind="stable")
        largest = 0.0
        for first in range(0, len(order), _SCREEN):
            if first and cheap[order[first]] <= largest:
                break
            part = np.sort(order[first:first + _SCREEN])
            largest = _largest_bound(largest, self._bound_matrix(u, part, fields), self.density[part])
        largest += extra
        return np.inf if not largest > 0 else 2.0/np.sqrt(largest)


def _field_history(value, name, points):
    """A function t -> (P, 3) at the reference points: a constant vector, or callable(points (P, 3), t) returning a
    (P, 3) array or a (3,) vector."""
    if callable(value):
        def history(t, value=value, points=points):
            out = real_array(value(points.copy(), float(t)), name)
            if out.shape == (3,):
                return np.broadcast_to(out, points.shape)
            if out.shape != points.shape:
                raise ValueError(f"{name} must return a ({len(points)}, 3) array or a vector of three components")
            return out
        return history
    vector = _elasticity3d.load_vector(value, name)
    return lambda t, vector=vector, points=points: np.broadcast_to(vector, points.shape)


_PLAIN_FLOATS = (float, np.float64)


def _scalar_history(value, name):
    if callable(value):
        def history(t, value=value):
            v = value(float(t))
            if type(v) in _PLAIN_FLOATS and isfinite(v):        # called per component and step: skip the checks below
                return float(v)
            refuse_text(name, v)
            refuse_live(v, name)
            if isinstance(v, (bool, np.bool_)) or np.ndim(v) != 0 or np.iscomplexobj(v) or not np.isfinite(v):
                raise ValueError(f"{name} must return a finite real number")
            return float(v)
        return history
    refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
            or not np.isfinite(value):
        raise ValueError(f"{name} values must be finite real numbers or callables of time")
    return lambda t, value=float(value): value


def _prescribed(mapping, name, n):
    if mapping is None:
        return {}
    refuse_text(name, mapping)
    if not isinstance(mapping, Mapping):
        raise ValueError(f"{name} must map (node, component) to a value or a callable of time")
    out = {}
    for key, value in mapping.items():
        if (not isinstance(key, tuple) or len(key) != 2
                or not all(isinstance(k, (int, np.integer)) and not isinstance(k, (bool, np.bool_)) for k in key)):
            raise ValueError(f"{name} keys must be (node, component) pairs of integers")
        node, comp = int(key[0]), int(key[1])
        if not 0 <= node < n or comp not in (0, 1, 2):
            raise ValueError(f"{name} key {key} is outside the mesh's nodes or the components 0, 1, 2")
        out[3*node + comp] = _scalar_history(value, f"{name}[{key}]")
    return out


def _held_along(points, faces, keys):
    """[(N,), ...] per component c: the share of a motion in c that is along the faces whose nodes are all prescribed in c, at every
    node (0 without such a face), and the mean of it over those faces' nodes (NaN without any)."""
    shares, means = [], []
    for c in range(3):
        held = np.zeros(len(points), dtype=bool)
        held[[k//3 for k in keys if k % 3 == c]] = True
        mine = faces[held[faces].all(axis=1)]
        shares.append(_wave_resolution.along(points, mine)[:, c, c])
        means.append(float(shares[c][np.unique(mine)].mean()) if len(mine) else np.nan)
    return shares, means


def _motions(name, histories, moved, points, faces):
    """The prescribed motions as ``_wave_resolution.report`` takes them: up to MOTIONS of them, spread over the keys."""
    keys = sorted(histories)
    if not keys:
        return []
    picked = [keys[i] for i in np.unique(np.linspace(0, len(keys) - 1, MOTIONS).round().astype(int))]
    chosen = [histories[k] for k in picked]
    shares = _held_along(points, faces, keys)[0]
    share = np.array([shares[k % 3][k//3] for k in picked])
    return [(name, lambda t: [history(t) for history in chosen], moved, lambda t, v: float(share @ v**2/max(v @ v, 1e-300)))]


class _Loads:
    """Nodal loads lumped like the mass: a body force at the nodes times V/4 per element node, a traction at the
    face nodes times A/3 per face node (both on the reference configuration)."""

    def __init__(self, mesh, body, body_force_density, traction):
        self.terms, self.names, self.along = [], [], []
        if body_force_density is not None:
            self.names.append("body_force_density")
            self.along.append(None)
            weights = np.zeros(mesh.num_nodes)
            np.add.at(weights, mesh.tets, np.repeat(body.volumes[:, None]/4, 4, axis=1))
            nodes = np.flatnonzero(weights > 0)
            self.terms.append((nodes, weights[nodes], _field_history(body_force_density, "body_force_density",
                                                                     mesh.nodes[nodes])))
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to vectors or callables of (points, t)")
            for tag, value in traction.items():
                faces, area = _elasticity3d.traction_geometry(mesh, tag)
                self.names.append(f"traction[{tag!r}]")
                self.along.append(faces)
                weights = np.zeros(mesh.num_nodes)
                np.add.at(weights, faces, np.repeat(area[:, None]/3, 3, axis=1))
                nodes = np.flatnonzero(weights > 0)
                self.terms.append((nodes, weights[nodes], _field_history(value, f"traction[{tag!r}]",
                                                                         mesh.nodes[nodes])))

    def drives(self, points, held):
        """``(name, its resultant as a function of time, False, its share along its faces)`` of every load, as
        ``_wave_resolution.report`` takes them; a body force counts against ``held``, the share per component of the held faces, and not in
        a component that no face is held in: there it moves the body as a whole."""
        held = np.asarray(held)
        kept = np.isfinite(held)
        out = []
        for name, faces, (nodes, weights, history) in zip(self.names, self.along, self.terms):
            if faces is None:
                def side(t, v):
                    return float(np.where(kept, held, 0.0) @ v**2/max(v @ v, 1e-300))
            else:
                def side(t, v, weights=weights, history=history, part=_wave_resolution.along(points, faces)[nodes]):
                    f = np.broadcast_to(history(t), (len(weights), 3))
                    return float(weights @ np.einsum("ni,nij,nj->n", f, part, f)/max(weights @ np.sum(f*f, axis=1), 1e-300))
            counted = kept if faces is None else np.ones(3)
            out.append((name, lambda t, weights=weights, history=history, counted=counted: counted*np.sum(weights[:, None]*history(t), axis=0),
                        None if faces is None else False, side))
        return out

    def __call__(self, t, n):
        out = np.zeros((n, 3))
        for nodes, weights, history in self.terms:
            out[nodes] += weights[:, None]*history(t)
        return out


def _initial(value, name, n):
    if value is None:
        return np.zeros((n, 3))
    refuse_live(value, name)
    array = real_array(value, name)
    if array.shape != (n, 3):
        raise ValueError(f"{name} must be an ({n}, 3) array")
    return array.astype(float).copy()


def solve_explicit_dynamics_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time, model=None,
                               prescribed_displacement=None, prescribed_velocity=None, initial_displacement=None,
                               initial_velocity=None, body_force_density=None, traction=None,
                               mass_proportional_damping_coefficient=None, time_step=None, safety_factor=0.9,
                               contact=None, contact_penalty_factor=1.0, contact_step_limit=0.5,
                               artificial_viscosity=None, stress_output=False, stress_points=None):
    """Explicit finite-strain dynamics on linear tetrahedra (Mesh3D), in SI units.

    youngs_modulus (Pa), poisson_ratio (-1 < nu <= 0.45; above is refused: linear tetrahedra lock) and
    mass_density (kg/m^3): scalars or {region name: value}. model: None (Neo-Hookean), NeoHookean(),
    MooneyRivlin(...) or Ogden(...) of galerkin.hyperelasticity3d, or J2Plasticity(...) (one law for every
    region). time (s): strictly increasing output times; the run goes from time[0] to time[-1] and lands on each
    output time.

    prescribed_displacement (m) and prescribed_velocity (m/s): {(node, component): number or callable(t)}; a
    component in at most one of them; the velocity of a prescribed displacement is the central difference of its
    history (one-sided at time[0] and time[-1], so the history is only evaluated inside the run).
    initial_displacement (m) and initial_velocity (m/s): (N, 3) arrays, zero by default (a prescribed component
    takes its prescribed value). body_force_density (N/m^3 of reference volume) and traction ({exterior tag: Pa of
    reference area}): vectors or callables field(points, t) of the reference node positions (P, 3) and the time,
    returning (P, 3) or a vector; dead loads on the reference configuration, lumped to the nodes like the mass (V/4
    per element node, A/3 per face node). mass_proportional_damping_coefficient alpha (1/s): the force -alpha M v
    on the free components. Every mesh node must belong to a tetrahedron.

    time_step: None (automatic, safety_factor times the stable-step estimate, re-estimated every
    ESTIMATE_INTERVAL steps and at each output landed on) or a fixed step in s, refused if above the estimate. The
    step never increases within a run. Output intervals that are a whole number of steps are landed on with that
    constant step; after the first one that is not, outputs between two steps are cubic Hermite interpolations of
    them (result.interpolated), and the last output is landed on with equal steps no larger than the step. If a
    later estimate falls below the automatic step just used, the run returns to the last checked state and continues
    with the new estimate (at most ROLLBACK_LIMIT times in a row); a fixed step above a later estimate stops the
    run. An element with det F <= 0 stops the run. Both stops raise ExplicitDynamicsError.

    contact_step_limit beta (default 0.5; None removes it): while contact is declared, the step is also capped so
    that omega_c dt <= beta, omega_c^2 = kappa omega_0^2 p_max being the contact springs' term of the stable-step
    bound. Velocity Verlet gains energy each time a one-sided penalty spring opens or closes, and the gain grows
    steeply with omega_c dt (one mass: +5e-4 per bounce at 0.5, +6.6 % at 1.27). A fixed time_step above this cap is
    refused like one above the estimate. result.contact_step_limited marks the outputs whose last step was set by
    the cap, and result.contact_step_product is omega_c dt of that step.
    """
    return _solve(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, mass_density=mass_density,
                  time=time, model=model, prescribed_displacement=prescribed_displacement,
                  prescribed_velocity=prescribed_velocity, initial_displacement=initial_displacement,
                  initial_velocity=initial_velocity, body_force_density=body_force_density, traction=traction,
                  mass_proportional_damping_coefficient=mass_proportional_damping_coefficient, time_step=time_step,
                  safety_factor=safety_factor, contact=contact, contact_penalty_factor=contact_penalty_factor,
                  contact_step_limit=contact_step_limit, artificial_viscosity=artificial_viscosity,
                  stress_output=stress_output, stress_points=stress_points, check_step=True)


def _solve(mesh, *, youngs_modulus, poisson_ratio, mass_density, time, model=None, prescribed_displacement=None,
           prescribed_velocity=None, initial_displacement=None, initial_velocity=None, body_force_density=None,
           traction=None, mass_proportional_damping_coefficient=None, time_step=None, safety_factor=0.9,
           contact=None, contact_penalty_factor=1.0, contact_step_limit=0.5, artificial_viscosity=None, check_step=True,
           stress_output=False, stress_points=None, _hook=None, _checkpoint=None):
    """The integrator; check_step=False (tests only) runs a fixed step without the stable-step check.

    _checkpoint=(path, seconds), private: the whole loop state is written to path at a checked state at most every
    seconds of wall time, and a call with an existing file at path resumes from it, bit-identically to an
    uninterrupted run. The file is only for the same engine version, machine and inputs (_explicit_resume); a
    mismatch is refused before the file is unpickled. Past its header the file is a pickle: use only one you wrote.
    The file stays after the run ends: a later call with equal inputs resumes from its last state. Warnings the loop
    gave before the file was written are given again on resume."""
    call = {k: v for k, v in locals().items() if k not in ("mesh", "_hook", "_checkpoint")}
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("time", time), ("initial_displacement", initial_displacement),
                        ("initial_velocity", initial_velocity), ("body_force_density", body_force_density),
                        ("traction", traction), ("time_step", time_step), ("safety_factor", safety_factor),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("contact_penalty_factor", contact_penalty_factor), ("contact_step_limit", contact_step_limit)):
        refuse_text(name, value)
    refuse_live(contact_step_limit, "contact_step_limit")
    if not isinstance(stress_output, (bool, np.bool_)):
        raise TypeError("stress_output must be True or False")
    if artificial_viscosity is not None and not isinstance(artificial_viscosity, ArtificialViscosity):
        raise TypeError("artificial_viscosity must be None or ArtificialViscosity(...)")
    if contact_step_limit is not None and (
            isinstance(contact_step_limit, (bool, np.bool_))
            or not isinstance(contact_step_limit, (int, float, np.integer, np.floating))
            or not 0 < contact_step_limit < 2):
        raise ValueError("contact_step_limit must be None or a number in (0, 2)")
    refuse_live(contact_penalty_factor, "contact_penalty_factor")
    if isinstance(contact_penalty_factor, (bool, np.bool_)) or not isinstance(
            contact_penalty_factor, (int, float, np.integer, np.floating)) \
            or not np.isfinite(contact_penalty_factor) or not contact_penalty_factor > 0:
        raise ValueError("contact_penalty_factor must be a positive finite number")
    if contact is not None and contact_penalty_factor > CONTACT_PENALTY_WARNING:
        warnings.warn(f"contact_penalty_factor {contact_penalty_factor:g} is far above the default 1: the contact "
                      f"springs are stiffer by that factor and the contact step cap shrinks the step by about "
                      f"{np.sqrt(contact_penalty_factor):.3g} times; a factor of 2 to 4 halves to quarters the "
                      "penalty error", ContactStepWarning, stacklevel=3)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("explicit dynamics takes a galerkin.Mesh3D (linear tetrahedra)")
    refuse_live(time, "time")
    times = real_array(time, "time")
    if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)) or not np.all(np.diff(times) > 0):
        raise ValueError("time must hold at least two strictly increasing finite output times in s")
    if isinstance(safety_factor, (bool, np.bool_)) or not isinstance(safety_factor, (int, float, np.floating)) \
            or not 0 < safety_factor <= 1:
        raise ValueError("safety_factor must be a number in (0, 1]")
    fixed_step = None
    if time_step is not None:
        if isinstance(time_step, (bool, np.bool_)) or not isinstance(time_step, (int, float, np.floating)) \
                or not np.isfinite(time_step) or not time_step > 0:
            raise ValueError("time_step must be None or a positive finite step in s")
        fixed_step = float(time_step)
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    plastic = isinstance(model, J2Plasticity)
    body = (_PlasticBody(mesh, youngs_modulus, poisson_ratio, mass_density, model) if plastic
            else _Body(mesh, youngs_modulus, poisson_ratio, mass_density, model))
    n = body.n
    pd = _prescribed(prescribed_displacement, "prescribed_displacement", n)
    pv = _prescribed(prescribed_velocity, "prescribed_velocity", n)
    both = set(pd) & set(pv)
    if both:
        node, comp = divmod(min(both), 3)
        raise ValueError(f"component ({node}, {comp}) is in both prescribed_displacement and prescribed_velocity")
    loads = _Loads(mesh, body, body_force_density, traction)
    u = _initial(initial_displacement, "initial_displacement", n).ravel()
    v = _initial(initial_velocity, "initial_velocity", n).ravel()
    mass = np.repeat(body.mass, 3)
    free = np.ones(3*n, dtype=bool)
    free[list(pd) + list(pv)] = False
    pd_keys, pv_keys = np.array(sorted(pd), dtype=int), np.array(sorted(pv), dtype=int)
    pd_histories = [pd[k] for k in pd_keys]

    def prescribed_at(time):
        return np.array([history(time) for history in pd_histories], dtype=float)

    t = float(times[0])
    scale = max(float(np.ptp(times)), np.finfo(float).tiny)*1e-6
    for k in pd_keys:
        u[k] = pd[k](t)
        # one-sided, second order: the history is never evaluated before time[0]
        v[k] = (4*pd[k](t + scale) - pd[k](t + 2*scale) - 3*u[k])/(2*scale)
    for k in pv_keys:
        v[k] = pv[k](t)
    try:
        f_int, energy = body.internal(u.reshape(-1, 3))
        if plastic:
            # an initial_displacement beyond yield is returned at the start: the returned state is the state of
            # time[0] (its equivalent_plastic_strain is reported there) and the books start from its elastic
            # energy; the plastic work of that return is done before time[0] and is not booked
            body.commit()
        visc = None if artificial_viscosity is None else _Viscosity(body, artificial_viscosity)
        # with bulk viscosity the highest mode is damped at xi >= C_l: the estimate is cut by that factor
        visc_factor = 1.0 if visc is None else _viscous_factor(visc.c_l)
        estimate = body.stable_step(u.reshape(-1, 3))*visc_factor
    except _InvertedNode as exc:
        raise ValueError(f"the initial state has a node with J_a <= 0 ({exc.node})") from None
    except _Inverted as exc:
        raise ValueError(f"the initial state has an inverted element ({exc.element})") from None
    # contact: penalty springs k = kappa m_a omega_0^2, omega_0^2 the element bound at the initial state
    touch = None
    pairs = None
    extra = 0.0
    omega_c = np.nan
    contact_cap = np.inf
    rigid, declared, selfs = _split_contact(contact, mesh)
    omega0_sq = (2.0/estimate)**2
    if rigid:
        body_estimate = estimate
        touch = _Contact(mesh, body, rigid, float(contact_penalty_factor), omega0_sq,
                         [k//3 for k in list(pd) + list(pv)])
        extra = touch.extra
        estimate = body.stable_step(u.reshape(-1, 3), extra)*visc_factor
        shift = touch.shift(t)
        try:
            gap0, _ = touch.geometry(u.reshape(-1, 3), shift)
        except _CenterReached as exc:
            raise ValueError(f"contact node {exc.node} is at the centre of a rigid sphere") from None
        # a node placed exactly on a surface can have a gap of rounding size below zero (a rotated plane):
        # gaps above -64 eps times the size of the coordinates are taken as contact, not refused
        x0 = mesh.nodes + u.reshape(-1, 3)
        rounding = 64*np.finfo(float).eps*max(float(np.max(np.abs(x0))), float(np.ptp(x0, axis=0).max()),
                                              float(np.max(np.abs(touch.origin))),
                                              max([s.radius for s in touch.surfaces if isinstance(s, RigidSphere3D)],
                                                  default=0.0))
        inside = np.flatnonzero(gap0 < -rounding)
        if inside.size:
            shown = ", ".join(str(int(k)) for k in np.unique(touch.node[inside])[:10])
            raise ValueError(f"the initial state penetrates a rigid surface at contact node(s) {shown}, deepest by "
                             f"{-float(np.min(gap0)):.3g} m (rounding level {rounding:.3g} m): start with every "
                             "contact node on or outside its surfaces")
        if touch.faces:
            _, _, face_force0, face_omega_sq, face_gap = touch.face_step(u.reshape(-1, 3), touch.surface_shift(t))
            if face_gap < -rounding:
                raise ValueError(f"the initial state has a face {-face_gap:.3g} m inside a rigid sphere: start with "
                                 "every contact face on or outside its surfaces")
        stick = np.zeros((len(touch.node), 3))
        pair_force = np.zeros((len(touch.node), 3))
        omega_c, contact_cap = contact_step_cap((2.0/body_estimate)**2, touch.multiplicity,
                                                contact_penalty_factor=contact_penalty_factor,
                                                contact_step_limit=contact_step_limit)
        f_c = np.zeros(3*n)
        contact_energy = 0.0
        min_gap = float(np.min(gap0))
    pair_state = None
    pair_omega_sq = 0.0
    faces_on = touch is not None and bool(touch.faces)
    if not faces_on:
        face_force0, face_omega_sq = None, 0.0
    if declared or selfs:
        pairs = _pair_contact.PairContact(mesh, body.mass, declared, float(contact_penalty_factor), omega0_sq,
                                          selfs)
        u3 = u.reshape(-1, 3)
        # the initial state is a first detection: searched to the largest edge, a node inside the other body within
        # FIRST_DEPTH of its face's shortest edge forms a pair; deeper ones would be ignored, so they are refused
        try:
            pair_state, pair_force0, pair_energy0, _, pair_gap, pair_omega_sq = pairs.step(
                u3, u3, pairs.initial_state(pairs.initial_reach))
        except _pair_contact.PairTooDeep as exc:
            if exc.kind == "spring":
                raise ValueError(f"the initial state pairs self-contact node {exc.node} with a face it has no area "
                                 "facing") from None
            if exc.kind == "lost":
                raise ValueError(f"the initial state has self-contact node {exc.node} inside another part of its body, "
                                 f"{exc.depth:.3g} m behind its nearest face, with no face of that part to pair it "
                                 "with: start with the body apart from itself") from None
            raise ValueError(f"the initial state has node {exc.node} {exc.depth:.3g} m inside a paired surface: start "
                             "with the paired bodies apart, touching or overlapping by less than "
                             f"{_pair_contact.FIRST_DEPTH:g} of the shortest face edge") from None
        # a node in an element of the other body without a pair (rejected: deeper than FIRST_DEPTH; or not found
        # by the search) would pass through in silence: refused. A node touching the other body is found (outside
        # or paired); one beyond a thin body's other face lies in none of its elements and is no penetration
        inside = pairs.inside_other_body(mesh.nodes + u3)
        status = pair_state["status"]
        bad = np.flatnonzero(inside & ((status == _pair_contact.REJECTED) | (status == _pair_contact.NONE)))
        if bad.size:
            shown = ", ".join(str(int(k)) for k in np.unique(pairs.node[bad])[:10])
            known = pair_state["gap"][bad]
            known = known[np.isfinite(known)]
            depth = (f", deepest found {-float(np.min(known)):.3g} m" if known.size and np.min(known) < 0 else "")
            raise ValueError(f"the initial state has {len(np.unique(pairs.node[bad]))} node(s) inside the other body of "
                             f"a pair beyond {_pair_contact.FIRST_DEPTH:g} of the face's reference length (its shortest "
                             f"edge, or the element's height): node(s) {shown}{depth}; start with the paired bodies "
                             "apart, touching or overlapping by less")
        # a formed starting pair deeper than INITIAL_DEPTH of its face's reference length stores a spring energy
        # that throws the bodies apart (0.2 of a cell gave 22 times the kinetic energy): refused with the amount;
        # a shallower one (a pressed start) has its force and energy at t0 and is booked in the balance
        formed0 = pair_state["status"] == _pair_contact.PAIRED
        deep0 = formed0 & (-pair_state["gap"] > _pair_contact.INITIAL_DEPTH*pair_state["reference"])
        if deep0.any():
            worst = int(np.argmax(np.where(deep0, -pair_state["gap"]/pair_state["reference"], -np.inf)))
            raise ValueError(f"the initial state overlaps a paired surface at {len(np.unique(pairs.node[deep0]))} "
                             f"node(s), deepest {-float(pair_state['gap'][worst]):.3g} m at node {int(pairs.node[worst])} "
                             f"({-float(pair_state['gap'][worst]/pair_state['reference'][worst]):.3g} of its face's "
                             f"reference length, above {_pair_contact.INITIAL_DEPTH:g}); its penalty springs would "
                             f"start with {pair_energy0:.3g} J: start with the paired bodies apart or touching")
    contact_on = touch is not None or pairs is not None
    pair_omega_sq = pair_omega_sq + face_omega_sq
    pair_cap = [np.inf]

    def pair_allowed(omega_sq):
        """The largest step the pairs allow: the element estimate with omega_c^2 added (Weyl), and the cap."""
        if omega_sq <= 0:
            return np.inf
        bound = safety_factor*2.0/np.sqrt((2.0/estimate)**2 + omega_sq)
        if contact_step_limit is not None:
            bound = min(bound, float(contact_step_limit)/np.sqrt(omega_sq))
        return bound

    if check_step and fixed_step is not None and fixed_step > estimate:
        told = told_apart(fixed_step, estimate)
        raise ValueError(f"time_step {told[0]} s is above the stable-step estimate {told[1]} s")
    # pairs (and face points) formed at the start set the step from the first step on: a pressed start released in
    # one step is never cut afterwards
    if pair_omega_sq > 0:
        if check_step and fixed_step is not None and fixed_step > pair_allowed(pair_omega_sq)*(1 + 1e-12):
            raise ValueError(f"time_step {fixed_step:.6g} s is above the step the paired surfaces allow at the start "
                             f"{pair_allowed(pair_omega_sq):.6g} s (omega_c {np.sqrt(pair_omega_sq):.6g} 1/s)")
        pair_cap[0] = pair_allowed(pair_omega_sq)
    if check_step and fixed_step is not None and fixed_step > contact_cap:
        told = told_apart(fixed_step, contact_cap)
        raise ValueError(f"time_step {told[0]} s is above the contact step cap {told[1]} s "
                         f"(contact_step_limit {contact_step_limit:g} over omega_c {omega_c:.6g} 1/s)")
    if check_step and fixed_step is not None and fixed_step > pair_allowed(pair_omega_sq):
        raise ValueError(f"time_step {fixed_step:.6g} s is above the step the paired surfaces allow "
                         f"{pair_allowed(pair_omega_sq):.6g} s (omega_c {np.sqrt(pair_omega_sq):.6g} 1/s)")
    f_ext = loads(t, n).ravel()
    f_int = f_int.ravel()
    # the element holding each stress point (reference positions)
    history_elements = None if stress_points is None else _elements_holding(mesh, stress_points)
    record = {k: [] for k in ("time", "u", "v", "k", "w", "ext", "damp", "err", "lin", "ang", "imp", "est", "dt",
                              "reaction", "interp", "fc", "ec", "df", "ws", "gap", "dp", "dv", "ep", "p", "climit",
                              "cprod",
                              "cfreq", "cross", "cimp", "sig", "sh_t", "sh")}
    last_reaction = [np.zeros(3*n)]
    acc = dict(ext=0.0, damp=0.0, imp=np.zeros(3), fric=0.0, surf=0.0, plastic=0.0, visc=0.0)
    # EnergyBalanceWarning: the largest |balance error| over the steps (and its time) and the largest energy scale;
    # kept in acc so that a step redone from the checkpoint drops its values
    acc.update(err_max=0.0, err_t=float(t), scale_max=0.0)
    # the impulse of the contact forces alone (N s), trapezoidal per step as impulse
    acc["cimp"] = np.zeros(3)
    cimp_books = [None]
    # the contact state at the current step: nodal contact force, pair forces, stick forces, energy, smallest gap
    cs = dict(f_c=np.zeros(3*n), pair=None, stick=None, energy=0.0, gap=np.nan, pstate=pair_state,
              pomega=float(np.sqrt(pair_omega_sq)), fsurf=face_force0, peaks={}, f_q=np.zeros(3*n),
              xi=0.0 if visc is None else visc.c_l)
    if touch is not None:
        cs.update(pair=pair_force, stick=stick, gap=min_gap)
    if pairs is not None:
        # the gap of the outside and formed pairs only, as at every step (a rejected pair is no penetration: a block
        # above a plate 2 mm thick read -0.0021 at the first output)
        seen = (pair_state["status"] == _pair_contact.OUTSIDE) | (pair_state["status"] == _pair_contact.PAIRED)
        cs.update(gap=_least_gap(cs["gap"], float(np.min(pair_state["gap"][seen])) if seen.any() else np.inf))
        # the pairs formed at the start act from t0, and their energy is in the starting books
        cs.update(f_c=cs["f_c"] + pair_force0, energy=cs["energy"] + pair_energy0)
    # UndeclaredContactWarning: the connected bodies, each node's starting overlap, and the first detection per pair
    # of bodies (kept in cs, so that a step redone from the checkpoint drops it)
    overlap = overlap_start = None
    labels = _bodies(mesh)
    if len(labels) and int(labels.max()) >= 1:
        overlap = _pair_contact.UndeclaredOverlap(mesh, labels)
        overlap_master = None if pairs is None else {
            master: int(labels[pairs.tags[master].tri[0, 0]]) for _, master in pairs.passes if len(pairs.tags[master].tri)}

        formed_cache = [None, None]

        def overlap_formed(pstate):
            """The sorted keys body*N + node of the nodes in a formed pair against body (the same array while the
            pair status is unchanged)."""
            if pairs is None:
                return None
            status = pstate["status"]
            if formed_cache[0] is not None and np.array_equal(formed_cache[0], status):
                return formed_cache[1]
            keys = [overlap_master[master]*n + pairs.node[sl][status[sl] == _pair_contact.PAIRED]
                    for (slave, master), sl in zip(pairs.passes, pairs.slices) if master in overlap_master]
            formed_cache[:] = [status.copy(), np.unique(np.concatenate(keys)) if keys else np.zeros(0, dtype=np.int64)]
            return formed_cache[1]

        worst = overlap.begin(mesh.nodes + u.reshape(-1, 3), overlap_formed(pair_state))
        if worst is not None:
            k, b, d, lim = worst
            overlap_start = (k, int(labels[k]), b, d, lim, float(t))
    cs["uw"] = ()
    start_energy = 0.5*float(mass @ (v*v)) + energy + cs["energy"]
    acc["scale_max"] = start_energy
    last_dt = [0.0]

    def balance(kin, energy, contact_energy):
        """K + W + E_c - W_ext - W_s + D + D_f - (K + W + E_c)(t0) of the current bookkeeping."""
        return (kin + energy + contact_energy - acc["ext"] - acc["surf"] + acc["damp"] + acc["fric"] + acc["plastic"]
                + acc["visc"] - start_energy)

    def store(t, u, v, energy, estimate, interpolated=False, books=None, sigma=None):
        """Append an output. books = (ext, damp, imp, err, reaction, contact force, contact energy, friction
        dissipation, surface work, gap, plastic work, ep, pressure) overrides the current values (interpolation)."""
        x = body.nodes + u.reshape(-1, 3)
        mv = (mass*v).reshape(-1, 3)
        kin = 0.5*float(mass @ (v*v))
        ext, damp, imp, err, reaction, f_c, e_c, d_f, w_s, gap, d_p, ep, pressure, d_v = books if books is not None else (
            acc["ext"], acc["damp"], acc["imp"].copy(), balance(kin, energy, cs["energy"]), last_reaction[0],
            cs["f_c"], cs["energy"], acc["fric"], acc["surf"], cs["gap"], acc["plastic"],
            body.ep.copy() if plastic else _NONE, body.pressure(u.reshape(-1, 3)) if plastic else _NONE, acc["visc"])
        record["time"].append(t)
        record["u"].append(u.reshape(-1, 3).copy())
        record["v"].append(v.reshape(-1, 3).copy())
        record["k"].append(kin)
        record["w"].append(energy)
        record["ext"].append(ext)
        record["damp"].append(damp)
        record["err"].append(err)
        record["lin"].append(mv.sum(axis=0))
        record["ang"].append(np.cross(x, mv).sum(axis=0))
        record["imp"].append(imp)
        record["est"].append(estimate)
        record["dt"].append(last_dt[0])
        record["reaction"].append(reaction.reshape(-1, 3).copy())
        record["interp"].append(interpolated)
        record["fc"].append(f_c.reshape(-1, 3).copy())
        record["ec"].append(e_c)
        record["df"].append(d_f)
        record["ws"].append(w_s)
        record["gap"].append(gap)
        record["dp"].append(d_p)
        record["dv"].append(d_v)
        record["ep"].append(ep if plastic or not stress_output else np.zeros(len(body.tets)))
        record["p"].append(pressure)
        if stress_output:
            record["sig"].append(_voigt(body.cauchy(u.reshape(-1, 3))) if sigma is None else sigma)
        record["climit"].append(fixed_step is None and min(contact_cap, pair_cap[0]) < safety_factor*estimate)
        if pairs is None and not faces_on:
            record["cprod"].append(omega_c*last_dt[0])
        else:
            rigid_sq = 0.0 if touch is None else omega_c**2
            record["cprod"].append(float(np.sqrt(rigid_sq + cs["pomega"]**2))*last_dt[0])
        record["cfreq"].append(cs["pomega"])
        # EdgeCrossingWarning: per pass, the edges of its slave tag through the master tag's faces with no formed
        # pair at either end, at this output (kept in the record, so that a rollback drops it)
        record["cross"].append(None if pairs is None else pairs.crossings(x, cs["pstate"]["status"]))
        record["cimp"].append(acc["cimp"].copy() if books is None else cimp_books[0])

    # the strain energy of the strain that rounding of the positions makes: below it the balance is not judged
    rounding_strain = (ENERGY_BALANCE_ROUNDING_MARGIN*np.finfo(float).eps*float(np.max(np.abs(mesh.nodes)))
                       * float(np.max(np.linalg.norm(body.gradients, axis=2))))
    energy_floor = 0.5*rounding_strain**2*float(body.volumes @ (body.lame + 2.0*body.shear))

    def energy_status():
        """'judged' or 'not judged: below rounding', for the steps taken so far."""
        return "judged" if acc["scale_max"] > energy_floor else "not judged: below rounding"

    def result():
        if not record["time"]:
            return None
        arrays = {k: np.array(v) for k, v in record.items()}
        out = ExplicitDynamics3DResult(
            time=arrays["time"], displacement=arrays["u"], velocity=arrays["v"], kinetic_energy=arrays["k"],
            strain_energy=arrays["w"], external_work=arrays["ext"], dissipated_energy=arrays["damp"],
            energy_balance_error=arrays["err"], linear_momentum=arrays["lin"], angular_momentum=arrays["ang"],
            impulse=arrays["imp"], stable_time_step=arrays["est"], time_step=arrays["dt"],
            reaction_force=arrays["reaction"], interpolated=arrays["interp"].astype(bool),
            contact_force=arrays["fc"], contact_energy=arrays["ec"], frictional_dissipated_energy=arrays["df"],
            rigid_surface_work=arrays["ws"], minimum_gap=arrays["gap"], plastic_dissipated_energy=arrays["dp"],
            viscous_dissipated_energy=arrays["dv"],
            equivalent_plastic_strain=arrays["ep"], pressure=arrays["p"],
            contact_step_limited=arrays["climit"].astype(bool), contact_step_product=arrays["cprod"],
            contact_frequency=arrays["cfreq"], contact_impulse=np.array(record["cimp"], dtype=float).reshape(-1, 3),
            largest_energy_balance_error=float(acc["err_max"]), largest_energy_balance_error_time=float(acc["err_t"]),
            energy_scale=float(acc["scale_max"]), energy_balance_status=energy_status(),
            step_count=steps[0],
            rollback_count=rollbacks_total[0],
            cauchy_stress=(np.array(record["sig"]) if stress_output else np.zeros((len(record["time"]), 0, 6))),
            von_mises_stress=(_von_mises(np.array(record["sig"])) if stress_output
                              else np.zeros((len(record["time"]), 0))),
            stress_history=None if history_elements is None else StressHistory(
                points=np.array(stress_points, dtype=float), elements=history_elements.copy(),
                time=np.array(record["sh_t"]), cauchy_stress=np.array(record["sh"]),
                von_mises_stress=_von_mises(np.array(record["sh"]))))
        for name in ("time", "displacement", "velocity", "kinetic_energy", "strain_energy", "external_work",
                     "dissipated_energy", "energy_balance_error", "linear_momentum", "angular_momentum",
                     "impulse", "stable_time_step", "time_step", "reaction_force", "interpolated", "contact_force",
                     "contact_energy", "frictional_dissipated_energy", "rigid_surface_work", "minimum_gap",
                     "plastic_dissipated_energy", "viscous_dissipated_energy", "equivalent_plastic_strain", "pressure",
                     "contact_step_limited", "contact_step_product", "contact_frequency", "contact_impulse",
                     "cauchy_stress", "von_mises_stress"):
            getattr(out, name).flags.writeable = False
        if out.stress_history is not None:
            for name in ("points", "elements", "time", "cauchy_stress", "von_mises_stress"):
                getattr(out.stress_history, name).flags.writeable = False
        return out

    def failed(t, u, v, energy, estimate):
        """The partial result with the last valid state (t, u, v) appended after the outputs reached (and the
        UndeclaredContactWarnings of the steps kept: bodies passing through each other often end a run early)."""
        if t > record["time"][-1]:
            store(t, u, v, energy, np.nan if estimate is None else estimate)
        if overlap is not None:
            _warn_overlaps(cs["uw"], overlap_start, _body_names(mesh, labels), 5)
        return result()

    steps = [0]
    rollbacks_total = [0]
    store(t, u, v, energy, estimate)
    # the stress history at every step kept (in the record, so that a step redone from the checkpoint drops it and
    # the resume file carries it)

    def remember(t, u):
        if history_elements is not None:
            record["sh_t"].append(float(t))
            record["sh"].append(_voigt(body.cauchy(u.reshape(-1, 3), history_elements)))
    remember(t, u)
    last = len(times) - 1

    def commensurate(span, step):
        k = round(span/step)
        return k if k >= 1 and abs(span - k*step) <= 1e-9*span else 0

    # The step of the run, h, never increases: a step that changes back and forth (unequal output intervals, an
    # estimate that follows a vibration) pumps energy into a mode at any step size. Each output interval that is a
    # whole number of steps is landed on exactly; the others are passed with steps of h, and the outputs inside a
    # step are interpolated. The last output is always landed on, with equal steps. plan is (goal, steps left)
    # for a landing, or None between plans; free marks steps of h without a landing goal.
    h = None
    plan = None
    on_output = True
    checkpoint = None
    since_check = 0
    rollbacks = 0
    max_used = 0.0
    output = 1
    if _checkpoint is not None:
        import time as _time
        from . import _explicit_resume as resume
        resume_path, resume_every = Path(_checkpoint[0]), float(_checkpoint[1])
        live = {"body": body, "pairs": pairs, "touch": touch, "visc": visc, "mesh": mesh}
        resume_sig = resume.signature(mesh, call)
        objects = {name: obj for name, obj in live.items() if obj is not None and name != "mesh"}
        if resume_path.exists():
            state = resume.read(resume_path, resume_sig, live)
            (t, u, v, f_int, f_ext, energy, estimate, h, plan, on_output, since_check, rollbacks, max_used,
             output) = state["locals"]
            acc.clear(); acc.update(state["acc"])
            cs.clear(); cs.update(state["cs"])
            for key in record:
                record[key][:] = state["record"][key]
            steps[:], rollbacks_total[:], last_dt[:] = state["steps"], state["rollbacks_total"], state["last_dt"]
            last_reaction[:], pair_cap[:], cimp_books[:] = state["last_reaction"], state["pair_cap"], state["cimp_books"]
            for name, obj in objects.items():
                vars(obj).update(state["objects"][name])
            # the warnings the loop gave before the file was written are given again, so that the resumed run's log
            # is the whole run's (the end-of-run warnings come from the restored books)
            if touch is not None and touch.jump_message is not None:
                warnings.warn(touch.jump_message, ContactStepWarning, stacklevel=3)
        resume_saved = _time.monotonic()
    while output < len(times):
        if checkpoint is None and _checkpoint is not None and _time.monotonic() - resume_saved >= resume_every:
            resume.write(resume_path, resume_sig, {
                "locals": (t, u, v, f_int, f_ext, energy, estimate, h, plan, on_output, since_check, rollbacks,
                           max_used, output),
                "acc": dict(acc), "cs": dict(cs), "record": {key: list(val) for key, val in record.items()},
                "steps": list(steps), "rollbacks_total": list(rollbacks_total), "last_dt": list(last_dt),
                "last_reaction": list(last_reaction), "pair_cap": list(pair_cap), "cimp_books": list(cimp_books),
                "objects": {name: resume.attributes(obj, live) for name, obj in objects.items()}}, live)
            resume_saved = _time.monotonic()
        if checkpoint is None:
            checkpoint = (t, u.copy(), v.copy(), f_int.copy(), f_ext.copy(), energy, dict(acc, imp=acc["imp"].copy(), cimp=acc["cimp"].copy()),
                          steps[0], output, {k: len(x) for k, x in record.items()}, h,
                          None if plan is None else list(plan), on_output, last_reaction[0].copy(),
                          {key: (value.copy() if isinstance(value, np.ndarray) else value) for key, value in cs.items()},
                          body.snapshot() if plastic else None)
            max_used = 0.0
        cap = fixed_step if fixed_step is not None else min(safety_factor*estimate, contact_cap, pair_cap[0])
        if h is None:
            # a step that divides the median output interval: a uniform list is landed on at every output, and a
            # single short interval does not set a small step for the whole run
            span = float(np.median(np.diff(times)))
            h = span/max(1, int(np.ceil(span/cap*(1 - 1e-12))))
        if plan is None:
            span = float(times[output]) - t
            k = commensurate(span, h) if on_output else 0
            if output == last:
                plan = [last, max(1, int(np.ceil((float(times[last]) - t)/h*(1 - 1e-12))))]
            elif k:
                plan = [output, k]
            else:
                plan = [None, 0]
        if plan[0] is None and t + h*(1 + 1e-9) >= float(times[last]):
            plan = [last, max(1, int(np.ceil((float(times[last]) - t)/h*(1 - 1e-12))))]
        if plan[0] is not None:
            goal_time = float(times[plan[0]])
            dt = (goal_time - t)/plan[1]
            if dt > cap*(1 + 1e-12):
                # the estimate fell below the step: finish this landing with equal steps under it, then keep a step
                # that divides the next output interval (uniform lists stay commensurate)
                plan[1] = max(1, int(np.ceil((goal_time - t)/cap*(1 - 1e-12))))
                dt = (goal_time - t)/plan[1]
                if plan[0] < last:
                    span = float(times[plan[0] + 1]) - goal_time
                    h = span/max(1, int(np.ceil(span/cap*(1 - 1e-12))))
                else:
                    h = dt
            landing = plan[1] == 1
        else:
            if h > cap*(1 + 1e-12):
                h = cap
            dt = h
            landing = False
        final = landing and plan[0] == last
        t_new = goal_time if landing else t + dt
        # first half-step
        a = (f_ext - f_int)/mass if not contact_on else (f_ext + cs["f_c"] - f_int)/mass
        damp = alpha*dt/4
        v_half = np.where(free, ((1 - damp)*v + 0.5*dt*a)/(1 + damp), v + 0.5*dt*a)
        u_new = u + dt*v_half
        t_mid = 0.5*(t + t_new)
        for k in pv_keys:
            v_half[k] = pv[k](t_mid)
            u_new[k] = u[k] + dt*v_half[k]
        if pd_histories:
            u_new[pd_keys] = prescribed_at(t_new)
            v_half[pd_keys] = (u_new[pd_keys] - u[pd_keys])/dt
        try:
            f_int_new, energy_new = body.internal(u_new.reshape(-1, 3))
            if visc is not None:
                # the viscous force at u_new from the step's rate, taken with the internal force from here on
                f_q_new, xi_new = visc.step(u.reshape(-1, 3), u_new.reshape(-1, 3), dt)
                f_int_new = f_int_new + f_q_new.reshape(-1, 3)
        except _Inverted as exc:
            raise ExplicitDynamicsError(
                f"{_inversion(exc)} in the step from t = {t:.9g} s",
                result=failed(t, u, v, energy, estimate),
                element=None if isinstance(exc, _InvertedNode) else exc.element) from None
        f_int_new = f_int_new.ravel()
        f_ext_new = loads(t_new, n).ravel()
        cut = False
        if not contact_on:
            a_new = (f_ext_new - f_int_new)/mass
        else:
            friction, contact_energy_new, gap_new = 0.0, 0.0, np.inf
            if touch is not None:
                shift0, shift1 = touch.shift(t), touch.shift(t_new)
                if not touch.jump_warned:
                    moved = np.linalg.norm(shift1 - shift0, axis=1)
                    beyond = moved > touch.shortest_edge[touch.surface]
                    if np.any(beyond):
                        touch.jump_warned = True
                        k = int(np.flatnonzero(beyond)[0])
                        told = told_apart(moved[k], touch.shortest_edge[touch.surface[k]], spec=".3g")
                        touch.jump_message = (
                            f"rigid surface {int(touch.surface[k])} moves {told[0]} m in the step from "
                            f"t = {t:.9g} s, more than the shortest edge of its contact faces "
                            f"({told[1]} m): it can pass nodes without a "
                            "force; give it a continuous displacement history or a smaller time_step")
                        warnings.warn(touch.jump_message, ContactStepWarning, stacklevel=3)
                try:
                    pair_new, stick_new, friction, contact_energy_new, gap_new = touch.step(
                        u.reshape(-1, 3), u_new.reshape(-1, 3), shift0, shift1, cs["stick"])
                except _CenterReached as exc:
                    raise ExplicitDynamicsError(
                        f"contact node {exc.node} reached the centre of a rigid sphere in the step from t = {t:.9g} s",
                        result=failed(t, u, v, energy, estimate)) from None
                f_c_new = touch.nodal(pair_new)
            else:
                f_c_new = np.zeros(3*n)
            omega_sq_new = 0.0
            if faces_on:
                f_f, e_f, fsurf_new, omega_f, g_f = touch.face_step(u_new.reshape(-1, 3), touch.surface_shift(t_new))
                f_c_new = f_c_new + f_f
                contact_energy_new += e_f
                gap_new = _least_gap(gap_new, g_f)
                omega_sq_new += omega_f
            if pairs is not None:
                try:
                    pstate_new, f_p, e_p, d_pair, g_p, omega_p = pairs.step(u.reshape(-1, 3), u_new.reshape(-1, 3),
                                                                            cs["pstate"], _pair_contact.SKIN_SEARCH)
                except _pair_contact.PairTooDeep as exc:
                    if exc.kind == "first":
                        raise ExplicitDynamicsError(
                            f"self-contact node {exc.node} was first found {exc.depth:.3g} m inside another part of "
                            f"its body in the step from t = {t:.9g} s, beyond {_pair_contact.FIRST_DEPTH:g} of the "
                            f"face's reference length ({exc.edge:.3g} m): it passed in one step; use a smaller "
                            "time_step or safety_factor", result=failed(t, u, v, energy, estimate)) from None
                    if exc.kind == "lost":
                        raise ExplicitDynamicsError(
                            f"self-contact node {exc.node} is inside another part of its body in the step from "
                            f"t = {t:.9g} s, {exc.depth:.3g} m behind its nearest face, and no face of that part was "
                            "found to pair it with: it passed in silence; use a smaller time_step or safety_factor",
                            result=failed(t, u, v, energy, estimate)) from None
                    if exc.kind == "spring":
                        raise ExplicitDynamicsError(
                            f"self-contact node {exc.node} pairs in the step from t = {t:.9g} s with a face that none "
                            "of its own faces looks toward (no area for its spring)",
                            result=failed(t, u, v, energy, estimate)) from None
                    raise ExplicitDynamicsError(
                        f"contact node {exc.node} went {exc.depth:.3g} m into a paired surface in the step from "
                        f"t = {t:.9g} s, beyond {_pair_contact.STOP_DEPTH:g} of its face's reference length "
                        f"({exc.edge:.3g} m: the shortest edge, or the element's height on a thin body): the bodies "
                        "passed through each other; use a smaller time_step or a larger contact_penalty_factor",
                        result=failed(t, u, v, energy, estimate)) from None
                f_c_new = f_c_new + f_p
                friction += d_pair
                contact_energy_new += e_p
                gap_new = _least_gap(gap_new, g_p)
                omega_sq_new += omega_p
            if pairs is not None or faces_on:
                # the pairs and face points of this step may allow a smaller step than the one taken: cut it and
                # redo from the check
                allowed = pair_allowed(omega_sq_new)
                if check_step and dt > allowed*(1 + 1e-12):
                    if fixed_step is not None:
                        raise ExplicitDynamicsError(
                            f"time_step {fixed_step:.6g} s is above the step the paired surfaces allow "
                            f"{allowed:.6g} s at t = {t:.9g} s (omega_c {np.sqrt(omega_sq_new):.6g} 1/s)",
                            result=failed(t, u, v, energy, estimate))
                    pair_cap[0] = min(pair_cap[0], allowed)
                    cut = True
            gap_new = np.nan if not np.isfinite(gap_new) else gap_new
            a_new = (f_ext_new + f_c_new - f_int_new)/mass
        v_new = np.where(free, ((1 - damp)*v_half + 0.5*dt*a_new)/(1 + damp), v_half + 0.5*dt*a_new)
        for k in pv_keys:
            v_new[k] = pv[k](t_new)
        if pd_histories:
            # the velocity of a prescribed displacement: a central difference of its history (second order)
            if final:
                # one-sided, second order at the last output: the history is never evaluated after time[-1]
                v_new[pd_keys] = (3*u_new[pd_keys] - 4*prescribed_at(t_new - 0.5*dt) + prescribed_at(t_new - dt))/dt
            else:
                v_new[pd_keys] = (prescribed_at(t_new + 0.5*dt) - prescribed_at(t_new - 0.5*dt))/dt
        # reaction forces on prescribed components over each half-step, and the bookkeeping
        if not contact_on:
            r1 = np.where(free, 0.0, mass*(v_half - v)/(0.5*dt) - (f_ext - f_int))
            r2 = np.where(free, 0.0, mass*(v_new - v_half)/(0.5*dt) - (f_ext_new - f_int_new))
        else:
            # the contact force on a prescribed component is taken by its reaction
            r1 = np.where(free, 0.0, mass*(v_half - v)/(0.5*dt) - (f_ext + cs["f_c"] - f_int))
            r2 = np.where(free, 0.0, mass*(v_new - v_half)/(0.5*dt) - (f_ext_new + f_c_new - f_int_new))
        cimp_before = acc["cimp"].copy()
        before = (acc["ext"], acc["damp"], acc["imp"].copy(), balance(0.5*float(mass @ (v*v)), energy, cs["energy"]),
                  last_reaction[0], cs["f_c"], cs["energy"], acc["fric"], acc["surf"], acc["plastic"], acc["visc"])
        if plastic:
            # the plastic work of this step, booked with the step's other work (the state is committed below)
            ep_before = body.ep
            acc["plastic"] += body.step_work()
        du = u_new - u
        acc["ext"] += 0.5*float((f_ext + f_ext_new) @ du)
        if visc is not None:
            # the work of the viscous forces on the step's motion, trapezoidal as every other force: dissipated
            acc["visc"] += 0.5*float((cs["f_q"] + f_q_new) @ du)
        acc["ext"] += 0.5*dt*float(r1 @ (0.5*(v + v_half)) + r2 @ (0.5*(v_half + v_new)))
        if alpha:
            m_free = np.where(free, mass, 0.0)
            acc["damp"] += alpha*0.5*dt*float(m_free @ (0.25*(v + v_half)**2 + 0.25*(v_half + v_new)**2))
        acc["imp"] += (0.5*dt*(f_ext + f_ext_new + r1 + r2)).reshape(-1, 3).sum(axis=0)
        if contact_on:
            step_contact_impulse = (0.5*dt*(cs["f_c"] + f_c_new)).reshape(-1, 3).sum(axis=0)
            acc["imp"] += step_contact_impulse
            acc["cimp"] = acc["cimp"] + step_contact_impulse
            acc["fric"] += friction
        if touch is not None:
            # the work of the moving surfaces on the body: the pair forces along the surface translations
            acc["surf"] += 0.5*float(np.sum((cs["pair"] + pair_new)*(shift1 - shift0)))
            if faces_on:
                # the face points' forces on the body along their spheres' translations
                acc["surf"] += 0.5*float(np.sum((cs["fsurf"] + fsurf_new)*(touch.surface_shift(t_new)
                                                                          - touch.surface_shift(t))))
        if _hook is not None:
            _hook(t_new, u_new, v_new)
        # outputs strictly inside this step: cubic Hermite interpolation of the two states
        while output < len(times) and not (landing and output == plan[0]) and float(times[output]) < t_new:
            tau = float(times[output])
            q = (tau - t)/dt
            u_i, v_i = _hermite(u, v, u_new, v_new, dt, q)
            if pd_histories:
                u_i[pd_keys] = prescribed_at(tau)
            for k in pv_keys:
                v_i[k] = pv[k](tau)
            try:
                w_i = body.energy(u_i.reshape(-1, 3))
            except _Inverted:
                w_i = (1 - q)*energy + q*energy_new
            e_c_new = 0.0 if not contact_on else contact_energy_new
            f_c_after = cs["f_c"] if not contact_on else f_c_new
            after_err = balance(0.5*float(mass @ (v_new*v_new)), energy_new, e_c_new)
            gap_i = np.nan
            if touch is not None:
                try:
                    gap_i = float(np.min(touch.geometry(u_i.reshape(-1, 3), touch.shift(tau))[0]))
                except _CenterReached:
                    gap_i = np.nan
            if pairs is not None:
                gap_i = _least_gap(np.inf if np.isnan(gap_i) else gap_i, pairs.gaps(u_i.reshape(-1, 3), pstate_new))
                gap_i = np.nan if not np.isfinite(gap_i) else gap_i
            books = ((1 - q)*before[0] + q*acc["ext"], (1 - q)*before[1] + q*acc["damp"],
                     (1 - q)*before[2] + q*acc["imp"], (1 - q)*before[3] + q*after_err,
                     (1 - q)*before[4] + q*r2, (1 - q)*before[5] + q*f_c_after, (1 - q)*before[6] + q*e_c_new,
                     (1 - q)*before[7] + q*acc["fric"], (1 - q)*before[8] + q*acc["surf"], gap_i,
                     (1 - q)*before[9] + q*acc["plastic"],
                     (1 - q)*ep_before + q*body.pending[1] if plastic else _NONE,
                     body.pressure(u_i.reshape(-1, 3)) if plastic else _NONE,
                     (1 - q)*before[10] + q*acc["visc"])
            last_dt[0] = dt
            cimp_books[0] = (1 - q)*cimp_before + q*acc["cimp"]
            # the stress tensor linearly between the two steps' own (the plastic state exists only at steps)
            sigma_i = None if not stress_output else (
                (1 - q)*_voigt(body.cauchy(u.reshape(-1, 3))) + q*_voigt(body.cauchy(u_new.reshape(-1, 3), pending=True)))
            store(tau, u_i, v_i, w_i, estimate, interpolated=True, books=books, sigma=sigma_i)
            output += 1
        t, u, v, f_int, f_ext, energy = t_new, u_new, v_new, f_int_new, f_ext_new, energy_new
        if plastic:
            body.commit()
        last_reaction[0] = r2
        if contact_on:
            cs.update(f_c=f_c_new, energy=contact_energy_new, gap=gap_new)
        if touch is not None:
            cs.update(pair=pair_new, stick=stick_new)
        if pairs is not None:
            cs.update(pstate=pstate_new)
        if faces_on:
            cs.update(fsurf=fsurf_new)
        if pairs is not None or faces_on:
            cs.update(pomega=float(np.sqrt(omega_sq_new)))
        if visc is not None:
            cs.update(f_q=f_q_new, xi=xi_new)
        if contact_on:
            cs.update(peaks=_patch_peaks(cs["peaks"], touch, faces_on, pairs, pstate_new if pairs is not None else None,
                                         t_new))
        if overlap is not None:
            hits = overlap.step(body.nodes + u.reshape(-1, 3), overlap_formed(cs["pstate"]))
            if hits:
                cs["uw"] = _first_overlaps(cs["uw"], hits, t, labels)
        steps[0] += 1
        remember(t, u)
        kin = 0.5*float(mass @ (v*v))
        err = abs(balance(kin, energy, cs["energy"]))
        acc["scale_max"] = max(acc["scale_max"], kin + energy + cs["energy"])
        if err > acc["err_max"]:
            acc.update(err_max=err, err_t=float(t))
        last_dt[0] = dt
        max_used = max(max_used, dt)
        since_check += 1
        reached = landing
        if landing:
            on_output = True
        else:
            on_output = False
            if plan[0] is not None:
                plan[1] -= 1
        if since_check >= ESTIMATE_INTERVAL or reached or cut:
            since_check = 0
            try:
                estimate = body.stable_step(u.reshape(-1, 3), extra)*(
                    1.0 if visc is None else _viscous_factor(cs["xi"]))
            except _Inverted as exc:
                raise ExplicitDynamicsError(f"{_inversion(exc)} at t = {t:.9g} s",
                                            result=failed(t, u, v, energy, None),
                                            element=None if isinstance(exc, _InvertedNode) else exc.element) from None
            if cut or (check_step and max_used > estimate*(1 + 1e-12)):
                if fixed_step is not None:
                    told = told_apart(fixed_step, estimate)
                    raise ExplicitDynamicsError(
                        f"time_step {told[0]} s is above the stable-step estimate {told[1]} s at "
                        f"t = {t:.9g} s", result=failed(t, u, v, energy, estimate))
                rollbacks += 1
                rollbacks_total[0] += 1
                if rollbacks > ROLLBACK_LIMIT:
                    raise ExplicitDynamicsError(
                        f"the stable step kept falling below the step used ({ROLLBACK_LIMIT} returns in a row) at "
                        f"t = {t:.9g} s", result=failed(t, u, v, energy, estimate))
                (t, u, v, f_int, f_ext, energy, acc_saved, steps[0], output, lengths, _, plan, on_output,
                 reaction_saved, contact_saved, plastic_saved) = checkpoint
                if plastic:
                    body.restore(plastic_saved)
                # the contact state too: stick forces, contact force and energy (friction and surface work are in acc)
                cs.update({key: (value.copy() if isinstance(value, np.ndarray) else value)
                           for key, value in contact_saved.items()})
                # the step stays as small as it became (it never increases); the plan is rebuilt under the new estimate
                u, v, f_int, f_ext = u.copy(), v.copy(), f_int.copy(), f_ext.copy()
                plan = None if plan is None else list(plan)
                last_reaction[0] = reaction_saved.copy()
                acc.update(acc_saved, imp=acc_saved["imp"].copy(), cimp=acc_saved["cimp"].copy())
                for key, length in lengths.items():
                    del record[key][length:]
                checkpoint = None
                continue
            rollbacks = 0
            checkpoint = None
        if reached:
            store(t, u, v, energy, estimate)
            output += 1
            plan = None
    _warn_coarse_patches(cs["peaks"], touch, pairs)
    if pairs is not None:
        _warn_crossings(record["time"], record["cross"], pairs)
    if overlap is not None:
        _warn_overlaps(cs["uw"], overlap_start, _body_names(mesh, labels), 4)
    if energy_status() == "judged" and acc["err_max"] > ENERGY_BALANCE_LEVEL*acc["scale_max"]:
        ratio = acc["err_max"]/acc["scale_max"]
        warnings.warn(f"the largest |energy_balance_error| over the steps is {acc['err_max']:.6g} J at "
                      f"t = {acc['err_t']:.6g} s, {ratio:.3g} of the energy scale {acc['scale_max']:.6g} J (the "
                      f"largest stored energy K + W + E_c over the steps), above ENERGY_BALANCE_LEVEL = "
                      f"{ENERGY_BALANCE_LEVEL:g}: an error of this size changes the energies, and what follows from "
                      f"them (rebound speeds, the work into plasticity or friction), by about {ratio:.1%}; refine the "
                      "step, the mesh or the contact resolution", EnergyBalanceWarning, stacklevel=3)
    if plastic and not body.nodal and np.any(body.ep > 0):
        warnings.warn(f"J2Plasticity(nodal_volume=False) yielded in {int(np.count_nonzero(body.ep > 0))} of "
                      f"{len(body.ep)} elements: the element volume ratio locks linear tetrahedra in plastic flow (on "
                      "the Taylor bar a review found a foot spread of 1.59 mm against 4.18 mm with the nodal volume); "
                      "use nodal_volume=True, the default, unless comparing", PlasticLockingWarning, stacklevel=3)
    if not (plastic and np.any(body.ep > 0)) and not any(_coarse_patch(n, curved) for _f, n, curved, _t in cs["peaks"].values()):
        k = int(np.argmax(record["w"]))
        if record["w"][k] > ELASTIC_PART*acc["scale_max"]:
            _structural_eigen.warn_large_motion_locking(mesh, record["u"][k], record["time"][k], youngs_modulus, poisson_ratio)
    if loads.terms or pd or pv:
        faces = _wave_resolution.exterior_faces(mesh.tets)
        drives = loads.drives(mesh.nodes, _held_along(mesh.nodes, faces, [*pd, *pv])[1])
        drives += _motions("prescribed_displacement", pd, True, mesh.nodes, faces)
        drives += _motions("prescribed_velocity", pv, False, mesh.nodes, faces)
        young = body.shear*(3*body.lame + 2*body.shear)/(body.lame + body.shear)
        _wave_resolution.report(drives, (float(times[0]), float(times[-1])), steps[0], _wave_resolution.region_waves(
            mesh.nodes, mesh.tets, body.volumes, 0 if mesh.regions is None else mesh.regions, young, body.shear, body.density), stacklevel=4)
    return result()
