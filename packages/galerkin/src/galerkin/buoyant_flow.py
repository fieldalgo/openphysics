# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady laminar buoyant flow: Boussinesq natural convection in fluid regions, conduction in solid regions.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0      in the fluid,
    rho_c u . grad T - div(k grad T) = Q                                                      everywhere,

with u = 0 in the solids and on the fluid–solid interface (no slip), and T continuous across it. The velocity
is Taylor–Hood P2 and the pressure P1 on the fluid regions' sub-mesh (``galerkin.conjugate_heat.region_submesh``);
the temperature is P2 on the whole mesh. The heat terms, their SUPG stabilization and the boundary conditions are
``galerkin.conjugate_heat``'s; the flow terms are ``galerkin.navier_stokes``'s. rho, mu and beta are constant per
fluid region, k and rho_c per region (Boussinesq: the density varies only in the buoyancy term).

The coupled system in (u, p, T) is solved by Newton's method with the full Jacobian (the convection, the
buoyancy's dependence on T and the heat advection's dependence on u), except that the SUPG parameter tau is
evaluated at the current iterate and not differentiated: with ``stabilization="none"`` the Jacobian is exact.
When Newton does not reach the tolerance, gravity is ramped (continuation): g/2^k, ..., g, each step started
from the last. The result keeps the path.

The fluid may fall into parts that share no edge (two air gaps with a pane between them): each part gets its own
Navier–Stokes block in the one Newton system, with its own pressure gauge and its own residual scale; parts that
share only a vertex are refused.

The returned temperature and heat rates are those of ``galerkin.conjugate_heat.solve_conjugate_heat`` called
with the converged velocity (so its heat-rate identities hold as documented there); they agree with the coupled
solution's temperature to the Newton tolerance (``temperature_agreement``). NumPy and SciPy only. See
docs/packages/galerkin/buoyant_flow.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu

from . import _buoyant_flow_common as _common
from ._buoyant_flow_common import (TOLERANCE, NavierStokes, flow_warnings as _warnings, fluid_parts as _fluid_parts,
                                   refuse_two_conditions as _refuse_two_conditions, vector2 as _vector2)
# the shared pieces under the names this module had (the tests of the steady engine replace or reuse them here)
from ._buoyant_flow_common import INTERFACE, Part as _Part, part_mesh as _part_mesh  # noqa: F401
from ._buoyant_flow_stop import Settled
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import STOP_NOISE, STOP_ROUNDING, rounding_stop
from .conjugate_heat import ConjugateHeatResult
from .conjugate_heat import solve_conjugate_heat as _solve_heat   # renamed: the conjugation scan matches the word
from .core.checks import finite_scalar, readonly_copy
from .mesh import Mesh

__all__ = ["BuoyantFlowConvergenceError", "BuoyantFlowResult", "solve_buoyant_flow"]

NEWTON_ITERATIONS = 30            # per continuation step
STALL_AFTER, STALL_DROP = 10, 1e-3  # a step stops early when, after 10 iterations, the residual has not fallen 1e3-fold
CONTINUATION_STEPS = 8            # default largest number of gravity steps
#: what a failure advises a Python caller (simcase.buoyant2d replaces it: a document takes other names)
ADVICE = ("; raise continuation_steps or newton_iterations, start from a solution at lower gravity (initial=...), or "
          "the flow may have no steady solution here")


class BuoyantFlowConvergenceError(RuntimeError):
    """Newton with continuation did not reach the tolerance; no result is returned.

    ``fraction`` is the largest fraction of g at which the coupled system converged (0.0 if none), ``residual``
    the normalized residual of the last attempt and ``path`` the steps tried (fraction, iterations, residual,
    converged). ``last`` is the last attempt's last iterate on the fluid sub-mesh, a read-only mapping with
    ``velocity`` (n_f + e_f, 2) m/s, ``velocity_edges``, ``pressure`` (n_f,) Pa and ``temperature`` (N + E,) K, for
    a diagnosis of why it failed (it is not a solution), or None."""

    def __init__(self, message, fraction, residual, path):
        super().__init__(message)
        self.fraction, self.residual, self.path = fraction, residual, tuple(path)
        self.last = None                                 # set by the solver (not a constructor keyword)


@dataclass(frozen=True)
class BuoyantFlowResult(ResultSurface):
    """A steady buoyant flow, per metre of depth. Arrays are read-only.

    fluid_mesh: the fluid regions' sub-mesh (``region_submesh``; its interface tag is ``"interface"``);
    fluid_nodes (n_f,) the index in ``mesh`` of each fluid_mesh node. velocity (n_f + e_f, 2) m/s at the
    fluid_mesh's P2 dofs (its nodes, then the midpoints of ``velocity_edges``); pressure (n_f,) Pa at its nodes
    (the dynamic pressure: the hydrostatic rho g . x at T_ref is not included). fluid_parts: one entry per
    edge-connected part of the fluid, in the order of its first fluid triangle, each a mapping with ``regions`` (its
    fluid region names), ``nodes`` (its fluid_mesh node indices) and ``enclosed`` (the velocity is prescribed on its
    whole boundary: its pressure then has zero mean over the part, a zero of its own). temperature (N + E,) K at the P2 dofs of ``mesh`` (nodes, then
    the midpoints of ``edges``) and ``heat``, the galerkin.conjugate_heat result for the converged velocity, with
    its heat rates per dof and per tag. relative_energy_balance: |heat in - enthalpy out| over the largest term
    (heat in = generated + prescribed-temperature reactions - outward flux - outward convection; the terms include
    the gross enthalpy flow through the boundary and the gross convective heat; Taylor–Hood's discrete divergence makes it nonzero). newton_residuals: the normalized residual after every Newton step of
    the last continuation step; continuation: one entry per step tried, (fraction of g, Newton iterations,
    final residual, converged); continuation_requested: the step limit asked for. rayleigh_number: the estimate
    g beta dT L^3 / (nu alpha) per fluid region (dT the region's temperature range, L its extent along g);
    warnings: strings. stopped_at_rounding: whether the last Newton stopped at the rounding level of its terms (its
    residual in the rows' own scale still above the tolerance, the floored one below it, and stalled) rather than at
    the tolerance itself.
    """
    mesh: Mesh
    fluid_mesh: Mesh
    fluid_nodes: np.ndarray
    velocity: np.ndarray
    velocity_edges: np.ndarray
    fluid_parts: tuple
    pressure: np.ndarray
    temperature: np.ndarray
    edges: np.ndarray
    heat: ConjugateHeatResult
    temperature_agreement: float
    relative_energy_balance: float
    newton_residuals: tuple
    continuation: tuple
    continuation_requested: int
    rayleigh_number: Mapping
    peclet_number: np.ndarray
    warnings: tuple
    stopped_at_rounding: bool

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "peclet_number": "1",
                              "rayleigh_number": "1", "relative_energy_balance": "1"})


# -- the coupled system ----------------------------------------------------------------------

class _Coupled(_common.CoupledSystem):
    """The coupled system of galerkin._buoyant_flow_common, its fluid parts from this module's ``_fluid_parts``."""

    @staticmethod
    def fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class):
        if flow_class is NavierStokes:
            return _fluid_parts(fluid, rho, mu, prescribed, traction, force)
        return _fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class)


def _newton(system, state, s, iterations):
    u, pressure, multiplier, temperature = state
    history = []
    norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
    history.append(norm)
    own = [system.own_norm]                       # the same residuals in the rows' own scale (no rounding floor)

    def at_its_rounding():
        # the floor's test, and the residual at the rounding of its terms (not only within the floor's FACTOR eps)
        return norm <= TOLERANCE and system.rounding_multiple <= STOP_NOISE
    stop, lu, settled = None, None, Settled(system)
    system.shortfall = ""

    def converged():
        # the velocity and the temperature too, at full gravity (a smaller fraction is only the next one's start)
        return s != 1.0 or lu is None or settled(lu, vector, (u, pressure, temperature, len(history), stop))
    for it in range(iterations):
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())
        if stop is not None:                      # the floor accepts a stalled iteration at rounding only
            if converged():
                break
            stop = None
            if settled.idle:
                break
        if it >= STALL_AFTER and norm > STALL_DROP * history[0]:
            break                                                  # stalled: the caller ramps gravity instead
        if not (np.isfinite(norm) and np.all(np.isfinite(J.data))):
            break
        try:
            factors = splu(J, permc_spec="COLAMD")
        except RuntimeError:
            break
        lu = factors
        step = lu.solve(-vector)
        step += lu.solve(-vector - J @ step)                       # one refinement step
        u, pressure, multiplier, temperature = system.update(u, pressure, multiplier, temperature, step)
        norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
        history.append(norm)
        own.append(system.own_norm)
    if stop is None and not settled.idle:         # no iteration left (or none possible): the same test, stall included;
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())   # a state still falling is not at rounding
        if stop is not None and not converged():
            stop = None
    if stop is None and settled.best is not None:
        if settled.usable:                        # the best state that met the residual's test (later solves dropped)
            u, pressure, temperature, count, stop = settled.best
            norm, vector = system.residual(u, pressure, multiplier, temperature, s)
            del history[count:]
        else:
            system.shortfall = settled.shortfall
    system.stopped_at_rounding = stop == STOP_ROUNDING
    system.stop_rounding_multiple = system.rounding_multiple if system.stopped_at_rounding else 0.0
    return (u, pressure, multiplier, temperature), history, stop is not None


def solve_buoyant_flow(mesh, *, fluid_regions, mass_density, dynamic_viscosity, thermal_conductivity,
                       volumetric_heat_capacity, isobaric_expansion_coefficient, reference_temperature,
                       gravitational_acceleration,
                       prescribed_velocity=None, traction=None, prescribed_temperature=None,
                       inward_heat_flux=None, convection=None, heat_source_density=None, body_force_density=None,
                       stabilization="supg", initial=None, continuation_steps=None, newton_iterations=NEWTON_ITERATIONS):
    """Solve 2D steady laminar Boussinesq convection in the fluid regions with conduction in the solids.

    mesh: a galerkin.mesh.Mesh with named regions, in metres; fluid_regions: the fluid region name(s).
    mass_density rho kg/m^3 > 0, dynamic_viscosity mu Pa s > 0, isobaric_expansion_coefficient beta 1/K >= 0:
        scalars or {fluid region: value}.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c J/(m^3 K): scalars or {region: value}
        on every region (rho_c > 0 in the fluid; any value >= 0 in a solid, where u = 0).
    reference_temperature T_ref (K) and gravitational_acceleration g (m/s^2, a 2-vector such as (0, -9.81)).
    prescribed_velocity, traction: as galerkin.navier_stokes, on the fluid sub-mesh's tags. A fluid edge with neither
        is open (zero traction), not a wall: name every wall with (0, 0). The fluid–solid interface is
        no-slip (the tag "interface" is reserved). A fluid triangle with three vertices on prescribed edges
        is refused (split it).
    prescribed_temperature, inward_heat_flux, convection, heat_source_density, stabilization: as
        galerkin.conjugate_heat (element_order 2), on the whole mesh.
    body_force_density: an extra force N/m^3 on the fluid besides the buoyancy, as galerkin.navier_stokes (a
        constant 2-vector or a callback (x, y) -> (..., 2)); None is none.
    initial: an earlier BuoyantFlowResult on the same mesh to start from (for example at a lower Rayleigh number).
    continuation_steps: the largest number of gravity steps (default 8): Newton is tried at full gravity first, then
        from g/2^(n-1) upward, each step started from the last; newton_iterations per step (default 30).

    Raises BuoyantFlowConvergenceError when no path reaches the normalized residual 1e-10 and a converged velocity
    and temperature (galerkin._buoyant_flow_stop) at full gravity, and
    ValueError for invalid input.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("isobaric_expansion_coefficient", isobaric_expansion_coefficient),
                        ("heat_source_density", heat_source_density), ("body_force_density", body_force_density),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    for name, value in (("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh) or mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must be a galerkin.mesh.Mesh with named regions")
    for name, value, what in (("prescribed_velocity", prescribed_velocity, "velocities (m/s)"),
                              ("traction", traction, "tractions (Pa)"),
                              ("prescribed_temperature", prescribed_temperature, "temperatures (K)"),
                              ("inward_heat_flux", inward_heat_flux, "inward heat fluxes (W/m^2)"),
                              ("convection", convection, "(heat_transfer_coefficient, ambient_temperature) pairs")):
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary tags to {what}, such as {{'left': ...}}; got "
                             f"{type(value).__name__}")
    _refuse_two_conditions("prescribed_velocity", prescribed_velocity, "traction", traction)
    for other, value in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        _refuse_two_conditions("prescribed_temperature", prescribed_temperature, other, value)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    if prescribed_temperature is None:
        prescribed_temperature = {}
    t_ref = finite_scalar(reference_temperature, "reference_temperature")
    g = _vector2(gravitational_acceleration, "gravitational_acceleration")
    steps_limit = CONTINUATION_STEPS if continuation_steps is None else continuation_steps
    if isinstance(steps_limit, (bool, np.bool_)) or not isinstance(steps_limit, (int, np.integer)) or steps_limit < 1:
        raise ValueError("continuation_steps must be an int >= 1 (the largest number of gravity steps)")
    if isinstance(newton_iterations, (bool, np.bool_)) or not isinstance(newton_iterations, (int, np.integer)) \
            or newton_iterations < 1:
        raise ValueError("newton_iterations must be an int >= 1")
    system = _Coupled(mesh, fluid_regions, mass_density, dynamic_viscosity, isobaric_expansion_coefficient,
                      thermal_conductivity, volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction,
                      prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                      body_force_density)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    start = system.held_state()
    if initial is not None:
        if not isinstance(initial, BuoyantFlowResult) or initial.temperature.shape != (system.n_t,) \
                or initial.velocity.shape != (system.n_fluid_dofs, 2):
            raise ValueError("initial must be a BuoyantFlowResult of the same mesh and fluid regions")
        u0, _p0, _m0, t0 = start
        u, pressure = system.from_fluid(np.asarray(initial.velocity, dtype=float),
                                        np.asarray(initial.pressure, dtype=float))
        u[system.fixed_u] = u0[system.fixed_u]
        temperature = np.asarray(initial.temperature, dtype=float).copy()
        temperature[system.fixed_tt] = t0[system.fixed_tt]
        start = (u, pressure, 0.0, temperature)
    path, part_norms = [], None
    state, history, ok = _newton(system, start, 1.0, newton_iterations)
    part_norms = list(system.part_norms)
    path.append((1.0, len(history) - 1, history[-1], ok))
    reached = 1.0 if ok else 0.0
    last = state                                         # the last attempt's last iterate, for the error
    if not ok and steps_limit > 1:
        fractions = [2.0 ** -(steps_limit - 1 - i) for i in range(steps_limit)]
        state, reached = start, 0.0
        for fraction in fractions:
            trial, history, ok = _newton(system, state, fraction, newton_iterations)
            last = trial
            path.append((fraction, len(history) - 1, history[-1], ok))
            part_norms = list(system.part_norms)
            if not ok:
                break
            state, reached = trial, fraction
        ok = ok and reached == 1.0
    if not ok:
        where = ""
        if len(system.parts) > 1:
            worst = int(np.argmax(part_norms))
            where = (f"; of the flow rows, {system.parts[worst].label(worst)} has the largest residual "
                     f"{part_norms[worst]:.3e}")
        error = BuoyantFlowConvergenceError(
            f"Newton did not reach the normalized residual {TOLERANCE:g} at full gravity: the largest fraction of g "
            f"reached is {reached:g}, the last residual {path[-1][2]:.3e} after {path[-1][1]} iterations at "
            f"{path[-1][0]:g} g ({len(path)} attempt(s), continuation_steps {steps_limit}){where}"
            + (f"; {system.shortfall}" if system.shortfall else "") + ADVICE
            + ("; the residual is at the rounding level of its terms (eps |A| |x|), which no iteration lowers"
               if getattr(system, "at_rounding", False) else ""), reached, path[-1][2], path)
        error.last = _last_iterate(system, last)
        raise error
    u, pressure, _multiplier, temperature = state
    if system.gauge:                                     # zero mean over each enclosed part, as galerkin.navier_stokes
        pressure = system.zero_mean(pressure)
    return _result(system, u, pressure, temperature, history, path, steps_limit)


def _last_iterate(system, state):
    """A failed attempt's last iterate on the fluid sub-mesh (BuoyantFlowConvergenceError.last)."""
    u, pressure, _multiplier, temperature = state
    velocity, p_fluid, edges = system.to_fluid(u, pressure)
    return MappingProxyType({"velocity": readonly_copy(velocity), "velocity_edges": readonly_copy(edges),
                             "pressure": readonly_copy(p_fluid), "temperature": readonly_copy(temperature)})


def _result(system, u, pressure, temperature, history, path, steps_limit):
    mesh = system.mesh
    whole = system.P @ u
    velocity_whole = np.stack([whole[:system.n_t], whole[system.n_t:]], axis=1)
    heat = _heat_result(system, velocity_whole)
    agreement = float(np.max(np.abs(np.asarray(heat.temperature) - temperature))
                      / max(float(np.ptp(temperature)), np.finfo(float).tiny))
    gen = float(np.sum(heat.generated_heat_rate_per_depth))
    reaction = float(np.sum(heat.reaction_heat_rate_per_depth))
    flux = 0.0 if heat.outward_prescribed_heat_rate_per_depth is None else float(
        np.sum(heat.outward_prescribed_heat_rate_per_depth))
    conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(heat.outward_convective_heat_rate_per_depth))
    outflow = float(heat.exterior_enthalpy_outflow_per_depth)
    # the scale also holds the gross enthalpy flow through the boundary (half the sum of |int rho_c T u . n| per tag),
    # so a through-flow whose net enthalpy flow is round-off is not measured against round-off
    gross = sum(abs(float(v)) for v in heat.outward_enthalpy_flow_per_depth.values()) / 2
    # and the gross convective heat (half the sum of |per dof|): heat in through one convecting wall and out through
    # another has a net convective term of round-off
    gross_conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(np.abs(heat.outward_convective_heat_rate_per_depth))) / 2
    terms = [gen, reaction, flux, conv, outflow,
             float(np.sum(np.abs(heat.reaction_heat_rate_per_depth))) / 2, gross, gross_conv]
    balance = abs(gen + reaction - flux - conv - outflow) / max(max(abs(x) for x in terms), np.finfo(float).tiny)
    warnings, rayleigh = _warnings(system, np.asarray(heat.temperature), velocity_whole)
    velocity, pressure, velocity_edges = system.to_fluid(u, pressure)
    parts = tuple(MappingProxyType({"regions": part.region_names, "nodes": readonly_copy(part.nodes),
                                    "enclosed": bool(part.gauge)}) for part in system.parts)
    return BuoyantFlowResult(
        mesh=mesh, fluid_mesh=system.fluid, fluid_nodes=readonly_copy(system.fluid_nodes),
        velocity=readonly_copy(velocity), velocity_edges=readonly_copy(velocity_edges), fluid_parts=parts,
        pressure=readonly_copy(pressure), temperature=readonly_copy(np.asarray(heat.temperature)),
        edges=readonly_copy(system.space.edges), heat=heat, temperature_agreement=agreement,
        relative_energy_balance=balance, newton_residuals=tuple(history), continuation=tuple(path),
        continuation_requested=int(steps_limit), rayleigh_number=MappingProxyType(rayleigh),
        peclet_number=heat.peclet_number, warnings=tuple(warnings),
        stopped_at_rounding=bool(getattr(system, "stopped_at_rounding", False)))


def _heat_result(system, velocity_whole):
    """galerkin.conjugate_heat for the converged velocity, with the same per-triangle data."""
    return _solve_heat(system.mesh, thermal_conductivity=system.k_input,
                       volumetric_heat_capacity=system.rho_c_input, prescribed_velocity=velocity_whole,
                       prescribed_temperature=system.temperature_input, heat_source_density=system.source_input,
                       inward_heat_flux=system.flux_input, convection=system.convection_input, element_order=2,
                       stabilization=system.stabilization)
