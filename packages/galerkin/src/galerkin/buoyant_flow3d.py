# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady laminar buoyant flow: Boussinesq natural convection in fluid regions, conduction in solid regions.

Solves, on one conforming straight-sided tetrahedral mesh in metres,

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g (+ f),   div u = 0     in the fluid,
    rho_c u . grad T - div(k grad T) = Q                                                         everywhere,

with u = 0 in the solids and on the fluid-solid interface (no slip), and T continuous across it. The velocity is
Taylor-Hood P2 and the pressure P1 on the fluid regions' sub-mesh (``galerkin.conjugate_heat3d.region_submesh_3d``);
the temperature is P2 on the whole mesh. The flow terms are galerkin.navier_stokes3d's; the heat terms, their SUPG
stabilization and the boundary conditions are galerkin.conjugate_heat3d's (element_order 2). rho, mu and beta are
constant per fluid region, k and rho_c per region. The pressure is the dynamic pressure (the hydrostatic part at
T_ref is not included).

The coupled system in (u, p, T) is solved by Newton's method with the full Jacobian, except that the SUPG
parameter tau is evaluated at the current iterate and not differentiated (with ``stabilization="none"`` the
Jacobian is exact), as galerkin.buoyant_flow does in 2D, with its start, stopping rule, stall rule, gravity
continuation and error message. Each face-connected part of the fluid gets its own flow block, pressure gauge and
residual scale. The heat rates are those of the converged coupled residual (no separate heat solve), returned as
a galerkin.conjugate_heat3d.ConjugateHeat3DResult; ``temperature_agreement`` compares the Newton temperature with
a temperature-block solve at the converged velocity. Linear solves by sparse LU (``solver="direct"``, up to
68,981 unknowns) or flexible GMRES (``solver="gmres"``, up to 154,457). See docs/packages/galerkin/buoyant_flow3d.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import ArpackError, ArpackNoConvergence, LinearOperator, eigs
from .core.solve import splu

from . import _amg
from . import _blocked_passages
from . import _buoyant_flow3d_krylov as _bkrylov
from . import _buoyant_flow3d_system as _system
from . import _conjugate_resolution as _resolution
from . import _navier_stokes3d_krylov as _nkrylov
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import STOP_ERROR, STOP_NOISE, STOP_REPORTED, STOP_ROUNDING, WARN_EXCESS, rounding_stop
from ._tetra_materials import refuse_live_3d
from ._buoyant_flow_stop import Settled
from ._buoyant_flow_common import NON_BOUSSINESQ, ONSET_RAYLEIGH, REST_PECLET, TOLERANCE, TURBULENT_RAYLEIGH
from .buoyant_flow import CONTINUATION_STEPS, NEWTON_ITERATIONS, STALL_AFTER, STALL_DROP
from .conjugate_heat3d import ConjugateHeat3DResult
from .core.checks import finite_scalar, readonly_copy
from .mesh3d import OUTWARD_FACES, Mesh3D

__all__ = ["BuoyantFlow3DCheckError", "BuoyantFlow3DConvergenceError", "BuoyantFlow3DResult", "solve_buoyant_flow_3d"]

#: the size limits, set by G10 to the largest side-heated cube at Ra 1e4 measured within 13 GiB and 60 min: "direct"
#: n = 12 (6.1 GiB, 20 min; n = 16 predicted about 22 GiB, not run), "gmres" n = 16 (2.7 GiB, 11 min; n = 20 did not
#: converge, its linear solves reaching the iteration cap after 113 min)
MAX_DIRECT_UNKNOWNS = 68_981
MAX_ITERATIVE_UNKNOWNS = 154_457
REST_HEAT = 1e-2                   # at rest above onset: the conductance at most this above the conduction's
#: below this many cells along g (the extent over the volume-weighted mean edge length) the onset measured on the
#: mesh is also measured on the mesh split into eight and the two are extrapolated: the cube's own onset is 1.0523
#: times the fine one at n = 4 cells along its height, 1.1355 at 3 and 1.552 at 2
MESH_ONSET_CELLS = 4
#: the order of that extrapolation, from the cube's factors (3.4 from n = 2 to 4, 3.86 from 4 to 8): it gives 1.0038
#: from n = 2 and 4 and 1.0001 from 3 and 6
MESH_ONSET_ORDER = 3.5
#: ... and only from this many cells along g: uniform meshes of 2 cells read 1.99 to 2.06, and the cube's calibration
#: starts at 2; a mesh refined in one place with 1.06 cells in its bulk extrapolated to 2143 against 1703 (its split
#: mesh, about 2 cells, was itself 1.27 times off). Between 1.8 and 2 the extrapolation is not calibrated
MESH_EXTRAPOLATION_CELLS = 1.8
#: the lower bound of the onset band where one of the fluid's two faces across g is not held at a temperature (a
#: flux, a convection or a solid between it and a held face), and where neither is: below the layer's 1296 / 1708 =
#: 0.759 and 720 / 1708 = 0.42, and below the lowest box measured with a flux below and the top held (0.685, a
#: square 1.5 times as wide as tall)
ONSET_NOT_HELD = (1.0, 0.68, 0.40)
#: the onset Rayleigh number of a closed box heated from below, held at its bottom and top, insulated and no-slip on
#: its four sides, of square cross-section A H x A H x H: (A, Ra_c), measured with this engine by bisection on the
#: sign of the smallest real eigenvalue at the conduction state (G7's method), each divided by the cube's mesh
#: factor at its mesh (6 cells across and n = 6 / A along the height below A = 1, n = 6 for 1 <= A <= 2, n = 4 above;
#: the cube's factors 1 at n >= 12, 1.0036 at 8, 1.0121 at 6, 1.0523 at 4). Below A = 0.25 the first value holds,
#: above A = 4 the last. A box of unequal widths a H < b H lies between the square boxes of its two widths: its onset
#: is at most the table at a and, as measured on six such boxes, at least the table at b; between the two the
#: engine measures the onset on the solved mesh itself (_mesh_onset)
CLOSED_BOX_ONSET = ((0.25, 201250.0), (0.5, 17181.0), (0.75, 5637.0), (1.0, 3393.0), (1.5, 2674.0), (2.0, 2077.0),
                    (3.0, 1847.0), (4.0, 1761.0))
REST_CURL = 1e-6                   # ... only where the conduction field's buoyancy is curl-free (a rest state exists)
THERMAL_LAYER_RAYLEIGH = 1e3       # the thermal-layer check applies above this Rayleigh estimate
#: c in h_n > c L Ra^(-1/4), calibrated by G13: 0.9 times the smallest h_n / delta (2.9638, n = 6) among the
#: calibration meshes whose hot-wall Nu was more than 2 % from Tric et al. (the side-heated cube at Ra 1e5, n = 2,
#: 6, 12 and a wall-graded n = 8)
THERMAL_LAYER_FACTOR = 2.6674
#: above this eps T0 / dT (the rounding of temperatures near T0 over their differences dT) a solve is refused: up to
#: 3e-3 the velocity was at most 2.2 times the stated eps T0 / dT off (7e-4 at most); from 5.8e-3 it was 3 to 24
#: times off (measured on the 20 mm cube, n = 2, of water, air and mercury at 300 K, heated through a wall
#: temperature, a wall flux, a volume source or a convection, Ra 1e3 and 1e5, 1e-8 to 1e-12 K)
RESOLUTION_LIMIT = 1e-3
#: the momentum scale over the flow's own viscous and convective terms above this is warned: a load balanced by the
#: pressure fills the scale, and the tolerance then allows a velocity error up to about TOLERANCE times the ratio
#: (lid-driven mercury cube 0.2 m, 4e-5 m/s, rho g as a body force: 1.3e9 to 1.5e9, 1 Newton iteration instead of 4,
#: 6.3 to 8.9 % off before the converged-state check, 5 iterations and 1.5e-6 off at n = 3 with it; the cavities, the
#: air cube, the chimney and the manufactured case: 1.0 to 4.3)
HYDROSTATIC_RATIO = 1e4
#: plain_energy_balance (heat in against enthalpy out, without the -int rho_c T div u term) above this is warned:
#: Taylor-Hood's velocity is divergence-free only weakly, so the heat taken out at the walls can differ from the heat
#: put in by that term while relative_energy_balance (which includes it) stays at rounding. An air cube 20 mm heated
#: by a wall flux at Ra 1e5: 68, 11, 3.1, 1.2 and 0.66 % more heat out than in at n = 2 to 6 (plain_energy_balance
#: 0.33, 9.2e-2, 2.9e-2, 1.2e-2, 6.5e-3); two held walls with T_ref halfway cancel it by symmetry (1e-15)
PLAIN_BALANCE_WARN = 1e-2
#: max|u| L / alpha below this is a fluid at rest to rounding: no inflow and no hydrostatic warning then (a closed
#: cube with T - T_ref = 27 K everywhere: 1.3e-9; the slowest flow warned on purpose, the mercury lid: 1.8)
ROUNDING_PECLET = 1e-6
INFLOW_FLOOR = 1e-9                # an inflow below this share of the largest boundary throughput is round-off
INTERFACE = _system.INTERFACE
SOLVERS = ("direct", "gmres")

#: test hooks for the registered fault injections (the same dict as the system module's)
INJECT = _system.INJECT
#: test hooks of the iterative path (G14 and the iteration cap; the same dict as the Krylov module's)
KRYLOV_INJECT = _bkrylov.INJECT
#: the last solve's unknowns and Newton history and, with solver="gmres", the FGMRES iterations of every Newton
#: linear solve ("gmres_iterations") and of the temperature-block solves ("temperature_block_iterations"); read by
#: tests and the study
LAST = {}


class BuoyantFlow3DConvergenceError(RuntimeError):
    """Newton with continuation did not reach the tolerance; no result is returned.

    ``fraction`` is the largest fraction of g at which the coupled system converged (0.0 if none), ``residual``
    the normalized residual of the last attempt and ``path`` the steps tried (fraction, iterations, residual,
    converged)."""

    def __init__(self, message, fraction, residual, path):
        super().__init__(message)
        self.fraction, self.residual, self.path = fraction, residual, tuple(path)


class BuoyantFlow3DCheckError(BuoyantFlow3DConvergenceError):
    """Newton converged, but an iterative solve of the checks after it (``solver="gmres"``) did not; no result is
    returned. ``fraction`` is 1.0."""


@dataclass(frozen=True, eq=False)
class BuoyantFlow3DResult(ResultSurface):
    """A 3D steady buoyant flow. Arrays are read-only; heat rates are totals in W.

    fluid_mesh: the fluid regions' sub-mesh (``region_submesh_3d``; its interface tag is ``"interface"``);
    fluid_nodes (n_f,) the index in ``mesh`` of each fluid_mesh vertex. velocity (n_f + e_f, 3) m/s at the P2 nodes
    of QuadraticMesh3D(fluid_mesh) (its vertices, then the midpoints of ``velocity_edges``); pressure (n_f,) Pa at
    its vertices (the dynamic pressure: the hydrostatic rho g . x at T_ref is not included). fluid_parts: one entry
    per face-connected part of the fluid, in the order of its first fluid tetrahedron, each a mapping with
    ``regions``, ``nodes`` (its fluid_mesh vertex indices) and ``enclosed`` (the velocity is prescribed on its whole
    boundary: its pressure then has zero mean over the part). temperature (N + E,) K at the P2 nodes of
    QuadraticMesh3D(mesh) (vertices, then the midpoints of ``edges``): the Newton solution itself. heat: a
    galerkin.conjugate_heat3d result with that temperature and the heat rates of the converged coupled residual.
    temperature_agreement: max |T - T_block| / range(T), T_block the temperature-block solve at the converged
    velocity. relative_energy_balance: |heat in - enthalpy out - (-int rho_c T div u)| over the gross heat (half the
    sum of the absolute generated, reaction, prescribed-flux and convective rates per dof and of the enthalpy flows
    through the exterior faces, plus |int rho_c T div u|); plain_energy_balance: |heat in - enthalpy out| over the
    same gross heat, without the divergence term (Taylor-Hood's discrete divergence makes it nonzero). newton_residuals: the normalized residual after every
    Newton step of the last continuation step, against the rows' own scale; continuation: one entry per step tried,
    (fraction of g, Newton iterations, final residual, converged, stalled linear solves); continuation_requested: the step limit asked for. rayleigh_number: the
    estimate g beta dT L^3 / (nu alpha) per fluid region (dT the region's temperature range, L its extent along g);
    peclet_number: the cell Peclet number per tetrahedron; warnings: strings. stopped_at_rounding: whether the last
    Newton stopped at the rounding level of its terms (its residual in the rows' own scale still above the
    tolerance, the floored one below it, and stalled) rather than at the tolerance itself.
    """
    mesh: Mesh3D
    fluid_mesh: Mesh3D
    fluid_nodes: np.ndarray
    velocity: np.ndarray
    velocity_edges: np.ndarray
    fluid_parts: tuple
    pressure: np.ndarray
    temperature: np.ndarray
    edges: np.ndarray
    heat: ConjugateHeat3DResult
    temperature_agreement: float
    relative_energy_balance: float
    plain_energy_balance: float
    newton_residuals: tuple
    continuation: tuple
    continuation_requested: int
    rayleigh_number: Mapping
    peclet_number: np.ndarray
    warnings: tuple
    stopped_at_rounding: bool

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "peclet_number": "1",
                              "rayleigh_number": "1", "relative_energy_balance": "1",
                              "temperature_agreement": "1", "plain_energy_balance": "1"})


def _vector3(value, name):
    refuse_live_3d(value, name)
    array = np.asarray(value)
    if array.shape != (3,) or array.dtype.kind not in "iuf" or not np.all(np.isfinite(array.astype(float))):
        raise ValueError(f"{name} must be a finite real 3-vector")
    return array.astype(float)


def _refuse_two_conditions(first, a, second, b):
    both = sorted(t for t in (a or {}) if isinstance(t, str) and t in (b or {}))
    if both:
        raise ValueError(f"boundary tag(s) {both} are in both {first} and {second}: give each boundary one condition")


class _KrylovFactors:
    """``solve(b)`` by the Newton linear solver of solver="gmres" at the matrix ``J`` of the last solve, to the
    relative residual ``eta`` that solve was asked for: what galerkin._buoyant_flow_stop.Settled needs of the direct
    path's factors. The solves leave the solver's count of Newton linear solves (a test hook) unchanged."""

    def __init__(self, krylov, J, eta):
        self.krylov, self.J, self.eta = krylov, J, eta

    def solve(self, b):
        solves = getattr(self.krylov, "solves", 0)
        try:
            return self.krylov.solve(self.J, b, self.eta)[0]
        finally:
            self.krylov.solves = solves


def _newton(system, state, s, iterations, krylov=None):
    """One Newton attempt at fraction s of gravity: (state, history, converged, record).

    Stopping rule (galerkin._rounding_floor.rounding_stop, shared with the 2D engine): Newton converges when the
    normalized residual against the rows' own scale (``own_norm``, without the rounding floor) reaches the
    tolerance. It stops at rounding when the residual is at the rounding of its terms (the floored residual at the
    tolerance and every group still above it in its own scale within STOP_NOISE eps of its terms' absolute size)
    and the own residual has stalled (above STALL_RATIO times the last), the last state included: used-up
    iterations on a residual still falling are not a rounding stop, and the attempt is not converged. At full
    gravity a state that meets this test is also judged, as in the 2D engine, by galerkin._buoyant_flow_stop.Settled:
    its velocity and temperature must have converged (the error the last solve's factors estimate), else Newton goes
    on; when the iterations run out, or further solves gain nothing, the best judged state is kept if it will do,
    and otherwise the attempt is not converged (``system.shortfall`` says why). Otherwise it goes on. With
    solver="gmres" a state whose estimate solve stalls is not judged (Newton goes on, and if no state is judged the
    shortfall names the stall); a stalled solve for what rounding does leaves the estimate known but the state not
    accepted. A stalled Newton linear solve ends the attempt: the best judged state is kept if it will do (its own
    solve did not stall), otherwise the attempt is not converged, so the accepted last step is never one. The
    history is of the own residual; record holds the stalled linear solves and whether the attempt stopped at
    rounding."""
    u, pressure, temperature = state
    history, record = [], {"linear_stalls": 0, "at_rounding": False}
    floored, vector, J = system.residual(u, pressure, temperature, s, jacobian=True)
    history.append(system.own_norm)

    def at_its_rounding():
        return floored <= TOLERANCE and system.rounding_multiple <= STOP_NOISE
    stop, factors = None, None
    settled = Settled(system, unsolved=(_bkrylov.LinearStall,) if krylov is not None else ())
    system.shortfall = ""

    def converged():
        # the velocity and the temperature too, at full gravity (a smaller fraction is only the next one's start)
        nonlocal factors
        if s != 1.0:
            return True
        if factors is None:                       # the start itself meets the residual's test (initial=): judged alike
            if krylov is not None:
                factors = _KrylovFactors(krylov, J, _bkrylov.forcing(history[-1]))
            else:
                try:
                    factors = splu(J, permc_spec="COLAMD")
                except RuntimeError:
                    return True
        return settled(factors, vector, (u, pressure, temperature, len(history), stop))
    for it in range(iterations):
        stop = rounding_stop(history, TOLERANCE, at_its_rounding())
        if stop is not None:                      # the floor accepts a stalled iteration at rounding only
            if converged():
                break
            stop = None
            if settled.idle:
                break
        own = history[-1]
        if it >= STALL_AFTER and own > STALL_DROP * history[0]:
            break                                                  # stalled: the caller ramps gravity instead
        if not (np.isfinite(own) and np.all(np.isfinite(J.data))):
            break
        if krylov is not None:
            try:
                step, count = krylov.solve(J, -vector, _bkrylov.forcing(own))
            except _bkrylov.LinearStall as exc:
                # ends this attempt as not converged: the caller ramps gravity, and the error names the stall
                system.linear_stall = exc
                record["linear_stalls"] += 1
                LAST.setdefault("gmres_stalls", []).append((s, exc.iterations, exc.residual))
                break
            LAST.setdefault("gmres_iterations", []).append(count)
            factors = _KrylovFactors(krylov, J, _bkrylov.forcing(own))
        else:
            try:
                lu = splu(J, permc_spec="COLAMD")
            except RuntimeError:
                break
            factors = lu
            step = lu.solve(-vector)
            step += lu.solve(-vector - J @ step)                   # one refinement step
        u, pressure, temperature = system.update(u, pressure, temperature, step)
        u, pressure = system.without_flow_forcing(u, pressure, s)   # s g beta = 0: the exact u = 0, p = 0
        floored, vector, J = system.residual(u, pressure, temperature, s, jacobian=True)
        history.append(system.own_norm)
    if stop is None and not record["linear_stalls"] and not settled.idle:
        # no iteration left (or none possible): the same test, stall included; a state still falling is not at
        # rounding
        stop = rounding_stop(history, TOLERANCE, at_its_rounding())
        if stop is not None and not converged():
            stop = None
    if stop is None and settled.best is not None:
        # the best state that met the residual's test (later solves dropped), also after a stalled linear solve:
        # its own solve did not stall
        if settled.usable:
            u, pressure, temperature, count, stop = settled.best
            floored, vector = system.residual(u, pressure, temperature, s)
            del history[count:]
        else:
            system.shortfall = settled.shortfall
    elif stop is None and settled.unjudged:
        system.shortfall = (f"the normalized residual is met but the error estimate's iterative solve did not "
                            f"converge ({settled.stall}), so the velocity and the temperature are not known to be "
                            f"converged; use solver=\"direct\" or start from a solution at a lower Rayleigh number "
                            f"(initial=...)")
    record["at_rounding"] = stop == STOP_ROUNDING
    record["rounding_multiple"] = float(system.rounding_multiple) if record["at_rounding"] else 0.0
    LAST["floored_residual"] = floored
    return (u, pressure, temperature), history, stop is not None, record


def solve_buoyant_flow_3d(mesh, *, fluid_regions, mass_density, dynamic_viscosity, thermal_conductivity,
                          volumetric_heat_capacity, isobaric_expansion_coefficient, reference_temperature,
                          gravitational_acceleration, prescribed_velocity=None, traction=None,
                          prescribed_temperature=None, inward_heat_flux=None, convection=None,
                          heat_source_density=None, body_force_density=None, stabilization="supg", initial=None,
                          continuation_steps=None, newton_iterations=NEWTON_ITERATIONS,
                          solver="direct") -> BuoyantFlow3DResult:
    """Solve 3D steady laminar Boussinesq convection in the fluid regions with conduction in the solids.

    mesh: a galerkin.Mesh3D with named regions, in metres; fluid_regions: the fluid region name(s).
    mass_density rho kg/m^3 > 0, dynamic_viscosity mu Pa s > 0, isobaric_expansion_coefficient beta 1/K >= 0:
        scalars or {fluid region: value}.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c J/(m^3 K): scalars or {region: value}
        on every region (rho_c > 0 in the fluid; any value >= 0 in a solid, where u = 0).
    reference_temperature T_ref (K) and gravitational_acceleration g (m/s^2, a 3-vector such as (0, 0, -9.81)).
    prescribed_velocity, traction: as galerkin.navier_stokes3d, on the fluid sub-mesh's face tags. A fluid face with
        neither is open (zero traction), not a wall (warned, with the count): name every wall with (0, 0, 0). The
        fluid-solid interface is no-slip (the tag "interface" is reserved). A fluid tetrahedron with four vertices
        on the fully prescribed velocity boundary is refused (split it).
    prescribed_temperature ({face tag: K} and {P2 dof index: K}), inward_heat_flux, convection,
        heat_source_density, stabilization ("supg" or "none"): as galerkin.conjugate_heat3d with element_order=2,
        on the whole mesh. A flux or convection on a face held at a prescribed temperature is refused.
    body_force_density: an extra force N/m^3 on the fluid besides the buoyancy, as galerkin.navier_stokes3d (a
        constant 3-vector or a callable of (n, 3) points); None is none.
    initial: an earlier BuoyantFlow3DResult on the same mesh and fluid regions to start from.
    continuation_steps: the largest number of gravity steps (default 8): Newton is tried at full gravity first, then
        from g/2^(n-1) upward, each step started from the last; newton_iterations per step (default 30).
    solver: "direct" (sparse LU, up to 68,981 unknowns) or "gmres" (flexible GMRES with a block Gauss-Seidel
        preconditioner: the navier_stokes3d LSC block preconditioner with the two-level velocity cycle per fluid
        part, then one smoothed-aggregation V-cycle on the temperature block; up to 154,457 unknowns; needs the
        optional PyAMG extra, galerkin[amg]). Every linear solve of "gmres" stops at a relative residual tied to
        the nonlinear one (inexact Newton); the nonlinear stopping rule is the same for both.

    Raises BuoyantFlow3DConvergenceError when no path reaches the normalized residual 1e-10 and a converged velocity
    and temperature (galerkin._buoyant_flow_stop) at full gravity or a "gmres" linear solve does not reach its
    tolerance in 1,000 iterations, ValueError for invalid input, and galerkin's AMGUnavailableError for "gmres"
    without PyAMG.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("isobaric_expansion_coefficient", isobaric_expansion_coefficient),
                        ("heat_source_density", heat_source_density), ("body_force_density", body_force_density),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration)):
        if not callable(value):
            refuse_text(name, value)
    for name, value in (("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh3D) or mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must be a galerkin.Mesh3D with named regions (for a 2D mesh use "
                         "galerkin.buoyant_flow.solve_buoyant_flow)")
    if not isinstance(solver, str) or solver not in SOLVERS:
        raise ValueError(f"solver must be 'direct' or 'gmres', not {solver!r}")
    if INTERFACE in mesh.tagged_faces:
        raise ValueError(f"the face tag {INTERFACE!r} is reserved for the fluid-solid interface; rename that tag of "
                         "the mesh")
    for name, value, what in (("prescribed_velocity", prescribed_velocity, "velocities (m/s)"),
                              ("traction", traction, "tractions (Pa)"),
                              ("prescribed_temperature", prescribed_temperature, "temperatures (K)"),
                              ("inward_heat_flux", inward_heat_flux, "inward heat fluxes (W/m^2)"),
                              ("convection", convection, "(heat_transfer_coefficient, ambient_temperature) pairs")):
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary tags to {what}, such as {{'x0': ...}}; got "
                             f"{type(value).__name__}")
    _refuse_two_conditions("prescribed_velocity", prescribed_velocity, "traction", traction)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    if prescribed_temperature is None:
        prescribed_temperature = {}
    refuse_live_3d(reference_temperature, "reference_temperature")
    t_ref = finite_scalar(reference_temperature, "reference_temperature")
    g = _vector3(gravitational_acceleration, "gravitational_acceleration")
    steps_limit = CONTINUATION_STEPS if continuation_steps is None else continuation_steps
    if isinstance(steps_limit, (bool, np.bool_)) or not isinstance(steps_limit, (int, np.integer)) or steps_limit < 1:
        raise ValueError("continuation_steps must be an int >= 1 (the largest number of gravity steps)")
    if isinstance(newton_iterations, (bool, np.bool_)) or not isinstance(newton_iterations, (int, np.integer)) \
            or newton_iterations < 1:
        raise ValueError("newton_iterations must be an int >= 1")
    system = _system.Coupled(mesh, fluid_regions, mass_density, dynamic_viscosity, isobaric_expansion_coefficient,
                             thermal_conductivity, volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction,
                             prescribed_temperature, heat_source_density, inward_heat_flux, convection,
                             stabilization, body_force_density)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.mu_f <= 0):
        raise ValueError("dynamic_viscosity must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    if solver == "direct" and system.unknowns > MAX_DIRECT_UNKNOWNS:
        raise ValueError(f"the coupled system has {system.unknowns:,} unknowns, above the direct-solve limit of "
                         f"{MAX_DIRECT_UNKNOWNS:,}")
    if solver == "gmres" and system.unknowns > MAX_ITERATIVE_UNKNOWNS:
        raise ValueError(f"the coupled system has {system.unknowns:,} unknowns, above the iterative-solve limit of "
                         f"{MAX_ITERATIVE_UNKNOWNS:,}")
    LAST.clear()
    LAST["unknowns"] = system.unknowns
    LAST["solver"] = solver
    krylov = None
    if solver == "gmres":
        system.pyamg = _amg.require('solver="gmres"')
        krylov = _bkrylov.CoupledKrylov(system)
        LAST["gmres_iterations"] = []
    start = system.held_state()
    if initial is not None:
        if not isinstance(initial, BuoyantFlow3DResult) or initial.temperature.shape != (system.n_t,) \
                or initial.velocity.shape != (system.fluid_quad.num_nodes, 3):
            raise ValueError("initial must be a BuoyantFlow3DResult of the same mesh and fluid regions")
        u0, _p0, t0 = start
        u, pressure = system.from_fluid(np.asarray(initial.velocity, dtype=float),
                                        np.asarray(initial.pressure, dtype=float))
        u[system.fixed_u] = u0[system.fixed_u]
        temperature = np.asarray(initial.temperature, dtype=float).copy()
        temperature[system.fixed_tt] = t0[system.fixed_tt]
        start = (u, pressure, temperature)
    path = []
    state, history, ok, record = _newton(system, start, 1.0, newton_iterations, krylov)
    part_norms = list(system.part_norms)
    path.append((1.0, len(history) - 1, history[-1], ok, record["linear_stalls"]))
    last_record = record
    reached = 1.0 if ok else 0.0
    if not ok and steps_limit > 1:
        fractions = [2.0 ** -(steps_limit - 1 - i) for i in range(steps_limit)]
        state, reached = start, 0.0
        for fraction in fractions:
            trial, history, ok, record = _newton(system, state, fraction, newton_iterations, krylov)
            path.append((fraction, len(history) - 1, history[-1], ok, record["linear_stalls"]))
            last_record = record
            part_norms = list(system.part_norms)
            if not ok:
                break
            state, reached = trial, fraction
        ok = ok and reached == 1.0
    LAST["linear_stalls"] = sum(p[4] for p in path)
    if not ok:
        where = ""
        if len(system.parts) > 1:
            worst = int(np.argmax(part_norms))
            where = (f"; of the flow rows, {system.parts[worst].label(worst)} has the largest residual "
                     f"{part_norms[worst]:.3e}")
        stall = getattr(system, "linear_stall", None)
        if stall is not None:
            advice = _nkrylov.stall_advice(system.mesh, "use solver=\"direct\" (up to "
                                           f"{MAX_DIRECT_UNKNOWNS:,} unknowns) or start from a solution at a lower "
                                           "Rayleigh number (initial=...)")
            where += f"; the last iterative linear solve did not converge: {stall}; {advice}"
        raise BuoyantFlow3DConvergenceError(
            f"Newton did not reach the normalized residual {TOLERANCE:g} at full gravity: the largest fraction of g "
            f"reached is {reached:g}, the last residual {path[-1][2]:.3e} after {path[-1][1]} iterations at "
            f"{path[-1][0]:g} g ({len(path)} attempt(s), continuation_steps {steps_limit}){where}"
            + (f"; {system.shortfall}" if getattr(system, "shortfall", "") else "")
            + "; raise continuation_steps or newton_iterations, start from a solution at lower gravity (initial=...), "
            "or the flow may have no steady solution here"
            + ("; the residual is at the rounding level of its terms (eps |A| |x|), which no iteration lowers"
               if getattr(system, "at_rounding", False) else ""), reached, path[-1][2], path)
    LAST["newton_residuals"] = tuple(history)
    LAST["at_rounding"] = last_record["at_rounding"]
    system.stopped_at_rounding = last_record["at_rounding"]
    system.stop_rounding_multiple = last_record["rounding_multiple"]
    u, pressure, temperature = state
    if system.gauge:
        pressure = system.zero_mean(pressure)
    try:
        return _result(system, u, pressure, temperature, history, path, steps_limit)
    except _nkrylov.LinearStall as exc:
        # Newton converged; a GMRES solve of the checks after it (the temperature agreement, the conduction heat)
        # did not: no result whose checks are unknown is returned
        raise BuoyantFlow3DCheckError(
            f"Newton converged at full gravity, but a GMRES solve of the checks after it did not ({exc}): the "
            "temperature agreement and the warnings are unknown, so no result is returned; use solver=\"direct\" "
            "where the size allows it", 1.0, history[-1] if history else float("nan"), path) from exc


# -- the result ------------------------------------------------------------------------------

def _heat(system, velocity, temperature, A_T, CS, rhs, F_supg):
    """The heat rates of the coupled residual at the converged state, as a ConjugateHeat3DResult."""
    r_t, _s, _floor = system.heat_residual(A_T, rhs, temperature)
    fixed = system.fixed_tt
    reaction = np.zeros(system.n_t)
    reaction[fixed] = r_t[fixed]
    anchor = system.anchor
    increment = temperature - anchor
    held = system.H @ np.full(system.n_t, anchor)
    advective = CS @ increment - F_supg
    convective = None if system.B is None else system.H @ increment - (system.B - held)
    linear, cells = system.linear, system.cells
    fluid = system.chosen
    T_local = temperature[cells[fluid]]
    u_local = velocity[cells[fluid]]
    rc = system.rho_c[fluid]
    w = 6 * system.volumes[fluid, None] * system.qw[None, :]
    dphi = np.einsum("qnk,tkd->tqnd", system.p2_deriv, system.gradients[fluid])
    div_u = np.einsum("tqnd,tnd->tq", dphi, u_local)
    divergence = -float(np.einsum("t,tq,tq,qi,ti->", rc, w, div_u, system.p2_values, T_local))
    fpts, fwts = common.FACE_POINTS, common.FACE_WEIGHTS
    corners = linear.nodes[linear.tets[fluid]]
    face_flow = np.zeros((linear.num_tets, 4))
    volume_flow = np.zeros((linear.num_tets, 4))       # outward u.n per face, m^3/s
    for lf in range(4):
        embed = np.zeros((len(fpts), 4))
        embed[:, OUTWARD_FACES[lf]] = fpts
        values, _ = adapter.tet10_basis(embed)
        verts = corners[:, OUTWARD_FACES[lf]]
        normal2 = np.cross(verts[:, 1] - verts[:, 0], verts[:, 2] - verts[:, 0])
        u_f = np.einsum("qn,tnd->tqd", values, u_local)
        T_f = np.einsum("qn,tn->tq", values, T_local)
        face_flow[fluid, lf] = rc * np.einsum("q,tqd,td,tq->t", fwts, u_f, normal2, T_f)
        volume_flow[fluid, lf] = np.einsum("q,tqd,td->t", fwts, u_f, normal2)
    ext = system.exterior_local
    speed = float(np.max(np.linalg.norm(u_local, axis=2))) if u_local.size else 0.0
    corner = linear.nodes[np.unique(linear.tets[fluid].ravel())] if np.any(fluid) else np.zeros((1, 3))
    extent = float(np.linalg.norm(corner.max(axis=0) - corner.min(axis=0)))
    alpha = float(np.max(system.k[fluid] / rc)) if np.any(fluid) else 1.0
    system.fluid_speed = (speed, speed * extent / alpha)   # max|u| and max|u| L / alpha over the fluid
    exterior_total = float(face_flow[ext].sum())
    jump = float(face_flow[~ext].sum())
    by_tag = {}
    system.tag_flows = {}                              # tag: (volume inflow, volume outflow)
    for tag, faces in linear.tagged_faces.items():
        rows = [system.key_of.get(tuple(sorted(f))) for f in np.asarray(faces, dtype=int).reshape(-1, 3).tolist()]
        by_tag[tag] = float(sum(face_flow[t, lf] for t, lf in rows if t is not None)) if rows else 0.0
        kept = [(r[0], r[1], f) for r, f in zip(rows, np.asarray(faces, dtype=int).reshape(-1, 3).tolist())
                if r is not None]
        q = np.array([volume_flow[t, lf] for t, lf, _f in kept])
        # a face whose six temperature dofs are all held brings a chosen temperature, whatever tag holds them
        held = np.array([all(int(d) in system.fixed_t for d in quad_faces)
                         for quad_faces in (system.quad.lift_faces(np.array([f]))[0] for _t, _lf, f in kept)],
                        dtype=bool) if kept else np.zeros(0, dtype=bool)
        x = linear.nodes[np.array([f for _t, _lf, f in kept], dtype=int)] if kept else np.zeros((0, 3, 3))
        area = float(0.5 * np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1).sum())
        entering = (q < 0) & ~held
        system.tag_flows[tag] = (float(-q[entering].sum()), float(q[q > 0].sum()), area)
    _, d_c = adapter.tet10_basis(np.full((1, 4), 0.25))
    gradient = np.einsum("nk,tkd,tn->td", d_c[0], system.gradients, temperature[cells])
    heat_flux = -system.k[:, None] * gradient
    centroid = adapter.tet10_basis(np.full((1, 4), 0.25))[0][0]
    u_c = np.einsum("n,tnd->td", centroid, velocity[cells])
    speed = np.linalg.norm(u_c, axis=1)
    projected = np.abs(np.einsum("td,tad->ta", u_c, system.gradients)).sum(axis=1)
    h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
    peclet = system.rho_c * speed * h_stream / (2 * system.k)

    def ro(a):
        return None if a is None else readonly_copy(a)

    heat = ConjugateHeat3DResult(
        temperature=ro(temperature), edges=ro(system.quad.edges), element_order=2,
        stabilization=system.stabilization, heat_flux=ro(heat_flux), generated_heat_rate=ro(system.F),
        residual_heat_rate=ro(r_t), reaction_heat_rate=ro(reaction), outward_prescribed_heat_rate=ro(system.G),
        ambient_convective_heat_rate=ro(system.B), outward_convective_heat_rate=ro(convective),
        advective_heat_rate=ro(advective), outward_enthalpy_flow=MappingProxyType(by_tag),
        exterior_enthalpy_outflow=exterior_total, velocity_divergence_heat_rate=divergence,
        interior_jump_heat_rate=jump, peclet_number=ro(peclet))
    # the gross enthalpy flow and divergence term measured from a level inside the solution's own range (the mixed
    # mean temperature of the fluid entering, else the fluid's mean): at the absolute level they would scale with
    # the zero of temperature and hide any imbalance of a through-flow at 300 K
    entering = ext & (volume_flow < 0)
    flow_in = float(np.sum((rc[:, None] * volume_flow[fluid])[entering[fluid]])) if np.any(entering) else 0.0
    if flow_in < 0:
        level = float(np.sum(face_flow[entering])) / flow_in
    else:
        level = float(np.mean(temperature[np.unique(cells[fluid].ravel())])) if np.any(fluid) else 0.0
    relative = face_flow.copy()
    relative[fluid] -= level * rc[:, None] * volume_flow[fluid]
    mass_divergence = float(np.einsum("t,tq,tq->", rc, w, div_u))
    exterior_gross = float(np.abs(relative[ext]).sum())
    divergence_gross = abs(divergence + level * mass_divergence)
    return heat, exterior_gross, divergence_gross


def _sum(a):
    return 0.0 if a is None else float(np.sum(a))


def _gross(heat):
    """Half the sum of the absolute generated, reaction, prescribed-flux and convective rates per dof."""
    return 0.5 * sum(0.0 if a is None else float(np.sum(np.abs(a))) for a in (
        heat.generated_heat_rate, heat.reaction_heat_rate, heat.outward_prescribed_heat_rate,
        heat.outward_convective_heat_rate))


def _result(system, u, pressure, temperature, history, path, steps_limit):
    velocity = system.whole_velocity(u)
    A_T, CS, rhs, F_supg, _ = system.heat_parts(velocity, temperature, jacobian=False)
    heat, exterior_gross, divergence_gross = _heat(system, velocity, temperature, A_T, CS, rhs, F_supg)
    block = system.solve_temperature(A_T, rhs, temperature)
    agreement = float(np.max(np.abs(block - temperature)) / max(float(np.ptp(temperature)), np.finfo(float).tiny))
    heat_in = (_sum(heat.generated_heat_rate) + _sum(heat.reaction_heat_rate)
               - _sum(heat.outward_prescribed_heat_rate) - _sum(heat.outward_convective_heat_rate))
    imbalance = heat_in - heat.exterior_enthalpy_outflow - heat.velocity_divergence_heat_rate
    gross = _gross(heat) + 0.5 * exterior_gross + divergence_gross
    balance = abs(imbalance) / max(gross, np.finfo(float).tiny)
    plain = abs(heat_in - heat.exterior_enthalpy_outflow) / max(gross, np.finfo(float).tiny)
    warnings, rayleigh = _warnings(system, temperature, velocity, heat)
    warnings += [f"temperature outside its data: {text}" for text in _outside_data(system, temperature)]
    uniform = float(np.ptp(temperature)) <= 1e3 * np.finfo(float).eps * float(np.max(np.abs(temperature)))
    if plain > PLAIN_BALANCE_WARN and not uniform:          # a uniform temperature carries only rounding heat
        warnings.append(f"plain energy balance: the heat in and the enthalpy and heat out differ by {plain:.3g} of the "
                        f"gross heat (above {PLAIN_BALANCE_WARN:g}); relative_energy_balance ({balance:.2g}) closes "
                        "only by counting -int rho_c T div u, because the discrete velocity is divergence-free only "
                        "weakly, so the wall heat rates are off by about that share; refine the mesh")
    if system.pyamg is not None:
        LAST["temperature_block_iterations"] = list(system.block_iterations)
    fluid_velocity, fluid_pressure = system.to_fluid(u, pressure)
    parts = tuple(MappingProxyType({"regions": part.region_names, "nodes": readonly_copy(part.fluid_vertices),
                                    "enclosed": bool(part.setup.enclosed)}) for part in system.parts)
    return BuoyantFlow3DResult(
        mesh=system.mesh, fluid_mesh=system.fluid, fluid_nodes=readonly_copy(system.fluid_nodes),
        velocity=readonly_copy(fluid_velocity), velocity_edges=readonly_copy(system.fluid_quad.edges),
        fluid_parts=parts, pressure=readonly_copy(fluid_pressure), temperature=readonly_copy(temperature),
        edges=readonly_copy(system.quad.edges), heat=heat, temperature_agreement=agreement,
        relative_energy_balance=balance, plain_energy_balance=plain, newton_residuals=tuple(history), continuation=tuple(path),
        continuation_requested=int(steps_limit), rayleigh_number=MappingProxyType(rayleigh),
        peclet_number=heat.peclet_number, warnings=tuple(warnings),
        stopped_at_rounding=bool(getattr(system, "stopped_at_rounding", False)))


# -- warnings --------------------------------------------------------------------------------

def _outside_data(system, temperature):
    """[what galerkin.conjugate_heat says about a temperature outside its data] for the coupled solution's own
    heat, as the 2D engine says it (galerkin._buoyant_flow_common.outside_data): a solved temperature below the lowest
    or above the highest prescribed or ambient temperature that no source or inward flux allows."""
    ambient = [float(a) for _dofs, a in system.ambients]
    sources = [0.0] if system.source is None else [float(np.min(system.source)), float(np.max(system.source))]
    sources += [float(q) for q in system.flux_values]
    data = np.asarray(temperature)[system.fixed_tt].tolist() + ambient
    if not data:
        return []
    text = _resolution.finding(system.cells, np.asarray(temperature), 2, None, None, data,
                               (min(sources), max(sources)))[1]
    return [text] if text else []


def _conduction_heat(system, temperature):
    """(the gross wall heat, the temperature) of the beta = 0 (u = 0) temperature-block solve."""
    zero = np.zeros((system.n_t, 3))
    A_T, CS, rhs, F_supg, _ = system.heat_parts(zero, temperature, jacobian=False, advect=False)
    conduction = system.solve_temperature(A_T, rhs, temperature)
    r_t, _s, _f = system.heat_residual(A_T, rhs, conduction)
    reaction = np.zeros(system.n_t)
    reaction[system.fixed_tt] = r_t[system.fixed_tt]
    anchor = system.anchor
    convective = None if system.B is None else (system.H @ (conduction - anchor)
                                                - (system.B - system.H @ np.full(system.n_t, anchor)))
    return 0.5 * sum(0.0 if a is None else float(np.sum(np.abs(a)))
                     for a in (system.F, reaction, system.G, convective)), conduction


def _closed_box_onset(aspect):
    """Ra_c of a closed box heated from below: log Ra_c linear in log A between the points of CLOSED_BOX_ONSET, its
    end values outside them."""
    a, ra = np.array(CLOSED_BOX_ONSET).T
    return float(np.exp(np.interp(np.log(aspect), np.log(a), np.log(ra))))


def _onset(system, tets, direction):
    """(upper, lower, the words that name them): bounds of the onset Rayleigh number of a fluid region. A closed
    box's, where the region's fluid is an axis-aligned box with gravity along one axis and every face of its border a
    no-slip wall (all three components held at 0, the fluid-solid interface among them): CLOSED_BOX_ONSET at its
    narrower and at its wider width (equal for a square box). The unbounded layer's 1708 otherwise, both."""
    layer = (ONSET_RAYLEIGH, ONSET_RAYLEIGH, "the onset of an unbounded layer")
    axis = int(np.argmax(np.abs(direction)))
    if np.any(np.abs(np.delete(direction, axis)) > 1e-12):
        return layer
    fl = system.fluid
    cells = fl.tets[tets]
    nodes = fl.nodes[np.unique(cells)]
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    x = fl.nodes[cells]
    volume = float(np.abs(np.einsum("ti,ti->t", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))).sum()) / 6
    if not abs(volume - float(np.prod(hi - lo))) <= 1e-6 * float(np.prod(hi - lo)):
        return layer
    held = np.zeros(system.fluid_quad.num_nodes, dtype=bool)
    for part in system.parts:
        keys = np.asarray(part.setup.keys, dtype=np.int64)
        full = np.bincount(keys // 3, minlength=part.n2) == 3
        still = full & np.all(np.asarray(part.setup.u, dtype=float).reshape(-1, 3) == 0.0, axis=1)
        held[part.fluid_map[still]] = True
    faces = np.sort(cells[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    keys, counts = np.unique(faces, axis=0, return_counts=True)
    border = keys[counts == 1]
    if not np.all(held[np.asarray(system.fluid_quad.lift_faces(border), dtype=np.int64)]):
        return layer
    extent = hi - lo
    narrow, wide = sorted(float(w) for w in np.delete(extent, axis) / extent[axis])
    if narrow == wide:
        return (*(_closed_box_onset(narrow),) * 2, f"the onset of a closed box {narrow:.3g} times as wide as tall")
    return (_closed_box_onset(narrow), _closed_box_onset(wide),
            f"a closed box {narrow:.3g} by {wide:.3g} times as wide as tall")


def _faces_across(system, parent, direction):
    """(bottom, top): the P2 nodes (F, 6) and areas (F,) of the fluid region's boundary triangles across g (normal
    within 1e-3 of g) at its lowest and highest level along g; None for a side that has none."""
    tets = np.asarray(system.mesh.tets)[parent]
    faces = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    keys, counts = np.unique(faces, axis=0, return_counts=True)
    border = keys[counts == 1]
    x = np.asarray(system.mesh.nodes, dtype=float)[border]
    normal = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    area = 0.5 * np.linalg.norm(normal, axis=1)
    across = np.abs(normal @ direction) >= (1 - 1e-3) * 2 * area
    level = x.mean(axis=1) @ direction
    nodes = np.asarray(system.mesh.nodes, dtype=float)[np.unique(tets)] @ direction
    span = float(np.ptp(nodes))
    out = []
    for end in (nodes.max(), nodes.min()):                  # along g: the bottom is the largest, the top the smallest
        chosen = across & (np.abs(level - end) <= 1e-6 * span)
        out.append((np.asarray(system.quad.lift_faces(border[chosen]), dtype=np.int64), area[chosen])
                   if np.any(chosen) else None)
    return tuple(out)


def _conductances(faces, temperature, conduction, dofs, wall_heat, conduction_heat):
    """(the conductance, that of conduction): the wall heat over the area-mean temperature difference of the region's
    two faces across g (_faces_across; its range where it has none). With a heat flux held the heat is that of
    conduction whatever the flow does, and the flow shows in that difference; not in the range, which a rising plume
    widens just above onset."""
    if faces[0] is not None and faces[1] is not None:
        across = _face_mean(faces[0], temperature) - _face_mean(faces[1], temperature)
        rest_across = _face_mean(faces[0], conduction) - _face_mean(faces[1], conduction)
    else:
        across, rest_across = float(np.ptp(np.asarray(temperature)[dofs])), float(np.ptp(np.asarray(conduction)[dofs]))
    tiny = np.finfo(float).tiny
    return wall_heat / max(across, tiny), conduction_heat / max(rest_across, tiny)


def _face_mean(face, temperature):
    """The area mean of a P2 temperature over triangles (the edge-midpoint rule, exact for quadratics)."""
    nodes, area = face
    return float(area @ np.asarray(temperature)[nodes[:, 3:]].mean(axis=1) / area.sum())


#: the cube's own onset over the fine one at n cells along its height (G7's method): a coarse mesh's onset is at most
#: this far above the true one at n cells across the region's smallest extent (measured on ten boxes: from 2 cells on,
#: 1.04 to 1.23, all at or below it; below 2 cells there is no factor)
COARSE_ONSET_FACTOR = ((2, 1.55203), (3, 1.13550), (4, 1.05233), (5, 1.02411), (6, 1.01209), (12, 1.0))


def _coarse_factor(cells):
    """COARSE_ONSET_FACTOR at this many cells (log-linear between its points, 1 from 12); None below 2 cells."""
    if cells < COARSE_ONSET_FACTOR[0][0]:
        return None
    n, f = np.array(COARSE_ONSET_FACTOR).T
    return float(np.exp(np.interp(cells, n, np.log(f))))


def _extrapolated_onset(system, coarse):
    """The onset fraction s extrapolated from this mesh's (coarse) and that of the mesh split into eight (h / 2):
    s_f - (coarse - s_f) / (2^MESH_ONSET_ORDER - 1). None where the split system is above MAX_DIRECT_UNKNOWNS or its
    onset is not found."""
    from ._octasect import octasect
    finer = _system.Coupled(octasect(system.mesh), *system.arguments)
    if finer.unknowns > MAX_DIRECT_UNKNOWNS:
        return None
    _heat, conduction = _conduction_heat(finer, np.full(finer.n_t, float(system.anchor)))
    fine = _mesh_onset(finer, conduction)
    return None if fine is None else fine - (coarse - fine) / (2.0 ** MESH_ONSET_ORDER - 1.0)


def _mean_edge(fluid, tets):
    """The volume-weighted mean edge length of these tetrahedra of the fluid mesh: the sum of volume times mean edge
    over the volume. Weighted by volume, a refined corner does not fill the average, and the coarse bulk, which sets
    how far the mesh's own onset is off, is what counts."""
    x = np.asarray(fluid.nodes, dtype=float)[np.asarray(fluid.tets)[tets]]
    edges = np.stack([np.linalg.norm(x[:, a] - x[:, b], axis=1)
                      for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))], axis=1)
    volume = np.abs(np.einsum("ti,ti->t", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))) / 6
    return float(volume @ edges.mean(axis=1) / volume.sum())


def _mesh_onset(system, conduction):
    """The smallest fraction s > 0 of gravity at which the Jacobian at rest (velocity 0, the conduction temperature)
    is singular: the onset on this mesh is s times the Rayleigh number solved. At u = 0 the Jacobian is J0 + s Bc,
    Bc the buoyancy's coupling of T into the momentum rows (the advection's derivative does not depend on s), so 1 / s
    is the largest real eigenvalue of J0^-1 (-Bc), from ARPACK on an LU of J0. None where it is not measured: above
    MAX_DIRECT_UNKNOWNS, or ARPACK fails, or no positive real eigenvalue is among the six largest."""
    if system.unknowns > MAX_DIRECT_UNKNOWNS:
        return None
    u, pressure, _T = system.held_state()
    _n, _v, J1 = system.residual(u, pressure, conduction, 1.0, jacobian=True)
    _n, _v, J0 = system.residual(u, pressure, conduction, 0.0, jacobian=True)
    coupling = (J1 - J0).tocsr()
    try:
        factors = splu(J0.tocsc())
        operator = LinearOperator(J0.shape, matvec=lambda x: factors.solve(-(coupling @ x)), dtype=float)
        # a fixed start vector: ARPACK's own random one carries over from earlier calls in the process
        start = np.random.default_rng(0).standard_normal(J0.shape[0])
        values = eigs(operator, k=6, which="LM", v0=start, ncv=min(J0.shape[0] - 1, 24), tol=1e-12,
                      return_eigenvectors=False)
    except (RuntimeError, ArpackError, ArpackNoConvergence):
        return None
    real = values.real[(np.abs(values.imag) <= 1e-8 * np.abs(values)) & (values.real > 0)]
    return float(1.0 / real.max()) if len(real) else None


def _stably_layered(system, parent, temperature, direction):
    """Whether the conduction temperature (beta = 0) in these tetrahedra falls along g (heated from above, the volume
    mean of grad T . g negative) and is curl-free there as in _rest_exists: a stable layer with no wall layer to
    resolve. The conduction field, not the solved one: a coarse mesh's spurious flow bends the solved one."""
    w = 6 * system.volumes[parent, None] * system.qw[None, :]
    dphi = np.einsum("qnk,tkd->tqnd", system.p2_deriv, system.gradients[parent])
    gradient = np.einsum("tqnd,tn->tqd", dphi, np.asarray(temperature)[system.cells[parent]])
    along = gradient @ direction
    across = float(np.einsum("tq,tq->", w, np.linalg.norm(np.cross(gradient, direction), axis=2)))
    return float(np.einsum("tq,tq->", w, along)) < 0 and across <= REST_CURL * float(np.einsum("tq,tq->", w, np.abs(along)))


def _rest_exists(system, parent, conduction, direction):
    """Whether the conduction field's buoyancy in these tetrahedra is curl-free, so that a rest state solves the
    equations: the volume mean of |grad T x g| is below REST_CURL of that of |grad T . g| (a layer heated from below:
    2.1e-14; a side-heated or corner-cooled box: about 1)."""
    w = 6 * system.volumes[parent, None] * system.qw[None, :]
    dphi = np.einsum("qnk,tkd->tqnd", system.p2_deriv, system.gradients[parent])
    gradient = np.einsum("tqnd,tn->tqd", dphi, conduction[system.cells[parent]])
    across = float(np.einsum("tq,tq->", w, np.linalg.norm(np.cross(gradient, direction), axis=2)))
    along = float(np.einsum("tq,tq->", w, np.abs(gradient @ direction)))
    return across <= REST_CURL * along


def _cells_across(system):
    """The flow solvers' warning about passages the mesh does not resolve (galerkin.stokes3d's CellsAcrossWarning:
    a passage blocked by the mesh, or fewer than 1.5 cells across the gap between facing no-slip walls, the
    fluid-solid interface among them), once per fluid part that has one."""
    out = []
    for part in system.parts:
        found = _blocked_passages.notice(part.quad, part.setup.keys, part.held_tags, [part.setup.u])
        if found:
            named = f" of the fluid part with regions {', '.join(map(repr, part.region_names))}" if len(system.parts) > 1 else ""
            out.append(f"cells across{named}: {found}")
    return out


def _inflow_without_temperature(system):
    """One warning per fluid boundary tag without a prescribed temperature through which fluid enters (at the
    converged state): the entering temperature there is what the natural condition (zero conductive flux) gives,
    not a chosen value. Natural inflow at an open end is ordinary, so it is warned, not refused."""
    flows = {t: v for t, v in getattr(system, "tag_flows", {}).items() if t != INTERFACE}
    speed, peclet = getattr(system, "fluid_speed", (0.0, 0.0))
    if not flows or peclet < ROUNDING_PECLET:             # a fluid at rest takes in only rounding
        return []
    entering = sum(a for a, _b, _area in flows.values())
    out = []
    for tag in sorted(flows):
        inflow, outflow, area = flows[tag]
        # round-off against what the flow could carry through the tag (max|u| times its area)
        if tag in system.temperature_tags or not inflow > INFLOW_FLOOR * speed * area:
            continue
        out.append(f"inflow without temperature: fluid enters through {tag!r} ({inflow:.3g} m^3/s, "
                   f"{inflow / (inflow + outflow):.3g} of the flow through {tag!r} and "
                   f"{inflow / entering:.3g} of all the fluid entering) and {tag!r} has no prescribed_temperature: "
                   "the temperature of the entering fluid there is what the natural condition (zero conductive "
                   "flux) gives, not a value you chose; prescribe the temperature of the entering fluid on "
                   f"{tag!r} if it is known")
    return out


def _open_faces(system):
    """The fluid boundary faces with neither a prescribed velocity nor a traction, and their tags."""
    fluid = system.fluid
    ext = _system.exterior_mask(fluid.tets, fluid.num_nodes)
    owner, local_face = np.nonzero(ext)
    faces = _system.face_keys(fluid.tets[:, OUTWARD_FACES][owner, local_face])
    covered = set()
    for tag, tag_faces in fluid.tagged_faces.items():
        if tag == INTERFACE or tag in system.user_velocity_tags:
            covered |= _system.face_keys(tag_faces)
    open_faces = faces - covered
    tags = sorted(tag for tag, tag_faces in fluid.tagged_faces.items()
                  if _system.face_keys(tag_faces) & open_faces)
    return len(open_faces), tags


def _thermal_layer(system, region_tets, name, ra, extent):
    """The thermal-layer warning of one fluid region (amendment item 1), or None. h_n = 3 V / A of each fluid
    tetrahedron with a face on a held or convective wall; warned when max h_n > c L Ra^(-1/4)."""
    if THERMAL_LAYER_FACTOR is None or not ra > THERMAL_LAYER_RAYLEIGH:
        return None
    linear = system.linear
    walls = system.cooled_faces
    h = 0.0
    for t in system.chosen[region_tets].tolist():
        tet = linear.tets[t]
        for lf in range(4):
            face = tet[OUTWARD_FACES[lf]]
            if tuple(sorted(face.tolist())) in walls:
                x = linear.nodes[face]
                area = 0.5 * np.linalg.norm(np.cross(x[1] - x[0], x[2] - x[0]))
                h = max(h, 3 * system.volumes[t] / area)
    delta = extent * ra ** -0.25
    if h > THERMAL_LAYER_FACTOR * delta:
        return (f"thermal layer under-resolved: fluid region {name} has a Rayleigh estimate of {ra:.3g}, whose wall "
                f"layer is about {delta:.3g} m thick, but the wall cells are up to {h:.3g} m; refine near the heated "
                "and cooled walls")
    return None


def _warnings(system, temperature, velocity, heat):
    out = []
    dynamic, scale = getattr(system, "momentum_scales", (0.0, 0.0))
    ratio = scale / dynamic if dynamic > 0 else 0.0
    LAST["momentum_scale_ratio"] = ratio
    _speed, peclet = getattr(system, "fluid_speed", (0.0, 0.0))
    if ratio > HYDROSTATIC_RATIO and peclet >= ROUNDING_PECLET:   # at rest the load is all there is
        out.append(f"hydrostatic load: the momentum rows' scale is {ratio:.3g} times the flow's own viscous and "
                   "convective terms, because a load that the pressure balances (a uniform body force such as rho g) "
                   "fills it; Newton's tolerance against that scale then allows a velocity error of up to about "
                   f"{TOLERANCE * ratio:.1e} of the flow (a known limit of this engine); leave the hydrostatic part "
                   "out of body_force_density where the inputs allow it (gravitational_acceleration acts through "
                   "beta (T - T_ref) only)")
    out.extend(_inflow_without_temperature(system))
    out.extend(_cells_across(system))
    count, tags = _open_faces(system)
    if count:
        out.append(f"open boundary: {count} face(s) of the fluid boundary (tags {tags}) have neither a "
                   "prescribed_velocity nor a traction: they are open (zero traction), not walls; name every wall "
                   "with (0, 0, 0)")
    fluid_dofs = np.unique(system.cells[system.chosen].ravel())
    T_f = temperature[fluid_dofs]
    beta_max = float(system.beta.max()) if len(system.beta) else 0.0
    spread = float(np.max(np.abs(T_f - system.t_ref))) if len(T_f) else 0.0
    if beta_max * spread > NON_BOUSSINESQ:
        out.append(f"non-Boussinesq: beta * max|T - T_ref| over the fluid is {beta_max * spread:.3g} (above "
                   f"{NON_BOUSSINESQ:g}); the density changes too much for the Boussinesq model, whose results "
                   "then lose accuracy")
    levels = list(system.fixed_t.values()) + [ambient for _dofs, ambient in system.ambients]
    driven = (len(levels) > 1 and float(np.ptp(levels)) > 0) or bool(np.any(system.G)) or bool(np.any(system.F))
    excess = float(getattr(system, "heat_floor_excess", 0.0))
    if driven and excess > WARN_EXCESS:
        level = float(np.max(np.abs(temperature)))
        spread = float(np.ptp(temperature))
        resolved = np.finfo(float).eps * level / spread if spread > 0 else np.inf
        if resolved > RESOLUTION_LIMIT:
            raise ValueError(
                f"rounding refuses this solve: temperature differences of {spread:.2g} K at a level of {level:.6g} K "
                f"are resolved only to eps T0 / dT = {resolved:.1e}, above {RESOLUTION_LIMIT:g}; there the velocity "
                "was measured 3 to 24 times further off than that, so no stated accuracy holds. Solve with "
                "temperatures measured from a nearby level (T - T_ref) where the inputs allow it, or with larger "
                "differences")
        # a stop above the rounding of the terms (rounding_multiple x > STOP_REPORTED; the rounding itself is
        # 0.1-0.25) leaves the velocity at least about STOP_ERROR x eps T0 / dT off: say so rather than the converged
        # value (the 2D engine's wording)
        multiple = float(getattr(system, "stop_rounding_multiple", 0.0))
        if multiple > STOP_REPORTED:
            accuracy = (f"Newton stopped with its residual at {multiple:.2g} eps of its terms, above their rounding, "
                        f"so the velocity can be wrong by at least about {STOP_ERROR * multiple * resolved:.1e} "
                        f"(eps T0 / dT = {resolved:.1e} once converged)")
        else:
            accuracy = (f"The velocity can be wrong by at least about eps T0 / dT = {resolved:.1e}, with or without "
                        "convection")
        # neither number is a bound: both were measured on a side-heated air square, and with heat entering through
        # a wall flux or a volume source the error was larger
        out.append(f"rounding limits the resolution: temperature differences of {spread:.2g} K at a level of "
                   f"{level:.6g} K are below the rounding of the heat rows (their floor is {excess:.2g} times their own "
                   f"scale). {accuracy}; solve with temperatures measured from a nearby level (T - T_ref) where the "
                   "inputs allow it, or with larger differences")
    rayleigh = {}
    g = float(np.linalg.norm(system.g))
    fl = system.fluid
    direction = system.g / g if g > 0 else np.array([0.0, 0.0, -1.0])
    wall_heat = conduction_heat = conduction = None
    for r, name in enumerate(fl.region_names):
        tets = np.flatnonzero(fl.regions == r)
        if not len(tets):
            continue
        parent = system.chosen[tets]
        dofs = np.unique(system.cells[parent])
        dT = float(np.ptp(temperature[dofs]))
        nodes = fl.nodes[np.unique(fl.tets[tets])]
        extent = float(np.ptp(nodes @ direction))
        rho = float(system.rho_f[tets].mean())
        mu = float(system.mu_f[tets].mean())
        k = float(system.k[parent].mean())
        rc = float(system.rho_c[parent].mean())
        beta = float(system.beta[tets].mean())
        ra = g * beta * dT * extent**3 / ((mu / rho) * (k / rc))
        rayleigh[name] = ra
        if ra > TURBULENT_RAYLEIGH:
            out.append(f"turbulence likely: the Rayleigh estimate of fluid region {name!r} is {ra:.3g} (above "
                       f"{TURBULENT_RAYLEIGH:g}); this steady laminar model may not hold there")
        upper, lower, which = _onset(system, tets, direction) if g > 0 else (ONSET_RAYLEIGH,) * 2 + ("",)
        faces = _faces_across(system, parent, direction) if g > 0 else (None, None)
        fixed = np.zeros(system.n_t, dtype=bool)
        fixed[system.fixed_tt] = True
        loose = sum(1 for f in faces if f is None or not np.all(fixed[f[0]]))
        lowered = ONSET_NOT_HELD[loose]
        lower = lowered * lower
        if ra > lower and g > 0:
            peclet = float(np.max(np.linalg.norm(velocity[dofs], axis=1))) * extent / (k / rc)
            # the volume mean of grad T . g over the region (exact for P2: the gradient is linear on a tetrahedron)
            w = 6 * system.volumes[parent, None] * system.qw[None, :]
            dphi = np.einsum("qnk,tkd->tqnd", system.p2_deriv, system.gradients[parent])
            gradient = np.einsum("tqnd,tn->tqd", dphi, temperature[system.cells[parent]])
            along = float(np.einsum("tq,tqd,d->", w, gradient, direction))
            if along > 0:
                if wall_heat is None:
                    wall_heat = _gross(heat)
                if conduction is None:
                    conduction_heat, conduction = _conduction_heat(system, temperature)
                # the wall heat of conduction tells a rest state only where one exists: in a side-heated box the
                # flow moves, and a corner error can make its wall heat equal the conduction heat
                # the conductance, the wall heat over the region's temperature range, against that of the conduction
                # solve: with a heat flux held, the heat is that of conduction whatever the flow does, and the flow
                # shows in the range instead (with both temperatures held, the ranges are the same). One-sided: where
                # a rest state exists, less than conduction is a coarse mesh's spurious flow, not convection
                tiny = np.finfo(float).tiny
                conductance, rest_conductance = _conductances(faces, temperature, conduction, dofs, wall_heat,
                                                              conduction_heat)
                conducting = (conductance - rest_conductance <= REST_HEAT * max(rest_conductance, tiny)
                              and _rest_exists(system, parent, conduction, direction))
                if peclet < REST_PECLET or conducting:
                    why = (f"its flow is at rest (max|u| L / alpha = {peclet:.2g})" if peclet < REST_PECLET else
                           f"it is at rest or nearly so: its conductance (wall heat over the mean temperature "
                           f"difference of its faces across g) {conductance:.4g} W/K is at most {REST_HEAT:.0%} above "
                           f"that of conduction, {rest_conductance:.4g} W/K, so its heat is that of conduction "
                           f"(max|u| L / alpha = {peclet:.2g})")
                    heated = (f"fluid region {name!r} is heated from below (its temperature rises along g) with a "
                              f"Rayleigh estimate of {ra:.3g}")
                    roll = ("The rest state solves the equations but is usually unstable here, and Newton found it; "
                            "to reach the convective state, solve once with a body_force_density of the size of the "
                            "buoyancy rho beta dT |g|, shaped as one roll, and pass that result as initial=")
                    recipe = f"yet {why}. {roll}"
                    refine = (f"yet {why}. First refine the mesh to at least {MESH_ONSET_CELLS} cells along g and solve "
                              f"again: there the onset measured on the mesh settles it. {roll}")
                    if ra > upper:
                        bound = ", the onset of a square box as wide as its narrower width" if " by " in which else ""
                        out.append(f"at rest above onset: {heated}, above {upper:.4g} ({which}{bound}), {recipe}")
                    else:
                        # between the square boxes of its two widths: the onset on this mesh decides
                        single = sum(bool(np.any(fl.regions == q)) for q in range(len(fl.region_names))) == 1
                        exists = _rest_exists(system, parent, conduction, direction)
                        cells = extent / _mean_edge(fl, tets)
                        fine = cells >= MESH_ONSET_CELLS
                        readable = cells >= MESH_EXTRAPOLATION_CELLS   # too coarse below: neither onset is read
                        s_c = _mesh_onset(system, conduction) if single and exists and readable else None
                        bounded = None
                        if s_c is not None and not fine:
                            split = _extrapolated_onset(system, s_c)
                            if split is None:                # the split mesh not measured: bound from this one
                                smallest = float(np.min(np.ptp(nodes, axis=0)))
                                least = smallest / _mean_edge(fl, tets)
                                factor = _coarse_factor(least)
                                bounded = None if factor is None else (s_c, factor, least)
                            s_c = split
                        held = ("" if lowered == 1 else
                                f"; the lower bound is {lowered:g} of it, as {loose} of the fluid's faces across g "
                                f"{'is' if loose == 1 else 'are'} not held at a temperature")
                        band = (f"between {lower:.4g} and {upper:.4g}, the onsets of square boxes as wide as its "
                                f"wider and its narrower width ({which}{held})" if " by " in which else
                                f"between {lower:.4g} and {upper:.4g} ({which}{held})")
                        if s_c is None and bounded is not None and bounded[0] < 1:
                            out.append(f"at rest above onset: {heated}, above {bounded[0] * ra:.4g}, the onset of "
                                       f"this box on this mesh (measured at the rest state; a coarse mesh raises its "
                                       f"own onset, never lowers it; its Rayleigh estimate is {band}), {recipe}")
                        elif s_c is None and bounded is not None and bounded[0] >= bounded[1]:
                            out.append(f"rest between onsets: {heated}, {band}; its onset is at least "
                                       f"{bounded[0] * ra / bounded[1]:.4g}, this mesh's own {bounded[0] * ra:.4g} "
                                       f"over {bounded[1]:.3g}, the largest a mesh of {bounded[2]:.2g} cells across "
                                       f"the region's smallest extent raises it (the cube's), so the rest state is "
                                       f"below its onset and {why}; the mesh split into eight was above "
                                       f"{MAX_DIRECT_UNKNOWNS:,} unknowns; a finer mesh or a smaller box settles it")
                        elif s_c is None:
                            reason = ("the system has more than one fluid region" if not single else
                                      "the conduction field's buoyancy is not curl-free, so it is no rest state"
                                      if not exists else
                                      f"{cells:.2g} cells along g, fewer than {MESH_EXTRAPOLATION_CELLS}: neither this "
                                      "mesh's onset nor that of the mesh split into eight can be read"
                                      if not readable else
                                      f"{cells:.2g} cells along g, fewer than {MESH_ONSET_CELLS}, and the mesh split into "
                                      f"eight is above {MAX_DIRECT_UNKNOWNS:,} unknowns or its onset was not found"
                                      if not fine else
                                      f"above {MAX_DIRECT_UNKNOWNS:,} unknowns" if system.unknowns > MAX_DIRECT_UNKNOWNS
                                      else "its eigenvalue solve did not give it")
                            out.append(f"at rest above onset: {heated}, {band}; this box's own onset was not "
                                       f"measured on this mesh ({reason}), so it may lie below {ra:.3g}, "
                                       f"{recipe if fine else refine}")
                        elif s_c < 1:
                            where = ("on this mesh" if fine else f"extrapolated from this mesh ({cells:.2g} cells "
                                     "along g) and the mesh split into eight")
                            out.append(f"at rest above onset: {heated}, above {s_c * ra:.4g}, the onset of this box "
                                       f"{where} (measured at the rest state; its Rayleigh estimate is {band}), {recipe}")
                        else:
                            if fine:
                                out.append(f"rest between onsets: {heated}, {band}; on this mesh its onset is "
                                           f"{s_c * ra:.4g} (measured at the rest state), above it, so the rest state "
                                           f"is stable on this mesh and {why}; a finer mesh lowers the onset (by 5 % "
                                           "on the cube from 4 to 12 cells along the height), so a rest this close to "
                                           "it may move there")
                            else:
                                out.append(f"rest between onsets: {heated}, {band}; its onset extrapolated from this "
                                           f"mesh ({cells:.2g} cells along g) and the mesh split into eight is "
                                           f"{s_c * ra:.4g} (measured at the rest state), above it, and {why}; the "
                                           "extrapolation gave the cube's onset within 0.4 % from 2 and 4 cells, so "
                                           "a rest this close to it may move on a finer mesh")
        if ra > THERMAL_LAYER_RAYLEIGH and conduction is None:
            conduction_heat, conduction = _conduction_heat(system, temperature)
        layer = None if conduction is not None and _stably_layered(system, parent, conduction, direction) else \
            _thermal_layer(system, tets, repr(name), ra, extent)
        if layer:
            out.append(layer)
    return out, rayleigh
