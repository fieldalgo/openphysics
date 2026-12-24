# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D transient laminar buoyant flow: Boussinesq natural convection in time, conduction in solid regions.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0   in the fluid,
    rho_c dT/dt + rho_c u . grad T - div(k grad T) = Q                                                everywhere,

with galerkin.buoyant_flow's space discretization unchanged (Taylor–Hood P2/P1 on the fluid sub-mesh, P2
temperature on the whole mesh, SUPG with tau lagged, one Navier–Stokes block and pressure gauge per fluid part, the
fluid–solid interface no-slip). The momentum mass is rho-weighted per fluid part (galerkin.transient_navier_stokes'
``M``), the heat mass ``M_T = int rho_c phi_i phi_j`` on the whole mesh (rho_c = 0 in a solid gives quasi-static
conduction there).

Time is integrated on a uniform grid by backward Euler in the first step and BDF2,
``(3 x^{n+1} - 4 x^n + x^{n-1}) / (2 dt)``, after, for velocity and temperature alike. Every step is solved by
Newton's method on the coupled (u, p, T) system with the steady Jacobian plus ``(alpha_0/dt) M`` on the velocity
block and ``(alpha_0/dt) M_T`` on the temperature block (alpha_0 = 1, then 3/2), started from ``2 x^n - x^{n-1}``
(``x^0`` in the first step) with the new level's prescribed values; it takes at least one Newton solve and at most
10, and stops at a normalized residual of ``newton_tolerance`` (default 1e-10), else
TransientBuoyantFlowConvergenceError names the step and time and carries the levels computed before it. With SUPG
the strong residual holds the step's discrete time derivative; tau is the steady formula, without a 1/dt term.
There is no gravity continuation inside a step. The initial state is used as given (it is not projected). NumPy and SciPy only. See
docs/packages/galerkin/transient_buoyant_flow.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
import inspect
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from . import _electrostatics_p2 as _p2
from . import _transient_flow as _flow
from ._buoyant_flow_common import CoupledSystem, flow_warnings, refuse_two_conditions, vector2
from ._buoyant_flow_stop import SETTLED, Settled
from ._conjugate_heat_common import exterior_mask, local_edges, source_values, tag_edges
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import STALL_RATIO, STOP_NOISE, STOP_ROUNDING, rounding_stop
from .buoyant_flow import BuoyantFlowResult
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.triangles import triangle_geometry
from .mesh import Mesh
from .property_laws import as_law

__all__ = ["TransientBuoyantFlowConvergenceError", "TransientBuoyantFlowResult", "solve_transient_buoyant_flow"]

TOLERANCE = 1e-10                 # normalized residual, as galerkin.buoyant_flow and galerkin.transient_navier_stokes
NEWTON_STEPS = _flow.NEWTON_STEPS   # Newton solves per time step, at most (at least one is always taken)
#: past NEWTON_STEPS, up to this many more solves while the floored residual is at the tolerance and the own-scale
#: one still falls clearly (by more than STALL_RATIO per solve): the floor does not end a falling step for want of
#: solves. A step still falling then is not at rounding and is refused as unconverged
ROUNDING_EXTRA_STEPS = 5
#: what two warnings advise a Python caller (simcase.transient_buoyant2d replaces them: a document takes neither
#: newton_tolerance nor an initial velocity)
JUMP_ADVICE = ("Restart at the jump: end the run at its instant and start a new run there from the last level "
               "(initial_temperature=result.temperature[-1], initial_velocity=result.velocity[-1]: one level, so "
               "backward Euler, then BDF2)")
DEFECT_ADVICE = "refine the mesh for the first, lower newton_tolerance for the second"
MATCH = 1e-12                     # equal temperatures of a dof named by two tags, relative
CONTINUE = 1e-12                  # a continued run's first instant and step against the earlier run's, relative to dt
HEAT_DEFECT = 1e-3                # relative_heat_defect above this at some step: warned
JUMP_RATIO = 4.0                  # a step's input change over the previous step's above this is checked for a jump
JUMP_LEVELS = 30                  # bisections of such a step (to dt / 2^30)
JUMP_SMALLEST = 1e-12             # input changes below this, relative to the inputs' size, are not checked
INSIDE = 1e-10                    # a point's barycentric coordinates down to -1e-10 count as inside a triangle
CANDIDATES = 16                   # nearest triangle centroids tried before every triangle is


class TransientBuoyantFlowConvergenceError(RuntimeError):
    """Newton's method did not converge in a time step. ``time_index`` is the index into ``time`` of the instant the
    step reaches (1 for the first step), ``time`` that instant (s) and ``history`` the normalized residuals of the
    step (at its start, then after each Newton solve). ``partial`` is the TransientBuoyantFlowResult of the levels
    computed before it (time[:time_index]; its fields as field_interval asked and its last two levels), or None."""

    def __init__(self, message, time_index, *, time, history):
        refuse_text("time", time)
        super().__init__(message)
        self.time_index, self.time = int(time_index), float(time)
        self.history = tuple(float(r) for r in history)
        self.partial = None                            # set by the stepper when levels were computed


@dataclass(frozen=True)
class TransientBuoyantFlowResult(ResultSurface):
    """A transient buoyant flow, per metre of depth. Arrays are read-only.

    mesh, fluid_mesh, fluid_nodes, velocity_edges, edges and fluid_parts as BuoyantFlowResult. time (S+1,) s and
    time_step the step used (s; a continued run takes its initial result's, so that BDF2 continues bit for bit).
    Fields at the levels ``field_steps`` (F,) (indices into time: every ``field_interval``-th level, and the last
    two): velocity (F, n_f + e_f, 2) m/s at the fluid_mesh's P2 dofs, pressure (F, n_f) Pa at its nodes (zero mean
    over each enclosed part; NaN at level 0 unless ``initial`` carried one), temperature (F, N + E) K at the P2 dofs
    of ``mesh``. ``fields_at(points, level)`` evaluates a stored level at points.

    Series (S+1,) at every instant: stored_heat_per_depth int rho_c T (J/m), kinetic_energy_per_depth 1/2 u^T M u
    (J/m). Series (S,) for every step, at the instant it reaches, from the step's own system:
    heat_storage_rate_per_depth 1^T M_T D_t T (D_t the step's difference), generated_heat_rate_per_depth (the
    source load), prescribed_heat_rate_per_depth (the consistent reactions summed over every prescribed-temperature
    dof, mass term included, positive in), reaction_heat_rate_per_depth {tag: (S,)} the same over each prescribed
    tag's dofs (a dof on two tags counts in both), outward_prescribed_heat_rate_per_depth (the inward_heat_flux load,
    outward), outward_convective_heat_rate_per_depth, advective_heat_rate_per_depth int rho_c u . grad T, which is
    enthalpy_outflow_per_depth (int rho_c T u . n over the boundary, outward) plus divergence_heat_defect_per_depth
    (-int rho_c T div u: Taylor–Hood's velocity is divergence-free only against P1), residual_heat_rate_per_depth
    the sum of the free temperature rows' residual (what Newton left); heat_rate_imbalance_per_depth = storage -
    (generated + prescribed + residual - outward prescribed - outward convective - advective), zero up to rounding
    whatever the defect and the residual are, and relative_energy_balance its size over the largest term.
    relative_heat_defect: |storage - (generated + prescribed - outward prescribed - outward convective - enthalpy
    outflow)|, the defect and the residual together, over the largest term; a step above 1e-3 is warned, and so is a
    step whose free rows leave a gross residual (half the sum of |residual|) above 1e-3 of it. probe_points {name: (2,)} m; probe_velocity {name: (S+1, 2)}, probe_temperature
    {name: (S+1,)}, probe_pressure {name: (S,)} (at time[1:]), evaluated in the P2/P1 fields (velocity zero and
    pressure NaN at a probe outside the fluid). newton_residuals: per step, the normalized residual at its start and
    after each Newton solve; newton_solves (S,); stopped_at_rounding (S,): whether the step stopped at the rounding
    level of its terms (its residual in the rows' own scale above newton_tolerance, the floored one at or below it,
    at the rounding of its terms and stalled) rather than at the tolerance itself. rayleigh_number and warnings as BuoyantFlowResult: the Rayleigh
    estimates and the temperature warnings (non-Boussinesq, turbulence likely) at the step where each is largest,
    the rest at the last level; then the warnings of this engine (jumps, the heat balance, Newton's residual).
    """
    mesh: Mesh
    fluid_mesh: Mesh
    fluid_nodes: np.ndarray
    velocity_edges: np.ndarray
    edges: np.ndarray
    fluid_parts: tuple
    time: np.ndarray
    time_step: float
    field_steps: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    temperature: np.ndarray
    stored_heat_per_depth: np.ndarray
    kinetic_energy_per_depth: np.ndarray
    heat_storage_rate_per_depth: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    prescribed_heat_rate_per_depth: np.ndarray
    reaction_heat_rate_per_depth: Mapping
    outward_prescribed_heat_rate_per_depth: np.ndarray
    outward_convective_heat_rate_per_depth: np.ndarray
    advective_heat_rate_per_depth: np.ndarray
    residual_heat_rate_per_depth: np.ndarray
    heat_rate_imbalance_per_depth: np.ndarray
    relative_energy_balance: np.ndarray
    enthalpy_outflow_per_depth: np.ndarray
    divergence_heat_defect_per_depth: np.ndarray
    relative_heat_defect: np.ndarray
    probe_points: Mapping
    probe_velocity: Mapping
    probe_temperature: Mapping
    probe_pressure: Mapping
    newton_residuals: tuple
    newton_solves: np.ndarray
    stopped_at_rounding: np.ndarray
    stabilization: str
    rayleigh_number: Mapping
    warnings: tuple

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "heat rates and energies"
    UNITS = MappingProxyType({
        "time": "s", "time_step": "s", "velocity": "m/s", "pressure": "Pa", "temperature": "K", "stored_heat_per_depth": "J/m",
        "kinetic_energy_per_depth": "J/m", "rayleigh_number": "1", "relative_energy_balance": "1",
        "relative_heat_defect": "1",
        **{name: "W/m" for name in (
            "heat_storage_rate_per_depth", "generated_heat_rate_per_depth", "prescribed_heat_rate_per_depth",
            "reaction_heat_rate_per_depth", "outward_prescribed_heat_rate_per_depth",
            "outward_convective_heat_rate_per_depth", "advective_heat_rate_per_depth",
            "residual_heat_rate_per_depth", "heat_rate_imbalance_per_depth", "enthalpy_outflow_per_depth",
            "divergence_heat_defect_per_depth")}})

    def fields_at(self, points, level=-1):
        """{"velocity": (P, 2) m/s, "pressure": (P,) Pa, "temperature": (P,) K} at the points (P, 2) in m, from the
        stored level ``level`` (an index into field_steps). The temperature is evaluated in its P2 field on mesh,
        the velocity (P2) and pressure (P1) on fluid_mesh; a point outside the fluid gets velocity 0 and pressure
        NaN. A point outside the mesh raises ValueError."""
        refuse_text("points", points)
        if isinstance(level, (bool, np.bool_)) or not isinstance(level, (int, np.integer)) \
                or not -len(self.field_steps) <= level < len(self.field_steps):
            raise ValueError(f"level must be an index into field_steps ({len(self.field_steps)} stored levels)")
        points = _points(points, "points")
        whole = _Sampler(self.mesh, points, self.edges, outside="raise")
        fluid = _Sampler(self.fluid_mesh, points, self.velocity_edges, outside="mark")
        return MappingProxyType({"velocity": readonly_copy(fluid.p2(self.velocity[level])),
                                 "pressure": readonly_copy(fluid.p1(self.pressure[level])),
                                 "temperature": readonly_copy(whole.p2(self.temperature[level]))})


# -- point evaluation -----------------------------------------------------------------------------

def _points(points, name):
    if is_live(points):
        raise TypeError(f"{name}: galerkin.transient_buoyant_flow takes NumPy values only")
    array = np.asarray(points)
    if array.shape == (2,):
        array = array[None]
    if array.ndim != 2 or array.shape[1] != 2 or array.dtype.kind not in "iuf" \
            or not np.all(np.isfinite(array.astype(float))):
        raise ValueError(f"{name} must be finite (P, 2) coordinates in m")
    return array.astype(float)


class _Sampler:
    """The triangle holding each point and the point's barycentric coordinates there, for P1 and P2 fields on
    ``mesh`` (straight triangles; ``edges`` the P2 edge list numbering the field's midpoint dofs)."""

    def __init__(self, mesh, points, edges, outside):
        nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
        self.tri, self.n = tri, len(nodes)
        a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
        det = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])

        def bary(k, x):
            d = x - a[k]
            l1 = (d[..., 0] * (c[k, 1] - a[k, 1]) - d[..., 1] * (c[k, 0] - a[k, 0])) / det[k]
            l2 = ((b[k, 0] - a[k, 0]) * d[..., 1] - (b[k, 1] - a[k, 1]) * d[..., 0]) / det[k]
            return np.stack([1 - l1 - l2, l1, l2], axis=-1)

        count = min(CANDIDATES, len(tri))
        _d, near = cKDTree((a + b + c) / 3).query(points, k=count)
        near = np.asarray(near).reshape(len(points), count)
        lam = bary(near, points[:, None, :])                              # (P, k, 3)
        worst = lam.min(axis=2)
        pick = np.argmax(worst, axis=1)
        rows = np.arange(len(points))
        self.k, self.lam = near[rows, pick], lam[rows, pick]
        for i in np.flatnonzero(worst.max(axis=1) < -INSIDE).tolist():  # not among the nearest: every triangle
            every = bary(np.arange(len(tri)), points[i][None, :])
            best = int(np.argmax(every.min(axis=1)))
            self.k[i], self.lam[i] = best, every[best]
        self.inside = self.lam.min(axis=1) >= -INSIDE
        if outside == "raise" and not self.inside.all():
            x = points[np.flatnonzero(~self.inside)[0]]
            raise ValueError(f"point ({x[0]:.6g}, {x[1]:.6g}) is outside the mesh")
        index = {tuple(e): self.n + j for j, e in enumerate(np.asarray(edges).tolist())}
        local = tri[self.k]
        mids = [np.array([index[(min(p, q), max(p, q))] for p, q in local[:, list(pair)].tolist()], dtype=int)
                for pair in _p2.LOCAL_EDGES]
        self.cells = np.concatenate([local] + [m.reshape(-1, 1) for m in mids], axis=1)
        self.basis = _p2.basis(self.lam)                                  # (P, 6)

    def p2(self, values):
        out = np.einsum("pi,pi...->p...", self.basis, np.asarray(values, dtype=float)[self.cells])
        out[~self.inside] = 0.0
        return out

    def p1(self, values):
        out = np.einsum("pa,pa->p", self.lam, np.asarray(values, dtype=float)[self.tri[self.k]])
        out[~self.inside] = np.nan
        return out


# -- the time-step system ------------------------------------------------------------------------

class _TransientCoupled(CoupledSystem):
    """galerkin.buoyant_flow's coupled system with one time step's terms: c M u - M h_u on every fluid part's
    momentum rows (c M in its Jacobian) and c M_T T - M_T h_T on the heat rows (``heat_parts``'s time term), with
    the step coefficient c and the histories set by the stepper. ``coefficient`` None is the steady system."""

    storage_fixes_level = True   # c M_T makes a component that stores heat well posed without a held temperature

    def __init__(self, *args, t0, **kwargs):
        def flow(mesh, rho, mu, prescribed, traction, force):
            return _flow.Transient(mesh, rho, mu, prescribed, traction, force, t0)
        super().__init__(*args, flow_class=flow, **kwargs)
        self.mass_t = self._matrix(np.einsum("t,tq,qi,qj->tij", self.rho_c, self.w, self.phi, self.phi))
        self.points = _p2.affine_geometry(self.mesh)[4]
        self.coefficient, self.history_t = None, None
        self.abs_mass_t = abs(self.mass_t)
        self.velocity_scale = 0.0
        for part in self.parts:
            part.history = None
            ones = np.ones(2 * part.flow.n2)
            part.row_sizes = (abs(part.flow.A) @ ones, abs(part.flow.M) @ ones, abs(part.flow.B) @ ones)

    def heat_parts(self, u, temperature, time_term=None):
        """The steady engine's heat pieces, the last of them kept for the step's heat rates."""
        out = super().heat_parts(u, temperature, time_term)
        self.last_heat = (u, temperature, time_term, out[0], out[1])
        return out

    def momentum_term(self, part, u_k):
        if self.coefficient is None:
            return None
        M = part.flow.M
        return (self.coefficient * (M @ u_k) - part.history,
                self.coefficient * (abs(M) @ np.abs(u_k)) + np.abs(part.history))

    def momentum_jacobian(self, part):
        return None if self.coefficient is None else self.coefficient * part.flow.M

    def heat_time_term(self, anchor):
        return None if self.coefficient is None else (self.coefficient, self.history_t, anchor)

    def heat_time_absolute(self, term):
        """|M_T| (|h| + c |anchor|): the history and the anchor's time term at the absolute temperature level (their
        difference is what the right-hand side holds)."""
        c, h, anchor = term
        return self.abs_mass_t @ (np.abs(h) + c * abs(anchor))

    def velocity_floor(self, part):
        """(momentum, continuity) row sizes at the velocity scale U of the run (``velocity_scale``): the largest
        free row of (|A| + c |M|) U 1 and of |B| U 1. A velocity at the rounding of U is not measured against its own
        rounding (a flow that has decayed to 1e-161 m/s, a state at rest after a solve)."""
        U = self.velocity_scale
        if not U:
            return 0.0, 0.0
        a, m, b = part.row_sizes
        rows = a if self.coefficient is None else a + self.coefficient * m
        return (float(np.max(rows[part.free_u])) * U if len(part.free_u) else 0.0,
                float(np.max(b[part.free_p])) * U if len(part.free_p) else 0.0)

    def set_step(self, coefficient, history_u, history_t):
        """The step coefficient c and the histories (velocity unknowns, temperature) with D_t x = c x - h."""
        self.coefficient, self.history_t = coefficient, history_t
        for part in self.parts:
            part.history = part.flow.M @ history_u[self.velocity_slice(part)]

    def set_source(self, source):
        """The heat source load for a callback of the points (Q, 2) alone."""
        self.q = source_values(self.mesh, source, self.points)
        self.F = np.bincount(self.cells.ravel(), weights=np.einsum("tq,qi,tq->ti", self.w, self.phi, self.q).ravel(),
                             minlength=self.n_t)

    def check_flux(self, part):
        """The steady engine's zero-net-flux check of an enclosed part, at the current prescribed values."""
        self._check_zero_net_flux(part, len(self.parts))

    def prescribed_velocity_vector(self):
        """The velocity unknowns: the prescribed values at the held dofs, zero elsewhere."""
        u = np.zeros(self.n_u)
        for part in self.parts:
            fl, o = part.flow, part.u_offset
            if len(fl.fixed):
                values = np.array([fl.held[d] for d in fl.fixed.tolist()])
                u[o + fl.fixed], u[o + fl.fixed + fl.n2] = values[:, 0], values[:, 1]
        return u

    def kinetic_energy(self, u):
        return 0.5 * sum(float(u[self.velocity_slice(part)] @ (part.flow.M @ u[self.velocity_slice(part)]))
                         for part in self.parts)

    def heat_rates(self, u, temperature):
        """The step's heat rates (W/m): storage, the gross values of storage and of the outward convective heat (half
        the sums of their |per dof|), generated, the residual per dof, outward prescribed, outward convective and the
        advective sum int rho_c u . grad T with its divergence defect -int rho_c T div u."""
        anchor = self.anchor
        last = getattr(self, "last_heat", None)
        if last is not None and last[0] is u and last[1] is temperature and last[2] is not None \
                and last[2][2] == anchor:
            A_T, rhs = last[3], last[4]                             # the final residual's own pieces
        else:
            A_T, rhs, _d = self.heat_parts(u, temperature, self.heat_time_term(anchor))
        held = self.H @ np.full(self.n_t, anchor)
        residual = A_T @ (temperature - anchor) - (rhs - held)
        whole = self.P @ u
        u_q = np.einsum("qi,tic->tqc", self.phi, np.stack([whole[:self.n_t], whole[self.n_t:]], axis=-1)[self.cells])
        grad_t = np.einsum("tqjd,tj->tqd", self.dphi, temperature[self.cells])
        advective = float(np.einsum("t,tq,tqc,tqc->", self.rho_c, self.w, u_q, grad_t))
        # its part that is not a boundary enthalpy flow: -int rho_c T div u (Taylor–Hood's u is divergence-free only
        # against P1, so this is not zero). The quadrature is exact for it, so the rest, int rho_c u . grad T +
        # int rho_c T div u, is the boundary integral of rho_c T u . n (interior edges cancel: u and T are continuous)
        divergence = np.einsum("tqjc,tjc->tq", self.dphi,
                               np.stack([whole[:self.n_t], whole[self.n_t:]], axis=-1)[self.cells])
        defect = -float(np.einsum("t,tq,qi,ti,tq->", self.rho_c, self.w, self.phi, temperature[self.cells],
                                  divergence))
        stored = self.mass_t @ (self.coefficient * temperature - self.history_t)
        storage, gross = float(np.sum(stored)), float(np.sum(np.abs(stored))) / 2
        per_dof = self.H @ temperature - self.Bc
        convective, gross_convective = float(np.sum(per_dof)), float(np.sum(np.abs(per_dof))) / 2
        return (storage, (gross, gross_convective), float(np.sum(self.F)), residual, float(np.sum(self.G)), convective,
                (advective, defect))


def _edge_set(mesh, tag):
    edges = (mesh.boundary_edges or {}).get(tag) if isinstance(tag, str) else None
    if edges is None:
        return set()
    return {(min(a, b), max(a, b)) for a, b in np.asarray(edges, dtype=int).reshape(-1, 2).tolist()}


def _refuse_shared_edges(mesh, prescribed_velocity, traction, prescribed_temperature, inward_heat_flux, convection):
    """Two boundary tags that share edges, where one condition would be lost or applied twice, are refused by edge
    sets (refuse_two_conditions compares the names only): a flux or convection under a prescribed temperature and a
    traction under a prescribed velocity would be ignored; two flux, convection or traction tags would add up."""
    def tags(mapping):
        return [t for t in (mapping or {}) if isinstance(t, str)]
    sets = {}
    for name, mapping in (("prescribed_velocity", prescribed_velocity), ("traction", traction),
                          ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                          ("convection", convection)):
        if isinstance(mapping, Mapping):
            sets[name] = [(t, _edge_set(mesh, t)) for t in tags(mapping)]

    def check(first, second, what):
        for i, (a, edges_a) in enumerate(sets.get(first, [])):
            for j, (b, edges_b) in enumerate(sets.get(second, [])):
                if (first == second and j <= i) or (first != second and a == b):
                    continue                               # the same tag, or names refuse_two_conditions compares
                shared = edges_a & edges_b
                if shared:
                    raise ValueError(f"{first} tag {a!r} and {second} tag {b!r} share {len(shared)} edge(s): {what}; "
                                     "give each edge one condition (split the tags)")
    check("inward_heat_flux", "inward_heat_flux", "the flux would be applied twice there")
    check("convection", "convection", "the convection would be applied twice there")
    check("traction", "traction", "the traction would be applied twice there")
    check("prescribed_temperature", "inward_heat_flux", "the flux would be ignored under the prescribed temperature")
    check("prescribed_temperature", "convection", "the convection would be ignored under the prescribed temperature")
    check("prescribed_velocity", "traction", "the traction would be ignored under the prescribed velocity")


def _arity(value, count):
    """Whether a callback accepts ``count`` positional arguments (True when its signature cannot be read)."""
    try:
        signature = inspect.signature(value)
    except (TypeError, ValueError):
        return True
    try:
        signature.bind(*range(count))
    except TypeError:
        return False
    return True


def _real(values, name):
    """A callback's values as floats; complex (or other non-real) values are refused, not cast (casting would drop
    the imaginary part with only a NumPy warning)."""
    array = np.asarray(values)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name}: the callback returned {array.dtype} values; give real numbers (K, m/s)")
    return array.astype(float)


def _timed(name, value, what="(x, y, t)", count=3):
    if callable(value) and not _arity(value, count):
        raise ValueError(f"{name}: a callback here takes {what}, evaluated at the new time level; this one does not "
                         f"accept {count} positional arguments")


def _without(dofs, free, name):
    """The dofs of tag ``name`` but the ones named in free_temperature_dofs."""
    free = np.asarray(free)
    if free.ndim != 1 or free.dtype.kind not in "iu" or not set(free.tolist()) <= set(dofs):
        raise ValueError(f"free_temperature_dofs[{name!r}] must list P2 dofs of the tag's edges")
    left = sorted(set(dofs) - set(free.tolist()))
    if not left:
        raise ValueError(f"free_temperature_dofs[{name!r}] leaves the tag no dof to hold")
    return left


class _Temperatures:
    """prescribed_temperature resolved to the P2 dofs of ``mesh``: {dof: K} at a time, a tag's callback (x, y, t)
    evaluated at its dofs."""

    def __init__(self, mesh, prescribed, free=None):
        if not isinstance(prescribed, Mapping):
            raise ValueError("prescribed_temperature must map boundary tags or dof indices to temperatures in K")
        space, t = _p2.space(mesh), triangle_geometry(mesh)[1]
        tri_index, local_index = np.nonzero(exterior_mask(t))
        ab = local_edges(t)[tri_index, local_index]
        oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        key = {(min(a, b), max(a, b)): (a, b, k) for a, b, k in oriented.tolist()}
        self.coords = np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[space.edges[:, 0]]
                                                         + mesh.nodes[space.edges[:, 1]])])
        self.entries, self.tag_dofs = [], {}
        for name, value in prescribed.items():
            if is_live(value):
                raise TypeError("prescribed_temperature: galerkin.transient_buoyant_flow takes NumPy values only")
            if isinstance(name, str):
                rows = tag_edges(mesh, oriented, key, name, "prescribed_temperature")
                if not len(rows):
                    raise ValueError(f"prescribed_temperature tag {name!r} holds no exterior edge")
                dofs = sorted(set(rows[:, :2].ravel().tolist())
                              | {space.edge_dof[(min(a, b), max(a, b))] for a, b in rows[:, :2].tolist()})
                if free and name in free:
                    dofs = _without(dofs, free[name], name)
                self.tag_dofs[name] = np.array(dofs, dtype=int)
            elif isinstance(name, (bool, np.bool_)) or not isinstance(name, (int, np.integer)):
                raise ValueError("prescribed_temperature keys must be boundary tags (str) or dof indices (int)")
            elif callable(value):
                raise ValueError(f"prescribed_temperature[{name}]: a dof index takes a constant temperature; give a "
                                 "tag for a callback (x, y, t)")
            elif not 0 <= name < space.size:
                raise ValueError(f"prescribed_temperature dof {name} is outside the {space.size} temperature dofs")
            else:
                dofs = [int(name)]
            if callable(value):
                _timed(f"prescribed_temperature[{name!r}]", value)
            else:
                value = finite_scalar(value, "prescribed_temperature value")
            self.entries.append((name, np.array(dofs, dtype=int), value))
        self.dynamic = any(callable(v) for _n, _d, v in self.entries)

    def at(self, t):
        fixed, origin = {}, {}
        for name, dofs, value in self.entries:
            if callable(value):
                raw = value(readonly_copy(self.coords[dofs, 0]), readonly_copy(self.coords[dofs, 1]), t)
                if is_live(raw):
                    raise TypeError("prescribed_temperature: galerkin.transient_buoyant_flow takes NumPy values only")
                values = np.broadcast_to(_real(raw, f"prescribed_temperature[{name!r}]"), dofs.shape)
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"prescribed_temperature[{name!r}] must be finite (at t = {t:.6g} s)")
            else:
                values = np.full(len(dofs), value)
            for dof, v in zip(dofs.tolist(), values.tolist()):
                if dof in fixed:
                    if abs(fixed[dof] - v) > MATCH * max(abs(fixed[dof]), abs(v)):
                        raise ValueError(f"prescribed_temperature gives dof {dof} two temperatures at t = {t:.6g} s: "
                                         f"{fixed[dof]!r} K from {origin[dof]} and {v!r} K from {name!r}")
                    continue
                fixed[dof], origin[dof] = v, repr(name)
        return fixed


# -- the solver ---------------------------------------------------------------------------------

def solve_transient_buoyant_flow(mesh, *, fluid_regions, mass_density, dynamic_viscosity, thermal_conductivity,
                                 volumetric_heat_capacity, isobaric_expansion_coefficient, reference_temperature,
                                 gravitational_acceleration, time, initial_temperature=None,
                                 prescribed_velocity=None, traction=None, prescribed_temperature=None,
                                 inward_heat_flux=None, convection=None, heat_source_density=None,
                                 free_temperature_dofs=None, body_force_density=None, stabilization="supg",
                                 initial_velocity=None, initial=None,
                                 probes=None, field_interval=1, newton_tolerance=TOLERANCE):
    """Solve 2D transient laminar Boussinesq convection in the fluid regions with conduction in the solids; returns a
    TransientBuoyantFlowResult.

    mesh, fluid_regions, the material data, reference_temperature, gravitational_acceleration, inward_heat_flux,
    convection and stabilization: as galerkin.buoyant_flow.solve_buoyant_flow, constant in time
    (volumetric_heat_capacity may be 0 in a solid: no heat is stored there).
    prescribed_velocity, traction, body_force_density: as there, where every callback takes (x, y, t) and is
        evaluated at the new time level (constants are constant in time).
    prescribed_temperature: {tag: K or a callback (x, y, t)} or {dof index: K}, evaluated at the new time level.
    free_temperature_dofs: {tag of prescribed_temperature: P2 dofs of its edges that it does not hold}. For an inlet: the
        points it shares with a solid, where no fluid enters and a held temperature would take the solid's heat out.
        Another entry that names such a dof holds it.
    heat_source_density: W/m^3, a scalar, {region: value} or a callback (points (Q, 2), t) -> (Q,).
    time: (S+1,) instants in s, strictly increasing and uniformly spaced (1e-12 relative, or to the rounding of the
        instants: 4 eps max|t| and 1e-9 of a step, as np.linspace(600, 660, 601)), S >= 1.
    initial_temperature: K, a scalar, an (N + E,) array at the P2 dofs of mesh (as the result's temperature) or a
        callback (x, y) -> (...,); initial_velocity: None (rest), an (n_f + e_f, 2) array at the fluid_mesh's P2
        dofs (as the result's velocity) or a callback (x, y) -> (..., 2). Both are used as given, the prescribed dofs
        included (not projected).
    initial: instead of those two, a BuoyantFlowResult (one level: the first step is backward Euler) or a
        TransientBuoyantFlowResult (its last two levels: BDF2 continues, so time[0] must be its last instant and the
        step its step) of the same mesh and fluid regions.
    probes: {name: (x, y)} points in m whose velocity, temperature and pressure are recorded at every step.
    field_interval: fields are stored every field_interval-th level (and at the last two levels).
    newton_tolerance: the normalized residual at which a step's Newton iteration stops (default 1e-10). It is
        not a residual relative to the step's first one (the ``relative_tolerance`` of other solvers): each
        group of rows (each fluid part's momentum rows, its continuity rows, and the free temperature rows) has
        max|r| divided by the largest row scale of that group, the scale being the sum of the absolute values of
        the row's terms (|A| |x| + |b|) at the current iterate; the normalized residual is the largest of these
        ratios, as in galerkin.buoyant_flow. A scale is never below 100 eps / newton_tolerance (at most 1) times the
        same terms at the absolute temperature level, nor, for the flow rows, at the run's velocity scale (the
        largest initial or prescribed velocity, or the free-fall velocity of the temperatures given), so rounding
        at a Kelvin level or at rest is not measured against itself.

    A prescribed value or load that jumps during the run makes BDF2 first order from there on; a jump found in the
    time-dependent inputs (by bisecting a step whose input change stands out) is warned, with the advice to restart
    at it from the last level (initial_temperature=..., initial_velocity=...: backward Euler, then BDF2).

    Raises TransientBuoyantFlowConvergenceError when a step does not reach newton_tolerance in 10 Newton solves,
    and ValueError for invalid input.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("isobaric_expansion_coefficient", isobaric_expansion_coefficient),
                        ("heat_source_density", heat_source_density), ("body_force_density", body_force_density),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration), ("time", time),
                        ("initial_temperature", initial_temperature), ("initial_velocity", initial_velocity),
                        ("newton_tolerance", newton_tolerance)):
        refuse_text(name, value)
    for name, value in (("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("probes", probes)):
        refuse_tagged_text(name, value)
    for name, value in (("dynamic_viscosity", dynamic_viscosity), ("thermal_conductivity", thermal_conductivity)):
        if any(as_law(v) is not None for v in (value.values() if isinstance(value, Mapping) else (value,))):
            raise ValueError(f"{name}: temperature laws are for the steady engine only "
                             "(galerkin.buoyant_flow.solve_buoyant_flow); the transient engine takes constants, per "
                             "region")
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
    refuse_two_conditions("prescribed_velocity", prescribed_velocity, "traction", traction)
    for other, value in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        refuse_two_conditions("prescribed_temperature", prescribed_temperature, other, value)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    _refuse_shared_edges(mesh, prescribed_velocity, traction, prescribed_temperature, inward_heat_flux, convection)
    for name, mapping in (("prescribed_velocity", prescribed_velocity), ("traction", traction)):
        for tag, value in (mapping or {}).items():
            _timed(f"{name}[{tag!r}]", value)
    _timed("body_force_density", body_force_density)
    _timed("heat_source_density", heat_source_density, "(points, t)", 2)
    if isinstance(field_interval, (bool, np.bool_)) or not isinstance(field_interval, (int, np.integer)) \
            or field_interval < 1:
        raise ValueError("field_interval must be an int >= 1 (fields are stored every field_interval-th level)")
    tolerance = finite_scalar(newton_tolerance, "newton_tolerance")
    if not 0 < tolerance < 1:
        raise ValueError("newton_tolerance must be in (0, 1)")
    t, dt = _flow.times(time)
    t_ref = finite_scalar(reference_temperature, "reference_temperature")
    g = vector2(gravitational_acceleration, "gravitational_acceleration")
    prescribed_temperature = {} if prescribed_temperature is None else prescribed_temperature

    dynamic_source = callable(heat_source_density)
    source = (lambda points: heat_source_density(points, t[0])) if dynamic_source else heat_source_density
    dynamic_flow = any(callable(v) for m in (prescribed_velocity, traction) for v in (m or {}).values()) \
        or callable(body_force_density)
    # constant prescribed temperatures go to the steady system as given; with a callback, as {dof: value at t[0]}
    temperatures = None
    unknown = set(free_temperature_dofs or {}) - {k for k in prescribed_temperature if isinstance(k, str)}
    if unknown:
        raise ValueError(f"free_temperature_dofs names {sorted(map(repr, unknown))}, no tag of prescribed_temperature")
    if free_temperature_dofs or any(callable(v) for v in prescribed_temperature.values()):
        temperatures = _Temperatures(mesh, prescribed_temperature, free_temperature_dofs)
        prescribed_temperature = temperatures.at(t[0])
    system = _TransientCoupled(mesh, fluid_regions, mass_density, dynamic_viscosity, isobaric_expansion_coefficient,
                               thermal_conductivity, volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction,
                               prescribed_temperature, source, inward_heat_flux, convection, stabilization,
                               body_force_density, t0=t[0])
    if temperatures is None:
        temperatures = _Temperatures(mesh, prescribed_temperature)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    system.tolerance = tolerance                       # the rounding floor of the residual scales is relative to it
    start = _initial_state(system, mesh, t, dt, initial, initial_temperature, initial_velocity)
    system.initial_note = _other_properties(system, initial)
    if isinstance(initial, TransientBuoyantFlowResult):
        dt = float(initial.time_step)                  # checked equal to 1e-12 above; the same number continues BDF2
    probe = _probes(system, probes)

    def set_time(tn):
        if dynamic_flow:
            for part in system.parts:
                part.flow.at_time(tn)
                if part.gauge:
                    system.check_flux(part)
        if temperatures.dynamic:
            system.fixed_t = temperatures.at(tn)
        if dynamic_source:
            system.set_source(lambda points: heat_source_density(points, tn))

    def data():
        """The time-dependent inputs as the step uses them (prescribed temperatures and velocities, the flow loads,
        the heat source load), for the jump check."""
        out = []
        if temperatures.dynamic:
            out.append(np.array([system.fixed_t[d] for d in sorted(system.fixed_t)], dtype=float))
        if dynamic_flow:
            for part in system.parts:
                fl = part.flow
                out.append(np.array([fl.held[d] for d in sorted(fl.held)], dtype=float).ravel())
                out.append(np.asarray(fl.load, dtype=float))
        if dynamic_source:
            out.append(np.asarray(system.F, dtype=float))
        return np.concatenate(out) if out else None

    watch = _Jumps(set_time, data) if (dynamic_flow or temperatures.dynamic or dynamic_source) else None
    return _march(system, t, dt, start, set_time, temperatures, probe, field_interval, tolerance, watch)


class _Jumps:
    """Finds a discontinuity in time of the time-dependent inputs. A step whose change of the inputs exceeds
    JUMP_RATIO times the previous step's (or the first step that changes them) is bisected JUMP_LEVELS times,
    following the half that changes more; a jump keeps at least half of the step's change in the last interval
    (dt / 2^JUMP_LEVELS), a smooth or kinked input shrinks with it. The inputs are left set at the step's time."""

    def __init__(self, set_time, data):
        self.set_time, self.data = set_time, data
        self.levels, self.change, self.found = [data()], None, []

    def step(self, t_old, t_new):
        value = self.data()
        change = float(np.max(np.abs(value - self.levels[-1]))) if len(value) else 0.0
        size = float(np.max(np.abs(value))) if len(value) else 0.0
        candidate = change > JUMP_SMALLEST * size and (self.change is None or change > JUMP_RATIO * self.change)
        if candidate:
            a, b, low, high = t_old, t_new, self.levels[-1], value
            try:
                for _ in range(JUMP_LEVELS):
                    mid = 0.5 * (a + b)
                    self.set_time(mid)
                    middle = self.data()
                    if np.max(np.abs(middle - low)) >= np.max(np.abs(high - middle)):
                        b, high = mid, middle
                    else:
                        a, low = mid, middle
            except ValueError:                             # the inputs refused at an intermediate instant
                a = None
            self.set_time(t_new)
            if a is not None and float(np.max(np.abs(high - low))) >= 0.5 * change:
                self.found.append((t_new, 0.5 * (a + b), change))
        self.levels, self.change = [value], change




# -- the initial state and the probes --------------------------------------------------------------

def _same_mesh(result, mesh):
    m = result.mesh
    return (np.shape(m.nodes) == np.shape(mesh.nodes) and np.shape(m.triangles) == np.shape(mesh.triangles)
            and np.array_equal(m.nodes, mesh.nodes) and np.array_equal(m.triangles, mesh.triangles))


def _same_fluid(result, system):
    """Whether a result's fluid is this system's: the same fluid_nodes and, part by part, the same regions and nodes."""
    nodes = np.asarray(result.fluid_nodes)
    if nodes.shape != system.fluid_nodes.shape or not np.array_equal(nodes, system.fluid_nodes) \
            or len(result.fluid_parts) != len(system.parts):
        return False
    return all(tuple(theirs["regions"]) == tuple(mine.region_names)
               and np.array_equal(np.asarray(theirs["nodes"]), np.asarray(mine.nodes))
               for theirs, mine in zip(result.fluid_parts, system.parts))


def _other_properties(system, initial):
    """The warning when ``initial`` is a steady result computed with other mu or k than this run's constants (for
    example with temperature laws, which this engine does not take), or None."""
    if not isinstance(initial, BuoyantFlowResult):
        return None
    found = []
    for name, ranges, mesh, values, unit in (
            ("dynamic_viscosity", initial.dynamic_viscosity, system.fluid, system.mu_f, "Pa s"),
            ("thermal_conductivity", initial.thermal_conductivity, system.mesh, system.k, "W/(m K)")):
        regions = np.asarray(mesh.regions)
        for r, region in enumerate(mesh.region_names):
            mine = values[regions == r]
            if region not in ranges or not len(mine):
                continue
            lo, hi = ranges[region]
            if max(abs(lo - mine.min()), abs(hi - mine.max())) > 1e-12 * max(abs(hi), abs(float(mine.max()))):
                found.append(f"{name} of region {region!r} {lo:.4g} to {hi:.4g} {unit} there, {float(mine.min()):.4g} "
                             f"{unit} here")
    if not found:
        return None
    return ("initial: the steady result was computed with other properties (" + "; ".join(found) + "): this run "
            "starts from the state of another problem, so its first steps relax to this one's (temperature laws are "
            "for the steady engine only; this engine takes constants)")


def _initial_state(system, mesh, t, dt, initial, initial_temperature, initial_velocity):
    """(velocity levels, temperature levels (one or two, the last first in time order), the pressure unknowns to
    start from, the level-0 pressure on the fluid sub-mesh or None)."""
    n_t, n_f = system.n_t, system.n_fluid_dofs
    if initial is not None:
        if initial_temperature is not None or initial_velocity is not None:
            raise ValueError("give either initial or initial_temperature (with initial_velocity), not both")
        if not isinstance(initial, (BuoyantFlowResult, TransientBuoyantFlowResult)):
            raise ValueError("initial must be a BuoyantFlowResult or a TransientBuoyantFlowResult")
        velocity, temperature = np.asarray(initial.velocity, dtype=float), np.asarray(initial.temperature, dtype=float)
        pressure = np.asarray(initial.pressure, dtype=float)
        last = (velocity.shape[-2:], temperature.shape[-1:], pressure.shape[-1:])
        if not _same_mesh(initial, mesh) or last != ((n_f, 2), (n_t,), (len(system.fluid.nodes),)):
            raise ValueError("initial must be a result of the same mesh and fluid regions")
        if not _same_fluid(initial, system):
            mine = sorted(r for part in system.parts for r in part.region_names)
            theirs = sorted(r for part in initial.fluid_parts for r in part["regions"])
            raise ValueError(f"initial is a result of the fluid regions {theirs} (its fluid_nodes and parts), not of "
                             f"{mine}: its velocity and pressure belong to other nodes")
        if isinstance(initial, BuoyantFlowResult):
            u, p = system.from_fluid(velocity, pressure)
            return [u], [temperature.copy()], p, pressure.copy()
        steps = np.asarray(initial.field_steps)
        before = np.asarray(initial.time, dtype=float)
        if len(steps) < 2 or steps[-2] != len(before) - 2 or steps[-1] != len(before) - 1:
            raise ValueError("initial must hold its last two levels")
        if abs(t[0] - before[-1]) > CONTINUE * dt or abs(float(initial.time_step) - dt) > CONTINUE * dt:
            raise ValueError(f"initial is a TransientBuoyantFlowResult that ends at t = {before[-1]:.12g} s with the "
                             f"step {float(initial.time_step):.12g} s: time must start there with the same step (BDF2 "
                             "continues from its last two levels)")
        levels = [system.from_fluid(velocity[i], pressure[i]) for i in (-2, -1)]
        return ([levels[0][0], levels[1][0]], [temperature[-2].copy(), temperature[-1].copy()], levels[1][1],
                pressure[-1].copy())
    if initial_temperature is None:
        raise ValueError("initial_temperature is required (K: a scalar, an array at the P2 dofs or a callback "
                         "(x, y)), unless initial= is given")
    coords = np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[system.space.edges[:, 0]]
                                                + mesh.nodes[system.space.edges[:, 1]])])
    if callable(initial_temperature):
        _timed("initial_temperature", initial_temperature, "(x, y)", 2)
        values = initial_temperature(readonly_copy(coords[:, 0]), readonly_copy(coords[:, 1]))
        if is_live(values):
            raise TypeError("initial_temperature: galerkin.transient_buoyant_flow takes NumPy values only")
        temperature = np.broadcast_to(_real(values, "initial_temperature"), (n_t,)).copy()
    elif is_live(initial_temperature):
        raise TypeError("initial_temperature: galerkin.transient_buoyant_flow takes NumPy values only")
    else:
        array = np.asarray(initial_temperature)
        if array.dtype.kind not in "iuf" or array.shape not in ((), (n_t,)):
            raise ValueError(f"initial_temperature must be a scalar, a ({n_t},) array at the P2 dofs of mesh (the "
                             "nodes, then the edge midpoints) or a callback (x, y)")
        temperature = np.broadcast_to(array.astype(float), (n_t,)).copy()
    if not np.all(np.isfinite(temperature)):
        raise ValueError("initial_temperature must be finite")
    if initial_velocity is None:
        velocity = np.zeros((n_f, 2))
    elif callable(initial_velocity):
        _timed("initial_velocity", initial_velocity, "(x, y)", 2)
        fluid, edges = system.fluid, system.fluid_space.edges
        points = np.concatenate([fluid.nodes, 0.5 * (fluid.nodes[edges[:, 0]] + fluid.nodes[edges[:, 1]])])
        values = initial_velocity(readonly_copy(points[:, 0]), readonly_copy(points[:, 1]))
        if is_live(values):
            raise TypeError("initial_velocity: galerkin.transient_buoyant_flow takes NumPy values only")
        velocity = np.broadcast_to(_real(values, "initial_velocity"), (n_f, 2)).copy()
    elif is_live(initial_velocity):
        raise TypeError("initial_velocity: galerkin.transient_buoyant_flow takes NumPy values only")
    else:
        velocity = np.asarray(initial_velocity)
        if velocity.dtype.kind not in "iuf" or velocity.shape != (n_f, 2):
            raise ValueError(f"initial_velocity must be an ({n_f}, 2) array at the fluid_mesh's P2 dofs (its nodes, "
                             "then the midpoints of the result's velocity_edges) or a callback (x, y)")
        velocity = velocity.astype(float)
    if not np.all(np.isfinite(velocity)):
        raise ValueError("initial_velocity must be finite")
    u, p = system.from_fluid(velocity, np.zeros(len(system.fluid.nodes)))
    return [u], [temperature], p, None


def _probes(system, probes):
    """(names, points (P, 2), the sampler on the whole mesh, the sampler on the fluid sub-mesh) or None."""
    if not probes:
        return None
    names, points = [], []
    for name, point in probes.items():
        if not isinstance(name, str):
            raise ValueError("probes must map names (str) to (x, y) points")
        names.append(name)
        if np.shape(point) != (2,):
            raise ValueError(f"probes[{name!r}] must be an (x, y) point in m")
        points.append(_points(point, f"probes[{name!r}]")[0])
    points = np.array(points)
    return (names, points, _Sampler(system.mesh, points, system.space.edges, outside="raise"),
            _Sampler(system.fluid, points, system.fluid_space.edges, outside="mark"))


# -- time stepping ----------------------------------------------------------------------------------

def _march(system, t, dt, start, set_time, temperatures, probe, field_interval, tolerance, watch=None):
    levels_u, levels_t, pressure, pressure0 = start
    S = len(t) - 1
    n_p_fluid = len(system.fluid.nodes)
    stored, recent = {}, {}                           # the stored levels; the last two (for a partial result)

    def keep(n, u, p_fluid, temperature):
        velocity, _p, _e = system.to_fluid(u, np.zeros(system.n_p))
        level = (velocity, p_fluid, temperature.copy())
        recent[n] = level
        recent.pop(n - 2, None)
        if n % field_interval == 0 or n >= S - 1:
            stored[n] = level

    series = {name: [] for name in ("storage", "generated", "prescribed", "outward", "convective", "advective",
                                    "residual", "imbalance", "relative", "enthalpy", "defect", "heat_defect",
                                    "free_gross", "heat_defect_warned", "free_gross_warned")}
    tags = {tag: [] for tag in temperatures.tag_dofs}
    probe_u, probe_t, probe_p = [], [], []

    def sample(u, temperature, p_fluid=None):
        if probe is None:
            return
        _names, _points_, whole, fluid = probe
        velocity, _p, _e = system.to_fluid(u, np.zeros(system.n_p))
        probe_u.append(fluid.p2(velocity))
        probe_t.append(whole.p2(temperature))
        if p_fluid is not None:
            probe_p.append(fluid.p1(p_fluid))

    heat = [float(np.sum(system.mass_t @ levels_t[-1]))]
    energy = [system.kinetic_energy(levels_u[-1])]
    keep(0, levels_u[-1], np.full(n_p_fluid, np.nan) if pressure0 is None else pressure0, levels_t[-1])
    sample(levels_u[-1], levels_t[-1])
    histories, solves, rounding_stops = [], [], []
    fixed_u, fixed_t = system.fixed_u, system.fixed_tt
    extremes = _Extremes(system)
    initial_speed = max(float(np.max(np.abs(level))) if len(level) else 0.0 for level in levels_u)
    initial_spread = max(float(np.max(np.abs(level - system.t_ref))) for level in levels_t)
    for n in range(1, S + 1):
        tn = float(t[n])
        set_time(tn)
        if watch is not None and not (n == 1 and len(levels_u) == 1):
            # (in the first step of a run from one level the inputs may change at once: that run starts at the jump)
            watch.step(float(t[n - 1]), tn)
        elif watch is not None:
            watch.levels, watch.change = [watch.data()], None
        c, h_u, h_t, u, temperature = _scheme(levels_u, levels_t, dt)
        system.set_step(c, h_u, h_t)
        held_u = system.prescribed_velocity_vector()
        u[fixed_u] = held_u[fixed_u]
        spread = max([initial_spread] + [abs(v - system.t_ref) for v in system.fixed_t.values()])
        system.velocity_scale = max(initial_speed, float(np.max(np.abs(held_u))) if len(held_u) else 0.0,
                                    _free_fall(system, spread)) or _viscous_velocity(system)
        if len(fixed_t):
            temperature[fixed_t] = [system.fixed_t[d] for d in fixed_t.tolist()]
        try:
            u, pressure, temperature, history, done = _newton(system, u, pressure, temperature, tolerance, n, tn,
                                                              solves[-1] if solves else 1)
            rounding_stops.append(done == STOP_ROUNDING)
        except TransientBuoyantFlowConvergenceError as error:
            # the levels computed so far, as a result: the fields stored as asked and the last two levels
            error.partial = _result(system, t[:n], dt, {**stored, **recent}, series, tags, heat, energy, probe,
                                    probe_u, probe_t, probe_p, histories, solves, levels_u[-1], levels_t[-1],
                                    () if watch is None else watch.found, extremes, rounding_stops)
            raise
        if system.gauge:                                  # zero mean over each enclosed part, as the steady engine
            pressure = system.zero_mean(pressure)
        histories.append(tuple(history))
        solves.append(len(history) - 1)
        storage, (gross_storage, gross_convective), generated, residual, outward, convective, (advective, defect) = \
            system.heat_rates(u, temperature)
        enthalpy = advective - defect                     # int rho_c T u . n over the boundary, outward
        prescribed = float(np.sum(residual[fixed_t])) if len(fixed_t) else 0.0
        free = float(np.sum(residual[system.free_t]))
        free_gross = float(np.sum(np.abs(residual[system.free_t]))) / 2
        imbalance = storage - (generated + prescribed + free - outward - convective - advective)
        # the scale also holds the gross terms (half the sums of |reaction| over the prescribed dofs, of |storage| over
        # all dofs and of |outward convective heat| per dof), as the steady engine's balance: a symmetric case whose
        # net terms vanish (heat in through one convecting wall, out through another) is not measured against their
        # rounding
        gross = (float(np.sum(np.abs(residual[fixed_t]))) / 2 if len(fixed_t) else 0.0, gross_storage,
                 gross_convective)
        largest = max(abs(x) for x in (storage, generated, prescribed, free, outward, convective, advective) + gross)
        # the balance of the heat that crosses the boundary, without the divergence defect and Newton's residual (the
        # imbalance above holds both, so it closes whatever they are): what they amount to
        physical = storage - (generated + prescribed - outward - convective - enthalpy)
        whole_scale = max(largest, abs(enthalpy), np.finfo(float).tiny)
        # for the warnings the scale is at least the heat rows' rounding over HEAT_DEFECT (eps times their terms at
        # the absolute level, summed over the rows): a balance whose largest term is itself at rounding (an
        # isothermal room, every heat rate about 1e-30 W/m) is not measured against its rounding
        warn_scale = max(whole_scale, np.finfo(float).eps * system.heat_absolute / HEAT_DEFECT)
        for name, value in (("storage", storage), ("generated", generated), ("prescribed", prescribed),
                            ("outward", outward), ("convective", convective), ("advective", advective),
                            ("residual", free), ("imbalance", imbalance),
                            ("relative", abs(imbalance) / max(largest, np.finfo(float).tiny)),
                            ("enthalpy", enthalpy), ("defect", defect), ("heat_defect", abs(physical) / whole_scale),
                            ("free_gross", free_gross / whole_scale),
                            ("heat_defect_warned", abs(physical) / warn_scale),
                            ("free_gross_warned", free_gross / warn_scale)):
            series[name].append(value)
        for tag, dofs in temperatures.tag_dofs.items():
            tags[tag].append(float(np.sum(residual[dofs])))
        extremes.record(tn, temperature)
        levels_u, levels_t = (levels_u + [u])[-2:], (levels_t + [temperature])[-2:]
        heat.append(float(np.sum(system.mass_t @ temperature)))
        energy.append(system.kinetic_energy(u))
        _velocity, p_fluid, _edges = system.to_fluid(u, pressure)
        keep(n, u, p_fluid, temperature)
        sample(u, temperature, p_fluid)
    return _result(system, t, dt, stored, series, tags, heat, energy, probe, probe_u, probe_t, probe_p, histories,
                   solves, levels_u[-1], levels_t[-1], () if watch is None else watch.found, extremes, rounding_stops)


def _free_fall(system, spread):
    """sqrt(|g| beta_max dT L), the free-fall velocity of a buoyancy rho beta dT g over the fluid's extent L along g
    (m/s): the inviscid velocity scale of a flow driven by dT = ``spread`` (viscosity only slows it)."""
    g = float(np.linalg.norm(system.g))
    beta = float(np.max(system.beta)) if len(system.beta) else 0.0
    if g == 0 or beta == 0:
        return 0.0
    extent = float(np.ptp(np.asarray(system.fluid.nodes, dtype=float) @ (system.g / g)))
    return float(np.sqrt(g * beta * spread * extent))


def _viscous_velocity(system):
    """max nu / L, the viscous velocity over the fluid's largest extent L (m/s): the velocity scale of a fluid that
    nothing drives (no buoyancy, g = 0 or beta = 0 or no temperature spread, no initial or prescribed velocity), so
    that its momentum and continuity rows, whose terms are zero, are measured against the rounding of that scale
    and not against their own rounding (a coupled solve leaves 1e-34 m/s there)."""
    nodes = np.asarray(system.fluid.nodes, dtype=float)
    extent = float(max(np.ptp(nodes[:, 0]), np.ptp(nodes[:, 1])))
    nu = float(np.max(np.asarray(system.mu_f, dtype=float) / np.asarray(system.rho_f, dtype=float)))
    return nu / extent if extent > 0 else 0.0


#: what the shared resolution warning adds in time: its number is relative to a velocity that has had time to develop
#: (measured in review: water at 300 K, 1e-9 K, steps of 1e-4 of the diffusion time L^2 / alpha, the first
#: velocities 4.3e-2 off against 5.7e-5 stated)
SHORT_STEPS = ("In time that number is relative to a velocity that has had time to develop: over the first very short "
               "steps the velocity is still tiny and its relative error can be far larger (water at 300 K, 1e-9 K, steps "
               "of 1e-4 of the diffusion time: 4.3e-2 against 5.7e-5 stated)")


def in_time(warnings):
    """The shared temperature warnings with the resolution warning's note for a run in time."""
    return [f"{w}. {SHORT_STEPS}" if w.startswith("rounding limits the resolution:") else w for w in warnings]


class _Extremes:
    """The temperature warnings of galerkin.buoyant_flow (non-Boussinesq, turbulence likely, rounding limits the
    resolution) and the Rayleigh estimates at the step where each is largest: a run whose temperatures pass a limit and come back is still
    warned."""

    def __init__(self, system):
        self.system, self.worst = system, {}        # kind -> (value, time, message)
        self.rayleigh = {}
        self.fluid_dofs = np.unique(np.concatenate([part.cells_t.ravel() for part in system.parts]))
        self.beta = float(np.max(system.beta)) if len(system.beta) else 0.0

    def record(self, time, temperature):
        warnings, rayleigh = flow_warnings(self.system, temperature)
        warnings = in_time(warnings)
        for name, ra in rayleigh.items():
            self.rayleigh[name] = max(self.rayleigh.get(name, ra), ra)
        spread = self.beta * float(np.max(np.abs(temperature[self.fluid_dofs] - self.system.t_ref)))
        excess = float(getattr(self.system, "heat_floor_excess", 0.0))
        for message in warnings:
            kind, value = self.kind(message, rayleigh, spread, excess)
            if kind is not None and (kind not in self.worst or value > self.worst[kind][0]):
                self.worst[kind] = (value, time, message)

    @staticmethod
    def kind(message, rayleigh, spread=None, excess=None):
        """(kind, value) of a temperature warning, (None, None) for the others."""
        if message.startswith("non-Boussinesq:"):
            return "non-Boussinesq", spread
        if message.startswith("rounding limits the resolution:"):
            return "rounding", excess
        if message.startswith("turbulence likely:"):
            for name, ra in rayleigh.items():
                if f"fluid region {name!r} " in message:
                    return f"turbulence {name}", ra
        return None, None

    def merge(self, warnings, rayleigh):
        """The last level's warnings with each temperature warning replaced by its largest over the steps."""
        def worst(kind):
            _value, time, message = self.worst[kind]
            return f"{message} (the largest over the steps, at t = {time:.6g} s)"
        out, done = [], set()
        for message in warnings:
            kind = self.kind(message, rayleigh)[0]
            out.append(message if kind is None or kind not in self.worst else worst(kind))
            done.add(kind)
        out[:0] = [worst(kind) for kind in self.worst if kind not in done]
        return out, {name: max(ra, self.rayleigh.get(name, ra)) for name, ra in rayleigh.items()}


def _scheme(levels_u, levels_t, dt):
    """The step coefficient c and histories h (D_t x = c x - h) and the Newton start from the last one or two levels:
    backward Euler from one level, BDF2 from two."""
    if len(levels_u) == 1:
        return 1.0 / dt, levels_u[-1] / dt, levels_t[-1] / dt, levels_u[-1].copy(), levels_t[-1].copy()
    return (1.5 / dt, (2.0 * levels_u[-1] - 0.5 * levels_u[-2]) / dt, (2.0 * levels_t[-1] - 0.5 * levels_t[-2]) / dt,
            2.0 * levels_u[-1] - levels_u[-2], 2.0 * levels_t[-1] - levels_t[-2])


def _newton(system, u, pressure, temperature, tolerance, step, tn, expected=1):
    """One step's Newton iteration: at least one solve, at most NEWTON_STEPS (and up to ROUNDING_EXTRA_STEPS more
    while the floored residual is at the tolerance and the own-scale one still falls clearly); the factorization of
    galerkin.buoyant_flow (splu with COLAMD, one refinement step). ``expected``, the solves the previous step took,
    only decides whether the residual after a solve is evaluated with its Jacobian (when another solve is likely)
    or without it first; the iterates are the same either way."""
    norm, vector, J = system.residual(u, pressure, 0.0, temperature, 1.0, jacobian=True)
    history, own = [norm], [system.own_norm]     # own: the residuals in the rows' own scale (no rounding floor)
    # the velocity and the temperature too; a looser newton_tolerance than the default loosens this alike
    settled = Settled(system, max(SETTLED, SETTLED / TOLERANCE * tolerance))
    met = None                                   # the residual's test, where the state judged last meets it

    def stop():
        """rounding_stop after a solve: the floor accepts a stalled iteration at the rounding of its terms only (the
        floor's test, and the residual within STOP_NOISE eps of its terms), never a falling one."""
        own.append(system.own_norm)
        at_rounding = norm <= tolerance and system.rounding_multiple <= STOP_NOISE
        return rounding_stop(own, tolerance, at_rounding)

    def finished():
        """Whether the state ends the step: its residual's test is met and its velocity and temperature are settled."""
        return met is not None and settled(lu, vector, (u, pressure, temperature, len(history), met))

    def end(u, pressure, temperature):
        if met == STOP_ROUNDING:                  # the largest over the steps, for the resolution warning
            system.stop_rounding_multiple = max(getattr(system, "stop_rounding_multiple", 0.0),
                                                system.rounding_multiple)
        return u, pressure, temperature, history, met

    def more():
        """Whether another solve is taken: up to NEWTON_STEPS, then up to ROUNDING_EXTRA_STEPS more while the floored
        residual is at the tolerance and the own-scale one still falls clearly (no solve left is no rounding stop)."""
        solves = len(history) - 1
        if settled.idle:
            return False
        return solves < NEWTON_STEPS or (solves < NEWTON_STEPS + ROUNDING_EXTRA_STEPS and norm <= tolerance
                                         and own[-1] <= STALL_RATIO * own[-2])
    while more():
        if not (np.isfinite(norm) and np.all(np.isfinite(J.data))):
            break
        try:
            lu = splu(J, permc_spec="COLAMD")
        except RuntimeError:
            break
        update = lu.solve(-vector)
        update += lu.solve(-vector - J @ update)                    # one refinement step
        u, pressure, _m, temperature = system.update(u, pressure, 0.0, temperature, update)
        if len(history) < expected:
            norm, vector, J = system.residual(u, pressure, 0.0, temperature, 1.0, jacobian=True)
            history.append(norm)
            met = stop()
            if finished():
                return end(u, pressure, temperature)
            continue
        norm, vector = system.residual(u, pressure, 0.0, temperature, 1.0)
        history.append(norm)
        met = stop()
        if finished():
            return end(u, pressure, temperature)
        norm, vector, J = system.residual(u, pressure, 0.0, temperature, 1.0, jacobian=True)
    if settled.usable:                           # the best state that met the residual's test (later solves dropped)
        u, pressure, temperature, count, met = settled.best
        norm, vector = system.residual(u, pressure, 0.0, temperature, 1.0)
        del history[count:]
        return end(u, pressure, temperature)
    if settled.best is not None:
        raise TransientBuoyantFlowConvergenceError(
            f"time step {step} (t = {tn:.6g} s): {settled.shortfall} after {len(history) - 1} solve(s); a smaller time "
            "step may help", step, time=tn, history=history)
    raise TransientBuoyantFlowConvergenceError(
        f"time step {step} (t = {tn:.6g} s): Newton did not reach the normalized residual {tolerance:g} in "
        f"{len(history) - 1} solve(s) (residuals {', '.join(f'{r:.3e}' for r in history)}); "
        + (f"the floored residual is at the tolerance but the residual in the rows' own scale ({own[-1]:.3e}) was "
           "still falling, so the step is not at the rounding of its terms; a smaller time step may help"
           if len(history) - 1 > NEWTON_STEPS else
           "the residual is at the rounding level of its terms (eps |A| |x|), which no iteration lowers"
           if getattr(system, "at_rounding", False) else "a smaller time step may help"),
        step, time=tn, history=history)


def _result(system, t, dt, stored, series, tags, heat, energy, probe, probe_u, probe_t, probe_p, histories, solves,
            u_last, t_last, jumps=(), extremes=None, stops=()):
    steps = np.array(sorted(stored), dtype=int)
    whole = system.P @ u_last
    warnings, rayleigh = flow_warnings(system, t_last, np.stack([whole[:system.n_t], whole[system.n_t:]], axis=1))
    warnings = in_time(warnings)
    if extremes is not None:
        warnings, rayleigh = extremes.merge(warnings, rayleigh)
    if getattr(system, "initial_note", None):
        warnings.append(system.initial_note)
    if jumps:
        at = ", ".join(f"t = {where:.6g} s (step to {reached:.6g} s, inputs change by {size:.3g})"
                       for reached, where, size in jumps[:3]) + (f" and {len(jumps) - 3} more" if len(jumps) > 3 else "")
        warnings.append(
            f"time-dependent inputs jump: {at}. BDF2 across a discontinuity of the prescribed values or loads is first "
            "order in time from there on (the error halves, not quarters, with dt). " + JUMP_ADVICE)
    worst = int(np.argmax(series["heat_defect_warned"])) if series["heat_defect_warned"] else 0
    if series["heat_defect_warned"] and series["heat_defect_warned"][worst] > HEAT_DEFECT:
        warnings.append(
            f"heat balance: at time step {worst + 1} (t = {float(t[worst + 1]):.6g} s) the heat crossing the boundary "
            f"and stored misses {series['heat_defect'][worst]:.3g} of the largest heat term (above {HEAT_DEFECT:g}): "
            f"the divergence defect -int rho_c T div u is {series['defect'][worst]:.3e} W/m and the free temperature "
            f"rows' residual {series['residual'][worst]:.3e} W/m. relative_energy_balance holds both and closes "
            "anyway; " + DEFECT_ADVICE)
    worst = int(np.argmax(series["free_gross_warned"])) if series["free_gross_warned"] else 0
    if series["free_gross_warned"] and series["free_gross_warned"][worst] > HEAT_DEFECT:
        warnings.append(
            f"Newton's residual: at time step {worst + 1} (t = {float(t[worst + 1]):.6g} s) the free temperature rows "
            f"leave {series['free_gross'][worst]:.3g} of the largest heat term (half the sum of |residual|, above "
            f"{HEAT_DEFECT:g}): the step stopped far from its solution (newton_tolerance "
            f"{system.tolerance:g}); relative_energy_balance holds the residual and closes anyway")
    _v, _p, velocity_edges = system.to_fluid(u_last, np.zeros(system.n_p))
    parts = tuple(MappingProxyType({"regions": part.region_names, "nodes": readonly_copy(part.nodes),
                                    "enclosed": bool(part.gauge)}) for part in system.parts)
    ro = readonly_copy

    def array(name):
        return ro(np.array(series[name], dtype=float))

    if probe is None:
        points, velocity_p, temperature_p, pressure_p = {}, {}, {}, {}
    else:
        names, xy = probe[0], probe[1]
        U, T_, P = np.array(probe_u), np.array(probe_t), np.array(probe_p).reshape(len(probe_p), len(names))
        points = {name: ro(xy[i]) for i, name in enumerate(names)}
        velocity_p = {name: ro(U[:, i]) for i, name in enumerate(names)}
        temperature_p = {name: ro(T_[:, i]) for i, name in enumerate(names)}
        pressure_p = {name: ro(P[:, i]) for i, name in enumerate(names)}
    return TransientBuoyantFlowResult(
        mesh=system.mesh, fluid_mesh=system.fluid, fluid_nodes=ro(system.fluid_nodes),
        velocity_edges=ro(velocity_edges), edges=ro(system.space.edges), fluid_parts=parts, time=ro(t), time_step=float(dt),
        field_steps=ro(steps), velocity=ro(np.array([stored[n][0] for n in steps])),
        pressure=ro(np.array([stored[n][1] for n in steps])), temperature=ro(np.array([stored[n][2] for n in steps])),
        stored_heat_per_depth=ro(np.array(heat)), kinetic_energy_per_depth=ro(np.array(energy)),
        heat_storage_rate_per_depth=array("storage"), generated_heat_rate_per_depth=array("generated"),
        prescribed_heat_rate_per_depth=array("prescribed"),
        reaction_heat_rate_per_depth=MappingProxyType({tag: ro(np.array(v)) for tag, v in tags.items()}),
        outward_prescribed_heat_rate_per_depth=array("outward"),
        outward_convective_heat_rate_per_depth=array("convective"), advective_heat_rate_per_depth=array("advective"),
        residual_heat_rate_per_depth=array("residual"), heat_rate_imbalance_per_depth=array("imbalance"),
        relative_energy_balance=array("relative"), enthalpy_outflow_per_depth=array("enthalpy"),
        divergence_heat_defect_per_depth=array("defect"), relative_heat_defect=array("heat_defect"),
        probe_points=MappingProxyType(points),
        probe_velocity=MappingProxyType(velocity_p), probe_temperature=MappingProxyType(temperature_p),
        probe_pressure=MappingProxyType(pressure_p), newton_residuals=tuple(histories),
        newton_solves=ro(np.array(solves, dtype=int)), stopped_at_rounding=ro(np.array(stops, dtype=bool)),
        stabilization=system.stabilization,
        rayleigh_number=MappingProxyType(rayleigh), warnings=tuple(warnings))
