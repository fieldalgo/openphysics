# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D transient conjugate heat transfer: heat through solid and fluid regions in time, with a given flow.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho_c (dT/dt + u . grad T) - div(k grad T) = Q(x, t),

for the temperature T (K) on every region at once, as ``galerkin.conjugate_heat`` does in steady state. The
coupling is one way: the velocity u (m/s) is given and the temperature does not act on it. k (W/(m K)) and
rho_c (J/(m^3 K), > 0 in every region: a solid stores heat in time) are constants per region.

- The velocity is a steady flow result (``galerkin.stokes`` / ``galerkin.navier_stokes``, on the mesh or a sub-mesh
  of it, frozen), a (N + E, 2) P2 array, a constant 2-vector, a callable (x, y) -> (..., 2) (frozen), or a callable
  (x, y, t) -> (..., 2) evaluated at every stage time, or a TransientNavierStokesResult interpolated linearly in time
  (its stored times are breakpoints).
- Loads may depend on time: a prescribed temperature value, an inward heat flux, a convection coefficient or its
  ambient temperature may each be a callable of t; the heat source density may be a callback of the (Q, 2)
  positions or of (positions, t).
  Every candidate step is checked by the time-data probe (``galerkin._time_data``): a step whose stage times do not
  resolve a callable of time is cut (adaptive) or warned of at the end of the run (fixed). ``time_step_limit`` bounds
  the steps (by default ``MAX_STEP_SHARE`` of each output interval, adaptive), and no step crosses a time of
  ``breakpoint_times``.
- Time integration: TR-BDF2 (gamma = 2 - sqrt 2, L-stable, second order) with fixed steps (one per output interval)
  or error-controlled ones that land on every output time; or backward Euler with fixed steps
  (``time_integration="backward_euler"``, first order, the scheme of ``galerkin.transient_heat``).
- SUPG (the default): the streamline weight tau (rho_c u_K . grad phi) of the steady engine, with the time
  derivative in its residual (a consistent SUPG mass). Each TR-BDF2 stage holds its own tau and weighting velocity,
  at the time its formula is centred on (the trapezoid at t + gamma h / 2, the BDF2 stage at t + h), so a velocity
  that varies in time keeps order 2; the step balance closes to round-off for any weight.
- Each stage is linear (constant k and rho_c). Where the system matrix does not change between stages (a frozen
  flow, constant convection coefficients and one step size) its factorization is kept and reused.

Every result reports the step balance (stored = in - out per step, to round-off), the largest excursion of T
outside the data's range, and the number of factorizations. ``ExcursionWarning`` and ``HeatCapacityRangeWarning``
flag likely mistakes. See docs/packages/galerkin/transient_conjugate_heat.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
import inspect
from types import MappingProxyType
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.triangles import triangle_geometry
from .mesh import Mesh
from .navier_stokes import NavierStokesResult
from .stokes import StokesResult
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from . import _electrostatics_p2 as _p2
from ._conjugate_heat_common import (EDGE_POINTS as _EDGE_POINTS, EDGE_WEIGHTS as _EDGE_WEIGHTS,
                                     exterior_mask as _exterior_mask, local_edges as _local_edges,
                                     per_triangle as _per_triangle,
                                     prescribed_temperatures_with_walls as _prescribed_with_walls,
                                     source_values as _source, tag_edges as _tag_edges, supg_tau as _tau,
                                     velocity_values as _velocity, from_flow_result as _from_flow_result,
                                     local_points as _local_points,
                                     advected_regions as _advected_regions,
                                     advected_regions_message as _advected_regions_message,
                                     on_a_submesh as _on_a_submesh,
                                     refuse_overlapping_loads as _refuse_overlapping_loads)
from .conjugate_heat import AdvectedRegionsWarning
from . import _time_data
from ._time_data import LoadResolutionWarning

__all__ = ["ExcursionWarning", "HeatCapacityRangeWarning", "LoadResolutionWarning", "MAX_STEP_SHARE",
           "TransientConjugateHeatResult", "solve_transient_conjugate_heat"]

GAMMA = 2.0 - np.sqrt(2.0)
_W0 = 0.5 - 1.0 / (6.0 * GAMMA)
_WG = 1.0 / (6.0 * GAMMA * (1.0 - GAMMA))
_W1 = (1.0 / 3.0 - GAMMA / 2.0) / (1.0 - GAMMA)
_A1 = 1.0 / (GAMMA * (2.0 - GAMMA))
_A0 = (1.0 - GAMMA) ** 2 / (GAMMA * (2.0 - GAMMA))
# the scheme's own quadrature of a time-dependent datum over a step, which the time-data probe compares with its
# samples: TR-BDF2's stage times 0, gamma, 1 (shares of the step) with the weights its step balance gives the data
# there (they sum to 1); backward Euler's end of the step with weight 1
_TR_SHARES = np.array([0.0, GAMMA, 1.0])
_TR_WEIGHTS = np.array([_A1 * GAMMA / 2, _A1 * GAMMA / 2, GAMMA / 2])
_BE_SHARES = np.array([1.0])
_BE_WEIGHTS = np.array([1.0])
#: the default bound of an adaptive step, as a share of the output interval it lies in: near equilibrium the error
#: estimate is 0 and the steps grew past a load pulse between two stages
MAX_STEP_SHARE = 1.0 / 8.0
#: where a step's data are evaluated at a breakpoint: this share of the step inside it (the one-sided limit)
_ONE_SIDED = 1e-9
#: an excursion above this share of the data's range warns (amendment 1)
EXCURSION_LIMIT = 1e-2
#: rho_c outside this range (J/(m^3 K)) warns: gases near 1 atm ~1.2e3, water 4.2e6, metals 2e6 to 4e6
HEAT_CAPACITY_RANGE = (1e2, 1e7)


#: the run totals (J/m), in the order of the step rows: each is the sum of its rate times the step sizes
_TOTALS = ("stored_heat_per_depth", "generated_heat_per_depth", "reaction_heat_per_depth",
           "outward_prescribed_heat_per_depth", "outward_convective_heat_per_depth", "advective_heat_per_depth",
           "balance_closure_heat_per_depth", "exterior_enthalpy_outflow_heat_per_depth")


class ExcursionWarning(UserWarning):
    """The temperature leaves the data's range by more than ``EXCURSION_LIMIT`` of it (an overshoot of a coarse mesh
    or of P2 at a sharp front)."""


class HeatCapacityRangeWarning(UserWarning):
    """A region's volumetric heat capacity lies outside ``HEAT_CAPACITY_RANGE`` (a unit mistake is likely)."""


@dataclass(frozen=True, kw_only=True)
class TransientConjugateHeatResult(ResultSurface):
    """A transient conjugate heat history, per metre of depth. Arrays are read-only.

    time (Nt,) s, the output times; temperature (Nt, n) K at the temperature dofs (the nodes, then with
    element_order 2 the midpoints of ``edges``). Per accepted step (S,): step_size (s), and the step-averaged heat
    rates summed over the mesh, W/m: heat_storage_rate (d/dt int rho_c T), generated_heat_rate (int Q),
    reaction_heat_rate (injected by the prescribed temperatures), outward_prescribed_heat_rate (-int q_in),
    outward_convective_heat_rate (int h (T - T_amb)) and advective_heat_rate (int rho_c u . grad T, the operator's
    own advection term). Each step closes: storage = generated + reaction - prescribed - convective -
    advective, up to ``balance_closure_per_depth`` (W/m, the solve's own residual).
    exterior_enthalpy_outflow_rate_per_depth (S,) W/m: the net enthalpy int rho_c T u . n leaving through the exterior
    edges, step-averaged as the other rates; it is the heat that leaves with the flow, and differs from
    advective_heat_rate by int rho_c T div u and the jumps of rho_c u . n between regions (galerkin.conjugate_heat's
    exterior_enthalpy_outflow_per_depth, the same terms). reaction_heat_rate_at_output (Nt, n) W/m: the heat each
    prescribed dof puts in, averaged over the step that ends at each output time (zero at time[0] and at free dofs).
    step_start_temperature_at_output (Nt, n) K and step_size_at_output (Nt,) s: the start state and the size of that
    step (the initial field and 0 at time[0]); the heat a part of the mesh stores in it, its mass times (temperature -
    start) / size, is the storage in those reactions.
    balance_gross_scale_per_depth (S,) W/m: the larger of the step's gross enthalpy throughput (int rho_c |T u . n| over
    the exterior, step-averaged) and its stored heat at absolute temperature over the step (sum of the mass times |T|
    / h): the scale of the rounding of the step's net balance terms. temperature_excursion (K): the
    largest amount by which T at the output times leaves [T_min, T_max] of the initial field, the prescribed
    temperatures and the ambients over the run (widened by the most the source can heat or cool);
    excursion_above_data and excursion_below_data (K) its two sides. temperature_extremes_by_region: {region name:
    (largest K, its time s, smallest K, its time s)} over the end state of every accepted step and the outputs, at the
    temperature dofs of the region's cells (a dof shared by two regions counts to both). step_error_estimate (S,) K:
    the largest over the free dofs of each accepted TR-BDF2 step's embedded error estimate, fixed steps too (None for
    backward Euler). ExcursionWarning judges the side above unless a flux
    can heat (inward, or varying in time) and the side below unless a flux can cool. initial_prescribed_mismatch (K): the largest difference between the initial field given and
    the prescribed values at time[0] (the prescribed dofs take the latter; the free ones are kept as given). The run
    totals (J/m) are each rate summed with the step sizes: stored_heat_per_depth, generated_heat_per_depth,
    reaction_heat_per_depth, outward_prescribed_heat_per_depth, outward_convective_heat_per_depth,
    advective_heat_per_depth, balance_closure_heat_per_depth and exterior_enthalpy_outflow_heat_per_depth. accepted_steps, rejected_steps (adaptive steps;
    they include the probe_cut_steps, the steps the time-data probe cut); time_step_limit (K,) s, the bound of the
    steps in each output interval (a fixed run without time_step_limit: the interval); factorization_count: the
    sparse LU factorizations made. peclet_number (M,): each triangle's cell Peclet number rho_c |u| h / (2 k), as
    galerkin.conjugate_heat defines it, the largest over the output times.
    """

    time: np.ndarray
    temperature: np.ndarray
    edges: np.ndarray | None
    element_order: int
    stabilization: str
    time_integration: str
    step_size: np.ndarray
    heat_storage_rate_per_depth: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    reaction_heat_rate_per_depth: np.ndarray
    outward_prescribed_heat_rate_per_depth: np.ndarray
    outward_convective_heat_rate_per_depth: np.ndarray
    advective_heat_rate_per_depth: np.ndarray
    balance_closure_per_depth: np.ndarray
    exterior_enthalpy_outflow_rate_per_depth: np.ndarray
    balance_gross_scale_per_depth: np.ndarray
    reaction_heat_rate_at_output: np.ndarray
    step_start_temperature_at_output: np.ndarray
    step_size_at_output: np.ndarray
    temperature_excursion: float
    excursion_above_data: float
    excursion_below_data: float
    temperature_extremes_by_region: Mapping
    step_error_estimate: np.ndarray | None
    initial_prescribed_mismatch: float
    stored_heat_per_depth: float
    generated_heat_per_depth: float
    reaction_heat_per_depth: float
    outward_prescribed_heat_per_depth: float
    outward_convective_heat_per_depth: float
    advective_heat_per_depth: float
    balance_closure_heat_per_depth: float
    exterior_enthalpy_outflow_heat_per_depth: float
    accepted_steps: int
    rejected_steps: int
    probe_cut_steps: int
    time_step_limit: np.ndarray
    factorization_count: int
    peclet_number: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({
        "time": "s", "temperature": "K", "step_size": "s", "time_step_limit": "s", "temperature_excursion": "K", "excursion_above_data": "K", "excursion_below_data": "K",
        "temperature_extremes_by_region": "(K, s, K, s)", "step_error_estimate": "K",
        "initial_prescribed_mismatch": "K", "peclet_number": "1", **{name: "J/m" for name in _TOTALS},
        **{name: "W/m" for name in (
            "heat_storage_rate_per_depth", "generated_heat_rate_per_depth", "reaction_heat_rate_per_depth",
            "outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
            "advective_heat_rate_per_depth", "balance_closure_per_depth",
            "exterior_enthalpy_outflow_rate_per_depth", "balance_gross_scale_per_depth",
            "reaction_heat_rate_at_output")},
        "step_start_temperature_at_output": "K", "step_size_at_output": "s"})


def _takes_time(f, frozen, label, forms):
    """Whether the callback ``f`` takes the time, given ``frozen`` positional arguments in its frozen form.

    Only a signature that fixes the place of the time is taken: exactly ``frozen`` required positional parameters
    (the frozen form), with nothing more; or those and one more required positional parameter, the time (defaulted
    parameters after a required time are constants, as in ``lambda t, p=p: ...``); or ``frozen`` required ones and a
    single defaulted positional named t or time right after them. Anything else (a *args, a required keyword-only
    parameter, or, when the time is not required, a keyword-only, **kwargs or defaulted parameter other than that t
    or time) is refused with ValueError naming ``forms``. A callable without an inspectable signature (some builtins)
    is taken in its frozen form, or as f(t) for a load that is a callable of t alone."""
    try:
        params = list(inspect.signature(f).parameters.values())
    except (TypeError, ValueError):
        return frozen == 0
    positional = [p for p in params if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)]
    required = sum(1 for p in positional if p.default is p.empty)
    open_ended = any(p.kind is p.VAR_POSITIONAL or (p.kind is p.KEYWORD_ONLY and p.default is p.empty)
                     for p in params)
    if not open_ended:
        if required == frozen + 1:
            return True
        rest = params[required:]
        if required == frozen and not rest:
            return False
        if required == frozen and len(rest) == 1 and rest[0].kind is not rest[0].KEYWORD_ONLY and \
                rest[0].name in ("t", "time"):
            return True
    raise ValueError(f"{label} must be {forms}, with the time t in s positional (required, or a default named t or "
                     f"time right after the other parameters); a signature {inspect.signature(f)} leaves the number "
                     "of arguments or the place of the time open")


def _of_time(value, label):
    """A scalar or a callable of t, as a function of t returning a finite float."""
    if callable(value):
        if not _takes_time(value, 0, label, "f(t)"):
            raise ValueError(f"{label}: a callable takes the time t (s) alone")

        def at(t):
            return finite_scalar(value(float(t)), label)
        at.raw = value
        return at, True
    v = finite_scalar(value, label)
    return (lambda t: v), False


def _scalar_datum(at, t):
    """A load of time as the probe reads it, a (1,) array at ``t``: the user's value as given, so that one that is not
    finite reaches the probe (which names the datum and the time); anything that is not a real number is read through
    the engine's own check (and refused there)."""
    raw = getattr(at, "raw", None)
    if raw is not None:
        value = raw(float(t))
        if np.ndim(value) == 0 and isinstance(value, (int, float, np.integer, np.floating)) and \
                not isinstance(value, (bool, np.bool_)):
            return np.array([float(value)])
    return np.array([at(t)])


def _level(v, start):
    """A level datum relative to its value at the run's start: the probe judges a level by its range, which a shift
    does not change, and a constant then reads exactly 0 (not a rounding of its absolute value, judged against a range
    of 0)."""
    v0 = v(start)
    return lambda t: v(t) - v0


class _System:
    """The assembled pieces of one mesh, order and material set; the time-dependent ones on request."""

    def __init__(self, mesh, k_value, rho_c_value, velocity, prescribed, heat_source, flux, convection, order,
                 stabilization, start=0.0):
        self.start = float(start)          # the run's first time: the loads' checks are made there
        p, t, area_, _boundary, components, labels = triangle_geometry(mesh)
        self.area = np.asarray(area_, dtype=float)
        self.p, self.t, self.order, self.supg = p, t, order, stabilization == "supg"
        space = _p2.space(mesh)
        self.space = space
        self.k = _per_triangle(mesh, k_value, "thermal_conductivity", positive=True)
        self.rho_c = _per_triangle(mesh, rho_c_value, "volumetric_heat_capacity", positive=True)
        if np.any(self.rho_c <= 0):
            raise ValueError("volumetric_heat_capacity must be > 0 in every region of a transient solve (a solid "
                             "stores heat in time; the steady engine's 0 for solids does not apply)")
        low, high = HEAT_CAPACITY_RANGE
        off = sorted({float(v) for v in self.rho_c if not low <= v <= high})
        if off:
            warnings.warn(f"volumetric_heat_capacity {off} J/(m^3 K) lies outside [{low:g}, {high:g}]: check the "
                          "unit (gases near 1 atm are about 1.2e3, water 4.2e6, metals 2e6 to 4e6 J/(m^3 K))",
                          HeatCapacityRangeWarning, stacklevel=4)
        grad, area, bary, weights, points = _p2.affine_geometry(mesh)
        self.grad, self.points = grad, points
        w = area[:, None] * weights[None, :]
        self.w = w
        p2_values = _p2.basis(bary)
        p2_grads = _p2.basis_gradients(grad, bary)
        self.p2_values = p2_values
        if order == 1:
            cells, n_dof, phi = t, len(p), bary
            dphi = np.broadcast_to(grad[:, None], (len(t), len(bary), 3, 2))
            lap = np.zeros((len(t), 3))
        else:
            cells, n_dof, phi, dphi = space.cells, space.size, p2_values, p2_grads
            gg = np.einsum("tad,tbd->tab", grad, grad)
            lap = np.concatenate([4 * np.einsum("taa->ta", gg),
                                  np.stack([8 * gg[:, i, j] for i, j in _p2.LOCAL_EDGES], axis=1)], axis=1)
        self.cells, self.n_dof, self.phi, self.dphi, self.lap = cells, n_dof, phi, dphi, lap
        self.nb = cells.shape[1]
        self.K = self.matrix(np.einsum("t,tq,tqid,tqjd->tij", self.k, w, dphi, dphi))
        self.M = self.matrix(np.einsum("t,tq,qi,qj->tij", self.rho_c, w, phi, phi))
        # velocity: one source, or one per region ({region name: source}, the rest at rest); each source frozen, a
        # callable of (x, y, t), or a transient flow result interpolated linearly in time
        self.mesh, self.p, self.t, self.space = mesh, p, t, space
        self._sources = self._read_velocity(velocity)
        self.velocity_of_time = any(kind != "frozen" for _mask, kind, _data in self._sources)
        self.u_fixed = None if self.velocity_of_time else self._combine(self.start)
        self._u_cache = {}
        # one velocity that moves every region with rho_c > 0 carries a solid with the flow: judged on the velocity at
        # time[0] here, and for a velocity that varies in time at the stage times of every accepted step (check_moved)
        self.judge_moved = not isinstance(velocity, Mapping) and not _on_a_submesh(velocity, len(t))
        self.moved_warned = False
        if self.judge_moved:
            self.check_moved([self.start], stacklevel=3)
        self._local_points = _local_points(p, t)
        # boundary pieces
        exterior_local = _exterior_mask(t)
        tri_index, local_index = np.nonzero(exterior_local)
        ab = _local_edges(t)[tri_index, local_index]
        self.exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in self.exterior_oriented.tolist()}
        self.tag_edges = lambda tag, name: _tag_edges(mesh, self.exterior_oriented, exterior_key, tag, name)
        s = _EDGE_POINTS
        self.edge_shape = (np.stack([1 - s, s], axis=1) if order == 1 else
                           np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1))
        self.fluxes = self._read_fluxes(flux)
        # an inward flux can heat, an outward one cool; one that varies in time either way. A flux that can heat lets
        # the solution rise above the data by an amount no local bound gives, so that side is not judged; the other
        # side still is (an explicit zero does not count)
        given = [(timed, q_of(self.start)) for (_d, _s, q_of), timed in zip(self.fluxes, self.flux_of_time)]
        self.flux_heats = any(timed or q > 0.0 for timed, q in given)
        self.flux_cools = any(timed or q < 0.0 for timed, q in given)
        self._convection = self._read_convection(convection)
        self.wall_dofs = self._walls()
        self._prescribed = self._read_prescribed(prescribed)
        _refuse_overlapping_loads(self.tag_edges, prescribed, flux, convection)
        self._source = heat_source
        self.source_of_time = callable(heat_source) and _takes_time(heat_source, 1, "heat_source_density",
                                                                    "f(points) or f(points, t)")
        # a flux that heats lets the solution leave the data's range by an amount no local bound gives, so the
        # excursion only reports then (an explicit zero does not count); a source widens the range by the most it can
        # heat or cool (source_extremes)
        self._source_extremes = None
        self.static = (not self.velocity_of_time and not any(c[3] for c in self._convection))
        # a connected part with neither a prescribed temperature nor a positive convection is insulated. It is well
        # posed in time (rho_c > 0 makes every step's matrix nonsingular), as in galerkin.transient_heat; its
        # temperature is stepped relative to its initial value at one dof, so that the rounding of k grad T at
        # absolute temperatures does not accumulate into its stored heat (the operators but the mass and the
        # convection take a constant to zero, and it has neither)
        fixed0 = self.fixed_values(self.start)
        dof_labels = labels if order == 1 else _p2.labels(space, labels)
        supported = np.zeros(components, dtype=bool)
        for dof in fixed0:
            supported[dof_labels[dof]] = True
        for _rows, dofs, h_of, timed, _amb in self._convection:
            if h_of(self.start) > 0 or timed:                     # a constant h = 0 adds no matrix (and no ambient)
                supported[np.unique(dof_labels[dofs.ravel()])] = True
        self.dof_labels, self.insulated = dof_labels, ~supported
        self.fixed = np.array(sorted(fixed0), dtype=int)
        self.free = np.setdiff1d(np.arange(n_dof), self.fixed)

    # -- assembly helpers
    def matrix(self, local):
        rows = np.repeat(self.cells, self.nb, axis=1).ravel()
        cols = np.tile(self.cells, (1, self.nb)).ravel()
        return sp.csr_matrix((local.ravel(), (rows, cols)), (self.n_dof, self.n_dof))

    def vector(self, local):
        return np.bincount(self.cells.ravel(), weights=local.ravel(), minlength=self.n_dof)

    def edge_dofs(self, rows):
        if self.order == 1:
            return rows[:, :2]
        return np.concatenate([rows[:, :2], np.array([[self.space.edge_dof[(min(a, b), max(a, b))]]
                                                      for a, b in rows[:, :2].tolist()], dtype=int).reshape(-1, 1)],
                              axis=1)

    def lengths(self, rows):
        return np.linalg.norm(self.p[rows[:, 1]] - self.p[rows[:, 0]], axis=1)

    # -- inputs
    def check_moved(self, times, stacklevel=2):
        """Warn once (AdvectedRegionsWarning) when the velocity at one of ``times`` moves every region with
        rho_c > 0 and there is more than one: a velocity ramped from rest is at rest at time[0]."""
        if not self.judge_moved or self.moved_warned:
            return
        for time in times:
            u = self.u_fixed if not self.velocity_of_time else self.u_local(time)
            moved = _advected_regions(self.mesh, u if u is not None else self._combine(time), self.rho_c > 0)
            if len(moved) > 1:
                self.moved_warned = True
                warnings.warn(_advected_regions_message(moved), AdvectedRegionsWarning, stacklevel=stacklevel + 1)
                return
            if not self.velocity_of_time:
                return

    def _read_fluxes(self, flux):
        out = []
        self.flux_of_time = []
        self.flux_rows = []
        if flux is None:
            return out
        if not isinstance(flux, Mapping):
            raise ValueError("inward_heat_flux must map boundary edge tags to W/m^2")
        for tag, value in flux.items():
            if is_live(value):
                raise TypeError("inward_heat_flux: galerkin.transient_conjugate_heat takes NumPy values only")
            q_of, timed = _of_time(value, f"inward_heat_flux[{tag!r}]")
            self.flux_of_time.append(timed)
            rows = self.tag_edges(tag, "inward_heat_flux")
            self.flux_rows.append((tag, rows))
            shape = self.lengths(rows)[:, None] * (_EDGE_WEIGHTS @ self.edge_shape)[None, :]
            out.append((self.edge_dofs(rows), shape, q_of))
        return out

    def _read_convection(self, convection):
        out = []
        self.convection_of_time = []
        self.convection_tags = []
        if convection is None:
            return out
        if not isinstance(convection, Mapping):
            raise ValueError("convection must map boundary edge tags to (h, ambient_temperature) pairs")
        for tag, pair in convection.items():
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError(f"convection[{tag!r}] must be an (h, ambient_temperature) pair")
            h_of, h_timed = _of_time(pair[0], f"convection[{tag!r}] heat_transfer_coefficient")
            amb_of, amb_timed = _of_time(pair[1], f"convection[{tag!r}] ambient_temperature")
            self.convection_of_time.append(h_timed or amb_timed)
            self.convection_tags.append((tag, amb_timed))
            if h_of(self.start) < 0:
                raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be >= 0")
            rows = self.tag_edges(tag, "convection")
            out.append((rows, self.edge_dofs(rows), h_of, h_timed, amb_of))
        return out

    def _read_prescribed(self, prescribed):
        if not isinstance(prescribed, Mapping):
            raise ValueError("prescribed_temperature must map boundary tags or dof indices to temperatures in K")
        read = {key: _of_time(value, "prescribed_temperature value") for key, value in prescribed.items()}
        self.prescribed_of_time = any(timed for _f, timed in read.values())
        self.prescribed_timed = [key for key, (_f, timed) in read.items() if timed]
        return {key: f for key, (f, _timed) in read.items()}

    def fixed_values(self, time):
        """{dof: K} of the prescribed temperatures at ``time``. A dof shared by two tags of different values takes the
        value of the one that is a wall (the velocity zero at all its dofs, at the run's start) when the other is not,
        as at an inlet beside a held wall (the steady engines' shared corner rule); other disagreements are refused."""
        values = {key: f(time) for key, f in self._prescribed.items()}
        return _prescribed_with_walls(self.mesh, values, self.order, self.space, self.n_dof,
                                      self.exterior_oriented[:, :2], self.tag_edges, self.wall_dofs)[0]

    def _walls(self):
        """The temperature dofs where the velocity at the run's start is zero (to 1e-12 of its largest value)."""
        u = self.u_fixed if self.u_fixed is not None else self._combine(self.start)
        speed = np.linalg.norm(u, axis=2)                                    # (T, 6) at the P2 points
        if self.order == 1:
            cells, speed = self.t, speed[:, :3]
        else:
            cells = self.space.cells
        at = np.zeros(self.n_dof)
        np.maximum.at(at, cells.ravel(), speed.ravel())
        top = float(at.max()) if at.size else 0.0
        return set(np.flatnonzero(at <= 1e-12 * top).tolist())

    def time_probe(self, temperature_tolerance, fixed=False):
        """The time-data probe of the run (``_time_data``): every load given as a callable of time, reduced to its
        values at its own points. Rate data: the source (at the quadrature points, grouped per mesh region), each
        flux, each convection coefficient and a velocity callable (at the P2 points of the triangles it moves,
        grouped per region); level data: each convection ambient and the prescribed temperatures (one group per
        key). Numbers, arrays, frozen velocities and flow results are not probed: a transient flow result's stored
        times are breakpoints instead.

        A source's tolerance is the heat per volume that changes the temperature of the region of least rho_c by
        ``temperature_tolerance`` over a step, rho_c atol; a flux's that heat over the smallest lumped share of an
        edge's triangle, rho_c A / (1.5 L) atol (A the triangle's area, L the edge's length); the other data have
        none."""
        data, groups, tolerance = {}, {}, {}
        regions = None if getattr(self.mesh, "regions", None) is None else np.asarray(self.mesh.regions, dtype=int)
        start = self.start
        if self.source_of_time:
            name = "heat_source_density"
            data[name] = (_time_data.RATE, self._raw_source)
            tolerance[name] = float(np.min(self.rho_c)) * temperature_tolerance
            if regions is not None:
                groups[name] = regions[:, None]
        for (dofs, shape, q_of), timed, (tag, rows) in zip(self.fluxes, self.flux_of_time, self.flux_rows):
            if timed:
                name = f"inward_heat_flux[{tag!r}]"
                data[name] = (_time_data.RATE, lambda t, q=q_of: _scalar_datum(q, t))
                share = self.rho_c[rows[:, 2]] * self.area[rows[:, 2]] / (1.5 * self.lengths(rows))
                tolerance[name] = float(np.min(share)) * temperature_tolerance
        for (rows, dofs, h_of, h_timed, amb_of), (tag, amb_timed) in zip(self._convection, self.convection_tags):
            if h_timed:
                data[f"convection[{tag!r}] heat_transfer_coefficient"] = (
                    _time_data.RATE, lambda t, h=h_of: _scalar_datum(h, t))
            if amb_timed:
                data[f"convection[{tag!r}] ambient_temperature"] = (
                    _time_data.LEVEL, _level(lambda t, a=amb_of: _scalar_datum(a, t), start))
        if self.prescribed_timed:
            keys = self.prescribed_timed
            name = "prescribed_temperature" if len(keys) > 1 else f"prescribed_temperature[{keys[0]!r}]"
            data[name] = (_time_data.LEVEL, _level(lambda t: np.concatenate(
                [_scalar_datum(self._prescribed[k], t) for k in keys]), start))
            groups[name] = np.arange(len(keys))
        for i, (mask, kind, value) in enumerate(self._sources):
            if kind != "callable":
                continue
            label = self._source_labels[i]
            data[label] = (_time_data.RATE, lambda t, v=value, m=mask: self._raw_velocity(v, t, m))
            if regions is not None:
                groups[label] = (regions if mask is None else regions[mask])[:, None, None]
        return _time_data.DataProbe(data, groups=groups, tolerance=tolerance, fixed=fixed)

    def _raw_source(self, t):
        """The source callback's values (T, Q) at ``t`` as given (a value that is not finite reaches the probe)."""
        shape = self.points.shape[:2]
        raw = self._source(readonly_copy(self.points.reshape(-1, 2)), float(t))
        array = None if is_live(raw) else np.asarray(raw)
        if array is not None and array.dtype.kind in "iuf" and array.shape == (shape[0] * shape[1],):
            return array.astype(float).reshape(shape)
        return np.asarray(_source(self.mesh, lambda x: self._source(x, float(t)), self.points), float)

    def _raw_velocity(self, f, t, mask):
        """A velocity callable's values (T, 6, 2) at ``t`` as given, on the triangles of ``mask`` (all with None)."""
        points = self._local_points
        raw = f(readonly_copy(points[..., 0]), readonly_copy(points[..., 1]), float(t))
        array = None if is_live(raw) else np.asarray(raw)
        if array is not None and array.dtype.kind in "iuf":
            try:
                values = np.broadcast_to(array.astype(float), points.shape)
            except ValueError:
                values = None
            if values is not None:
                return values if mask is None else values[mask]
        values = self._source_at("callable", f, t)
        return values if mask is None else values[mask]

    def source_extremes(self, time):
        """(largest Q / rho_c, largest -Q / rho_c), each at least 0, K/s over the quadrature points at ``time``: the
        fastest the source can heat or cool any point (the bound of the heat equation's maximum principle with a
        source)."""
        if not self.source_of_time and self._source_extremes is not None:
            return self._source_extremes
        q = (self._raw_source(time) if self.source_of_time else
             np.asarray(_source(self.mesh, self._source, self.points), dtype=float)) / self.rho_c[:, None]
        out = (max(0.0, float(np.max(q, initial=0.0))), max(0.0, float(np.max(-q, initial=0.0))))
        if not self.source_of_time:
            self._source_extremes = out
        return out

    def flow_times(self):
        """The stored times of the transient flow results among the velocities (breakpoints of the run)."""
        out = [data[0] for _mask, kind, data in self._sources if kind == "flow"]
        return np.concatenate(out) if out else np.zeros(0)

    def data_range(self, times, initial):
        values = list(np.asarray(initial).ravel())
        for time in times:
            values += list(self.fixed_values(time).values())
            values += [amb(time) for *_r, amb in self._convection]
        if not values:
            return np.inf, -np.inf
        return float(np.min(values)), float(np.max(values))

    # -- velocity terms
    def _read_velocity(self, velocity):
        """[(triangle mask or None, kind, data)]: kind "frozen" (data (T, 6, 2)), "callable" (data f(x, y, t)) or
        "flow" (data (times, snapshots, local values cache))."""
        self._source_labels = []
        if isinstance(velocity, Mapping):
            names = list(self.mesh.region_names or [])
            if not velocity:
                raise ValueError("prescribed_velocity: an empty {region name: velocity} table")
            out = []
            for name, value in velocity.items():
                if name not in names:
                    raise ValueError(f"prescribed_velocity: {name!r} is not a region of the mesh "
                                     f"(regions: {names})")
                mask = np.asarray(self.mesh.regions) == names.index(name)
                out.append((mask,) + self._one_source(value, f"prescribed_velocity[{name!r}]"))
                self._source_labels.append(f"prescribed_velocity[{name!r}]")
            return out
        self._source_labels.append("prescribed_velocity")
        return [(None,) + self._one_source(velocity, "prescribed_velocity")]

    def _one_source(self, value, name):
        if type(value).__name__ == "TransientNavierStokesResult":
            if getattr(value, "node_coordinates", None) is not None:
                raise ValueError(f"{name}: a TransientNavierStokesResult on a moving mesh is not taken")
            times = np.asarray(value.time, dtype=float)
            coords = getattr(value, "coordinate_system", "cartesian")
            snapshots = [_Snapshot(value.mesh, value.velocity[i], value.edges, coords) for i in range(len(times))]
            _from_flow_result(self.mesh, snapshots[0], self.p, self.t, self.space)    # checks the mesh match once
            return "flow", (times, snapshots, {})
        if type(value).__name__ == "TransientNavierStokes3DResult":
            raise ValueError(f"{name}: a TransientNavierStokes3DResult is a 3D flow; this engine is 2D")
        if callable(value) and not isinstance(value, (StokesResult, NavierStokesResult)) and _takes_time(
                value, 2, name, "f(x, y) or f(x, y, t)"):
            return "callable", value
        return "frozen", _velocity(self.mesh, value, self.p, self.t, self.space)

    def _source_at(self, kind, data, time):
        if kind == "frozen":
            return data
        if kind == "callable":
            return _velocity(self.mesh, lambda x, y: data(x, y, time), self.p, self.t, self.space)
        times, snapshots, cache = data
        span = float(times[-1] - times[0])
        if time < times[0] - 1e-12 * span or time > times[-1] + 1e-12 * span:
            raise ValueError(f"prescribed_velocity: t = {time:g} s is outside the transient flow result's times "
                             f"[{times[0]:g}, {times[-1]:g}] s")
        i = int(np.clip(np.searchsorted(times, time, side="right") - 1, 0, len(times) - 2))
        theta = float(np.clip((time - times[i]) / (times[i + 1] - times[i]), 0.0, 1.0))
        for j in (i, i + 1):
            if j not in cache:
                if len(cache) >= 4:
                    cache.pop(next(iter(cache)))
                cache[j] = _from_flow_result(self.mesh, snapshots[j], self.p, self.t, self.space)
        return (1.0 - theta) * cache[i] + theta * cache[i + 1]

    def check_flow_times(self, times):
        """Refuse a run that leaves a transient flow result's stored times (before any step)."""
        for _mask, kind, data in self._sources:
            if kind == "flow":
                stored = data[0]
                span = float(stored[-1] - stored[0])
                if times[0] < stored[0] - 1e-12 * span or times[-1] > stored[-1] + 1e-12 * span:
                    raise ValueError(f"prescribed_velocity: the run [{times[0]:g}, {times[-1]:g}] s leaves the "
                                     f"transient flow result's times [{stored[0]:g}, {stored[-1]:g}] s")

    def _combine(self, time):
        sources = self._sources
        if len(sources) == 1 and sources[0][0] is None:
            return self._source_at(sources[0][1], sources[0][2], time)
        u = np.zeros((len(self.t), 6, 2))
        for mask, kind, data in sources:
            u[mask] = self._source_at(kind, data, time)[mask]
        return u

    def u_local(self, time):
        if not self.velocity_of_time:
            return self.u_fixed
        key = float(time)
        if key not in self._u_cache:
            if len(self._u_cache) >= 6:
                self._u_cache.pop(next(iter(self._u_cache)))
            self._u_cache[key] = self._combine(key)
        return self._u_cache[key]

    def stream(self, u_local):
        u_q = np.einsum("qi,tic->tqc", self.p2_values, u_local)
        return np.einsum("tqc,tqjc->tqj", u_q, self.dphi)

    def weight(self, time):
        """The SUPG weight (tau (T,), stream (T, Q, nb)) from the velocity at ``time``; zeros without SUPG."""
        u_local = self.u_local(time)
        stream = self.stream(u_local)
        if not self.supg:
            return np.zeros(len(self.t)), stream
        speed, h_stream = self.streamline(u_local)
        return _tau(speed, h_stream, self.rho_c, self.k, self.order), stream

    def streamline(self, u_local):
        """(speed (T,), streamline length h (T,)) of each triangle at its centroid, as galerkin.conjugate_heat."""
        centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
        u_c = np.einsum("i,tic->tc", centroid, u_local)
        speed = np.linalg.norm(u_c, axis=1)
        projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
        h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
        return speed, h_stream

    def enthalpy_vector(self, time):
        """((n_dof,) e, (n_dof,) g): e . T is the net enthalpy int rho_c T u . n leaving through the exterior edges at
        ``time`` (W/m), by the quadrature of galerkin.conjugate_heat's enthalpy terms; g . |T| bounds the gross
        throughput int rho_c |T u . n| (the scale of the net's rounding). Kept for a frozen flow."""
        if not self.velocity_of_time and getattr(self, "_enthalpy", None) is not None:
            return self._enthalpy
        u_local = self.u_local(time)
        s = _EDGE_POINTS
        exterior_local = _exterior_mask(self.t)
        all_local = _local_edges(self.t)
        vertex_bary = np.eye(3)
        e, gross = np.zeros(self.n_dof), np.zeros(self.n_dof)
        for k, (i, j) in enumerate(_p2.LOCAL_EDGES):
            rows = np.flatnonzero(exterior_local[:, k])
            if not len(rows):
                continue
            b = (1 - s)[:, None] * vertex_bary[i] + s[:, None] * vertex_bary[j]
            tangent = self.p[all_local[rows, k, 1]] - self.p[all_local[rows, k, 0]]
            normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)
            un = np.einsum("qi,tic,tc->tq", _p2.basis(b), u_local[rows], normal)
            shape = b if self.order == 1 else _p2.basis(b)
            local = self.rho_c[rows, None] * np.einsum("q,tq,qi->ti", _EDGE_WEIGHTS, un, shape)
            e += np.bincount(self.cells[rows].ravel(), weights=local.ravel(), minlength=self.n_dof)
            magnitude = self.rho_c[rows, None] * np.einsum("q,tq,qi->ti", _EDGE_WEIGHTS, np.abs(un), np.abs(shape))
            gross += np.bincount(self.cells[rows].ravel(), weights=magnitude.ravel(), minlength=self.n_dof)
        if not self.velocity_of_time:
            self._enthalpy = (e, gross)
        return e, gross

    def peclet(self, time):
        """(T,) the cell Peclet number rho_c |u| h / (2 k) at ``time``, as galerkin.conjugate_heat."""
        speed, h_stream = self.streamline(self.u_local(time))
        return np.where(self.k > 0, self.rho_c * speed * h_stream / (2 * self.k), 0.0)

    def supg_mass(self, weight):
        tau, stream_w = weight
        return self.matrix(np.einsum("t,tq,tqi,qj->tij", tau * self.rho_c, self.w, stream_w, self.phi))

    def operator(self, time, weight):
        """(K + C + S + H, C) at ``time`` with the SUPG weight held."""
        tau, stream_w = weight
        stream = self.stream(self.u_local(time))
        C = self.matrix(np.einsum("t,tq,qi,tqj->tij", self.rho_c, self.w, self.phi, stream))
        operator = self.rho_c[:, None, None] * stream - (self.k[:, None] * self.lap)[:, None, :]
        S = self.matrix(np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream_w, operator))
        H = self.convection_matrix(time)
        return (self.K + C + S + H).tocsr(), C, H

    def convection_matrix(self, time):
        H = sp.csr_matrix((self.n_dof, self.n_dof))
        mass = np.einsum("q,qi,qj->ij", _EDGE_WEIGHTS, self.edge_shape, self.edge_shape)
        for rows, dofs, h_of, _timed, _amb in self._convection:
            h = h_of(time)
            if h < 0:
                raise ValueError(f"convection heat_transfer_coefficient is {h} < 0 at t = {time:g} s")
            local = h * self.lengths(rows)[:, None, None] * mass[None]
            H = H + sp.csr_matrix((local.ravel(), (np.repeat(dofs, dofs.shape[1], axis=1).ravel(),
                                                   np.tile(dofs, (1, dofs.shape[1])).ravel())), (self.n_dof, self.n_dof))
        return H

    def loads(self, time, weight):
        """(F, F_supg, B, G) at ``time``: the source, its SUPG part, the convection ambient and the inward flux."""
        tau, stream_w = weight
        if self.source_of_time:
            f = self._source
            q = _source(self.mesh, lambda x: f(x, float(time)), self.points)
        else:
            q = _source(self.mesh, self._source, self.points)
        F = self.vector(np.einsum("tq,qi,tq->ti", self.w, self.phi, q))
        F_supg = self.vector(np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream_w, q))
        return (F, F_supg) + self.boundary_loads(time)

    def boundary_loads(self, time):
        """(B, G) at ``time``: the convection ambient and the inward flux."""
        B = np.zeros(self.n_dof)
        for rows, dofs, h_of, _timed, amb_of in self._convection:
            B += np.bincount(dofs.ravel(), weights=(h_of(time) * amb_of(time) * self.lengths(rows)[:, None]
                                                    * (_EDGE_WEIGHTS @ self.edge_shape)[None, :]).ravel(),
                             minlength=self.n_dof)
        G = np.zeros(self.n_dof)
        for dofs, shape, q_of in self.fluxes:
            G += np.bincount(dofs.ravel(), weights=(-q_of(time) * shape).ravel(), minlength=self.n_dof)
        return B, G


class _Stepper:
    """One step's stages with the SUPG weight held; factorizations kept while the matrix does not change."""

    def __init__(self, system):
        self.s = system
        self.factorizations = 0
        self._kept = {}
        self._static_weight = None
        self._static_operator = None
        self._static_sources = None

    def weight(self, time):
        if self.s.static:
            if self._static_weight is None:
                self._static_weight = self.s.weight(time)
            return self._static_weight
        return self.s.weight(time)

    def state(self, time, weight):
        if self.s.static:
            # a frozen flow and constant convection coefficients: the operator is the same at every stage
            if self._static_operator is None:
                self._static_operator = self.s.operator(time, weight)
            A, C, H = self._static_operator
        else:
            A, C, H = self.s.operator(time, weight)
        if self.s.static and not self.s.source_of_time:
            # and a source that does not depend on time: its two integrals are the same at every stage
            if self._static_sources is None:
                self._static_sources = self.s.loads(time, weight)[:2]
            (F, F_supg), (B, G) = self._static_sources, self.s.boundary_loads(time)
        else:
            F, F_supg, B, G = self.s.loads(time, weight)
        E, gross = self.s.enthalpy_vector(time)
        offset = getattr(self.s, "offset", 0.0 * E)
        return A, C, H, F, F_supg, B, G, (E, float(E @ offset), gross, offset)

    def solve(self, key, matrix, rhs, values):
        s = self.s
        free, fixed = s.free, s.fixed
        x = np.zeros(s.n_dof)
        x[fixed] = [values[d] for d in fixed.tolist()]
        lu = self._kept.get(key) if key is not None else None
        if lu is None:
            A_ff = matrix[free][:, free].tocsc()
            try:
                lu = splu(A_ff)
            except RuntimeError as exc:
                raise ValueError("singular transient conjugate heat system") from exc
            self.factorizations += 1
            if key is not None:
                if len(self._kept) >= 4:
                    self._kept.pop(next(iter(self._kept)))
                self._kept[key] = lu
        if len(free):
            x[free] = lu.solve(rhs[free] - matrix[free][:, fixed] @ x[fixed])
        return x, lu


@dataclass(frozen=True)
class _Snapshot:
    """One stored instant of a transient flow result, in the shape the steady velocity mapping reads."""
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    coordinate_system: str = "cartesian"


def _key(value):
    """A step size to 12 significant digits: equal output intervals differ in the last bits of t1 - t0."""
    return float(f"{value:.12e}")


def _residual(state, T):
    A, C, H, F, F_supg, B, G, _E = state
    return A @ T - (F + F_supg + B - G)


def _parts(state, T):
    """The summed heat rates of a state, W/m: generated, prescribed (outward), convective (outward), advective, and the
    enthalpy leaving through the exterior (E: its vector and the part of the insulated parts' offset)."""
    A, C, H, F, F_supg, B, G, E = state
    return np.array([F.sum(), G.sum(), (H @ T - B).sum(), (C @ T).sum(), float(E[0] @ T) + E[1],
                     float(E[2] @ np.abs(T + E[3]))])


def solve_transient_conjugate_heat(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                                   prescribed_temperature, time, initial_temperature, heat_source_density=None,
                                   inward_heat_flux=None, convection=None, element_order=1, stabilization="supg",
                                   time_integration="tr-bdf2", time_stepping="adaptive", relative_tolerance=None,
                                   temperature_tolerance=None, time_step_limit=None, breakpoint_times=None):
    """Solve rho_c (dT/dt + u . grad T) - div(k grad T) = Q on every region of ``mesh`` in time; returns a
    TransientConjugateHeatResult.

    thermal_conductivity: k > 0 W/(m K), a scalar or {region name: k}.
    volumetric_heat_capacity: rho_c > 0 J/(m^3 K), a scalar or {region name: rho_c} (every region stores heat).
    prescribed_velocity (m/s): as ``solve_conjugate_heat`` (a flow result, a P2 array, a constant 2-vector or a
        callable (x, y)), all frozen; or a callable (x, y, t) -> (..., 2) evaluated at every stage time.
    prescribed_temperature: {boundary tag or dof index: K or a callable of t}; a connected part with neither one
        nor a positive convection is insulated (taken: it is well posed in time).
    time: increasing output times in s (at least two); the first is the initial state's.
    initial_temperature: (n,) K at the temperature dofs, or a scalar. Prescribed dofs take their values at time[0].
    heat_source_density: Q W/m^3, a scalar, {region name: Q}, a callback of the (Q, 2) positions or of
        (positions, t); None is 0.
    inward_heat_flux: {tag: q W/m^2 entering, or a callable of t}; convection: {tag: (h, ambient)}, each a scalar
        or a callable of t. Untagged exterior edges are insulated (an outflow at an outlet).
    A callable is taken in its frozen form or with one positional time (required, or a default named t or time
        right after the other parameters); any signature that leaves the time's place open is refused.
    element_order: 1 or 2; stabilization: "supg" (the default) or "none".
    time_integration: "tr-bdf2" (the default) or "backward_euler" (fixed steps only).
    time_stepping: "adaptive" (the default; TR-BDF2 only: error-controlled steps that land on every output time, with
        relative_tolerance, default 1e-6, and temperature_tolerance, default 1e-6 K) or "fixed" (one step per output
        interval; backward Euler needs it).
    time_step_limit (s) bounds every adaptive step (default ``MAX_STEP_SHARE`` of the output interval the step lies
        in); with "fixed" it splits each interval into equal steps of at most time_step_limit (default: one step
        per interval). No step crosses a time of ``breakpoint_times`` (s): a step ends exactly at each one, and the
        data of the steps on either side are evaluated just inside them (one-sided; a breakpoint at an output time is
        one-sided on both sides). A transient flow result's stored times are breakpoints. The callables of time among
        the data are sampled within every candidate step (``_time_data``): an adaptive step whose stage times do not
        resolve one is halved, down to the step floor, where it is accepted with ``LoadResolutionWarning``; a datum
        that switches exactly at an output time makes that time a breakpoint; a fixed run is judged at its end and
        warns once with the count of such steps. A step-floor error names the datum the probe last found unresolved.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity)):
        if callable(value) or (isinstance(value, Mapping) and any(callable(v) for v in value.values())):
            raise ValueError(f"{name} must be constant per region: a temperature-dependent (or any callable) "
                             f"{name} is not supported by solve_transient_conjugate_heat")
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity), ("time", time),
                        ("initial_temperature", initial_temperature)):
        refuse_text(name, value)
    for value in (prescribed_velocity.values() if isinstance(prescribed_velocity, Mapping) else [prescribed_velocity]):
        if not isinstance(value, (StokesResult, NavierStokesResult)) and not callable(value) and \
                type(value).__name__ not in ("TransientNavierStokesResult", "TransientNavierStokes3DResult"):
            refuse_text("prescribed_velocity", value)
    if not callable(heat_source_density):
        refuse_text("heat_source_density", heat_source_density)
    refuse_text("relative_tolerance", relative_tolerance)
    refuse_text("time_step_limit", time_step_limit)
    refuse_text("breakpoint_times", breakpoint_times)
    refuse_text("temperature_tolerance", temperature_tolerance)
    for name, value in (("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        if not isinstance(value, Mapping):
            refuse_text(name, value)
        else:
            refuse_tagged_text(name, {k: v for k, v in value.items() if not callable(v) and not (
                isinstance(v, (tuple, list)) and any(callable(x) for x in v))})
    rho_c_values = volumetric_heat_capacity.values() if isinstance(volumetric_heat_capacity, Mapping) else [
        volumetric_heat_capacity]
    if any(isinstance(v, (int, float, np.number)) and not isinstance(v, bool) and v == 0 for v in rho_c_values):
        raise ValueError("volumetric_heat_capacity must be > 0 in every region: a solid stores heat in time (the "
                         "steady engine's rho_c = 0 for a solid does not carry over)")
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if isinstance(element_order, (bool, np.bool_)) or element_order not in (1, 2):
        raise ValueError("element_order must be 1 or 2")
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    if time_integration not in ("tr-bdf2", "backward_euler"):
        raise ValueError('time_integration must be "tr-bdf2" or "backward_euler"')
    if time_stepping not in ("fixed", "adaptive"):
        raise ValueError('time_stepping must be "fixed" or "adaptive"')
    if time_integration == "backward_euler" and time_stepping == "adaptive":
        raise ValueError('time_stepping="adaptive" (the default) needs time_integration="tr-bdf2" (it uses the '
                         'TR-BDF2 error estimate); pass time_stepping="fixed" with backward Euler')
    times = np.asarray(time, dtype=float)
    if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be an increasing sequence of at least two finite times (s)")
    rtol = 1e-6 if relative_tolerance is None else finite_scalar(relative_tolerance, "relative_tolerance")
    atol = 1e-6 if temperature_tolerance is None else finite_scalar(temperature_tolerance, "temperature_tolerance")
    if rtol <= 0 or atol <= 0:
        raise ValueError("relative_tolerance and temperature_tolerance must be > 0")
    bound = None if time_step_limit is None else finite_scalar(time_step_limit, "time_step_limit")
    if bound is not None and bound <= 0:
        raise ValueError("time_step_limit must be > 0 (s)")
    breaks = np.zeros(0)
    if breakpoint_times is not None:
        breaks = np.asarray(breakpoint_times, dtype=float).ravel()
        if not np.all(np.isfinite(breaks)):
            raise ValueError("breakpoint_times must be finite times (s)")
    adaptive = time_stepping == "adaptive"
    order = int(element_order)
    system = _System(mesh, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                     prescribed_temperature, heat_source_density, inward_heat_flux, convection, order, stabilization,
                     start=float(times[0]))
    system.check_flow_times(times)
    # a transient flow result is interpolated linearly between its stored times: they are breakpoints
    breaks = np.concatenate([breaks, system.flow_times()])
    breaks = np.unique(breaks[(breaks > times[0]) & (breaks <= times[-1])])
    stepper = _Stepper(system)
    T = np.asarray(initial_temperature, dtype=float)
    T = np.full(system.n_dof, float(T)) if T.shape == () else T.astype(float).copy()
    if T.shape != (system.n_dof,) or not np.all(np.isfinite(T)):
        raise ValueError(f"initial_temperature must be a finite scalar or a ({system.n_dof},) array of K")
    start = system.fixed_values(float(times[0]))
    given = np.array([start[d] for d in system.fixed.tolist()], dtype=float)
    mismatch = float(np.max(np.abs(T[system.fixed] - given))) if given.size else 0.0
    T[system.fixed] = given
    low, high = system.data_range(times, T)
    out = [T.copy()]
    sizes, rows, bounds = [], [], []
    reactions, last_reaction = [np.zeros(len(T))], np.zeros(len(T))
    # the start state and size of the step that ends at each output: with them the stored heat of any part of the mesh
    # over that step, its mass times (T_end - T_start) / h, is the storage in the step's reactions
    starts, last_start, step_sizes_out, last_h = [out[0].copy()], out[0].copy(), [0.0], 0.0
    estimates = []                      # the embedded error estimate of every accepted TR-BDF2 step, K
    # each region's extremes over every accepted step's end state and the outputs (a dof its cells share with another
    # region counts to both)
    names = list(getattr(mesh, "region_names", None) or [])
    regions = np.asarray(getattr(mesh, "regions", np.zeros(len(system.t), dtype=int)))
    if not names:
        names, regions = ["domain"], np.zeros(len(system.t), dtype=int)
    region_dofs = [np.unique(system.cells[regions == i]) for i in range(len(names))]
    extremes_seen = [[float(T[d].max()), float(times[0]), float(T[d].min()), float(times[0])] if len(d) else None
                     for d in region_dofs]

    def seen(state, at):
        for d, e in zip(region_dofs, extremes_seen):
            if e is None:
                continue
            top, bottom = float(state[d].max()), float(state[d].min())
            if top > e[0]:
                e[0], e[1] = top, at
            if bottom < e[2]:
                e[2], e[3] = bottom, at
    accepted = rejected = cut = 0
    heating = cooling = 0.0
    hottest, coldest = float(np.max(T)), float(np.min(T))
    # an insulated part is stepped relative to its initial temperature at one dof (see _System); others at 0 K
    offset = np.zeros(system.n_dof)
    for part in np.flatnonzero(system.insulated):
        dofs = np.flatnonzero(system.dof_labels == part)
        offset[dofs] = T[dofs[0]]
    T = T - offset
    system.offset = offset                  # the enthalpy outflow is of the absolute temperature
    # the time-dependent data are sampled within every candidate step (see _time_data): an adaptive step that does
    # not resolve them is halved while halving resolves them, down to the step floor, where it is accepted and
    # flagged; a fixed run's steps are judged at its end
    probe = system.time_probe(atol, fixed=not adaptive)
    shares, weights = (_BE_SHARES, _BE_WEIGHTS) if time_integration == "backward_euler" else (_TR_SHARES,
                                                                                              _TR_WEIGHTS)
    # the times at which the data are evaluated one-sided (_ONE_SIDED of the step inside it): the breakpoints, an
    # output time among them included on both sides, and an output time at which the probe finds a datum switching
    breakset = {float(b) for b in breaks}
    outputs = {float(x) for x in times}
    t = float(times[0])
    h = float(times[1] - times[0]) * (1.0 if time_stepping == "fixed" else 1e-3)
    if bound is not None:
        h = min(h, bound)
    for start_time, output in zip(times[:-1], times[1:]):
        # an adaptive step is at most time_step_limit, by default MAX_STEP_SHARE of its output interval; a fixed run
        # takes equal steps of at most time_step_limit between consecutive output times and breakpoints (one without
        # time_step_limit)
        limit = (MAX_STEP_SHARE * float(output - start_time) if adaptive else None) if bound is None else bound
        bounds.append(float(output - start_time) if limit is None else float(limit))
        inside = breaks[(breaks > start_time) & (breaks < output)]
        for target in [*inside, float(output)]:
            if not adaptive and limit is not None:
                pieces = int(np.ceil((target - t) / limit * (1 - 1e-12)))
                h = (target - t) / max(pieces, 1)
            while target - t > 4 * np.spacing(max(abs(target), abs(t))):
                if not adaptive:
                    h_step = target - t if limit is None else min(h, target - t)
                    if target - t - h_step <= 1e-12 * h_step:
                        h_step = target - t
                else:
                    h_step = min(h, target - t, limit)
                floor = 4 * np.spacing(max(abs(target), abs(t)))
                # at a breakpoint the step's data are evaluated _ONE_SIDED of the step inside it
                reaches = h_step >= target - t
                ends = (t + _ONE_SIDED * h_step if t in breakset else None,
                        t + h_step - _ONE_SIDED * h_step if reaches and float(target) in breakset else None)
                if probe.active:
                    stages = t + shares * h_step
                    if ends[0] is not None and shares[0] == 0.0:
                        stages[0] = ends[0]
                    if ends[1] is not None:
                        stages[-1] = ends[1]
                    worst = probe.judge(t, h_step, stages, weights)
                    # a datum that switches exactly at an output time: judged again with the stage there _ONE_SIDED
                    # of the step inside it; if that resolves it, the output time is a breakpoint from then on
                    start_side = t in outputs and ends[0] is None and shares[0] == 0.0
                    end_side = reaches and float(target) in outputs and ends[1] is None
                    if worst is not None and adaptive and (start_side or end_side):
                        sided = stages.copy()
                        sided[0] = t + _ONE_SIDED * h_step if start_side else sided[0]
                        sided[-1] = t + h_step - _ONE_SIDED * h_step if end_side else sided[-1]
                        if probe.judge(t, h_step, sided, weights) is None:
                            breakset.update(([t] if start_side else []) + ([float(target)] if end_side else []))
                            ends = (sided[0] if start_side else ends[0], sided[-1] if end_side else ends[1])
                            worst = None
                    if worst is not None:
                        if adaptive and h_step / 2 >= floor:
                            rejected += 1
                            cut += 1
                            probe.cut(worst, t, (float(start_time), float(output)))
                            h = h_step / 2
                            continue
                        probe.flag(worst, t)
                if time_integration == "backward_euler":
                    T_new, row, by_dof = _backward_euler(system, stepper, T, t, h_step, end_time=ends[1])
                else:
                    T_new, row, by_dof, estimate = _tr_bdf2(system, stepper, T, t, h_step, *ends)
                    if adaptive:
                        free = system.free
                        weight = atol + rtol * np.maximum(np.abs(T[free] + offset[free]),
                                                          np.abs(T_new[free] + offset[free]))
                        err = float(np.sqrt(np.mean((estimate / weight) ** 2))) if free.size else 0.0
                        if not np.isfinite(err):
                            raise ValueError(f"the step from t = {t:g} s has a non-finite error estimate")
                        factor = min(5.0, max(0.2, 0.9 * (err if err > 0 else 1e-300) ** (-1.0 / 3.0)))
                        if err > 1.0:
                            rejected += 1
                            h = h_step * factor
                            if h < floor:
                                raise ValueError(f"the step size fell below its floor at t = {t:.9g} s"
                                                 + probe.explain(t))
                            continue
                        clipped = h_step < h
                        h = max(h, h_step * factor) if clipped else h_step * factor
                        h = min(h, limit)
                stages = [t + h_step] if time_integration == "backward_euler" else [t, t + GAMMA * h_step, t + h_step]
                if ends[0] is not None and len(stages) > 1:
                    stages[0] = ends[0]
                if ends[1] is not None:
                    stages[-1] = ends[1]
                accepted += 1
                sizes.append(h_step)
                rows.append(row)
                if time_integration != "backward_euler":
                    estimates.append(float(np.max(np.abs(estimate))) if estimate.size else 0.0)
                last_reaction = by_dof
                if probe.active:
                    probe.step_accepted(t, h_step)
                if system.velocity_of_time:
                    system.check_moved(stages)
                # the most the source can have heated or cooled any point so far: its largest Q / rho_c integrated by
                # the step's own quadrature of the data
                extremes = np.array([system.source_extremes(st) for st in stages])
                heating += h_step * float(np.dot(weights, extremes[:, 0]))
                cooling += h_step * float(np.dot(weights, extremes[:, 1]))
                # land on the target exactly: t + (target - t) can miss it by one unit in the last place
                t = float(target) if h_step == target - t else t + h_step
                last_start, last_h = T + offset, h_step
                T = T_new
                seen(T + offset, t)
                # the data's range spans every stage time, not the output times alone
                stage_low, stage_high = system.data_range(stages, T[:0])
                low, high = min(low, stage_low), max(high, stage_high)
        out.append(T + offset)
        reactions.append(last_reaction)
        starts.append(last_start)
        step_sizes_out.append(last_h)
        # the excursion is judged on the output states: the first steps after an initial field that disagrees with a
        # prescribed temperature (a quench) overshoot with the Galerkin mass for a few diffusion times of a cell, and
        # refining does not remove that (the adaptive steps shrink with the cells)
        hottest, coldest = max(hottest, float(np.max(out[-1]))), min(coldest, float(np.min(out[-1])))
    probe.warn(not adaptive, stacklevel=2)
    rows = np.array(rows).reshape(-1, 9)
    # the range the data and the source explain: the data's range widened by the most the source can heat or cool
    low, high = low - cooling, high + heating
    above, below = max(0.0, hottest - high), max(0.0, low - coldest)
    excursion = max(above, below)
    # each side is judged unless a flux can explain it: one that heats the hot side, one that cools the cold side
    judged = [(amount, side) for amount, side, excused in ((above, "above", system.flux_heats),
                                                           (below, "below", system.flux_cools)) if not excused]
    amount, side = max(judged, default=(0.0, ""))
    if high > low and amount > EXCURSION_LIMIT * (high - low):
        warnings.warn(f"the temperature leaves the data's range [{low:g}, {high:g}] K (with the most the source can "
                      f"heat or cool) by {amount:.3g} K {side} it "
                      f"({amount / (high - low):.2%} of it): an overshoot of a coarse mesh or of element_order 2 "
                      "at a sharp front, or of steps too long for a sudden start; refine the mesh, use element_order=1 "
                      "with SUPG, or take shorter steps", ExcursionWarning,
                      stacklevel=2)

    def ro(a):
        return readonly_copy(np.asarray(a, dtype=float))

    return TransientConjugateHeatResult(
        time=ro(times), temperature=ro(np.array(out)), edges=readonly_copy(system.space.edges) if order == 2 else None,
        element_order=order, stabilization=stabilization, time_integration=time_integration, step_size=ro(sizes),
        heat_storage_rate_per_depth=ro(rows[:, 0]), generated_heat_rate_per_depth=ro(rows[:, 1]),
        reaction_heat_rate_per_depth=ro(rows[:, 2]), outward_prescribed_heat_rate_per_depth=ro(rows[:, 3]),
        outward_convective_heat_rate_per_depth=ro(rows[:, 4]), advective_heat_rate_per_depth=ro(rows[:, 5]),
        balance_closure_per_depth=ro(rows[:, 6]), exterior_enthalpy_outflow_rate_per_depth=ro(rows[:, 7]),
        balance_gross_scale_per_depth=ro(rows[:, 8]),
        reaction_heat_rate_at_output=ro(np.array(reactions)), step_start_temperature_at_output=ro(np.array(starts)),
        step_size_at_output=ro(np.array(step_sizes_out)), temperature_excursion=max(excursion, 0.0),
        excursion_above_data=above, excursion_below_data=below,
        step_error_estimate=None if time_integration == "backward_euler" else ro(estimates),
        temperature_extremes_by_region=MappingProxyType({n: tuple(e) for n, e in zip(names, extremes_seen)
                                                         if e is not None}),
        initial_prescribed_mismatch=mismatch, **{name: float(np.dot(rows[:, i], sizes)) for i, name in enumerate(
            _TOTALS)},
        accepted_steps=accepted, rejected_steps=rejected, probe_cut_steps=cut, time_step_limit=ro(bounds),
        factorization_count=stepper.factorizations,
        peclet_number=ro(np.max([system.peclet(float(t)) for t in times], axis=0)))


def _row(system, M, T0, T1, h, step_residual, parts):
    """The step's balance row: storage, generated, reaction, outward prescribed, outward convective, advective
    (step-averaged rates, W/m), the closure (the free rows' residual, W/m) and the exterior enthalpy outflow (W/m);
    and the reaction of each dof (W/m, zero at the free ones)."""
    storage = float((M @ (T1 - T0)).sum()) / h
    by_dof = np.zeros(len(T1))
    by_dof[system.fixed] = step_residual[system.fixed] / h
    reaction = float(step_residual[system.fixed].sum()) / h
    generated, prescribed, convective, advective, enthalpy, throughput = parts
    closure = storage - (generated + reaction - prescribed - convective - advective)
    offset = getattr(system, "offset", 0.0)
    stored = float(np.asarray(M.sum(axis=0)).ravel() @ np.abs(T1 + offset)) / h          # the heat held, at absolute T
    return [storage, generated, reaction, prescribed, convective, advective, closure, enthalpy,
            max(throughput, stored)], by_dof


def _backward_euler(system, stepper, T0, t, h, end_time=None):
    """One backward Euler step; ``end_time`` replaces ``t + h`` where the data are evaluated (a step that ends at a
    breakpoint evaluates them just inside the step)."""
    weight = stepper.weight(t + 0.5 * h)
    M = system.M + (system.supg_mass(weight) if system.supg else 0)
    t1 = t + h if end_time is None else end_time
    state = stepper.state(t1, weight)
    A = state[0]
    F, F_supg, B, G = state[3:7]
    rhs = M @ T0 + h * (F + F_supg + B - G)
    key = ("be", _key(h)) if system.static else None
    T1, _ = stepper.solve(key, (M + h * A).tocsr(), rhs, system.fixed_values(t1))
    step_residual = M @ (T1 - T0) + h * _residual(state, T1)
    return (T1, *_row(system, M, T0, T1, h, step_residual, _parts(state, T1)))


def _tr_bdf2(system, stepper, T0, t, h, start_time=None, end_time=None):
    """One TR-BDF2 step. Each stage holds its own SUPG weight at the time its formula is centred on: the trapezoid
    over [t, t + gamma h] at its middle, the BDF2 stage at t + h (where it approximates dT/dt). The weight's mass
    rows and its residual rows each sum to zero, so the step's heat balance is the same for any weight and closes
    to round-off. A single weight held for the whole step need not keep the second order with a velocity that varies
    in time: on the manufactured G5 case at a cell Peclet number of about 0.2 the middle of the step gave orders 1.90,
    1.71, 1.68 and its start 2.01, 1.27, 1.12; at a cell Peclet number above 5 every choice gave about 2.

    ``start_time`` and ``end_time`` replace ``t`` and ``t + h`` where the data are evaluated at the step's ends (a step
    at a breakpoint evaluates its data just inside the step, the one-sided limit of a load switched there)."""
    beta = GAMMA * h / 2
    tg, t1 = t + GAMMA * h, t + h if end_time is None else end_time
    t0 = t if start_time is None else start_time
    w1_ = stepper.weight(t + 0.5 * GAMMA * h)
    w2_ = stepper.weight(t1)
    M1 = system.M + (system.supg_mass(w1_) if system.supg else 0)
    M2 = M1 if (system.static or not system.supg) else system.M + system.supg_mass(w2_)
    s0, sg1 = stepper.state(t0, w1_), stepper.state(tg, w1_)
    R0 = _residual(s0, T0)
    # stage 1 (trapezoidal): M1 (Tg - T0) + beta (R(Tg) + R(T0)) = 0
    bg = sg1[3] + sg1[4] + sg1[5] - sg1[6]
    key1 = ("tr", _key(beta)) if system.static else None
    Tg, _ = stepper.solve(key1, (M1 + beta * sg1[0]).tocsr(), M1 @ T0 - beta * R0 + beta * bg,
                          system.fixed_values(tg))
    # stage 2 (BDF2): M2 (T1 - a1 Tg + a0 T0) + beta R(T1) = 0
    s1 = stepper.state(t1, w2_)
    b1 = s1[3] + s1[4] + s1[5] - s1[6]
    T1, lu = stepper.solve(key1, (M2 + beta * s1[0]).tocsr(), M2 @ (_A1 * Tg - _A0 * T0) + beta * b1,
                           system.fixed_values(t1))
    Rg1, R1 = _residual(sg1, Tg), _residual(s1, T1)
    sg2 = s1 if system.static else stepper.state(tg, w2_)
    Rg2 = Rg1 if system.static else _residual(sg2, Tg)
    # the error estimate of the embedded pair, in the stage-2 weight
    R02 = R0 if system.static else _residual(stepper.state(t0, w2_), T0)
    raw = (M2 @ (T1 - T0) + h * (_W0 * R02 + _WG * Rg2 + _W1 * R1))[system.free]
    estimate = lu.solve(raw) if system.free.size else raw
    # the step balance: a1 (stage 1 equations) + (stage 2 equations), each with its own weight; on the free rows it is
    # the solves' residual, and its sums are the heat terms (independent of the weights)
    stage1 = M1 @ (Tg - T0) + beta * (Rg1 + R0)
    stage2 = M2 @ (T1 - _A1 * Tg + _A0 * T0) + beta * R1
    step_residual = _A1 * stage1 + stage2
    wn = wg = _A1 * GAMMA / 2
    w1 = GAMMA / 2
    parts = wn * _parts(s0, T0) + wg * _parts(sg1, Tg) + w1 * _parts(s1, T1)
    return (T1, *_row(system, system.M, T0, T1, h, step_residual, parts), estimate)
