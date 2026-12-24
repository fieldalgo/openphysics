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
  (x, y, t) -> (..., 2) evaluated at every stage time. A transient flow result is not taken in this version.
- Loads may depend on time: a prescribed temperature value, an inward heat flux, a convection coefficient or its
  ambient temperature may each be a callable of t; the heat source density may be a callback of the (Q, 2)
  positions or of (positions, t).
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
                                     per_triangle as _per_triangle, prescribed_temperatures as _prescribed,
                                     source_values as _source, tag_edges as _tag_edges, supg_tau as _tau,
                                     velocity_values as _velocity, from_flow_result as _from_flow_result,
                                     advected_regions as _advected_regions,
                                     advected_regions_message as _advected_regions_message,
                                     on_a_submesh as _on_a_submesh,
                                     refuse_overlapping_loads as _refuse_overlapping_loads)
from .conjugate_heat import AdvectedRegionsWarning

__all__ = ["ExcursionWarning", "HeatCapacityRangeWarning", "LoadResolutionWarning", "TransientConjugateHeatResult",
           "solve_transient_conjugate_heat"]

GAMMA = 2.0 - np.sqrt(2.0)
_W0 = 0.5 - 1.0 / (6.0 * GAMMA)
_WG = 1.0 / (6.0 * GAMMA * (1.0 - GAMMA))
_W1 = (1.0 / 3.0 - GAMMA / 2.0) / (1.0 - GAMMA)
_A1 = 1.0 / (GAMMA * (2.0 - GAMMA))
_A0 = (1.0 - GAMMA) ** 2 / (GAMMA * (2.0 - GAMMA))
#: an excursion above this share of the data's range warns (amendment 1)
EXCURSION_LIMIT = 1e-2
#: rho_c outside this range (J/(m^3 K)) warns: gases near 1 atm ~1.2e3, water 4.2e6, metals 2e6 to 4e6
HEAT_CAPACITY_RANGE = (1e2, 1e7)


#: the run totals (J/m), in the order of the step rows: each is the sum of its rate times the step sizes
_TOTALS = ("stored_heat_per_depth", "generated_heat_per_depth", "reaction_heat_per_depth",
           "outward_prescribed_heat_per_depth", "outward_convective_heat_per_depth", "advective_heat_per_depth",
           "balance_closure_heat_per_depth")


class ExcursionWarning(UserWarning):
    """The temperature leaves the data's range by more than ``EXCURSION_LIMIT`` of it (an overshoot of a coarse mesh
    or of P2 at a sharp front)."""


#: fractions of an accepted step at which a load given as a function of time is sampled
LOAD_SAMPLES = (0.125, 0.375, 0.625, 0.875)
#: a sample outside the values the step saw by more than this share of the load's scale warns
LOAD_CHANGE_LIMIT = 1e-2


class LoadResolutionWarning(UserWarning):
    """A load given as a function of time changes inside an accepted step by more than the step saw (a pulse
    between its stages): give ``time_step`` shorter than the pulse."""


class HeatCapacityRangeWarning(UserWarning):
    """A region's volumetric heat capacity lies outside ``HEAT_CAPACITY_RANGE`` (a unit mistake is likely)."""


@dataclass(frozen=True, kw_only=True)
class TransientConjugateHeatResult(ResultSurface):
    """A transient conjugate heat history, per metre of depth. Arrays are read-only.

    time (Nt,) s, the output times; temperature (Nt, n) K at the temperature dofs (the nodes, then with
    element_order 2 the midpoints of ``edges``). Per accepted step (S,): step_size (s), and the step-averaged heat
    rates summed over the mesh, W/m: heat_storage_rate (d/dt int rho_c T), generated_heat_rate (int Q),
    reaction_heat_rate (injected by the prescribed temperatures), outward_prescribed_heat_rate (-int q_in),
    outward_convective_heat_rate (int h (T - T_amb)) and advective_heat_rate (int rho_c u . grad T, the net enthalpy
    leaving through the flow). Each step closes: storage = generated + reaction - prescribed - convective -
    advective, up to ``balance_closure_per_depth`` (W/m, the solve's own residual). temperature_excursion (K): the
    largest amount by which T leaves [T_min, T_max] of the initial field, the prescribed temperatures and the
    ambients over the run. initial_prescribed_mismatch (K): the largest difference between the initial field given and
    the prescribed values at time[0] (the prescribed dofs take the latter; the free ones are kept as given). The run
    totals (J/m) are each rate summed with the step sizes: stored_heat_per_depth, generated_heat_per_depth,
    reaction_heat_per_depth, outward_prescribed_heat_per_depth, outward_convective_heat_per_depth,
    advective_heat_per_depth and balance_closure_heat_per_depth. accepted_steps, rejected_steps (adaptive steps);
    factorization_count: the sparse LU factorizations made.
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
    temperature_excursion: float
    initial_prescribed_mismatch: float
    stored_heat_per_depth: float
    generated_heat_per_depth: float
    reaction_heat_per_depth: float
    outward_prescribed_heat_per_depth: float
    outward_convective_heat_per_depth: float
    advective_heat_per_depth: float
    balance_closure_heat_per_depth: float
    accepted_steps: int
    rejected_steps: int
    factorization_count: int

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({
        "time": "s", "temperature": "K", "step_size": "s", "temperature_excursion": "K",
        "initial_prescribed_mismatch": "K", **{name: "J/m" for name in _TOTALS},
        **{name: "W/m" for name in (
            "heat_storage_rate_per_depth", "generated_heat_rate_per_depth", "reaction_heat_rate_per_depth",
            "outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
            "advective_heat_rate_per_depth", "balance_closure_per_depth")}})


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
        return at, True
    v = finite_scalar(value, label)
    return (lambda t: v), False


class _System:
    """The assembled pieces of one mesh, order and material set; the time-dependent ones on request."""

    def __init__(self, mesh, k_value, rho_c_value, velocity, prescribed, heat_source, flux, convection, order,
                 stabilization, start=0.0):
        self.start = float(start)          # the run's first time: the loads' checks are made there
        p, t, _area, _boundary, components, labels = triangle_geometry(mesh)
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
        if not isinstance(velocity, Mapping) and not _on_a_submesh(velocity, len(t)):
            moved = _advected_regions(mesh, self.u_fixed if self.u_fixed is not None else self._combine(self.start),
                                      self.rho_c > 0)
            if len(moved) > 1:
                warnings.warn(_advected_regions_message(moved), AdvectedRegionsWarning, stacklevel=3)
        self._u_cache = {}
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
        self.flux_heats = any(timed or q_of(self.start) != 0.0
                              for (_d, _s, q_of), timed in zip(self.fluxes, self.flux_of_time))
        self._convection = self._read_convection(convection)
        self._prescribed = self._read_prescribed(prescribed)
        _refuse_overlapping_loads(self.tag_edges, prescribed, flux, convection)
        self._source = heat_source
        self.source_of_time = callable(heat_source) and _takes_time(heat_source, 1, "heat_source_density",
                                                                    "f(points) or f(points, t)")
        # a source or a flux that heats lets the solution leave the data's range, so the excursion only reports then;
        # an explicit zero does not count
        self.source_free = heat_source is None or (not callable(heat_source) and not np.any(
            np.asarray(_source(mesh, heat_source, self.points), dtype=float)))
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
    def _read_fluxes(self, flux):
        out = []
        self.flux_of_time = []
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
            shape = self.lengths(rows)[:, None] * (_EDGE_WEIGHTS @ self.edge_shape)[None, :]
            out.append((self.edge_dofs(rows), shape, q_of))
        return out

    def _read_convection(self, convection):
        out = []
        self.convection_of_time = []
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
        return {key: f for key, (f, _timed) in read.items()}

    def fixed_values(self, time):
        values = {key: f(time) for key, f in self._prescribed.items()}
        return _prescribed(self.mesh, values, self.order, self.space, self.n_dof, self.exterior_oriented[:, :2],
                           self.tag_edges)

    def timed_loads(self):
        """[(name, f)] of the loads given as functions of time, each f(t) an array of values."""
        out = []
        if self.prescribed_of_time:
            out.append(("prescribed_temperature", lambda t: np.array(list(self.fixed_values(t).values()), float)))
        for (rows, dofs, h_of, h_timed, amb_of), timed in zip(self._convection, self.convection_of_time):
            if timed:
                out.append(("convection", lambda t, h=h_of, a=amb_of: np.array([h(t), a(t)])))
        for (dofs, shape, q_of), timed in zip(self.fluxes, self.flux_of_time):
            if timed:
                out.append(("inward_heat_flux", lambda t, q=q_of: np.array([q(t)])))
        if self.source_of_time:
            f = self._source
            out.append(("heat_source_density", lambda t: np.asarray(
                _source(self.mesh, lambda x: f(x, float(t)), self.points), float).ravel()))
        return out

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
            return out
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
        centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
        u_c = np.einsum("i,tic->tc", centroid, u_local)
        speed = np.linalg.norm(u_c, axis=1)
        projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
        h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
        return _tau(speed, h_stream, self.rho_c, self.k, self.order), stream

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
        return A, C, H, F, F_supg, B, G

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


def _check_loads(loads, seen_at, samples, t, h, unresolved):
    """Record the first step in which a load callable, sampled inside the step, leaves the range of the values the
    step's stages saw by more than LOAD_CHANGE_LIMIT of the load's scale."""
    for name, f in loads:
        if name in unresolved:
            continue
        seen = np.array([f(time) for time in seen_at])
        sampled = np.array([f(time) for time in samples])
        scale = max(float(np.max(np.abs(seen))), float(np.max(np.abs(sampled))))
        if scale == 0.0:
            continue
        low, high = seen.min(axis=0), seen.max(axis=0)
        change = float(np.max(np.maximum(sampled - high, low - sampled)))
        if change > LOAD_CHANGE_LIMIT * scale:
            unresolved[name] = (t, t + h, change)


def _key(value):
    """A step size to 12 significant digits: equal output intervals differ in the last bits of t1 - t0."""
    return float(f"{value:.12e}")


def _residual(state, T):
    A, C, H, F, F_supg, B, G = state
    return A @ T - (F + F_supg + B - G)


def _parts(state, T):
    """The summed heat rates of a state, W/m: generated, prescribed (outward), convective (outward), advective."""
    A, C, H, F, F_supg, B, G = state
    return np.array([F.sum(), G.sum(), (H @ T - B).sum(), (C @ T).sum()])


def solve_transient_conjugate_heat(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                                   prescribed_temperature, time, initial_temperature, heat_source_density=None,
                                   inward_heat_flux=None, convection=None, element_order=1, stabilization="supg",
                                   time_integration="tr-bdf2", time_stepping="adaptive", relative_tolerance=None,
                                   temperature_tolerance=None, time_step=None):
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
    time_step: None, or the longest step in s: fixed steps split each output interval into equal steps no longer than
        it; adaptive steps never grow past it. A load given as a function of time is sampled at a few points inside
        every accepted step; when it changes there by more than the step saw (a pulse between the stages),
        ``LoadResolutionWarning`` names the load and the step. A pulse shorter than the sample spacing (an eighth of
        a step) can still be missed: give time_step shorter than the shortest pulse.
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
    refuse_text("time_step", time_step)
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
    longest = None if time_step is None else finite_scalar(time_step, "time_step")
    if longest is not None and longest <= 0:
        raise ValueError("time_step must be > 0 (s)")
    order = int(element_order)
    system = _System(mesh, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                     prescribed_temperature, heat_source_density, inward_heat_flux, convection, order, stabilization,
                     start=float(times[0]))
    system.check_flow_times(times)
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
    sizes, rows = [], []
    accepted = rejected = 0
    hottest, coldest = float(np.max(T)), float(np.min(T))
    # an insulated part is stepped relative to its initial temperature at one dof (see _System); others at 0 K
    offset = np.zeros(system.n_dof)
    for part in np.flatnonzero(system.insulated):
        dofs = np.flatnonzero(system.dof_labels == part)
        offset[dofs] = T[dofs[0]]
    T = T - offset
    t = float(times[0])
    h = float(times[1] - times[0]) * (1.0 if time_stepping == "fixed" else 1e-3)
    if longest is not None:
        h = min(h, longest)
    loads = system.timed_loads()
    unresolved = {}
    for target in times[1:]:
        if time_stepping == "fixed" and longest is not None:
            pieces = int(np.ceil((target - t) / longest * (1 - 1e-12)))
            h = (target - t) / max(pieces, 1)
        while target - t > 4 * np.spacing(max(abs(target), abs(t))):
            if time_stepping == "fixed":
                h_step = target - t if longest is None else min(h, target - t)
                if target - t - h_step <= 1e-12 * h_step:
                    h_step = target - t
            else:
                h_step = min(h, target - t)
            if time_integration == "backward_euler":
                T_new, row = _backward_euler(system, stepper, T, t, h_step)
            else:
                T_new, row, estimate = _tr_bdf2(system, stepper, T, t, h_step)
                if time_stepping == "adaptive":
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
                        if h < 4 * np.spacing(max(abs(target), abs(t))):
                            raise ValueError("the step size fell below its floor")
                        continue
                    clipped = h_step < h
                    h = max(h, h_step * factor) if clipped else h_step * factor
                    if longest is not None:
                        h = min(h, longest)
            stages = [t + h_step] if time_integration == "backward_euler" else [t, t + GAMMA * h_step, t + h_step]
            if loads:
                _check_loads(loads, stages, [t + f * h_step for f in LOAD_SAMPLES], t, h_step, unresolved)
            accepted += 1
            sizes.append(h_step)
            rows.append(row)
            # land on the output time exactly: t + (target - t) can miss it by one unit in the last place
            t = float(target) if h_step == target - t else t + h_step
            T = T_new
            hottest, coldest = max(hottest, float(np.max(T + offset))), min(coldest, float(np.min(T + offset)))
            # the data's range spans every stage time, not the output times alone
            stage_low, stage_high = system.data_range(stages, T[:0])
            low, high = min(low, stage_low), max(high, stage_high)
        out.append(T + offset)
    rows = np.array(rows).reshape(-1, 7)
    excursion = max(0.0, hottest - high, low - coldest)
    for name, (t0, t1, change) in unresolved.items():
        warnings.warn(f"{name} changes inside the step [{t0:g}, {t1:g}] s by {change:.3g} more than the step saw "
                      "(a pulse between its stages); give time_step shorter than the pulse", LoadResolutionWarning,
                      stacklevel=2)
    if high > low and excursion > EXCURSION_LIMIT * (high - low) and system.source_free and not system.flux_heats:
        warnings.warn(f"the temperature leaves the data's range [{low:g}, {high:g}] K by {excursion:.3g} K "
                      f"({excursion / (high - low):.2%} of it): an overshoot of a coarse mesh or of element_order 2 "
                      "at a sharp front; refine the mesh or use element_order=1 with SUPG", ExcursionWarning,
                      stacklevel=2)

    def ro(a):
        return readonly_copy(np.asarray(a, dtype=float))

    return TransientConjugateHeatResult(
        time=ro(times), temperature=ro(np.array(out)), edges=readonly_copy(system.space.edges) if order == 2 else None,
        element_order=order, stabilization=stabilization, time_integration=time_integration, step_size=ro(sizes),
        heat_storage_rate_per_depth=ro(rows[:, 0]), generated_heat_rate_per_depth=ro(rows[:, 1]),
        reaction_heat_rate_per_depth=ro(rows[:, 2]), outward_prescribed_heat_rate_per_depth=ro(rows[:, 3]),
        outward_convective_heat_rate_per_depth=ro(rows[:, 4]), advective_heat_rate_per_depth=ro(rows[:, 5]),
        balance_closure_per_depth=ro(rows[:, 6]), temperature_excursion=max(excursion, 0.0),
        initial_prescribed_mismatch=mismatch, **{name: float(np.dot(rows[:, i], sizes)) for i, name in enumerate(
            _TOTALS)},
        accepted_steps=accepted, rejected_steps=rejected, factorization_count=stepper.factorizations)


def _row(system, M, T0, T1, h, step_residual, parts):
    """The step's balance row: storage, generated, reaction, outward prescribed, outward convective, advective
    (step-averaged rates, W/m) and the closure (the free rows' residual, W/m)."""
    storage = float((M @ (T1 - T0)).sum()) / h
    reaction = float(step_residual[system.fixed].sum()) / h
    generated, prescribed, convective, advective = parts
    closure = storage - (generated + reaction - prescribed - convective - advective)
    return [storage, generated, reaction, prescribed, convective, advective, closure]


def _backward_euler(system, stepper, T0, t, h):
    weight = stepper.weight(t + 0.5 * h)
    M = system.M + (system.supg_mass(weight) if system.supg else 0)
    t1 = t + h
    state = stepper.state(t1, weight)
    A = state[0]
    F, F_supg, B, G = state[3:]
    rhs = M @ T0 + h * (F + F_supg + B - G)
    key = ("be", _key(h)) if system.static else None
    T1, _ = stepper.solve(key, (M + h * A).tocsr(), rhs, system.fixed_values(t1))
    step_residual = M @ (T1 - T0) + h * _residual(state, T1)
    return T1, _row(system, M, T0, T1, h, step_residual, _parts(state, T1))


def _tr_bdf2(system, stepper, T0, t, h):
    """One TR-BDF2 step. Each stage holds its own SUPG weight at the time its formula is centred on: the trapezoid
    over [t, t + gamma h] at its middle, the BDF2 stage at t + h (where it approximates dT/dt). The weight's mass
    rows and its residual rows each sum to zero, so the step's heat balance is the same for any weight and closes
    to round-off. A single weight held for the whole step need not keep the second order with a velocity that varies
    in time: on the manufactured G5 case at a cell Peclet number of about 0.2 the middle of the step gave orders 1.90,
    1.71, 1.68 and its start 2.01, 1.27, 1.12; at a cell Peclet number above 5 every choice gave about 2."""
    beta = GAMMA * h / 2
    tg, t1 = t + GAMMA * h, t + h
    w1_ = stepper.weight(t + 0.5 * GAMMA * h)
    w2_ = stepper.weight(t1)
    M1 = system.M + (system.supg_mass(w1_) if system.supg else 0)
    M2 = M1 if (system.static or not system.supg) else system.M + system.supg_mass(w2_)
    s0, sg1 = stepper.state(t, w1_), stepper.state(tg, w1_)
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
    R02 = R0 if system.static else _residual(stepper.state(t, w2_), T0)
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
    return T1, _row(system, system.M, T0, T1, h, step_residual, parts), estimate
