# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D compressible flow of an ideal gas: the Euler equations by cell-centred finite volumes on triangles, SI units.

The conserved state U = (rho, rho u, rho v, rho E), E = p / ((gamma - 1) rho) + |u|^2 / 2, p = rho R T, is one value
per triangle: the piecewise-constant (degree-0) discontinuous Galerkin projection, coupled through a numerical flux
on the edges.

- Flux: HLLC (Toro, Spruce and Speares) with the Einfeldt/Davis wave-speed estimates (Roe averages), or HLLE.
  Carbuncle remedy (default on): a cell is flagged when any of its edges joins two states whose pressure ratio
  max/min exceeds 1.5, and every edge of a flagged cell takes the HLLE flux.
- Second order: least-squares gradients of the primitive variables (rho, u, v, p) over the vertex neighbours (every
  cell sharing a vertex, across periodic pairs too), limited by Venkatakrishnan's limiter on scaled variables
  (K = 5; rho / rho_ref, u / c_ref, v / c_ref, p / p_ref and the cell's inscribed diameter over sqrt(mesh area), the
  references being the largest density and pressure of the initial and boundary data and the sound speed of the
  two), or Barth-Jespersen, or none; ``reconstruction="constant"`` is first order. A cell whose normal matrix has a
  condition number above 1e12 keeps a zero gradient. If a cell's reconstructed edge state has rho <= 0 or p <= 0,
  that cell's gradients are zero for that stage (counted in the result).
- Time: the strong-stability-preserving Runge-Kutta scheme of order 3 (Shu-Osher), dt = courant_number x
  min_i r_i / (|u_i| + c_i) with r_i the inscribed radius, the last step of each output interval shortened to land
  on it.
- Boundary conditions on tagged boundary edges (ghost states): supersonic inflow (full state), supersonic outflow
  (extrapolated), subsonic inflow (total pressure, total temperature and flow direction, the outgoing Riemann
  invariant from inside), subsonic outflow (static pressure, the outgoing invariant and the entropy from inside),
  slip wall (mirrored velocity) and periodic pairs (edges matched by a translation). The subsonic conditions reflect
  sound: a fixed static pressure with coefficient -1, fixed totals with about -(1 - M)/(1 + M).
- Positivity: a cell average with rho <= 0 or p <= 0 after a stage raises CompressibleFlowPositivityError; nothing
  is clipped.

See docs/packages/galerkin/compressible_flow.md. NumPy and SciPy (sparse sums, the periodic matching).
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import warnings

import numpy as np

import scipy.sparse as sp
from scipy.spatial import cKDTree

from . import _flow_coordinates
from ._public import ResultSurface, refuse_text
from .core.backend import is_live
from .core.triangles import edge_table, triangle_geometry
from .mesh import Mesh

__all__ = ["IdealGas", "AIR", "SupersonicInflow", "SupersonicOutflow", "SubsonicInflow", "SubsonicVelocityInflow", "SubsonicMassFluxInflow",
           "SubsonicOutflow", "SlipWall",
           "NoSlipWall", "ConstantTransport", "SutherlandTransport",
           "Periodic", "CompressibleFlow2DResult", "CompressibleFlowPositivityError", "solve_compressible_flow_2d"]

_PRESSURE_RATIO = 1.5            # carbuncle sensor
#: the stagnation check: a wall edge meets the stream head on when its normal is within this angle of the inflow
_HEAD_ON_DEGREES = 10.0
#: a nose that starts at the axis (or a symmetry corner) is judged when it meets the stream blunter than the
#: attached-shock limit by this margin (degrees): the shock then stands off, normal on the axis
_NOSE_MARGIN_DEGREES = 2.0
#: a SupersonicInflow edge is disturbed at the end when the pressure next to it differs from the prescribed one by
#: more than this ratio (either way: a shock or an expansion has reached the side)
_DISTURBED_RATIO = 1.2
_VENKATAKRISHNAN_K = 5.0
_CONDITION = 1e12
_PERIODIC_MATCH = 1e-9
_LOW_MACH = 0.2       # below this Mach number HLLC without a low-Mach correction has pressure errors of order M
_AT_REST = 1e-8       # a cell below this Mach number counts as gas at rest (no low-Mach warning)
#: test hooks (each injection a registered check must catch); never set outside tests
INJECT = {"axis_source_sign": 1.0, "axis_face_at_vertex": False, "axis_planar_volume": False,
          "axis_without_two_pi": False, "no_front_stagnation": False,
          "no_disturbed_inflow": False, "no_nose_limit": False,
          "no_unresolved_words": False}
_MISUSE_COUNTS = ("extrapolated_inflow_edge_stages", "clipped_inflow_edge_stages",
                  "ignored_outflow_pressure_edge_stages", "outflow_backflow_edge_stages", "shocked_inflow_edge_stages")
_ENTERING = 1e-3       # inward velocity, over the sound speed, that counts as gas entering an extrapolation



# ----------------------------------------------------------------------------------------------- inputs

def _number(value, name, *, positive=True, minimum=None):
    refuse_text(name, value)
    if is_live(value):
        raise TypeError(f"{name} must be a plain number")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number")
    x = float(value)
    if not np.isfinite(x):
        raise ValueError(f"{name} must be finite")
    if positive and x <= 0:
        raise ValueError(f"{name} must be > 0")
    if minimum is not None and x <= minimum:
        raise ValueError(f"{name} must be > {minimum:g}")
    return x


def _vector(value, name):
    refuse_text(name, value)
    if is_live(value):
        raise TypeError(f"{name} must be plain numbers")
    v = np.asarray(value)
    if v.shape != (2,) or v.dtype.kind not in "iuf":
        raise TypeError(f"{name} must be two real numbers")
    v = v.astype(float)
    if not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be finite")
    return v


@dataclass(frozen=True, kw_only=True)
class IdealGas:
    """A calorically perfect ideal gas: heat_capacity_ratio gamma (> 1) and specific_gas_constant R (J/(kg K));
    ``AIR`` is gamma = 1.4, R = 287.05 J/(kg K)."""

    heat_capacity_ratio: float
    specific_gas_constant: float

    def __post_init__(self):
        object.__setattr__(self, "heat_capacity_ratio",
                           _number(self.heat_capacity_ratio, "heat_capacity_ratio", minimum=1.0))
        object.__setattr__(self, "specific_gas_constant", _number(self.specific_gas_constant, "specific_gas_constant"))


AIR = IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=287.05)


@dataclass(frozen=True, kw_only=True)
class SupersonicInflow:
    """Every quantity prescribed: mass_density (kg/m^3), prescribed_velocity (m/s, two components), pressure (Pa)."""

    mass_density: float
    prescribed_velocity: tuple
    pressure: float

    def __post_init__(self):
        object.__setattr__(self, "mass_density", _number(self.mass_density, "SupersonicInflow.mass_density"))
        object.__setattr__(self, "prescribed_velocity",
                           tuple(_vector(self.prescribed_velocity, "SupersonicInflow.prescribed_velocity")))
        object.__setattr__(self, "pressure", _number(self.pressure, "SupersonicInflow.pressure"))


@dataclass(frozen=True)
class SupersonicOutflow:
    """Every quantity extrapolated from inside (the ghost is the boundary cell's average)."""


@dataclass(frozen=True, kw_only=True)
class SubsonicInflow:
    """Total pressure (Pa), total temperature (K) and the inflow direction (a vector, normalized here)."""

    total_pressure: float
    total_temperature: float
    flow_direction: tuple

    def __post_init__(self):
        object.__setattr__(self, "total_pressure", _number(self.total_pressure, "SubsonicInflow.total_pressure"))
        object.__setattr__(self, "total_temperature",
                           _number(self.total_temperature, "SubsonicInflow.total_temperature"))
        d = _vector(self.flow_direction, "SubsonicInflow.flow_direction")
        if np.linalg.norm(d) == 0:
            raise ValueError("SubsonicInflow.flow_direction must be nonzero")
        object.__setattr__(self, "flow_direction", tuple(d / np.linalg.norm(d)))


@dataclass(frozen=True, kw_only=True)
class SubsonicVelocityInflow:
    """A subsonic inflow with the velocity (m/s, two components) and the temperature (K) given; the pressure comes
    from inside, along the outgoing acoustic invariant with the inside entropy, and the density from the pressure
    and the given temperature. The velocity must point into the domain with a subsonic normal part."""

    prescribed_velocity: tuple
    prescribed_temperature: float

    def __post_init__(self):
        object.__setattr__(self, "prescribed_velocity",
                           tuple(_vector(self.prescribed_velocity, "SubsonicVelocityInflow.prescribed_velocity")))
        object.__setattr__(self, "prescribed_temperature",
                           _number(self.prescribed_temperature, "SubsonicVelocityInflow.prescribed_temperature"))


@dataclass(frozen=True, kw_only=True)
class SubsonicMassFluxInflow:
    """A subsonic inflow with the mass flux into the domain (kg/(m^2 s), rho times the inward normal speed), the
    flow direction (a vector, normalized here) and the temperature (K) given; the pressure and the speed come from
    the outgoing acoustic invariant with the inside entropy together with the mass flux."""

    mass_flux: float
    flow_direction: tuple
    prescribed_temperature: float

    def __post_init__(self):
        object.__setattr__(self, "mass_flux", _number(self.mass_flux, "SubsonicMassFluxInflow.mass_flux"))
        d = _vector(self.flow_direction, "SubsonicMassFluxInflow.flow_direction")
        if np.linalg.norm(d) == 0:
            raise ValueError("SubsonicMassFluxInflow.flow_direction must be nonzero")
        object.__setattr__(self, "flow_direction", tuple(d / np.linalg.norm(d)))
        object.__setattr__(self, "prescribed_temperature",
                           _number(self.prescribed_temperature, "SubsonicMassFluxInflow.prescribed_temperature"))


@dataclass(frozen=True, kw_only=True)
class SubsonicOutflow:
    """The static pressure (Pa) prescribed."""

    pressure: float

    def __post_init__(self):
        object.__setattr__(self, "pressure", _number(self.pressure, "SubsonicOutflow.pressure"))


@dataclass(frozen=True)
class SlipWall:
    """Zero normal velocity (an inviscid wall; no viscous flux through it)."""


@dataclass(frozen=True, kw_only=True)
class NoSlipWall:
    """A no-slip wall for a viscous solve: ``prescribed_velocity`` (m/s, two components, along the wall; None: at
    rest) and ``prescribed_temperature`` (K; None: adiabatic, zero heat flux)."""

    prescribed_velocity: tuple = None
    prescribed_temperature: float = None

    def __post_init__(self):
        if self.prescribed_velocity is not None:
            object.__setattr__(self, "prescribed_velocity",
                               tuple(_vector(self.prescribed_velocity, "NoSlipWall.prescribed_velocity")))
        if self.prescribed_temperature is not None:
            object.__setattr__(self, "prescribed_temperature",
                               _number(self.prescribed_temperature, "NoSlipWall.prescribed_temperature"))


@dataclass(frozen=True, kw_only=True)
class ConstantTransport:
    """Constant dynamic_viscosity (Pa s) and thermal_conductivity (W/(m K))."""

    dynamic_viscosity: float
    thermal_conductivity: float

    def __post_init__(self):
        object.__setattr__(self, "dynamic_viscosity", _number(self.dynamic_viscosity, "dynamic_viscosity"))
        object.__setattr__(self, "thermal_conductivity", _number(self.thermal_conductivity, "thermal_conductivity"))


@dataclass(frozen=True, kw_only=True)
class SutherlandTransport:
    """Sutherland's law mu = mu_ref (T/T_ref)^(3/2) (T_ref + S)/(T + S) with the user's coefficients
    (reference_dynamic_viscosity Pa s, reference_temperature K, sutherland_temperature S K) and k = mu c_p / Pr.
    No default values: give coefficients with their source."""

    reference_dynamic_viscosity: float
    reference_temperature: float
    sutherland_temperature: float
    prandtl_number: float

    def __post_init__(self):
        for name in ("reference_dynamic_viscosity", "reference_temperature", "sutherland_temperature",
                     "prandtl_number"):
            object.__setattr__(self, name, _number(getattr(self, name), name))


def _coefficients(model, temperature, cp):
    """(mu, k) of a ConstantTransport or SutherlandTransport at the temperatures (K), with c_p (J/(kg K))."""
    if isinstance(model, ConstantTransport):
        return np.full_like(temperature, model.dynamic_viscosity), np.full_like(temperature, model.thermal_conductivity)
    t_ref, s_ = model.reference_temperature, model.sutherland_temperature
    mu = model.reference_dynamic_viscosity * (temperature / t_ref) ** 1.5 * (t_ref + s_) / (temperature + s_)
    return mu, mu * cp / model.prandtl_number


@dataclass(frozen=True, kw_only=True)
class Periodic:
    """``tags`` = (first, second): the edges of tag ``first`` moved by ``translation`` (m) are the edges of tag
    ``second``. Give the same condition under both tags."""

    tags: tuple
    translation: tuple

    def __post_init__(self):
        refuse_text("Periodic.translation", self.translation)
        if (not isinstance(self.tags, (tuple, list)) or len(self.tags) != 2
                or not all(isinstance(t, str) for t in self.tags)):
            raise TypeError("Periodic.tags must be two boundary-edge tags (str)")
        if self.tags[0] == self.tags[1]:
            raise ValueError("Periodic needs two different tags")
        object.__setattr__(self, "tags", tuple(self.tags))
        object.__setattr__(self, "translation", tuple(_vector(self.translation, "Periodic.translation")))

    @property
    def first(self):
        return self.tags[0]

    @property
    def second(self):
        return self.tags[1]


_CONDITIONS = (SupersonicInflow, SupersonicOutflow, SubsonicInflow, SubsonicVelocityInflow, SubsonicMassFluxInflow,
               SubsonicOutflow, SlipWall, NoSlipWall, Periodic)
_INLETS = (SubsonicVelocityInflow, SubsonicMassFluxInflow)
_TRANSPORT = (ConstantTransport, SutherlandTransport)


class _InletVacuum(Exception):
    """Raised inside a step when a SubsonicVelocityInflow ghost would have a pressure <= 0 (``kind`` "vacuum"), or
    no subsonic SubsonicMassFluxInflow state carries the given mass flux ("supersonic")."""

    def __init__(self, tag, cell, condition, kind="vacuum"):
        super().__init__(tag)
        self.tag, self.cell, self.condition, self.kind = tag, cell, condition, kind


class CompressibleFlowPositivityError(ValueError):
    """A cell average reached density or pressure <= 0. Attributes: ``time`` (s, the start of the step), ``step``
    (its index), ``stage`` (the Runge-Kutta stage, 1-3), ``centroid`` (m, the first such cell's centroid) and
    ``quantity`` ("density" or "pressure")."""


class CompressibleFlowCollapseError(ValueError):
    """The computed flow holds gas that the initial state and the inflows cannot make. ``time`` (s) is that of the state,
    ``since`` (s) when it began, ``centroid`` (m) the worst cell, ``quantity`` "entropy" or "total enthalpy"."""


#: gas whose entropy p/rho^gamma is below this part of the lowest that the initial state and the inflows give has broken up
#: (an inviscid flow only raises the entropy of its gas; started blasts and corners undershoot it by up to a factor of 5 in single cells)
_ENTROPY_FLOOR = 0.2
#: gas whose total enthalpy is above this many times the largest given has broken up, where the given pressures, a stream's rho u^2
#: included, differ by less than _MILD: then no strong pressure wave raises it
_ENTHALPY_CEILING, _MILD = 3.0, 4.0
#: a lower ceiling for a larger part of the mass (_WARM_MASS): a flow that broke up and calmed down keeps much gas between the two
_WARM_CEILING, _WARM_MASS = 2.0, 1e-2
#: the part of the mass from which either counts: single cells at a sharp corner or next to a vacuum hold less
_BROKEN_MASS = 1e-3


class _Limits:
    """What the initial state and the inflows allow an inviscid flow: the least entropy and the largest total enthalpy."""

    def __init__(self, geo, boundary, gas, U):
        self.g, self.geo, self.boundary = gas.heat_capacity_ratio, geo, boundary
        g, R = self.g, gas.specific_gas_constant
        rho, u, v, p = _primitive(U, g)
        entropy, enthalpy = [np.min(p / rho ** g)], [np.max(g / (g - 1.0) * p / rho + 0.5 * (u * u + v * v))]
        pressures = [p.min(), (p + rho * (u * u + v * v)).max()]         # what a stream presses with where it is stopped
        self.known = True
        for _idx, cond, _tag in boundary.groups:
            if isinstance(cond, SupersonicInflow):
                entropy.append(cond.pressure / cond.mass_density ** g)
                enthalpy.append(g / (g - 1.0) * cond.pressure / cond.mass_density
                                + 0.5 * float(np.sum(np.square(cond.prescribed_velocity))))
                pressures += [cond.pressure,
                              cond.pressure + cond.mass_density * float(np.sum(np.square(cond.prescribed_velocity)))]
            elif isinstance(cond, SubsonicInflow):
                entropy.append(cond.total_pressure ** (1.0 - g) * (R * cond.total_temperature) ** g)
                enthalpy.append(g / (g - 1.0) * R * cond.total_temperature)
                pressures.append(cond.total_pressure)
            elif isinstance(cond, SubsonicOutflow):
                pressures.append(cond.pressure)
            elif isinstance(cond, (SubsonicVelocityInflow, SubsonicMassFluxInflow)):
                self.known = False                            # the entropy that enters follows the pressure inside
        self.entropy, self.enthalpy = min(entropy), max(enthalpy)
        self.mild = max(pressures) < _MILD * min(pressures)
        self.since = {}
        self.first = None                                             # (t, quantity) of the first broken state seen

    def broken(self, U, t):
        """{quantity: (cells beyond the limit, how far each cell is beyond it)} of the state at ``t``; remembers since when."""
        g = self.g
        rho, u, v, p = _primitive(U, g)
        mass = rho * self.geo.area
        found = {}
        judged = [("entropy", self.entropy * rho ** g / p, ((1.0 / _ENTROPY_FLOOR, _BROKEN_MASS),))]
        if self.mild:
            judged.append(("total enthalpy", (g / (g - 1.0) * p / rho + 0.5 * (u * u + v * v)) / self.enthalpy,
                           ((_ENTHALPY_CEILING, _BROKEN_MASS), (_WARM_CEILING, _WARM_MASS))))
        for name, beyond, rules in judged:
            for limit, part in rules:
                cells = beyond > limit
                if cells.any() and mass[cells].sum() > part * mass.sum():
                    found[name] = cells, beyond
                    self.since.setdefault(name, t)
                    if self.first is None:
                        self.first = (float(t), name)
                    break
            else:
                self.since.pop(name, None)
        return found

    def refuse(self, U, t, cause=lambda: ""):
        """CompressibleFlowCollapseError when the state at ``t``, which would be returned, has broken up. ``cause()``: the
        words for a SupersonicInflow that this state no longer fits, or an empty text."""
        found = self.broken(U, t)
        if not found:
            return
        name = min(found, key=self.since.get)
        cells, beyond = found[name]
        worst, since = int(np.argmax(beyond)), self.since[name]
        rho, u, v, p = _primitive(U, self.g)
        x, y = self.geo.centroid[worst]
        what = (f"the entropy p/rho^gamma of the gas is down to {1.0 / beyond[worst]:.2g} of the lowest that the initial state and the inflows "
                "give, and an inviscid flow cannot lower it" if name == "entropy" else
                f"the total enthalpy of the gas is up to {beyond[worst]:.3g} times the largest that the initial state and the inflows give, and no "
                "pressure given is high enough to raise it so")
        entered = [tag for tag, n in self.boundary.outflow_backflow_by_tag.items() if n]
        reached = cause()
        advice = (f" {reached}" if reached else
                  f" Gas has entered through the SubsonicOutflow {', '.join(map(repr, entered))}, which fixes its pressure alone: move that "
                  "boundary further from the bodies and their wakes, or give it a pressure at which the gas leaves everywhere."
                  if entered else " Check the outflow conditions and the initial state, and try a finer mesh or a smaller Courant number.")
        error = CompressibleFlowCollapseError(
            f"the computed flow has broken up and is no answer: at t = {t:.6g} s {what}. It began at t = {since:.6g} s; the worst cell is at "
            f"({x:.6g}, {y:.6g}) m, at Mach {np.sqrt((u[worst] ** 2 + v[worst] ** 2) * rho[worst] / (self.g * p[worst])):.3g} and {p[worst]:.4g} Pa, and "
            f"{int(cells.sum())} of the {len(cells)} cells are so.{advice}")
        error.time, error.since, error.centroid, error.quantity = t, since, (float(x), float(y)), name
        raise error


def _positivity_error(time, step, stage, centroid, quantity, cause=""):
    advice = cause or "Lower courant_number or refine the mesh."
    error = CompressibleFlowPositivityError(
        f"{quantity} <= 0 in the cell at ({centroid[0]:.6g}, {centroid[1]:.6g}) m after stage {stage} of step "
        f"{step} (t = {time:.6g} s); the solve stops instead of clipping. {advice}")
    error.time, error.step, error.stage, error.centroid, error.quantity = time, step, stage, centroid, quantity
    error.cause = cause
    return error


def _net_inflow(groups, step_times, mass_flows, start, end, scale):
    """``{tag: inflow}`` of each SubsonicOutflow through which gas flows in on the whole over the last tenth of the
    run, (end - (end - start)/10, end]: the mean of each step's mass flow weighted by the step's length (steps are
    not equal, and a mean over steps weights the short ones as the long), where it enters by more than
    ``scale[tag]`` (the same 1e-3 of the sound speed that counts an entering edge, as a mass flow: 1e-3 times the sum
    of rho c times the edge's area over the tag's edges)."""
    t = np.asarray(step_times, dtype=float)
    if not len(t):
        return {}
    dt = np.diff(np.concatenate([[start], t]))
    inside = t > end - 0.1 * (end - start)
    weight = dt[inside]
    if weight.sum() <= 0:
        return {}
    flows = np.asarray(mass_flows, dtype=float).reshape(len(t), len(groups))[inside]
    entering = {}
    for k, (_idx, cond, tag) in enumerate(groups):
        if isinstance(cond, SubsonicOutflow):
            mean = float(weight @ flows[:, k] / weight.sum())
            if -mean > scale[tag]:
                entering[tag] = -mean
    return entering


def _outflow_entry_mach(geo, U, g, groups):
    """``{tag: Mach}``: the fastest inward normal Mach number -u_n/c of the gas in the cells next to each
    SubsonicOutflow (cell values, not the limited edge values)."""
    found = {}
    for idx, cond, tag in groups:
        if isinstance(cond, SubsonicOutflow):
            rho, u, v, p = _primitive(U[geo.b_cell[idx]], g)
            un = u * geo.b_n[idx, 0] + v * geo.b_n[idx, 1]
            found[tag] = float(np.max(-un / np.sqrt(g * p / rho)))
    return found


def _supersonic_entry(step_times, entry, start, end, entering):
    """``{tag: (share, fastest Mach)}`` of each outflow in ``entering`` (from ``_net_inflow``) whose gas next to it
    entered at Mach 1 or faster for at least half of the last tenth of the run, the share of time weighted by the
    steps' lengths as in ``_net_inflow``. Entering faster than sound, all four characteristics enter and the outflow
    gives one of them (its pressure): the answer is then not determined by the boundary."""
    t = np.asarray(step_times, dtype=float)
    if not len(t) or not entering:
        return {}
    dt = np.diff(np.concatenate([[start], t]))
    inside = t > end - 0.1 * (end - start)
    weight = dt[inside]
    if weight.sum() <= 0:
        return {}
    found = {}
    for tag in entering:
        mach = np.array([e.get(tag, 0.0) for e in entry], dtype=float)[inside]
        share = float(weight @ (mach >= 1.0) / weight.sum())
        if share >= 0.5:
            found[tag] = (share, float(mach.max()))
    return found


def _outflow_scale(geo, U, g, groups):
    """``{tag: 1e-3 sum(rho c area)}`` over each SubsonicOutflow's edges, in the cells next to them at the end."""
    rho, _u, _v, p = _primitive(U, g)
    impedance = np.sqrt(g * p * rho)
    return {tag: _ENTERING * float(np.sum(impedance[geo.b_cell[idx]] * geo.b_area[idx]))
            for idx, cond, tag in groups if isinstance(cond, SubsonicOutflow)}


#: what to do when gas enters through a SubsonicOutflow, most reliable first
_OUTFLOW_ADVICE = ("move the outflow further away, or make that boundary an inflow; or give a pressure at which the "
                   "gas leaves (where a supersonic flow reaches it, a pressure above the normal-shock pressure drives "
                   "a shock upstream, and the gas behind that shock still leaves only below the pressure that brings "
                   "it to rest; below the normal-shock pressure the pressure has no effect)")


def _judge_broken_run(first, entering, end, unit="kg/(s m)", cause=lambda: ""):
    """A run whose state was found broken up at some step (``first``: its time and quantity) and is not at the end.
    With gas flowing in on the whole through a SubsonicOutflow over the last tenth of the run (``entering``, from
    ``_net_inflow``), it is no answer: that outflow fixes only the pressure, so what enters is not determined, and a
    smaller step gives another answer or a refusal (a Mach 2 duct held at 20 times its inflow pressure: an exit
    pressure within 4 to 9 % of the given one at three steps, a refusal at a fourth). Otherwise the run returns with
    a warning that names the time and the rule."""
    when, quantity = first
    if entering:
        tags = ", ".join(f"{tag!r} ({inflow:.3g} {unit} in)" for tag, inflow in entering.items())
        error = CompressibleFlowCollapseError(
            f"the computed flow broke up at t = {when:.6g} s (its {quantity} left what the initial state and the inflows "
            f"give) and over the last tenth of the run gas flows in through the SubsonicOutflow {tags}: such an outflow "
            "fixes only the pressure, so the gas that enters is not determined and a smaller step gives another answer "
            "or a refusal; this one is no answer." + (f" {cause()}" if cause() else
                                                      f" {_OUTFLOW_ADVICE[0].upper()}{_OUTFLOW_ADVICE[1:]}"))
        error.time, error.since, error.centroid, error.quantity = end, when, None, quantity
        error.cause = cause()
        raise error
    warnings.warn(f"the computed flow was found broken up at t = {when:.6g} s by the {quantity} rule and is not at the "
                  "end; solve again with smaller steps (courant_number) and compare", RuntimeWarning, stacklevel=3)


@dataclass(frozen=True, eq=False)
class CompressibleFlow2DResult(ResultSurface):
    """A 2D compressible flow, per metre of depth.

    time (K,) s; cell_centroids (T, 2) m; density (K, T) kg/m^3, velocity (K, T, 2) m/s, pressure (K, T) Pa,
    temperature (K, T) K and mach_number (K, T) per triangle; density_residual (S,) kg/(m^3 s): the area-weighted
    RMS of d(rho)/dt at the start of each step; first_order_cell_stages: cell-stages whose gradients were set to
    zero because a reconstructed state was not positive; first_order_cells: cells whose least-squares normal matrix
    is singular (always first order); extrapolated_inflow_edge_stages: boundary edge-stages at a SupersonicOutflow
    whose boundary cell's velocity points inward by more than 1e-3 of its sound speed (gas entering through an
    extrapolation, not exact on triangles; 0 in a correct use); clipped_inflow_edge_stages: SubsonicInflow edge-
    stages whose inflow speed or discriminant was clipped at 0 (the gas inside pushing outward);
    ignored_outflow_pressure_edge_stages: SubsonicOutflow edge-stages left supersonic because the given pressure was
    not above the normal-shock pressure of the state inside (the pressure has no effect there; warned with the tag);
    outflow_backflow_edge_stages: SubsonicOutflow edge-stages whose inside state moves inward by more than 1e-3 of
    its sound speed (gas entering through an outflow; 0 in a correct use); shocked_inflow_edge_stages:
    SupersonicInflow edge-stages whose prescribed state enters at a normal Mach number >= 1 while the reconstructed
    state inside does not (a shock reached the inflow; 0 in a correct use), and shocked_inflow_edges_at_end_by_tag:
    {tag: (edges failing that test in the final state, from the cell next to each edge; edges the prescribed state
    enters supersonically)}; front_stagnation_by_tag: {SlipWall tag: (status, the
    stagnation pressure over Rayleigh's pitot pressure of the inflow minus 1 at the cell furthest from it, or None,
    the stagnation cells, their pressures over the pitot pressure, what each cell is, {"elements_across": the judged
    faces' width in their elements, "element": their element size in m, "unresolved": True when a wall in scope was
    not judged because the shock before it is not resolved or an oblique shock came first})}, for walls that a single supersonic stream meets
    head on (status "judged", or why not: a body on the line upstream, a shock before the normal one, several inflow
    states); disturbed_inflow_by_tag: {SupersonicInflow tag:
    (disturbed edges at the end, edges, the midpoint of the most upstream disturbed edge or None, the largest
    pressure ratio)}, an edge being disturbed when the cell next to it has a pressure differing from the prescribed one
    by a ratio above 1.2 (a shock or an expansion reached it); outflow_net_inflow_by_tag: {SubsonicOutflow tag:
    kg/(s m)} of the outflows through which gas flows in on the whole over the last tenth of the run (the mean
    weighted by the steps' lengths, by more than 1e-3 of rho c times the tag's length in the cells next to it at the
    end): such an answer is not determined; misuse_edge_stages_by_tag: the same five
    counts per boundary tag, {count name: {tag: edge-stages}} (tags with none left out; the totals are the fields above);
    misuse_edge_stages_by_tag_at_times: the same, cumulative from the start, at each instant of ``time``;
    misuse_last_time_by_tag: {count name: {tag: t}}, the end time (s) of the last step in which each count grew there;
    step_time (S,) s: the time at the end of each step; step_signal_speed (S,) m/s: the largest |u| + c at its start; boundary_mass_flow_per_depth (S, B) kg/(s m) and
    boundary_pressure_integral_per_depth (S, B) N/m: the same weighting of the integral over each tag of the
    pressure of the cell next to each edge; boundary_force_per_depth (S, B, 2) N/m: per step and boundary tag, the SSP-RK3-weighted mass and momentum flux out
    through the tag (sum dt * force = boundary_impulse_per_depth; sum dt * mass flow = the mass that left);
    its sound speed (gas entering through an outflow; 0 in a correct use);
    velocity_inflow_backflow_edge_stages: SubsonicVelocityInflow and SubsonicMassFluxInflow edge-stages whose inside
    state moves outward, toward the inlet, by more than 1e-3 of its sound speed (gas leaving through the inlet, or
    a start-up overshoot of a strong expansion there; 0 in a correct use);
    boundary_impulse_per_depth (B, 2) N s/m: the momentum the gas passed out through each boundary tag of
    ``boundary_tags`` (B,) over the run, per metre of depth (on a slip wall the time integral of the pressure force
    on it); for a viscous solve, per NoSlipWall edge at wall_edge_midpoints (W, 2) m: wall_traction (K, W, 2) Pa,
    the force per area of the gas on the wall (pressure and viscous), wall_shear_stress (K, W) Pa, mu du_t/dn into
    the gas along t = (-n_y, n_x) of the outward normal n, and inward_heat_flux (K, W) W/m^2 from the wall into the
    gas. Arrays are read-only.
    """

    time: np.ndarray
    cell_centroids: np.ndarray
    density: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    temperature: np.ndarray
    mach_number: np.ndarray
    density_residual: np.ndarray
    boundary_impulse_per_depth: np.ndarray
    wall_edge_midpoints: np.ndarray
    wall_traction: np.ndarray
    wall_shear_stress: np.ndarray
    inward_heat_flux: np.ndarray
    boundary_tags: tuple
    step_count: int
    first_order_cell_stages: int
    first_order_cells: int
    extrapolated_inflow_edge_stages: int
    clipped_inflow_edge_stages: int
    ignored_outflow_pressure_edge_stages: int
    outflow_backflow_edge_stages: int
    misuse_edge_stages_by_tag: Mapping
    misuse_edge_stages_by_tag_at_times: tuple
    velocity_inflow_backflow_edge_stages: int
    step_time: np.ndarray = None
    step_signal_speed: np.ndarray = None
    boundary_mass_flow_per_depth: np.ndarray = None
    boundary_force_per_depth: np.ndarray = None
    boundary_pressure_integral_per_depth: np.ndarray = None
    misuse_last_time_by_tag: Mapping = None
    shocked_inflow_edge_stages: int = 0
    shocked_inflow_edges_at_end_by_tag: Mapping = None
    front_stagnation_by_tag: Mapping = None
    disturbed_inflow_by_tag: Mapping = None
    outflow_net_inflow_by_tag: Mapping = None

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "fields"
    UNITS = MappingProxyType({"time": "s", "cell_centroids": "m", "density": "kg/m^3", "velocity": "m/s",
                              "pressure": "Pa", "temperature": "K", "mach_number": "1",
                              "density_residual": "kg/(m^3 s)", "boundary_impulse_per_depth": "N s/m",
                              "wall_edge_midpoints": "m", "wall_traction": "Pa", "wall_shear_stress": "Pa",
                              "inward_heat_flux": "W/m^2", "step_time": "s", "step_signal_speed": "m/s",
                              "boundary_mass_flow_per_depth": "kg/(s m)", "boundary_force_per_depth": "N/m",
                              "boundary_pressure_integral_per_depth": "N/m"})


@dataclass(frozen=True, eq=False)
class CompressibleFlowAxisymmetricResult(ResultSurface):
    """An axisymmetric compressible flow in (r, z) = (x, y), no swirl; totals over the full revolution.

    The fields of CompressibleFlow2DResult, with cell_centroids (T, 2) = (r, z) and velocity (K, T, 2) = (u_r, u_z),
    except boundary_impulse (B, 2) N s in place of boundary_impulse_per_depth: the momentum passed out through each
    tag over the run, integrated over the revolution (its r component is zero: the radial momentum flux cancels
    over a full turn). density_residual (S,) is the volume-weighted RMS of d(rho)/dt. The per-step records are
    totals over the revolution: boundary_mass_flow (S, B) kg/s, boundary_force (S, B, 2) N (its r component zero)
    and boundary_pressure_integral (S, B) N, in place of the per-depth records; step_time, step_signal_speed and
    misuse_last_time_by_tag as in CompressibleFlow2DResult; outflow_net_inflow_by_tag in kg/s over the revolution.
    Arrays are read-only.
    """

    time: np.ndarray
    cell_centroids: np.ndarray
    density: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    temperature: np.ndarray
    mach_number: np.ndarray
    density_residual: np.ndarray
    boundary_impulse: np.ndarray
    boundary_tags: tuple
    step_count: int
    first_order_cell_stages: int
    first_order_cells: int
    extrapolated_inflow_edge_stages: int
    clipped_inflow_edge_stages: int
    ignored_outflow_pressure_edge_stages: int
    outflow_backflow_edge_stages: int
    misuse_edge_stages_by_tag: Mapping
    misuse_edge_stages_by_tag_at_times: tuple
    velocity_inflow_backflow_edge_stages: int
    step_time: np.ndarray = None
    step_signal_speed: np.ndarray = None
    boundary_mass_flow: np.ndarray = None
    boundary_force: np.ndarray = None
    boundary_pressure_integral: np.ndarray = None
    misuse_last_time_by_tag: Mapping = None
    shocked_inflow_edge_stages: int = 0
    shocked_inflow_edges_at_end_by_tag: Mapping = None
    front_stagnation_by_tag: Mapping = None
    disturbed_inflow_by_tag: Mapping = None
    outflow_net_inflow_by_tag: Mapping = None

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "fields"
    UNITS = MappingProxyType({"time": "s", "cell_centroids": "m", "density": "kg/m^3", "velocity": "m/s",
                              "pressure": "Pa", "temperature": "K", "mach_number": "1",
                              "density_residual": "kg/(m^3 s)", "boundary_impulse": "N s",
                              "step_time": "s", "step_signal_speed": "m/s", "boundary_mass_flow": "kg/s",
                              "boundary_force": "N", "boundary_pressure_integral": "N"})


# ----------------------------------------------------------------------------------------------- geometry

class _Geometry:
    """Cells, faces (interior, periodic and boundary) and the least-squares stencil of a triangle mesh."""

    def __init__(self, mesh, conditions, axisymmetric=False):
        p, t, area, _, _, _ = triangle_geometry(mesh)
        self.nodes, self.tris, self.area = p, t, area
        self.axisymmetric = axisymmetric
        q = p[t]
        self.centroid = q.mean(axis=1)
        perimeter = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).sum(axis=1)
        self.inscribed = 2.0 * area / perimeter                                   # inscribed radius
        self.ref_length = float(np.sqrt(area.sum()))
        edges, counts, slots = edge_table(t, len(p))
        first = np.concatenate([[0], np.cumsum(counts)[:-1]])
        own = slots[first]                                                         # flat slot of the first owner
        cell_l, local = own // 3, own % 3
        a, b = t[cell_l, local], t[cell_l, (local + 1) % 3]                       # CCW in the owner
        d = p[b] - p[a]
        length = np.linalg.norm(d, axis=1)
        normal = np.column_stack([d[:, 1], -d[:, 0]]) / length[:, None]           # outward of the owner
        mid = 0.5 * (p[a] + p[b])
        interior = counts == 2
        cell_r = np.full(len(edges), -1)
        cell_r[interior] = slots[first[interior] + 1] // 3
        local_r = np.full(len(edges), -1)
        local_r[interior] = slots[first[interior] + 1] % 3
        # boundary edges and their tags
        bnd = np.flatnonzero(~interior)
        key = lambda e: np.minimum(e[:, 0], e[:, 1]).astype(np.int64) * len(p) + np.maximum(e[:, 0], e[:, 1])
        bkeys = key(edges[bnd])
        tag_of = np.full(len(bnd), -1)
        # (r, z) = (x, y): boundary edges on the axis r = 0 carry no flux (their face area r ds is zero) and take no
        # condition
        scale = float(np.ptp(p, axis=0).max())
        on_axis = np.zeros(len(bnd), dtype=bool)
        if axisymmetric:
            if np.any(p[:, 0] < -1e-12 * scale):
                raise ValueError("an axisymmetric mesh lies in r = x >= 0; some nodes have x < 0")
            if np.any(np.all(np.abs(p[t, 0]) <= 1e-12 * scale, axis=1)):
                raise ValueError("an axisymmetric mesh has a triangle with all three vertices on the axis r = 0")
            on_axis = np.all(np.abs(p[edges[bnd], 0]) <= 1e-12 * scale, axis=1)
        tags = list(conditions)
        tagged = mesh.boundary_edges or {}
        for k, tag in enumerate(tags):
            if tag not in tagged or not len(tagged[tag]):
                raise ValueError(f"boundary_conditions: unknown or empty boundary-edge tag {tag!r}")
            pos = np.searchsorted(bkeys, key(np.asarray(tagged[tag]).reshape(-1, 2)))
            pos = np.minimum(pos, len(bkeys) - 1)
            if np.any(bkeys[pos] != key(np.asarray(tagged[tag]).reshape(-1, 2))):
                raise ValueError(f"boundary_conditions: tag {tag!r} holds edges that are not on the mesh boundary")
            if np.any(tag_of[pos] >= 0):
                raise ValueError(f"boundary_conditions: an edge of tag {tag!r} already has a condition")
            if np.any(on_axis[pos]):
                raise ValueError(f"boundary_conditions: tag {tag!r} holds edges on the symmetry axis r = 0, which take "
                                 "no condition in an axisymmetric solve")
            tag_of[pos] = k
        if np.any((tag_of < 0) & ~on_axis):
            raise ValueError(f"{int(np.sum((tag_of < 0) & ~on_axis))} boundary edges have no condition; tag every boundary edge "
                             "and give each tag a condition")
        # periodic pairs become two-sided faces
        links = []                                                                 # (a, b, s): x_a + s = x_b
        pairs_done, face_extra = set(), []
        periodic_edge = np.zeros(len(bnd), dtype=bool)
        for k, tag in enumerate(tags):
            cond = conditions[tag]
            if not isinstance(cond, Periodic):
                continue
            pair = (cond.first, cond.second)
            if pair in pairs_done:
                continue
            pairs_done.add(pair)
            for name in pair:
                if name not in conditions or conditions[name] != cond:
                    raise ValueError(f"Periodic({cond.first!r}, {cond.second!r}) must be given for both tags")
            ka, kb = tags.index(cond.first), tags.index(cond.second)
            ea, eb = np.flatnonzero(tag_of == ka), np.flatnonzero(tag_of == kb)
            shift = np.asarray(cond.translation)
            if len(ea) != len(eb):
                raise ValueError(f"Periodic({cond.first!r}, {cond.second!r}): the tags have {len(ea)} and {len(eb)} edges")
            ma, mb = mid[bnd[ea]] + shift, mid[bnd[eb]]
            match = _match(ma, mb, length[bnd[ea]])
            if match is None:
                raise ValueError(f"Periodic({cond.first!r}, {cond.second!r}): the edges do not match under the "
                                 "translation (to 1e-9 of the edge length)")
            ia, ib = bnd[ea], bnd[eb[match]]
            face_extra.append((ia, ib, shift))
            periodic_edge[ea] = periodic_edge[eb] = True
            na, nb = np.unique(edges[ia].ravel()), np.unique(edges[ib].ravel())
            node_match = _match(p[na] + shift, p[nb], np.full(len(na), length[bnd[ea]].min()))
            if node_match is None:
                raise ValueError(f"Periodic({cond.first!r}, {cond.second!r}): the edge nodes do not match")
            links += [(int(x), int(y), shift) for x, y in zip(na, nb[node_match])]
        self.cell_l, self.cell_r, self.normal, self.length, self.mid = cell_l, cell_r, normal, length, mid
        # faces: interior + periodic (two-sided), boundary (one-sided, non-periodic)
        fi = np.flatnonzero(interior)
        two_l, two_r, two_kl, two_kr = [cell_l[fi]], [cell_r[fi]], [local[fi]], [local_r[fi]]
        two_n, two_len = [normal[fi]], [length[fi]]
        two_shift = [np.zeros((len(fi), 2))]
        for ia, ib, shift in face_extra:
            two_l.append(cell_l[ia]); two_r.append(cell_l[ib])
            two_kl.append(local[ia]); two_kr.append(local[ib])
            two_n.append(normal[ia]); two_len.append(length[ia])
            two_shift.append(np.broadcast_to(-np.asarray(shift, dtype=float), (len(ia), 2)))
        self.f_l, self.f_r = np.concatenate(two_l), np.concatenate(two_r)
        self.f_kl, self.f_kr = np.concatenate(two_kl), np.concatenate(two_kr)
        self.f_n, self.f_len = np.concatenate(two_n), np.concatenate(two_len)
        # the right cell's centroid in the left cell's frame: c_R + f_shift (the translation across a periodic pair)
        self.f_shift = np.concatenate(two_shift)
        keep = ~periodic_edge & ~on_axis
        self.b_edge = bnd[keep]
        self.b_cell, self.b_k = cell_l[self.b_edge], local[self.b_edge]
        self.b_n, self.b_len = normal[self.b_edge], length[self.b_edge]
        self.b_mid = mid[self.b_edge]
        self.b_tag = tag_of[keep]
        self.tags = tags
        # per-cell vectors from the centroid to the midpoints of its local edges k (vertices k, k + 1)
        self.r_cell = 0.5 * (q + np.roll(q, -1, axis=1)) - self.centroid[:, None, :]          # (T, 3, 2)
        # face areas and cell volumes: planar per metre of depth; axisymmetric per radian, r ds at the edge midpoint
        # and r_centroid A (both exact on straight-sided triangles)
        if axisymmetric:
            at = p[a] if INJECT["axis_face_at_vertex"] else mid                 # the injection: r at a vertex
            f_mid_r = np.concatenate([at[fi, 0]] + [at[ia, 0] for ia, _ib, _s in face_extra])
            self.f_area, self.b_area = self.f_len * f_mid_r, self.b_len * at[self.b_edge, 0]
            self.volume = area if INJECT["axis_planar_volume"] else area * self.centroid[:, 0]
        else:
            self.f_area, self.b_area, self.volume = self.f_len, self.b_len, area
        ncell, nf, nb = len(t), len(self.f_l), len(self.b_cell)
        # flux sums: dU = -(1/A) (sum over faces of +-F.n |e|)
        rows = np.concatenate([self.f_l, self.f_r])
        self.face_sum = sp.csr_matrix((np.concatenate([-np.ones(nf), np.ones(nf)]),
                                       (rows, np.concatenate([np.arange(nf), np.arange(nf)]))), shape=(ncell, nf))
        self.face_touch = sp.csr_matrix((np.ones(2 * nf), (rows, np.concatenate([np.arange(nf)] * 2))),
                                        shape=(ncell, nf))
        self.bnd_sum = sp.csr_matrix((-np.ones(nb), (self.b_cell, np.arange(nb))), shape=(ncell, nb))
        self.bnd_touch = sp.csr_matrix((np.ones(nb), (self.b_cell, np.arange(nb))), shape=(ncell, nb))
        self._stencil(links)

    def _stencil(self, links):
        """Vertex-neighbour least-squares stencil: pairs (i, j) and the centroid of j in i's frame.

        Periodic node pairs x_a + s = x_b join nodes into classes; each node gets an offset o with x + o equal over its
        class, so a cell j sharing a class vertex with cell i sits at c_j + o_j - o_i in i's frame.
        """
        t, n = self.tris, len(self.nodes)
        cls = np.arange(n)
        off = np.zeros((n, 2))
        adjacency = {}
        for a, b, s in links:
            adjacency.setdefault(a, []).append((b, -s))                          # x_a + o_a = x_b + o_b: o_b = o_a - s
            adjacency.setdefault(b, []).append((a, s))
        seen = set()
        for start in adjacency:
            if start in seen:
                continue
            seen.add(start)
            queue = [start]
            while queue:
                a = queue.pop()
                for b, s in adjacency[a]:
                    if b not in seen:
                        seen.add(b)
                        cls[b], off[b] = cls[start], off[a] + s
                        queue.append(b)
        inc_cell = np.repeat(np.arange(len(t)), 3)
        inc_node = t.ravel()
        inc_cls, inc_off = cls[inc_node], off[inc_node]
        order = np.argsort(inc_cls, kind="stable")
        inc_cell, inc_cls, inc_off = inc_cell[order], inc_cls[order], inc_off[order]
        # the limiter's bounds over the vertex neighbours: extremes per vertex class, then over a cell's vertices
        v_start = np.flatnonzero(np.r_[True, inc_cls[1:] != inc_cls[:-1]])
        position = np.empty(n, dtype=int)
        position[inc_cls[v_start]] = np.arange(len(v_start))
        # the k-th cell of every vertex that has one, vertices sorted by the number of their cells
        count = np.diff(np.r_[v_start, len(inc_cls)])
        by_count = np.argsort(-count, kind="stable")
        self.v_layers = [inc_cell[v_start[by_count[:np.count_nonzero(count > k)]] + k] for k in range(count.max())]
        rank = np.empty(len(by_count), dtype=int)
        rank[by_count] = np.arange(len(by_count))
        self.v_of_cell = rank[position[cls[t]]].T                                  # (3, T)
        ii, jj, ss = [], [], []
        for d in range(1, len(inc_cls)):
            same = inc_cls[:-d] == inc_cls[d:]
            if not same.any():
                break
            a, b = np.flatnonzero(same), np.flatnonzero(same) + d
            # centroid of j (incidence b) in i's frame (incidence a): c_j + o_j - o_i
            s = inc_off[b] - inc_off[a]
            ii += [inc_cell[a], inc_cell[b]]
            jj += [inc_cell[b], inc_cell[a]]
            ss += [s, -s]
        ii, jj, ss = np.concatenate(ii), np.concatenate(jj), np.concatenate(ss)
        key = np.column_stack([ii, jj, np.round(ss / self.ref_length, 9)])
        _, uniq = np.unique(key, axis=0, return_index=True)
        ii, jj, ss = ii[uniq], jj[uniq], ss[uniq]
        drop = (ii == jj) & np.all(np.abs(ss) < 1e-12 * self.ref_length, axis=1)
        ii, jj, ss = ii[~drop], jj[~drop], ss[~drop]
        dx = self.centroid[jj] + ss - self.centroid[ii]
        m = np.zeros((len(t), 2, 2))
        np.add.at(m, ii, dx[:, :, None] * dx[:, None, :])
        det = m[:, 0, 0] * m[:, 1, 1] - m[:, 0, 1] ** 2
        tr = m[:, 0, 0] + m[:, 1, 1]
        disc = np.sqrt(np.maximum(tr * tr / 4 - det, 0.0))
        lam_max, lam_min = tr / 2 + disc, tr / 2 - disc
        singular = ~(lam_min > lam_max / _CONDITION)
        inv = np.zeros_like(m)
        ok = ~singular
        inv[ok, 0, 0], inv[ok, 1, 1] = m[ok, 1, 1] / det[ok], m[ok, 0, 0] / det[ok]
        inv[ok, 0, 1] = inv[ok, 1, 0] = -m[ok, 0, 1] / det[ok]
        order = np.lexsort((jj, ii))
        ii, jj, dx = ii[order], jj[order], dx[order]
        self.s_i, self.s_j, self.s_dx = ii, jj, dx
        self.s_start = np.searchsorted(ii, np.arange(len(t)))
        self.lsq_inv, self.singular = inv, singular
        # least-squares right-hand sides as sparse operators: sum_j dx_j (q_j - q_i)
        ncell = len(t)
        self.lsq_ops = []
        for a in range(2):
            m = sp.csr_matrix((dx[:, a], (ii, jj)), shape=(ncell, ncell))
            m = m - sp.diags(np.asarray(m.sum(axis=1)).ravel())
            self.lsq_ops.append(m.tocsr())


# ----------------------------------------------------------------------------------------------- physics

def _match(a, b, length):
    """Index array k with b[k] matching a (row by row) to 1e-9 of ``length``, one to one, or None."""
    if len(a) != len(b):
        return None
    if len(a) == 0:
        return np.empty(0, dtype=int)
    distance, k = cKDTree(b).query(a)
    if np.any(distance > _PERIODIC_MATCH * length) or len(np.unique(k)) != len(k):
        return None
    return np.asarray(k, dtype=int)


def _conserved(rho, u, v, p, g):
    return np.stack([rho, rho * u, rho * v, p / (g - 1.0) + 0.5 * rho * (u * u + v * v)], axis=-1)


def _pressure(rho, u, v, energy, g):
    """p from the total energy per volume of an ideal gas."""
    return (g - 1.0) * (energy - 0.5 * rho * (u * u + v * v))


def _primitive(U, g):
    rho = U[..., 0]
    u, v = U[..., 1] / rho, U[..., 2] / rho
    return rho, u, v, _pressure(rho, u, v, U[..., 3], g)


def _star_speed(num, den):
    """HLLC's contact speed S* (Toro, Spruce and Speares 1994) from its numerator and denominator."""
    return num / den


def _stage_two_weight():
    """The weight of the second SSP-RK3 stage: U2 = 3/4 U + w (U1 + dt L(U1)), w = 1/4 (Shu and Osher)."""
    return 0.25


def _shocked_cells(geo, p, ghost_p):
    """Cells next to a pressure ratio max/min above 1.5 (an interior edge, or a boundary edge with its ghost)."""
    ratio_f = np.maximum(p[geo.f_l], p[geo.f_r]) / np.minimum(p[geo.f_l], p[geo.f_r])
    ratio_b = np.maximum(p[geo.b_cell], ghost_p) / np.minimum(p[geo.b_cell], ghost_p)
    return (geo.face_touch @ (ratio_f > _PRESSURE_RATIO).astype(float)
            + geo.bnd_touch @ (ratio_b > _PRESSURE_RATIO).astype(float)) > 0


def _flux(states_l, states_r, n, g, use_hlle):
    """Numerical flux F . n (per unit edge length) of primitive states (rho, u, v, p) (F, 4) each."""
    rl, ul, vl, pl = states_l.T.copy()
    rr, ur, vr, pr = states_r.T.copy()
    nx, ny = n.T.copy()
    unl, utl = ul * nx + vl * ny, -ul * ny + vl * nx
    unr, utr = ur * nx + vr * ny, -ur * ny + vr * nx
    el = pl / (g - 1.0) + 0.5 * rl * (ul * ul + vl * vl)
    er = pr / (g - 1.0) + 0.5 * rr * (ur * ur + vr * vr)
    cl, cr = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    # Roe averages
    sl_, sr_ = np.sqrt(rl), np.sqrt(rr)
    both = sl_ + sr_
    un_t = (sl_ * unl + sr_ * unr) / both
    ut_t = (sl_ * utl + sr_ * utr) / both
    h_t = (sl_ * ((el + pl) / rl) + sr_ * ((er + pr) / rr)) / both
    c_t = np.sqrt(np.maximum((g - 1.0) * (h_t - 0.5 * (un_t * un_t + ut_t * ut_t)), 1e-300))
    s_l = np.minimum(unl - cl, un_t - c_t)
    s_r = np.maximum(unr + cr, un_t + c_t)
    # HLLC in the rotated frame (normal, tangential momentum). Each edge needs one side of the contact: the flux F
    # there, and F + s (U* - U) unless the whole wave fan leaves across the edge
    ml, mr = rl * unl, rr * unr
    s_star = _star_speed(pr - pl + ml * (s_l - unl) - mr * (s_r - unr), rl * (s_l - unl) - rr * (s_r - unr))
    left = (s_l >= 0) | (s_star >= 0)
    r, un, ut, e, p, s, m = (np.where(left, a, b) for a, b in (
        (rl, rr), (unl, unr), (utl, utr), (el, er), (pl, pr), (s_l, s_r), (ml, mr)))
    f = np.stack([m, m * un + p, m * ut, (e + p) * un])
    behind = s - un
    factor = r * behind / (s - s_star)
    star = np.stack([factor, factor * s_star, factor * ut,
                     factor * (e / r + (s_star - un) * (s_star + p / (r * behind)))])
    star -= np.stack([r, m, r * ut, e])
    star *= s
    star += f
    f = np.where((s_l >= 0) | ~(left | (s_r > 0)), f, star)
    if use_hlle.any():
        k = np.flatnonzero(use_hlle)
        rl, unl, utl, el, pl, s_l = (a[k] for a in (rl, unl, utl, el, pl, s_l))
        rr, unr, utr, er, pr, s_r = (a[k] for a in (rr, unr, utr, er, pr, s_r))
        Ul, Ur = np.stack([rl, rl * unl, rl * utl, el]), np.stack([rr, rr * unr, rr * utr, er])
        Fl = np.stack([rl * unl, rl * unl * unl + pl, rl * unl * utl, (el + pl) * unl])
        Fr = np.stack([rr * unr, rr * unr * unr + pr, rr * unr * utr, (er + pr) * unr])
        hlle = (s_r * Fl - s_l * Fr + (s_l * s_r) * (Ur - Ul)) / (s_r - s_l)
        f[:, k] = np.where(s_l >= 0, Fl, np.where(s_r <= 0, Fr, hlle))
    # back to x, y momentum
    return np.stack([f[0], f[1] * nx - f[2] * ny, f[1] * ny + f[2] * nx, f[3]], axis=1)


def _frozen_counts(by_tag):
    """A read-only copy of per-tag counts, {count name: {tag: edge-stages}}."""
    return MappingProxyType({name: MappingProxyType(dict(sorted(counts.items()))) for name, counts in by_tag.items()})


def _count(by_tag, name, tag, n):
    """Add n edge-stages of the misuse count ``name`` to boundary tag ``tag``."""
    if n:
        by_tag[name][tag] = by_tag[name].get(tag, 0) + n


class _Boundary:
    """Ghost primitive states for the one-sided boundary faces."""

    def __init__(self, geo, conditions, gas):
        self.geo, self.g, self.R = geo, gas.heat_capacity_ratio, gas.specific_gas_constant
        self.groups = []
        for k, tag in enumerate(geo.tags):
            cond = conditions[tag]
            if isinstance(cond, Periodic):
                continue
            idx = np.flatnonzero(geo.b_tag == k)
            if isinstance(cond, SubsonicInflow) and len(idx):
                inward = -(geo.b_n[idx] @ np.asarray(cond.flow_direction, dtype=float))
                if np.any(inward <= 0.0):
                    raise ValueError(f"SubsonicInflow {tag!r}: flow_direction {tuple(cond.flow_direction)} does not "
                                     f"point into the domain at {int(np.sum(inward <= 0.0))} of its {len(idx)} edges")
            if isinstance(cond, SubsonicVelocityInflow) and len(idx):
                ub = np.asarray(cond.prescribed_velocity, dtype=float)
                inward = -(geo.b_n[idx] @ ub)
                if np.any(inward <= 0.0):
                    raise ValueError(f"SubsonicVelocityInflow {tag!r}: prescribed_velocity {tuple(ub)} does not point "
                                     f"into the domain at {int(np.sum(inward <= 0.0))} of its {len(idx)} edges (for a "
                                     "wall use SlipWall or NoSlipWall)")
                c_b = np.sqrt(gas.heat_capacity_ratio * gas.specific_gas_constant * cond.prescribed_temperature)
                if np.any(inward >= c_b):
                    raise ValueError(f"SubsonicVelocityInflow {tag!r}: the normal inflow speed reaches the sound speed "
                                     f"{c_b:.6g} m/s of prescribed_temperature at {int(np.sum(inward >= c_b))} of its "
                                     f"{len(idx)} edges; a supersonic inflow needs the pressure too (use "
                                     "SupersonicInflow)")
            if isinstance(cond, SubsonicMassFluxInflow) and len(idx):
                inward = -(geo.b_n[idx] @ np.asarray(cond.flow_direction, dtype=float))
                if np.any(inward <= 0.0):
                    raise ValueError(f"SubsonicMassFluxInflow {tag!r}: flow_direction {tuple(cond.flow_direction)} "
                                     f"does not point into the domain at {int(np.sum(inward <= 0.0))} of its "
                                     f"{len(idx)} edges")
            if len(idx):
                self.groups.append((idx, cond, tag))
        self.clipped_inflow = 0
        self.shocked_inflow = 0
        self.ignored_outflow_pressure = {}
        self.outflow_backflow = 0
        self.outflow_backflow_by_tag = {}
        self.by_tag = {name: {} for name in _MISUSE_COUNTS}
        self.velocity_backflow = 0
        self.velocity_backflow_by_tag = {}
        self.extrapolated = np.zeros(len(geo.b_tag), dtype=bool)
        for idx, cond, _tag in self.groups:
            if isinstance(cond, SupersonicOutflow):
                self.extrapolated[idx] = True

    def ghost(self, inside, count=False):
        """inside (B, 4) primitive states at the boundary edges, reconstructed from their cells; ``count`` adds the
        edges of this call to the clipped SubsonicInflow count."""
        g, n = self.g, self.geo.b_n
        ghost = np.empty_like(inside)
        for idx, cond, tag in self.groups:
            q = inside[idx]
            nn = n[idx]
            rho, u, v, p = q.T
            if isinstance(cond, SupersonicInflow):
                ghost[idx] = (cond.mass_density, *cond.prescribed_velocity, cond.pressure)
                if count:
                    shocked = int(np.sum(_shocked_inflow(q, nn, cond, g)))
                    self.shocked_inflow += shocked
                    _count(self.by_tag, "shocked_inflow_edge_stages", tag, shocked)
            elif isinstance(cond, SupersonicOutflow):
                ghost[idx] = q
            elif isinstance(cond, SlipWall):
                un = u * nn[:, 0] + v * nn[:, 1]
                ghost[idx] = np.column_stack([rho, u - 2 * un * nn[:, 0], v - 2 * un * nn[:, 1], p])
            elif isinstance(cond, NoSlipWall):
                uw = (0.0, 0.0) if cond.prescribed_velocity is None else cond.prescribed_velocity
                ghost[idx] = _no_slip_ghost(rho, u, v, p, uw)
            elif isinstance(cond, SubsonicOutflow):
                c = np.sqrt(g * p / rho)
                un = u * nn[:, 0] + v * nn[:, 1]
                pb = np.full_like(p, cond.pressure)
                rb = rho * (pb / p) ** (1.0 / g)
                cb = np.sqrt(g * pb / rb)
                unb = un + 2.0 / (g - 1.0) * (c - cb)                             # J+ = un + 2c/(g-1) kept
                ub, vb = u + (unb - un) * nn[:, 0], v + (unb - un) * nn[:, 1]
                out = np.column_stack([rb, ub, vb, pb])
                # a supersonic exit ignores pb unless pb exceeds the normal-shock pressure of the inside state:
                # then a shock must stand or move upstream, and pb is applied
                supersonic = un >= c
                shock = p * (1.0 + 2.0 * g / (g + 1.0) * ((un / c) ** 2 - 1.0))
                ignored = supersonic & (pb <= shock)
                out[ignored] = q[ignored]
                # applied to a supersonic state, the ghost is the state behind a shock of strength pb/p facing
                # into the domain (Rankine-Hugoniot): the edge's Riemann problem is then exactly that shock
                driven = supersonic & ~ignored
                if driven.any():
                    ratio = pb / p
                    rs = rho * ((g + 1.0) * ratio + (g - 1.0)) / ((g - 1.0) * ratio + (g + 1.0))
                    jump = (pb - p) * np.sqrt(2.0 / (rho * ((g + 1.0) * pb + (g - 1.0) * p)))
                    us, vs = u - jump * nn[:, 0], v - jump * nn[:, 1]
                    out[driven] = np.column_stack([rs, us, vs, pb])[driven]
                ghost[idx] = out
                if count:
                    self.ignored_outflow_pressure[tag] = self.ignored_outflow_pressure.get(tag, 0) + \
                        int(ignored.sum())
                    entering = int(np.sum(un < -_ENTERING * c))
                    self.outflow_backflow += entering
                    self.outflow_backflow_by_tag[tag] = self.outflow_backflow_by_tag.get(tag, 0) + entering
                    _count(self.by_tag, "outflow_backflow_edge_stages", tag, entering)
                    _count(self.by_tag, "ignored_outflow_pressure_edge_stages", tag, int(ignored.sum()))
            elif isinstance(cond, SubsonicVelocityInflow):
                out, leaving = _velocity_inflow_ghost(q, nn, cond, g, self.R)
                vacuum = ~(out[:, 3] > 0)
                if vacuum.any():
                    raise _InletVacuum(tag, int(self.geo.b_cell[idx[np.argmax(vacuum)]]), "SubsonicVelocityInflow")
                ghost[idx] = out
                if count:
                    self.velocity_backflow += leaving
                    self.velocity_backflow_by_tag[tag] = self.velocity_backflow_by_tag.get(tag, 0) + leaving
            elif isinstance(cond, SubsonicMassFluxInflow):
                out, leaving, supersonic = _mass_flux_inflow_ghost(q, nn, cond, g, self.R)
                if supersonic.any():
                    raise _InletVacuum(tag, int(self.geo.b_cell[idx[np.argmax(supersonic)]]),
                                       "SubsonicMassFluxInflow", "supersonic")
                ghost[idx] = out
                if count:
                    self.velocity_backflow += leaving
                    self.velocity_backflow_by_tag[tag] = self.velocity_backflow_by_tag.get(tag, 0) + leaving
            elif isinstance(cond, SubsonicInflow):
                ghost[idx], clipped = _subsonic_inflow_ghost(q, nn, cond, g, self.R)
                if count:
                    self.clipped_inflow += int(clipped)
                    _count(self.by_tag, "clipped_inflow_edge_stages", tag, int(clipped))
        return ghost


def _shocked_inflow(inside, normals, cond, g):
    """(E,) the SupersonicInflow edges whose prescribed state enters at a normal Mach number >= 1 while the state
    inside (rho, u, v, p) does not: a shock has reached the inflow, and the fixed state is no longer the flow
    upstream. Edges the prescribed state does not cross supersonically (a far field along the stream) are never
    counted."""
    c_given = np.sqrt(g * cond.pressure / cond.mass_density)
    given = -(cond.prescribed_velocity[0] * normals[:, 0] + cond.prescribed_velocity[1] * normals[:, 1]) / c_given
    rho, u, v, p = inside.T
    inward = -(u * normals[:, 0] + v * normals[:, 1]) / np.sqrt(g * p / rho)
    return (given >= 1.0) & (inward < 1.0)


def _rayleigh_pitot(m, g):
    """Rayleigh's pitot pressure over the static pressure of a stream at Mach m > 1 (a normal shock, then an
    isentropic stop)."""
    a = (0.5 * (g + 1.0) * m * m) ** (g / (g - 1.0))
    return a * ((g + 1.0) / (2.0 * g * m * m - (g - 1.0))) ** (1.0 / (g - 1.0))


def _faces(ends):
    """Connected runs of edges (E, 2, 2 end points): a list of index arrays, edges sharing an end point joined."""
    key = {}
    parent = list(range(len(ends)))

    def root(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k
    for k, pair in enumerate(ends):
        for q in pair:
            q = (round(float(q[0]), 9), round(float(q[1]), 9))
            if q in key:
                parent[root(k)] = root(key[q])
            else:
                key[q] = k
    groups = {}
    for k in range(len(ends)):
        groups.setdefault(root(k), []).append(k)
    return [np.asarray(v) for v in groups.values()]


def _deflection(m, beta, g):
    """The flow deflection (rad) behind an oblique shock at angle beta in a stream at Mach m (theta-beta-M)."""
    return np.arctan(2.0 / np.tan(beta) * (m * m * np.sin(beta) ** 2 - 1.0) / (m * m * (g + np.cos(2.0 * beta)) + 2.0))


def _cone_angle(m, beta, g):
    """The half-angle (rad) of the cone that carries an attached conical shock at angle beta (Taylor-Maccoll, fixed-step
    RK4 from the shock to the surface, where the normal velocity vanishes)."""
    mn = m * np.sin(beta)
    delta = _deflection(m, beta, g)
    mn2 = np.sqrt((1.0 + 0.5 * (g - 1.0) * mn * mn) / (g * mn * mn - 0.5 * (g - 1.0)))
    m2 = mn2 / np.sin(beta - delta)
    v = (2.0 / ((g - 1.0) * m2 * m2) + 1.0) ** -0.5
    y = np.array([v * np.cos(beta - delta), -v * np.sin(beta - delta)])

    def rhs(t, y):
        vr, vt = y
        a2 = 0.5 * (g - 1.0) * (1.0 - vr * vr - vt * vt)
        return np.array([vt, (vt * vt * vr - a2 * (2.0 * vr + vt / np.tan(t))) / (a2 - vt * vt)])
    t, step = beta, -1e-3
    while t + step > 1e-4:
        k1 = rhs(t, y); k2 = rhs(t + step / 2, y + step / 2 * k1)
        k3 = rhs(t + step / 2, y + step / 2 * k2); k4 = rhs(t + step, y + step * k3)
        nxt = y + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if nxt[1] >= 0.0:                                      # the surface: interpolate where v_theta = 0
            return t + step * y[1] / (y[1] - nxt[1])
        y, t = nxt, t + step
    return 0.0


_LIMITS = {}


def _attached_limit(m, g, axisymmetric):
    """The largest wall angle (rad) to the stream that still carries an attached shock at Mach m: the wedge's
    (planar) or the cone's (axisymmetric). A blunter nose has a detached shock, normal on the axis."""
    key = (round(float(m), 9), float(g), bool(axisymmetric))
    if key not in _LIMITS:
        mu = np.arcsin(1.0 / m)
        if not axisymmetric:
            beta = np.linspace(mu + 1e-6, 0.5 * np.pi - 1e-6, 20001)
            _LIMITS[key] = float(np.max(_deflection(m, beta, g)))
        else:
            grid = np.linspace(mu + 1e-3, 0.5 * np.pi - 1e-3, 41)
            angles = [_cone_angle(m, b, g) for b in grid]
            k = int(np.argmax(angles))
            lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
            for _ in range(30):                                # golden-section on the peak
                a, b = hi - 0.618 * (hi - lo), lo + 0.618 * (hi - lo)
                if _cone_angle(m, a, g) > _cone_angle(m, b, g):
                    hi = b
                else:
                    lo = a
            _LIMITS[key] = float(max(max(angles), _cone_angle(m, 0.5 * (lo + hi), g)))
    return _LIMITS[key]


#: solve-dependent reasons for not judging a wall in scope: the words say the pressure could not be checked
_UNRESOLVED = ("no shock on the line", "weaker than half", "is not the inflow's")


def _front_stagnation(geo, final, groups, g):
    """``front_stagnation_by_tag`` of the final primitive state (T, 4) (see the result's fields).

    Per SlipWall tag: (1) its faces that a supersonic stream meets head on (runs of edges whose outward normal is
    within 10 degrees of the inflow's direction), with the slowest cell next to each and every cell touching its corner
    with the axis (axisymmetric) or a symmetry wall along the stream (planar); (2) a tilted nose, a wall edge that
    starts at the axis or at such a corner and meets the stream blunter than the attached-shock limit at the inflow's
    Mach number (the cone's, axisymmetric; the wedge's, planar) plus _NOSE_MARGIN: the shock stands off and the point
    on the axis is a stagnation point; its cells at the corner are judged. A face or nose is left out, by geometry,
    when a wall lies upstream of it within its lateral span. Each stagnation cell is compared with Rayleigh's pitot
    pressure, where the gas reaching it came straight from the inflow: one SupersonicInflow state, no gap (a body) on
    the line upstream, the inflow's pressure there (within 2 %, past 2 elements ahead of the shock), and a first jump
    that reaches half the normal-shock pressure within 4 of the face's elements. A wall in scope that fails one of the
    last two or shows no shock is recorded as unresolved (the shock is not resolved on this mesh, or an oblique shock
    came first)."""
    rho, u, v, p = final.T
    speed = np.sqrt(u * u + v * v)
    states = [c for _i, c, _t in groups if isinstance(c, SupersonicInflow)]
    distinct = {(c.mass_density, tuple(c.prescribed_velocity), c.pressure) for c in states}
    walls = [(idx, tag) for idx, c, tag in groups if isinstance(c, SlipWall)]
    out = {}
    if not states or not walls:
        return out
    cond = states[0]
    vel = np.asarray(cond.prescribed_velocity, dtype=float)
    w = float(np.hypot(*vel))
    m_in = w / np.sqrt(g * cond.pressure / cond.mass_density) if w > 0 else 0.0
    if w == 0 or m_in <= 1.0:
        return out
    d = vel / w
    side = np.array([-d[1], d[0]])
    x = geo.centroid
    scale = float(np.ptp(geo.nodes, axis=0).max())
    tol = 1e-6 * scale
    limit_cache = []

    def limit():
        """The attached-shock limit plus the margin (rad), computed once and only when a nose asks for it."""
        if not limit_cache:
            limit_cache.append(_attached_limit(m_in, g, geo.axisymmetric) + np.radians(_NOSE_MARGIN_DEGREES))
        return limit_cache[0]

    def ends(idx):
        n, mid, half = geo.b_n[idx], geo.b_mid[idx], 0.5 * geo.b_len[idx][:, None]
        t = np.stack([-n[:, 1], n[:, 0]], axis=1)
        return np.stack([mid - half * t, mid + half * t], axis=1)              # (E, 2, 2)
    all_idx = np.concatenate([idx for idx, _t in walls])
    all_ends = ends(all_idx)
    mids = all_ends.mean(axis=1)
    # a symmetry wall: planar, along the stream, on the domain's edge (a body's own side along the stream is not one)
    lo_box, hi_box = geo.nodes.min(axis=0), geo.nodes.max(axis=0)
    on_box = np.all((np.abs(all_ends - lo_box) <= tol) | (np.abs(all_ends - hi_box) <= tol), axis=1).any(axis=1)
    along_stream = (np.abs(geo.b_n[all_idx] @ d) < 0.02) & on_box & (not geo.axisymmetric)
    sym_ends, sym_n = all_ends[along_stream], geo.b_n[all_idx][along_stream]
    p2 = cond.pressure * (1.0 + 2.0 * g / (g + 1.0) * (m_in * m_in - 1.0))
    pitot = cond.pressure * _rayleigh_pitot(m_in, g)

    def shadowed(fe):
        lat, s_up = fe @ side, fe @ d
        lo, hi, start = lat.min(), lat.max(), s_up.min()
        return bool(np.any((mids @ d < start - tol) & (mids @ side > lo + tol) & (mids @ side < hi - tol)))

    def corner_of(q, o):
        """What the corner at end q of a wall edge (other end o) is, or None: the axis, or a concave corner with a
        symmetry wall along the stream (a body's own side meets its face in a convex corner, where the gas expands)."""
        if geo.axisymmetric and abs(q[0]) <= tol:
            return "axis"
        at_q = np.any(np.all(np.abs(sym_ends - q) <= tol, axis=2), axis=1)
        if np.any(sym_n[at_q] @ (o - q) < 0.0):
            return "symmetry wall"
        return None

    def cells_at(q):
        node = int(np.argmin(np.hypot(*(geo.nodes - q).T)))
        return [int(c) for c in np.flatnonzero(np.any(geo.tris == node, axis=1))]

    for idx, tag in walls:
        facing = geo.b_n[idx] @ d
        head = facing > np.cos(np.radians(_HEAD_ON_DEGREES))
        he = ends(idx)
        picks, kinds, shadows, spans, sizes = [], [], 0, [], []

        def add(c, kind):
            if c not in picks:
                picks.append(c); kinds.append(kind)
        if head.any():
            hidx = idx[head]
            hends = he[head]
            for face in _faces(hends):
                fe = hends[face]
                if shadowed(fe):
                    shadows += 1
                    continue
                spans.append(float(np.ptp(fe @ side))); sizes.append(float(geo.b_len[hidx[face]].mean()))
                cells = geo.b_cell[hidx[face]]
                add(int(cells[np.argmin(speed[cells])]), "the slowest cell next to the face")
                for e in fe:
                    for q, o in ((e[0], e[1]), (e[1], e[0])):
                        where = corner_of(q, o)
                        if where is not None:
                            for c in cells_at(q):
                                add(c, f"a cell at the corner of the {where} and the face")
        # tilted noses: blunter than the attached-shock limit, not head on, starting at the axis or a symmetry corner
        angle = np.arcsin(np.clip(facing, -1.0, 1.0))                             # the wall's angle to the stream
        # only edges that start at the axis or a symmetry corner can be a nose: ask for the limit only then
        starts = [k for k in np.flatnonzero(~head & (facing > 0.0))
                  if any(corner_of(q, o) is not None for q, o in ((he[k][0], he[k][1]), (he[k][1], he[k][0])))]
        blunt = np.flatnonzero(~head & (angle > limit())) if starts else np.zeros(0, dtype=int)
        runs = _faces(he[blunt]) if len(blunt) else []
        for k in ([] if INJECT["no_nose_limit"] else blunt):
            e = he[k]
            for q, o in ((e[0], e[1]), (e[1], e[0])):
                where = corner_of(q, o)
                if where is None:
                    continue
                if shadowed(e[None]):
                    shadows += 1
                    continue
                run = next(blunt[r] for r in runs if k in blunt[r])       # the nose's whole run of blunt edges
                spans.append(float(np.ptp(he[run].reshape(-1, 2) @ side)))
                sizes.append(float(geo.b_len[idx[run]].mean()))
                for c in cells_at(q):
                    add(c, f"a cell at the nose on the {where} (the wall {np.degrees(angle[k]):.0f} degrees to the "
                           "stream)")
        if not picks:
            if shadows:
                out[tag] = ("not judged: every face it turns to the stream is shadowed by a wall upstream", None, (),
                            (), (), {})
            continue
        if len(distinct) > 1:
            out[tag] = ("not judged: more than one supersonic inflow state", None, (), (), (), {})
            continue
        size = float(np.mean(sizes))
        extra = {"elements_across": float(sum(spans) / size) if size > 0 else None, "element": size}
        why = None
        for c in picks:
            rel = x - x[c]
            along = -(rel @ d)                                 # distance upstream of the cell
            ray = (along > 0) & (np.abs(rel @ side) < size)
            order = np.argsort(along[ray])[::-1]               # from the inflow toward the wall
            s_ray, p_ray = along[ray][order], p[ray][order]
            if len(s_ray) < 3 or np.max(-np.diff(s_ray)) > 3.0 * size:
                why = "not judged: a body or a gap on the line upstream of the stagnation point"
                break
            risen = np.flatnonzero(p_ray > 1.05 * cond.pressure)
            if not len(risen):
                why = "not judged: no shock on the line upstream of the stagnation point"
                break
            ahead = p_ray[:risen[0]][s_ray[:risen[0]] > s_ray[risen[0]] + 2.0 * size]   # past the shock's own cells
            behind = p_ray[risen[0]:][s_ray[risen[0]] - s_ray[risen[0]:] <= 4.0 * size]
            if np.any(np.abs(ahead / cond.pressure - 1.0) > 0.02):
                why = "not judged: the gas upstream of the stagnation point is not the inflow's"
                break
            if behind.max() < 0.5 * p2:
                why = ("not judged: the first shock on the line upstream of the stagnation point is weaker than half "
                       "the normal shock (an oblique shock first, or a shock the mesh does not resolve)")
                break
        if why is not None:
            extra["unresolved"] = (not INJECT["no_unresolved_words"]) and any(r in why for r in _UNRESOLVED)
            out[tag] = (why, None, tuple(picks), (), tuple(kinds), extra)
            continue
        ratios = tuple(float(p[c] / pitot) for c in picks)
        k = int(np.argmax([abs(r - 1.0) for r in ratios]))
        status = "judged" if not shadows else f"judged ({shadows} shadowed face(s) left out)"
        out[tag] = (status, float(ratios[k] - 1.0), tuple(picks), ratios, tuple(kinds), extra)
    return out

def _disturbed_inflow(geo, final, groups):
    """``disturbed_inflow_by_tag`` of the final primitive state (T, 4) (see the result's fields)."""
    out = {}
    for idx, cond, tag in groups:
        if not isinstance(cond, SupersonicInflow):
            continue
        p = final[geo.b_cell[idx], 3]
        ratio = np.maximum(p, cond.pressure) / np.minimum(p, cond.pressure)
        hit = ratio > _DISTURBED_RATIO
        first = None
        if hit.any():
            vel = np.asarray(cond.prescribed_velocity, dtype=float)
            mid = geo.b_mid[idx][hit]
            first = tuple(float(c) for c in mid[int(np.argmin(mid @ vel))])
        out[tag] = (int(hit.sum()), len(idx), first, float(ratio.max()))
    return out


def _no_slip_ghost(rho, u, v, p, wall_velocity):
    """The no-slip wall's ghost (B, 4): the velocity mirrored about the wall's, 2 u_w - u."""
    return np.column_stack([rho, 2 * wall_velocity[0] - u, 2 * wall_velocity[1] - v, p])


def _edge_gradient(ax, ay, q_left, q_right, dist, dx, dy, nx, ny):
    """The averaged gradient (ax, ay) corrected along the edge normal (nx, ny) so that its component along the
    centroid-to-centroid direction (dx, dy) is the difference quotient (q_right - q_left) / dist:
    g + n (dq/d - g . e) / (n . e). Put along the centroid line instead, the correction, together with gradients
    from every vertex neighbour, made the operator grow on stretched cells (found in review)."""
    ne = (nx * dx + ny * dy)[:, None]
    jump = ((q_right - q_left) / dist[:, None] - (ax * dx[:, None] + ay * dy[:, None])) / ne
    return ax + jump * nx[:, None], ay + jump * ny[:, None]


def _viscous_flux(gx, gy, u, v, mu, k, n):
    """F_v . n (E, 4) from the gradients gx, gy (E, 3) of (u, v, T), the velocity, mu and k at the edges."""
    ux, uy, vx, vy, tx, ty = gx[:, 0], gy[:, 0], gx[:, 1], gy[:, 1], gx[:, 2], gy[:, 2]
    div = ux + vy
    txx = mu * (2.0 * ux - 2.0 / 3.0 * div)
    tyy = mu * (2.0 * vy - 2.0 / 3.0 * div)
    txy = mu * (uy + vx)
    nx, ny = n[:, 0], n[:, 1]
    sx, sy = txx * nx + txy * ny, txy * nx + tyy * ny
    return np.column_stack([np.zeros_like(u), sx, sy, sx * u + sy * v + k * (tx * nx + ty * ny)])


class _WallEdges:
    """The NoSlipWall boundary edges: indices into the boundary edges, wall velocity and temperature, and the
    distance from the cell centroid to the wall along the outward normal."""

    def __init__(self, geo, boundary):
        edges, velocity, temperature = [], [], []
        for idx, cond, _tag in boundary.groups:
            if isinstance(cond, NoSlipWall):
                edges.append(idx)
                uw = (0.0, 0.0) if cond.prescribed_velocity is None else cond.prescribed_velocity
                velocity.append(np.broadcast_to(np.asarray(uw, dtype=float), (len(idx), 2)))
                tw = np.nan if cond.prescribed_temperature is None else cond.prescribed_temperature
                temperature.append(np.full(len(idx), tw))
        self.edges = np.concatenate(edges) if edges else np.zeros(0, dtype=int)
        self.velocity = np.concatenate(velocity) if edges else np.zeros((0, 2))
        self.temperature = np.concatenate(temperature) if edges else np.zeros(0)
        self.isothermal = np.isfinite(self.temperature)
        c = geo.centroid[geo.b_cell[self.edges]]
        self.delta = np.einsum("ij,ij->i", geo.b_mid[self.edges] - c, geo.b_n[self.edges])
        self.midpoints = geo.b_mid[self.edges]
        self.normals = geo.b_n[self.edges]
        for idx, cond, tag in boundary.groups:
            if isinstance(cond, NoSlipWall) and cond.prescribed_velocity is not None:
                uw = np.asarray(cond.prescribed_velocity, dtype=float)
                through = np.abs(geo.b_n[idx] @ uw)
                if np.any(through > 1e-12 * max(float(np.hypot(*uw)), 1e-300)):
                    raise ValueError(f"NoSlipWall {tag!r}: prescribed_velocity {tuple(cond.prescribed_velocity)} has a "
                                     f"part normal to the wall at {int(np.sum(through > 1e-12 * np.hypot(*uw)))} of "
                                     f"its {len(idx)} edges; a wall moves only along itself")


def _subsonic_inflow_ghost(q, nn, cond, g, R):
    """Ghost states (B, 4) of a SubsonicInflow from the inside states q (B, 4) and outward normals nn (B, 2), and
    the number of edges whose speed or discriminant had to be clipped at 0 (the gas inside pushes outward)."""
    rho, u, v, p = q.T
    c = np.sqrt(g * p / rho)
    un = u * nn[:, 0] + v * nn[:, 1]
    jp = un + 2.0 * c / (g - 1.0)              # outgoing invariant: it travels outward at un + c > 0
    d = np.asarray(cond.flow_direction)
    dn = nn @ d                                                        # < 0 for inflow
    cp = g * R / (g - 1.0)
    h0 = cp * cond.total_temperature
    # V dn + 2 c / (g - 1) = jp, c^2 = (g - 1)(h0 - V^2 / 2)  ->  quadratic in V; with dn < 0 the
    # product of the roots is negative for subsonic states, and the inflow speed is the positive root
    a_ = dn * dn + 2.0 / (g - 1.0)
    b_ = -2.0 * jp * dn
    c_ = jp * jp - 4.0 * h0 / (g - 1.0)
    disc2 = b_ * b_ - 4 * a_ * c_
    root = (-b_ + np.sqrt(np.maximum(disc2, 0.0))) / (2 * a_)
    clipped = (disc2 < 0) | (root < 0)
    speed = np.maximum(root, 0.0)
    tb = cond.total_temperature - speed * speed / (2 * cp)
    pb = cond.total_pressure * (tb / cond.total_temperature) ** (g / (g - 1.0))
    rb = pb / (R * tb)
    return np.column_stack([rb, speed * d[0] + 0 * rb, speed * d[1] + 0 * rb, pb]), int(clipped.sum())


def _velocity_inflow_ghost(q, nn, cond, g, R):
    """Ghost states (B, 4) of a SubsonicVelocityInflow from the inside states q (B, 4) and outward normals nn
    (B, 2), and the number of edges whose inside gas moves outward (by more than 1e-3 of its sound speed).
    The outgoing invariant J+ = u_n + 2 c / (g - 1) of the inside state gives the sound speed c* of the state on the
    inside of the contact at the given u_n; the pressure follows the inside isentrope, p_i (c* / c_i)^(2g/(g-1)),
    the density the given temperature. c* <= 0 (a vacuum) gives a pressure <= 0, which the caller refuses."""
    rho, u, v, p = q.T
    c = np.sqrt(g * p / rho)
    un = u * nn[:, 0] + v * nn[:, 1]
    ub = np.asarray(cond.prescribed_velocity, dtype=float)
    unb = nn @ ub
    cs = c + 0.5 * (g - 1.0) * (un - unb)
    pb = np.where(cs > 0, p * np.abs(cs / c) ** (2.0 * g / (g - 1.0)), 0.0)
    rb = pb / (R * cond.prescribed_temperature)
    out = np.column_stack([rb, ub[0] + 0 * rb, ub[1] + 0 * rb, pb])
    return out, int(np.sum(un > _ENTERING * c))


def _mass_flux_inflow_ghost(q, nn, cond, g, R):
    """Ghost states (B, 4) of a SubsonicMassFluxInflow from the inside states q (B, 4) and outward normals nn (B, 2),
    the number of edges whose inside gas moves outward (by more than 1e-3 of its sound speed), and the edges where
    the state carrying the mass flux would enter at or above the sound speed of the given temperature.
    On the inside state's outgoing invariant with its entropy, x = c*/c_i gives p = p_i x^k (k = 2g/(g - 1)) and
    u_n = J+ - a c_i x (a = 2/(g - 1)); with rho = p/(R T) the mass flux m = -rho u_n gives
    h(x) = x^k (a c_i x - J+) - m R T / p_i = 0, increasing and convex where it is positive: Newton from the right."""
    rho, u, v, p = q.T
    c = np.sqrt(g * p / rho)
    un = u * nn[:, 0] + v * nn[:, 1]
    k, a = 2.0 * g / (g - 1.0), 2.0 / (g - 1.0)
    jp = un + a * c
    t_b = cond.prescribed_temperature
    target = cond.mass_flux * R * t_b / p
    h = lambda x: x ** k * (a * c * x - jp) - target
    x = np.maximum(1.0, jp / (a * c))
    for _ in range(200):                                     # a start where h >= 0 (to the right of the root)
        low = h(x) < 0
        if not low.any():
            break
        x = np.where(low, 2.0 * x, x)
    for _ in range(100):
        step = h(x) / (x ** (k - 1.0) * (k * (a * c * x - jp) + a * c * x))
        x = x - step
        if np.all(np.abs(step) <= 1e-15 * x):
            break
    pb = p * x ** k
    unb = jp - a * c * x
    d = np.asarray(cond.flow_direction)
    speed = unb / (nn @ d)                                   # u_n = speed (n . d), both negative for inflow
    supersonic = -unb >= np.sqrt(g * R * t_b)
    out = np.column_stack([pb / (R * t_b), speed * d[0], speed * d[1], pb])
    return out, int(np.sum(un > _ENTERING * c)), supersonic


# ----------------------------------------------------------------------------------------------- solver

class _Scheme:
    def __init__(self, geo, boundary, gas, riemann_solver, carbuncle_remedy, reconstruction, limiter, scales,
                 transport=None):
        self.geo, self.bnd, self.g = geo, boundary, gas.heat_capacity_ratio
        self.R, self.cp = gas.specific_gas_constant, gas.heat_capacity_ratio * gas.specific_gas_constant / (
            gas.heat_capacity_ratio - 1.0)
        self.transport = transport
        self.walls = _WallEdges(geo, boundary) if transport is not None else None
        self.hlle_only = riemann_solver == "hlle"
        self.carbuncle = carbuncle_remedy
        self.linear = reconstruction == "linear"
        self.limiter = limiter
        self.scale = np.array([scales[0], scales[2], scales[2], scales[1]])     # rho, u, v, p
        diam = 2.0 * geo.inscribed / geo.ref_length
        # (T, 4) copies of what multiplies all four variables of a cell alike
        def wide(a):
            return np.repeat(np.asarray(a, dtype=float), 4, axis=-1).reshape(*np.shape(a), 4)
        self.eps2 = wide((_VENKATAKRISHNAN_K * diam) ** 3)
        self.scales = np.tile(self.scale, (len(geo.area), 1))
        self.r_x, self.r_y = wide(geo.r_cell[:, :, 0].T), wide(geo.r_cell[:, :, 1].T)                  # (3, T, 4)
        self.lsq_inv = wide(geo.lsq_inv)                                                                # (T, 2, 2, 4)
        self.lsq_inv = [[self.lsq_inv[:, a, b].copy() for b in range(2)] for a in range(2)]
        cells = len(geo.area)
        self.left, self.right = geo.f_kl * cells + geo.f_l, geo.f_kr * cells + geo.f_r      # rows of the (3 T, 4) states
        self.inside = geo.b_k * cells + geo.b_cell
        self.normals, self.lengths = np.concatenate([geo.f_n, geo.b_n]), np.concatenate([geo.f_area, geo.b_area])[:, None]
        self.first_order_stages = 0
        self.extrapolated_inflow = 0

    def _differences(self, gx, gy):
        """Unlimited reconstructed changes r_k . grad from the centroid to the three edge midpoints, (3, T, 4)."""
        out = self.r_x * gx
        out += self.r_y * gy
        return out

    def _limit(self, w, raw):
        """Limiter factors phi (T, 4) for the unlimited changes ``raw`` (3, T, 4)."""
        if self.limiter == "none":
            return np.ones_like(w)
        geo = self.geo
        first, *others = geo.v_layers
        vmax = w.take(first, axis=0)                       # the extremes over the cells around each vertex, by degree
        vmin = vmax.copy()
        for cells in others:
            around, n = w.take(cells, axis=0), len(cells)
            np.maximum(vmax[:n], around, out=vmax[:n])
            np.minimum(vmin[:n], around, out=vmin[:n])
        a, b, c = geo.v_of_cell
        wmax = np.maximum(np.maximum(vmax.take(a, axis=0), vmax.take(b, axis=0)), vmax.take(c, axis=0))
        wmin = np.minimum(np.minimum(vmin.take(a, axis=0), vmin.take(b, axis=0)), vmin.take(c, axis=0))
        dmax, dmin = (wmax - w) / self.scales, (wmin - w) / self.scales
        phi = None
        with np.errstate(divide="ignore", invalid="ignore"):
            for change in raw:
                d2 = change / self.scales
                bound = np.where(d2 > 0, dmax, dmin)
                if self.limiter == "barth_jespersen":
                    f = np.minimum(1.0, bound / d2)
                else:
                    # Venkatakrishnan's ((b^2 + e^2) d + 2 d^2 b) / (d (b^2 + 2 d^2 + b d + e^2)), divided through by d
                    bb = bound * bound
                    bb += self.eps2
                    bound *= d2
                    f = 2 * bound
                    f += bb
                    twice = 2 * d2
                    twice *= d2
                    bb += twice
                    bb += bound
                    f /= bb
                np.maximum(f, 0.0, out=f)
                np.minimum(f, 1.0, out=f)
                # scaled variables are of order one: a change below 1e-14 is rounding (and would underflow above)
                f[~(np.abs(d2) > 1e-14)] = 1.0
                phi = f if phi is None else np.minimum(phi, f, out=phi)
        return phi

    def residual(self, U, stats=None):
        """dU/dt (T, 4) and the per-cell flags of first-order fallback."""
        geo, g = self.geo, self.g
        rho, u, v, p = _primitive(U, g)
        w = np.stack([rho, u, v, p], axis=1)
        if self.linear:
            gradients = self._gradients(w)                                        # singular cells: inv = 0
            cell_states = self._differences(*gradients)                           # (3, T, 4)
            cell_states *= self._limit(w, cell_states)
            cell_states += w
            low = (cell_states[:, :, 0] <= 0) | (cell_states[:, :, 3] <= 0)
            if low.any():
                bad = low.any(axis=0)
                cell_states[:, bad] = w[bad]
                self.first_order_stages += int(bad.sum())
            cell_states = cell_states.reshape(-1, 4)
            wl, wr = cell_states.take(self.left, axis=0), cell_states.take(self.right, axis=0)
            wb = cell_states.take(self.inside, axis=0)
        else:
            gradients = None
            wl, wr, wb = w[geo.f_l], w[geo.f_r], w[geo.b_cell]
        ghost = self.bnd.ghost(wb, count=True)
        # SupersonicOutflow's ghost is the cell average, not the reconstructed edge state: the same flux where the
        # outflow is supersonic (upwind), and a stable one where it is used with a subsonic state (shock-tube
        # ends): the reconstructed copy is linearly unstable there (growth rate ~ 100 per unit time at h = 1/200)
        ext = self.bnd.extrapolated
        ghost[ext] = w[geo.b_cell[ext]]
        if ext.any():
            cells = geo.b_cell[ext]
            inward = -(w[cells, 1] * geo.b_n[ext, 0] + w[cells, 2] * geo.b_n[ext, 1])
            entering = inward > _ENTERING * np.sqrt(g * w[cells, 3] / w[cells, 0])
            self.extrapolated_inflow += int(entering.sum())
            if entering.any():
                tags, counts = np.unique(geo.b_tag[ext][entering], return_counts=True)
                for k, n in zip(tags, counts):
                    _count(self.bnd.by_tag, "extrapolated_inflow_edge_stages", geo.tags[k], int(n))
        if self.hlle_only:
            use_f, use_b = np.ones(len(wl), dtype=bool), np.ones(len(wb), dtype=bool)
        elif self.carbuncle:
            flagged = _shocked_cells(geo, p, self.bnd.ghost(w[geo.b_cell])[:, 3])
            use_f = flagged[geo.f_l] | flagged[geo.f_r]
            use_b = flagged[geo.b_cell]
        else:
            use_f, use_b = np.zeros(len(wl), dtype=bool), np.zeros(len(wb), dtype=bool)
        walls = self.walls.edges if self.transport is not None else np.zeros(0, dtype=int)
        use_b = use_b.copy()
        use_b[walls] = False                       # HLLE at a no-slip wall adds a tangential friction of its own
        flux = _flux(np.concatenate([wl, wb]), np.concatenate([wr, ghost]), self.normals, g,
                     np.concatenate([use_f, use_b])) * self.lengths
        ff, fb = flux[:len(wl)], flux[len(wl):]
        if len(walls):
            # a no-slip wall passes only its pressure: the momentum flux keeps its normal part, no mass or energy
            n = geo.b_n[walls]
            normal = fb[walls, 1] * n[:, 0] + fb[walls, 2] * n[:, 1]
            fb[walls, 0] = 0.0
            fb[walls, 1], fb[walls, 2] = normal * n[:, 0], normal * n[:, 1]
            fb[walls, 3] = 0.0
        if self.transport is not None:
            fv, fvb = self._viscous(w, self._gradients(w) if gradients is None else gradients)
            ff, fb = ff - fv * geo.f_len[:, None], fb - fvb * geo.b_len[:, None]
            self.wall_flux = fb[self.walls.edges] / geo.b_len[self.walls.edges, None]
        dU = geo.face_sum @ ff + geo.bnd_sum @ fb
        if geo.axisymmetric:
            dU[:, 1] += w[:, 3] * geo.area * INJECT["axis_source_sign"]   # p A_i: the hoop pressure of the r momentum
        self.boundary_momentum = np.stack([fb[idx, 1:3].sum(axis=0) for idx, _c, _t in self.bnd.groups]) \
            if self.bnd.groups else np.zeros((0, 2))
        self.boundary_mass = np.array([fb[idx, 0].sum() for idx, _c, _t in self.bnd.groups], dtype=float)
        pb = w[geo.b_cell, 3] * geo.b_area                # the pressure of the cell next to each boundary edge
        self.boundary_pressure = np.array([pb[idx].sum() for idx, _c, _t in self.bnd.groups], dtype=float)
        return dU / geo.volume[:, None]

    def time_step(self, U, courant):
        rho, u, v, p = _primitive(U, self.g)
        c = np.sqrt(self.g * p / rho)
        self.signal_speed = float(np.max(np.sqrt(u * u + v * v) + c))
        if self.transport is None:
            return courant * float(np.min(self.geo.inscribed / (np.sqrt(u * u + v * v) + c)))
        mu, k = _coefficients(self.transport, p / (rho * self.R), self.cp)
        nu = np.maximum(4.0 / 3.0 * mu, self.g * k / self.cp) / rho
        r = self.geo.inscribed
        return courant * float(np.min(r * r / (r * (np.sqrt(u * u + v * v) + c) + 2.0 * nu)))

    def wall_values(self, U):
        """At the state U: per NoSlipWall edge, the traction of the gas on the wall (W, 2) Pa, the shear stress
        mu du_t/dn into the gas along t = (-n_y, n_x) (W,) Pa and the heat flux from the wall into the gas (W,)
        W/m^2."""
        counts = (self.first_order_stages, self.extrapolated_inflow, self.bnd.clipped_inflow,
                  dict(self.bnd.ignored_outflow_pressure), self.bnd.outflow_backflow,
                  dict(self.bnd.outflow_backflow_by_tag), {k: dict(v) for k, v in self.bnd.by_tag.items()},
                  self.bnd.velocity_backflow, dict(self.bnd.velocity_backflow_by_tag), self.bnd.shocked_inflow)
        self.residual(U)                                 # the counts are of the steps, not of this evaluation
        (self.first_order_stages, self.extrapolated_inflow, self.bnd.clipped_inflow,
         self.bnd.ignored_outflow_pressure, self.bnd.outflow_backflow, self.bnd.outflow_backflow_by_tag,
         self.bnd.by_tag, self.bnd.velocity_backflow, self.bnd.velocity_backflow_by_tag,
         self.bnd.shocked_inflow) = counts
        n = self.walls.normals
        if not len(n):
            return np.zeros((0, 2)), np.zeros(0), np.zeros(0)
        wx, wy, mu, k = self.wall_gradients
        gas_normal = -n
        ux, uy, vx, vy = wx[:, 0], wy[:, 0], wx[:, 1], wy[:, 1]
        div = ux + vy
        txx, tyy, txy = mu * (2 * ux - 2 / 3 * div), mu * (2 * vy - 2 / 3 * div), mu * (uy + vx)
        sx = txx * gas_normal[:, 0] + txy * gas_normal[:, 1]
        sy = txy * gas_normal[:, 0] + tyy * gas_normal[:, 1]
        shear = sx * -n[:, 1] + sy * n[:, 0]
        heat = k * (wx[:, 2] * n[:, 0] + wy[:, 2] * n[:, 1])
        return self.wall_flux[:, 1:3].copy(), shear, heat

    def _gradients(self, w):
        """Unlimited least-squares gradients of the cell values w (T, 4): (gx, gy), (T, 4) each."""
        rx, ry = self.geo.lsq_ops[0] @ w, self.geo.lsq_ops[1] @ w
        (xx, xy), (yx, yy) = self.lsq_inv
        gx, gy = xx * rx, yx * rx
        gx += xy * ry
        gy += yy * ry
        return gx, gy

    def _viscous(self, w, gradients):
        """Viscous fluxes (F, 4) and (B, 4) per unit edge length, along the outward normals (owner side), from the
        cells' states and their unlimited gradients."""
        geo = self.geo
        temp = w[:, 3] / (w[:, 0] * self.R)
        q = np.column_stack([w[:, 1], w[:, 2], temp])
        tx, ty = geo.lsq_ops[0] @ temp, geo.lsq_ops[1] @ temp
        inv = geo.lsq_inv
        gx, gy = (np.column_stack([g[:, 1:3], a]) for g, a in zip(gradients, (
            inv[:, 0, 0] * tx + inv[:, 0, 1] * ty, inv[:, 1, 0] * tx + inv[:, 1, 1] * ty)))
        # interior and periodic edges: averaged gradients with the edge-normal correction
        lft, rgt = geo.f_l, geo.f_r
        d = geo.centroid[rgt] + geo.f_shift - geo.centroid[lft]
        dist = np.sqrt(d[:, 0] ** 2 + d[:, 1] ** 2)
        dx, dy = d[:, 0] / dist, d[:, 1] / dist
        fx, fy = _edge_gradient(0.5 * (gx[lft] + gx[rgt]), 0.5 * (gy[lft] + gy[rgt]), q[lft], q[rgt], dist, dx, dy,
                                geo.f_n[:, 0], geo.f_n[:, 1])
        qf = 0.5 * (q[lft] + q[rgt])
        mu, k = _coefficients(self.transport, qf[:, 2], self.cp)
        fv = _viscous_flux(fx, fy, qf[:, 0], qf[:, 1], mu, k, geo.f_n)
        fvb = np.zeros((len(geo.b_cell), 4))
        walls = self.walls
        if len(walls.edges):
            e, c = walls.edges, geo.b_cell[walls.edges]
            n = geo.b_n[e]
            delta = walls.delta
            qw = q[c].copy()
            qw[:, 0:2] = walls.velocity
            iso = walls.isothermal
            qw[iso, 2] = walls.temperature[iso]
            gcn = gx[c] * n[:, 0, None] + gy[c] * n[:, 1, None]                 # g . n of the cell
            normal = (qw - q[c]) / delta[:, None]
            normal[~iso, 2] = 0.0                                               # adiabatic: dT/dn = 0
            wx = gx[c] + (normal - gcn) * n[:, 0, None]
            wy = gy[c] + (normal - gcn) * n[:, 1, None]
            mu_w, k_w = _coefficients(self.transport, qw[:, 2], self.cp)
            fvb[e] = _viscous_flux(wx, wy, qw[:, 0], qw[:, 1], mu_w, k_w, n)
            self.wall_gradients = (wx, wy, mu_w, k_w)
        return fv, fvb


def _field(value, centroids, shape, name):
    refuse_text(name, value)
    if is_live(value):
        raise TypeError(f"{name} must be plain numbers, an array or a callable")
    if callable(value):
        out = np.asarray(value(centroids), dtype=float)
    else:
        if isinstance(value, (bool, np.bool_)):
            raise TypeError(f"{name} must hold numbers, not booleans")
        out = np.asarray(value)
        if out.dtype.kind not in "iuf":
            raise TypeError(f"{name} must be real numbers")
        out = out.astype(float)
    out = np.broadcast_to(out, shape).astype(float) if out.shape != shape else out.copy()
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


_HELD_LAYERS = 4      # face layers searched for supersonic gas next to a SubsonicOutflow edge
_HELD_CELLS = 2.0     # how far (in cells of the exit) a driven shock must have moved to count as held


def _held_shock_edges(geo, w, idx, pb, g, end_time):
    """Edges of a SubsonicOutflow (indices ``idx`` into the boundary edges, pressure pb) where a shock driven by pb
    should have left the exit cells by ``end_time`` but supersonic gas is still next to them (the final state w
    (T, 4) of rho, u, v, p). At an edge where pb acts (the boundary cell b is subsonic toward it, or pb is above b's
    normal-shock pressure), each cell k within _HELD_LAYERS face layers with a normal Mach number M_k >= 1 toward
    the edge gives the shock pb drives into it, pb/p_k = 1 + 2g/(g + 1) (M_s^2 - 1), and its speed against the
    stream (M_s - M_k) c_k; the edge is held when the largest distance (M_s - M_k) c_k end_time exceeds
    _HELD_CELLS sqrt(2 A_b). The distance comes from the gas next to the exit, not from the incoming stream: a held
    shock over-expands the gas just upstream of it (lower p_k, higher M_k), so the cells disagree, and the largest
    distance decides; this can warn earlier than the incoming stream would say."""
    neighbours = [set() for _ in range(len(geo.area))]
    for a, b in zip(geo.f_l, geo.f_r):
        neighbours[a].add(b)
        neighbours[b].add(a)
    rho, u, v, p = w.T
    c = np.sqrt(g * p / rho)
    held = 0
    for e in idx:
        cell, n = geo.b_cell[e], geo.b_n[e]
        own = (u[cell] * n[0] + v[cell] * n[1]) / c[cell]
        if own >= 1.0 and pb <= p[cell] * (1.0 + 2.0 * g / (g + 1.0) * (own * own - 1.0)):
            continue                                           # a supersonic exit that ignores pb
        near, ring = {cell}, {cell}
        for _ in range(_HELD_LAYERS):
            ring = set().union(*(neighbours[k] for k in ring)) - near
            near |= ring
        near.discard(cell)
        travel = 0.0
        for k in near:
            mach = (u[k] * n[0] + v[k] * n[1]) / c[k]
            if mach >= 1.0 and pb > p[k]:
                shock = np.sqrt(1.0 + (pb / p[k] - 1.0) * (g + 1.0) / (2.0 * g))
                travel = max(travel, (shock - mach) * c[k] * end_time)
        if travel > _HELD_CELLS * np.sqrt(2.0 * geo.area[cell]):
            held += 1
    return held


def _times(end_time, output_times):
    end = _number(end_time, "end_time")
    if output_times is None:
        return np.array([0.0, end])
    refuse_text("output_times", output_times)
    t = np.asarray(output_times)
    if t.ndim != 1 or t.dtype.kind not in "iuf" or not len(t):
        raise TypeError("output_times must be a 1D array of times (s)")
    t = t.astype(float)
    if not np.all(np.isfinite(t)):
        raise ValueError("output_times must be finite")
    if np.any(np.diff(t) <= 0) or t[0] < 0 or t[-1] > end * (1 + 1e-12):
        raise ValueError("output_times must increase within [0, end_time]")
    return np.unique(np.concatenate([[0.0], t, [end]]))


def solve_compressible_flow_2d(mesh, *, gas=None, initial_mass_density, initial_velocity, initial_pressure,
                               boundary_conditions, end_time, output_times=None, courant_number=0.5,
                               riemann_solver="hllc", carbuncle_remedy=True, reconstruction="linear",
                               limiter="venkatakrishnan", transport_model=None, max_steps=10_000_000,
                               coordinate_system="cartesian"):
    """Integrate the 2D Euler equations of an ideal gas from an initial state to ``end_time`` (s).

    mesh: a galerkin.mesh.Mesh with counter-clockwise triangles; every boundary edge must be in exactly one tag of
    ``boundary_conditions`` ({boundary-edge tag: SupersonicInflow | SupersonicOutflow | SubsonicInflow |
    SubsonicVelocityInflow | SubsonicMassFluxInflow | SubsonicOutflow | SlipWall | NoSlipWall | Periodic}). gas: an IdealGas (default AIR, gamma 1.4, R 287.05). initial_mass_density
    (kg/m^3), initial_velocity (m/s, two components) and initial_pressure (Pa): numbers, per-triangle arrays ((T,),
    (T, 2)) or callables of the centroids (T, 2), evaluated at the centroids (point values). output_times: times
    (s) at which to return the state, besides 0 and end_time. courant_number (0, 1]; riemann_solver "hllc" or
    "hlle"; carbuncle_remedy: HLLE on the edges of cells next to a pressure jump; reconstruction "linear" or
    "constant"; limiter "venkatakrishnan", "barth_jespersen" or "none". transport_model: None (the Euler equations)
    or a ConstantTransport or SutherlandTransport (the Navier-Stokes equations; NoSlipWall needs one). Returns a
    CompressibleFlow2DResult; raises
    CompressibleFlowPositivityError if a cell's density or pressure would become non-positive, and CompressibleFlowCollapseError
    if a state to return holds gas that the initial state and the inflows cannot make (Euler equations only).
    """
    if not isinstance(mesh, Mesh):
        raise TypeError("mesh must be a galerkin.mesh.Mesh")
    gas = AIR if gas is None else gas
    if not isinstance(gas, IdealGas):
        raise TypeError("gas must be a galerkin.compressible_flow.IdealGas")
    if not isinstance(boundary_conditions, Mapping) or not boundary_conditions:
        raise ValueError("boundary_conditions must map boundary-edge tags to conditions")
    for tag, cond in boundary_conditions.items():
        if not isinstance(tag, str):
            raise TypeError("boundary_conditions keys must be boundary-edge tags (str)")
        if not isinstance(cond, _CONDITIONS):
            raise TypeError(f"boundary_conditions[{tag!r}] must be one of SupersonicInflow, SupersonicOutflow, "
                            "SubsonicInflow, SubsonicVelocityInflow, SubsonicMassFluxInflow, SubsonicOutflow, SlipWall, "
                            "NoSlipWall, Periodic")
    if transport_model is not None and not isinstance(transport_model, _TRANSPORT):
        raise TypeError("transport_model must be None, a ConstantTransport or a SutherlandTransport")
    if transport_model is None and any(isinstance(c, NoSlipWall) for c in boundary_conditions.values()):
        raise ValueError("NoSlipWall needs a viscous solve: give transport_model (ConstantTransport or "
                         "SutherlandTransport)")
    if transport_model is not None and riemann_solver == "hlle":
        warnings.warn("riemann_solver='hlle' with a transport_model: HLLE's own dissipation acts like a viscosity of "
                      "order the cell size times the sound speed and can swamp a resolved boundary layer; HLLC is the "
                      "default (no-slip wall edges use HLLC whatever this setting)", RuntimeWarning, stacklevel=2)
    for name, value, allowed in (("riemann_solver", riemann_solver, ("hllc", "hlle")),
                                 ("reconstruction", reconstruction, ("linear", "constant")),
                                 ("limiter", limiter, ("venkatakrishnan", "barth_jespersen", "none"))):
        if value not in allowed:
            raise ValueError(f"{name} must be one of {allowed}, not {value!r}")
    if not isinstance(carbuncle_remedy, (bool, np.bool_)):
        raise TypeError("carbuncle_remedy must be True or False")
    courant = _number(courant_number, "courant_number")
    if courant > 1.0:
        raise ValueError("courant_number must be in (0, 1]")
    if isinstance(max_steps, (bool, np.bool_)) or not isinstance(max_steps, (int, np.integer)):
        raise TypeError("max_steps must be a positive integer")
    if max_steps < 1:
        raise ValueError("max_steps must be a positive integer")
    times = _times(end_time, output_times)
    axisymmetric = _flow_coordinates.is_axisymmetric(coordinate_system)
    if axisymmetric and transport_model is not None:
        raise ValueError("coordinate_system='axisymmetric' takes the Euler equations only (transport_model=None): the "
                         "viscous terms are planar")
    geo = _Geometry(mesh, dict(boundary_conditions), axisymmetric)
    count = len(geo.area)
    rho = _field(initial_mass_density, geo.centroid, (count,), "initial_mass_density")
    if not callable(initial_velocity) and (np.ndim(initial_velocity) == 0 or np.shape(initial_velocity)[-1] != 2):
        raise TypeError("initial_velocity must have two components (m/s): (u, v) or a (T, 2) array")
    vel = _field(initial_velocity, geo.centroid, (count, 2), "initial_velocity")
    p = _field(initial_pressure, geo.centroid, (count,), "initial_pressure")
    if np.any(rho <= 0) or np.any(p <= 0):
        raise ValueError("initial_mass_density and initial_pressure must be > 0 in every cell")
    g, R = gas.heat_capacity_ratio, gas.specific_gas_constant
    rho_ref, p_ref = float(rho.max()), float(p.max())
    for cond in boundary_conditions.values():
        if isinstance(cond, SupersonicInflow):
            rho_ref, p_ref = max(rho_ref, cond.mass_density), max(p_ref, cond.pressure)
        elif isinstance(cond, SubsonicInflow):
            p_ref = max(p_ref, cond.total_pressure)
            rho_ref = max(rho_ref, cond.total_pressure / (R * cond.total_temperature))
        elif isinstance(cond, SubsonicOutflow):
            p_ref = max(p_ref, cond.pressure)
    scales = (rho_ref, p_ref, float(np.sqrt(g * p_ref / rho_ref)))
    boundary = _Boundary(geo, boundary_conditions, gas)
    for idx, cond, tag in boundary.groups:
        if isinstance(cond, SupersonicInflow):
            c_in = np.sqrt(g * cond.pressure / cond.mass_density)
            speed = float(np.hypot(*cond.prescribed_velocity))
            if speed < c_in:
                warnings.warn(f"SupersonicInflow {tag!r}: the given state is subsonic (Mach {speed / c_in:.3g}); a "
                              "subsonic inlet fixes too much with every variable given (use SubsonicInflow)",
                              RuntimeWarning, stacklevel=2)
    scheme = _Scheme(geo, boundary, gas, riemann_solver, bool(carbuncle_remedy), reconstruction, limiter, scales,
                     transport_model)
    U = _conserved(rho, vel[:, 0], vel[:, 1], p, g)
    out = [U.copy()]
    counts_at = [_frozen_counts(boundary.by_tag)]
    walls = []
    impulse = np.zeros((len(boundary.groups), 2))
    residuals = []
    step_times, mass_flows, forces, signal, pressures = [], [], [], [], []   # per step: end time, RK3-weighted
    # fluxes and boundary pressure integrals, max |u| + c
    last_growth = {name: {} for name in _MISUSE_COUNTS}   # count -> tag -> end time of the last step it grew
    before = {name: dict(counts) for name, counts in boundary.by_tag.items()}
    outflows = any(isinstance(cond, SubsonicOutflow) for _idx, cond, _tag in boundary.groups)
    entry, fastest_entry = [], {}   # per step: {SubsonicOutflow tag: fastest inward Mach}; tag -> (Mach >= 1, t)
    t, step, w2 = 0.0, 0, _stage_two_weight()
    area = geo.volume                                  # the RMS weight: area (planar) or r A (axisymmetric)

    def cause():
        """A SupersonicInflow that the last good state U no longer fits: gas inside its edges that is subsonic
        toward the domain (a shock or a back pressure has reached the inlet)."""
        r, uu, vv, pp = _primitive(U, g)
        for idx, cond, tag in boundary.groups:
            if isinstance(cond, SupersonicInflow):
                cells, n = geo.b_cell[idx], geo.b_n[idx]
                inward = -(uu[cells] * n[:, 0] + vv[cells] * n[:, 1]) / np.sqrt(g * pp[cells] / r[cells])
                if np.any(inward < 1.0):
                    return (f"The gas at SupersonicInflow {tag!r} is no longer supersonic toward the domain at "
                            f"{int(np.sum(inward < 1.0))} of its {len(idx)} edges (a shock or a back pressure has "
                            "reached the inlet), so the state it fixes no longer fits the flow: use SubsonicInflow "
                            "there, a lower back pressure or a longer domain.")
        return ""

    def backflow():
        """Gas that entered through a SubsonicOutflow before a positivity stop: the cause to name (a smaller Courant
        number or a finer mesh does not cure it)."""
        entered = {tag: n for tag, n in boundary.outflow_backflow_by_tag.items() if n}
        if not entered:
            return ""
        return ("Gas had entered through the SubsonicOutflow " + ", ".join(f"{tag!r} ({n:,} edge-stages)" for tag, n
                in entered.items()) + " before the stop: an outflow fixes its pressure alone, and the gas that enters "
                "there takes the state inside, which can feed itself until the pressure is gone (a nozzle with a shock "
                "in its diverging part); a smaller Courant number or a finer mesh does not cure this.")
    def vacuum(error, stage, at_step):
        centroid = tuple(geo.centroid[error.cell])
        where = (f"next to the cell at ({centroid[0]:.6g}, {centroid[1]:.6g}) m in stage {stage} of step {at_step} "
                 f"(t = {t:.6g} s)")
        if error.kind == "supersonic":
            out = ValueError(f"SubsonicMassFluxInflow {error.tag!r} {where}: the mass flux needs an inflow at or above "
                             "the sound speed of prescribed_temperature against the pressure inside, which a subsonic "
                             "inflow cannot give (use SupersonicInflow, or a smaller mass_flux)")
            out.time, out.step, out.stage, out.centroid = t, at_step, stage, centroid
            return out
        text = (f"pressure <= 0 in the SubsonicVelocityInflow {error.tag!r} ghost {where}: the gas "
                "inside moves away from the inlet into the domain faster than the inlet supplies it at the given "
                "velocity (a vacuum); the solve stops instead of clipping")
        out = CompressibleFlowPositivityError(text)
        out.time, out.step, out.stage, out.centroid, out.quantity = t, at_step, stage, centroid, "pressure"
        return out

    def residual(V, stage):
        try:
            return scheme.residual(V)
        except _InletVacuum as error:
            raise vacuum(error, stage, step) from None

    def wall_values(V, at_step):
        try:
            return scheme.wall_values(V)
        except _InletVacuum as error:
            raise vacuum(error, 1, at_step) from None

    def check(V, stage):
        r, uu, vv, pp = _primitive(V, g)
        for name, q in (("density", r), ("pressure", pp)):
            bad = ~(q > 0)
            if bad.any():
                if limits is not None:
                    limits.refuse(U, t, cause)                # it had broken up before: that is the cause to name
                raise _positivity_error(t, step, stage, tuple(geo.centroid[np.argmax(bad)]), name,
                                        cause() or backflow())

    limits = _Limits(geo, boundary, gas, U) if transport_model is None else None      # viscosity and walls exchange heat
    if limits is not None and not limits.known:
        limits = None
    if transport_model is not None:
        walls.append(wall_values(U, 0))
    for target in times[1:]:
        while target - t > 1e-14 * target:
            if step >= max_steps:
                raise ValueError(f"max_steps = {max_steps} reached at t = {t:.6g} s")
            dt = min(scheme.time_step(U, courant), target - t)
            k1 = residual(U, 1)
            residuals.append(float(np.sqrt(np.sum(area * k1[:, 0] ** 2) / area.sum())))
            m1, q1, s1 = scheme.boundary_momentum, scheme.boundary_mass, scheme.boundary_pressure
            U1 = U + dt * k1
            check(U1, 1)
            U2 = 0.75 * U + w2 * (U1 + dt * residual(U1, 2))
            m2, q2, s2 = scheme.boundary_momentum, scheme.boundary_mass, scheme.boundary_pressure
            check(U2, 2)
            U = U / 3.0 + 2.0 / 3.0 * (U2 + dt * residual(U2, 3))
            impulse += dt * (m1 / 6.0 + m2 / 6.0 + 2.0 / 3.0 * scheme.boundary_momentum)    # SSP-RK3 weights
            check(U, 3)
            t += dt
            step += 1
            step_times.append(t)
            signal.append(scheme.signal_speed)
            forces.append(m1 / 6.0 + m2 / 6.0 + 2.0 / 3.0 * scheme.boundary_momentum)
            mass_flows.append(q1 / 6.0 + q2 / 6.0 + 2.0 / 3.0 * scheme.boundary_mass)
            pressures.append(s1 / 6.0 + s2 / 6.0 + 2.0 / 3.0 * scheme.boundary_pressure)
            if outflows:
                entry.append(_outflow_entry_mach(geo, U, g, boundary.groups))
                for tag, mach in entry[-1].items():
                    if mach >= 1.0 and mach > fastest_entry.get(tag, (0.0, 0.0))[0]:
                        fastest_entry[tag] = (mach, t)
            for name, counts in boundary.by_tag.items():
                for tag, n in counts.items():
                    if n != before[name].get(tag, 0):
                        last_growth[name][tag] = t
                        before[name][tag] = n
            if limits is not None:
                limits.broken(U, t)
        t = target
        if limits is not None:
            limits.refuse(U, t, cause)
        out.append(U.copy())
        counts_at.append(_frozen_counts(boundary.by_tag))
        if transport_model is not None:
            walls.append(wall_values(U, step))
    turn = (1.0 if INJECT["axis_without_two_pi"] else 2.0 * np.pi) if axisymmetric else 1.0
    flow_unit = "kg/s" if axisymmetric else "kg/(s m)"
    net_inflow = {tag: turn * q for tag, q in _net_inflow(boundary.groups, step_times, mass_flows, float(times[0]),
                                                           float(times[-1]),
                                                           _outflow_scale(geo, U, g, boundary.groups)).items()}
    if limits is not None and limits.first is not None:
        _judge_broken_run(limits.first, net_inflow, float(times[-1]), flow_unit, cause)
    supersonic = _supersonic_entry(step_times, entry, float(times[0]), float(times[-1]), net_inflow)
    if supersonic:
        tags = ", ".join(f"{tag!r} (at Mach {mach:.3g}, Mach 1 or faster for {share:.0%} of that time, "
                         f"{net_inflow[tag]:.3g} {flow_unit} in)" for tag, (share, mach) in supersonic.items())
        error = CompressibleFlowCollapseError(
            f"the boundary does not determine the answer: over the last tenth of the run gas flows in through the "
            f"SubsonicOutflow {tags} faster than sound; entering so, all of its characteristics come from outside and "
            f"the outflow gives only its pressure, so this is no answer. {_OUTFLOW_ADVICE[0].upper()}"
            f"{_OUTFLOW_ADVICE[1:]}")
        error.time, error.since, error.centroid, error.quantity = float(times[-1]), None, None, "outflow entry Mach"
        error.cause = ""
        raise error
    for tag, ignored in boundary.ignored_outflow_pressure.items():
        if ignored:
            warnings.warn(f"SubsonicOutflow {tag!r}: the outflow was supersonic and the given pressure was not above "
                          f"the normal-shock pressure at {ignored} edge-stages, so it had no effect there; use "
                          "SupersonicOutflow for a supersonic exit, or a higher pressure to drive a shock upstream",
                          RuntimeWarning, stacklevel=2)
    for tag, entering in boundary.outflow_backflow_by_tag.items():
        if entering:
            still = (f" Over the last tenth of the run gas still flows in on the whole ({net_inflow[tag]:.3g} "
                     f"{flow_unit}): this answer is not determined" if tag in net_inflow else
                     " Gas that enters only while the flow starts, or in a small share of the outflow, can come "
                     "with a correct answer")
            if tag in fastest_entry:
                mach, when = fastest_entry[tag]
                still += (f". The gas next to it once entered at Mach {mach:.3g} (t = {when:.6g} s), faster than "
                          "sound, where the outflow does not determine it")
            warnings.warn(f"SubsonicOutflow {tag!r}: gas entered through the outflow at {entering} edge-stages. "
                          "This outflow fixes only the pressure, so the temperature and speed of the gas that enters "
                          f"are not determined, and the result depends on them; {_OUTFLOW_ADVICE}.{still}",
                          RuntimeWarning, stacklevel=2)
    final = np.stack(_primitive(U, g), axis=1)
    shocked_at_end = {}
    for idx, cond, tag in boundary.groups:
        if isinstance(cond, SupersonicInflow):
            nn = geo.b_n[idx]
            c_given = np.sqrt(g * cond.pressure / cond.mass_density)
            entering = int(np.sum(-(nn @ np.asarray(cond.prescribed_velocity)) / c_given >= 1.0))
            if entering:
                shocked_at_end[tag] = (int(np.sum(_shocked_inflow(final[geo.b_cell[idx]], nn, cond, g))), entering)
    for tag, n in boundary.by_tag["shocked_inflow_edge_stages"].items():
        if n:
            k, e = shocked_at_end.get(tag, (0, 0))
            warnings.warn(f"SupersonicInflow {tag!r}: at {n} edge-stages the gas next to it was not supersonic into the "
                          f"domain ({k} of its {e} supersonically entering edges at the end): a shock reached the "
                          "inflow, so the prescribed state is not the flow upstream (a duct that cannot swallow its "
                          "inflow, or a back pressure that drives a shock out); start the domain further upstream",
                          RuntimeWarning, stacklevel=2)
    for idx, cond, tag in boundary.groups:
        if isinstance(cond, SubsonicOutflow):
            held = _held_shock_edges(geo, final, idx, cond.pressure, g, float(times[-1]))
            if held:
                warnings.warn(f"SubsonicOutflow {tag!r}: a shock driven by its pressure may be held at the exit by the "
                              f"mesh (at {held} of its {len(idx)} edges the gas within four cell layers is still "
                              "supersonic although the shock the given pressure drives into it should have moved "
                              "more than two cells upstream by the end); a finer mesh at the outlet lets it move",
                              RuntimeWarning, stacklevel=2)
    for tag, leaving in boundary.velocity_backflow_by_tag.items():
        if leaving:
            name = type(boundary_conditions[tag]).__name__
            warnings.warn(f"{name} {tag!r}: the gas next to the inlet moved outward, toward it, at {leaving} "
                          "edge-stages; gas leaving through the inlet does this, and so does a start-up overshoot when "
                          "the gas inside moves away from the inlet much faster than the inflow (the inlet then pushes "
                          "like a piston); if it persists, move the boundary further away", RuntimeWarning,
                          stacklevel=2)
    states = np.stack(out)
    rho, u, v, p = _primitive(states, g)
    c = np.sqrt(g * p / rho)
    final_mach = np.sqrt(u[-1] ** 2 + v[-1] ** 2) / c[-1]
    slow = (final_mach > _AT_REST) & (final_mach < _LOW_MACH)
    if slow.sum() > 0.5 * len(final_mach):
        warnings.warn(f"low Mach number: {slow.mean():.0%} of the cells move at Mach {_AT_REST:g} to {_LOW_MACH} at the "
                      "end; this scheme has no low-Mach correction and its pressure error grows as the Mach number "
                      "falls (see the page's Limitations)", RuntimeWarning, stacklevel=2)
    arrays = dict(time=times, cell_centroids=geo.centroid, density=rho, velocity=np.stack([u, v], axis=-1),
                  pressure=p, temperature=p / (rho * R), mach_number=np.sqrt(u * u + v * v) / c,
                  density_residual=np.asarray(residuals), boundary_impulse_per_depth=impulse,
                  step_time=np.asarray(step_times, dtype=float), step_signal_speed=np.asarray(signal, dtype=float),
                  boundary_mass_flow_per_depth=np.asarray(mass_flows, dtype=float).reshape(len(step_times), len(boundary.groups)),
                  boundary_force_per_depth=np.asarray(forces, dtype=float).reshape(len(step_times), len(boundary.groups), 2),
                  boundary_pressure_integral_per_depth=np.asarray(pressures, dtype=float).reshape(
                      len(step_times), len(boundary.groups)))
    nw = len(scheme.walls.edges) if transport_model is not None else 0
    arrays.update(
        wall_edge_midpoints=scheme.walls.midpoints if nw else np.zeros((0, 2)),
        wall_traction=np.stack([a for a, _s, _h in walls]) if walls else np.zeros((len(times), 0, 2)),
        wall_shear_stress=np.stack([b for _a, b, _h in walls]) if walls else np.zeros((len(times), 0)),
        inward_heat_flux=np.stack([h for _a, _s, h in walls]) if walls else np.zeros((len(times), 0)))
    for a in arrays.values():
        a.flags.writeable = False
    counts = dict(step_count=step, first_order_cell_stages=scheme.first_order_stages,
                  first_order_cells=int(geo.singular.sum()), extrapolated_inflow_edge_stages=scheme.extrapolated_inflow,
                  clipped_inflow_edge_stages=boundary.clipped_inflow,
                  ignored_outflow_pressure_edge_stages=sum(boundary.ignored_outflow_pressure.values()),
                  outflow_backflow_edge_stages=boundary.outflow_backflow,
                  shocked_inflow_edge_stages=boundary.shocked_inflow,
                  shocked_inflow_edges_at_end_by_tag=MappingProxyType(dict(sorted(shocked_at_end.items()))),
                  front_stagnation_by_tag=MappingProxyType(
                      {} if INJECT["no_front_stagnation"] else _front_stagnation(geo, final, boundary.groups, g)),
                  disturbed_inflow_by_tag=MappingProxyType(
                      {} if INJECT["no_disturbed_inflow"] else _disturbed_inflow(geo, final, boundary.groups)),
                  misuse_edge_stages_by_tag=_frozen_counts(boundary.by_tag),
                  misuse_edge_stages_by_tag_at_times=tuple(counts_at),
                  misuse_last_time_by_tag=_frozen_counts(last_growth),
                  velocity_inflow_backflow_edge_stages=boundary.velocity_backflow,
                  outflow_net_inflow_by_tag=MappingProxyType(dict(sorted(net_inflow.items()))))
    if axisymmetric:
        total = turn * np.asarray(impulse)
        total[:, 0] = 0.0                                   # the r component cancels over the revolution
        force = turn * np.asarray(arrays["boundary_force_per_depth"])
        force[:, :, 0] = 0.0
        totals = dict(boundary_impulse=total, boundary_force=force,
                      boundary_mass_flow=turn * np.asarray(arrays["boundary_mass_flow_per_depth"]),
                      boundary_pressure_integral=turn * np.asarray(arrays["boundary_pressure_integral_per_depth"]))
        for a in totals.values():
            a.flags.writeable = False
        for key in ("wall_edge_midpoints", "wall_traction", "wall_shear_stress", "inward_heat_flux",
                    "boundary_impulse_per_depth", "boundary_force_per_depth", "boundary_mass_flow_per_depth",
                    "boundary_pressure_integral_per_depth"):
            arrays.pop(key)
        return CompressibleFlowAxisymmetricResult(
            **arrays, **totals, boundary_tags=tuple(tag for _i, _c, tag in boundary.groups), **counts)
    return CompressibleFlow2DResult(**arrays, boundary_tags=tuple(tag for _i, _c, tag in boundary.groups), **counts)
