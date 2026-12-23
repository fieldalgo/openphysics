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
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from ._public import ResultSurface, refuse_text
from .core.backend import is_live
from .core.triangles import edge_table, triangle_geometry
from .mesh import Mesh

__all__ = ["IdealGas", "AIR", "SupersonicInflow", "SupersonicOutflow", "SubsonicInflow", "SubsonicVelocityInflow", "SubsonicMassFluxInflow",
           "SubsonicOutflow", "SlipWall",
           "NoSlipWall", "ConstantTransport", "SutherlandTransport",
           "Periodic", "CompressibleFlow2DResult", "CompressibleFlowPositivityError", "solve_compressible_flow_2d",
           "CompressibleSteady2DResult", "CompressibleSteadyConvergenceError", "solve_compressible_flow_2d_steady"]

_PRESSURE_RATIO = 1.5            # carbuncle sensor
_VENKATAKRISHNAN_K = 5.0
_CONDITION = 1e12
_PERIODIC_MATCH = 1e-9
_LOW_MACH = 0.2       # below this Mach number HLLC without a low-Mach correction has pressure errors of order M
_AT_REST = 1e-8       # a cell below this Mach number counts as gas at rest (no low-Mach warning)
_MISUSE_COUNTS = ("extrapolated_inflow_edge_stages", "clipped_inflow_edge_stages",
                  "ignored_outflow_pressure_edge_stages", "outflow_backflow_edge_stages")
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


def _positivity_error(time, step, stage, centroid, quantity, cause=""):
    advice = cause or "Lower courant_number or refine the mesh."
    error = CompressibleFlowPositivityError(
        f"{quantity} <= 0 in the cell at ({centroid[0]:.6g}, {centroid[1]:.6g}) m after stage {stage} of step "
        f"{step} (t = {time:.6g} s); the solve stops instead of clipping. {advice}")
    error.time, error.step, error.stage, error.centroid, error.quantity = time, step, stage, centroid, quantity
    return error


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
    its sound speed (gas entering through an outflow; 0 in a correct use); misuse_edge_stages_by_tag: the same four
    counts per boundary tag, {count name: {tag: edge-stages}} (tags with none left out; the totals are the fields above);
    misuse_edge_stages_by_tag_at_times: the same, cumulative from the start, at each instant of ``time``;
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

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "fields"
    UNITS = MappingProxyType({"time": "s", "cell_centroids": "m", "density": "kg/m^3", "velocity": "m/s",
                              "pressure": "Pa", "temperature": "K", "mach_number": "1",
                              "density_residual": "kg/(m^3 s)", "boundary_impulse_per_depth": "N s/m",
                              "wall_edge_midpoints": "m", "wall_traction": "Pa", "wall_shear_stress": "Pa",
                              "inward_heat_flux": "W/m^2"})


# ----------------------------------------------------------------------------------------------- geometry

class _Geometry:
    """Cells, faces (interior, periodic and boundary) and the least-squares stencil of a triangle mesh."""

    def __init__(self, mesh, conditions):
        p, t, area, _, _, _ = triangle_geometry(mesh)
        self.nodes, self.tris, self.area = p, t, area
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
            tag_of[pos] = k
        if np.any(tag_of < 0):
            raise ValueError(f"{int(np.sum(tag_of < 0))} boundary edges have no condition; tag every boundary edge "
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
        keep = ~periodic_edge
        self.b_edge = bnd[keep]
        self.b_cell, self.b_k = cell_l[self.b_edge], local[self.b_edge]
        self.b_n, self.b_len = normal[self.b_edge], length[self.b_edge]
        self.b_mid = mid[self.b_edge]
        self.b_tag = tag_of[keep]
        self.tags = tags
        # per-cell vectors from the centroid to the midpoints of its local edges k (vertices k, k + 1)
        self.r_cell = 0.5 * (q + np.roll(q, -1, axis=1)) - self.centroid[:, None, :]          # (T, 3, 2)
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
        self.v_cell = inc_cell
        self.v_start = np.flatnonzero(np.r_[True, inc_cls[1:] != inc_cls[:-1]])
        position = np.empty(n, dtype=int)
        position[inc_cls[self.v_start]] = np.arange(len(self.v_start))
        self.v_of_cell = position[cls[t]]                                          # (T, 3)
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
    rl, ul, vl, pl = states_l.T
    rr, ur, vr, pr = states_r.T
    nx, ny = n[:, 0], n[:, 1]
    unl, utl = ul * nx + vl * ny, -ul * ny + vl * nx
    unr, utr = ur * nx + vr * ny, -ur * ny + vr * nx
    el = pl / (g - 1.0) + 0.5 * rl * (ul * ul + vl * vl)
    er = pr / (g - 1.0) + 0.5 * rr * (ur * ur + vr * vr)
    cl, cr = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    # Roe averages
    sl_, sr_ = np.sqrt(rl), np.sqrt(rr)
    hl, hr = (el + pl) / rl, (er + pr) / rr
    un_t = (sl_ * unl + sr_ * unr) / (sl_ + sr_)
    ut_t = (sl_ * utl + sr_ * utr) / (sl_ + sr_)
    h_t = (sl_ * hl + sr_ * hr) / (sl_ + sr_)
    c_t = np.sqrt(np.maximum((g - 1.0) * (h_t - 0.5 * (un_t * un_t + ut_t * ut_t)), 1e-300))
    s_l = np.minimum(unl - cl, un_t - c_t)
    s_r = np.maximum(unr + cr, un_t + c_t)
    # rotated conserved states and fluxes (normal, tangential momentum)
    Ul = np.stack([rl, rl * unl, rl * utl, el], axis=1)
    Ur = np.stack([rr, rr * unr, rr * utr, er], axis=1)
    Fl = np.stack([rl * unl, rl * unl * unl + pl, rl * unl * utl, (el + pl) * unl], axis=1)
    Fr = np.stack([rr * unr, rr * unr * unr + pr, rr * unr * utr, (er + pr) * unr], axis=1)
    hlle = (s_r[:, None] * Fl - s_l[:, None] * Fr + (s_l * s_r)[:, None] * (Ur - Ul)) / (s_r - s_l)[:, None]
    hlle = np.where((s_l >= 0)[:, None], Fl, np.where((s_r <= 0)[:, None], Fr, hlle))
    # HLLC
    num = pr - pl + rl * unl * (s_l - unl) - rr * unr * (s_r - unr)
    den = rl * (s_l - unl) - rr * (s_r - unr)
    s_star = _star_speed(num, den)

    def star(r, un, ut, e, p, s):
        factor = r * (s - un) / (s - s_star)
        return np.stack([factor, factor * s_star, factor * ut,
                         factor * (e / r + (s_star - un) * (s_star + p / (r * (s - un))))], axis=1)
    ustar_l = star(rl, unl, utl, el, pl, s_l)
    ustar_r = star(rr, unr, utr, er, pr, s_r)
    hllc = np.where((s_l >= 0)[:, None], Fl,
                    np.where((s_star >= 0)[:, None], Fl + s_l[:, None] * (ustar_l - Ul),
                             np.where((s_r > 0)[:, None], Fr + s_r[:, None] * (ustar_r - Ur), Fr)))
    f = np.where(use_hlle[:, None], hlle, hllc)
    # back to x, y momentum
    fx = f[:, 1] * nx - f[:, 2] * ny
    fy = f[:, 1] * ny + f[:, 2] * nx
    return np.stack([f[:, 0], fx, fy, f[:, 3]], axis=1)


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
        self.eps2 = (_VENKATAKRISHNAN_K * diam) ** 3
        self.first_order_stages = 0
        self.extrapolated_inflow = 0
        # the steady solve differentiates the residual with these switches held: (limiter factors (T, 4),
        # first-order cells (T,), carbuncle-flagged cells (T,) or None); None: evaluated from the state
        self.frozen = None
        self.switches = None

    def _differences(self, w):
        """Unlimited reconstructed changes r_k . grad from the centroid to the three edge midpoints, (T, 3, 4)."""
        geo = self.geo
        rx, ry = geo.lsq_ops[0] @ w, geo.lsq_ops[1] @ w                           # (T, 4) each
        inv = geo.lsq_inv
        gx = inv[:, 0, 0, None] * rx + inv[:, 0, 1, None] * ry
        gy = inv[:, 1, 0, None] * rx + inv[:, 1, 1, None] * ry
        r = geo.r_cell
        return r[:, :, 0, None] * gx[:, None, :] + r[:, :, 1, None] * gy[:, None, :]

    def _limit(self, w, raw):
        """Limiter factors phi (T, 4) for the unlimited changes ``raw`` (T, 3, 4)."""
        if self.limiter == "none":
            return np.ones_like(w)
        geo = self.geo
        around = w[geo.v_cell]
        vmax = np.maximum.reduceat(around, geo.v_start, axis=0)[geo.v_of_cell]       # (T, 3, 4)
        vmin = np.minimum.reduceat(around, geo.v_start, axis=0)[geo.v_of_cell]
        wmax = np.maximum(np.maximum(vmax[:, 0], vmax[:, 1]), vmax[:, 2])
        wmin = np.minimum(np.minimum(vmin[:, 0], vmin[:, 1]), vmin[:, 2])
        dmax, dmin = (wmax - w) / self.scale, (wmin - w) / self.scale
        d2 = raw / self.scale
        bound = np.where(d2 > 0, dmax[:, None, :], dmin[:, None, :])
        with np.errstate(divide="ignore", invalid="ignore"):
            if self.limiter == "barth_jespersen":
                f = np.minimum(1.0, bound / d2)
            else:
                # Venkatakrishnan's ((b^2 + e^2) d + 2 d^2 b) / (d (b^2 + 2 d^2 + b d + e^2)), divided through by d
                bb = bound * bound + self.eps2[:, None, None]
                bd = bound * d2
                f = (bb + 2 * bd) / (bb + 2 * d2 * d2 + bd)
        # scaled variables are of order one: a change below 1e-14 is rounding (and would underflow above)
        f = np.where(np.abs(d2) > 1e-14, np.clip(f, 0.0, 1.0), 1.0)
        return f.min(axis=1)

    def residual(self, U, stats=None):
        """dU/dt (T, 4) and the per-cell flags of first-order fallback."""
        geo, g = self.geo, self.g
        rho, u, v, p = _primitive(U, g)
        w = np.stack([rho, u, v, p], axis=1)
        frozen = self.frozen
        phi = bad = flagged = None
        if self.linear:
            raw = self._differences(w)                                            # singular cells: inv = 0
            phi = self._limit(w, raw) if frozen is None else frozen[0]
            cell_states = w[:, None, :] + phi[:, None, :] * raw                   # (T, 3, 4)
            bad = np.any((cell_states[:, :, 0] <= 0) | (cell_states[:, :, 3] <= 0), axis=1) if frozen is None \
                else frozen[1]
            if bad.any():
                cell_states[bad] = w[bad, None, :]
                self.first_order_stages += int(bad.sum())
        else:
            cell_states = np.broadcast_to(w[:, None, :], (len(w), 3, 4))
        wl, wr = cell_states[geo.f_l, geo.f_kl], cell_states[geo.f_r, geo.f_kr]
        wb = cell_states[geo.b_cell, geo.b_k]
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
            flagged = _shocked_cells(geo, p, self.bnd.ghost(w[geo.b_cell])[:, 3]) if frozen is None else frozen[2]
            use_f = flagged[geo.f_l] | flagged[geo.f_r]
            use_b = flagged[geo.b_cell]
        else:
            use_f, use_b = np.zeros(len(wl), dtype=bool), np.zeros(len(wb), dtype=bool)
        ff = _flux(wl, wr, geo.f_n, g, use_f) * geo.f_len[:, None]
        walls = self.walls.edges if self.transport is not None else np.zeros(0, dtype=int)
        use_b = use_b.copy()
        use_b[walls] = False                       # HLLE at a no-slip wall adds a tangential friction of its own
        fb = _flux(wb, ghost, geo.b_n, g, use_b) * geo.b_len[:, None]
        if len(walls):
            # a no-slip wall passes only its pressure: the momentum flux keeps its normal part, no mass or energy
            n = geo.b_n[walls]
            normal = fb[walls, 1] * n[:, 0] + fb[walls, 2] * n[:, 1]
            fb[walls, 0] = 0.0
            fb[walls, 1], fb[walls, 2] = normal * n[:, 0], normal * n[:, 1]
            fb[walls, 3] = 0.0
        if self.transport is not None:
            fv, fvb = self._viscous(w)
            ff, fb = ff - fv * geo.f_len[:, None], fb - fvb * geo.b_len[:, None]
            self.wall_flux = fb[self.walls.edges] / geo.b_len[self.walls.edges, None]
        self.switches = (phi, bad, flagged)
        dU = geo.face_sum @ ff + geo.bnd_sum @ fb
        self.boundary_momentum = np.stack([fb[idx, 1:3].sum(axis=0) for idx, _c, _t in self.bnd.groups]) \
            if self.bnd.groups else np.zeros((0, 2))
        return dU / geo.area[:, None]

    def time_step(self, U, courant):
        rho, u, v, p = _primitive(U, self.g)
        c = np.sqrt(self.g * p / rho)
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
                  self.bnd.velocity_backflow, dict(self.bnd.velocity_backflow_by_tag))
        self.residual(U)                                 # the counts are of the steps, not of this evaluation
        (self.first_order_stages, self.extrapolated_inflow, self.bnd.clipped_inflow,
         self.bnd.ignored_outflow_pressure, self.bnd.outflow_backflow, self.bnd.outflow_backflow_by_tag,
         self.bnd.by_tag, self.bnd.velocity_backflow, self.bnd.velocity_backflow_by_tag) = counts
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

    def _gradients(self, q):
        """Unlimited least-squares gradients (T, k) of the cell values q (T, k): (gx, gy)."""
        geo = self.geo
        rx, ry = geo.lsq_ops[0] @ q, geo.lsq_ops[1] @ q
        inv = geo.lsq_inv
        return (inv[:, 0, 0, None] * rx + inv[:, 0, 1, None] * ry, inv[:, 1, 0, None] * rx + inv[:, 1, 1, None] * ry)

    def _viscous(self, w):
        """Viscous fluxes (F, 4) and (B, 4) per unit edge length, along the outward normals (owner side)."""
        geo = self.geo
        temp = w[:, 3] / (w[:, 0] * self.R)
        q = np.column_stack([w[:, 1], w[:, 2], temp])
        gx, gy = self._gradients(q)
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


def _setup(mesh, gas, initial_mass_density, initial_velocity, initial_pressure, boundary_conditions, riemann_solver,
           carbuncle_remedy, reconstruction, limiter, transport_model):
    """The checks and objects that the explicit and the steady solves share: (gas, geometry, boundary, scheme,
    the initial conserved state (T, 4))."""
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
                      "default (no-slip wall edges use HLLC whatever this setting)", RuntimeWarning, stacklevel=3)
    for name, value, allowed in (("riemann_solver", riemann_solver, ("hllc", "hlle")),
                                 ("reconstruction", reconstruction, ("linear", "constant")),
                                 ("limiter", limiter, ("venkatakrishnan", "barth_jespersen", "none"))):
        if value not in allowed:
            raise ValueError(f"{name} must be one of {allowed}, not {value!r}")
    if not isinstance(carbuncle_remedy, (bool, np.bool_)):
        raise TypeError("carbuncle_remedy must be True or False")
    geo = _Geometry(mesh, dict(boundary_conditions))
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
                              RuntimeWarning, stacklevel=3)
    scheme = _Scheme(geo, boundary, gas, riemann_solver, bool(carbuncle_remedy), reconstruction, limiter, scales,
                     transport_model)
    U = _conserved(rho, vel[:, 0], vel[:, 1], p, g)
    return gas, geo, boundary, scheme, U


def solve_compressible_flow_2d(mesh, *, gas=None, initial_mass_density, initial_velocity, initial_pressure,
                               boundary_conditions, end_time, output_times=None, courant_number=0.5,
                               riemann_solver="hllc", carbuncle_remedy=True, reconstruction="linear",
                               limiter="venkatakrishnan", transport_model=None, max_steps=10_000_000):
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
    CompressibleFlowPositivityError if a cell's density or pressure would become non-positive.
    """
    courant = _number(courant_number, "courant_number")
    if courant > 1.0:
        raise ValueError("courant_number must be in (0, 1]")
    if isinstance(max_steps, (bool, np.bool_)) or not isinstance(max_steps, (int, np.integer)):
        raise TypeError("max_steps must be a positive integer")
    if max_steps < 1:
        raise ValueError("max_steps must be a positive integer")
    times = _times(end_time, output_times)
    gas, geo, boundary, scheme, U = _setup(mesh, gas, initial_mass_density, initial_velocity, initial_pressure,
                                           boundary_conditions, riemann_solver, carbuncle_remedy, reconstruction,
                                           limiter, transport_model)
    g, R = gas.heat_capacity_ratio, gas.specific_gas_constant
    out = [U.copy()]
    counts_at = [_frozen_counts(boundary.by_tag)]
    walls = []
    impulse = np.zeros((len(boundary.groups), 2))
    residuals = []
    t, step, w2 = 0.0, 0, _stage_two_weight()
    area = geo.area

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
                raise _positivity_error(t, step, stage, tuple(geo.centroid[np.argmax(bad)]), name, cause())

    if transport_model is not None:
        walls.append(wall_values(U, 0))
    for target in times[1:]:
        while target - t > 1e-14 * target:
            if step >= max_steps:
                raise ValueError(f"max_steps = {max_steps} reached at t = {t:.6g} s")
            dt = min(scheme.time_step(U, courant), target - t)
            k1 = residual(U, 1)
            residuals.append(float(np.sqrt(np.sum(area * k1[:, 0] ** 2) / area.sum())))
            m1 = scheme.boundary_momentum
            U1 = U + dt * k1
            check(U1, 1)
            U2 = 0.75 * U + w2 * (U1 + dt * residual(U1, 2))
            m2 = scheme.boundary_momentum
            check(U2, 2)
            U = U / 3.0 + 2.0 / 3.0 * (U2 + dt * residual(U2, 3))
            impulse += dt * (m1 / 6.0 + m2 / 6.0 + 2.0 / 3.0 * scheme.boundary_momentum)    # SSP-RK3 weights
            check(U, 3)
            t += dt
            step += 1
        t = target
        out.append(U.copy())
        counts_at.append(_frozen_counts(boundary.by_tag))
        if transport_model is not None:
            walls.append(wall_values(U, step))
    for tag, ignored in boundary.ignored_outflow_pressure.items():
        if ignored:
            warnings.warn(f"SubsonicOutflow {tag!r}: the outflow was supersonic and the given pressure was not above "
                          f"the normal-shock pressure at {ignored} edge-stages, so it had no effect there; use "
                          "SupersonicOutflow for a supersonic exit, or a higher pressure to drive a shock upstream",
                          RuntimeWarning, stacklevel=2)
    for tag, entering in boundary.outflow_backflow_by_tag.items():
        if entering:
            warnings.warn(f"SubsonicOutflow {tag!r}: gas entered through the outflow at {entering} edge-stages (an "
                          "outflow fixes only the pressure there; move the boundary further away or use an inflow "
                          "condition)", RuntimeWarning, stacklevel=2)
    final = np.stack(_primitive(U, g), axis=1)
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
                  density_residual=np.asarray(residuals), boundary_impulse_per_depth=impulse)
    nw = len(scheme.walls.edges) if transport_model is not None else 0
    arrays.update(
        wall_edge_midpoints=scheme.walls.midpoints if nw else np.zeros((0, 2)),
        wall_traction=np.stack([a for a, _s, _h in walls]) if walls else np.zeros((len(times), 0, 2)),
        wall_shear_stress=np.stack([b for _a, b, _h in walls]) if walls else np.zeros((len(times), 0)),
        inward_heat_flux=np.stack([h for _a, _s, h in walls]) if walls else np.zeros((len(times), 0)))
    for a in arrays.values():
        a.flags.writeable = False
    return CompressibleFlow2DResult(**arrays, boundary_tags=tuple(tag for _i, _c, tag in boundary.groups),
                                    step_count=step, first_order_cell_stages=scheme.first_order_stages,
                                    first_order_cells=int(geo.singular.sum()),
                                    extrapolated_inflow_edge_stages=scheme.extrapolated_inflow,
                                    clipped_inflow_edge_stages=boundary.clipped_inflow,
                                    ignored_outflow_pressure_edge_stages=sum(boundary.ignored_outflow_pressure.values()),
                                    outflow_backflow_edge_stages=boundary.outflow_backflow,
                                    misuse_edge_stages_by_tag=_frozen_counts(boundary.by_tag),
                                    misuse_edge_stages_by_tag_at_times=tuple(counts_at),
                                    velocity_inflow_backflow_edge_stages=boundary.velocity_backflow)


# ----------------------------------------------------------------------------------------------- steady solve

class CompressibleSteadyConvergenceError(RuntimeError):
    """The steady solve did not reach its tolerance. Attributes: ``history`` (one dict per Newton step: the scaled
    residual norm, the CFL number, whether the step was rejected), ``residual`` (the smallest scaled residual norm
    reached, relative to the first) and ``wobble`` (the largest relative change of a primitive over the last ten
    accepted steps: how much the answer still moves where the residual stalls)."""


@dataclass(frozen=True, eq=False)
class CompressibleSteady2DResult(CompressibleFlow2DResult):
    """A steady 2D compressible flow from :func:`solve_compressible_flow_2d_steady`: the fields of
    CompressibleFlow2DResult with one saved state (time ``[0]``; the misuse counts are those of one evaluation of the
    final state, so they count edges, not edge-stages; boundary_impulse_per_depth is zero, a steady state has no
    time integral), plus residual_norms (N + 1,) the scaled residual norm before each Newton step and after the last,
    relative to the first; courant_numbers (N,) the CFL number of each accepted step; rejected_step_count, and
    boundary_force_per_depth (B, 2) N/m: the momentum per unit time the gas passes out through each tag of
    ``boundary_tags``."""

    residual_norms: np.ndarray
    courant_numbers: np.ndarray
    rejected_step_count: int
    boundary_force_per_depth: np.ndarray

    UNITS = MappingProxyType({**CompressibleFlow2DResult.UNITS, "residual_norms": "1", "courant_numbers": "1",
                              "boundary_force_per_depth": "N/m"})


def _dependence(geo):
    """The cells each cell's residual depends on (T, T) as a boolean CSR pattern: its own and its edge neighbours'
    reconstruction, each from the least-squares stencil (limiter factors, first-order cells and carbuncle flags
    held)."""
    n = len(geo.area)
    stencil = (abs(geo.lsq_ops[0]) + abs(geo.lsq_ops[1]) + sp.identity(n, format="csr")).astype(bool).astype(float)
    faces = sp.csr_matrix((np.ones(2 * len(geo.f_l)), (np.concatenate([geo.f_l, geo.f_r]),
                                                       np.concatenate([geo.f_r, geo.f_l]))), shape=(n, n))
    near = (faces + sp.identity(n, format="csr")).astype(bool).astype(float)
    return (near @ stencil).astype(bool).tocsr()


def _colors(pattern):
    """A greedy coloring of the columns of ``pattern`` (CSR, T x T) so that no row depends on two columns of one
    color: (T,) color per column, the number of colors."""
    conflict = (pattern.T.astype(float) @ pattern.astype(float)).tocsr()
    n = pattern.shape[0]
    color = -np.ones(n, dtype=int)
    for j in np.argsort(-np.diff(conflict.indptr), kind="stable"):
        taken = set(color[conflict.indices[conflict.indptr[j]:conflict.indptr[j + 1]]])
        c = 0
        while c in taken:
            c += 1
        color[j] = c
    return color, int(color.max()) + 1


def _local_steps(scheme, U, courant):
    """Pseudo time steps per cell (T,): courant times the cell's own explicit limit."""
    rho, u, v, p = _primitive(U, scheme.g)
    c = np.sqrt(scheme.g * p / rho)
    r = scheme.geo.inscribed
    if scheme.transport is None:
        return courant * r / (np.sqrt(u * u + v * v) + c)
    mu, k = _coefficients(scheme.transport, p / (rho * scheme.R), scheme.cp)
    nu = np.maximum(4.0 / 3.0 * mu, scheme.g * k / scheme.cp) / rho
    return courant * r * r / (r * (np.sqrt(u * u + v * v) + c) + 2.0 * nu)


def _jacobian(scheme, U, R0, pattern, color, ncolor, cons_scale):
    """dR/dU (4T, 4T) CSC by colored finite differences of the residual with its switches held at their values in
    U (unknowns ordered cell-major: 4 i + variable)."""
    phi, bad, flagged = scheme.switches
    n = len(U)
    held = (phi if phi is not None else np.ones((n, 4)), bad if bad is not None else np.zeros(n, dtype=bool),
            flagged if flagged is not None else np.zeros(n, dtype=bool))
    scheme.frozen = held
    rows, cols, vals = [], [], []
    patt_csc = pattern.tocsc()
    try:
        for c in range(ncolor):
            members = np.flatnonzero(color == c)
            sub = patt_csc[:, members].tocoo()                 # rows that depend on a member, and which one
            row_cells, member_of_row = sub.row, members[sub.col]
            for var in range(4):
                h = 1e-7 * cons_scale[var]
                V = U.copy()
                V[members, var] += h
                dR = (scheme.residual(V) - R0) / h               # (T, 4)
                for out in range(4):
                    rows.append(4 * row_cells + out)
                    cols.append(4 * member_of_row + var)
                    vals.append(dR[row_cells, out])
    finally:
        scheme.frozen = None
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(4 * n, 4 * n))


def _factor_bytes(pattern):
    """An estimate of SuperLU's memory for the Jacobian (4 x 4 blocks of ``pattern``): the factors of a scalar matrix
    with the cell pattern (diagonally dominant random values), times 16 entries per block, 12 bytes per entry."""
    rng = np.random.default_rng(0)
    m = pattern.astype(float).tocsr()
    m.data = rng.uniform(-1.0, 1.0, m.nnz)
    m = (m + sp.diags(np.asarray(abs(m).sum(axis=1)).ravel() + 1.0)).tocsc()
    lu = spla.splu(m, permc_spec="COLAMD")
    return 16 * (lu.L.nnz + lu.U.nnz) * 12


_STEADY_RISE = 1.0       # a steady step that raises the scaled residual (by more than this factor) is rejected


def solve_compressible_flow_2d_steady(mesh, *, gas=None, initial_mass_density, initial_velocity, initial_pressure,
                                      boundary_conditions, riemann_solver="hllc", carbuncle_remedy=True,
                                      reconstruction="linear", limiter="venkatakrishnan", transport_model=None,
                                      initial_pseudo_courant_number=10.0, maximum_pseudo_courant_number=1e8,
                                      relative_tolerance=1e-10, iteration_limit=300, direct_unknown_limit=200_000,
                                      memory_limit_bytes=4 * 2 ** 30):
    """The steady state of the same discrete equations as :func:`solve_compressible_flow_2d` (the same residual
    R(U) = dU/dt: fluxes, reconstruction, limiter, boundary conditions, transport), by Newton's method with local
    pseudo time steps: (I / dtau_i - J) dU = R(U), dtau_i = CFL r_i / (|u_i| + c_i) (with the viscous limit), the
    CFL number grown by switched evolution relaxation from ``initial_pseudo_courant_number`` to
    ``maximum_pseudo_courant_number``. J is dR/dU by colored finite differences with the limiter factors, the first-order
    cells and the carbuncle flags held at their current values. Linear solves: SuperLU up to
    ``direct_unknown_limit`` unknowns (4 per cell), refused before factoring when its memory estimate is above
    ``memory_limit_bytes``; GMRES with an incomplete LU above. A step that makes a density or pressure non-positive,
    or raises the scaled residual, is rejected and repeated with a quarter of the CFL number; after 8 in a
    row the solve stops (CompressibleFlowPositivityError for a non-positive state, else
    CompressibleSteadyConvergenceError); nothing is clipped. Converged when the scaled residual norm is at most
    ``relative_tolerance`` times its first value (or at rounding, 1e-12 of the rate c/r) and the last update at most
    1e-10 of the scales; otherwise, after
    ``iteration_limit`` Newton steps, CompressibleSteadyConvergenceError with the history (a limiter that keeps
    switching stalls the residual: that is not convergence). Inputs as solve_compressible_flow_2d, without times.
    A steady solve can converge to a steady state that is unstable (a flow that in time would oscillate, such as
    the cylinder wake above Re about 47): it says nothing about stability. Returns a CompressibleSteady2DResult."""
    start_cfl = _number(initial_pseudo_courant_number, "initial_pseudo_courant_number")
    top_cfl = _number(maximum_pseudo_courant_number, "maximum_pseudo_courant_number")
    if top_cfl < start_cfl:
        raise ValueError("maximum_pseudo_courant_number must be at least initial_pseudo_courant_number")
    tol = _number(relative_tolerance, "relative_tolerance")
    if tol >= 1.0:
        raise ValueError("relative_tolerance must be in (0, 1)")
    for name, value in (("iteration_limit", iteration_limit), ("direct_unknown_limit", direct_unknown_limit),
                        ("memory_limit_bytes", memory_limit_bytes)):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
            raise TypeError(f"{name} must be a positive integer")
        if value < 1:
            raise ValueError(f"{name} must be a positive integer")
    gas, geo, boundary, scheme, U = _setup(mesh, gas, initial_mass_density, initial_velocity, initial_pressure,
                                           boundary_conditions, riemann_solver, carbuncle_remedy, reconstruction,
                                           limiter, transport_model)
    g, R_gas = gas.heat_capacity_ratio, gas.specific_gas_constant
    n = len(geo.area)
    area = geo.area
    rho_s, c_s, _c, p_s = scheme.scale
    cons_scale = np.array([rho_s, rho_s * c_s, rho_s * c_s, p_s / (g - 1.0)])

    def norm(Rv):
        return float(np.sqrt(np.sum(area[:, None] * (Rv / cons_scale) ** 2) / area.sum()))

    def evaluate(V):
        try:
            return scheme.residual(V)
        except _InletVacuum as error:
            raise CompressibleFlowPositivityError(
                f"pressure <= 0 in the {error.condition} {error.tag!r} ghost next to the cell at "
                f"({geo.centroid[error.cell][0]:.6g}, {geo.centroid[error.cell][1]:.6g}) m during the steady solve; "
                "nothing is clipped") from None

    pattern = _dependence(geo)
    color, ncolor = _colors(pattern)
    direct = 4 * n <= direct_unknown_limit
    if direct:
        need = _factor_bytes(pattern)
        if need > memory_limit_bytes:
            raise ValueError(f"the direct solve of the steady Jacobian ({4 * n:,} unknowns) needs about "
                             f"{need / 2 ** 20:,.0f} MiB, above memory_limit_bytes = {memory_limit_bytes / 2 ** 20:,.0f}"
                             " MiB; raise it, or lower direct_unknown_limit to use GMRES with an incomplete LU")
    Rv = evaluate(U)
    first = norm(Rv)
    # rounding: a residual this small is a state the scheme cannot tell from steady (1e-12 of the rate c/r)
    floor = 1e-12 * c_s / float(np.mean(geo.inscribed))
    if first == 0.0:
        first = 1.0
    norms, cfls, history, density_res = [norm(Rv) / first], [], [], []
    cfl, rejected_total, rejected_run, last = start_cfl, 0, 0, None
    changes = []
    steps = 0
    while True:
        rel = norms[-1]
        if (rel <= tol or rel * first <= floor) and last is not None and last <= 1e-10:
            break
        if steps >= iteration_limit:
            raise _steady_failure(f"the steady solve did not reach relative_tolerance = {tol:g} in {iteration_limit} "
                                  f"Newton steps", history, norms, changes)
        density_res.append(float(np.sqrt(np.sum(area * Rv[:, 0] ** 2) / area.sum())))
        J = _jacobian(scheme, U, Rv, pattern, color, ncolor, cons_scale)
        while True:
            dtau = _local_steps(scheme, U, cfl)
            A = (sp.diags(np.repeat(1.0 / dtau, 4)) - J).tocsc()
            b = Rv.reshape(-1)
            if direct:
                dU = spla.splu(A, permc_spec="COLAMD").solve(b)
            else:
                ilu = spla.spilu(A, drop_tol=1e-4, fill_factor=10)
                dU, _info = spla.gmres(A, b, M=spla.LinearOperator(A.shape, ilu.solve), rtol=1e-3, restart=60)
            V = U + dU.reshape(n, 4)
            r_, u_, v_, p_ = _primitive(V, g)
            bad = ~((r_ > 0) & (p_ > 0))
            Rnew = None if bad.any() else evaluate(V)
            if bad.any() or norm(Rnew) > _STEADY_RISE * norm(Rv):
                rejected_total += 1
                rejected_run += 1
                history.append({"residual": norms[-1], "courant_number": cfl, "rejected": True})
                if rejected_run >= 8:
                    if bad.any():
                        k = int(np.argmax(bad))
                        quantity = "density" if not r_[k] > 0 else "pressure"
                        error = CompressibleFlowPositivityError(
                            f"{quantity} <= 0 in the cell at ({geo.centroid[k][0]:.6g}, {geo.centroid[k][1]:.6g}) m "
                            f"after 8 rejected steady steps in a row (Newton step {steps}); nothing is clipped. Start "
                            "nearer the flow, or lower initial_pseudo_courant_number")
                        error.time, error.step, error.stage, error.centroid, error.quantity = (
                            0.0, steps, 0, tuple(geo.centroid[k]), quantity)
                        raise error
                    raise _steady_failure("the steady solve rejected 8 steps in a row (each raised the residual)",
                                          history, norms, changes)
                cfl = max(cfl / 4.0, 1e-12)
                continue
            break
        rejected_run = 0
        last = float(np.max(np.abs(dU.reshape(n, 4)) / cons_scale))
        w_old, w_new = np.stack(_primitive(U, g), axis=1), np.stack(_primitive(V, g), axis=1)
        changes.append(float(np.max(np.abs(w_new - w_old) / scheme.scale)))
        U, Rv = V, Rnew
        steps += 1
        cfls.append(cfl)
        norms.append(norm(Rv) / first)
        history.append({"residual": norms[-1], "courant_number": cfl, "rejected": False})
        cfl = min(top_cfl, cfl * norms[-2] / max(norms[-1], 1e-300))
    # the misuse counts and the wall values of the final state, from one evaluation
    scheme.first_order_stages = scheme.extrapolated_inflow = 0
    boundary.clipped_inflow = boundary.outflow_backflow = boundary.velocity_backflow = 0
    boundary.ignored_outflow_pressure, boundary.outflow_backflow_by_tag = {}, {}
    boundary.velocity_backflow_by_tag = {}
    boundary.by_tag = {name: {} for name in _MISUSE_COUNTS}
    evaluate(U)
    force = scheme.boundary_momentum.copy()
    walls = scheme.wall_values(U) if transport_model is not None else None
    for tag, leaving in boundary.velocity_backflow_by_tag.items():
        if leaving:
            warnings.warn(f"{type(boundary_conditions[tag]).__name__} {tag!r}: the gas next to the inlet moves outward, "
                          f"toward it, at {leaving} edges of the steady state", RuntimeWarning, stacklevel=2)
    for tag, entering in boundary.outflow_backflow_by_tag.items():
        if entering:
            warnings.warn(f"SubsonicOutflow {tag!r}: gas enters through the outflow at {entering} edges of the steady "
                          "state", RuntimeWarning, stacklevel=2)
    states = U[None]
    rho, u, v, p = _primitive(states, g)
    c = np.sqrt(g * p / rho)
    final_mach = np.sqrt(u[-1] ** 2 + v[-1] ** 2) / c[-1]
    slow = (final_mach > _AT_REST) & (final_mach < _LOW_MACH)
    if slow.sum() > 0.5 * len(final_mach):
        warnings.warn(f"low Mach number: {slow.mean():.0%} of the cells move at Mach {_AT_REST:g} to {_LOW_MACH} in the "
                      "steady state; this scheme has no low-Mach correction and its pressure error grows as the Mach "
                      "number falls (see the page's Limitations)", RuntimeWarning, stacklevel=2)
    nw = len(scheme.walls.edges) if transport_model is not None else 0
    arrays = dict(time=np.array([0.0]), cell_centroids=geo.centroid, density=rho, velocity=np.stack([u, v], axis=-1),
                  pressure=p, temperature=p / (rho * R_gas), mach_number=np.sqrt(u * u + v * v) / c,
                  density_residual=np.asarray(density_res), boundary_impulse_per_depth=np.zeros_like(force),
                  wall_edge_midpoints=scheme.walls.midpoints if nw else np.zeros((0, 2)),
                  wall_traction=walls[0][None] if walls is not None else np.zeros((1, 0, 2)),
                  wall_shear_stress=walls[1][None] if walls is not None else np.zeros((1, 0)),
                  inward_heat_flux=walls[2][None] if walls is not None else np.zeros((1, 0)),
                  residual_norms=np.asarray(norms), courant_numbers=np.asarray(cfls), boundary_force_per_depth=force)
    for a in arrays.values():
        a.flags.writeable = False
    frozen_counts = _frozen_counts(boundary.by_tag)
    return CompressibleSteady2DResult(**arrays, boundary_tags=tuple(tag for _i, _c, tag in boundary.groups),
                                      step_count=steps, first_order_cell_stages=scheme.first_order_stages,
                                      first_order_cells=int(geo.singular.sum()),
                                      extrapolated_inflow_edge_stages=scheme.extrapolated_inflow,
                                      clipped_inflow_edge_stages=boundary.clipped_inflow,
                                      ignored_outflow_pressure_edge_stages=sum(boundary.ignored_outflow_pressure.values()),
                                      outflow_backflow_edge_stages=boundary.outflow_backflow,
                                      misuse_edge_stages_by_tag=frozen_counts,
                                      misuse_edge_stages_by_tag_at_times=(frozen_counts,),
                                      velocity_inflow_backflow_edge_stages=boundary.velocity_backflow,
                                      rejected_step_count=rejected_total)


def _steady_failure(text, history, norms, changes):
    error = CompressibleSteadyConvergenceError(
        f"{text}; the residual fell to {min(norms):.3g} of its first value and the answer still moves by "
        f"{max(changes[-10:]) if changes else float('nan'):.3g} of its scales per step over the last ten steps "
        "(not converged; no result is returned)")
    error.history, error.residual = list(history), float(min(norms))
    error.wobble = float(max(changes[-10:])) if changes else float("nan")
    return error
