# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thin-film flow by the Reynolds equation on a planar triangle mesh of the film's mid-surface, in SI.

Explicit submodule only (``from galerkin import thin_film``). See docs/packages/galerkin/thin_film.md.

- ``solve_liquid_film``: steady, incompressible, with mass-conserving (JFO) cavitation, the Swift-Stieber condition, or
  no cavitation. ``solve_transient_liquid_film``: the same film with a gap given in time, backward Euler.
- ``solve_gas_film``: steady, isothermal, compressible, with slip at small gaps.
- ``solve_squeeze_film``: small harmonic gap motion of a gas film about ambient pressure; spring and damping.
- ``film_resultant``: the integral of a pressure times a direction, for the load of a wrapped (journal) film.

With the gap h, the mean wall velocity U = (U_lower + U_upper)/2 and the film fraction theta,

    div(-(h^3/(12 mu)) grad p + theta h U) + d(theta h)/dt = 0,   p >= p_c, theta <= 1, (p - p_c)(1 - theta) = 0.

P1 pressure on vertex-centred control volumes (the median dual): the pressure term is the P1 stiffness matrix with the
exact mean of h^3 in every triangle, the wall-driven flux crosses every dual face with h linear in the triangle and
theta of the upwind node. Every node's balance is therefore exact up to the linear solve. The gap may jump between triangles.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import math
import warnings

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from .mesh import Mesh, refuse_untagged
from .core.checks import readonly_copy
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["LiquidFilmResult", "TransientLiquidFilmResult", "GasFilmResult", "SqueezeFilmResult", "ThinFilmWarning",
           "ThinFilmConvergenceError", "solve_liquid_film", "solve_transient_liquid_film", "solve_gas_film",
           "solve_squeeze_film", "film_resultant"]

#: limits of the validity checks (docs/packages/galerkin/thin_film.md, "When the thin-film assumption fails")
SLOPE_LIMIT = 0.3
ASPECT_LIMIT = 0.025
INERTIA_LIMIT = 1.0
TURBULENCE_LIMIT = 1000.0
KNUDSEN_LIMITS = MappingProxyType({"none": 0.01, "first-order": 0.1, "veijola": 880.0})
PECLET_LIMIT = 2.0
AMPLITUDE_LIMIT = 0.1
LOWEST_PRESSURE = -101325.0
#: the gap's change along the pressure gradient within one triangle, above which a run warns, and the value its advice aims at
GAP_RATIO_LIMIT = 1.3
GAP_RATIO_ADVICE = 1.25

ACTIVE_SET_ITERATIONS = 400                       # and one more for every node: a front can move one cell per iteration
NEWTON_ITERATIONS = 60
NEWTON_TOLERANCE = 1e-11

_PAIRS = ((0, 1), (1, 2), (2, 0))
# degree-4 rule on a triangle, six points (Dunavant): barycentric coordinates and weights of sum 1
_A1, _B1, _W1 = 0.108103018168070, 0.445948490915965, 0.223381589678011
_A2, _B2, _W2 = 0.816847572980459, 0.091576213509771, 0.109951743655322
_QP = np.array([[_A1, _B1, _B1], [_B1, _A1, _B1], [_B1, _B1, _A1], [_A2, _B2, _B2], [_B2, _A2, _B2], [_B2, _B2, _A2]])
_QW = np.array([_W1] * 3 + [_W2] * 3)


class ThinFilmWarning(UserWarning):
    """A number of the solution is outside the range in which the thin-film model holds. ``code`` names the number, as ``validity`` does."""
    code = None


class ThinFilmConvergenceError(RuntimeError):
    """The cavitation set or the Newton iteration of the gas film did not settle."""


# -- results -----------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class LiquidFilmResult(ResultSurface):
    """A steady liquid film. Arrays are read-only.

    pressure (N,) Pa; film_fraction (N,), 1 in full film (always 1 unless ``"mass-conserving"``); cavitated (N,) bool, the
    nodes held at the cavitation pressure; outward_volumetric_flow_rate {tag: m^3/s} through every prescribed edge;
    force, int p dA in N, and moment (int y p dA, -int x p dA) in N m about the origin; film_friction_force
    {"lower", "upper"}: (2,) N, the shear force of the film on that wall; balance_residual, the sum of all flows over the
    sum of their magnitudes, or over the largest flow through a control volume if that is larger. With ``"reynolds"`` it is the liquid the condition creates in the ruptured zone, not an error of the
    solve. validity: the numbers behind the warnings (None: not checked).
    """
    pressure: np.ndarray
    film_fraction: np.ndarray
    cavitated: np.ndarray
    cavitation: str
    outward_volumetric_flow_rate: Mapping
    force: float
    moment: np.ndarray
    film_friction_force: Mapping
    balance_residual: float
    iterations: int
    validity: Mapping

    UNITS = MappingProxyType({"pressure": "Pa", "film_fraction": "1", "outward_volumetric_flow_rate": "m^3/s", "force": "N",
                              "moment": "N m", "film_friction_force": "N", "balance_residual": "1"})


@dataclass(frozen=True)
class TransientLiquidFilmResult(ResultSurface):
    """A liquid film in time; index 0 is the initial state, whose pressure is not computed (nan). Arrays are read-only.

    time (S+1,) s; pressure, film_fraction, cavitated (S+1, N); outward_volumetric_flow_rate {tag: (S+1,) m^3/s}, the mean over the
    step (nan at 0); fluid_volume (S+1,) m^3; force (S+1,) N; balance_residual (S+1,), the volume change plus the outflow of
    the step over the largest sum of magnitudes of any step.
    """
    time: np.ndarray
    pressure: np.ndarray
    film_fraction: np.ndarray
    cavitated: np.ndarray
    outward_volumetric_flow_rate: Mapping
    fluid_volume: np.ndarray
    force: np.ndarray
    balance_residual: np.ndarray
    validity: Mapping

    UNITS = MappingProxyType({"time": "s", "pressure": "Pa", "film_fraction": "1", "outward_volumetric_flow_rate": "m^3/s",
                              "fluid_volume": "m^3", "force": "N", "balance_residual": "1"})


@dataclass(frozen=True)
class GasFilmResult(ResultSurface):
    """A steady gas film. Arrays are read-only.

    pressure (N,) Pa, absolute; outward_volumetric_flow_rate {tag: m^3/s}, measured at the ambient pressure (the mass flow over the
    ambient density); force, int (p - ambient) dA in N, and its moment about the origin; film_friction_force {"lower", "upper"}: (2,)
    N, or None with ``"veijola"``, whose effective viscosity describes pressure-driven flow only; balance_residual and validity as
    in LiquidFilmResult.
    """
    pressure: np.ndarray
    outward_volumetric_flow_rate: Mapping
    force: float
    moment: np.ndarray
    film_friction_force: Mapping | None
    balance_residual: float
    iterations: int
    validity: Mapping

    UNITS = MappingProxyType({"pressure": "Pa", "outward_volumetric_flow_rate": "m^3/s", "force": "N", "moment": "N m",
                              "film_friction_force": "N", "balance_residual": "1"})


@dataclass(frozen=True)
class SqueezeFilmResult(ResultSurface):
    """The harmonic answer of a gas film to a small gap change, phasors exp(-i omega t). Arrays are read-only.

    pressure (N,) Pa, the complex amplitude for the given displacement; force, int p dA (complex, N), positive when it pushes the
    walls apart; film_stiffness k (N/m) and film_damping_coefficient c (N s/m) of the motion: int p w dA = -(k - i omega c) z
    with w the displacement over its largest magnitude z.
    """
    pressure: np.ndarray
    force: complex
    film_stiffness: float
    film_damping_coefficient: float
    frequency: float
    validity: Mapping

    UNITS = MappingProxyType({"pressure": "Pa", "force": "N", "film_stiffness": "N/m", "film_damping_coefficient": "N s/m",
                              "frequency": "Hz"})


# -- input -------------------------------------------------------------------------------------------------------

def _positive(value, name, allow_zero=False):
    refuse_text(name, value)
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a) or a < 0 or (a == 0 and not allow_zero):
        raise ValueError(f"{name} must be a finite {'nonnegative' if allow_zero else 'positive'} number")
    return float(a)


def _finite(value, name):
    refuse_text(name, value)
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real number")
    return float(a)


def _corner_field(mesh, value, name):
    """(T, 3) corner values of a scalar, nodal array, callback of points, or region table of scalars and callbacks."""
    refuse_text(name, value)
    corners = mesh.nodes[mesh.triangles]
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"{name} is a region table but the mesh has no named regions")
        if set(value) != set(mesh.region_names):
            raise ValueError(f"{name} must name every region of the mesh: {sorted(mesh.region_names)}")
        refuse_untagged(mesh.regions)
        out = np.empty((mesh.num_triangles, 3))
        for index, region in enumerate(mesh.region_names):
            chosen = mesh.regions == index
            out[chosen] = _evaluate(value[region], corners[chosen].reshape(-1, 2), name).reshape(-1, 3)
        return out
    a = value if callable(value) else np.asarray(value)
    if not callable(value) and a.shape == (mesh.num_nodes,):
        return _real(a, name)[mesh.triangles]
    if not callable(value) and a.shape != ():
        raise ValueError(f"{name} must be a scalar, a ({mesh.num_nodes},) nodal array, a callback or a region table")
    return _evaluate(value, corners.reshape(-1, 2), name).reshape(-1, 3)


def _real(value, name):
    a = np.asarray(value)
    if a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite and real")
    return a.astype(float)


def _evaluate(value, points, name):
    a = _real(value(points) if callable(value) else value, name)
    if a.shape not in ((), (len(points),)):
        raise ValueError(f"{name} must give one value per point")
    return np.broadcast_to(a, (len(points),)).astype(float)


def _gap(mesh, value, name="gap"):
    h = _corner_field(mesh, value, name)
    if not np.all(h > 0):
        raise ValueError(f"{name} must be positive everywhere: touching walls are not a thin film")
    return h


def _viscosity(mesh, value):
    refuse_text("dynamic_viscosity", value)
    if isinstance(value, Mapping):
        table = _corner_field(mesh, value, "dynamic_viscosity")[:, 0]
    else:
        table = np.full(mesh.num_triangles, _positive(value, "dynamic_viscosity"))
    if not np.all(table > 0):
        raise ValueError("dynamic_viscosity must be positive")
    return table


def _refuse_texts(tagged, **values):
    for name, value in tagged.items():
        refuse_tagged_text(name, value)
    for name, value in values.items():
        refuse_text(name, value)


def _walls(value):
    """(lower, upper) wall velocities of {"lower": (2,), "upper": (2,)}; a missing wall is at rest."""
    refuse_tagged_text("wall_velocity", value)
    if value is None:
        value = {}
    if not isinstance(value, Mapping) or not set(value) <= {"lower", "upper"}:
        raise ValueError('wall_velocity must be a mapping with the keys "lower" and "upper"')
    out = []
    for wall in ("lower", "upper"):
        v = _real(value.get(wall, (0.0, 0.0)), "wall_velocity")
        if v.shape != (2,):
            raise ValueError(f'wall_velocity["{wall}"] must be two components in m/s')
        out.append(v)
    return out


class _Film:
    """Geometry of the control volumes, joined periodic nodes and prescribed edges of one mesh."""

    def __init__(self, mesh, prescribed, periodic_tags, name="prescribed_pressure"):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a planar galerkin.mesh.Mesh")
        refuse_tagged_text(name, prescribed)
        if not isinstance(prescribed, Mapping) or not prescribed:
            raise ValueError(f"{name} must give at least one edge tag: without a pressure level the solution is not determined")
        self.mesh, self.name = mesh, name
        self.corners = mesh.nodes[mesh.triangles]
        self.area = mesh.areas()
        if not np.all(self.area > 0):
            raise ValueError("the mesh has a triangle of zero area")
        d = np.stack([self.corners[:, 2] - self.corners[:, 1], self.corners[:, 0] - self.corners[:, 2],
                      self.corners[:, 1] - self.corners[:, 0]], axis=1)
        self.gradient = np.stack([-d[..., 1], d[..., 0]], axis=-1) / (2 * self.area[:, None, None])
        self.master = np.arange(mesh.num_nodes)
        joined = self.joined = self._join(periodic_tags)
        unique, index = np.unique(self.master, return_inverse=True)
        self.size, self.node = len(unique), index.reshape(-1)
        self.tri = self.node[mesh.triangles]
        self._edges(prescribed, joined)
        links = coo_matrix((np.ones(3 * len(self.tri)), (self.tri.ravel(), self.tri[:, [1, 2, 0]].ravel())), shape=(self.size, self.size))
        self.pieces, self.piece = connected_components(links, directed=False)
        if name == "prescribed_pressure":                      # a sealed piece of a squeeze film keeps its gas: its pressure is determined
            held = np.zeros(self.pieces, dtype=bool)
            held[self.piece[self.fixed]] = True
            loose = np.flatnonzero(~held[self.piece[self.tri[:, 0]]])
            if len(loose):
                x, y = self.corners[loose[0]].mean(axis=0)
                raise ValueError(f"the film has a separate piece without a {name}, at ({x:.4g}, {y:.4g}): its pressure level is not determined")

    def _tag(self, tag, name):
        if tag not in self.mesh.boundary_edges:
            raise ValueError(f"{name}: the mesh has no boundary edge tag {tag!r}; it has {sorted(self.mesh.boundary_edges)}")
        return self.mesh.boundary_edges[tag]

    def _join(self, periodic_tags):
        if periodic_tags is None:
            return ()
        pair = tuple(periodic_tags)
        if len(pair) != 2 or pair[0] == pair[1] or not all(isinstance(t, str) for t in pair):
            raise ValueError("periodic_tags must be two different boundary edge tags")
        first, second = (np.unique(self._tag(t, "periodic_tags")) for t in pair)
        x = self.mesh.nodes
        shift = x[second].mean(axis=0) - x[first].mean(axis=0)
        size = float(np.max(np.ptp(x, axis=0)))
        if len(first) != len(second):
            raise ValueError("the two periodic edges must have the same nodes")
        distance = np.linalg.norm(x[first][:, None] + shift - x[second][None], axis=2)
        match = np.argmin(distance, axis=1)
        if np.max(distance[np.arange(len(first)), match]) > 1e-9 * size or len(set(match.tolist())) != len(first):
            raise ValueError("the two periodic edges must be translates of each other, node by node")
        self.master[second[match]] = first
        return pair

    def _edges(self, prescribed, joined):
        """Prescribed edges with outward normals; every exterior edge must be known to its triangle."""
        t = self.mesh.triangles
        owner = {}
        for a, b in _PAIRS:
            for k, (i, j) in enumerate(zip(t[:, a].tolist(), t[:, b].tolist())):
                owner.setdefault((min(i, j), max(i, j)), []).append((k, a, b))
        self.tags, self.edge_tri, self.edge_local, self.edge_tag = list(prescribed), [], [], []
        seen = {}
        for position, tag in enumerate(self.tags):
            edges = self._tag(tag, self.name)
            if not len(edges):
                raise ValueError(f"{self.name}: the tag {tag!r} holds no edge")
            for i, j in edges.tolist():
                holders = owner.get((min(i, j), max(i, j)), ())
                if len(holders) != 1:
                    raise ValueError(f"{self.name}: tag {tag!r} must hold exterior edges only")
                if seen.setdefault((min(i, j), max(i, j)), tag) != tag:
                    raise ValueError(f"tags {seen[(min(i, j), max(i, j))]!r} and {tag!r} prescribe the same edge")
                k, a, b = holders[0]
                self.edge_tri.append(k), self.edge_local.append((a, b)), self.edge_tag.append(position)
        self.edge_tri = np.array(self.edge_tri, dtype=int)
        self.edge_local = np.array(self.edge_local, dtype=int).reshape(-1, 2)
        self.edge_tag = np.array(self.edge_tag, dtype=int)
        ends = self.corners[self.edge_tri[:, None], self.edge_local]
        along = ends[:, 1] - ends[:, 0]
        self.edge_normal = np.stack([along[:, 1], -along[:, 0]], axis=1)            # outward (counter-clockwise), times the length
        self.edge_nodes = self.tri[self.edge_tri[:, None], self.edge_local]
        self.open_length = float(np.sum(np.linalg.norm(along, axis=1)))
        self.values = np.zeros(self.size)
        self.fixed = np.zeros(self.size, dtype=bool)
        self.shares = {}                                                                         # node -> prescribing tags
        for position, tag in enumerate(self.tags):
            nodes = np.unique(self.edge_nodes[self.edge_tag == position])
            points = np.zeros((self.size, 2))
            points[self.node[::-1]] = self.mesh.nodes[::-1]
            value = _evaluate(prescribed[tag], points[nodes], self.name)
            clash = self.fixed[nodes] & (np.abs(self.values[nodes] - value) > 1e-12 * (np.abs(value) + np.abs(self.values[nodes])))
            if np.any(clash):
                # a corner between two pressures: the first tag named keeps it
                value = np.where(clash, self.values[nodes], value)
            self.values[nodes], self.fixed[nodes] = value, True
            for n in nodes.tolist():
                self.shares.setdefault(n, []).append(position)

    # -- operators

    def matrix(self, blocks):
        rows = np.repeat(self.tri, 3, axis=1).ravel()
        cols = np.tile(self.tri, (1, 3)).ravel()
        return coo_matrix((blocks.ravel(), (rows, cols)), shape=(self.size, self.size)).tocsr()

    def stiffness(self, mean_conductance):
        gram = np.einsum("tad,tbd->tab", self.gradient, self.gradient)
        return self.matrix(gram * (self.area * mean_conductance)[:, None, None])

    def scatter(self, values):
        return np.bincount(self.tri.ravel(), weights=values.ravel(), minlength=self.size)

    def mass(self, corner=None):
        """int g u v with g linear in every triangle (1 when None)."""
        phi = _QP
        g = np.ones((len(self.area), len(_QW))) if corner is None else corner @ phi.T
        return self.matrix(np.einsum("t,q,tq,qa,qb->tab", self.area, _QW, g, phi, phi))

    def face_flux(self, velocity, corner):
        """For each pair (a, b) of a triangle: U.n times the mean of h over the dual face, positive from a to b."""
        centroid = self.corners.mean(axis=1)
        mean = corner.mean(axis=1)
        out = []
        for a, b in _PAIRS:
            middle = 0.5 * (self.corners[:, a] + self.corners[:, b])
            face = centroid - middle
            normal = np.stack([face[:, 1], -face[:, 0]], axis=1)
            toward = np.einsum("td,td->t", normal, self.corners[:, b] - self.corners[:, a])
            normal *= np.sign(toward)[:, None]
            out.append((a, b, normal @ velocity, 0.5 * (corner[:, a] + corner[:, b]), mean))
        return out

    def carried(self, velocity, corner):
        """dh/dt = -U . grad h of a gap carried along with U, integrated over each control volume; jumps of h between triangles included.

        Across an edge from triangle 1 to 2 the jump contributes -U.n (h2 - h1) = U.n1 h1 + U.n2 h2, n1 and n2 outward: one term per side.
        """
        smooth = -(np.einsum("tad,ta->td", self.gradient, corner) @ velocity)
        out = self.scatter(self.volume(np.repeat(smooth[:, None], 3, axis=1)))
        t = self.mesh.triangles
        ends = np.sort(t[:, _PAIRS], axis=2)                                                              # (T, 3, 2) node pairs
        _, index, count = np.unique(ends.reshape(-1, 2), axis=0, return_inverse=True, return_counts=True)
        inner = count[index.reshape(-1)].reshape(-1, 3) == 2
        if self.joined:                                                                   # the seam of a periodic film is an inner edge
            seam = np.sort(np.concatenate([self.mesh.boundary_edges[tag] for tag in self.joined]), axis=1)
            n = self.mesh.num_nodes
            inner |= np.isin(ends[..., 0] * n + ends[..., 1], seam[:, 0] * n + seam[:, 1])
        for side, (a, b) in enumerate(_PAIRS):
            along = self.corners[:, b] - self.corners[:, a]
            half = 0.5 * (along[:, 1] * velocity[0] - along[:, 0] * velocity[1]) * inner[:, side]
            for i, j in ((a, b), (b, a)):
                out += np.bincount(self.tri[:, i], weights=half * (0.75 * corner[:, i] + 0.25 * corner[:, j]), minlength=self.size)
        return out

    def refuse_drained(self, couette, velocity, pc):
        """A piece of film that the walls carry along and nothing supplies runs empty: it bears no load, and in a ring its film fraction is
        not even determined."""
        if not np.any(velocity):
            return
        fed = np.zeros(self.pieces, dtype=bool)
        rounding = 1e-12 * float(np.max(couette.outflow_scale, initial=0.0))
        fed[self.piece[couette.inflow > rounding]] = True
        fed[self.piece[self.fixed & (self.values > pc)]] = True
        dry = np.flatnonzero(~fed[self.piece[self.tri[:, 0]]])
        if len(dry):
            x, y = self.corners[dry[0]].mean(axis=0)
            raise ValueError(f"nothing supplies the film at ({x:.4g}, {y:.4g}): every prescribed edge there is at the cavitation pressure, which "
                             "only drains, and the walls carry no liquid in through one, so the film runs empty. Prescribe a pressure above "
                             "cavitation_pressure at a groove, an inlet or a side, prescribe the edge through which the walls carry the liquid "
                             'in, or use cavitation="reynolds", which assumes a flooded film')

    def volume(self, corner):
        """int of a corner-linear field over the part of each control volume in each triangle, (T, 3)."""
        w = np.full((3, 3), 7.0 / 108.0) + np.eye(3) * (22.0 / 108.0 - 7.0 / 108.0)
        return self.area[:, None] * (corner @ w)


def cubic_mean(corner):
    """The exact mean over a triangle of the cube of the linear field with these corner values, (T, 3) -> (T,)."""
    a, b, c = corner[:, 0], corner[:, 1], corner[:, 2]
    return (a * a * (a + b + c) + b * b * (a + b + c) + c * c * (a + b + c) + a * b * c) / 10.0


# -- liquid ------------------------------------------------------------------------------------------------------

class _Couette:
    """The wall-driven fluxes of a liquid film: an upwind matrix on theta, the supply and the outflow at prescribed edges."""

    def __init__(self, film, velocity, corner, supply):
        rows, cols, vals = [], [], []
        for a, b, un, mid, mean in film.face_flux(velocity, corner):
            q = un * 0.5 * (mid + mean)
            forward, backward = np.maximum(q, 0.0), np.minimum(q, 0.0)
            i, j = film.tri[:, a], film.tri[:, b]
            rows += [i, i, j, j]
            cols += [i, j, i, j]
            vals += [forward, backward, -forward, -backward]
        self.inflow = np.zeros(film.size)
        self.outflow_scale = np.zeros(0)
        self.edge_in = np.zeros((len(film.edge_tri), 2))
        self.edge_out = np.zeros((len(film.edge_tri), 2))
        if len(film.edge_tri):
            un = film.edge_normal @ velocity
            h = corner[film.edge_tri[:, None], film.edge_local]
            half = 0.5 * un[:, None] * (0.75 * h + 0.25 * h[:, ::-1])
            self.outflow_scale = np.linalg.norm(film.edge_normal, axis=1) * float(np.linalg.norm(velocity)) * h.max(axis=1)
            self.edge_in = np.minimum(half, 0.0) * supply[film.edge_tag][:, None]
            self.edge_out = np.maximum(half, 0.0)
            self.inflow = np.bincount(film.edge_nodes.ravel(), weights=-self.edge_in.ravel(), minlength=film.size)
            rows.append(film.edge_nodes.ravel()), cols.append(film.edge_nodes.ravel()), vals.append(self.edge_out.ravel())
        self.matrix = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                 shape=(film.size, film.size)).tocsr()


def _complementarity(film, K, C, source, storage, cavitation, pc, guess):
    """Solve K p + C theta + storage theta = source with the cavitation condition; returns (p, theta, slack, cavitated, iterations).

    One set decides every node: cavitated (interior: p = p_c and theta free; prescribed at p_c: theta free, no drained outflow) or
    full (theta = 1; interior: p free, prescribed: the outflow free). ``slack`` is the node's unbalanced outflow: the drained flow
    at prescribed nodes, and with "reynolds" the liquid created at nodes held at p_c.
    """
    n = film.size
    fixed, value = film.fixed, film.values - pc
    jfo = cavitation == "mass-conserving"
    T = (C + diags(storage)).tocsr()
    ones = np.ones(n)
    full_load = source - T @ ones
    may = (~fixed | (value <= 0.0)) if jfo else ~fixed
    if cavitation == "none":
        may = np.zeros(n, dtype=bool)
    cavitated = guess & may
    scale_p = np.maximum(K.diagonal(), 1e-300)
    outflow = T.diagonal()
    top = float(np.max(np.abs(outflow))) if n else 0.0
    dead = outflow <= 1e-14 * top                       # no wall-driven outflow and no storage: theta is not determined there
    if jfo:
        may &= ~dead | ~fixed
        cavitated &= may
    seen, single = set(), False
    p = np.where(fixed, value, 0.0)
    limit = ACTIVE_SET_ITERATIONS + n
    for iteration in range(1, limit + 1):
        # unknown per node: p where free and full; chi = 1 - theta where cavitated (jfo); nothing elsewhere
        solve_p = ~fixed & ~cavitated
        solve_t = cavitated & ~dead if jfo else np.zeros(n, dtype=bool)
        p = np.where(fixed, value, 0.0)
        chi = np.zeros(n)
        rhs = full_load - K @ p
        unknown = solve_p | solve_t
        if np.any(unknown):
            columns = K @ diags(solve_p.astype(float)) - T @ diags(solve_t.astype(float))
            index = np.flatnonzero(unknown)
            block = columns[index][:, index].tocsc()
            col_scale = np.where(solve_p, 1.0 / scale_p, 1.0 / np.maximum(outflow, 1e-300))[index]
            block = block @ diags(col_scale)
            row = np.asarray(abs(block).max(axis=1).todense()).ravel()
            if not np.all(row > 0):
                raise ValueError("a part of the film has no prescribed pressure and no flow: the solution is not determined there")
            try:
                lu = splu((diags(1.0 / row) @ block).tocsc())
            except RuntimeError as exc:
                raise ThinFilmConvergenceError("the film's equations became singular while the cavitated zone was sought: a part of the film may "
                                               "have no supply, or no prescribed pressure in reach") from exc
            z = lu.solve(rhs[index] / row)
            z += lu.solve((rhs[index] - block @ z) / row)
            x = np.zeros(n)
            x[index] = z * col_scale
            p, chi = p + np.where(solve_p, x, 0.0), np.where(solve_t, x, 0.0)
        slack = full_load - K @ p + T @ chi             # what must leave the node beyond the resolved fluxes
        # what a full node lacks to stay full: its pressure (free) or its drained outflow (prescribed)
        full_measure = np.where(fixed, slack, p * scale_p)
        # ... and what a ruptured node lacks to stay ruptured (a node without outflow fills as soon as liquid arrives)
        cav_measure = np.where(dead, -slack, chi * outflow) if jfo else -slack
        size = float(np.max(np.abs(full_load))) + float(np.max(np.abs(K @ np.where(fixed, value, 0.0)))) + 1e-300
        tolerance = 1e-13 * size
        to_cavitated = may & ~cavitated & (full_measure < -tolerance)
        to_full = cavitated & (cav_measure < -tolerance)
        change = to_cavitated | to_full
        if not np.any(change):
            theta = 1.0 - chi
            slack = np.where(fixed | ((cavitation == "reynolds") & cavitated), slack, 0.0)
            if cavitation == "reynolds":                   # an edge at p_c only drains: what its ruptured part lacks is created, not drawn in
                slack = np.where(fixed & (value <= 0.0), np.maximum(slack, 0.0), slack)
            return p + pc, theta, slack, cavitated, iteration
        key = cavitated.tobytes()
        single = single or key in seen
        seen.add(key)
        if single:                                              # a cycle: change only the worst node from here on
            measure = np.where(to_cavitated, full_measure, cav_measure) * change
            change = np.zeros(n, dtype=bool)
            change[int(np.argmin(measure))] = True
        cavitated = cavitated ^ change
    raise ThinFilmConvergenceError(f"the cavitated zone did not settle in {limit} iterations")


def _supply(film, table, pc, name="prescribed_film_fraction"):
    out = np.ones(len(film.tags))
    if table is None:
        return out
    refuse_tagged_text(name, table)
    if not isinstance(table, Mapping) or not set(table) <= set(film.tags):
        raise ValueError(f"{name} must map tags of prescribed_pressure to fractions")
    for tag, value in table.items():
        position = film.tags.index(tag)
        out[position] = _fraction(value, name)
        if out[position] < 1.0 and np.all(film.values[film.edge_nodes[film.edge_tag == position]] > pc):
            raise ValueError(f"{name}: the pressure at {tag!r} is above the cavitation pressure, so the film is full there")
    return out


def _fraction(value, name):
    a = _finite(value, name)
    if not 0.0 <= a <= 1.0:
        raise ValueError(f"{name} must lie between 0 and 1")
    return a


def _tag_flows(film, slack, couette, theta):
    """Outflow per tag: the drained flow of its nodes (shared equally between tags at a corner) and the wall-driven flux."""
    flow = np.zeros(len(film.tags))
    for node, tags in film.shares.items():
        for position in tags:
            flow[position] += slack[node] / len(tags)
    if couette is not None:
        edge = np.sum(couette.edge_in + couette.edge_out * theta[film.edge_nodes], axis=1)
        flow += np.bincount(film.edge_tag, weights=edge, minlength=len(flow))
    return flow


def _friction(film, corner, mu, walls, p, theta=None, slip=None):
    """Shear force of the film on each wall: -+ int (h/2) grad p, +- int theta mu (U_u - U_l)/(h s)."""
    grad = np.einsum("tad,ta->td", film.gradient, p[film.tri])
    pressure_part = 0.5 * np.einsum("t,t,td->d", film.area, corner.mean(axis=1), grad)
    h = corner @ _QP.T
    weight = np.ones_like(h) if theta is None else theta[film.tri] @ _QP.T
    if slip is not None:
        weight = weight / slip(p[film.tri] @ _QP.T, h)
    shear = float(np.einsum("t,t,q,tq->", film.area, mu, _QW, weight / h)) * (walls[1] - walls[0])
    return MappingProxyType({"lower": readonly_copy(shear - pressure_part), "upper": readonly_copy(-shear - pressure_part)})


def _resultant(film, p):
    integral = film.area / 12.0
    q = p[film.tri]
    x = film.corners
    total = float(np.sum(film.area * q.mean(axis=1)))
    first = np.einsum("t,tad,ta->d", integral, x, q) + np.einsum("t,td,t->d", integral, x.sum(axis=1), q.sum(axis=1))
    return total, np.array([first[1], -first[0]])


def film_resultant(mesh, *, pressure, direction):
    """int p d dA of a nodal pressure and a direction d, both linear in every triangle.

    pressure: (N,) Pa, real or complex. direction: (N,) or (N, k) numbers per node. A film wrapped round a journal, with x = R theta,
    gives its load components with direction = (cos theta, sin theta). Returns a number, or (k,), in N.
    """
    refuse_text("pressure", pressure), refuse_text("direction", direction)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a planar galerkin.mesh.Mesh")
    p, d = np.asarray(pressure), np.asarray(direction, dtype=float)
    if p.shape != (mesh.num_nodes,) or d.shape[:1] != (mesh.num_nodes,) or d.ndim > 2:
        raise ValueError("pressure must be (N,) and direction (N,) or (N, k)")
    pt, dt = p[mesh.triangles], d[mesh.triangles]
    if d.ndim == 1:
        dt = dt[..., None]
    out = np.einsum("t,ta,tak->k", mesh.areas() / 12.0, pt, dt) + np.einsum("t,t,tk->k", mesh.areas() / 12.0, pt.sum(1), dt.sum(1))
    return out if d.ndim == 2 else out[0].item()


def _warn(code, message, stacklevel=4):
    warning = ThinFilmWarning(message)
    warning.code = code
    warnings.warn(warning, stacklevel=stacklevel)


def _gap_slope(film, corner):
    return float(np.max(np.linalg.norm(np.einsum("tad,ta->td", film.gradient, corner), axis=1)))


def _gap_ratio(film, corner, mu, walls, p):
    """How much the gap changes within one triangle along the pressure gradient: the largest value over the triangles that
    make up 98 % of the dissipation of the pressure-driven flow. The element takes the mean of h^3; along the flow the
    resistance needs the mean of h^-3, so the flow and the load are off when this is large. Across the flow the mean of
    h^3 is exact, and it does not count."""
    p = np.asarray(p)
    dp, dh = np.einsum("tad,ta->td", film.gradient, p[film.tri]), np.einsum("tad,ta->td", film.gradient, corner)
    steep, flat = np.sum(np.abs(dp) ** 2, axis=1), np.sum(dh ** 2, axis=1)
    power = film.area * cubic_mean(corner) / (12.0 * mu) * steep
    speed = max(float(np.linalg.norm(w)) for w in walls)
    shear = float(np.sum(film.area * mu * speed ** 2 / corner.mean(axis=1)))
    if np.ptp(np.abs(p)) <= 1e-9 * float(np.max(np.abs(p))) or not np.sum(power) > 1e-12 * shear:
        return 1.0                                                        # no pressure-driven flow: only rounding
    along = np.sqrt(np.abs(np.einsum("td,td->t", dh, dp)) ** 2 / np.maximum(steep * flat, np.finfo(float).tiny))
    order = np.argsort(-power, kind="stable")
    counted = order[:int(np.searchsorted(np.cumsum(power[order]), 0.98 * np.sum(power))) + 1]
    return float(np.max(1.0 + (corner.max(axis=1) / corner.min(axis=1) - 1.0)[counted] * along[counted]))


def _validity(film, corner, mu, walls, density, *, gap_ratio, slope=None, frequency=None, knudsen=None, slip_model="none", extra=None):
    slope = _gap_slope(film, corner) if slope is None else slope
    length = 2.0 * float(np.sum(film.area)) / film.open_length
    aspect = float(np.max(corner)) / length
    speed = max(float(np.linalg.norm(w)) for w in walls)
    out = {"gap_slope": slope, "gap_to_width_ratio": aspect, "film_inertia_number": None, "reynolds_number": None,
           "gap_ratio_per_element": gap_ratio}
    if slope > SLOPE_LIMIT:
        _warn("gap_slope", f"the gap slope reaches {slope:.3g}, above {SLOPE_LIMIT:g}: the Reynolds equation misses about 3 % of the flow resistance "
              "of a wedge at 0.3 and 27 % at 1")
    if aspect > ASPECT_LIMIT:
        _warn("gap_to_width_ratio", f"the gap is {aspect:.3g} of the film's width (2 area / open edge length), above {ASPECT_LIMIT:g}: the pressure outside the "
              "open edges, which the model sets to the prescribed value, matters")
    if gap_ratio > GAP_RATIO_LIMIT:
        finer = (gap_ratio - 1.0) / (GAP_RATIO_ADVICE - 1.0)
        _warn("gap_ratio_per_element", f"the gap changes by a factor {gap_ratio:.3g} within one element along the flow, above {GAP_RATIO_LIMIT:g}: the flow, the "
              f"force and the friction can be off by more than 5 %; make the elements about {finer:.2g} times smaller where the gap closes")
    if density is not None:
        rho = _positive(density, "mass_density")
        rate = 0.0 if frequency is None else 2.0 * math.pi * frequency
        hmu = corner / mu[:, None]
        inertia = rho * max(speed / length, rate) * float(np.max(hmu * corner))
        reynolds = rho * speed * float(np.max(hmu))
        out.update(film_inertia_number=inertia, reynolds_number=reynolds)
        if inertia > INERTIA_LIMIT:
            _warn("film_inertia_number", f"the film inertia number reaches {inertia:.3g}, above {INERTIA_LIMIT:g}: the Reynolds equation leaves inertia out")
        if reynolds > TURBULENCE_LIMIT:
            _warn("reynolds_number", f"the film Reynolds number reaches {reynolds:.3g}, above {TURBULENCE_LIMIT:g}: the film may be turbulent")
    if knudsen is not None:
        out["knudsen_number"] = knudsen
        if knudsen > KNUDSEN_LIMITS[slip_model]:
            _warn("knudsen_number", f"the Knudsen number reaches {knudsen:.3g}, above {KNUDSEN_LIMITS[slip_model]:g}, the limit of slip_model={slip_model!r}")
    out.update(extra or {})
    return MappingProxyType(out)


def _cavitation(cavitation, cavitation_pressure, film):
    if cavitation not in ("mass-conserving", "reynolds", "none"):
        raise ValueError('cavitation must be "mass-conserving", "reynolds" or "none"')
    if cavitation == "none":
        if cavitation_pressure is not None:
            raise ValueError('cavitation_pressure has no meaning with cavitation="none"')
        return 0.0
    if cavitation_pressure is None:
        raise ValueError(f"cavitation={cavitation!r} needs a cavitation_pressure, on the scale of prescribed_pressure")
    pc = _finite(cavitation_pressure, "cavitation_pressure")
    if np.any(film.values[film.fixed] < pc):
        raise ValueError("a prescribed_pressure lies below the cavitation_pressure")
    return pc


def solve_liquid_film(mesh, *, gap, dynamic_viscosity, prescribed_pressure, wall_velocity=None, cavitation="mass-conserving",
                      cavitation_pressure=None, prescribed_film_fraction=None, film_gap_rate=None, gap_moves_with=None,
                      periodic_tags=None, mass_density=None):
    """Solve the steady Reynolds equation of a liquid film; returns a LiquidFilmResult.

    gap: h in m > 0, a scalar, (N,) nodal array, callback (points (Q, 2)) -> (Q,), or {region name: scalar or callback}, which may jump
        between regions. It is fixed in space: see gap_moves_with.
    dynamic_viscosity: Pa s, a scalar or {region name: scalar}.
    prescribed_pressure: {tag of mesh.boundary_edges: Pa, or a callback (points) -> (Q,)}, at least one. Other exterior edges are sealed.
        A corner between two pressures takes the value of the tag named first.
    wall_velocity: {"lower": (2,), "upper": (2,)} in m/s, tangential; a wall left out is at rest.
    cavitation: "mass-conserving" (JFO: the film breaks up and reforms with its liquid conserved), "reynolds" (Swift-Stieber: only p >=
        p_c, liquid not conserved in the ruptured zone) or "none". cavitation_pressure: p_c in Pa on the scale of prescribed_pressure.
    prescribed_film_fraction: {prescribed tag: 0 to 1}, the filling of what the walls carry in there; an edge left out is flooded (1), and so is one above p_c. An edge at
        p_c supplies nothing else: it only drains.
    film_gap_rate: dh/dt in m/s (as gap), and gap_moves_with: "lower" or "upper", the wall whose shape makes the gap vary and which carries
        that shape along at its wall_velocity (dh/dt = -U . grad h, steps of the gap included). Both give the solution of that instant and are refused with
        "mass-conserving", where the change of the film fraction would be unknown: use solve_transient_liquid_film.
    periodic_tags: two edge tags, translates of each other, to join (a full journal bearing).
    mass_density: kg/m^3, used only to check film inertia and turbulence.
    Warns (ThinFilmWarning) when the thin-film assumption fails, and with "none" below -101325 Pa, which takes the pressures as relative to one
    atmosphere. Raises ValueError for invalid input.
    """
    _refuse_texts({"prescribed_pressure": prescribed_pressure, "prescribed_film_fraction": prescribed_film_fraction, "wall_velocity": wall_velocity},
                  gap=gap, dynamic_viscosity=dynamic_viscosity, cavitation_pressure=cavitation_pressure, film_gap_rate=film_gap_rate,
                  mass_density=mass_density)
    film = _Film(mesh, prescribed_pressure, periodic_tags)
    pc = _cavitation(cavitation, cavitation_pressure, film)
    h, mu, walls = _gap(mesh, gap), _viscosity(mesh, dynamic_viscosity), _walls(wall_velocity)
    if prescribed_film_fraction is not None and cavitation != "mass-conserving":
        raise ValueError('prescribed_film_fraction needs cavitation="mass-conserving"')
    if cavitation == "mass-conserving" and (film_gap_rate is not None or gap_moves_with is not None):
        raise ValueError('film_gap_rate and gap_moves_with are refused with cavitation="mass-conserving": the change of the film '
                         "fraction is unknown at one instant; use solve_transient_liquid_film")
    rate = np.zeros(film.size) if film_gap_rate is None else film.scatter(film.volume(_corner_field(mesh, film_gap_rate, "film_gap_rate")))
    if gap_moves_with is not None:
        if gap_moves_with not in ("lower", "upper"):
            raise ValueError('gap_moves_with must be "lower" or "upper"')
        carried = walls[0] if gap_moves_with == "lower" else walls[1]
        rate = rate + film.carried(carried, h)
    K = film.stiffness(cubic_mean(h) / (12.0 * mu))
    couette = _Couette(film, 0.5 * (walls[0] + walls[1]), h, _supply(film, prescribed_film_fraction, pc))
    source = couette.inflow - rate
    zero = np.zeros(film.size)
    guess = np.zeros(film.size, dtype=bool)
    iterations = 0
    if cavitation == "mass-conserving":                     # the Swift-Stieber zone is a good first guess of the ruptured one
        film.refuse_drained(couette, 0.5 * (walls[0] + walls[1]), pc)
        *_, guess, iterations = _complementarity(film, K, couette.matrix, source, zero, "reynolds", pc, guess)
    p, theta, slack, cavitated, more = _complementarity(film, K, couette.matrix, source, zero, cavitation, pc, guess)
    flows = _tag_flows(film, slack, couette, theta)
    squeezed = float(np.sum(rate))
    terms = [*flows, squeezed]
    size = sum(abs(t) for t in terms) + float(np.sum(np.abs(couette.edge_in)))
    size = max(size, float(np.max(abs(K) @ np.abs(p - pc) + abs(couette.matrix) @ theta)))    # one open edge: its flow is only rounding
    lowest = float(np.min(p))
    if cavitation == "none" and lowest < LOWEST_PRESSURE:
        _warn("lowest_pressure", f"the lowest pressure is {lowest:.4g} Pa, below zero absolute if the pressures are relative to one atmosphere: a "
                      "liquid film breaks up there; use a cavitation model", stacklevel=3)
    force, moment = _resultant(film, p)
    validity = _validity(film, h, mu, walls, mass_density, gap_ratio=_gap_ratio(film, h, mu, walls, p))
    return LiquidFilmResult(
        pressure=readonly_copy(p[film.node]), film_fraction=readonly_copy(theta[film.node]),
        cavitated=readonly_copy(cavitated[film.node]), cavitation=cavitation,
        outward_volumetric_flow_rate=MappingProxyType(dict(zip(film.tags, flows.tolist()))), force=force, moment=readonly_copy(moment),
        film_friction_force=_friction(film, h, mu, walls, p, theta), balance_residual=float(sum(terms)) / size if size > 0 else 0.0,
        iterations=iterations + more, validity=validity)


def solve_transient_liquid_film(mesh, *, gap, dynamic_viscosity, time, prescribed_pressure, cavitation_pressure, wall_velocity=None,
                                initial_film_fraction=None, prescribed_film_fraction=None, periodic_tags=None, mass_density=None):
    """Solve the liquid film with mass-conserving cavitation in time by backward Euler; returns a TransientLiquidFilmResult.

    The arguments of solve_liquid_film, except: time, increasing instants in s (at least two); gap, a callback (points (Q, 2), t) -> (Q,)
    or an (S+1, N) array, one row per instant; initial_film_fraction, 0 to 1, a scalar or (N,) (None: full). Pressures, wall velocities and
    supplies are constant in time. The gap at the end of every step gives the conductance and the wall-driven flux.
    """
    _refuse_texts({"prescribed_pressure": prescribed_pressure, "prescribed_film_fraction": prescribed_film_fraction, "wall_velocity": wall_velocity},
                  gap=gap, dynamic_viscosity=dynamic_viscosity, cavitation_pressure=cavitation_pressure, time=time,
                  initial_film_fraction=initial_film_fraction, mass_density=mass_density)
    film = _Film(mesh, prescribed_pressure, periodic_tags)
    pc = _cavitation("mass-conserving", cavitation_pressure, film)
    times = _real(time, "time")
    if times.ndim != 1 or len(times) < 2 or not np.all(np.diff(times) > 0):
        raise ValueError("time must be at least two increasing instants")
    mu, walls = _viscosity(mesh, dynamic_viscosity), _walls(wall_velocity)
    if callable(gap):
        gaps = [_gap(mesh, lambda x, t=t: gap(x, t)) for t in times.tolist()]
    else:
        table = _real(gap, "gap")
        if table.shape != (len(times), mesh.num_nodes):
            raise ValueError("gap must be a callback (points, t) or an array of one row of nodal values per instant")
        gaps = [_gap(mesh, row) for row in table]
    start = np.ones(mesh.num_nodes) if initial_film_fraction is None else _real(initial_film_fraction, "initial_film_fraction")
    if start.shape not in ((), (mesh.num_nodes,)) or np.any(start < 0) or np.any(start > 1):
        raise ValueError("initial_film_fraction must be 0 to 1, a scalar or one value per node")
    theta = np.ones(film.size)
    theta[film.node] = np.broadcast_to(start, (mesh.num_nodes,))
    supply = _supply(film, prescribed_film_fraction, pc)
    mean = 0.5 * (walls[0] + walls[1])
    volume = film.scatter(film.volume(gaps[0]))
    pressures, fractions, sets = [np.full(film.size, np.nan)], [theta], [theta < 1.0]
    flows, volumes, forces, sums, sizes = [np.full(len(film.tags), np.nan)], [float(volume @ theta)], [np.nan], [0.0], [0.0]
    cavitated = theta < 1.0
    for step in range(1, len(times)):
        dt, h = times[step] - times[step - 1], gaps[step]
        new_volume = film.scatter(film.volume(h))
        K = film.stiffness(cubic_mean(h) / (12.0 * mu))
        couette = _Couette(film, mean, h, supply)
        source = couette.inflow + volume * theta / dt
        p, theta, slack, cavitated, _ = _complementarity(film, K, couette.matrix, source, new_volume / dt, "mass-conserving", pc, cavitated)
        flow = _tag_flows(film, slack, couette, theta)
        volume = new_volume
        pressures.append(p), fractions.append(theta), sets.append(cavitated), flows.append(flow)
        volumes.append(float(volume @ theta)), forces.append(_resultant(film, p)[0])
        change = volumes[-1] - volumes[-2]
        sums.append(change + dt * float(np.sum(flow))), sizes.append(abs(change) + dt * float(np.sum(np.abs(flow))) + volumes[-1])
    history = np.array(flows)
    validity = _validity(film, np.maximum.reduce(gaps), mu, walls, mass_density,
                         gap_ratio=max(_gap_ratio(film, h, mu, walls, q) for h, q in zip(gaps[1:], pressures[1:])), slope=max(_gap_slope(film, h) for h in gaps))
    return TransientLiquidFilmResult(
        time=readonly_copy(times), pressure=readonly_copy(np.array(pressures)[:, film.node]),
        film_fraction=readonly_copy(np.array(fractions)[:, film.node]), cavitated=readonly_copy(np.array(sets)[:, film.node]),
        outward_volumetric_flow_rate=MappingProxyType({t: readonly_copy(history[:, i]) for i, t in enumerate(film.tags)}),
        fluid_volume=readonly_copy(np.array(volumes)), force=readonly_copy(np.array(forces)),
        balance_residual=readonly_copy(np.array(sums) / max(max(sizes), 1e-300)), validity=validity)


# -- gas ---------------------------------------------------------------------------------------------------------

class _Slip:
    """Poiseuille flow factor Q(Kn), the Couette divisor, and Kn = lambda p_a/(p h)."""

    def __init__(self, model, mean_free_path, accommodation, ambient):
        if model not in KNUDSEN_LIMITS:
            raise ValueError('slip_model must be "none", "first-order" or "veijola"')
        self.model = model
        if model != "none" and mean_free_path is None:
            raise ValueError(f"slip_model={model!r} needs the mean_free_path at the ambient absolute_pressure")
        if accommodation is not None and model != "first-order":
            raise ValueError('accommodation_coefficient needs slip_model="first-order"')
        self.known = mean_free_path is not None
        self.reach = 0.0 if mean_free_path is None else _positive(mean_free_path, "mean_free_path") * ambient
        a = 1.0 if accommodation is None else _positive(accommodation, "accommodation_coefficient")
        if a > 1.0:
            raise ValueError("accommodation_coefficient must be at most 1")
        self.wall = (2.0 - a) / a

    def factor(self, p, h):
        """(Q, dQ/dp)."""
        if self.model == "none":
            return np.ones_like(p), np.zeros_like(p)
        kn = self.reach / (p * h)
        if self.model == "first-order":
            return 1.0 + 6.0 * self.wall * kn, -6.0 * self.wall * kn / p
        return 1.0 + 9.638 * kn**1.159, -9.638 * 1.159 * kn**1.159 / p

    def couette(self, p, h):
        return 1.0 + 2.0 * self.wall * self.reach / (p * h) if self.model == "first-order" else np.ones_like(p)

    def largest(self, p, corner, tri):
        return float(np.max(self.reach / (p[tri] * corner))) if self.known else None


def _gas_newton(film, h, mu, velocity, slip, p, source):
    """Newton with the exact Jacobian and a backtracking line search from p; returns (p, residual, iterations, residual allowed) or None."""
    free = np.flatnonzero(~film.fixed)
    hq = h @ _QP.T
    faces = film.face_flux(velocity, h)
    gram = np.einsum("tad,tbd->tab", film.gradient, film.gradient)
    c = film.area / (12.0 * mu)

    def evaluate(p, jacobian):
        pt = p[film.tri]
        pq = pt @ _QP.T
        q, dq = slip.factor(pq, hq)
        g = pq * hq**3 * q
        mean = c * (g @ _QW)
        flux = np.einsum("tab,tb->ta", gram, pt - pt.mean(1, keepdims=True))
        residual = mean[:, None] * flux
        size = np.abs(mean)[:, None] * np.einsum("tab,tb->ta", np.abs(gram), np.abs(pt - pt.mean(1, keepdims=True)))
        blocks = None
        if jacobian:
            dg = hq**3 * (q + pq * dq)
            blocks = mean[:, None, None] * gram + flux[:, :, None] * np.einsum("t,q,tq,qb->tb", c, _QW, dg, _QP)[:, None, :]
        for a, b, un, mid, hc in faces:
            k = 3 - a - b
            # mean over the dual face of p h, both linear: from the edge midpoint to the centroid
            weight_m, weight_c = un * (2 * mid + hc) / 6.0, un * (mid + 2 * hc) / 6.0
            to_edge, to_far = 0.5 * weight_m + weight_c / 3.0, weight_c / 3.0
            transfer = to_edge * (pt[:, a] + pt[:, b]) + to_far * pt[:, k]
            residual[:, a] += transfer
            residual[:, b] -= transfer
            size[:, a] += np.abs(transfer)
            size[:, b] += np.abs(transfer)
            if jacobian:
                for row, sign in ((a, 1.0), (b, -1.0)):
                    blocks[:, row, a] += sign * to_edge
                    blocks[:, row, b] += sign * to_edge
                    blocks[:, row, k] += sign * to_far
        # the residual to reach: a fraction of the largest flux, or the rounding of the pressures themselves
        rounding = 4 * np.finfo(float).eps * np.abs(mean)[:, None] * np.einsum("tab,tb->ta", np.abs(gram), pt)
        target = NEWTON_TOLERANCE * float(np.max(film.scatter(size))) + float(np.max(film.scatter(rounding))) + 1e-300
        return film.scatter(residual) - source, target, blocks

    r, target, blocks = evaluate(p, True)
    for iteration in range(1, NEWTON_ITERATIONS + 1):
        norm = float(np.max(np.abs(r[free]), initial=0.0))
        J = film.matrix(blocks)[free][:, free].tocsc()
        try:
            step = splu(J).solve(-r[free])
        except RuntimeError:
            return None
        if not np.all(np.isfinite(step)):
            return None
        t = 1.0
        for _ in range(40):
            trial = p.copy()
            trial[free] += t * step
            if np.all(trial > 0):
                r_new, target, blocks = evaluate(trial, True)
                if np.max(np.abs(r_new[free]), initial=0.0) <= max((1 - 1e-4 * t) * norm, 0.1 * target):
                    break
            t *= 0.5
        else:
            return None
        p, r = trial, r_new
        if t == 1.0 and np.max(np.abs(step), initial=0.0) <= 1e-10 * np.max(p) \
                and np.max(np.abs(r[free]), initial=0.0) <= target:
            return p, r, iteration, target
    return None


def _solve_gas(film, h, mu, walls, slip, ambient, source=None):
    source = np.zeros(film.size) if source is None else source
    p = np.where(film.fixed, film.values, float(np.mean(film.values[film.fixed])))
    velocity = 0.5 * (walls[0] + walls[1])
    found = _gas_newton(film, h, mu, velocity, slip, p, source)
    if found is not None:
        return found
    reached, step, total = 0.0, 0.25, 0                                          # ramp the wall speed (and the source)
    while reached < 1.0:
        part = min(1.0, reached + step)
        found = _gas_newton(film, h, mu, part * velocity, slip, p, part * source)
        if found is None:
            step *= 0.5
            if step < 1e-3:
                raise ThinFilmConvergenceError(f"the gas film was solved up to {reached:.3g} of the wall speed only; refine the mesh where "
                                               "the pressure changes fast")
            continue
        p, reached, total, step = found[0], part, total + found[2], 2.0 * step
    return p, found[1], total, found[3]


def solve_gas_film(mesh, *, gap, dynamic_viscosity, absolute_pressure, prescribed_pressure, wall_velocity=None, slip_model="none",
                   mean_free_path=None, accommodation_coefficient=None, periodic_tags=None, mass_density=None):
    """Solve the steady isothermal Reynolds equation of an ideal-gas film; returns a GasFilmResult.

    gap, dynamic_viscosity, wall_velocity, periodic_tags: as solve_liquid_film; the gap is fixed in space (a moving shape is not offered).
    absolute_pressure: the ambient pressure p_a in Pa. force counts from it, flow rates are measured at it, mean_free_path holds at it.
    prescribed_pressure: {tag: absolute Pa > 0, or a callback}, at least one; other exterior edges are sealed.
    slip_model: "none"; "first-order", Q = 1 + 6 ((2 - a)/a) Kn with the accommodation_coefficient a (1 when None); or "veijola",
        Q = 1 + 9.638 Kn^1.159. Kn = mean_free_path p_a/(p h); mean_free_path in m. Given with "none" it is only checked.
    mass_density: kg/m^3 at the ambient pressure, only to check film inertia and turbulence.
    The wall-driven flux is central: keep the cell Peclet number below 2 (it warns).
    """
    _refuse_texts({"prescribed_pressure": prescribed_pressure, "wall_velocity": wall_velocity}, gap=gap, dynamic_viscosity=dynamic_viscosity,
                  absolute_pressure=absolute_pressure, mean_free_path=mean_free_path, accommodation_coefficient=accommodation_coefficient,
                  mass_density=mass_density)
    film = _Film(mesh, prescribed_pressure, periodic_tags)
    if np.any(film.values[film.fixed] <= 0):
        raise ValueError("prescribed_pressure must be absolute and positive in a gas film")
    ambient = _positive(absolute_pressure, "absolute_pressure")
    h, mu, walls = _gap(mesh, gap), _viscosity(mesh, dynamic_viscosity), _walls(wall_velocity)
    slip = _Slip(slip_model, mean_free_path, accommodation_coefficient, ambient)
    p, residual, iterations, target = _solve_gas(film, h, mu, walls, slip, ambient)
    velocity = 0.5 * (walls[0] + walls[1])
    # the residual of a prescribed node is minus everything that leaves through its edges
    flows = _tag_flows(film, np.where(film.fixed, -residual, 0.0), None, None) / ambient
    size = max(float(np.sum(np.abs(flows))), target / NEWTON_TOLERANCE / ambient)
    centre_p, centre_h = p[film.tri].mean(axis=1), h.mean(axis=1)
    longest = np.max(np.linalg.norm(film.corners - np.roll(film.corners, 1, axis=1), axis=2), axis=1)
    along = longest
    if np.linalg.norm(velocity) > 0:
        along = np.ptp(film.corners @ (velocity / np.linalg.norm(velocity)), axis=1)
    peclet = float(np.max(12.0 * mu * np.linalg.norm(velocity) * along / (centre_p * centre_h**2 * slip.factor(centre_p, centre_h)[0])))
    if peclet > PECLET_LIMIT:
        _warn("cell_peclet_number", f"the cell Peclet number reaches {peclet:.3g}, above {PECLET_LIMIT:g}: the pressure may oscillate; refine the mesh along "
                      "the wall motion, near the trailing edge first", stacklevel=3)
    force, moment = _resultant(film, p - ambient)
    validity = _validity(film, h, mu, walls, mass_density, gap_ratio=_gap_ratio(film, h, mu, walls, p), knudsen=slip.largest(p, h, film.tri), slip_model=slip_model,
                         extra={"cell_peclet_number": peclet})
    return GasFilmResult(
        pressure=readonly_copy(p[film.node]), outward_volumetric_flow_rate=MappingProxyType(dict(zip(film.tags, flows.tolist()))),
        force=force, moment=readonly_copy(moment),
        film_friction_force=None if slip_model == "veijola" else _friction(film, h, mu, walls, p, slip=slip.couette),
        balance_residual=float(np.sum(flows)) / size if size > 0 else 0.0, iterations=iterations, validity=validity)


def solve_squeeze_film(mesh, *, gap, dynamic_viscosity, absolute_pressure, displacement, frequency, vented_tags, slip_model="none",
                       mean_free_path=None, accommodation_coefficient=None, periodic_tags=None, mass_density=None):
    """Solve the linearised squeeze film of a gas between a vibrating and a fixed plate; returns a SqueezeFilmResult.

    div((p_a h^3 Q/(12 mu)) grad p) + i omega (h p + p_a w) = 0, phasors exp(-i omega t), about rest at the ambient pressure p_a.

    gap: the gap at rest, as solve_liquid_film. dynamic_viscosity: Pa s. absolute_pressure: the ambient pressure p_a in Pa.
    displacement: the real amplitude w in m of the gap's change (positive opens it), a scalar for a plate that moves in parallel or (N,)
        or a callback for a tilt or a bending mode. The pressure is linear in it; stiffness and damping do not depend on its size.
    frequency: Hz > 0. vented_tags: edge tags at the ambient pressure, at least one; other exterior edges are sealed.
    slip_model, mean_free_path, accommodation_coefficient: as solve_gas_film. mass_density: only to check the gas's inertia.
    """
    _refuse_texts({}, gap=gap, dynamic_viscosity=dynamic_viscosity, absolute_pressure=absolute_pressure, displacement=displacement,
                  frequency=frequency, mean_free_path=mean_free_path, accommodation_coefficient=accommodation_coefficient,
                  mass_density=mass_density)
    if isinstance(vented_tags, str) or not all(isinstance(t, str) for t in vented_tags):
        raise ValueError("vented_tags must be a sequence of edge tags")
    film = _Film(mesh, dict.fromkeys(vented_tags, 0.0), periodic_tags, name="vented_tags")
    ambient, f = _positive(absolute_pressure, "absolute_pressure"), _positive(frequency, "frequency")
    h, mu = _gap(mesh, gap), _viscosity(mesh, dynamic_viscosity)
    w = _corner_field(mesh, displacement, "displacement")
    largest = float(np.max(np.abs(w)))
    if largest == 0:
        raise ValueError("displacement must not vanish everywhere")
    slip = _Slip(slip_model, mean_free_path, accommodation_coefficient, ambient)
    omega = 2.0 * math.pi * f
    hq = h @ _QP.T
    conductance = cubic_mean(h) if slip_model == "none" else (hq**3 * slip.factor(np.full_like(hq, ambient), hq)[0]) @ _QW
    A = film.stiffness(ambient * conductance / (12.0 * mu)) - 1j * omega * film.mass(h)
    weights = np.einsum("t,q,tq,qa->ta", film.area, _QW, w @ _QP.T, _QP)                     # int w phi_a
    load = film.scatter(weights)
    free = np.flatnonzero(~film.fixed)
    p = np.zeros(film.size, dtype=complex)
    if len(free):
        block = A[free][:, free].tocsc()
        lu = splu(block)
        b = 1j * omega * ambient * load[free]
        x = lu.solve(b)
        p[free] = x + lu.solve(b - block @ x)
    work = complex(load @ p) / largest**2
    kn = slip.largest(np.full(film.size, ambient), h, film.tri)
    ratio = float(np.max(np.abs(w) / h))
    if ratio > AMPLITUDE_LIMIT:
        _warn("displacement_to_gap_ratio", f"the displacement reaches {ratio:.3g} of the gap, above {AMPLITUDE_LIMIT:g}: the pressure of this linear solution holds "
                      "for small motion only", stacklevel=3)
    zero = [np.zeros(2), np.zeros(2)]
    validity = _validity(film, h, mu, zero, mass_density, gap_ratio=_gap_ratio(film, h, mu, zero, p), frequency=f, knudsen=kn, slip_model=slip_model,
                         extra={"displacement_to_gap_ratio": ratio})
    return SqueezeFilmResult(pressure=readonly_copy(p[film.node]), force=complex(film.scatter(np.repeat(film.area[:, None] / 3, 3, 1)) @ p),
                             film_stiffness=-work.real, film_damping_coefficient=work.imag / omega, frequency=f, validity=validity)
