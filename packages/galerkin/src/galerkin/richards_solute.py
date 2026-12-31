# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Dissolved solutes in variably saturated flow, coupled one way to ``galerkin.richards``, per metre of depth.

    d[(W + rho_b K_d) c]/dt + div(q c - theta D grad c) = -mu_w W c - mu_s rho_b K_d c
    theta D = (alpha_T |q| + D_w theta^(10/3)/theta_s^2) I + (alpha_L - alpha_T) q q^T / |q|

``solve_richards_solute`` runs ``solve_richards`` with the same keywords (its result is ``flow``, bit-identical) and
then transports each solute on the flow's accepted steps and substeps: lumped storage, the flow's own element
fluxes as median-dual pair fluxes (upwind or central face values), P1 dispersion with Millington-Quirk diffusion,
linear sorption, first-order decay in either phase, backward Euler on transport substeps chosen by a Courant limit.
A uniform concentration stays uniform to rounding wherever no water evaporates. Water leaves at the resident
concentration, enters at the tag's inflow concentration; evaporation carries no solute; rain and evaporation in one
step are taken apart with the tag's rain part (``atmospheric_rain``); rain on a dry atmospheric node leaves its salt
as a deposit that dissolves with the first water. See docs/packages/galerkin/richards_solute.md.
"""
import math
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _p1_transport as p1t
from . import _porous_common as pc
from . import richards as gr
from . import _richards_shared as shared
from .core.checks import finite_scalar, readonly_copy
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .species_transport import NEGATIVE_CONCENTRATION_TOLERANCE, NegativeConcentrationWarning

__all__ = ["CROSSWIND_FACTOR", "EVAPORATION_LAYER_ERROR_SHARE", "EVAPORATION_LAYER_LIMIT", "EVAPORATION_LAYER_SENTENCE", "NUMERICAL_DISPERSION_RATIO_LIMIT",
           "RANGE_SENTENCE", "RANGE_TOLERANCE", "RichardsSoluteResult", "Solute", "TRANSPORT_SUBSTEP_LIMIT",
           "TRANSVERSE_GRADIENT_SHARE", "solve_richards_solute"]

_MODULE = "galerkin.richards_solute"
_EPS = np.finfo(float).eps
#: a flow (sub)step that needs more transport substeps than this is refused (registration 3.2)
TRANSPORT_SUBSTEP_LIMIT = 10000
#: the warning's limit on the ratio of numerical to physical dispersion: at 0.22 the spread of a front is 10 % too
#: wide (amendment 2, A2.4 (4))
NUMERICAL_DISPERSION_RATIO_LIMIT = 0.22
#: kappa of the transverse ratio kappa |q| l_perp / (2 (theta D)_T), from TW1's meshes (amendment 3, A3.7)
CROSSWIND_FACTOR = 0.706
#: the transverse ratio counts where the solved concentration's gradient across the flow is at least this share of its
#: largest gradient in the body, weighed by the crosswind share of the physical dispersive flux (post hoc, review: a
#: vertical column has nothing to spread sideways); and only where the concentration's range over the body is above
#: RANGE_TOLERANCE of its largest |c| (a uniform concentration's gradient is rounding), and where the body is wider
#: across the flow than 1.5 element widths (a strip one element wide has no width to spread into)
TRANSVERSE_GRADIENT_SHARE = 0.1
#: upwind under an evaporating surface where salt has built up above every supplied concentration: the longitudinal
#: ratio r at an evaporating node warns above this (post hoc, second review: a build-up layer holds its salt over a
#: thickness D/v that upwind widens by about r; in the reviewer's 12 columns the surface salt was low by 0.34 to 0.51
#: r, every error above 5 % at r > 0.1)
EVAPORATION_LAYER_LIMIT = 0.1
#: ... the sentence says "up to about" this share of r (post hoc, from those 12 columns)
EVAPORATION_LAYER_ERROR_SHARE = 0.5
#: the start of the result's sentence for that estimate
EVAPORATION_LAYER_SENTENCE = "numerical dispersion at an evaporating surface"
#: the start of the result's sentence when a concentration leaves the range of the supplied values where neither
#: evaporation nor a dissolving deposit can raise it (nor decay lower it) (post hoc, review)
RANGE_SENTENCE = "the concentration leaves the range of the supplied concentrations"
#: ... by more than this share of the range's largest magnitude; also the range below which a step counts neither
#: dispersion ratio (post hoc, recheck S6 for the longitudinal one)
RANGE_TOLERANCE = 1e-6


def _spread_excess(numerical_dispersion_ratio):
    """The excess width of a front's spread at a ratio r of numerical to physical dispersion: sqrt(1 + r) - 1."""
    return math.sqrt(1.0 + float(numerical_dispersion_ratio)) - 1.0


@dataclass(frozen=True, kw_only=True)
class Solute:
    """One dissolved, non-volatile solute.

    name: str. diffusion_coefficient: D_w in free water, m^2/s, > 0, or None (no molecular diffusion).
    longitudinal_dispersivity, transverse_dispersivity: m, >= 0. distribution_coefficient: K_d, m^3/kg, >= 0, a
    scalar or {region: value} (needs bulk_mass_density when > 0). liquid_first_order_rate_constant,
    sorbed_first_order_rate_constant: 1/s, >= 0, decay of the dissolved and of the sorbed solute. None is 0 for each
    of these five.
    """
    name: str
    diffusion_coefficient: object = None
    longitudinal_dispersivity: object = None
    transverse_dispersivity: object = None
    distribution_coefficient: object = None
    liquid_first_order_rate_constant: object = None
    sorbed_first_order_rate_constant: object = None

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name:
            raise TypeError("Solute.name must be a non-empty str")
        d = self.diffusion_coefficient
        refuse_text("diffusion_coefficient", d)
        if d is not None:
            d = finite_scalar(d, f"diffusion_coefficient of {self.name}")
            if not d > 0:
                raise ValueError(f"diffusion_coefficient of {self.name} must be > 0 (m^2/s); leave it out (None) for "
                                 "no molecular diffusion")
            object.__setattr__(self, "diffusion_coefficient", d)
        for key in ("longitudinal_dispersivity", "transverse_dispersivity", "liquid_first_order_rate_constant",
                    "sorbed_first_order_rate_constant"):
            value = 0.0 if getattr(self, key) is None else getattr(self, key)
            refuse_text(key, value)
            v = finite_scalar(value, f"{key} of {self.name}")
            if v < 0:
                raise ValueError(f"{key} of {self.name} must be >= 0")
            object.__setattr__(self, key, v)
        kd = 0.0 if self.distribution_coefficient is None else self.distribution_coefficient
        refuse_text("distribution_coefficient", kd)
        entries = kd.items() if isinstance(kd, Mapping) else [(None, kd)]
        for region, v in entries:
            where = "" if region is None else f"[{region!r}]"
            if finite_scalar(v, f"distribution_coefficient{where} of {self.name}") < 0:
                raise ValueError(f"distribution_coefficient{where} of {self.name} must be >= 0 (m^3/kg)")
        if isinstance(kd, Mapping):
            object.__setattr__(self, "distribution_coefficient", MappingProxyType({k: float(v) for k, v in kd.items()}))
        else:
            object.__setattr__(self, "distribution_coefficient", float(kd))


@dataclass(frozen=True)
class RichardsSoluteResult(ResultSurface):
    """The solutes of a transient variably saturated flow, per metre of depth; index 0 is the initial state.

    flow: the RichardsResult (bit-identical to solve_richards). time (S+1,) s. Per solute ({name: ...}):
    concentration (S+1, N) mol/m^3 (NaN at a node that holds a deposit); stored_species_per_depth (S+1,) mol/m,
    sum (S_i + P_i) c_i of the dissolved and sorbed solute; deposited_species_per_depth (S+1, N) mol/m, rain salt
    left at each dry atmospheric node (its sum over the nodes is the deposit); inward_species_rate_per_depth
    {tag: (S+1,)} mol/(m s), the step mean entering through each tag (an atmospheric tag: rain in minus the solute
    leaving with exfiltrated runoff); runoff_species_rate_per_depth and rejected_species_rate_per_depth {atmospheric
    tag: (S+1,)}, the exfiltrated solute (>= 0 leaving) and the rain's solute that ran off without entering (not in
    the balance); decay_species_rate_per_depth and residual_species_rate_per_depth (S+1,), the decayed solute and
    the flow's free-row residual carried at the resident concentration; relative_species_balance (S+1,) and
    cumulative_relative_species_balance float (SM1 and SM2, the stored amount including the deposit);
    minimum_concentration, maximum_concentration, negative_node_count (S+1,) over the finite values;
    molecular_diffusion {name: bool}. Shared: transport_substeps (S+1,) int, maximum_courant_number (S+1,),
    maximum_numerical_dispersion_ratio and maximum_transverse_numerical_dispersion_ratio (S+1,); warnings, plain
    sentences.
    """
    flow: object
    time: np.ndarray
    concentration: Mapping
    stored_species_per_depth: Mapping
    deposited_species_per_depth: Mapping
    inward_species_rate_per_depth: Mapping
    runoff_species_rate_per_depth: Mapping
    rejected_species_rate_per_depth: Mapping
    decay_species_rate_per_depth: Mapping
    residual_species_rate_per_depth: Mapping
    relative_species_balance: Mapping
    cumulative_relative_species_balance: Mapping
    minimum_concentration: Mapping
    maximum_concentration: Mapping
    negative_node_count: Mapping
    molecular_diffusion: Mapping
    transport_substeps: np.ndarray
    maximum_courant_number: np.ndarray
    maximum_numerical_dispersion_ratio: np.ndarray
    maximum_transverse_numerical_dispersion_ratio: np.ndarray
    warnings: tuple

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "solute rates and amounts"
    UNITS = MappingProxyType({
        "time": "s", "concentration": "mol/m^3", "stored_species_per_depth": "mol/m",
        "deposited_species_per_depth": "mol/m",
        "inward_species_rate_per_depth": "mol/(m s)", "runoff_species_rate_per_depth": "mol/(m s)",
        "rejected_species_rate_per_depth": "mol/(m s)", "decay_species_rate_per_depth": "mol/(m s)",
        "residual_species_rate_per_depth": "mol/(m s)", "relative_species_balance": "1",
        "cumulative_relative_species_balance": "1", "minimum_concentration": "mol/m^3",
        "maximum_concentration": "mol/m^3", "maximum_courant_number": "1", "maximum_numerical_dispersion_ratio": "1",
        "maximum_transverse_numerical_dispersion_ratio": "1"})


def _frozen(value):
    return readonly_copy(np.asarray(value))


def _per_triangle(mesh, value, name):
    return pc.per_triangle(mesh, value, name, lower=0.0)


# -- inputs --------------------------------------------------------------------------------------------------------

def _check_solutes(solutes):
    if not isinstance(solutes, tuple) or not solutes or not all(isinstance(s, Solute) for s in solutes):
        raise TypeError("solutes must be a non-empty tuple of galerkin.richards_solute.Solute")
    names = [s.name for s in solutes]
    if len(set(names)) != len(names):
        raise ValueError(f"solutes have a repeated name: {names}")
    return names


def _time_mean(value, name):
    """(t0, t1) -> float: a constant; an object with integral(t0, t1), its exact step mean; or the 3-point
    Gauss-Legendre step mean of a callback (t)."""
    refuse_text(name, value)
    pc.numpy_only(value, name, _MODULE)
    integral = getattr(value, "integral", None)
    if callable(integral):
        def exact(t0, t1, fn=integral):
            v = fn(t0, t1)
            if isinstance(v, (bool, np.bool_)) or not np.isfinite(v):
                raise ValueError(f"{name}: integral(t0, t1) must return a finite number")
            return float(v) / (t1 - t0)
        return exact
    if callable(value):
        def mean(t0, t1, fn=value):
            out = 0.0
            for x, w in shared.GAUSS_TIME:
                v = fn(t0 + x * (t1 - t0))
                if isinstance(v, (bool, np.bool_)) or not np.isfinite(v):
                    raise ValueError(f"{name}: the callback must return a finite number")
                out += w * float(v)
            return out
        return mean
    v = finite_scalar(value, name)
    return lambda t0, t1: v


def _tag_map(value, name, problem, names):
    out = {}
    if value is None:
        return out
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map tags to {{solute: value}}")
    for tag, per in value.items():
        if tag not in problem.tags and tag not in problem.mesh.boundary_edges:
            raise ValueError(f"{name}: unknown tag {tag!r}")
        if not isinstance(per, Mapping):
            raise ValueError(f"{name}[{tag!r}] must map solute names to values")
        for s in per:
            if s not in names:
                raise ValueError(f"{name}[{tag!r}]: unknown solute {s!r}")
        out[tag] = dict(per)
    return out


def _tag_kind(problem, tag):
    if tag in problem.fluxes:
        return "inward_volumetric_flux"
    if tag in problem.drainage:
        return "free_drainage"
    if tag in problem.seepage_tags:
        return "seepage_face"
    if tag in problem.atmospheric:
        return "atmospheric_boundary"
    if tag in problem.levels:
        return "water_level_elevation"
    return None


def _check_inflow(problem, inflow, names, kw, prescribed=None, rain=None):
    heads = set(kw.get("prescribed_pressure_head") or {})
    for tag in inflow:
        kind = "prescribed_pressure_head" if tag in heads else _tag_kind(problem, tag)
        if kind in ("free_drainage", "seepage_face"):
            raise ValueError(f"inflow_concentration: tag {tag!r} is a {kind} tag, where no water enters")
        if kind is None:
            raise ValueError(f"inflow_concentration: tag {tag!r} carries no water (it is under no condition)")
    need = set(heads) | set(problem.levels)
    for tag, entry in problem.atmospheric.items():
        if rain is not None and rain.get(tag, "potential") is None:
            continue                  # declared pure evaporation: it brings no water in
        q = kw["atmospheric_boundary"][tag].potential_inward_volumetric_flux
        if not (isinstance(q, float) and q <= 0):
            need.add(tag)
    for tag in problem.fluxes:
        q = kw["inward_volumetric_flux"][tag]
        if callable(q) or callable(getattr(q, "integral", None)) or not float(q) <= 0:
            need.add(tag)
    for tag in sorted(need):
        missing = [n for n in names if n not in inflow.get(tag, {}) and n not in (prescribed or {}).get(tag, {})]
        if missing:
            raise ValueError(f"inflow_concentration: tag {tag!r} can take water in and gives no concentration for "
                             f"{missing}; give 0 explicitly for clean water")


def _rain_parts(problem, rain, kw):
    """{atmospheric tag: "potential" | None (pure evaporation) | flux entry} of atmospheric_rain."""
    rain = {} if rain is None else rain
    if not isinstance(rain, Mapping):
        raise ValueError("atmospheric_rain must map atmospheric tags to their rain part")
    out = {}
    for tag in rain:
        if tag not in problem.atmospheric:
            raise ValueError(f"atmospheric_rain: {tag!r} is not an atmospheric_boundary tag")
    for tag, entry in problem.atmospheric.items():
        if tag in rain:
            v = rain[tag]
            if isinstance(v, str):
                if v != "potential":
                    raise ValueError(f'atmospheric_rain[{tag!r}]: the declaration is "potential" (pure rain) or 0.0 '
                                     "(pure evaporation), or give the rain part as a flux")
                out[tag] = "potential"
            elif not callable(v) and not callable(getattr(v, "integral", None)) and float(v) == 0.0:
                out[tag] = None
            else:
                fn = shared.flux_mean(v, True, "atmospheric_rain")
                out[tag] = (fn,) + entry[1:]
            continue
        q = kw["atmospheric_boundary"][tag].potential_inward_volumetric_flux
        if isinstance(q, float):
            out[tag] = "potential" if q > 0 else None
        else:
            raise ValueError(f"atmospheric_rain: atmospheric tag {tag!r} has a potential that may change sign; give "
                             "its "
                             'rain part (a flux in the forms of the potential), or declare it "potential" (pure rain) '
                             "or 0.0 (pure evaporation)")
    return out


# -- the record's terms ---------------------------------------------------------------------------------------------

def _edge_load(entry, t, N):
    fn, points, weights, normals, dofs, shapes, _ = entry
    E, G = weights.shape
    q = fn(points.reshape(-1, 2), np.repeat(normals, G, axis=0), t).reshape(E, G)
    v = np.zeros(N)
    np.add.at(v, dofs, np.einsum("eg,eg,gi->ei", q, weights, shapes))
    return v


def _drainage(p, h):
    K = p.local(h, need_derivatives=False)[2]
    out = {}
    for tag, (edges, gl, owner, ia, ib) in p.drainage.items():
        ka, kb = K[owner, ia], K[owner, ib]
        v = np.bincount(edges[:, 0], weights=gl * (2 * ka + kb) / 6.0, minlength=p.N)
        out[tag] = v + np.bincount(edges[:, 1], weights=gl * (ka + 2 * kb) / 6.0, minlength=p.N)
    return out


def _element_terms(p, h):
    """(F (M, 3), q (M, 2), theta (M, 3) without S_s, W (M, 3) with S_s): the flow's element terms at h."""
    W, _, K, _ = p.local(h, need_derivatives=False)
    Ke = K.mean(axis=1)
    H = h[p.tris]
    F = Ke[:, None] * (np.einsum("tij,tj->ti", p.stiff, H) - p.gload)
    q = -Ke[:, None] * (np.einsum("tid,ti->td", p.grad, H) - p.g[None, :])
    theta = np.empty_like(H)
    for soil, idx in zip(p.soils, p.groups):
        theta[idx] = shared.theta(soil, H[idx])
    return F, q, theta, W


class _Step:
    """The exchanges of one recorded flow (sub)step (registration 4.3, amendment 1 A1.1, amendment 2 A2.0)."""

    _PA = np.array([0, 0, 1, 1, 2, 2])
    _PB = np.array([1, 2, 0, 2, 0, 1])

    def __init__(self, p, rec, rain):
        N = p.N
        self.t0, self.t1 = rec["t0"], rec["t1"]
        t = (self.t0, self.t1)
        st, R = rec["st"], rec["R"]
        self.F, self.q, self.th1, W1 = _element_terms(p, rec["h1"])
        _, _, self.th0, W0 = _element_terms(p, rec["h0"])
        self.S0 = p.scatter(p.area[:, None] / 3.0 * W0)
        self.S1 = p.scatter(p.area[:, None] / 3.0 * W1)
        g = (self.F[:, self._PA] - self.F[:, self._PB]) / 3.0
        self.g, self.gi, self.gj = g, p.tris[:, self._PA], p.tris[:, self._PB]
        self.out_pairs = np.bincount(self.gi.ravel(), weights=np.maximum(g, 0.0).ravel(), minlength=N)
        diag = np.zeros(N)
        given = []                    # (nodes, water, tag) entering at the tag's concentration
        out_tags = {}                 # tag -> [(nodes, coefficient)] leaving at the resident concentration
        free = np.ones(N, dtype=bool)
        rows = {row: list(tags) for row, tags in p.head_rows.tags.items()}
        for n, tags in st["held_tags"].items():
            rows.setdefault(n, []).extend(tags)
        shares = {}
        for row, tags in rows.items():
            free[row] = False
            for tag in tags:
                shares.setdefault(tag, []).append((row, R[row] / len(tags)))
        for tag, items in shares.items():
            nodes = np.array([r for r, _ in items], dtype=int)
            x = np.array([v for _, v in items])
            given.append((nodes[x > 0], x[x > 0], tag))
            out_tags.setdefault(tag, []).append((nodes[x <= 0], -x[x <= 0]))
        for n in p.seep[st["active"]].tolist():
            free[n] = False
            for tag in p.seep_tags_of[n]:
                out_tags.setdefault(tag, []).append((np.array([n]), np.array([-R[n] / len(p.seep_tags_of[n])])))
        for tag, entry in p.fluxes.items():
            v = _edge_load(entry, t, N)
            nz = np.nonzero(v)[0]
            x = v[nz]
            given.append((nz[x > 0], x[x > 0], tag))
            out_tags.setdefault(tag, []).append((nz[x <= 0], -x[x <= 0]))
        for tag, v in _drainage(p, rec["h1"]).items():
            out_tags.setdefault(tag, []).append((np.arange(N), v))
        for items in out_tags.values():
            for nodes, coef in items:
                np.add.at(diag, nodes, coef)
        self.atm = []                 # (node, tags, P, E, a, dry)
        if p.atmospheric:
            b = np.zeros(N)
            Ptot = np.zeros(N)
            Ptag = {}
            for tag, entry in p.atmospheric.items():
                btag = _edge_load(entry, t, N)
                b += btag
                d = rain[tag]
                if d == "potential":
                    Ptag[tag] = btag
                elif d is not None:
                    Ptag[tag] = _edge_load(d, t, N)
                if tag in Ptag:
                    Ptot += Ptag[tag]
            for k, n in enumerate(p.atm.tolist()):
                tags = p.atm_tags_of[n]
                Pn, bn = Ptot[n], b[n]
                En = Pn - bn
                if Pn < -64 * _EPS * abs(bn) or En < -64 * _EPS * (abs(Pn) + abs(bn)):
                    raise ValueError(f"solve_richards_solute: atmospheric tag {tags[0]!r}, node {n}, step to t = "
                                     f"{self.t1!r} s: the rain part {Pn!r} and the potential {bn!r} (m^2/s at the "
                                     "node) need 0 <= rain and rain - potential >= 0 (an evaporation); a potential "
                                     'declared "potential" must not take water out, one declared 0.0 must not bring '
                                     "it in")
                Pn, En = max(Pn, 0.0), max(En, 0.0)
                state, afree = st["state"][k], st["atm_free"][k]
                dry = bool(st["dry"][k])
                if not afree or state == gr.FLUX_STATE:
                    a = bn
                elif dry:
                    a = 0.0
                else:
                    a = bn + R[n]
                    free[n] = False
                # each tag's own rain load at the node weighs its concentration and its share of the rates (review)
                wts = {tg: max(float(Ptag[tg][n]), 0.0) if tg in Ptag else 0.0 for tg in tags}
                self.atm.append((n, tags, Pn, En, a, dry, wts))
                diag[n] += max(-a - En, 0.0)
        self.free = np.nonzero(free)[0]
        self.Rfree = R[self.free]
        np.add.at(diag, self.free, -self.Rfree)
        self.diag, self.given, self.out_tags = diag, given, out_tags
        self.exchange_out = np.maximum(diag, 0.0)


# -- the transport --------------------------------------------------------------------------------------------------

def _transport(p, times, record, steps_of, solutes, init, inflow, prescribed, rain, rho, advection, courant):
    N = p.N
    names = [s.name for s in solutes]
    rows9 = np.repeat(p.tris, 3, axis=1).ravel()
    cols9 = np.tile(p.tris, (1, 3)).ravel()
    ts = np.zeros(p.M)
    for soil, idx in zip(p.soils, p.groups):
        ts[idx] = soil.saturated_water_content
    Pcap = {}
    for s in solutes:
        kd = _per_triangle(p.mesh, s.distribution_coefficient, f"distribution_coefficient of {s.name}")
        Pcap[s.name] = p.scatter(np.repeat((p.area * rho * kd)[:, None] / 3.0, 3, axis=1))
    Pmin = np.min(np.array([Pcap[n] for n in names]), axis=0)
    means = {tag: {n: _time_mean(v, f"inflow_concentration[{tag!r}][{n!r}]") for n, v in per.items()}
             for tag, per in inflow.items()}
    pres = []
    for tag, per in prescribed.items():
        nodes = np.unique(np.asarray(p.mesh.boundary_edges[tag]).ravel())
        pres.append((tag, nodes, per))
    for i, (tag, nodes, per) in enumerate(pres):
        for other_tag, other_nodes, other in pres[i + 1:]:
            shared = np.intersect1d(nodes, other_nodes)
            for n in set(per) & set(other):
                if len(shared) and not callable(per[n]) and not callable(other[n]) and float(per[n]) != float(other[n]):
                    raise ValueError(f"prescribed_concentration: tags {tag!r} and {other_tag!r} give {n!r} two values "
                                     f"at node {int(shared[0])}")
    # the rows a solute holds are those of its own prescribed tags (review: a union over the solutes set the others
    # to 0 there); a node held by several of its tags shares its rate among them equally
    held = {}
    for n in names:
        mine = [(tag, nodes, per[n]) for tag, nodes, per in pres if n in per]
        nodes_n = np.unique(np.concatenate([x[1] for x in mine])) if mine else np.zeros(0, dtype=int)
        count = np.zeros(N)
        for _tag, nodes, _v in mine:
            count[nodes] += 1.0
        keep = np.ones(N)
        keep[nodes_n] = 0.0
        held[n] = (mine, nodes_n, count, keep, sp.diags(keep), sp.diags(1.0 - keep))
    supplied = {n: [float(np.min(init[n])), float(np.max(init[n]))] for n in names}
    from scipy.spatial import ConvexHull
    try:
        hull = p.nodes[ConvexHull(p.nodes).vertices]
    except Exception:                          # a degenerate node set: its points are its hull
        hull = p.nodes
    raised = {n: False for n in names}         # evaporation or a dissolving deposit can raise c above the supply
    layer = {n: (0.0, None) for n in names}    # the largest evaporating-surface estimate and where
    c = {n: init[n].copy() for n in names}
    D = {n: np.zeros(N) for n in names}
    hist = {n: {"c": [c[n].copy()], "D": [np.zeros(N)], "S": [None], "inward": [{}], "runoff": [{}],
                "rejected": [{}], "decay": [0.0], "residual": [0.0], "pres": [0.0]} for n in names}
    substeps, crmax, ratio, ratio_t = [0], [0.0], [0.0], [0.0]
    S_first = None
    for nstep in range(1, len(times)):
        acc = {n: {"inward": {}, "runoff": {}, "rejected": {}, "decay": 0.0, "residual": 0.0, "pres": 0.0}
               for n in names}
        nsub, cr_i, r_i, rt_i = 0, 0.0, 0.0, 0.0
        for rec in steps_of[nstep]:
            st = _Step(p, rec, rain)
            if S_first is None:
                S_first = st.S0
            dt = st.t1 - st.t0
            capacity = np.maximum(np.minimum(st.S0, st.S1) + Pmin, np.finfo(float).tiny)
            cr = dt * (st.out_pairs + st.exchange_out) / capacity
            crm = float(np.max(cr))
            m = 1 if courant is None else max(1, int(math.ceil(crm / courant - 1e-12)))
            if m > TRANSPORT_SUBSTEP_LIMIT:
                node = int(np.argmax(cr))
                raise ValueError(f"solve_richards_solute: the flow step to t = {st.t1!r} s needs {m} transport "
                                 "substeps "
                                 f"(more than TRANSPORT_SUBSTEP_LIMIT = {TRANSPORT_SUBSTEP_LIMIT}): its Courant number "
                                 f"at one substep is {crm:.4g} at node {node}; shorten the flow's steps or raise "
                                 "maximum_courant_number")
            nsub += m
            delta = dt / m
            cr_i = max(cr_i, crm / m)
            g, gi, gj = st.g, st.gi, st.gj
            if advection == "upwind":
                up = g > 0
                Adv = sp.csr_matrix((np.concatenate([g[up], g[~up]]),
                                     (np.concatenate([gi[up], gi[~up]]), np.concatenate([gi[up], gj[~up]]))),
                                    shape=(N, N))
            else:
                Adv = sp.csr_matrix((np.concatenate([0.5 * g.ravel(), 0.5 * g.ravel()]),
                                     (np.concatenate([gi.ravel(), gi.ravel()]),
                                      np.concatenate([gi.ravel(), gj.ravel()]))),
                                    shape=(N, N))
            q = st.q
            speed = np.linalg.norm(q, axis=1)
            mv = speed > 0
            ell = p1t.streamline_length(p.grad, q)
            ellp = p1t.streamline_length(p.grad, np.stack([-q[:, 1], q[:, 0]], axis=1))
            qq = np.einsum("ti,tj->tij", q, q)
            for s in solutes:
                n = s.name
                P = Pcap[n]
                conc = {tag: {k: f(st.t0, st.t1) for k, f in per.items()} for tag, per in means.items()}
                for per in conc.values():
                    if n in per:
                        supplied[n] = [min(supplied[n][0], per[n]), max(supplied[n][1], per[n])]
                mine, pres_nodes, count, keep, Kp, Ip = held[n]
                rhs_given = np.zeros(N)
                for nodes, x, tag in st.given:
                    if len(nodes):
                        np.add.at(rhs_given, nodes, x * conc.get(tag, {}).get(n, 0.0))
                rhs_atm, dep_rate, split = np.zeros(N), np.zeros(N), []
                wet = []
                for node, tags, Pn, En, a, dry, wts in st.atm:
                    raining = [tg for tg in tags if wts[tg] > 0]
                    lacking = [tg for tg in raining if n not in conc.get(tg, {})]
                    if lacking:
                        raise ValueError(f"inflow_concentration: atmospheric tag {lacking[0]!r} brings rain and gives "
                                         f"no concentration for {n!r}")
                    wsum = sum(wts[tg] for tg in raining)
                    cr_ = (sum(wts[tg] * conc[tg][n] for tg in raining) / wsum) if wsum > 0 else None
                    m1 = min(Pn, max(a + En, 0.0))
                    m2 = max(-a - En, 0.0)
                    if En > 0 and not dry:
                        raised[n] = True
                    if Pn > 0 and cr_ is None:
                        raise ValueError(f"inflow_concentration: atmospheric tag {tags[0]!r} brings rain and gives no "
                                         f"concentration for {n!r}")
                    if m1 > 0:
                        if dry:
                            dep_rate[node] += m1 * cr_
                        else:
                            rhs_atm[node] += m1 * cr_
                    if not dry:
                        wet.append(node)
                    shares = ({tg: wts[tg] / wsum for tg in tags} if wsum > 0
                              else {tg: 1.0 / len(tags) for tg in tags})
                    split.append((node, tags, m1, m2, cr_, Pn, shares))
                Dw = 0.0 if s.diffusion_coefficient is None else s.diffusion_coefficient
                cn = c[n]
                for k in range(1, m + 1):
                    sk = k / m
                    Sk = st.S0 + sk * (st.S1 - st.S0)
                    Sk1 = st.S0 + (k - 1) / m * (st.S1 - st.S0)
                    the = (st.th0 + sk * (st.th1 - st.th0)).mean(axis=1)
                    Dm = Dw * the ** (10.0 / 3.0) / ts ** 2
                    T = (s.transverse_dispersivity * speed + Dm)[:, None, None] * np.eye(2)[None]
                    T[mv] += (s.longitudinal_dispersivity - s.transverse_dispersivity) * qq[mv] / speed[mv, None, None]
                    dloc = p.area[:, None, None] * np.einsum("tid,tde,tje->tij", p.grad, T, p.grad)
                    Dmat = sp.csr_matrix((dloc.ravel(), (rows9, cols9)), shape=(N, N))
                    DL = s.longitudinal_dispersivity * speed + Dm
                    DT = s.transverse_dispersivity * speed + Dm
                    with np.errstate(divide="ignore", invalid="ignore"):
                        temporal = np.where(mv, speed * (speed / the) * delta / (2 * DL), 0.0)
                        spatial = np.where(mv, speed * ell / (2 * DL), 0.0)
                        trans = np.where(mv, CROSSWIND_FACTOR * speed * ellp / (2 * DT), 0.0)
                    along_ratio = float(np.max(spatial + temporal if advection == "upwind" else temporal))
                    decay = s.liquid_first_order_rate_constant * Sk + s.sorbed_first_order_rate_constant * P
                    A = (sp.diags((Sk + P) / delta + decay + st.diag) + Adv + Dmat).tocsr()
                    rhs = (Sk1 + P) * cn / delta + rhs_given + rhs_atm
                    if k == 1:
                        back = [node for node in wet if D[n][node] > 0]
                        if back:
                            raised[n] = True
                            rhs = rhs.copy()
                            for node in back:
                                rhs[node] += D[n][node] / delta
                                D[n][node] = 0.0
                    A0, rhs0 = A, rhs
                    if len(pres_nodes):
                        vals = np.zeros(N)
                        tk = st.t0 + k * delta
                        for tag, nodes, v in mine:
                            vals[nodes] = _prescribed_values(v, p.nodes[nodes], tk, tag, n)
                        supplied[n] = [min(supplied[n][0], float(np.min(vals[pres_nodes]))),
                                       max(supplied[n][1], float(np.max(vals[pres_nodes])))]
                        A = (Kp @ A + Ip).tocsr()
                        rhs = rhs * keep + vals
                    new = splu(A.tocsc()).solve(rhs)
                    # the longitudinal ratio counts only where the solved concentration varies over the body (post
                    # hoc, recheck S6: a uniform concentration has no front to spread, as for the transverse ratio)
                    if float(np.max(new) - np.min(new)) > RANGE_TOLERANCE * float(np.max(np.abs(new))):
                        r_i = max(r_i, along_ratio)
                    a_ = acc[n]
                    if len(pres_nodes):
                        # the solute a held row takes in is the tag's inflow (review: it was booked nowhere public)
                        r = A0 @ new - rhs0
                        a_["pres"] += delta * float(np.sum(r[pres_nodes]))
                        for tag, nodes, _v in mine:
                            a_["inward"][tag] = a_["inward"].get(tag, 0.0) + delta * float(np.sum(r[nodes] / count[nodes]))
                    if advection == "upwind" and mv.any():
                        # the transverse ratio weighed by the solved gradient (review): the crosswind numerical flux
                        # over the physical dispersive flux, rho_T D_T |g_perp| / (D_L |g_par| + D_T |g_perp|)
                        gc = np.einsum("tid,ti->td", p.grad, new[p.tris])
                        with np.errstate(divide="ignore", invalid="ignore"):
                            along = np.where(mv, np.abs(gc[:, 0] * q[:, 0] + gc[:, 1] * q[:, 1]) / speed, 0.0)
                            across = np.where(mv, np.abs(gc[:, 0] * -q[:, 1] + gc[:, 1] * q[:, 0]) / speed, 0.0)
                            physical = DL * along + DT * across
                            weighed = np.where(mv & (physical > 0), trans * DT * across / physical, 0.0)
                        # ... where the concentration's crosswind gradient matters in the body: at least
                        # TRANSVERSE_GRADIENT_SHARE of its largest gradient (a flat region's crosswind noise does not)
                        largest = float(np.max(np.hypot(gc[:, 0], gc[:, 1])))
                        span = float(np.max(new) - np.min(new))
                        varies = span > RANGE_TOLERANCE * float(np.max(np.abs(new)))
                        counted = (across >= TRANSVERSE_GRADIENT_SHARE * largest if largest > 0 and varies
                                   else np.zeros(p.M, bool))
                        if counted.any():
                            with np.errstate(divide="ignore", invalid="ignore"):
                                dperp = np.where(mv[:, None], np.stack([-q[:, 1], q[:, 0]], axis=1) / speed[:, None], 0.0)
                            extent = np.ptp(hull @ dperp.T, axis=0)
                            counted &= extent > 1.5 * ellp
                        if counted.any():
                            rt_i = max(rt_i, float(np.max(weighed[counted])))
                    if advection == "upwind" and mv.any():
                        evaporating = [node for node, _tags, _Pn, En, _a, dry, _w in st.atm if En > 0 and not dry]
                        if evaporating:
                            # the longitudinal ratio at the evaporating nodes where salt has built up above every
                            # supplied concentration (second review)
                            node_ratio = np.zeros(N)
                            np.maximum.at(node_ratio, p.tris, np.repeat((spatial + temporal)[:, None], 3, axis=1))
                            above = supplied[n][1] * (1 + RANGE_TOLERANCE)
                            for node in evaporating:
                                if new[node] > above and node_ratio[node] > layer[n][0]:
                                    layer[n] = (float(node_ratio[node]), (int(node), float(st.t1),
                                                                          float(new[node]), supplied[n][1]))
                    for nodes, x, tag in st.given:
                        a_["inward"][tag] = (a_["inward"].get(tag, 0.0)
                                              + delta * float(np.sum(x)) * conc.get(tag, {}).get(n, 0.0))
                    for tag, items in st.out_tags.items():
                        for nodes, coef in items:
                            a_["inward"][tag] = a_["inward"].get(tag, 0.0) - delta * float(np.sum(coef * new[nodes]))
                    for node, tags, m1, m2, cr_, Pn, shares in split:
                        for tg in tags:
                            w = shares[tg]
                            enter = m1 * cr_ if m1 > 0 else 0.0
                            a_["inward"][tg] = a_["inward"].get(tg, 0.0) + delta * w * (enter - m2 * new[node])
                            a_["runoff"][tg] = a_["runoff"].get(tg, 0.0) + delta * w * m2 * new[node]
                            rej = (Pn - m1) * cr_ if Pn - m1 > 0 else 0.0
                            a_["rejected"][tg] = a_["rejected"].get(tg, 0.0) + delta * w * rej
                    a_["residual"] += delta * float(np.sum(st.Rfree * new[st.free]))
                    a_["decay"] += delta * float(np.sum(decay * new))
                    D[n] = D[n] + delta * dep_rate
                    cn = new
                c[n] = cn
            S_end = st.S1
        substeps.append(nsub)
        crmax.append(cr_i)
        ratio.append(r_i)
        ratio_t.append(rt_i)
        for n in names:
            h = hist[n]
            h["c"].append(c[n].copy())
            h["D"].append(D[n].copy())
            h["S"].append(S_end)
            for key in ("inward", "runoff", "rejected"):
                h[key].append(acc[n][key])
            for key in ("decay", "residual", "pres"):
                h[key].append(acc[n][key])
    if S_first is None:
        S_first = p.scatter(p.area[:, None] / 3.0 * p.local(record[0]["h0"], need_derivatives=False)[0])
    for n in names:
        hist[n]["S"][0] = S_first
    decays = {s.name: s.liquid_first_order_rate_constant > 0 or s.sorbed_first_order_rate_constant > 0
              for s in solutes}
    checks = {n: (supplied[n], raised[n], decays[n], layer[n]) for n in names}
    return hist, Pcap, substeps, crmax, ratio, ratio_t, checks


def _prescribed_values(v, points, t, tag, name):
    if callable(v):
        count = shared.required_positionals(v)
        raw = v(readonly_copy(points), float(t)) if count == 2 else v(readonly_copy(points))
        a = np.asarray(raw, dtype=float)
        if a.shape != (len(points),) or not np.all(np.isfinite(a)):
            raise ValueError(f"prescribed_concentration[{tag!r}][{name!r}]: the callback must return a finite "
                             f"({len(points)},) array")
        return a
    return np.full(len(points), finite_scalar(v, f"prescribed_concentration[{tag!r}][{name!r}]"))


# -- the public function --------------------------------------------------------------------------------------------

def solve_richards_solute(mesh, *, solutes, initial_concentration, inflow_concentration=None,
                          prescribed_concentration=None, atmospheric_rain=None, bulk_mass_density=None,
                          advection="upwind", maximum_courant_number=1.0, **flow):
    """Solve the flow with ``solve_richards(mesh, **flow)`` and transport ``solutes`` on it; a RichardsSoluteResult.

    solutes: a non-empty tuple of Solute with distinct names. initial_concentration: {name: mol/m^3, an (N,) array or
    a callback (points)}, every solute. inflow_concentration: {tag: {name: mol/m^3 or a callback (t), whose 3-point
    Gauss-Legendre step mean is taken}}: the concentration of the water entering through the tag; required, for
    every solute, on each prescribed-head and water-level tag, each atmospheric tag whose potential is not a
    constant <= 0 and each inward-flux tag whose value is not a constant <= 0; refused on seepage and drainage tags.
    prescribed_concentration: {tag: {name: mol/m^3 or a callback (points[, t])}}, held at the tag's nodes at the end
    of each transport substep; not together with inflow_concentration for the same tag and solute.
    atmospheric_rain: {atmospheric tag: the rain part of its potential (the forms of
    potential_inward_volumetric_flux), "potential" (pure rain) or 0.0 (pure evaporation)}; a tag whose potential is
    not a constant needs an entry. bulk_mass_density: kg/m^3 > 0 (scalar or region table), required when a
    distribution_coefficient is > 0. advection: "upwind" (default) or "central". maximum_courant_number: > 0, or None
    for one transport substep per flow (sub)step. ``flow`` holds every keyword of solve_richards; ``time`` is
    required and mass="consistent" is refused.
    """
    for key, value in (("initial_concentration", initial_concentration), ("inflow_concentration", inflow_concentration),
                       ("prescribed_concentration", prescribed_concentration), ("bulk_mass_density", bulk_mass_density),
                       ("maximum_courant_number", maximum_courant_number)):
        refuse_tagged_text(key, value) if isinstance(value, Mapping) else refuse_text(key, value)
    for key, value in (("initial_concentration", initial_concentration), ("inflow_concentration", inflow_concentration),
                       ("prescribed_concentration", prescribed_concentration), ("atmospheric_rain", atmospheric_rain),
                       ("bulk_mass_density", bulk_mass_density), ("maximum_courant_number", maximum_courant_number)):
        pc.numpy_only(value, key, _MODULE)
    names = _check_solutes(solutes)
    if flow.get("time") is None:
        raise ValueError("solve_richards_solute is transient only: give time (a steady transport is not offered)")
    if flow.get("mass", "lumped") != "lumped":
        raise ValueError('mass="consistent" is refused by solve_richards_solute: the solute matrix is then not an '
                         "M-matrix, so the positivity of the lumped scheme is lost (registration 4.5)")
    if not isinstance(advection, str) or advection not in ("upwind", "central"):
        raise ValueError('advection must be "upwind" or "central"')
    if maximum_courant_number is not None:
        refuse_text("maximum_courant_number", maximum_courant_number)
        maximum_courant_number = finite_scalar(maximum_courant_number, "maximum_courant_number")
        if not maximum_courant_number > 0:
            raise ValueError("maximum_courant_number must be > 0, or None")
    sorbing = any(np.any(_per_triangle(mesh, s.distribution_coefficient, "distribution_coefficient") > 0)
                  for s in solutes)
    if bulk_mass_density is None:
        if sorbing:
            raise ValueError("a distribution_coefficient > 0 needs bulk_mass_density (kg/m^3)")
        rho = 0.0
    else:
        refuse_text("bulk_mass_density", bulk_mass_density)
        rho = pc.per_triangle(mesh, bulk_mass_density, "bulk_mass_density", positive=True)
    # the flow's problem, built once to check the tags before the flow runs
    probe = shared.common(mesh, flow.get("soil"), flow.get("gravity_direction"), shared.mapping(flow.get(
        "prescribed_pressure_head"), "prescribed_pressure_head"), shared.mapping(flow.get("inward_volumetric_flux"),
        "inward_volumetric_flux"), shared.tags(flow.get("free_drainage", ()), "free_drainage"),
        shared.tags(flow.get("seepage_face", ()), "seepage_face"), None, "lumped", True,
        flow.get("atmospheric_boundary"), flow.get("water_level_elevation"))
    if not isinstance(initial_concentration, Mapping):
        raise ValueError("initial_concentration must map every solute name to a value")
    unknown = [k for k in initial_concentration if k not in names]
    missing = [n for n in names if n not in initial_concentration]
    if unknown or missing:
        raise ValueError(f"initial_concentration: missing {missing}, unknown {unknown}")
    init = {n: _initial(initial_concentration[n], probe.nodes, n) for n in names}
    inflow = _tag_map(inflow_concentration, "inflow_concentration", probe, names)
    prescribed = _tag_map(prescribed_concentration, "prescribed_concentration", probe, names)
    for tag, per in prescribed.items():
        both = [n for n in per if n in inflow.get(tag, {})]
        if both:
            raise ValueError(f"tag {tag!r} gives {both} both inflow_concentration and prescribed_concentration")
    rain = _rain_parts(probe, atmospheric_rain, {"atmospheric_boundary": flow.get("atmospheric_boundary") or {}})
    _check_inflow(probe, inflow, names, {"prescribed_pressure_head": flow.get("prescribed_pressure_head"),
                                         "atmospheric_boundary": flow.get("atmospheric_boundary") or {},
                                         "inward_volumetric_flux": flow.get("inward_volumetric_flux") or {}},
                  prescribed, rain)
    record = type("Record", (list,), {})()
    if flow.pop("step_check", False) is not False:
        raise ValueError("step_check is not offered with solutes: the transport would need its own time-step check, "
                         "which is not gated; solve_richards(step_check=True) judges the flow alone")
    result = shared.solve(mesh, recorder=record, **flow)
    p = record.problem
    rain = _rain_parts(p, atmospheric_rain, {"atmospheric_boundary": flow.get("atmospheric_boundary") or {}})
    times = np.asarray(result.time)
    steps_of, n = [[], []], 1
    for rec in record:                       # each outer interval ends with the substep whose t1 is its end
        steps_of[n].append(rec)
        if rec["t1"] == times[n] and n < len(times) - 1:
            n += 1
            steps_of.append([])
    hist, Pcap, substeps, crmax, ratio, ratio_t, checks = _transport(
        p, times, record, steps_of, solutes, init, inflow, prescribed, rain, rho, advection, maximum_courant_number)
    return _result(result, times, solutes, hist, Pcap, substeps, crmax, ratio, ratio_t, advection, checks)


def _initial(value, points, name):
    if callable(value):
        raw = value(readonly_copy(points))
        a = np.asarray(raw, dtype=float)
        if a.shape != (len(points),) or not np.all(np.isfinite(a)):
            raise ValueError(f"initial_concentration[{name!r}]: the callback must return a finite ({len(points)},) "
                             "array")
        return a
    refuse_text(f"initial_concentration[{name!r}]", value)
    a = np.asarray(value)
    if isinstance(value, (bool, np.bool_)) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"initial_concentration[{name!r}] must be finite (mol/m^3)")
    if a.shape == ():
        return np.full(len(points), float(a))
    if a.shape != (len(points),):
        raise ValueError(f"initial_concentration[{name!r}] must be a scalar or an ({len(points)},) array at the nodes")
    return a.astype(float)


def _result(flow, times, solutes, hist, Pcap, substeps, crmax, ratio, ratio_t, advection, checks):
    dts = np.diff(times)
    out = {k: {} for k in ("c", "stored", "dep", "depn", "inward", "runoff", "rejected", "decay", "residual", "sm1",
                           "sm2", "min", "max", "neg", "md")}
    sentences = []
    worst = []
    for s in solutes:
        n = s.name
        h = hist[n]
        C = np.array(h["c"])
        Dn = np.array(h["D"])
        stored = np.array([float(np.sum((h["S"][k] + Pcap[n]) * C[k])) for k in range(len(C))])
        dep = Dn.sum(axis=1)
        M = stored + dep
        tags = sorted({t for d in h["inward"] for t in d})
        inward = {t: np.array([d.get(t, 0.0) for d in h["inward"]]) for t in tags}
        atags = sorted({t for d in h["runoff"] for t in d})
        runoff = {t: np.array([d.get(t, 0.0) for d in h["runoff"]]) for t in atags}
        rejected = {t: np.array([d.get(t, 0.0) for d in h["rejected"]]) for t in atags}
        decay, resid, pres = np.array(h["decay"]), np.array(h["residual"]), np.array(h["pres"])
        net = sum(inward.values(), np.zeros(len(times))) + resid - decay    # held rows: in their tags' rates
        dM = np.diff(M)
        defect = np.concatenate([[0.0], dM - net[1:]])
        scale = (np.abs(np.concatenate([[0.0], dM])) + sum((np.abs(v) for v in inward.values()), np.zeros(len(times)))
                 + sum((np.abs(v) for v in runoff.values()), np.zeros(len(times))) + np.abs(resid) + decay)
        rounding = 100 * _EPS * max(float(np.sum(np.abs((h["S"][k] + Pcap[n]) * C[k]))) for k in range(len(C)))
        den = max(float(np.max(scale)), gr.BALANCE_SCALE_FLOOR * float(np.max(np.abs(M))), rounding)
        sm1 = defect / den if den > 0 else defect
        tot = float(np.sum(sum((np.abs(v) for v in inward.values()), np.zeros(len(times)))
                           + sum((np.abs(v) for v in runoff.values()), np.zeros(len(times))) + decay))
        sm2 = abs(M[-1] - M[0] - float(np.sum(net[1:]))) / tot if tot > 0 else 0.0
        shown = np.where(Dn > 0, np.nan, C)
        finite = np.where(np.isfinite(shown), shown, np.nan)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            lo, hi = np.nanmin(finite, axis=1), np.nanmax(finite, axis=1)
        rate = lambda v: np.concatenate([[0.0], v[1:] / dts])
        if True:
            out["c"][n] = _frozen(shown)
            out["stored"][n] = _frozen(stored)
            out["dep"][n] = _frozen(dep)
            out["depn"][n] = _frozen(Dn)
            out["inward"][n] = MappingProxyType({t: _frozen(rate(v)) for t, v in inward.items()})
            out["runoff"][n] = MappingProxyType({t: _frozen(rate(v)) for t, v in runoff.items()})
            out["rejected"][n] = MappingProxyType({t: _frozen(rate(v)) for t, v in rejected.items()})
            out["decay"][n] = _frozen(rate(decay))
            out["residual"][n] = _frozen(rate(resid))
            out["sm1"][n] = _frozen(sm1)
            out["sm2"][n] = float(sm2)
            out["min"][n] = _frozen(lo)
            out["max"][n] = _frozen(hi)
            out["neg"][n] = _frozen(np.sum(finite < 0, axis=1).astype(int))
            out["md"][n] = s.diffusion_coefficient is not None
        own = float(np.nanmax(np.abs(finite)))
        worst.append((n, float(np.nanmin(finite)), own))
        (low_s, high_s), raised, decays, (layer_e, where) = checks[n]
        tol = RANGE_TOLERANCE * max(abs(low_s), abs(high_s), high_s - low_s) + 64 * _EPS * own
        above = not raised and float(np.nanmax(finite)) > high_s + tol
        below = not raised and not decays and float(np.nanmin(finite)) < low_s - tol
        if above or below:
            sentences.append(
                f"{RANGE_SENTENCE} of {n!r} ([{low_s:.6g}, {high_s:.6g}] mol/m^3: initial, inflow and prescribed): it "
                f"reaches [{float(np.nanmin(finite)):.6g}, {float(np.nanmax(finite)):.6g}] where no evaporation and no "
                "dissolving deposit can raise it" + ("" if decays else " and no decay lower it")
                + ("; central advection overshoots at a front sharper than the mesh: use upwind or a finer mesh"
                   if advection == "central" else "; dispersion on obtuse or anisotropic elements can overshoot"))
        if where is not None and layer_e > EVAPORATION_LAYER_LIMIT:
            node, t_at, c_at, supply = where
            sentences.append(
                f"{EVAPORATION_LAYER_SENTENCE}: where salt of {n!r} has built up under an evaporating surface "
                f"(node {node} at t = {t_at:g} s: {c_at:.4g} mol/m^3 against at most {supply:.4g} supplied), upwind's "
                f"longitudinal ratio there is {layer_e:.3g}, above {EVAPORATION_LAYER_LIMIT:g}: the salt there may be "
                f"up to about {100 * EVAPORATION_LAYER_ERROR_SHARE * layer_e:.0f} % low; refine the mesh under the "
                'surface or use advection="central"')
    floor = 64 * _EPS * max((w[2] for w in worst), default=0.0)
    named = [f"{n!r} to {low:.3g} mol/m^3 (its largest |c| {own:.3g})" for n, low, own in worst
             if low < -max(NEGATIVE_CONCENTRATION_TOLERANCE * own, floor)]
    if named:
        warnings.warn("the solved concentration falls below zero: " + ", ".join(named) + "; nothing is clipped "
                      "(dispersion on obtuse or anisotropic elements, or central advection)",
                      NegativeConcentrationWarning, stacklevel=3)
    ratio, ratio_t = np.array(ratio), np.array(ratio_t)
    if np.max(ratio) > NUMERICAL_DISPERSION_RATIO_LIMIT or np.max(ratio_t) > NUMERICAL_DISPERSION_RATIO_LIMIT:
        k = int(np.argmax(np.maximum(ratio, ratio_t)))
        which = "longitudinal" if ratio[k] >= ratio_t[k] else "transverse"
        worst_ratio = max(ratio[k], ratio_t[k])
        sentences.append(
            f"numerical dispersion: the largest {which} ratio of numerical to physical dispersion is "
            f"{worst_ratio:.3g} (interval {k}, longitudinal {ratio[k]:.3g}, transverse "
            f"{ratio_t[k]:.3g}), "
            f"above {NUMERICAL_DISPERSION_RATIO_LIMIT:g}: a front spreads about {100 * _spread_excess(worst_ratio):.0f} % "
            f"too wide {'along' if which == 'longitudinal' else 'across'} the flow; "
            + ("central advection carries no numerical dispersion in space, the ratio is that of the time steps; "
               if advection == "central" else "refine the mesh or lower maximum_courant_number; ")
            + "the transverse ratio can overstate the crosswind part on elongated elements (amendment 3, H2)")
    return RichardsSoluteResult(
        flow=flow, time=_frozen(times), concentration=MappingProxyType(out["c"]),
        stored_species_per_depth=MappingProxyType(out["stored"]),
        deposited_species_per_depth=MappingProxyType(out["depn"]),
        inward_species_rate_per_depth=MappingProxyType(out["inward"]),
        runoff_species_rate_per_depth=MappingProxyType(out["runoff"]),
        rejected_species_rate_per_depth=MappingProxyType(out["rejected"]),
        decay_species_rate_per_depth=MappingProxyType(out["decay"]),
        residual_species_rate_per_depth=MappingProxyType(out["residual"]),
        relative_species_balance=MappingProxyType(out["sm1"]),
        cumulative_relative_species_balance=MappingProxyType(out["sm2"]),
        minimum_concentration=MappingProxyType(out["min"]), maximum_concentration=MappingProxyType(out["max"]),
        negative_node_count=MappingProxyType(out["neg"]), molecular_diffusion=MappingProxyType(out["md"]),
        transport_substeps=_frozen(np.array(substeps, dtype=int)), maximum_courant_number=_frozen(crmax),
        maximum_numerical_dispersion_ratio=_frozen(ratio),
        maximum_transverse_numerical_dispersion_ratio=_frozen(ratio_t), warnings=tuple(sentences))
