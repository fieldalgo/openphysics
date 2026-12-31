# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D variably saturated flow (the Richards equation) on P1 triangles, per metre of depth.

    dW(h)/dt + div q = 0,    q = -K(h) (grad h - g_hat),    W(h) = theta(h) + S_s max(h, 0)

for the pressure head h (m) on one conforming triangle mesh in metres, with a van Genuchten-Mualem or exponential
(Gardner) soil per region, the unit gravity direction g_hat and an optional specific storage S_s (1/m) that acts
where h > 0. Mixed form with backward Euler (Celia, Bouloutas and Zarba 1990), lumped (row-sum) storage by default,
the element conductivity the mean of its three nodal K, modified Picard or Newton. Prescribed heads, inward fluxes,
free drainage and seepage faces are given per tag of ``mesh.boundary_edges``; untagged exterior edges carry no
flow. NumPy and SciPy only. See docs/packages/galerkin/richards.md.
"""
import inspect
import math
from collections.abc import Mapping
from dataclasses import dataclass, replace
from types import MappingProxyType, SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _porous_common as pc
from . import _richards_shared as _shared
from ._pivot_check import clearly_regular
from .core.checks import finite_scalar, readonly_copy
from .core.dissection import backward_error, dissected_factor, nested_dissection
from .core.materials import is_per_region, region_index
from .mesh import Mesh
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import FACTOR as _FLOOR_FACTOR
from ._shared_edges import refuse_dropped, refuse_shared_edges

__all__ = ["AtmosphericBoundary", "ExponentialGardner", "RichardsConvergenceError", "RichardsResult",
           "SteadyRichardsResult", "VanGenuchtenMualem", "solve_richards", "solve_steady_richards"]

_MODULE = "galerkin.richards"
_EPS = np.finfo(float).eps
_HEAD_TOLERANCE = 1e-8                   # m, the default of head_tolerance
_DRAINAGE_FACING_UP = -1e-12
#: nodes from which the matrices of a solve are factored in a symmetric order, and the matrix from which the time of making a
#: nested-dissection order (that of about ten factorizations) is worth it
ORDERED_FROM, DISSECTED_FROM = 1000, 12
#: componentwise backward error of a solve with an earlier factor, and the most steps it may take
REFINED, REFINEMENTS = 1e-14, 12


class RichardsConvergenceError(ValueError):
    """A solve that did not converge: a transient step that still fails after step_halvings halvings
    (``solve_richards``), or a continuation step of ``solve_steady_richards`` with no converged solution. The message
    names the time or the continuation step and the last reason (iterations, head update and relative residual, or
    the passes of the seepage and atmospheric nodes). Also raised when an outward inward_volumetric_flux drives its
    edges below EVAPORATION_HEAD_LIMIT (the soil cannot supply it). A ValueError, so callers that catch the engine's
    refusals still catch it."""


# -- soils -------------------------------------------------------------------------------------------------------

def _soil_scalar(value, name):
    refuse_text(name, value)
    pc.numpy_only(value, name, _MODULE)
    return finite_scalar(value, name)


def _water_contents(residual, saturated):
    if not 0 <= residual < saturated <= 1:
        raise ValueError("water contents need 0 <= residual_water_content < saturated_water_content <= 1")


#: m, the most negative air_entry_head accepted: below it the law is a different soil model, not a regularisation
AIR_ENTRY_HEAD_MINIMUM = -0.1
#: a refusal for a soil with n below this and no air_entry_head names air_entry_head as the way out
AIR_ENTRY_HINT_EXPONENT = 1.2
#: a refusal also names air_entry_head when the failing iterate has a free node this close to saturation (m) in a
#: van Genuchten-Mualem soil with n < 2 and no air entry (registered before the code: Newton stops there, where K's
#: slope is unbounded)
AIR_ENTRY_NEAR_SATURATION = 0.05
#: ... and Newton has stopped: the last head update below this (m; addendum 1 of that registration)
AIR_ENTRY_STALL_UPDATE = 1e-6
#: the steady default guess under free drainage alone: in a soil whose Ks the mean drained flux reaches, the guess is
#: the head at which K is this fraction of Ks (amendment 1 of the free-drainage guess registration), never 0
DRAINAGE_GUESS_CAP = 0.99
#: Newton's step near saturation (post hoc): at a free node of a van Genuchten-Mualem soil with n < 2 and no air
#: entry, the step is taken in u, h = -h0 (|u| / h0)^(1/(n - 1)) for -h0 < u < 0, h0 this scale over alpha (below
#: -h0 linear with the same slope, h = u for u >= 0). K falls like |h|^(n - 1) below saturation, nearly a jump for a
#: clay, so a step in h overshoots across h = 0 about 1 / (n - 1) times and the line search then halves without end; in
#: u, K falls about linearly. Only the step's map changes: the residual, its tests and the converged heads are those of
#: the law. A steady solve tries it first from each start, then Newton in h; a time step only where it failed without
#: it at the last halving
NEAR_SATURATION_SCALE = 0.01
#: step_check (registered before the code; the thresholds were chosen on development data and frozen before the
#: held-out run): a quantity's estimated time-step error, |Q_dt - Q_dt/2| over the returned run's largest change of Q,
#: warns above this
STEP_CHECK_LIMIT = 0.03
#: ... and the steps advised aim at this estimate (first order: ceil(n x estimate / STEP_CHECK_ADVICE))
STEP_CHECK_ADVICE = 0.015
#: a water quantity whose change is below this share of the run's largest water change has no verdict; the depth of
#: the added water's centroid has none where the stored change is below that share or its own change below
#: STEP_CHECK_DEPTH_FLOOR m
STEP_CHECK_FLOOR = 0.01
STEP_CHECK_DEPTH_FLOOR = 0.01
#: the share of the stored water at or below which a change is rounding
STEP_CHECK_ROUNDING = 1e-10
#: a quantity estimated at most STEP_CHECK_LIMIT has no verdict where more than this share of its change (the sum over
#: the asked-for intervals of |change|, in the returned run) falls in intervals that the run at the asked-for steps
#: halved itself as far as the check: there the two runs take the same steps and compare nothing (amendments after
#: review). An estimate above the limit warns whatever its share. 0.05, by the rule registered before the second
#: amendment's run: 0.4 unless a quantity more than 5 % off (settled reference) was left silent at 0.4 on the new runs
#: or on the reviewer's; a reviewer's case was (sand under clay, share 0.127, estimate 0.01 %, error 6.5 %)
STEP_CHECK_SAME_SHARE = 0.05
#: a run of fewer asked-for steps is not judged unless it warns: on few steps both runs can give the same steady flow
#: (3 after review, then 4, set after a three-step run whose bottom outflow was about 13 % off with an estimate of 0)
STEP_CHECK_MIN_STEPS = 4
#: the start of the step check's warning sentence, and of its sentence where it cannot speak
STEP_CHECK_SENTENCE = "step check: estimated time-step error"
STEP_CHECK_NOT_JUDGED = "step check: time-step error not judged"


class VanGenuchtenMualem:
    """van Genuchten (1980) retention with Mualem's (1976) conductivity, m = 1 - 1/n; saturated for h >= 0:

    Se = [1 + (alpha |h|)^n]^(-m),  theta = theta_r + (theta_s - theta_r) Se,  K = Ks Se^l [1 - (1 - Se^(1/m))^m]^2.

    air_entry_head h_s (m, -0.1 <= h_s <= 0; None or 0 is the law above, bit for bit): the air-entry form of Vogel,
    van Genuchten and Cislerova (2001) and Ippisch, Vogel and Bastian (2006). With G = [1 + (alpha |h|)^n]^(-m) and
    S_c = G(h_s): for h < h_s, Se = G / S_c and K = Ks Se^l (N(G) / N(S_c))^2 with N(x) = 1 - (1 - x^(1/m))^m; for
    h >= h_s the soil is saturated. It removes the unbounded dK/dh at saturation for n < 2, and it changes the soil:
    on h < h_s, K is the law above times S_c^(-l) N(S_c)^(-2) (10.3 for a clay with n = 1.09 at h_s = -2 cm).
    """

    def __init__(self, *, residual_water_content, saturated_water_content, van_genuchten_alpha, van_genuchten_exponent,
                 saturated_hydraulic_conductivity, pore_connectivity=0.5, air_entry_head=None):
        tr = _soil_scalar(residual_water_content, "residual_water_content")
        ts = _soil_scalar(saturated_water_content, "saturated_water_content")
        al = _soil_scalar(van_genuchten_alpha, "van_genuchten_alpha")
        n = _soil_scalar(van_genuchten_exponent, "van_genuchten_exponent")
        ks = _soil_scalar(saturated_hydraulic_conductivity, "saturated_hydraulic_conductivity")
        ell = _soil_scalar(pore_connectivity, "pore_connectivity")
        _water_contents(tr, ts)
        if not al > 0:
            raise ValueError("van_genuchten_alpha must be > 0 (1/m)")
        if not n > 1:
            raise ValueError("van_genuchten_exponent must be > 1")
        if not ks > 0:
            raise ValueError("saturated_hydraulic_conductivity must be > 0 (m/s)")
        self.residual_water_content, self.saturated_water_content = tr, ts
        self.van_genuchten_alpha, self.van_genuchten_exponent = al, n
        self.saturated_hydraulic_conductivity, self.pore_connectivity = ks, ell
        hs = None if air_entry_head is None else _soil_scalar(air_entry_head, "air_entry_head")
        if hs is not None:
            if hs > 0:
                raise ValueError("air_entry_head must be <= 0 (m): the head at which the soil starts to desaturate")
            if hs < AIR_ENTRY_HEAD_MINIMUM:
                raise ValueError(f"air_entry_head {hs!r} m is below {AIR_ENTRY_HEAD_MINIMUM:g} m: larger air-entry "
                                 "heads make a different soil model, not a regularisation of this one")
            hs = None if hs == 0 else hs
        self.air_entry_head = hs

    def __repr__(self):
        air = "" if self.air_entry_head is None else f", air_entry_head={self.air_entry_head!r}"
        return (f"VanGenuchtenMualem(residual_water_content={self.residual_water_content!r}, saturated_water_content="
                f"{self.saturated_water_content!r}, van_genuchten_alpha={self.van_genuchten_alpha!r}, "
                f"van_genuchten_exponent={self.van_genuchten_exponent!r}, saturated_hydraulic_conductivity="
                f"{self.saturated_hydraulic_conductivity!r}, pore_connectivity={self.pore_connectivity!r}{air})")

    def water_content(self, *, pressure_head):
        """theta(h) at the pressure head (m)."""
        return _theta(self, _head_array(pressure_head))

    def conductivity(self, *, pressure_head):
        """K(h) in m/s."""
        return _k_and_derivative(self, _head_array(pressure_head))[0]

    def capacity(self, *, pressure_head):
        """C(h) = d theta/dh in 1/m (0 for h >= 0)."""
        return _capacity(self, _head_array(pressure_head))


class ExponentialGardner:
    """Exponential (Gardner 1958) conductivity with theta linear in K (the Srivastava-Yeh and Tracy form):
    K = Ks e^(alpha h), theta = theta_r + (theta_s - theta_r) e^(alpha h) for h < 0; saturated for h >= 0."""

    def __init__(self, *, residual_water_content, saturated_water_content, gardner_alpha,
                 saturated_hydraulic_conductivity):
        tr = _soil_scalar(residual_water_content, "residual_water_content")
        ts = _soil_scalar(saturated_water_content, "saturated_water_content")
        al = _soil_scalar(gardner_alpha, "gardner_alpha")
        ks = _soil_scalar(saturated_hydraulic_conductivity, "saturated_hydraulic_conductivity")
        _water_contents(tr, ts)
        if not al > 0:
            raise ValueError("gardner_alpha must be > 0 (1/m)")
        if not ks > 0:
            raise ValueError("saturated_hydraulic_conductivity must be > 0 (m/s)")
        self.residual_water_content, self.saturated_water_content = tr, ts
        self.gardner_alpha, self.saturated_hydraulic_conductivity = al, ks

    def __repr__(self):
        return (f"ExponentialGardner(residual_water_content={self.residual_water_content!r}, saturated_water_content="
                f"{self.saturated_water_content!r}, gardner_alpha={self.gardner_alpha!r}, "
                f"saturated_hydraulic_conductivity={self.saturated_hydraulic_conductivity!r})")

    def water_content(self, *, pressure_head):
        """theta(h) at the pressure head (m)."""
        return _theta(self, _head_array(pressure_head))

    def conductivity(self, *, pressure_head):
        """K(h) in m/s."""
        return _k_and_derivative(self, _head_array(pressure_head))[0]

    def capacity(self, *, pressure_head):
        """C(h) = d theta/dh in 1/m (0 for h >= 0)."""
        return _capacity(self, _head_array(pressure_head))


_SOILS = (VanGenuchtenMualem, ExponentialGardner)


# The soil laws, by soil class (module functions, so the solver reads only the soils' public parameters).

def _vg_se(soil, h):
    m = 1.0 - 1.0 / soil.van_genuchten_exponent
    a = soil.van_genuchten_alpha * np.abs(np.minimum(h, 0.0))
    return np.where(h < 0, (1.0 + a ** soil.van_genuchten_exponent) ** (-m), 1.0)


def _vg_theta(soil, h):
    tr, ts = soil.residual_water_content, soil.saturated_water_content
    return tr + (ts - tr) * _vg_se(soil, h)


def _vg_capacity(soil, h):
    tr, ts, al, n = (soil.residual_water_content, soil.saturated_water_content, soil.van_genuchten_alpha,
                     soil.van_genuchten_exponent)
    m = 1.0 - 1.0 / n
    a = al * np.abs(np.minimum(h, 0.0))
    return np.where(h < 0, (ts - tr) * m * n * al * a ** (n - 1.0) * (1.0 + a ** n) ** (-m - 1.0), 0.0)


def _log_rest(a, n):
    """log(a^n / (1 + a^n)) without cancellation: n log a - log1p(a^n) for a <= 1, -log1p(a^-n) for a > 1 (the first
    form cancels for a dry soil, a >> 1: 1e-10 relative in K at h = -100 m for the Celia soil)."""
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        return np.where(a > 1.0, -np.log1p(a ** (-n)), n * np.log(a) - np.log1p(a ** n))


def _vg_k(soil, h, derivative=True):
    """(K, dK/dh or, without ``derivative``, None). 1 - Se^(1/m) is a^n / (1 + a^n) exactly (Se = (1 + a^n)^-m), so it is evaluated from a = alpha |h|,
    not from Se: through Se it cancels near saturation, and for n < 2 K then jumps by about eps^m between heads one
    rounding apart (5 % for m = 0.083; amendment 3, 15.1)."""
    n = soil.van_genuchten_exponent
    m = 1.0 - 1.0 / n
    ell, ks = soil.pore_connectivity, soil.saturated_hydraulic_conductivity
    wet = h < 0
    a = soil.van_genuchten_alpha * np.where(wet, -h, 1.0)
    an = a ** n
    s = (1.0 + an) ** (-m)                                   # Se
    log_rest = _log_rest(a, n)                               # log(1 - Se^(1/m)) = log(a^n / (1 + a^n))
    bracket = -np.expm1(m * log_rest)                        # 1 - (1 - Se^(1/m))^m without cancellation
    k = np.where(wet, ks * s ** ell * bracket ** 2, ks)
    if not derivative:
        return k, None
    dbracket = np.exp((m - 1.0) * log_rest) * s ** (1.0 / m - 1.0)
    dk_dse = ks * (ell * s ** (ell - 1.0) * bracket ** 2 + 2.0 * s ** ell * bracket * dbracket)
    span = soil.saturated_water_content - soil.residual_water_content
    dk = np.where(wet, dk_dse * _vg_capacity(soil, h) / span, 0.0)
    # where a^n underflows below h = 0, dK/dh is not finite: Newton takes 0 there, as modified Picard does everywhere
    return k, np.where(np.isfinite(dk), dk, 0.0)


def _vg_all(soil, h):
    """(theta, C, K, dK/dh): ``_vg_theta``, ``_vg_capacity`` and ``_vg_k`` to the last bit, with their powers taken once. Most of a
    solve's time goes into these laws."""
    tr, ts, al, n = (soil.residual_water_content, soil.saturated_water_content, soil.van_genuchten_alpha,
                     soil.van_genuchten_exponent)
    m = 1.0 - 1.0 / n
    ell, ks = soil.pore_connectivity, soil.saturated_hydraulic_conductivity
    wet = h < 0
    a = al * np.where(wet, -h, 1.0)
    an = a ** n
    one = 1.0 + an
    s = one ** (-m)
    log_rest = np.where(a > 1.0, -np.log1p(a ** (-n)), n * np.log(a) - np.log1p(an))
    bracket = -np.expm1(m * log_rest)
    sl, squared = s ** ell, bracket ** 2
    dbracket = np.exp((m - 1.0) * log_rest) * s ** (1.0 / m - 1.0)
    dk_dse = ks * (ell * s ** (ell - 1.0) * squared + 2.0 * sl * bracket * dbracket)
    capacity = np.where(wet, (ts - tr) * m * n * al * a ** (n - 1.0) * one ** (-m - 1.0), 0.0)
    dk = np.where(wet, dk_dse * capacity / (ts - tr), 0.0)
    return (tr + (ts - tr) * np.where(wet, s, 1.0), capacity, np.where(wet, ks * sl * squared, ks),
            np.where(np.isfinite(dk), dk, 0.0))


def _gardner_kr(soil, h):
    return np.exp(soil.gardner_alpha * np.minimum(h, 0.0))


def _gardner_theta(soil, h):
    tr, ts = soil.residual_water_content, soil.saturated_water_content
    return tr + (ts - tr) * _gardner_kr(soil, h)


def _gardner_capacity(soil, h):
    span = soil.saturated_water_content - soil.residual_water_content
    return np.where(h < 0, soil.gardner_alpha * span * _gardner_kr(soil, h), 0.0)


def _gardner_k(soil, h, derivative=True):
    k = soil.saturated_hydraulic_conductivity * _gardner_kr(soil, h)
    return k, None if not derivative else np.where(h < 0, soil.gardner_alpha * k, 0.0)


def _air_entry(soil):
    """(S_c, the K factor S_c^(-l) N(S_c)^(-2)) of an air-entry soil (exact, through a^n / (1 + a^n))."""
    n = soil.van_genuchten_exponent
    m = 1.0 - 1.0 / n
    a = soil.van_genuchten_alpha * (-soil.air_entry_head)
    sc = (1.0 + a ** n) ** (-m)
    d = -np.expm1(m * _log_rest(a, n))
    return sc, sc ** (-soil.pore_connectivity) / d ** 2


def _air_theta(soil, h):
    if soil.air_entry_head is None:
        return _vg_theta(soil, h)
    sc, _ = _air_entry(soil)
    tr, ts = soil.residual_water_content, soil.saturated_water_content
    return np.where(h < soil.air_entry_head, tr + (ts - tr) * _vg_se(soil, h) / sc, ts)


def _air_capacity(soil, h):
    if soil.air_entry_head is None:
        return _vg_capacity(soil, h)
    sc, _ = _air_entry(soil)
    return np.where(h < soil.air_entry_head, _vg_capacity(soil, h) / sc, 0.0)


def _air_k(soil, h, derivative=True):
    if soil.air_entry_head is None:
        return _vg_k(soil, h, derivative)
    _, factor = _air_entry(soil)
    k, dk = _vg_k(soil, h, derivative)
    wet = h < soil.air_entry_head
    return (np.where(wet, factor * k, soil.saturated_hydraulic_conductivity),
            np.where(wet, factor * dk, 0.0) if derivative else None)


_LAWS = {VanGenuchtenMualem: (_air_theta, _air_capacity, _air_k),
         ExponentialGardner: (_gardner_theta, _gardner_capacity, _gardner_k)}
# the laws evaluate both branches of np.where: the discarded branch may divide by zero or overflow, so NumPy's
# floating-point messages are silenced there (no value that is kept is non-finite: dK/dh is made finite above)
_QUIET = dict(divide="ignore", over="ignore", invalid="ignore", under="ignore")


def _theta(soil, h):
    with np.errstate(**_QUIET):
        return _LAWS[type(soil)][0](soil, h)


def _capacity(soil, h):
    with np.errstate(**_QUIET):
        return _LAWS[type(soil)][1](soil, h)


def _k_and_derivative(soil, h, derivative=True):
    """(K, dK/dh) at h; (K, None) without ``derivative``."""
    with np.errstate(**_QUIET):
        return _LAWS[type(soil)][2](soil, h, derivative)


def _head_array(value):
    refuse_text("pressure_head", value)
    pc.numpy_only(value, "pressure_head", _MODULE)
    a = np.asarray(value)
    if isinstance(value, (bool, np.bool_)) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError("pressure_head must be finite real numbers (m)")
    return a.astype(float)


# -- results -----------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class RichardsResult(ResultSurface):
    """A transient variably saturated flow, per metre of depth; index 0 is the initial state. Arrays are read-only.

    time (S+1,) s; pressure_head (S+1, N) m; water_content and saturation (S+1, N) (an interface node: the
    area-weighted mean over its soils); darcy_flux (S+1, M, 2) m/s at the centroids, -K_e (grad h - g_hat);
    outward_flow_rate_per_depth {tag: (S+1,) m^2/s} (index 0 is 0; a prescribed-head or active seepage row gives
    minus its residual, shared equally among the tags that prescribe it; a substepped interval gives the dt-weighted
    mean of its substeps); cumulative_inflow_per_depth {tag: (S+1,) m^2}; stored_water_per_depth (S+1,) m^2;
    mass_balance_residual (S+1,), (dW - dt x net inflow) of each step over the largest |dW| + dt x sum of |tag rate|
    of the run, the scale at least BALANCE_SCALE_FLOOR x the largest stored water; mass_balance_step_residual
    (S+1,), the same over the step's own sum (with the same floor); iterations, substeps and
    seepage_passes (S+1,) int; seepage_active {tag: (S+1, n) bool} at seepage_nodes {tag: (n,)};
    max_flux_tag_head {tag: (S+1,) m}, the largest head on each inward-flux tag; infiltration_head {tag: (S+1,) m},
    the largest head on the tag's edges that face upwards (n . (-g_hat) > 0) and take an infiltration (> 0) at that
    step, NaN at index 0 and at steps without one (the infiltration warning of 14.9); front_resolution, the largest
    range of an element's nodal theta over theta_s - theta_r of its soil, over elements and steps (14.4, reported);
    front_conductivity_ratio, the largest max K / min K over an element's three nodes, over elements and steps
    (15.2, reported); warnings, plain sentences: infiltration above 10 x head_tolerance (the flux is still forced in,
    so the head there is not physical). Front resolution is not judged: neither measure is a reliable indicator of
    the infiltration's error (amendment 3, 15.8 and 15.10). The outward rate of a flux tag at index n is its mean over the step
    (14.2). At a node shared by a seepage tag and a prescribed-head tag, the head tag takes the node's whole reaction:
    the split between the two is mesh dependent and only their total is accurate (14.3).

    Atmospheric tags (index 0 is 0; a substepped interval the dt-weighted mean): potential_inflow_rate_per_depth
    {tag: (S+1,) m^2/s}, the step mean of the potential over the tag's edges; runoff_rate_per_depth, the sum of -R_i
    over its ponded nodes; unmet_evaporation_rate_per_depth, the sum of R_i over its limited nodes held at h_crit and of
    -b_i over its dry limited nodes (a node shared by two atmospheric tags shares equally); their
    outward_flow_rate_per_depth is -(potential - runoff + unmet), the water that crosses the soil boundary;
    cumulative_runoff_per_depth {tag: (S+1,) m^2}; atmospheric_nodes {tag: (n,)} (the tag's nodes but its
    prescribed-head nodes) and atmospheric_state {tag: (S+1, n) int8}, 0 flux, 1 ponded, -1 limited (0 while a water
    level holds the node). A limited node is held at h_crit while that takes no more than the potential and no water
    into the soil (0 <= R_i <= -b_i); where the soil there is drier than h_crit and holding it would take water in
    (R_i > -b_i), the node is dry: free, without flux, the whole potential unmet, until its head rises above h_crit.
    Water-level tags: seepage_outflow_rate_per_depth {tag: (S+1,) m^2/s}, the part of the tag's outward rate through
    its active seepage nodes; water_level_nodes {tag: (n,)} and water_level_held {tag: (S+1, n) bool}; their seepage
    nodes are in seepage_nodes and seepage_active.
    step_check: None, or with solve_richards(step_check=True) the check's report (a read-only mapping, see
    solve_richards); the result is then that of the run with every step halved.
    """
    time: np.ndarray
    pressure_head: np.ndarray
    water_content: np.ndarray
    saturation: np.ndarray
    darcy_flux: np.ndarray
    outward_flow_rate_per_depth: Mapping
    cumulative_inflow_per_depth: Mapping
    stored_water_per_depth: np.ndarray
    mass_balance_residual: np.ndarray
    mass_balance_step_residual: np.ndarray
    iterations: np.ndarray
    substeps: np.ndarray
    seepage_passes: np.ndarray
    seepage_active: Mapping
    seepage_nodes: Mapping
    max_flux_tag_head: Mapping
    infiltration_head: Mapping
    front_resolution: float
    front_conductivity_ratio: float
    warnings: tuple
    potential_inflow_rate_per_depth: Mapping
    runoff_rate_per_depth: Mapping
    unmet_evaporation_rate_per_depth: Mapping
    cumulative_runoff_per_depth: Mapping
    atmospheric_nodes: Mapping
    atmospheric_state: Mapping
    seepage_outflow_rate_per_depth: Mapping
    water_level_nodes: Mapping
    water_level_held: Mapping
    step_check: object = None

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates, inflows and stored water"
    UNITS = MappingProxyType({"time": "s", "pressure_head": "m", "water_content": "1", "saturation": "1",
                              "darcy_flux": "m/s", "outward_flow_rate_per_depth": "m^2/s",
                              "cumulative_inflow_per_depth": "m^2", "stored_water_per_depth": "m^2",
                              "mass_balance_residual": "1", "mass_balance_step_residual": "1",
                              "max_flux_tag_head": "m", "infiltration_head": "m", "front_resolution": "1",
                              "front_conductivity_ratio": "1", "potential_inflow_rate_per_depth": "m^2/s",
                              "runoff_rate_per_depth": "m^2/s", "unmet_evaporation_rate_per_depth": "m^2/s",
                              "cumulative_runoff_per_depth": "m^2", "seepage_outflow_rate_per_depth": "m^2/s"})


@dataclass(frozen=True)
class SteadyRichardsResult(ResultSurface):
    """A steady variably saturated flow, per metre of depth. Arrays are read-only.

    The fields of RichardsResult without the time axis (no inflows, balances, substeps or cumulative runoff), with
    balance_residual = (sum of the tag rates) / (sum of their absolute values) and iterations, the Newton
    iterations of all continuation steps and seepage passes; infiltration_head is a float per tag (NaN without an
    upward-facing infiltrating edge), and warnings follow the rules of RichardsResult.
    """
    pressure_head: np.ndarray
    water_content: np.ndarray
    saturation: np.ndarray
    darcy_flux: np.ndarray
    outward_flow_rate_per_depth: Mapping
    stored_water_per_depth: float
    balance_residual: float
    iterations: int
    seepage_passes: int
    seepage_active: Mapping
    seepage_nodes: Mapping
    max_flux_tag_head: Mapping
    infiltration_head: Mapping
    front_resolution: float
    front_conductivity_ratio: float
    warnings: tuple
    potential_inflow_rate_per_depth: Mapping
    runoff_rate_per_depth: Mapping
    unmet_evaporation_rate_per_depth: Mapping
    atmospheric_nodes: Mapping
    atmospheric_state: Mapping
    seepage_outflow_rate_per_depth: Mapping
    water_level_nodes: Mapping
    water_level_held: Mapping

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and stored water"
    UNITS = MappingProxyType({"pressure_head": "m", "water_content": "1", "saturation": "1", "darcy_flux": "m/s",
                              "outward_flow_rate_per_depth": "m^2/s", "stored_water_per_depth": "m^2",
                              "balance_residual": "1", "max_flux_tag_head": "m", "infiltration_head": "m",
                              "front_resolution": "1", "front_conductivity_ratio": "1",
                              "potential_inflow_rate_per_depth": "m^2/s", "runoff_rate_per_depth": "m^2/s",
                              "unmet_evaporation_rate_per_depth": "m^2/s", "seepage_outflow_rate_per_depth": "m^2/s"})


# -- inputs ------------------------------------------------------------------------------------------------------

def _required_positionals(fn):
    try:
        params = inspect.signature(fn).parameters.values()
    except (TypeError, ValueError):
        return None
    return sum(1 for p in params if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD) and p.default is p.empty)


def _sampler(value, name, kinds, transient):
    """(points, normals, t) -> (Q,): a constant, or a callback (points[, t]) for values, (points, normals[, t])
    for boundary data; without ``transient`` only the form without t."""
    pc.numpy_only(value, name, _MODULE)
    spatial = 1 if kinds == "value" else 2
    if callable(value):
        count = _required_positionals(value)
        forms = (spatial, spatial + 1) if transient else (spatial,)
        if count not in forms:
            want = " or ".join(str(n) for n in forms)
            raise ValueError(f"a {name} callback must take {want} positional parameters")
        if count == spatial + 1:
            return pc.sampler(value, name, (), kinds, True)
        inner = pc.sampler(value, name, (), kinds, False)
        return lambda points, normals, t: inner(points, normals, None)
    return pc.sampler(value, name, (), kinds, False)


#: 3-point Gauss-Legendre in time on [0, 1] (exact for polynomials of degree 5 or less): the flux step mean of a
#: callback without an exact integral (amendment 2, 14.2)
_GAUSS_TIME = ((0.5 - math.sqrt(0.15), 5.0 / 18.0), (0.5, 8.0 / 18.0), (0.5 + math.sqrt(0.15), 5.0 / 18.0))
#: the infiltration warning: a head above PONDING_FACTOR x head_tolerance (14.4, 14.9)
PONDING_FACTOR = 10.0
#: m, the most negative head an outward flux may drive its edges to (amendment 3, 15.3; an interim refusal until a
#: switching atmospheric boundary exists): below it the soil cannot supply the forced evaporation
EVAPORATION_HEAD_LIMIT = -150.0
#: m, the default critical_pressure_head of an AtmosphericBoundary (the registration's document value, 2.2; by the
#: Kelvin relation a relative humidity of about 0.989 at 20 degC)
CRITICAL_PRESSURE_HEAD = -150.0
#: m, the lowest critical_pressure_head accepted
CRITICAL_PRESSURE_HEAD_MINIMUM = -1e4
#: m, the largest ponding_pressure_head accepted: a head limit, not a stored depth (no surface storage)
PONDING_PRESSURE_HEAD_MAXIMUM = 0.1
#: a water-level node is held when its elevation is at most the level plus this fraction of the larger of the mesh's
#: height range and its largest |coordinate| (amendment 1, 16.5: rounding of rotated coordinates must not move a node
#: at the level between the held and the seepage sets)
WATER_LEVEL_TOLERANCE = 1e-12
#: the states of an atmospheric node (atmospheric_state)
FLUX_STATE, PONDED_STATE, LIMITED_STATE = 0, 1, -1
#: the balance residuals' scale is at least this fraction of the largest stored water of the run (review 4, post
#: hoc): a body at rest moves no water, and its round-off over a round-off scale read as -1
BALANCE_SCALE_FLOOR = 1e-6
#: a refusal of a body with no outlet says it is full when it holds at least this fraction of its water at saturation
CLOSED_FULL_FRACTION = 0.99


def _flux_mean(value, transient, name="inward_volumetric_flux"):
    """mean(points, normals, t) -> (Q,): the inward flux of a step, ``t`` its (t0, t1) or None when steady.

    Transient, the mean over the step (1/dt) int q dt (amendment 2, 14.2): exact through the flux object's
    ``integral(points, outward_normals, t0, t1)`` when it has one; else, for a callback (points, normals, t), by
    3-point Gauss-Legendre in time on the step. A constant or a callback (points, normals) does not depend on t and
    is taken as it is."""
    integral = getattr(value, "integral", None)
    if not transient and callable(integral) and not callable(value):
        raise ValueError(f"{name}: a steady solve takes a constant or a callback (points, outward_normals) without t; "
                         "an object with only integral(points, outward_normals, t0, t1) is a time-dependent flux")
    if transient and callable(integral):
        pc.numpy_only(value, name, _MODULE)

        def exact(points, normals, t):
            t0, t1 = t
            raw = integral(readonly_copy(points), readonly_copy(normals), float(t0), float(t1))
            pc.numpy_only(raw, name, _MODULE)
            a = np.asarray(raw)
            if a.dtype.kind not in "iuf" or a.shape != (len(points),) or not np.all(np.isfinite(a)):
                raise ValueError(f"an {name} integral must return a finite ({len(points)},) array")
            return a.astype(float) / (float(t1) - float(t0))
        return exact
    fn = _sampler(value, name, "boundary", transient)
    timed = transient and callable(value) and _required_positionals(value) == 3
    if not timed:
        return lambda points, normals, t: fn(points, normals, None)

    def gauss(points, normals, t):
        t0, t1 = t
        dt = t1 - t0
        out = 0.0
        for x, w in _GAUSS_TIME:
            out = out + w * fn(points, normals, t0 + x * dt)
        return out
    return gauss


@dataclass(frozen=True, kw_only=True)
class AtmosphericBoundary:
    """The data of one atmospheric_boundary tag: a potential flux that the soil takes or gives while it can, with a
    ponding and a critical pressure head (the registration of the atmospheric boundary, 2.1).

    potential_inward_volumetric_flux: m/s, positive into the body (rain), negative out of it (evaporation), in the
        forms of inward_volumetric_flux: a constant, a callback (points, outward_normals[, t]) or an object with
        integral(points, outward_normals, t0, t1) (transient only); each step takes its step mean (14.2).
    critical_pressure_head: m, -1e4 <= h_crit < 0; None is CRITICAL_PRESSURE_HEAD (-150 m). Where the potential
        takes water out, a node that would fall below it is held at it (limited) and the demand it cannot meet is
        reported as unmet evaporation.
    ponding_pressure_head: m, 0 <= h_pond <= 0.1; None is 0. A node that would rise above it is held at it (ponded)
        and the water that does not enter is reported as runoff. It is a head limit: water above the surface is not
        stored and runoff is not routed (no run-on).
    """
    potential_inward_volumetric_flux: object
    critical_pressure_head: object = None
    ponding_pressure_head: object = None

    def __post_init__(self):
        q = self.potential_inward_volumetric_flux
        refuse_text("potential_inward_volumetric_flux", q)
        pc.numpy_only(q, "potential_inward_volumetric_flux", _MODULE)
        if not callable(q) and not callable(getattr(q, "integral", None)):
            if isinstance(q, (bool, np.bool_)) or not isinstance(q, (int, float, np.integer, np.floating)) \
                    or not math.isfinite(float(q)):
                raise ValueError("potential_inward_volumetric_flux must be a finite number (m/s), a callback "
                                 "(points, outward_normals[, t]) or an object with integral(points, outward_normals, "
                                 "t0, t1)")
            object.__setattr__(self, "potential_inward_volumetric_flux", float(q))
        crit, pond = self.critical_pressure_head, self.ponding_pressure_head
        for name, value in (("critical_pressure_head", crit), ("ponding_pressure_head", pond)):
            refuse_text(name, value)
            pc.numpy_only(value, name, _MODULE)
        crit = CRITICAL_PRESSURE_HEAD if crit is None else finite_scalar(crit, "critical_pressure_head")
        pond = 0.0 if pond is None else finite_scalar(pond, "ponding_pressure_head")
        if not 0.0 <= pond <= PONDING_PRESSURE_HEAD_MAXIMUM:
            raise ValueError(f"ponding_pressure_head {pond!r} m must be in [0, {PONDING_PRESSURE_HEAD_MAXIMUM:g}] "
                             "m: it is a head limit of the surface, not a stored depth (water above the surface is not "
                             "stored)")
        if not CRITICAL_PRESSURE_HEAD_MINIMUM <= crit < 0.0:
            raise ValueError(f"critical_pressure_head {crit!r} m must be in [{CRITICAL_PRESSURE_HEAD_MINIMUM:g}, 0) m")
        if not crit < pond:
            raise ValueError(f"critical_pressure_head {crit!r} m must be below ponding_pressure_head {pond!r} m")
        object.__setattr__(self, "critical_pressure_head", float(crit))
        object.__setattr__(self, "ponding_pressure_head", float(pond))


def _atmospheric(value):
    """{tag: AtmosphericBoundary} of the atmospheric_boundary argument."""
    out = _mapping(value, "atmospheric_boundary")
    for tag, item in out.items():
        if not isinstance(item, AtmosphericBoundary):
            raise TypeError(f"atmospheric_boundary tag {tag!r}: give a galerkin.richards.AtmosphericBoundary, not "
                            f"{type(item).__name__}")
    return out


def _water_levels(value, transient):
    """{tag: level(t) -> float m} of the water_level_elevation argument: a constant, or (transient) a callback (t)."""
    out = {}
    for tag, item in _mapping(value, "water_level_elevation").items():
        pc.numpy_only(item, "water_level_elevation", _MODULE)
        if callable(item):
            if not transient:
                raise ValueError(f"water_level_elevation tag {tag!r}: a steady solve takes a constant level (m), not "
                                 "a callback of time")
            if _required_positionals(item) != 1:
                raise ValueError("a water_level_elevation callback must take 1 positional parameter (t)")

            def level(t, fn=item, tag=tag):
                raw = fn(float(t))
                pc.numpy_only(raw, "water_level_elevation", _MODULE)
                a = np.asarray(raw)
                if isinstance(raw, (bool, np.bool_)) or a.shape != () or a.dtype.kind not in "iuf" \
                        or not np.isfinite(a):
                    raise ValueError(f"water_level_elevation tag {tag!r}: the callback must return a finite scalar "
                                     f"(m), got {raw!r} at t = {float(t)!r} s")
                return float(a)
            out[tag] = level
            continue
        if isinstance(item, (bool, np.bool_)) or not isinstance(item, (int, float, np.integer, np.floating)) \
                or not math.isfinite(float(item)):
            raise ValueError(f"water_level_elevation tag {tag!r}: a level is a finite elevation (m) or, transient, a "
                             "callback (t)")
        out[tag] = (lambda t, v=float(item): v)
    return out


def _mapping(value, name):
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map tags of mesh.boundary_edges to values")
    for key in value:
        if not isinstance(key, str):
            raise ValueError(f"{name} keys must be tags of mesh.boundary_edges (str)")
    return dict(value)


def _tags(value, name):
    if isinstance(value, str):
        value = (value,)
    if isinstance(value, Mapping) or not isinstance(value, (list, tuple, set, frozenset)):
        raise ValueError(f"{name} must be a sequence of tags of mesh.boundary_edges")
    out = list(dict.fromkeys(value))
    for key in out:
        if not isinstance(key, str):
            raise ValueError(f"{name} entries must be tags of mesh.boundary_edges (str)")
    return out


def _gravity(value):
    refuse_text("gravity_direction", value)
    pc.numpy_only(value, "gravity_direction", _MODULE)
    g = np.asarray(value)
    if g.dtype.kind not in "iuf" or g.shape != (2,) or not np.all(np.isfinite(g)):
        raise ValueError("gravity_direction must be a finite (2,) vector")
    g = g.astype(float)
    norm = math.hypot(*g)
    if norm != 0 and abs(norm - 1.0) > 1e-12:
        raise ValueError("gravity_direction must have unit length (to 1e-12), or be (0, 0) for no gravity")
    return g


def _soils(mesh, soil):
    """(list of soils, (M,) index of each triangle's soil)."""
    if is_per_region(soil):
        regions, names = region_index(mesh)
        unknown = [k for k in soil if k not in names]
        missing = [n for n in names if n not in soil]
        if unknown or missing:
            raise ValueError(f"soil regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
        table = [soil[n] for n in names]
        for n, s in zip(names, table):
            if not isinstance(s, _SOILS):
                raise TypeError(f"soil in region {n!r} must be a VanGenuchtenMualem or ExponentialGardner")
        unique = list(dict.fromkeys(table))
        index = np.array([unique.index(s) for s in table])[regions]
        return unique, index
    if not isinstance(soil, _SOILS):
        raise TypeError("soil must be a VanGenuchtenMualem or ExponentialGardner, or {region name: one of them}")
    return [soil], np.zeros(len(mesh.triangles), dtype=int)


def _choice(value, name, allowed):
    if not isinstance(value, str) or value not in allowed:
        raise ValueError(f"{name} must be one of {allowed}")
    return value


def _count(value, name, lower):
    refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < lower:
        raise ValueError(f"{name} must be an integer >= {lower}")
    return int(value)


def _positive(value, name, default):
    if value is None:
        return default
    refuse_text(name, value)
    v = finite_scalar(value, name)
    if not v > 0:
        raise ValueError(f"{name} must be > 0")
    return v


def _not_offered(element_order, time_integration):
    if element_order is not None and (isinstance(element_order, (bool, np.bool_)) or element_order != 1):
        raise ValueError("element_order: galerkin.richards is P1 only (row-sum lumping of P2 triangles gives zero "
                         "vertex masses, and the monotonicity of the lumped scheme is a P1 property)")
    if time_integration is not None:
        raise ValueError("time_integration: galerkin.richards takes backward Euler only (steps are halved on "
                         "failure and seepage switches per step); do not pass time_integration")


# -- the discrete problem ----------------------------------------------------------------------------------------

class _Problem:
    """Geometry, soils and boundary data of one mesh; the residual and its matrices."""

    def __init__(self, mesh, soil, gravity, prescribed, flux, drainage, seepage, storage, mass, transient,
                 atmospheric=None, levels=None):
        atmospheric = {} if atmospheric is None else atmospheric
        levels = {} if levels is None else levels
        self.mesh = mesh
        self.nodes = np.asarray(mesh.nodes, dtype=float)
        self.tris = np.asarray(mesh.triangles, dtype=int)
        N, M = len(self.nodes), len(self.tris)
        self.N, self.M = N, M
        self.soils, self.soil_index = _soils(mesh, soil)
        self.groups = [np.nonzero(self.soil_index == k)[0] for k in range(len(self.soils))]
        self.kink = _near_saturation_map(self.soils, self.groups, self.tris, N)
        self.g = gravity
        scalar = pc.Scalar(mesh, 1)
        self.area, grad = scalar.area, scalar.grad                         # (M,), (M, 3, 2)
        self.grad = grad
        self.stiff = self.area[:, None, None] * np.einsum("tid,tjd->tij", grad, grad)
        self.gload = self.area[:, None] * np.einsum("tid,d->ti", grad, gravity)
        self.mass_kind = mass
        self.cons = (self.area[:, None, None] / 12.0) * (np.ones((3, 3)) + np.eye(3))
        self.ss = storage
        self.rows = np.repeat(self.tris, 3, axis=1).ravel()
        self.cols = np.tile(self.tris, (1, 3)).ravel()
        boundary = pc.Boundary(mesh, scalar.space)
        kinds = {}
        for kind, tags in (("prescribed_pressure_head", list(prescribed)), ("inward_volumetric_flux", list(flux)),
                           ("free_drainage", drainage), ("seepage_face", seepage),
                           ("atmospheric_boundary", list(atmospheric)), ("water_level_elevation", list(levels))):
            for tag in tags:
                if tag in kinds:
                    raise ValueError(f"tag {tag!r} is under both {kinds[tag]} and {kind}; a tag takes one kind")
                kinds[tag] = kind
                boundary.edges(tag, kind)
        # amendment 2, 14.5: two tags that hold one edge would add up there (a load given twice), and a flux on an edge of
        # a prescribed head would have no effect; a tag under two condition names is refused above
        edges_of = boundary.tags.__getitem__
        heads, fluxes, drains, seeps = tuple(prescribed), tuple(flux), tuple(drainage), tuple(seepage)
        refuse_shared_edges(edges_of, "inward_volumetric_flux", fluxes, [("free_drainage", drains),
                                                                         ("seepage_face", seeps)])
        refuse_dropped(edges_of, "inward_volumetric_flux", fluxes, "prescribed_pressure_head", heads)
        refuse_shared_edges(edges_of, "free_drainage", drains, [("seepage_face", seeps),
                                                                ("prescribed_pressure_head", heads)])
        refuse_shared_edges(edges_of, "seepage_face", seeps, [("prescribed_pressure_head", heads)])
        atms, lvls = tuple(atmospheric), tuple(levels)
        if atms:            # the registration's 2.5: an atmospheric tag shares no edge with any other condition
            refuse_shared_edges(edges_of, "atmospheric_boundary", atms, [
                ("prescribed_pressure_head", heads), ("inward_volumetric_flux", fluxes), ("free_drainage", drains),
                ("seepage_face", seeps), ("water_level_elevation", lvls)])
        if lvls:            # a water level follows the rules of 14.5 for a head
            refuse_shared_edges(edges_of, "water_level_elevation", lvls, [
                ("inward_volumetric_flux", fluxes), ("free_drainage", drains), ("seepage_face", seeps)])
        self.head_rows = pc.Rows()
        for tag, value in prescribed.items():
            fn = _sampler(value, "prescribed_pressure_head", "value", transient)
            for node in boundary.dofs(tag, "prescribed_pressure_head", 1):
                self.head_rows.put(node, fn, self.nodes[node], f"tag {tag!r}", tag)
        self.fixed_heads = np.array(sorted(self.head_rows.entries), dtype=int)
        self.fluxes = {}
        shapes = pc.edge_shapes(1)
        for tag, value in flux.items():
            fn = _flux_mean(value, transient)
            points, weights, normals, dofs = boundary.edge_rule(tag, "inward_volumetric_flux")
            nodes = np.unique(dofs[:, :2])
            self.fluxes[tag] = (fn, points, weights, normals, dofs[:, :2], shapes, nodes)
        self.drainage = {}
        tri_of_edge = {}
        for t, tri in enumerate(self.tris):
            for i, j in ((0, 1), (1, 2), (2, 0)):
                tri_of_edge[(min(tri[i], tri[j]), max(tri[i], tri[j]))] = t
        for tag in drainage:
            edges = boundary.edges(tag, "free_drainage")
            normals = np.array([boundary.normal(a, b) for a, b in edges.tolist()])
            gn = normals @ gravity
            if np.any(gn < _DRAINAGE_FACING_UP):
                raise ValueError(f"free_drainage tag {tag!r} has an edge facing against gravity (g_hat . n < 0): "
                                 "free drainage there would be an inflow")
            length = np.linalg.norm(self.nodes[edges[:, 1]] - self.nodes[edges[:, 0]], axis=1)
            owner = np.array([tri_of_edge[(min(a, b), max(a, b))] for a, b in edges.tolist()])
            tri = self.tris[owner]
            ia = np.argmax(tri == edges[:, :1], axis=1)
            ib = np.argmax(tri == edges[:, 1:], axis=1)
            self.drainage[tag] = (edges, gn * length, owner, ia, ib)
        # atmospheric tags (the registration's 2.1, 2.5): their potential is a flux load of its own (no ponding
        # warning, no interim evaporation refusal); their nodes, minus the prescribed-head nodes, switch state
        self.atmospheric = {}
        atm_tags_of, limits = {}, {}
        for tag, item in atmospheric.items():
            fn = _flux_mean(item.potential_inward_volumetric_flux, transient, "potential_inward_volumetric_flux")
            points, weights, normals, dofs = boundary.edge_rule(tag, "atmospheric_boundary")
            nodes = np.unique(dofs[:, :2])
            self.atmospheric[tag] = (fn, points, weights, normals, dofs[:, :2], shapes, nodes)
            pair = (item.critical_pressure_head, item.ponding_pressure_head)
            for n in nodes.tolist():
                if n in self.head_rows.entries:
                    continue
                if n in limits and limits[n][0] != pair:
                    raise ValueError(f"atmospheric_boundary tags {limits[n][1]!r} and {tag!r} meet at node {n} with "
                                     f"different limits (critical_pressure_head, ponding_pressure_head) {limits[n][0]} "
                                     f"and {pair}; the limits must be equal at a shared node")
                limits.setdefault(n, (pair, tag))
                atm_tags_of.setdefault(n, []).append(tag)
        self.atm = np.array(sorted(atm_tags_of), dtype=int)
        self.atm_tags_of = atm_tags_of
        self.hcrit = np.array([limits[n][0][0] for n in self.atm.tolist()], dtype=float)
        self.hpond = np.array([limits[n][0][1] for n in self.atm.tolist()], dtype=float)
        self.atmospheric_nodes = {tag: np.array([n for n in v[6].tolist() if n in atm_tags_of], dtype=int)
                                  for tag, v in self.atmospheric.items()}
        self.seepage_tags = list(seepage)
        self.seepage_nodes = {}
        seep_tags_of = {}
        for tag in seepage:
            nodes = [n for n in sorted(set(boundary.edges(tag, "seepage_face").ravel().tolist()))
                     if n not in self.head_rows.entries and n not in atm_tags_of]
            self.seepage_nodes[tag] = np.array(nodes, dtype=int)
            for n in nodes:
                seep_tags_of.setdefault(n, []).append(tag)
        # water levels (2.9): every node of the tag is held below the level; the others, but for prescribed-head and
        # atmospheric nodes, follow the seepage rule under the tag
        self.levels = {}
        self.level_nodes = {}
        if levels and not np.any(gravity):
            raise ValueError("water_level_elevation needs gravity: with gravity_direction (0, 0) a level has no "
                             "elevation")
        self.z = -(self.nodes @ gravity)
        self.level_tolerance = WATER_LEVEL_TOLERANCE * max(float(np.ptp(self.z)), float(np.max(np.abs(self.nodes))))
        for tag, fn in levels.items():
            all_nodes = np.unique(boundary.edges(tag, "water_level_elevation"))
            self.levels[tag] = fn
            self.level_nodes[tag] = all_nodes
            nodes = [n for n in all_nodes.tolist() if n not in self.head_rows.entries and n not in atm_tags_of]
            self.seepage_nodes[tag] = np.array(nodes, dtype=int)
            for n in nodes:
                seep_tags_of.setdefault(n, []).append(tag)
        for tag in list(seepage) + list(levels):
            nodes = (boundary.edges(tag, "seepage_face") if tag in seepage else
                     boundary.edges(tag, "water_level_elevation")).ravel().tolist()
            shared = sorted(n for n in set(nodes) if n in atm_tags_of and limits[n][0][1] != 0.0)
            if shared:
                kind = "seepage_face" if tag in seepage else "water_level_elevation"
                raise ValueError(f"atmospheric_boundary tag {limits[shared[0]][1]!r} meets {kind} tag {tag!r} at node "
                                 f"{shared[0]} with ponding_pressure_head {limits[shared[0]][0][1]!r} m: at a node "
                                 "shared with a seepage face the atmospheric rule governs and both limits must be 0 there")
        self.seep = np.array(sorted(seep_tags_of), dtype=int)
        self.seep_tags_of = seep_tags_of
        self.tags = list(kinds)
        self.flat = self.tris.ravel()
        # one sparsity pattern (columns sorted, CSC) for the element and drainage entries
        rows, cols = [self.rows], [self.cols]
        for edges, *_ in self.drainage.values():
            a, b = edges[:, 0], edges[:, 1]
            rows += [a, a, b, b]
            cols += [a, b, a, b]
        keys = np.concatenate(cols) * N + np.concatenate(rows)
        unique, self.pattern = np.unique(keys, return_inverse=True)
        self.pattern_col, self.pattern_row = unique // N, unique % N
        self.indptr = np.concatenate([[0], np.cumsum(np.bincount(self.pattern_col, minlength=N))])
        self.diagonal = np.searchsorted(unique, np.arange(N) * N + np.arange(N))
        self.order, self.factored, self.last = None, 0, None

    def solve(self, A, rhs):
        """The solution of a system of ``matrix``. Near convergence the matrices of successive iterations hardly differ, so on a mesh
        of ``ORDERED_FROM`` nodes and more the last factor with steps of refinement is tried first: accepted at a backward error of
        ``REFINED``, given up when a step does not reduce the error to a quarter."""
        if self.N < ORDERED_FROM:
            return splu(A).solve(rhs)
        if self.last is not None:
            size = abs(A)
            x, before = np.zeros(self.N), np.inf
            for _ in range(REFINEMENTS):
                # an iterate that runs away, whose step is then halved, may bring a system with an overflow: no refinement for it
                with np.errstate(over="ignore", invalid="ignore"):
                    gap = rhs - A @ x
                    error = float(np.max(np.abs(gap)/np.maximum(size @ np.abs(x) + np.abs(rhs), np.finfo(float).tiny)))
                if error <= REFINED:
                    return x
                if not np.isfinite(error) or not error <= 0.25*before and np.isfinite(before) and before < 1.0:
                    break
                before = error
                x = x + self.last.solve(gap)
        self.last = self.factor(A)
        return self.last.solve(rhs)

    def factor(self, A):
        """SuperLU's factor of a matrix of ``matrix``. Every one has the same symmetric pattern, so a mesh of ``ORDERED_FROM``
        nodes and more is factored in a symmetric order, from the ``DISSECTED_FROM``-th matrix on in a nested-dissection order
        made once. The Newton matrix is not symmetric: a factor whose pivots or check solve are off gives way to SciPy's default."""
        if self.N < ORDERED_FROM:
            return splu(A)
        self.factored += 1
        if self.factored == DISSECTED_FROM:
            points = np.asarray(self.mesh.nodes, dtype=float)
            self.order = nested_dissection(A, np.column_stack([points, np.zeros(self.N)]))
        if self.order is not None:
            lu = dissected_factor(splu, A, None, order=self.order, accepted=clearly_regular)
            return splu(A) if lu is None else lu
        try:
            lu = splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options={"SymmetricMode": True})
        except RuntimeError:
            return splu(A)
        return lu if clearly_regular(A, lu) and backward_error(A, lu) <= 1e-10 else splu(A)

    def scatter(self, local):
        return np.bincount(self.flat, weights=np.asarray(local).ravel(), minlength=self.N)

    def matrix(self, values, fixed):
        """The CSC matrix of the pattern's summed values, with the rows and columns of ``fixed`` made identity."""
        data = np.bincount(self.pattern, weights=values, minlength=len(self.pattern_row))
        if np.any(fixed):
            data[fixed[self.pattern_row] | fixed[self.pattern_col]] = 0.0
            data[self.diagonal[fixed]] = 1.0
        return sp.csc_matrix((data, self.pattern_row, self.indptr), shape=(self.N, self.N))

    # soils at the element nodes
    def local(self, h, need_derivatives=True):
        """(W, C, K, dK), each (M, 3): the element's own soil at its three nodes. Without ``need_derivatives`` C and dK
        are not to be read: they are zero, or the derivatives where a law gives them with W and K."""
        H = h[self.tris]
        W = np.empty_like(H)
        C = np.zeros_like(H)
        K = np.empty_like(H)
        dK = np.zeros_like(H)
        for soil, idx in zip(self.soils, self.groups):
            x = H[idx]
            if type(soil) is VanGenuchtenMualem and soil.air_entry_head is None:
                with np.errstate(**_QUIET):
                    W[idx], C[idx], K[idx], dK[idx] = _vg_all(soil, x)
                continue
            W[idx] = _theta(soil, x)
            K[idx], slope = _k_and_derivative(soil, x, need_derivatives)
            if need_derivatives:
                C[idx], dK[idx] = _capacity(soil, x), slope
        if self.ss is not None:
            sat = H > 0
            W += self.ss[:, None] * np.maximum(H, 0.0)
            if need_derivatives:
                C += np.where(sat, self.ss[:, None], 0.0)
        return W, C, K, dK

    def saturated_everywhere(self, h):
        """Whether every element's nodes are at or above its soil's saturation head (0, or air_entry_head)."""
        H = h[self.tris]
        for soil, idx in zip(self.soils, self.groups):
            head = getattr(soil, "air_entry_head", None)
            if np.any(H[idx] < (0.0 if head is None else head)):
                return False
        return True

    def stored(self, h=None, W=None):
        W = self.local(h, need_derivatives=False)[0] if W is None else W
        return float(np.sum(self.area[:, None] / 3.0 * W))

    def storage_terms(self, W, W_old, dt):
        """(N,) storage rate and (M, 3) local storage differences."""
        diff = W - W_old
        if self.mass_kind == "lumped":
            local = self.area[:, None] / 3.0 * diff
        else:
            local = np.einsum("tij,tj->ti", self.cons, diff)
        return self.scatter(local) / dt

    def flux_load(self, t):
        """(N,) load, {tag: inflow rate} and the (N,) atmospheric potential load b (None without an atmospheric tag)
        of the step ``t`` = (t0, t1) (the step means of 14.2), or None (steady). Each inward-flux tag's (E,) edge
        inflows are kept in ``edge_inflow`` for the infiltration warning; ``given`` holds the atmospheric tags'
        potentials too."""
        load = np.zeros(self.N)
        given = {}
        self.edge_inflow = {}
        for tag, (fn, points, weights, normals, dofs, shapes, _) in self.fluxes.items():
            E, G = weights.shape
            q = fn(points.reshape(-1, 2), np.repeat(normals, G, axis=0), t).reshape(E, G)
            np.add.at(load, dofs, np.einsum("eg,eg,gi->ei", q, weights, shapes))
            given[tag] = float(np.sum(q * weights))
            self.edge_inflow[tag] = np.sum(q * weights, axis=1)
        if not self.atmospheric:
            return load, given, None
        b = np.zeros(self.N)
        for tag, (fn, points, weights, normals, dofs, shapes, _) in self.atmospheric.items():
            E, G = weights.shape
            q = fn(points.reshape(-1, 2), np.repeat(normals, G, axis=0), t).reshape(E, G)
            local = np.einsum("eg,eg,gi->ei", q, weights, shapes)
            np.add.at(load, dofs, local)
            np.add.at(b, dofs, local)
            given[tag] = float(np.sum(q * weights))
        return load, given, b

    # -- node states of the seepage, water-level and atmospheric nodes (the registration's 2.3, 2.9) -------------
    def level_held(self, t):
        """({node: z_w - z}, {node: [level tags]}) of the water-level nodes held at time ``t`` (None when steady): a
        node is held when its elevation z = -g_hat . x is at most z_w + level_tolerance (amendment 1, 16.5). A level
        outside the body's height range is refused, naming the range."""
        held, tags_of = {}, {}
        if not self.levels:
            return held, tags_of
        low, high = float(np.min(self.z)) + 0.0, float(np.max(self.z)) + 0.0          # + 0.0: no -0 in messages
        for tag, fn in self.levels.items():
            zw = fn(t)
            if not low - self.level_tolerance <= zw <= high + self.level_tolerance:
                when = "" if t is None else f" at t = {float(t)!r} s"
                raise ValueError(f"water_level_elevation tag {tag!r}: the level {zw!r} m{when} is outside the body's "
                                 f"height range [{low:.6g}, {high:.6g}] m (the node elevations -g_hat . x, measured "
                                 "from the coordinate origin); a level is an elevation within the body")
            for n in self.level_nodes[tag].tolist():
                if self.z[n] <= zw + self.level_tolerance:
                    value = zw - self.z[n]
                    if n in held and held[n] != value:
                        raise ValueError(f"water_level_elevation tags {tags_of[n][0]!r} and {tag!r} hold node {n} at "
                                         f"different heads ({held[n]!r} and {value!r} m)")
                    held[n] = value
                    tags_of.setdefault(n, []).append(tag)
        return held, tags_of

    def initial_atmospheric_state(self, h):
        """(n,) int8 over ``atm``: ponded where h >= h_pond, else limited where h <= h_crit, else flux (2.3 (1))."""
        a = h[self.atm]
        return np.where(a >= self.hpond, PONDED_STATE,
                        np.where(a <= self.hcrit, LIMITED_STATE, FLUX_STATE)).astype(np.int8)

    def node_state(self, h, t, previous=None):
        """The node states of a step ending at ``t`` (or of the steady solve): the water-level held set at ``t`` and,
        from ``previous`` (None: the initial rule from h), the seepage activity and atmospheric states. A node that
        leaves the held set starts active if h >= 0 (seepage) or by the initial rule (atmospheric); a held node is
        inactive and flux, and is not switched."""
        held, held_tags = self.level_held(t)
        seep_free = np.array([int(n) not in held for n in self.seep], dtype=bool)
        atm_free = np.array([int(n) not in held for n in self.atm], dtype=bool)
        if previous is None:
            active = (h[self.seep] >= 0) & seep_free
            state = np.where(atm_free, self.initial_atmospheric_state(h), FLUX_STATE).astype(np.int8)
            dry = np.zeros(len(self.atm), dtype=bool)
        else:
            active, state = previous["active"].copy(), previous["state"].copy()
            dry = previous["dry"].copy()
            if self.levels:
                freed = seep_free & ~previous["seep_free"]
                active[freed] = h[self.seep[freed]] >= 0
                active &= seep_free
                freed = atm_free & ~previous["atm_free"]
                state[freed] = self.initial_atmospheric_state(h)[freed]
                state[~atm_free] = FLUX_STATE
                dry &= atm_free & ~freed
        shared = [n for n in held if n in self.head_rows.entries]
        if shared:            # a held level node on a prescribed head: the two must give the same head (relative 1e-12)
            given = self.head_rows.values(t)
            for n in shared:
                a, b = given[n], held[n]
                if not abs(a - b) <= 1e-12 * max(abs(a), abs(b)):
                    raise ValueError(f"node {n} is given two different heads: {a!r} m by prescribed_pressure_head and "
                                     f"{b!r} m by water_level_elevation")
        heads = {n: v for n, v in held.items() if n not in self.head_rows.entries}
        return {"held": heads, "held_tags": held_tags, "seep_free": seep_free, "atm_free": atm_free,
                "active": active, "state": state, "dry": dry, "atm_b": None}

    def infiltration_heads(self, h):
        """{tag: largest head} at the nodes of the inward-flux edges that face upwards (n . (-g_hat) > 0) and take
        an infiltration (> 0) in the last flux load; a tag without such an edge is left out (14.9)."""
        out = {}
        for tag, (_fn, _points, _weights, normals, dofs, _shapes, _nodes) in self.fluxes.items():
            up = -(normals[:, 0] * self.g[0] + normals[:, 1] * self.g[1]) > 0
            wet = up & (self.edge_inflow[tag] > 0)
            if np.any(wet):
                out[tag] = float(np.max(h[np.unique(dofs[wet])]))
        return out

    def refuse_evaporation(self, h, t1):
        """Amendment 3 (15.3): a flux tag whose outward edges (inflow < 0 in the last flux load) reach a head below
        EVAPORATION_HEAD_LIMIT raises RichardsConvergenceError: the soil cannot supply the forced outflow."""
        for tag, (_fn, _points, _weights, _normals, dofs, _shapes, _nodes) in self.fluxes.items():
            out = self.edge_inflow[tag] < 0
            if not np.any(out):
                continue
            lowest = float(np.min(h[np.unique(dofs[out])]))
            if lowest < EVAPORATION_HEAD_LIMIT:
                error = RichardsConvergenceError(
                    f"solve_richards: at t = {float(t1)!r} s the outward flux of inward_volumetric_flux tag {tag!r} "
                    f"drives the pressure head on its edges to {lowest:.4g} m, below {EVAPORATION_HEAD_LIMIT:g} m: the "
                    "soil cannot supply that evaporation, and a forced flux has no limit; lower the outward flux, or "
                    "give the surface as an atmospheric_boundary, which holds a node at critical_pressure_head "
                    "where the soil cannot supply the potential")
                error.evaporation_tag = tag
                raise error

    def drainage_terms(self, K, dK, h):
        """(N,) outward drainage, {tag: rate}, and the (rows, cols, values) of its Jacobian."""
        out = np.zeros(self.N)
        rates = {}
        vals = []
        for tag, (edges, gl, owner, ia, ib) in self.drainage.items():
            ka, kb = K[owner, ia], K[owner, ib]
            da, db = dK[owner, ia], dK[owner, ib]
            ra = gl * (2 * ka + kb) / 6.0
            rb = gl * (ka + 2 * kb) / 6.0
            out += np.bincount(edges[:, 0], weights=ra, minlength=self.N)
            out += np.bincount(edges[:, 1], weights=rb, minlength=self.N)
            rates[tag] = float(np.sum(ra + rb))
            vals += [gl * 2 * da / 6.0, gl * db / 6.0, gl * da / 6.0, gl * 2 * db / 6.0]
        return out, rates, (np.concatenate(vals) if vals else None)

    def absolute(self, h, W, Ke, dt):
        """(N,) the absolute size of each row's terms: dt x (sum_e |K_e k_ij^e| |h_j| + |g_i|) + m_i |W_i| (the
        stopping floor of amendment 2, 14.1); without dt and the storage for a steady solve."""
        conduction = self.scatter(np.abs(Ke)[:, None] * np.einsum("tij,tj->ti", np.abs(self.stiff),
                                                                    np.abs(h[self.tris])))
        gravity = np.abs(self.scatter(Ke[:, None] * self.gload))
        if dt is None:
            return conduction + gravity
        return dt * (conduction + gravity) + self.scatter(self.area[:, None] / 3.0 * np.abs(W))

    def residual(self, h, W_old, dt, load, newton=False, fixed=None):
        """(R, storage rate, drainage rates, W, matrix, absolute): the full residual (N,) and, with ``fixed`` (an (N,)
        bool mask), the Picard or Newton matrix with those rows and columns made identity and the rows' absolute
        size (``absolute``)."""
        W, C, K, dK = self.local(h, need_derivatives=fixed is not None)
        Ke = K.mean(axis=1)
        e = np.einsum("tij,tj->ti", self.stiff, h[self.tris]) - self.gload
        R = self.scatter(Ke[:, None] * e)
        drain, drain_rates, drain_jac = self.drainage_terms(K, dK, h) if self.drainage else (0.0, {}, None)
        R = R + drain - load
        if dt is not None:
            store = self.storage_terms(W, W_old, dt)
            R = R + store
        else:
            store = None
        if fixed is None:
            return R, store, drain_rates, W, None, None
        local = Ke[:, None, None] * self.stiff
        if newton:
            local = local + e[:, :, None] * (dK[:, None, :] / 3.0)
        if dt is not None:
            if self.mass_kind == "lumped":
                diag = (self.area[:, None] / 3.0) * C / dt
                local = local + diag[:, :, None] * np.eye(3)[None]
            else:
                local = local + self.cons * (C[:, None, :] / dt)
        v = local.ravel() if drain_jac is None else np.concatenate([local.ravel(), drain_jac])
        return R, store, drain_rates, W, self.matrix(v, fixed), self.absolute(h, W, Ke, dt)

    def rates(self, R, st, given, drain_rates):
        """({tag: outward flow rate per depth}, {atmospheric tag: [potential, runoff, unmet evaporation]},
        {water-level tag: outward rate through its active seepage nodes}). A held row's reaction is shared equally
        among the prescribed-head and water-level tags that hold it; an atmospheric tag's outward rate is minus its
        actual inflow, potential - runoff + unmet (2.4)."""
        out = {tag: 0.0 for tag in self.tags}
        held_tags = st["held_tags"]
        if held_tags:
            shares = {}
            rows = {row: list(tags) for row, tags in self.head_rows.tags.items()}
            for n, tags in held_tags.items():
                rows.setdefault(n, []).extend(tags)
            for row, tags in rows.items():
                for tag in tags:
                    shares[tag] = shares.get(tag, 0.0) + R[row] / len(tags)
        else:
            shares = pc.share(R, self.head_rows)
        for tag, value in shares.items():
            out[tag] = -value
        seep_part = {tag: 0.0 for tag in self.levels}
        for n in self.seep[st["active"]]:
            tags = self.seep_tags_of[int(n)]
            for tag in tags:
                out[tag] -= R[n] / len(tags)
                if tag in seep_part:
                    seep_part[tag] -= R[n] / len(tags)
        for tag, value in given.items():
            out[tag] = -value
        for tag, value in drain_rates.items():
            out[tag] = value
        parts = {}
        if self.atmospheric:
            parts = {tag: [given[tag], 0.0, 0.0] for tag in self.atmospheric}
            state, free, dry, atm_b = st["state"], st["atm_free"], st["dry"], st["atm_b"]
            for k, n in enumerate(self.atm.tolist()):
                if state[k] == FLUX_STATE or not free[k]:
                    continue
                tags = self.atm_tags_of[n]
                for tag in tags:
                    if state[k] == PONDED_STATE:
                        parts[tag][1] -= R[n] / len(tags)
                    elif dry[k]:
                        parts[tag][2] -= atm_b[k] / len(tags)
                    else:
                        parts[tag][2] += R[n] / len(tags)
            for tag, (potential, runoff, unmet) in parts.items():
                out[tag] = -(potential - runoff + unmet)
        return out, parts, seep_part


def _near_saturation_map(soils, groups, elements, N):
    """The near-saturation map of Newton's step (NEAR_SATURATION_SCALE): (power, scale), at each node the smallest
    n - 1 < 1 of its soils' van Genuchten-Mualem laws without air entry and that soil's h0 (power 1 elsewhere); None
    where no node has one. ``elements`` (M, k) is the node table of the elements, triangles or tetrahedra."""
    power, scale = np.ones(N), np.zeros(N)
    for s, idx in zip(soils, groups):
        if isinstance(s, VanGenuchtenMualem) and s.air_entry_head is None and s.van_genuchten_exponent < 2:
            nodes = np.unique(elements[idx])
            lower = nodes[s.van_genuchten_exponent - 1.0 < power[nodes]]
            power[lower] = s.van_genuchten_exponent - 1.0
            scale[lower] = NEAR_SATURATION_SCALE / s.van_genuchten_alpha
    return (power, scale) if np.any(power < 1) else None


def _mapped(x, power):
    return (power < 1) & (x < 0)


def _step_variable(h, power, scale):
    """(u, dh/du) of the near-saturation map at h (NEAR_SATURATION_SCALE): h = -h0 (|u| / h0)^(1/p) for -h0 < u < 0,
    and on below with the slope 1/p it has at u = -h0, so that the map is smooth there (a linear map does not change
    Newton's step)."""
    u, dh_du = h.copy(), np.ones_like(h)
    inner = _mapped(h, power) & (h > -scale)
    outer = _mapped(h, power) & (h <= -scale)
    if np.any(inner):
        p, h0 = power[inner], scale[inner]
        ratio = -h[inner] / h0
        u[inner] = -h0 * ratio ** p
        dh_du[inner] = ratio ** (1.0 - p) / p
    if np.any(outer):
        p, h0 = power[outer], scale[outer]
        u[outer] = -h0 + p * (h[outer] + h0)
        dh_du[outer] = 1.0 / p
    return u, dh_du


def _head_of(u, power, scale):
    h = u.copy()
    inner = _mapped(u, power) & (u > -scale)
    outer = _mapped(u, power) & (u <= -scale)
    if np.any(inner):
        p, h0 = power[inner], scale[inner]
        h[inner] = -h0 * (-u[inner] / h0) ** (1.0 / p)
    if np.any(outer):
        p, h0 = power[outer], scale[outer]
        h[outer] = -h0 + (u[outer] + h0) / p
    return h


class _Failure(Exception):
    def __init__(self, message, h=None, st=None, b=None, update=None):
        super().__init__(message)
        self.h, self.st, self.b, self.update = h, st, b, update


def _with(st, **changes):
    out = dict(st)
    out.update(changes)
    return out


class _Stepper:
    """Nonlinear solves of one step (or of the steady problem), with the switching rule of the seepage, water-level
    and atmospheric nodes (the registration's 1.2 and 2.3)."""

    def __init__(self, problem, newton, head_tol, res_tol, iteration_limit, passes):
        self.p = problem
        self.newton = newton
        self.head_tol, self.res_tol = head_tol, res_tol
        self.iteration_limit, self.passes = iteration_limit, passes

    def scale(self, R, store, dt, st, given, drain_rates):
        """S of 12.2: |dW| + dt x sum of |tag rate| (steady: the sum of |tag rate|); an atmospheric tag adds its
        |runoff| + |unmet evaporation| (2.3, 2.7)."""
        rates, parts, _ = self.p.rates(R, st, given, drain_rates)
        exchanged = sum(abs(v) for v in rates.values())
        for _potential, runoff, unmet in parts.values():
            exchanged += abs(runoff) + abs(unmet)
        if dt is None:
            return exchanged
        return abs(math.fsum(store)) * dt + dt * exchanged

    def bound(self, R, store, dt, st, given, drain_rates, absolute, free):
        """The residual clause's bound of amendment 2 (14.1): max(residual_tolerance x S, FACTOR x eps x A), A the
        absolute size of the free rows' terms. The floor is the rows' own rounding, not multiplied by the
        tolerance."""
        S = self.scale(R, store, dt, st, given, drain_rates)
        return max(self.res_tol * S, _FLOOR_FACTOR * _EPS * float(np.sum(absolute[free])))

    def iterate(self, h, W_old, dt, t, st, heads, mapped=False):
        """Converged (h, R, store, st, iterations, given, drainage rates, bound, b) at fixed boundary data; ``t`` is
        the step's (t0, t1), or None when steady. After every iterate an inactive seepage node above
        10 x head_tolerance becomes active (h = 0), and a flux atmospheric node above h_pond + 10 x head_tolerance
        becomes ponded (h = h_pond), or, where its potential takes water out (b_i < 0), below
        h_crit - 10 x head_tolerance limited (h = h_crit), and a dry limited node above h_crit + 10 x head_tolerance
        is held at h_crit again; an iterate that switches a node is not tested. A dry node is free and its
        potential load is taken off its row."""
        p = self.p
        load, given, b = p.flux_load(t)
        if len(p.atm):
            st = _with(st, atm_b=b[p.atm].copy())
        fixed = np.zeros(p.N, dtype=bool)
        fixed[p.fixed_heads] = True
        h = h.copy()
        for row, value in heads.items():
            h[row] = value
        for row, value in st["held"].items():
            fixed[row] = True
            h[row] = value
        active, state, dry = st["active"], st["state"], st["dry"]
        seep_free, atm_free = st["seep_free"], st["atm_free"]
        tol = 10 * self.head_tol

        def assemble(h, active, state, dry):
            mask = fixed.copy()
            mask[p.seep[active]] = True
            row_load = load
            if len(p.atm):
                mask[p.atm[(state != FLUX_STATE) & ~dry]] = True
                if np.any(dry):
                    row_load = load.copy()
                    row_load[p.atm[dry]] -= b[p.atm[dry]]
            return mask, p.residual(h, W_old, dt, row_load, newton=self.newton, fixed=mask)

        h[p.seep[active]] = 0.0
        if len(p.atm):
            ponded, limited = state == PONDED_STATE, (state == LIMITED_STATE) & ~dry
            h[p.atm[ponded]] = p.hpond[ponded]
            h[p.atm[limited]] = p.hcrit[limited]
        mask, (R, store, drain_rates, W, A, absolute) = assemble(h, active, state, dry)
        update = residual = bound = float("nan")
        # the near-saturation map (NEAR_SATURATION_SCALE) where asked: first in a steady solve, and in a step only
        # where it failed without it at the last halving
        mapping = self.newton and p.kink is not None and mapped
        for it in range(1, self.iteration_limit + 1):
            free = ~mask
            rhs = np.where(free, -R, 0.0)
            u = None
            if mapping:
                u, dh_du = _step_variable(h, *p.kink)
                dh_du[mask] = 1.0
                if np.any(dh_du != 1.0):
                    A = (A @ sp.diags(dh_du)).tocsc()
            try:
                delta = p.solve(A, rhs)
            except RuntimeError as exc:
                raise _Failure(f"singular system ({exc})", h, _with(st, active=active, state=state, dry=dry),
                               b) from exc
            if not np.all(np.isfinite(delta)):
                raise _Failure("non-finite update", h, _with(st, active=active, state=state, dry=dry), b)

            def trial(lam):
                if u is None:
                    return h + lam * delta
                return np.where(mask, h, _head_of(u + lam * delta, *p.kink))

            lam = 1.0
            if self.newton:
                with np.errstate(over="ignore"):            # an iterate far off can overflow it (no value changes)
                    r0 = float(np.linalg.norm(R[free]))
                for _ in range(30):
                    R2 = p.residual(trial(lam), W_old, dt, load)[0]
                    if len(p.atm) and np.any(dry):
                        R2[p.atm[dry]] += b[p.atm[dry]]
                    with np.errstate(over="ignore"):        # a trial far off can overflow the norm: no decrease
                        r2 = np.linalg.norm(R2[free])
                    if r0 == 0 or r2 < (1 - 1e-4 * lam) * r0:
                        break
                    lam *= 0.5
            moved = trial(lam)
            if u is None:
                step = lam * delta
            else:
                bent = (_mapped(u, p.kink[0]) | _mapped(u + lam * delta, p.kink[0])) & ~mask
                step = np.where(bent, moved - h, lam * delta)
            h = moved
            switched = False
            if len(p.seep):
                rising = (~active) & seep_free & (h[p.seep] > tol)
                if np.any(rising):
                    active = active | rising
                    h[p.seep[rising]] = 0.0
                    switched = True
            if len(p.atm):
                open_ = (state == FLUX_STATE) & atm_free
                up = open_ & (h[p.atm] > p.hpond + tol)
                down = open_ & (b[p.atm] < 0) & (h[p.atm] < p.hcrit - tol) & ~up
                if np.any(up) or np.any(down):
                    state = state.copy()
                    state[up], state[down] = PONDED_STATE, LIMITED_STATE
                    h[p.atm[up]] = p.hpond[up]
                    h[p.atm[down]] = p.hcrit[down]
                    switched = True
                wet = dry & (h[p.atm] > p.hcrit + tol)
                if np.any(wet):
                    dry = dry & ~wet
                    h[p.atm[wet]] = p.hcrit[wet]
                    switched = True
            mask, (R, store, drain_rates, W, A, absolute) = assemble(h, active, state, dry)
            if switched:
                continue
            now = _with(st, active=active, state=state, dry=dry)
            bound = self.bound(R, store, dt, now, given, drain_rates, absolute, ~mask)
            factor = 1.0 if dt is None else dt
            residual = factor * float(np.sum(np.abs(R[~mask])))
            update = float(np.max(np.abs(step)))
            if update <= self.head_tol and residual <= bound:
                return h, R, store, now, it, given, drain_rates, bound, b
        raise _Failure(f"no convergence in {self.iteration_limit} iterations (last head update {update:.3g} m, "
                       f"residual {residual:.3g} against its bound {bound:.3g})", h,
                       _with(st, active=active, state=state, dry=dry), b, update)

    def solve(self, h, W_old, dt, t, st, heads, mapped=False):
        """The passes; (h, R, store, st, iterations, passes, given, drain_rates). At the start, a limited node whose
        potential no longer takes water out (b_i >= 0) becomes flux (2.3 (2)). After each converged pass, an active
        seepage node with outflow below -10 rb, a ponded node with R_i > 10 rb (negative runoff) and a limited node
        with R_i < -10 rb (negative unmet evaporation) are released together, and a limited node held at h_crit with
        R_i > -b_i + 10 rb (it would take water into the soil) becomes dry, rb the residual clause's bound as a
        rate, and the step is solved again; a pass that changes none ends it."""
        p = self.p
        if len(p.atm):
            b = p.flux_load(t)[2]
            release = (st["state"] == LIMITED_STATE) & (b[p.atm] >= 0)
            if np.any(release):
                st = _with(st, state=np.where(release, FLUX_STATE, st["state"]).astype(np.int8),
                           dry=st["dry"] & ~release)
        total = 0
        for passes in range(1, self.passes + 1):
            h, R, store, st, its, given, drain_rates, bound, b = self.iterate(h, W_old, dt, t, st, heads, mapped)
            total += its
            if not len(p.seep) and not len(p.atm):
                return h, R, store, st, total, passes, given, drain_rates
            # 10 x the residual clause's bound, as a rate (12.2 with the floor of 14.1)
            rate_bound = bound / (1.0 if dt is None else dt)
            released = False
            if len(p.seep):
                outflow = -R[p.seep]
                leaving = st["active"] & (outflow < -10 * rate_bound)
                if np.any(leaving):
                    st = _with(st, active=st["active"] & ~leaving)
                    released = True
            if len(p.atm):
                Ra, s, dry = R[p.atm], st["state"], st["dry"]
                held = (s == LIMITED_STATE) & ~dry
                leaving = (((s == PONDED_STATE) & (Ra > 10 * rate_bound))
                           | (held & (Ra < -10 * rate_bound)))
                drying = held & ~leaving & (Ra > -b[p.atm] + 10 * rate_bound)
                if np.any(leaving) or np.any(drying):
                    st = _with(st, state=np.where(leaving, FLUX_STATE, s).astype(np.int8),
                               dry=(dry & ~leaving) | drying)
                    released = True
            if not released:
                return h, R, store, st, total, passes, given, drain_rates
        raise _Failure(f"the seepage and atmospheric nodes did not settle in {self.passes} passes", h, st, None)


# -- transient ---------------------------------------------------------------------------------------------------

def _air_entry_hint(problem, h=None, update=None):
    """The refusal's hint for van Genuchten-Mualem soils with n < AIR_ENTRY_HINT_EXPONENT and no air_entry_head; and,
    given the failing iterate ``h`` of a stall (its last head update below AIR_ENTRY_STALL_UPDATE), for one with
    n < 2 where a free node of its elements is within AIR_ENTRY_NEAR_SATURATION of saturation (registered before the
    code)."""
    steep = [s for s in problem.soils if isinstance(s, VanGenuchtenMualem) and s.air_entry_head is None
             and s.van_genuchten_exponent < AIR_ENTRY_HINT_EXPONENT]
    if steep:
        return (f"; a soil has van_genuchten_exponent {min(s.van_genuchten_exponent for s in steep):g} < "
                f"{AIR_ENTRY_HINT_EXPONENT:g}, whose K falls steeply just below saturation: air_entry_head (for "
                "example -0.02 m) removes that slope, and it changes the soil (K grows by a constant factor below the "
                "air-entry head)")
    if h is None or update is None or not update < AIR_ENTRY_STALL_UPDATE:
        return ""
    h = np.asarray(h, dtype=float)
    free = np.ones(len(h), dtype=bool)
    free[np.asarray(problem.fixed_heads, dtype=int)] = False
    near = free & (h >= -AIR_ENTRY_NEAR_SATURATION)
    found = []
    for soil, idx in zip(problem.soils, problem.groups):
        if (isinstance(soil, VanGenuchtenMualem) and soil.air_entry_head is None and soil.van_genuchten_exponent < 2
                and np.any(near[np.unique(problem.tris[idx])])):
            found.append(soil.van_genuchten_exponent)
    if not found:
        return ""
    return (f"; the run stopped with free nodes within {AIR_ENTRY_NEAR_SATURATION:g} m of saturation in a soil with "
            f"van_genuchten_exponent {min(found):g} < 2, whose K has an unbounded slope at saturation, where Newton "
            "can stall: air_entry_head (for example -0.02 m) removes that slope, and it changes the soil (K grows by a "
            "constant factor below the air-entry head)")


def _head_of_conductivity(soil, k):
    """The head h < 0 with K(h) = k (0 < k < Ks) of the soil's own law, by bisection on log(-h) (K falls as -h
    grows); clamped to -h in [e^-40, e^25] m."""
    def conductivity(x):
        return float(_k_and_derivative(soil, np.array([-math.exp(x)]))[0][0])
    lo, hi = -40.0, 25.0
    if conductivity(hi) >= k:
        return -math.exp(hi)
    if conductivity(lo) <= k:
        return -math.exp(lo)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if conductivity(mid) > k:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-14:
            break
    return -math.exp(0.5 * (lo + hi))


def _drainage_guess(problem):
    """(guess, q_mean) of the steady default where only free drainage sets the level, or (None, None) (registered
    before the code, with its amendment 1). It applies with a free-drainage tag and no prescribed head, seepage face or
    water level, when D = sum (g_hat . n) L over the free-drainage edges is > 0 and the net inflow Q (the prescribed
    inward fluxes, outward ones included, plus the positive part of each atmospheric tag's potential rate) is > 0:
    with q_mean = Q / D each node's guess is the head with K = min(q_mean, DRAINAGE_GUESS_CAP Ks) in the soil of its
    elements, the smallest where soils meet (the unit-gradient state of a column). With Q above the drains' capacity
    sum Ks (g_hat . n) L (the soil of each drain edge's element) and no atmospheric tag no steady state exists:
    refused before Newton (review E1)."""
    if not problem.drainage or len(problem.fixed_heads) or problem.seepage_tags or problem.levels:
        return None, None
    drained = sum(float(np.sum(item[1])) for item in problem.drainage.values())
    if not drained > 0:
        return None, None
    _, given, _ = problem.flux_load(None)
    inflow = (sum(given[tag] for tag in problem.fluxes)
              + sum(max(given[tag], 0.0) for tag in problem.atmospheric))
    if not inflow > 0:
        return None, None
    mean = inflow / drained
    # the most the drains can take: sum over their edges of Ks (g_hat . n) L with the soil of the edge's element
    # (review E1: the soil at the drain limits the outlet, not the largest Ks in the body)
    ks = np.array([s.saturated_hydraulic_conductivity for s in problem.soils])
    capacity = sum(float(np.sum(ks[problem.soil_index[item[2]]] * item[1])) for item in problem.drainage.values())
    if inflow > capacity and not problem.atmospheric:
        raise RichardsConvergenceError(
            f"solve_steady_richards: no steady state exists: more water enters ({inflow:.4g} m^2/s) than the "
            f"free-drainage edges can let out by gravity ({capacity:.4g} m^2/s, the sum over them of the "
            "saturated_hydraulic_conductivity of the soil at the edge times its projected length): free drainage takes "
            "at most Ks per unit of projected length and the body has no other outlet; no start, air_entry_head or "
            "transient run changes that; add a seepage_face, a prescribed_pressure_head or a water_level_elevation, "
            "or let less water in")
    guess = np.full(problem.N, np.inf)
    for soil, idx in zip(problem.soils, problem.groups):
        k = min(mean, DRAINAGE_GUESS_CAP * soil.saturated_hydraulic_conductivity)
        nodes = np.unique(problem.tris[idx])
        guess[nodes] = np.minimum(guess[nodes], _head_of_conductivity(soil, k))
    guess[~np.isfinite(guess)] = 0.0
    return guess, mean


def _drainage_saturation_hint(problem, guess):
    """The refusal's sentence when the free-drainage guess applied and its steady state lies within
    AIR_ENTRY_NEAR_SATURATION of saturation in a van Genuchten-Mualem soil with n < 2 and no air entry."""
    if guess is None:
        return ""
    found = []
    for soil, idx in zip(problem.soils, problem.groups):
        if not (isinstance(soil, VanGenuchtenMualem) and soil.air_entry_head is None
                and soil.van_genuchten_exponent < 2):
            continue
        head = float(np.max(guess[np.unique(problem.tris[idx])]))
        if head > -AIR_ENTRY_NEAR_SATURATION:
            found.append((soil.van_genuchten_exponent, head))
    if not found:
        return ""
    n, head = min(found)
    return (f"; under free drainage alone the steady state lies within {AIR_ENTRY_NEAR_SATURATION:g} m of saturation "
            f"in a soil with van_genuchten_exponent {n:g} < 2 (its unit-gradient head is {head:.3g} m), where K has an "
            "unbounded slope and Newton may find no steady solution from any guess: give the soil an air_entry_head "
            "(for example -0.02 m), or run solve_richards from a drier state until the heads stop changing")


def _bodies(problem):
    """(labels (N,), body ids) of the mesh's connected bodies: elements that share a node belong to one body (nodes in
    no element are left out)."""
    from scipy.sparse.csgraph import connected_components
    E = np.asarray(problem.tris, dtype=int)
    rows = np.concatenate([E[:, 0]] * (E.shape[1] - 1))
    cols = np.concatenate([E[:, j] for j in range(1, E.shape[1])])
    graph = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(problem.N, problem.N))
    labels = connected_components(graph, directed=False)[1]
    return labels, np.unique(labels[E.ravel()])


def _refuse_bodies_without_level(problem, level_nodes, solver):
    """A steady solve refuses a body that no level-setting condition touches (review of the 3D engine: any level solves
    its equations there, so the solve returned the level of Newton's path with balance 0); returns the body count."""
    labels, bodies = _bodies(problem)
    level_nodes = np.unique(np.asarray(level_nodes, dtype=int))
    have = set(np.unique(labels[level_nodes]).tolist()) if len(level_nodes) else set()
    missing = [b for b in bodies.tolist() if b not in have]
    if missing:
        node = int(np.nonzero(labels == missing[0])[0][0])
        where = ", ".join(f"{v:.6g}" for v in problem.nodes[node])
        raise ValueError(f"{solver}: the mesh has {len(bodies)} separate bodies and {len(missing)} of them have no "
                         "prescribed_pressure_head, seepage_face, free_drainage, atmospheric_boundary or "
                         f"water_level_elevation (the first holds node {node} at ({where}) m): any level solves a "
                         "steady body without one, so its heads would mean nothing; give it a level-setting condition "
                         "or leave it out")
    return len(bodies)


def _bodies_hint(count, initial_pressure_head):
    """The steady refusal's sentence when the mesh has several bodies and the default guess was used."""
    if count < 2 or initial_pressure_head is not None:
        return ""
    return (f"; the mesh has {count} separate bodies and the default guess is made for the whole mesh, so a body whose "
            "level is set otherwise may start far from it: give initial_pressure_head, for example -1 m")


def _outward_flux_hint(problem):
    """The steady refusal's sentence when a flux tag takes water out (review 6, post hoc): a steady soil may not be
    able to lift that much water to the surface, as the transient run's evaporation refusal says."""
    if not problem.fluxes:
        return ""
    _load, given, _potential = problem.flux_load(None)
    out = sorted(tag for tag in problem.fluxes if given[tag] < 0)       # inward_volumetric_flux tags only
    if not out:
        return ""
    names = ", ".join(repr(t) for t in out)
    return (f"; inward_volumetric_flux tag {names} takes water out of the body: the soil may not be able to supply "
            "that evaporation in a steady state (it can lift only a limited flux from the water table to the "
            "surface, and a forced flux has no limit); lower the outward flux, or solve it as a transient run, "
            "which refuses it below EVAPORATION_HEAD_LIMIT")


def _closed_body_hint(problem, h, t):
    """The refusal's sentence for a body with no outlet (no prescribed head, seepage face or free drainage): how full
    it is at the start of the failing step, against its water at saturation (h = 0 everywhere; review 4, post hoc)."""
    if (len(problem.fixed_heads) or len(problem.seep) or problem.drainage or problem.atmospheric
            or problem.levels or not problem.fluxes):
        return ""
    held, full = problem.stored(h), problem.stored(np.zeros_like(h))
    share = 100.0 * held / full if full > 0 else 100.0
    if held >= CLOSED_FULL_FRACTION * full:
        return (f"; the body is full and has no outlet: at t = {float(t)!r} s it holds {share:.4g} % of its water at "
                "saturation, and with no prescribed_pressure_head, seepage_face or free_drainage the water that enters "
                "has nowhere to go; give an outlet, or lower the inflow")
    return (f"; the body has no outlet (no prescribed_pressure_head, seepage_face or free_drainage) and at t = "
            f"{float(t)!r} s holds {share:.4g} % of its water at saturation, so it is not yet full: an inflow above "
            "saturated_hydraulic_conductivity saturates its surface first, and ponding is not modelled")


def _initial_head(value, points):
    if callable(value):
        pc.numpy_only(value, "initial_pressure_head", _MODULE)
        raw = value(readonly_copy(points))
        pc.numpy_only(raw, "initial_pressure_head", _MODULE)
        a = np.asarray(raw)
        if a.dtype.kind not in "iuf" or a.shape != (len(points),) or not np.all(np.isfinite(a)):
            raise ValueError(f"an initial_pressure_head callback must return a finite ({len(points)},) array")
        return a.astype(float)
    a = np.asarray(value)
    if isinstance(value, (str, bytes, bool, np.bool_)) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError("initial_pressure_head must be finite: a scalar, an (N,) array at the nodes or a callback")
    if a.shape == ():
        return np.full(len(points), float(a))
    if a.shape != (len(points),):
        raise ValueError(f"initial_pressure_head must be a scalar or an ({len(points)},) array at the nodes")
    return a.astype(float)


def _evaporation_hint(problem, why, limit):
    """Approved answer 13 (16.8): the sentence of a steady refusal while an atmospheric node whose potential takes
    water out (b_i < 0) is still under its flux condition."""
    st, b, h = getattr(why, "st", None), getattr(why, "b", None), getattr(why, "h", None)
    if st is None or b is None or h is None or not len(problem.atm):
        return ""
    open_ = (st["state"] == FLUX_STATE) & st["atm_free"] & (b[problem.atm] < 0)
    if not np.any(open_):
        return ""
    k = int(np.argmin(np.where(open_, h[problem.atm], np.inf)))
    return (f"; an atmospheric node whose potential takes water out is still under its flux condition, at a pressure "
            f"head of {float(h[problem.atm[k]]):.4g} m after iteration_limit {limit} iterations, above its "
            f"critical_pressure_head {float(problem.hcrit[k]):g} m: the evaporation potential may exceed what the soil "
            "can supply above critical_pressure_head, and Newton then lowers the surface head slowly towards it; a "
            "larger iteration_limit, or a transient run to the steady state, may converge")


def _common(mesh, soil, gravity_direction, prescribed_pressure_head, inward_volumetric_flux, free_drainage,
            seepage_face, specific_storage, mass, transient, atmospheric_boundary=None, water_level_elevation=None):
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    g = _gravity(gravity_direction)
    prescribed = _mapping(prescribed_pressure_head, "prescribed_pressure_head")
    flux = _mapping(inward_volumetric_flux, "inward_volumetric_flux")
    drainage = _tags(free_drainage, "free_drainage")
    seepage = _tags(seepage_face, "seepage_face")
    atmospheric = _atmospheric(atmospheric_boundary)
    levels = _water_levels(water_level_elevation, transient)
    storage = None
    if specific_storage is not None:
        pc.numpy_only(specific_storage, "specific_storage", _MODULE)
        storage = pc.per_triangle(mesh, specific_storage, "specific_storage", lower=0.0)
        if not np.any(storage > 0):
            storage = None
    mass = _choice(mass, "mass", ("lumped", "consistent"))
    if atmospheric and mass != "lumped":
        raise ValueError('mass="consistent" is refused with an atmospheric_boundary: the switching rule and the '
                         "comparison with a held head rest on lumped (row-sum) storage")
    return _Problem(mesh, soil, g, prescribed, flux, drainage, seepage, storage, mass, transient, atmospheric, levels)


def _refuse_text_all(**values):
    for name, value in values.items():
        if name in ("prescribed_pressure_head", "inward_volumetric_flux", "atmospheric_boundary",
                    "water_level_elevation"):
            refuse_tagged_text(name, value)
        elif name not in ("soil", "free_drainage", "seepage_face", "mass", "nonlinear_solver"):
            refuse_text(name, value)


def _fields(problem, h):
    """water_content, saturation (area-weighted over the soils at a node), the Darcy flux and the front measure:
    the largest range of an element's nodal theta over theta_s - theta_r of its soil (14.4), and the largest
    max K / min K over an element's nodes (15.2)."""
    p = problem
    H = h[p.tris]
    theta = np.empty_like(H)
    sat = np.empty_like(H)
    K = np.empty_like(H)
    span = np.empty(len(H))
    for soil, idx in zip(p.soils, p.groups):
        theta[idx] = _theta(soil, H[idx])
        sat[idx] = theta[idx] / soil.saturated_water_content
        K[idx] = _k_and_derivative(soil, H[idx])[0]
        span[idx] = soil.saturated_water_content - soil.residual_water_content
    weight = p.scatter(np.repeat(p.area[:, None], 3, axis=1))
    weight = np.where(weight > 0, weight, 1.0)
    wc = p.scatter(p.area[:, None] * theta)
    sa = p.scatter(p.area[:, None] * sat)
    grad = np.einsum("tid,ti->td", p.grad, H)
    flux = -K.mean(axis=1)[:, None] * (grad - p.g[None, :])
    front = float(np.max((theta.max(axis=1) - theta.min(axis=1)) / span)) if len(H) else 0.0
    ratio = float(np.max(K.max(axis=1) / np.maximum(K.min(axis=1), np.finfo(float).tiny))) if len(H) else 1.0
    return wc / weight, sa / weight, flux, front, ratio


def _warnings(problem, infiltration, head_tol):
    """The sentences of 14.9: an infiltration warning per inward-flux tag whose upward-facing, infiltrating edges
    reach a head above PONDING_FACTOR x head_tolerance. ``infiltration``: {tag: (S+1,) or () heads, NaN where the tag
    takes no infiltration}. There is no front warning (15.10)."""
    out = []
    threshold = PONDING_FACTOR * head_tol
    for tag in problem.fluxes:
        heads = np.atleast_1d(np.asarray(infiltration[tag], dtype=float))
        above = np.nonzero(np.nan_to_num(heads, nan=-np.inf) > threshold)[0]
        if len(above):
            out.append(f"infiltration on inward_volumetric_flux tag {tag!r}: the pressure head on its upward-facing "
                       f"edges reaches {float(np.nanmax(heads[above])):.4g} m (above {threshold:g} m) while water is "
                       "forced in; ponding is not modelled, so the flux is still forced in and the head there is not "
                       "physical (it is not a ponding depth); the water that could not have entered is not estimated")
    return tuple(out)


def solve_richards(mesh, *, soil, gravity_direction, time, initial_pressure_head, prescribed_pressure_head=None,
                   inward_volumetric_flux=None, free_drainage=(), seepage_face=(), specific_storage=None,
                   mass="lumped", nonlinear_solver="newton", head_tolerance=None, residual_tolerance=1e-10,
                   iteration_limit=100, step_halvings=8, seepage_passes=20, element_order=None,
                   time_integration=None, atmospheric_boundary=None, water_level_elevation=None,
                   step_check=False):
    """Solve dW(h)/dt - div(K(h)(grad h - g_hat)) = 0 by backward Euler on ``time``; returns a RichardsResult.

    soil: a VanGenuchtenMualem or ExponentialGardner, or {region name: one of them}.
    gravity_direction: (2,) unit vector g_hat (to 1e-12), or (0, 0) for no gravity; (0, -1) when y is up.
    time: increasing instants in s (at least two); each interval is one backward-Euler step, halved recursively
        (at most step_halvings times) when it does not converge within iteration_limit iterations or its seepage
        and atmospheric nodes do not settle within seepage_passes passes.
    initial_pressure_head: m, a scalar, (N,) at the nodes or a callback (points) -> (N,).
    prescribed_pressure_head: {tag: m, or a callback (points[, t]) -> (Q,)}, held at the tag's nodes at the end of
        every step. inward_volumetric_flux: {tag: m/s entering the body, a callback (points, outward_normals[, t]),
        or an object with integral(points, outward_normals, t0, t1)}; each step takes the flux's mean over the step
        (exact through integral, else 3-point Gauss-Legendre in t for a callback of t), given whatever h becomes
        (ponding is not modelled). free_drainage: tags where grad h . n = 0 (outflow K(h) g_hat . n); seepage_face:
        tags whose nodes are held at h = 0 while they seep and carry no flow otherwise. A tag takes one kind, and two
        tags may not hold one edge under flux, drainage or seepage data (nor a flux an edge of a prescribed head);
        untagged exterior edges carry no flow.
    atmospheric_boundary: {tag: AtmosphericBoundary}: a potential flux applied while the soil can take or give it;
        a node is held at ponding_pressure_head where it would rise above it (the excess is runoff, which leaves at
        once and is not routed) and, where the potential takes water out, at critical_pressure_head where it would
        fall below it (the demand not met is reported). An atmospheric tag shares no edge with another condition;
        at a node shared with a seepage face its rule governs and its ponding_pressure_head must be 0. Lumped mass
        only. Neither the infiltration warning nor the evaporation refusal applies to it.
    water_level_elevation: {tag: z_w in m, or a callback (t)}: the elevation of a free water surface along -g_hat
        from the coordinate origin, held at the end of each step; nodes at or below it (z = -g_hat . x <= z_w, to
        WATER_LEVEL_TOLERANCE) are held at h = z_w - z, the others follow the seepage rule under the tag. A level
        outside the body's height range is refused.
    specific_storage: S_s in 1/m >= 0 (scalar or region table), acting where h > 0; None is 0.
    mass: "lumped" (row sums, the default) or "consistent". nonlinear_solver: "newton" (the exact Jacobian, with
        backtracking; the default from amendment 3, 15.5) or "picard" (modified Picard). dK/dh is taken as 0 where it
        is not finite. An outward inward_volumetric_flux that drives its edges below
        EVAPORATION_HEAD_LIMIT (-150 m) raises RichardsConvergenceError (15.3).
    head_tolerance (m; None is 1e-8) and residual_tolerance: a step has converged when the largest head update is
        at most head_tolerance and dt x the sum of |residual| over the free rows is at most
        max(residual_tolerance x (|dW| + dt x sum of |tag rate|), 100 eps x A), A the absolute size of the free
        rows' terms, dt x (sum_e |K_e k_ij| |h_j| + |g_i|) + m_i |W_i| (the rows' own rounding, not multiplied by
        the tolerance); an atmospheric tag adds |runoff| + |unmet| to the sum. K is evaluated without cancellation
        near saturation (amendment 3, 15.1). A step that still fails after its halvings raises
        RichardsConvergenceError; under Picard its message adds that nonlinear_solver="newton" may converge.
    element_order and time_integration are refused: P1 and backward Euler only.
    step_check (False by default; registered before the code): the time-step error is not judged unless True. With
    True the run is solved at ``time`` and again with every interval halved (each midpoint inserted), and the result
    is the halved run (its time, fields, iterations, substeps, rates and warnings), about three times the work of one
    run. Its ``step_check`` reports, for the stored water of each region, the cumulative inflow of each tag and the
    depth of the added water's centroid, the estimate max over ``time`` of |Q_dt - Q_dt/2| over the halved run's
    largest change of Q over ``time`` (the error of the returned run, to first order), or no verdict under STEP_CHECK_FLOOR. Above
    STEP_CHECK_LIMIT (0.03) ``warnings`` says "step check: estimated time-step error X % ..." and advises
    ceil(n x estimate / STEP_CHECK_ADVICE) steps in place of the n of ``time`` (the check halves them again). Where the
    run at ``time`` is refused and the halved one completes, the halved result is returned and the check says it
    cannot judge; where the halved run is refused, the call raises its RichardsConvergenceError.
    """
    kw = dict(soil=soil, gravity_direction=gravity_direction, initial_pressure_head=initial_pressure_head,
              prescribed_pressure_head=prescribed_pressure_head, inward_volumetric_flux=inward_volumetric_flux,
              free_drainage=free_drainage, seepage_face=seepage_face, specific_storage=specific_storage, mass=mass,
              nonlinear_solver=nonlinear_solver, head_tolerance=head_tolerance,
              residual_tolerance=residual_tolerance, iteration_limit=iteration_limit, step_halvings=step_halvings,
              seepage_passes=seepage_passes, element_order=element_order, time_integration=time_integration,
              atmospheric_boundary=atmospheric_boundary, water_level_elevation=water_level_elevation)
    if step_check is False:
        return _solve_richards(mesh, time=time, **kw)
    if step_check is not True:
        raise TypeError(f"step_check must be True or False, got {step_check!r}")
    return _step_checked(mesh, time, kw)


def _step_quantities(mesh, soil, gravity, result):
    """{name: (T,) series}: the stored water of each region (theta of the element's own soil at its nodes, lumped),
    the cumulative inflow of each tag that carries water, and the depth of the added water's centroid below the
    body's highest node along g_hat (along -y without gravity)."""
    soils, index = _soils(mesh, soil)
    tris = np.asarray(mesh.triangles, dtype=int)
    nodes = np.asarray(mesh.nodes, dtype=float)
    e1, e2 = nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]]
    area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
    if is_per_region(soil):
        _regions, names = region_index(mesh)
        reg = np.asarray(_regions, dtype=int)
        parts = [(name, soil[name], reg == k) for k, name in enumerate(names)]
    else:
        parts = [("body", soil, np.ones(len(tris), dtype=bool))]
    H = np.asarray(result.pressure_head)
    out = {}
    added = np.zeros(len(H))
    weighted = np.zeros(len(H))
    g = np.asarray(gravity, dtype=float)
    g = g / np.linalg.norm(g) if np.linalg.norm(g) > 0 else np.array([0.0, -1.0])
    down = nodes @ g                                   # grows downwards
    top = float(down.min())
    for name, s, sel in parts:
        th = np.stack([np.asarray(_theta(s, H[:, tris[sel, j]])) for j in range(3)], axis=-1)
        w = area[sel][None, :, None] / 3.0
        out[f"stored water [{name}]"] = (w * th).sum(axis=(1, 2))
        dw = np.maximum(th - th[0:1], 0.0) * w
        added += dw.sum(axis=(1, 2))
        weighted += (dw * (down[tris[sel]] - top)[None]).sum(axis=(1, 2))
    # water added at the rounding of the stored water has no place: its centroid could be anywhere in the body, and
    # another processor would put it elsewhere (a column at its steady flow before the rain starts)
    stored = sum(out.values())
    out["added water's depth"] = np.where(added > STEP_CHECK_ROUNDING * stored, weighted / np.maximum(added, 1e-300),
                                          0.0)
    for tag, c in result.cumulative_inflow_per_depth.items():
        c = np.asarray(c)
        if np.max(np.abs(c)) > 0:
            out[f"cumulative inflow [{tag}]"] = c
    return out


def _step_checked(mesh, time, kw):
    """solve_richards(step_check=True): the halved run with its report (registered before the code, amended after
    review: the share of a quantity's change in intervals solved on the check's own steps, and runs of one or two
    steps)."""
    t = np.asarray(time, dtype=float)
    try:
        coarse = _solve_richards(mesh, time=time, **kw)
        refused = None
    except RichardsConvergenceError as exc:
        coarse, refused = None, str(exc)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("time must hold at least two increasing instants")
    halved = np.empty(2 * len(t) - 1)
    halved[0::2], halved[1::2] = t, 0.5 * (t[:-1] + t[1:])
    fine = _solve_richards(mesh, time=halved, **kw)
    n = len(t) - 1
    report = {"steps_asked": n, "steps_solved": 2 * n, "limit": STEP_CHECK_LIMIT, "advice_target": STEP_CHECK_ADVICE,
              "intervals_halved_as_far_by_the_run": None, "same_step_shares": MappingProxyType({})}
    sentences = []
    nothing = dict(estimates=MappingProxyType({}), largest_estimate=None, advised_steps=None)
    if coarse is None:
        report.update(nothing, not_judged=f"the run at the asked-for steps was refused ({refused})")
        sentences.append(f"{STEP_CHECK_NOT_JUDGED}: the run at the {n} steps asked for was refused, so only the run "
                         f"with them halved exists and nothing compares it")
        return replace(fine, step_check=MappingProxyType(report), warnings=tuple(fine.warnings) + tuple(sentences))
    # an interval that the run at the asked-for steps halved itself as far as the halved run (or further) compares
    # no step size
    sc = np.asarray(coarse.substeps)[1:]
    sf = np.asarray(fine.substeps)[1:]
    alike = sc >= sf[0::2] + sf[1::2]
    report["intervals_halved_as_far_by_the_run"] = int(np.sum(alike))
    qf = _step_quantities(mesh, kw["soil"], kw["gravity_direction"], fine)
    qc = _step_quantities(mesh, kw["soil"], kw["gravity_direction"], coarse)
    # the largest change over the asked-for instants, as on the development data the thresholds come from
    change = {name: float(np.max(np.abs(v[0::2] - v[0]))) for name, v in qf.items()}
    water = [c for name, c in change.items() if not name.startswith("added")]
    # a change at the rounding of the stored water is no change (a body at rest)
    rounding = STEP_CHECK_ROUNDING * sum(float(np.max(np.abs(v))) for name, v in qf.items() if name.startswith("stored"))
    scale = max(water) if water else 0.0
    if scale <= rounding:
        scale = math.inf
    stored = sum(c for name, c in change.items() if name.startswith("stored"))
    few = n < STEP_CHECK_MIN_STEPS
    estimates, shares, reasons = {}, {}, {}
    for name, v in qf.items():
        c = change[name]
        steps = np.abs(np.diff(v[0::2]))
        total = float(steps.sum())
        shares[name] = float(steps[alike].sum()) / total if total > 0 else 0.0
        if name.startswith("added"):
            floor = stored < STEP_CHECK_FLOOR * scale or c < STEP_CHECK_DEPTH_FLOOR
        else:
            floor = c < STEP_CHECK_FLOOR * scale or c <= rounding
        if floor or name not in qc:
            reasons[name] = "its change is under the floor"
            continue
        e = float(np.max(np.abs(qc[name] - v[0::2]))) / c
        # the warning first: two runs more than the limit apart are evidence whatever the steps they share; the rules
        # below only keep a small estimate from passing for a small error
        if e > STEP_CHECK_LIMIT:
            estimates[name] = e
        elif shares[name] > STEP_CHECK_SAME_SHARE:
            reasons[name] = (f"{100 * shares[name]:.0f} % of its change is in intervals the run at the asked-for "
                             "steps solved on the check's own steps")
        elif few:
            reasons[name] = (f"on {n} asked-for step(s) both runs can give the same steady flow (fewer than "
                             f"{STEP_CHECK_MIN_STEPS})")
        else:
            estimates[name] = e
    for name, why in reasons.items():
        estimates[name] = f"no verdict: {why}"
    estimates = {name: estimates[name] for name in qf}
    report["same_step_shares"] = MappingProxyType(shares)
    values = {name: e for name, e in estimates.items() if not isinstance(e, str)}
    largest = max(values.values()) if values else None
    advised = None
    if largest is not None and largest > STEP_CHECK_LIMIT:
        advised = int(math.ceil(n * largest / STEP_CHECK_ADVICE))
        worst = max(values, key=values.get)
        sentences.append(f"{STEP_CHECK_SENTENCE} {100 * largest:.1f} % in the {worst} (|value at the {n} steps "
                         f"asked for - value at {2 * n}| over its change; above {100 * STEP_CHECK_LIMIT:g} %); "
                         f"about {advised} steps in place of {n} would bring it near "
                         f"{100 * STEP_CHECK_ADVICE:g} % (the check halves them again); the estimate is not a "
                         f"bound: where drainage offsets the added water, the error of the added water's depth "
                         f"can be several times its estimate")
    if largest is not None:
        not_judged = None
    elif all(why == "its change is under the floor" for why in reasons.values()):
        not_judged = "every quantity's change is under the floor"
    elif alike.all():
        not_judged = "the run at the asked-for steps halved every step itself as far as the check does"
    elif few:
        not_judged = f"{n} asked-for step(s): on so few steps both runs can give the same steady flow"
    else:
        not_judged = "no quantity is judged: " + "; ".join(f"{name} ({why})" for name, why in reasons.items())
    if not_judged == "every quantity's change is under the floor":
        sentences.append(f"{STEP_CHECK_NOT_JUDGED}: every quantity's change is under the floor")
    elif not_judged is not None and alike.all():
        sentences.append(f"{STEP_CHECK_NOT_JUDGED}: the run at the {n} steps asked for halved every step itself as "
                         "far as the check does, so the two runs take the same steps and nothing compares them")
    elif reasons:
        # one sentence: the names, the most common reason, one advice
        kinds = {"floor": "their change is too small to judge",
                 "share": f"more than {100 * STEP_CHECK_SAME_SHARE:g} % of their change is in steps the run at the "
                          "asked-for steps halved itself as far as the check, so the two runs compare nothing there",
                 "steps": f"fewer than {STEP_CHECK_MIN_STEPS} steps were asked for, on which both runs can give the "
                          "same steady flow"}
        kind = {name: "floor" if "floor" in why else "share" if "check's own steps" in why else "steps"
                for name, why in reasons.items()}
        common = max(kinds, key=lambda k: (sum(v == k for v in kind.values()), k != "floor"))
        sentences.append(f"{STEP_CHECK_NOT_JUDGED} for the {', '.join(reasons)} (mostly because {kinds[common]}); "
                         "to judge them, compare with a run on smaller fixed steps")
    report.update(estimates=MappingProxyType(estimates), largest_estimate=largest, advised_steps=advised,
                  not_judged=not_judged)
    return replace(fine, step_check=MappingProxyType(report), warnings=tuple(fine.warnings) + tuple(sentences))


def _solve_richards(mesh, *, soil, gravity_direction, time, initial_pressure_head, prescribed_pressure_head=None,
                   inward_volumetric_flux=None, free_drainage=(), seepage_face=(), specific_storage=None,
                   mass="lumped", nonlinear_solver="newton", head_tolerance=None, residual_tolerance=1e-10,
                   iteration_limit=100, step_halvings=8, seepage_passes=20, element_order=None,
                   time_integration=None, atmospheric_boundary=None, water_level_elevation=None, recorder=None):
    """solve_richards, and, when ``recorder`` is a list, each accepted (sub)step appended to it as a dict (t0, t1,
    h0, h1, st, R) with ``recorder.problem`` the discrete problem: the record of galerkin.richards_solute. The
    recorder does not change the arithmetic."""
    _refuse_text_all(soil=soil, gravity_direction=gravity_direction, time=time,
                     initial_pressure_head=initial_pressure_head, prescribed_pressure_head=prescribed_pressure_head,
                     inward_volumetric_flux=inward_volumetric_flux, specific_storage=specific_storage,
                     head_tolerance=head_tolerance, residual_tolerance=residual_tolerance,
                     atmospheric_boundary=atmospheric_boundary, water_level_elevation=water_level_elevation)
    for name, value in (("time", time), ("initial_pressure_head", initial_pressure_head),
                        ("prescribed_pressure_head", prescribed_pressure_head),
                        ("inward_volumetric_flux", inward_volumetric_flux),
                        ("water_level_elevation", water_level_elevation)):
        pc.numpy_only(value, name, _MODULE)
    _not_offered(element_order, time_integration)
    problem = _common(mesh, soil, gravity_direction, prescribed_pressure_head, inward_volumetric_flux,
                      free_drainage, seepage_face, specific_storage, mass, True, atmospheric_boundary,
                      water_level_elevation)
    solver = _choice(nonlinear_solver, "nonlinear_solver", ("picard", "newton"))
    head_tol = _positive(head_tolerance, "head_tolerance", _HEAD_TOLERANCE)
    res_tol = _positive(residual_tolerance, "residual_tolerance", None)
    limit = _count(iteration_limit, "iteration_limit", 1)
    halvings = _count(step_halvings, "step_halvings", 0)
    passes = _count(seepage_passes, "seepage_passes", 1)
    times, _nominal = pc.time_grid(time, "backward_euler")
    h = _initial_head(initial_pressure_head, problem.nodes)
    # saturated everywhere (h >= 0, or h >= air_entry_head of the element's soil): the storage has no derivative
    if (not len(problem.fixed_heads) and not len(problem.seep) and not len(problem.atm) and not problem.levels
            and problem.ss is None and problem.saturated_everywhere(h)):
        raise ValueError("the soil starts saturated with specific_storage 0 and no prescribed_pressure_head or "
                         "seepage_face: the storage has no derivative and the head has no level")
    stepper = _Stepper(problem, solver == "newton", head_tol, res_tol, limit, passes)
    first = problem.node_state(h, times[0])
    if recorder is not None:
        recorder.problem = problem

    def advance(h, t0, t1, st, depth):
        dt = t1 - t0
        W_old = problem.local(h, need_derivatives=False)[0]
        start = problem.node_state(h, t1, st)
        try:
            heads = problem.head_rows.values(t1)                 # heads at the end of the step (backward Euler)
            try:
                out = stepper.solve(h, W_old, dt, (t0, t1), start, heads)
            except _Failure as first:
                if depth < halvings or not (stepper.newton and problem.kink is not None):
                    raise
                try:                     # at the last halving, once more with the near-saturation map before refusing
                    out = stepper.solve(h, W_old, dt, (t0, t1), start, heads, mapped=True)
                except _Failure:
                    raise first from None
        except _Failure as why:
            if depth >= halvings:
                hint = ('; nonlinear_solver="newton" may converge where modified Picard does not (the solver is not '
                        "switched automatically)") if solver == "picard" else ""
                hint += (_air_entry_hint(problem, getattr(why, "h", None), getattr(why, "update", None))
                         + _closed_body_hint(problem, h, t0))
                raise RichardsConvergenceError(
                    f"solve_richards: the step to t = {float(t1)!r} s failed after {depth} halvings: {why}{hint}"
                ) from why
            mid = t0 + 0.5 * dt
            a = advance(h, t0, mid, st, depth + 1)
            b = advance(a["h"], mid, t1, a["st"], depth + 1)
            weight = (mid - t0) / dt
            ponded = dict(a["ponded"])
            for k, v in b["ponded"].items():
                ponded[k] = max(v, ponded.get(k, v))
            return {"h": b["h"], "st": b["st"], "iterations": a["iterations"] + b["iterations"],
                    "substeps": a["substeps"] + b["substeps"], "passes": a["passes"] + b["passes"],
                    "rates": {k: weight * a["rates"][k] + (1 - weight) * b["rates"][k] for k in a["rates"]},
                    "parts": {k: [weight * x + (1 - weight) * y for x, y in zip(a["parts"][k], b["parts"][k])]
                              for k in a["parts"]},
                    "seep_part": {k: weight * a["seep_part"][k] + (1 - weight) * b["seep_part"][k]
                                  for k in a["seep_part"]},
                    "ponded": ponded}
        h1, R, store, st1, its, npass, given, drain_rates = out
        problem.refuse_evaporation(h1, t1)
        if recorder is not None:
            recorder.append({"t0": float(t0), "t1": float(t1), "h0": h, "h1": h1, "st": st1, "R": R.copy()})
        rates, parts, seep_part = problem.rates(R, st1, given, drain_rates)
        return {"h": h1, "st": st1, "iterations": its, "substeps": 1, "passes": npass, "rates": rates,
                "parts": parts, "seep_part": seep_part, "ponded": problem.infiltration_heads(h1)}

    heads, states, ponded = [h], [first], []
    tags = problem.tags
    rates = {tag: [0.0] for tag in tags}
    parts = {tag: [[0.0, 0.0, 0.0]] for tag in problem.atmospheric}
    seep_part = {tag: [0.0] for tag in problem.levels}
    iterations, substeps, npasses = [0], [0], [0]
    stored = [problem.stored(h)]
    for step in range(1, len(times)):
        r = advance(heads[-1], times[step - 1], times[step], states[-1], 0)
        heads.append(r["h"])
        ponded.append(r["ponded"])
        states.append(r["st"])
        for tag in tags:
            rates[tag].append(r["rates"][tag])
        for tag in parts:
            parts[tag].append(r["parts"][tag])
        for tag in seep_part:
            seep_part[tag].append(r["seep_part"][tag])
        iterations.append(r["iterations"])
        substeps.append(r["substeps"])
        npasses.append(r["passes"])
        stored.append(problem.stored(r["h"]))
    dts = np.diff(times)
    defects, scales = [0.0], [0.0]
    for step in range(1, len(times)):
        dW = stored[step] - stored[step - 1]
        net_out = math.fsum(rates[tag][step] for tag in tags)
        defects.append(dW + dts[step - 1] * net_out)
        scale = abs(dW) + dts[step - 1] * sum(abs(rates[tag][step]) for tag in tags)
        if parts:              # 2.7: an atmospheric tag adds dt x (|runoff| + |unmet|) to the scale
            scale += dts[step - 1] * sum(abs(v[step][1]) + abs(v[step][2]) for v in parts.values())
        scales.append(scale)
    floor = BALANCE_SCALE_FLOOR * max(abs(w) for w in stored)
    largest = max(max(scales[1:], default=0.0), floor)
    balance = [d / largest if largest > 0 else 0.0 for d in defects]
    step_balance = [0.0] + [d / max(s, floor) if max(s, floor) > 0 else 0.0 for d, s in zip(defects[1:], scales[1:])]
    pressure = np.array(heads)
    fields = [_fields(problem, x) for x in pressure]
    front = max((f[3] for f in fields[1:]), default=0.0)
    ratio = max((f[4] for f in fields[1:]), default=1.0)
    infiltration = {tag: _frozen([np.nan] + [p.get(tag, np.nan) for p in ponded]) for tag in problem.fluxes}
    cumulative = {tag: np.concatenate([[0.0], np.cumsum(-dts * np.array(rates[tag][1:]))]) for tag in tags}
    seep_active = {}
    for tag, nodes in problem.seepage_nodes.items():
        pos = np.searchsorted(problem.seep, nodes)
        seep_active[tag] = _frozen(np.array([st["active"][pos] for st in states],
                                            dtype=bool).reshape(len(times), len(nodes)))
    ponding = {tag: _frozen(pressure[:, problem.fluxes[tag][6]].max(axis=1)) for tag in problem.fluxes}
    parts = {tag: np.array(v, dtype=float).reshape(len(times), 3) for tag, v in parts.items()}
    atm = _atmospheric_fields(problem, [st["state"] for st in states], parts)
    runoff = {tag: v[:, 1] for tag, v in parts.items()}
    return RichardsResult(
        time=_frozen(times), pressure_head=_frozen(pressure), water_content=_frozen([f[0] for f in fields]),
        saturation=_frozen([f[1] for f in fields]), darcy_flux=_frozen([f[2] for f in fields]),
        outward_flow_rate_per_depth=MappingProxyType({t: _frozen(v) for t, v in rates.items()}),
        cumulative_inflow_per_depth=MappingProxyType({t: _frozen(v) for t, v in cumulative.items()}),
        stored_water_per_depth=_frozen(stored), mass_balance_residual=_frozen(balance),
        mass_balance_step_residual=_frozen(step_balance), iterations=_frozen(np.array(iterations, dtype=int)),
        substeps=_frozen(np.array(substeps, dtype=int)), seepage_passes=_frozen(np.array(npasses, dtype=int)),
        seepage_active=MappingProxyType(seep_active),
        seepage_nodes=MappingProxyType({t: _frozen(v) for t, v in problem.seepage_nodes.items()}),
        max_flux_tag_head=MappingProxyType(ponding), infiltration_head=MappingProxyType(infiltration),
        front_resolution=front, front_conductivity_ratio=ratio,
        warnings=_warnings(problem, infiltration, head_tol),
        cumulative_runoff_per_depth=MappingProxyType(
            {t: _frozen(np.concatenate([[0.0], np.cumsum(dts * v[1:])])) for t, v in runoff.items()}),
        seepage_outflow_rate_per_depth=MappingProxyType({t: _frozen(v) for t, v in seep_part.items()}),
        **atm, **_level_fields(problem, [st["held_tags"] for st in states]))


def _atmospheric_fields(problem, states, parts):
    """The atmospheric result fields from the per-instant (n,) states over problem.atm and {tag: (S+1, 3) or (3,)
    [potential, runoff, unmet]}."""
    nodes = problem.atmospheric_nodes
    state = np.array(states, dtype=np.int8)
    out = {}
    for tag, v in nodes.items():
        pos = np.searchsorted(problem.atm, v)
        out[tag] = _frozen(state[..., pos])
    def column(v, k):
        return float(v[k]) if v.ndim == 1 else _frozen(v[:, k])
    return {"potential_inflow_rate_per_depth": MappingProxyType({t: column(v, 0) for t, v in parts.items()}),
            "runoff_rate_per_depth": MappingProxyType({t: column(v, 1) for t, v in parts.items()}),
            "unmet_evaporation_rate_per_depth": MappingProxyType({t: column(v, 2) for t, v in parts.items()}),
            "atmospheric_nodes": MappingProxyType({t: _frozen(v) for t, v in nodes.items()}),
            "atmospheric_state": MappingProxyType(out)}


def _level_fields(problem, held_tags):
    """water_level_nodes and water_level_held from the per-instant {node: [level tags]} held sets (a list, or one
    mapping when steady)."""
    steady = isinstance(held_tags, Mapping)
    instants = [held_tags] if steady else held_tags
    held = {}
    for tag, nodes in problem.level_nodes.items():
        rows = np.array([[tag in sets.get(int(n), ()) for n in nodes] for sets in instants], dtype=bool)
        held[tag] = _frozen(rows[0] if steady else rows.reshape(len(instants), len(nodes)))
    return {"water_level_nodes": MappingProxyType({t: _frozen(v) for t, v in problem.level_nodes.items()}),
            "water_level_held": MappingProxyType(held)}


def _frozen(value):
    return readonly_copy(np.asarray(value))


# -- steady ------------------------------------------------------------------------------------------------------

def solve_steady_richards(mesh, *, soil, gravity_direction, prescribed_pressure_head=None,
                          inward_volumetric_flux=None, free_drainage=(), seepage_face=(), initial_pressure_head=None,
                          head_tolerance=None, residual_tolerance=1e-10, iteration_limit=100, continuation_steps=4,
                          seepage_passes=20, element_order=None, atmospheric_boundary=None,
                          water_level_elevation=None):
    """Solve -div(K(h)(grad h - g_hat)) = 0 by Newton with backtracking; returns a SteadyRichardsResult.

    The boundary arguments of solve_richards, with callbacks of the forms without t and constant water levels. The
    solve continues in the boundary data: continuation_steps equal fractions of the inward fluxes and atmospheric
    potentials (their limits are not scaled) and of (h_data - h_guess) at the prescribed heads and held water-level
    nodes, each solved by Newton from the last; the switching rule of the seepage and atmospheric nodes runs within
    each continuation step. initial_pressure_head (m, scalar, (N,) or a callback (points)) is the guess; None is
    the mean of the prescribed heads and held water-level heads at their nodes, or, when only free drainage sets the
    level (no prescribed head, seepage face or water level) and water enters, the unit-gradient state: each node at
    the head where K equals the net inflow over sum (g_hat . n) L of the free-drainage edges, in its soil (at most
    DRAINAGE_GUESS_CAP Ks; the smallest where soils meet); else 0, where Newton has no derivative of K. With more
    inflow than the drains let out (sum of Ks (g_hat . n) L, the soil of each drain edge) and no atmospheric tag, no
    steady state exists and the solve is refused; where Newton fails from the unit-gradient start, h = 0 is tried
    once before refusing. The
    stopping rule is that of solve_richards with the tag rates alone as its scale and A without dt and the storage
    (sum_e |K_e k_ij| |h_j| + |g_i|). A steady solve needs a prescribed_pressure_head, seepage_face,
    free_drainage, atmospheric_boundary or water_level_elevation tag (free drainage fixes the level through K(h)).
    A continuation step that fails while an atmospheric node whose potential takes water out is still under its
    flux condition says that the evaporation may exceed what the soil supplies above critical_pressure_head.
    """
    _refuse_text_all(soil=soil, gravity_direction=gravity_direction, prescribed_pressure_head=prescribed_pressure_head,
                     inward_volumetric_flux=inward_volumetric_flux, initial_pressure_head=initial_pressure_head,
                     head_tolerance=head_tolerance, residual_tolerance=residual_tolerance,
                     atmospheric_boundary=atmospheric_boundary, water_level_elevation=water_level_elevation)
    for name, value in (("initial_pressure_head", initial_pressure_head),
                        ("prescribed_pressure_head", prescribed_pressure_head),
                        ("inward_volumetric_flux", inward_volumetric_flux),
                        ("water_level_elevation", water_level_elevation)):
        pc.numpy_only(value, name, _MODULE)
    _not_offered(element_order, None)
    problem = _common(mesh, soil, gravity_direction, prescribed_pressure_head, inward_volumetric_flux,
                      free_drainage, seepage_face, None, "lumped", False, atmospheric_boundary,
                      water_level_elevation)
    if (not len(problem.fixed_heads) and not problem.seepage_tags and not problem.drainage
            and not problem.atmospheric and not problem.levels):
        raise ValueError("a steady solve needs a prescribed_pressure_head, seepage_face or free_drainage tag: "
                         "without one the head has no level")
    level_nodes = [problem.fixed_heads, problem.atm] + list(problem.seepage_nodes.values())
    level_nodes += [np.asarray(item[0]).ravel() for item in problem.drainage.values()]
    level_nodes += [np.asarray(v, dtype=int) for v in problem.level_nodes.values()]
    body_count = _refuse_bodies_without_level(problem, np.concatenate(level_nodes), "solve_steady_richards")
    head_tol = _positive(head_tolerance, "head_tolerance", _HEAD_TOLERANCE)
    res_tol = _positive(residual_tolerance, "residual_tolerance", None)
    limit = _count(iteration_limit, "iteration_limit", 1)
    steps = _count(continuation_steps, "continuation_steps", 1)
    passes = _count(seepage_passes, "seepage_passes", 1)
    data = problem.head_rows.values(None)
    held, _held_tags = problem.level_held(None)
    drainage_guess = None
    if initial_pressure_head is None:
        values = list(data.values()) + [v for n, v in held.items() if n not in data]
        drainage_guess, _mean = _drainage_guess(problem)
        if drainage_guess is not None:
            guess = drainage_guess.copy()
        else:
            guess = np.full(problem.N, float(np.mean(values)) if values else 0.0)
    else:
        guess = _initial_head(initial_pressure_head, problem.nodes)
    stepper = _Stepper(problem, True, head_tol, res_tol, limit, passes)
    fluxes, atmospheric = problem.fluxes, problem.atmospheric

    def attempt(guess, mapped):
        """The continuation from ``guess``: (h, R, st, given, drain_rates, iterations, passes); _Failure carries the
        failing step as ``step``."""
        h = guess.copy()
        st = problem.node_state(h, None)
        start_held = st["held"]
        total_its = total_passes = 0
        k = 0
        try:
            for k in range(1, steps + 1):
                s = k / steps
                problem.fluxes = {tag: (_scaled(v[0], s),) + v[1:] for tag, v in fluxes.items()}
                problem.atmospheric = {tag: (_scaled(v[0], s),) + v[1:] for tag, v in atmospheric.items()}
                heads = {row: guess[row] + s * (value - guess[row]) for row, value in data.items()}
                # held water-level nodes count as prescribed-head rows (2.9): ramped like them (amendment 1, 16.2 (4))
                st = _with(st, held={row: guess[row] + s * (value - guess[row]) for row, value in start_held.items()})
                h, R, _, st, its, npass, given, drain_rates = stepper.solve(h, None, None, None, st, heads, mapped)
                total_its += its
                total_passes += npass
        except _Failure as why:
            why.step = k
            raise
        finally:
            problem.fluxes, problem.atmospheric = fluxes, atmospheric
        return h, R, st, given, drain_rates, total_its, total_passes

    # the free-drainage start first; where Newton fails from it, the old default (0) once before refusing (review
    # E2: no case the old default solved may be lost)
    starts = [guess]
    if drainage_guess is not None:
        starts.append(np.full(problem.N, float(np.mean(values)) if values else 0.0))
    # from each start first with the near-saturation map, then without it, so that no case Newton in h solves is lost;
    # a refusal reports the attempts without it
    failures, done = [], None
    for start in starts:
        for mapped in (True, False) if problem.kink is not None else (False,):
            try:
                done = attempt(start, mapped)
                break
            except _Failure as why:
                if not mapped:
                    failures.append(why)
        if done is not None:
            h, R, st, given, drain_rates, total_its, total_passes = done
            break
    else:
        why = failures[0]
        air = _air_entry_hint(problem, getattr(why, "h", None), getattr(why, "update", None))
        tried = ""
        if len(failures) > 1:
            tried = (f"; the starts tried were the unit-gradient state and h = 0 (from h = 0: no converged solution at "
                     f"continuation step {failures[1].step} of {steps}: {failures[1]}); another start may still "
                     "converge: give initial_pressure_head, for example -1 m")
        raise RichardsConvergenceError(
            f"solve_steady_richards: no converged solution at continuation step {why.step} of {steps}: {why}"
            f"{_evaporation_hint(problem, why, limit)}{air}"
            f"{_outward_flux_hint(problem)}{_drainage_saturation_hint(problem, drainage_guess)}{tried}"
            f"{_bodies_hint(body_count, initial_pressure_head)}") from why
    rates, parts, seep_part = problem.rates(R, st, given, drain_rates)
    terms = list(rates.values())
    absolute = sum(abs(v) for v in terms)
    wc, sat, flux, front, ratio = _fields(problem, h)
    infiltration = problem.infiltration_heads(h)
    infiltration = {tag: infiltration.get(tag, np.nan) for tag in fluxes}
    seep_active = {}
    for tag, nodes in problem.seepage_nodes.items():
        seep_active[tag] = _frozen(st["active"][np.searchsorted(problem.seep, nodes)])
    parts = {tag: np.array(v, dtype=float) for tag, v in parts.items()}
    return SteadyRichardsResult(
        pressure_head=_frozen(h), water_content=_frozen(wc), saturation=_frozen(sat), darcy_flux=_frozen(flux),
        outward_flow_rate_per_depth=MappingProxyType(rates), stored_water_per_depth=problem.stored(h),
        balance_residual=float(math.fsum(terms) / absolute) if absolute > 0 else 0.0, iterations=int(total_its),
        seepage_passes=int(total_passes), seepage_active=MappingProxyType(seep_active),
        seepage_nodes=MappingProxyType({t: _frozen(v) for t, v in problem.seepage_nodes.items()}),
        max_flux_tag_head=MappingProxyType({tag: float(np.max(h[fluxes[tag][6]])) for tag in fluxes}),
        infiltration_head=MappingProxyType(infiltration), front_resolution=front, front_conductivity_ratio=ratio,
        warnings=_warnings(problem, infiltration, head_tol),
        seepage_outflow_rate_per_depth=MappingProxyType({t: float(v) for t, v in seep_part.items()}),
        **_atmospheric_fields(problem, st["state"], parts), **_level_fields(problem, st["held_tags"]))


def _scaled(fn, s):
    return lambda points, normals, t: s * fn(points, normals, t)


# the parts galerkin.richards_solute reuses (galerkin._richards_shared)
_shared.solve, _shared.common, _shared.flux_mean = _solve_richards, _common, _flux_mean
_shared.mapping, _shared.tags, _shared.required_positionals = _mapping, _tags, _required_positionals
_shared.theta, _shared.GAUSS_TIME = _theta, _GAUSS_TIME


#: The parts of this engine that galerkin.richards3d runs on its tetrahedral assembly (the 3D registration's "shared
#: code", gate NR): the soil laws, the input helpers, the nonlinear iteration with its stopping rule and switching,
#: and the refusal hints, as they are above. Not in __all__: an internal hand-over, not an API.
ENGINE_INTERNALS = SimpleNamespace(
    SOILS=_SOILS, HEAD_TOLERANCE=_HEAD_TOLERANCE, theta=_theta, capacity=_capacity, k_and_derivative=_k_and_derivative,
    head_of_conductivity=_head_of_conductivity, sampler=_sampler, flux_mean=_flux_mean, choice=_choice,
    positive=_positive, count=_count, initial_head=_initial_head, refuse_text_all=_refuse_text_all, Stepper=_Stepper,
    Failure=_Failure, air_entry_hint=_air_entry_hint, closed_body_hint=_closed_body_hint,
    outward_flux_hint=_outward_flux_hint, frozen=_frozen, scaled=_scaled,
    refuse_bodies_without_level=_refuse_bodies_without_level, bodies_hint=_bodies_hint,
    near_saturation_map=_near_saturation_map)
