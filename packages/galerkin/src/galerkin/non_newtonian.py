# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady flow of a generalized Newtonian (non-Newtonian) fluid on Taylor–Hood (P2 velocity, P1 pressure) triangles.

Solves, per metre of depth,

    rho (u . grad) u - div(2 mu(gamma, T) eps(u)) + grad p = f,     div u = 0,
    eps(u) = (grad u + grad u^T) / 2,     gamma = sqrt(2 eps(u):eps(u))   (the shear rate, 1/s),

on a conforming triangle mesh in metres, for the velocity u (m/s) and the pressure p (Pa). rho = 0 is creeping
(Stokes) flow. The boundary conditions, pressure gauge, element, the 6x6 Gauss–Duffy quadrature (36 points per
triangle) and the input checks are those of galerkin.stokes and galerkin.navier_stokes; the viscosity is evaluated
at the 36 quadrature points of each triangle. The viscosity laws are frozen records (``Newtonian``, ``PowerLaw``,
``Carreau``, ``CarreauYasuda``, ``Cross``, ``Bingham``, ``HerschelBulkley``), one per mesh region or one for the
whole mesh; Carreau, CarreauYasuda and Cross take an optional Arrhenius shift (``ArrheniusShift``) for a given
temperature field.

When every region is Newtonian the solve is galerkin.stokes (rho = 0) or galerkin.navier_stokes, unchanged.
Otherwise the coupled system is solved by Newton's method with the exact derivative of the viscosity,

    d/du [int 2 mu eps(u):eps(v)] [w] = int 2 mu eps(w):eps(v) + int (4 mu'(gamma) / gamma) (eps(u):eps(w)) (eps(u):eps(v)),

and the convection's Newton part, with a backtracking line search on the normalized residual; if Newton does not
converge, by continuation in the flow behaviour index n (from 1) and the Papanastasiou regularization time (from
1 / gamma_scale, gamma_scale the largest shear rate of the start solution). The tolerance is a normalized residual
of 1e-10; otherwise NonNewtonianConvergenceError carries the history. NumPy and SciPy only. Planar only: the
axisymmetric form is refused. See docs/packages/galerkin/non_newtonian.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass, replace
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from . import _navier_stokes_common as _ns_common
from . import _stokes_common as _stokes
from . import navier_stokes as _navier_stokes
from . import stokes as _stokes_solver
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_index
from .mesh import Mesh
from ._public import ResultSurface, refuse_text

__all__ = ["ArrheniusShift", "Bingham", "Carreau", "CarreauYasuda", "Cross", "HerschelBulkley", "Newtonian",
           "NonNewtonianConvergenceError", "NonNewtonianFlowResult", "PowerLaw", "solve_non_newtonian_flow"]

_TOLERANCE = 1e-10              # normalized residual
_NEWTON_STEPS = 30              # at most, per continuation stage
_STAGNATION = (5, 0.9)          # this many consecutive steps each reducing the residual by less than this factor
_LINE_SEARCH = 10               # at most this many step halvings
_ARMIJO = 1e-4                  # a step s is accepted when the residual falls by the factor (1 - _ARMIJO s)
_INDEX_STAGES = 8               # continuation in n: equal steps from 1
_START_CAP = 1e3                # Bingham start viscosity mu_p + tau_y m_r is capped at this multiple of mu_p
_LINE_SEARCH_ON = True          # the two switches exist for the registered injection j7; always on otherwise
_CONTINUATION_ON = True
_TANGENT_ON = True              # the viscosity-derivative part of the Newton matrix (injection j1)
_SERIES = 1e-3                  # Papanastasiou: below this m_r gamma the factor (1 - exp(-x)) / x uses its series


class NonNewtonianConvergenceError(RuntimeError):
    """Newton's method (with line search and continuation) did not converge; ``history`` holds the normalized
    residual after every Newton step, in order, and ``stages`` the continuation stages tried (a label each)."""

    def __init__(self, message, history, stages):
        super().__init__(message)
        self.history = tuple(float(r) for r in history)
        self.stages = tuple(stages)


# -- laws ------------------------------------------------------------------------------------------

def _positive(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.non_newtonian takes NumPy values only")
    refuse_text(name, value)
    v = finite_scalar(value, name)
    if not v > 0:
        raise ValueError(f"{name} must be a finite real scalar > 0")
    return v


def _nonnegative(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.non_newtonian takes NumPy values only")
    refuse_text(name, value)
    v = finite_scalar(value, name)
    if not v >= 0:
        raise ValueError(f"{name} must be a finite real scalar >= 0")
    return v


def _papanastasiou(gamma, yield_stress, regularization_time):
    """tau_y (1 - exp(-m gamma)) / gamma and its derivative in gamma, with the limits at gamma = 0."""
    x = regularization_time * gamma
    small = x < _SERIES
    xs = np.where(small, x, 0.0)
    xl = np.where(small, 1.0, x)
    # f(x) = (1 - e^-x) / x and f'(x), the series below _SERIES (truncation below 1e-14 relative)
    f = np.where(small, 1 - xs / 2 + xs ** 2 / 6 - xs ** 3 / 24, -np.expm1(-xl) / xl)
    fp = np.where(small, -0.5 + xs / 3 - xs ** 2 / 8 + xs ** 3 / 30,
                  (xl * np.exp(-xl) + np.expm1(-xl)) / xl ** 2)
    return yield_stress * regularization_time * f, yield_stress * regularization_time ** 2 * fp


def _clipped_power(gamma, mu_r, gamma_r, n, mu_min, mu_max):
    """clip(mu_r (gamma / gamma_r)^(n - 1), mu_min, mu_max) and its derivative (that of the active branch; at the
    kink itself the unclipped branch's)."""
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        raw = mu_r * (gamma / gamma_r) ** (n - 1)
        if n == 1:
            raw = np.full_like(gamma, mu_r)
        d_raw = np.where(gamma > 0, (n - 1) * raw / np.where(gamma > 0, gamma, 1.0), 0.0)
    over, under = raw > mu_max, raw < mu_min
    mu = np.where(over, mu_max, np.where(under, mu_min, raw))
    return mu, np.where(over | under, 0.0, d_raw)


@dataclass(frozen=True, kw_only=True)
class ArrheniusShift:
    """Time–temperature superposition: a_T = exp(E/R (1/T - 1/T_ref)), mu(gamma, T) = a_T mu(a_T gamma).

    activation_temperature: E/R in K (>= 0). reference_temperature: T_ref in K (> 0)."""
    activation_temperature: float
    reference_temperature: float

    def __post_init__(self):
        object.__setattr__(self, "activation_temperature",
                           _nonnegative(self.activation_temperature, "activation_temperature"))
        object.__setattr__(self, "reference_temperature",
                           _positive(self.reference_temperature, "reference_temperature"))

    def _factor(self, temperature):
        return np.exp(self.activation_temperature * (1.0 / temperature - 1.0 / self.reference_temperature))


def _shifted(law, gamma, temperature):
    """mu and dmu/dgamma of a law with an optional Arrhenius shift (the law's own _base gives the unshifted pair)."""
    if law.arrhenius is None:
        return law._base(gamma)
    a = law.arrhenius._factor(temperature)
    mu, d = law._base(a * gamma)
    return a * mu, a * a * d


@dataclass(frozen=True, kw_only=True)
class Newtonian:
    """mu = dynamic_viscosity (Pa s, > 0)."""
    dynamic_viscosity: float

    def __post_init__(self):
        object.__setattr__(self, "dynamic_viscosity", _positive(self.dynamic_viscosity, "dynamic_viscosity"))

    arrhenius = None
    _yield_stress = None

    def _base(self, gamma):
        return np.full_like(gamma, self.dynamic_viscosity), np.zeros_like(gamma)

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        return self.dynamic_viscosity

    def _stages(self, gamma_scale):
        return [self]


@dataclass(frozen=True, kw_only=True)
class PowerLaw:
    """mu = clip(mu_r (gamma / gamma_r)^(n - 1), mu_min, mu_max).

    reference_dynamic_viscosity: mu_r (Pa s) at the reference_shear_rate gamma_r (1/s); the consistency index K of
    tau = K gamma^n (unit Pa s^n) is mu_r gamma_r^(1 - n), so with gamma_r = 1 1/s mu_r equals K numerically.
    flow_behavior_index: n > 0. minimum_dynamic_viscosity, maximum_dynamic_viscosity: the limits (Pa s, both
    required, 0 < min < max)."""
    reference_dynamic_viscosity: float
    reference_shear_rate: float
    flow_behavior_index: float
    minimum_dynamic_viscosity: float
    maximum_dynamic_viscosity: float

    arrhenius = None
    _yield_stress = None

    def __post_init__(self):
        for name in ("reference_dynamic_viscosity", "reference_shear_rate", "flow_behavior_index",
                     "minimum_dynamic_viscosity", "maximum_dynamic_viscosity"):
            object.__setattr__(self, name, _positive(getattr(self, name), name))
        if not self.minimum_dynamic_viscosity < self.maximum_dynamic_viscosity:
            raise ValueError("minimum_dynamic_viscosity must be < maximum_dynamic_viscosity")

    def _base(self, gamma):
        return _clipped_power(gamma, self.reference_dynamic_viscosity, self.reference_shear_rate,
                              self.flow_behavior_index, self.minimum_dynamic_viscosity, self.maximum_dynamic_viscosity)

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        return min(max(self.reference_dynamic_viscosity, self.minimum_dynamic_viscosity),
                   self.maximum_dynamic_viscosity)

    def _stages(self, gamma_scale):
        n = self.flow_behavior_index
        return [replace(self, flow_behavior_index=1 + (n - 1) * k / _INDEX_STAGES) for k in range(1, _INDEX_STAGES + 1)]


def _check_family(law, names):
    for name in names:
        object.__setattr__(law, name, _positive(getattr(law, name), name))
    object.__setattr__(law, "infinite_shear_viscosity",
                       _nonnegative(law.infinite_shear_viscosity, "infinite_shear_viscosity"))
    if law.infinite_shear_viscosity > law.zero_shear_viscosity:
        raise ValueError("infinite_shear_viscosity must be <= zero_shear_viscosity")
    if law.arrhenius is not None and not isinstance(law.arrhenius, ArrheniusShift):
        raise ValueError("arrhenius must be None or an ArrheniusShift")


@dataclass(frozen=True, kw_only=True)
class Carreau:
    """mu = mu_inf + (mu_0 - mu_inf) (1 + (lambda gamma)^2)^((n - 1) / 2).

    zero_shear_viscosity mu_0 >= infinite_shear_viscosity mu_inf >= 0 (Pa s); time_constant lambda (s, > 0);
    flow_behavior_index n > 0; arrhenius: None or an ArrheniusShift."""
    zero_shear_viscosity: float
    infinite_shear_viscosity: float
    time_constant: float
    flow_behavior_index: float
    arrhenius: ArrheniusShift = None

    _yield_stress = None

    def __post_init__(self):
        _check_family(self, ("zero_shear_viscosity", "time_constant", "flow_behavior_index"))

    def _base(self, gamma):
        lam, n = self.time_constant, self.flow_behavior_index
        span = self.zero_shear_viscosity - self.infinite_shear_viscosity
        s = 1 + (lam * gamma) ** 2
        return (self.infinite_shear_viscosity + span * s ** ((n - 1) / 2),
                span * (n - 1) * lam * lam * gamma * s ** ((n - 3) / 2))

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        return self.zero_shear_viscosity

    def _stages(self, gamma_scale):
        n = self.flow_behavior_index
        return [replace(self, flow_behavior_index=1 + (n - 1) * k / _INDEX_STAGES) for k in range(1, _INDEX_STAGES + 1)]


@dataclass(frozen=True, kw_only=True)
class CarreauYasuda:
    """mu = mu_inf + (mu_0 - mu_inf) (1 + (lambda gamma)^a)^((n - 1) / a).

    As Carreau, plus transition_exponent a > 0 (a = 2 is Carreau)."""
    zero_shear_viscosity: float
    infinite_shear_viscosity: float
    time_constant: float
    flow_behavior_index: float
    transition_exponent: float
    arrhenius: ArrheniusShift = None

    _yield_stress = None

    def __post_init__(self):
        _check_family(self, ("zero_shear_viscosity", "time_constant", "flow_behavior_index", "transition_exponent"))

    def _base(self, gamma):
        lam, n, a = self.time_constant, self.flow_behavior_index, self.transition_exponent
        span = self.zero_shear_viscosity - self.infinite_shear_viscosity
        lg = lam * gamma
        s = 1 + lg ** a
        with np.errstate(divide="ignore", invalid="ignore"):
            d = np.where(gamma > 0, span * (n - 1) * lam * np.where(gamma > 0, lg, 1.0) ** (a - 1)
                         * s ** ((n - 1 - a) / a), 0.0)
        return self.infinite_shear_viscosity + span * s ** ((n - 1) / a), d

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        return self.zero_shear_viscosity

    def _stages(self, gamma_scale):
        n = self.flow_behavior_index
        return [replace(self, flow_behavior_index=1 + (n - 1) * k / _INDEX_STAGES) for k in range(1, _INDEX_STAGES + 1)]


@dataclass(frozen=True, kw_only=True)
class Cross:
    """mu = mu_inf + (mu_0 - mu_inf) / (1 + (lambda gamma)^m).

    zero_shear_viscosity, infinite_shear_viscosity, time_constant as Carreau; rate_exponent m > 0."""
    zero_shear_viscosity: float
    infinite_shear_viscosity: float
    time_constant: float
    rate_exponent: float
    arrhenius: ArrheniusShift = None

    _yield_stress = None

    def __post_init__(self):
        _check_family(self, ("zero_shear_viscosity", "time_constant", "rate_exponent"))

    def _base(self, gamma):
        lam, m = self.time_constant, self.rate_exponent
        span = self.zero_shear_viscosity - self.infinite_shear_viscosity
        lg = lam * gamma
        s = 1 + lg ** m
        with np.errstate(divide="ignore", invalid="ignore"):
            d = np.where(gamma > 0, -span * m * lam * np.where(gamma > 0, lg, 1.0) ** (m - 1) / s ** 2, 0.0)
        return self.infinite_shear_viscosity + span / s, d

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        return self.zero_shear_viscosity

    def _stages(self, gamma_scale):
        return [self]


def _regularization_stages(law, gamma_scale):
    """m_r from 1 / gamma_scale up by factors of 10, then the target."""
    target = law.regularization_time
    out, m = [], 1.0 / gamma_scale if gamma_scale > 0 else target
    while m < target:
        out.append(replace(law, regularization_time=m))
        m *= 10.0
    out.append(law)
    return out


@dataclass(frozen=True, kw_only=True)
class Bingham:
    """Papanastasiou-regularized Bingham plastic: mu = mu_p + tau_y (1 - exp(-m_r gamma)) / gamma
    (mu_p + tau_y m_r at gamma = 0).

    plastic_viscosity mu_p (Pa s, > 0); yield_stress tau_y (Pa, > 0); regularization_time m_r (s, > 0)."""
    plastic_viscosity: float
    yield_stress: float
    regularization_time: float

    arrhenius = None

    def __post_init__(self):
        for name in ("plastic_viscosity", "yield_stress", "regularization_time"):
            object.__setattr__(self, name, _positive(getattr(self, name), name))

    @property
    def _yield_stress(self):
        return self.yield_stress

    def _base(self, gamma):
        mu, d = _papanastasiou(gamma, self.yield_stress, self.regularization_time)
        return self.plastic_viscosity + mu, d

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        return min(self.plastic_viscosity + self.yield_stress * self.regularization_time,
                   _START_CAP * self.plastic_viscosity)

    def _stages(self, gamma_scale):
        return _regularization_stages(self, gamma_scale)


@dataclass(frozen=True, kw_only=True)
class HerschelBulkley:
    """Papanastasiou-regularized Herschel–Bulkley fluid:
    mu = clip(mu_r (gamma / gamma_r)^(n - 1), mu_min, mu_max) + tau_y (1 - exp(-m_r gamma)) / gamma.

    The PowerLaw parameters, plus yield_stress tau_y (Pa, > 0) and regularization_time m_r (s, > 0)."""
    reference_dynamic_viscosity: float
    reference_shear_rate: float
    flow_behavior_index: float
    minimum_dynamic_viscosity: float
    maximum_dynamic_viscosity: float
    yield_stress: float
    regularization_time: float

    arrhenius = None

    def __post_init__(self):
        for name in ("reference_dynamic_viscosity", "reference_shear_rate", "flow_behavior_index",
                     "minimum_dynamic_viscosity", "maximum_dynamic_viscosity", "yield_stress", "regularization_time"):
            object.__setattr__(self, name, _positive(getattr(self, name), name))
        if not self.minimum_dynamic_viscosity < self.maximum_dynamic_viscosity:
            raise ValueError("minimum_dynamic_viscosity must be < maximum_dynamic_viscosity")

    @property
    def _yield_stress(self):
        return self.yield_stress

    def _base(self, gamma):
        mu, d = _clipped_power(gamma, self.reference_dynamic_viscosity, self.reference_shear_rate,
                               self.flow_behavior_index, self.minimum_dynamic_viscosity, self.maximum_dynamic_viscosity)
        mu2, d2 = _papanastasiou(gamma, self.yield_stress, self.regularization_time)
        return mu + mu2, d + d2

    def _viscosity(self, gamma, temperature=None):
        return _shifted(self, gamma, temperature)

    def _start_viscosity(self):
        power = min(max(self.reference_dynamic_viscosity, self.minimum_dynamic_viscosity),
                    self.maximum_dynamic_viscosity)
        return min(power + self.yield_stress * self.regularization_time, _START_CAP * power)

    def _stages(self, gamma_scale):
        n = self.flow_behavior_index
        out = [replace(self, flow_behavior_index=1 + (n - 1) * k / _INDEX_STAGES) for k in range(1, _INDEX_STAGES + 1)]
        return out[:-1] + _regularization_stages(self, gamma_scale)


_LAWS = (Newtonian, PowerLaw, Carreau, CarreauYasuda, Cross, Bingham, HerschelBulkley)


# -- result ----------------------------------------------------------------------------------------

@dataclass(frozen=True)
class NonNewtonianFlowResult(ResultSurface):
    """A steady generalized Newtonian flow, per metre of depth.

    Fields: velocity (N + E, 2) m/s at the P2 degrees of freedom (the nodes, then the midpoints of ``edges``);
    edges (E, 2); pressure (N,) Pa at the nodes; quadrature_points (T, 36, 2) m, the 36 points of each triangle
    at which the following are given: shear_rate (T, 36) 1/s, gamma = sqrt(2 eps:eps); dynamic_viscosity (T, 36)
    Pa s, mu(gamma, T); equivalent_stress (T, 36) Pa, mu gamma; yielded (T, 36) bool, equivalent_stress > tau_y
    where the region's law has a yield stress and True elsewhere, or None when no law has one;
    volumetric_flow_rate_per_depth {tag: m^2/s} and wall_shear_stress {tag: (E_tag,) Pa} as in
    galerkin.stokes.StokesResult (the wall viscosity taken at the edge midpoint from the owning triangle);
    viscous_dissipation_per_depth W/m, int mu gamma^2; newton_residuals, the normalized residual after every
    Newton step of every stage (empty when the Newtonian path ran); iteration_count, their number; continuation,
    the labels of the stages solved. Arrays are read-only.
    """
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    quadrature_points: np.ndarray
    shear_rate: np.ndarray
    dynamic_viscosity: np.ndarray
    equivalent_stress: np.ndarray
    yielded: object
    volumetric_flow_rate_per_depth: dict
    wall_shear_stress: dict
    viscous_dissipation_per_depth: float
    newton_residuals: tuple
    iteration_count: int
    continuation: tuple

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and powers"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "shear_rate": "1/s",
        "dynamic_viscosity": "Pa s", "equivalent_stress": "Pa", "volumetric_flow_rate_per_depth": "m^2/s",
        "wall_shear_stress": "Pa", "viscous_dissipation_per_depth": "W/m", "iteration_count": "1"})


# -- the problem -----------------------------------------------------------------------------------

def _laws_per_element(mesh, viscosity_model):
    """(laws, element law index (T,)): one law, or a region table of laws."""
    if isinstance(viscosity_model, _LAWS):
        return [viscosity_model], np.zeros(len(mesh.triangles), dtype=int)
    if isinstance(viscosity_model, Mapping):
        regions, names = region_index(mesh)
        unknown = [k for k in viscosity_model if k not in names]
        missing = [n for n in names if n not in viscosity_model]
        if unknown or missing:
            raise ValueError(f"viscosity_model regions must match mesh.region_names exactly; missing {missing}, "
                             f"unknown {unknown}")
        laws = [viscosity_model[n] for n in names]
        for n, law in zip(names, laws):
            if not isinstance(law, _LAWS):
                raise ValueError(f"viscosity_model[{n!r}] must be one of Newtonian, PowerLaw, Carreau, CarreauYasuda, "
                                 "Cross, Bingham, HerschelBulkley")
        return laws, np.asarray(regions, dtype=int)
    raise ValueError("viscosity_model must be a viscosity law (Newtonian, PowerLaw, Carreau, CarreauYasuda, Cross, "
                     "Bingham, HerschelBulkley) or a {region name: law} table")


class _Problem(_ns_common.NavierStokes):
    """The Navier–Stokes system with the viscous block assembled at the quadrature points."""

    def __init__(self, mesh, density, laws, law_index, temperature, prescribed, traction, force):
        start = np.array([law._start_viscosity() for law in laws])[law_index]
        self.laws, self.law_index = list(laws), law_index
        super().__init__(mesh, density, 1.0, prescribed, traction, force, False)
        self.mu = start.copy()               # per element, for the start solution's A (rebuilt below)
        self.temperature = temperature       # (T, Q) K or None
        cells, n2 = self.space.cells, self.n2
        self._rows = [(np.repeat(cells, 6, axis=1) + c * n2).ravel() for c in range(2)]
        self._cols = [(np.tile(cells, (1, 6)) + d * n2).ravel() for d in range(2)]

    # kinematics
    def strain(self, u):
        """eps (T, Q, 2, 2) and gamma (T, Q)."""
        _w, grad = self._fields(u)
        eps = 0.5 * (grad + np.swapaxes(grad, -1, -2))
        gamma = np.sqrt(2.0 * np.einsum("tqab,tqab->tq", eps, eps))
        return eps, gamma

    def viscosity(self, gamma, laws=None):
        """mu and dmu/dgamma (T, Q) of the given laws (default: the target laws)."""
        laws = self.laws if laws is None else laws
        mu, d = np.empty_like(gamma), np.empty_like(gamma)
        for k, law in enumerate(laws):
            sel = self.law_index == k
            if not np.any(sel):
                continue
            temp = None if self.temperature is None else self.temperature[sel]
            mu[sel], d[sel] = law._viscosity(gamma[sel], temp)
        return mu, d

    def _blocks_matrix(self, blocks):
        rows, cols, vals = [], [], []
        for (c, d), block in blocks.items():
            rows.append(self._rows[c])
            cols.append(self._cols[d])
            vals.append(block.ravel())
        n_u = 2 * self.n2
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (n_u, n_u))

    def viscous_matrix(self, mu):
        """A(mu) with mu (T, Q) at the quadrature points: int 2 mu eps(u):eps(v)."""
        wm = self.weights * mu
        gg = np.einsum("tq,tqid,tqjd->tij", wm, self.gradients, self.gradients)
        blocks = {}
        for c in range(2):
            for d in range(2):
                cross = np.einsum("tq,tqi,tqj->tij", wm, self.gradients[..., d], self.gradients[..., c])
                blocks[c, d] = (gg + cross) if c == d else cross
        return self._blocks_matrix(blocks)

    def tangent_matrix(self, eps, gamma, dmu):
        """int (4 mu' / gamma) (eps(u):eps(w)) (eps(u):eps(v)); 0 where gamma = 0."""
        with np.errstate(divide="ignore", invalid="ignore"):
            coef = np.where(gamma > 0, 4.0 * dmu / np.where(gamma > 0, gamma, 1.0), 0.0) * self.weights
        s = np.einsum("tqcb,tqib->tqic", eps, self.gradients)             # eps(u) : eps(N_i e_c)
        return self._blocks_matrix({(c, d): np.einsum("tq,tqi,tqj->tij", coef, s[..., c], s[..., d])
                                    for c in range(2) for d in range(2)})


def _temperature_points(temperature, points, laws):
    shifted = any(getattr(law, "arrhenius", None) is not None for law in laws)
    if temperature is None:
        if shifted:
            raise ValueError("temperature is required: a viscosity law carries an Arrhenius shift")
        return None
    if not shifted:
        raise ValueError("temperature is given but no viscosity law carries an Arrhenius shift")
    if not callable(temperature) and not is_live(temperature) and not isinstance(temperature, str) \
            and np.ndim(temperature) != 0:
        raise ValueError("temperature must be a positive constant (K) or a callback (x, y) -> T evaluated at the "
                         "points it is given; arrays of values are not accepted (their layout would be ambiguous)")
    raw = temperature(points[..., 0], points[..., 1]) if callable(temperature) else temperature
    if is_live(raw):
        raise TypeError("temperature: galerkin.non_newtonian takes NumPy values only")
    refuse_text("temperature", raw)
    array = np.asarray(raw)
    if array.dtype.kind not in "iuf":
        raise ValueError("temperature must be real (K)")
    array = np.broadcast_to(array.astype(float), points.shape[:-1]).copy()
    if not np.all(np.isfinite(array)) or np.any(array <= 0):
        raise ValueError("temperature must be finite and > 0 (K)")
    return array


def _residual(problem, mu_A, u, pressure, multiplier, gauge, free):
    """The normalized residual: each part (momentum at the free velocity dofs, continuity, gauge) divided by its own
    scale, the largest ratio. One common bound would mix N/m with m^2/s and make the stop depend on the unit scale."""
    C = problem.oseen(u)
    momentum = mu_A @ u + C @ u + problem.B.T @ pressure - problem.load
    scale = abs(mu_A) @ np.abs(u) + abs(C) @ np.abs(u) + abs(problem.B.T) @ np.abs(pressure) + np.abs(problem.load)
    parts = [momentum[free], problem.B @ u + (multiplier * problem.mean if gauge else 0.0)]
    scales = [scale[free], abs(problem.B) @ np.abs(u) + (abs(multiplier) * problem.mean if gauge else 0.0)]
    if gauge:
        parts.append(np.array([problem.mean @ pressure]))
        scales.append(np.array([problem.mean @ np.abs(pressure)]))
    return max((float(np.max(np.abs(r))) / max(float(np.max(s)), np.finfo(float).tiny) if len(r) else 0.0)
               for r, s in zip(parts, scales))


def _newton(problem, laws, state, gauge, free, history):
    """Newton with line search for the given laws from ``state`` = (u, p, multiplier); returns the converged state
    or None (history extended either way)."""
    u, pressure, multiplier = state

    def evaluate(u_, p_, m_):
        _eps, gamma_ = problem.strain(u_)
        mu_, _d = problem.viscosity(gamma_, laws)
        return _residual(problem, problem.viscous_matrix(mu_), u_, p_, m_, gauge, free)

    r = evaluate(u, pressure, multiplier)
    if r <= _TOLERANCE:
        return u, pressure, multiplier
    slow = 0
    for _ in range(_NEWTON_STEPS):
        eps, gamma = problem.strain(u)
        mu, dmu = problem.viscosity(gamma, laws)
        A = problem.viscous_matrix(mu)
        C = problem.oseen(u)
        J = A + C + problem.newton_part(u)
        if _TANGENT_ON:
            J = J + problem.tangent_matrix(eps, gamma, dmu)
        load = problem.load - (A @ u + C @ u) + J @ u
        try:
            u_new, p_new, m_new, _reaction = problem.solve(J, load)
        except ValueError:
            return None
        step, accepted = 1.0, False
        for _halving in range(_LINE_SEARCH + 1):
            u_t = u + step * (u_new - u)
            p_t = pressure + step * (p_new - pressure)
            m_t = multiplier + step * (m_new - multiplier)
            r_t = evaluate(u_t, p_t, m_t)
            if np.isfinite(r_t) and (r_t <= (1 - _ARMIJO * step) * r or not _LINE_SEARCH_ON):
                accepted = True
                break
            step *= 0.5
        if not accepted:
            history.append(r_t if np.isfinite(r_t) else np.inf)
            return None
        u, pressure, multiplier = u_t, p_t, m_t
        history.append(r_t)
        slow = slow + 1 if r_t > _STAGNATION[1] * r else 0
        r = r_t
        if r <= _TOLERANCE:
            return u, pressure, multiplier
        if slow >= _STAGNATION[0]:
            return None
    return None


def _label(law):
    name = type(law).__name__
    parts = [f"n={law.flow_behavior_index:.6g}"] if hasattr(law, "flow_behavior_index") else []
    if hasattr(law, "regularization_time"):
        parts.append(f"m_r={law.regularization_time:.6g} s")
    return f"{name}({', '.join(parts)})"


def _start(problem, initial_velocity, mass_density):
    """The start state (u, p, multiplier): the Newtonian solve with the start viscosities, or the given velocity."""
    if initial_velocity is not None:
        start = np.asarray(initial_velocity, dtype=float)
        if start.shape != (problem.n2, 2) or not np.all(np.isfinite(start)):
            raise ValueError(f"initial_velocity must be a finite ({problem.n2}, 2) array at the P2 degrees of freedom "
                             "(the nodes, then the edge midpoints), as NonNewtonianFlowResult.velocity")
        u = np.concatenate([start[:, 0], start[:, 1]])
        if len(problem.fixed):
            values = np.array([problem.held[d] for d in problem.fixed.tolist()])
            u[problem.fixed], u[problem.fixed + problem.n2] = values[:, 0], values[:, 1]
        return u, np.zeros(problem.n1), 0.0
    A0 = problem.viscous_matrix(np.broadcast_to(problem.mu[:, None], problem.weights.shape))
    u, pressure, multiplier, _reaction = problem.solve(A0)
    return u, pressure, multiplier


def _wall_shear(problem, u, edges, listed):
    """(-sigma n) . t at each edge midpoint, with the viscosity at that point (the owning triangle's gradient)."""
    from . import _electrostatics_p2 as _p2
    dofs, _values, _pts, _length, normal = problem._edge_basis(edges)
    owner = {}
    for k, tri in enumerate(problem.t.tolist()):
        for x, y in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner[(x, y)] = k
    grad, _area, _bary, _w, _pts2 = _p2.affine_geometry(problem.mesh)
    out = []
    for (a, b), n in zip(edges.tolist(), normal):
        k = owner[(a, b)]
        tri = problem.t[k].tolist()
        bary = np.zeros((1, 3))
        bary[0, tri.index(a)] = bary[0, tri.index(b)] = 0.5
        g = _p2.basis_gradients(grad[k:k + 1], bary)[0, 0]
        cell = problem.space.cells[k]
        du = np.stack([g.T @ u[cell + c * problem.n2] for c in range(2)])
        strain = 0.5 * (du + du.T)
        gamma = np.array([np.sqrt(2.0 * np.sum(strain * strain))])
        law = problem.laws[problem.law_index[k]]
        temp = None
        if problem.temperature is not None:
            mid = 0.5 * (problem.mesh.nodes[a] + problem.mesh.nodes[b])
            temp = _temperature_points(problem.temperature_input, mid[None, None, :], problem.laws)[0]
        mu = float(law._viscosity(gamma, temp)[0][0])
        s = np.array([-n[1], n[0]])
        out.append(-2 * mu * s @ strain @ n)
    out = np.array(out)
    return out * np.where(np.asarray(listed)[:, 0] == edges[:, 0], 1.0, -1.0)


def _solve(mesh, *, viscosity_model, mass_density, prescribed_velocity=None, traction=None,
           body_force_density=None, temperature=None, initial_velocity=None, element_order=2,
           coordinate_system="cartesian"):
    """(problem, velocity, pressure, multiplier, history, stages, newtonian) for the tests; problem.A is the viscous
    matrix of the solution."""
    _stokes.refuse(mass_density=mass_density, prescribed_velocity=prescribed_velocity, traction=traction,
                   body_force_density=body_force_density, initial_velocity=initial_velocity, temperature=temperature)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    if coordinate_system != "cartesian":
        if coordinate_system == "axisymmetric":
            raise ValueError("coordinate_system='axisymmetric' is not offered for non-Newtonian flow in this version: "
                             "the hoop term's own quadrature rule would need the viscosity and its derivative there, "
                             "with their own checks; use 'cartesian'")
        raise ValueError("coordinate_system must be 'cartesian'")
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    laws, law_index = _laws_per_element(mesh, viscosity_model)
    if all(isinstance(law, Newtonian) for law in laws):
        if temperature is not None:
            raise ValueError("temperature is given but no viscosity law carries an Arrhenius shift")
        if isinstance(viscosity_model, Mapping):
            mu = {name: law.dynamic_viscosity for name, law in viscosity_model.items()}
        else:
            mu = viscosity_model.dynamic_viscosity
        return _newtonian(mesh, mu, laws, law_index, mass_density, prescribed_velocity, traction, body_force_density,
                          initial_velocity)
    problem = _Problem(mesh, mass_density, laws, law_index, None, prescribed_velocity, traction, body_force_density)
    problem.temperature = _temperature_points(temperature, problem.points, laws)
    if problem.temperature is not None:          # a shifted law starts from a_T mu_start at the element's mean T
        mean_t = problem.temperature.mean(axis=1)
        for k, law in enumerate(laws):
            sel = law_index == k
            if law.arrhenius is not None and np.any(sel):
                problem.mu[sel] = law.arrhenius._factor(mean_t[sel]) * law._start_viscosity()
    problem.temperature_input = temperature
    n_u = 2 * problem.n2
    fixed = np.concatenate([problem.fixed, problem.fixed + problem.n2])
    free = np.setdiff1d(np.arange(n_u), fixed)
    gauge = problem.enclosed()
    state = _start(problem, initial_velocity, mass_density)
    history, tried = [], []
    _eps, gamma0 = problem.strain(state[0])
    gamma_scale = float(np.max(gamma0)) if gamma0.size else 0.0
    tried.append("start: " + ", ".join(_label(law) for law in laws))
    result = _newton(problem, laws, state, gauge, free, history)
    stages_done = ["target"]
    if result is None and _CONTINUATION_ON:
        paths = [law._stages(gamma_scale) for law in laws]
        count = max(len(p) for p in paths)
        result, stages_done = state, []
        for k in range(count):
            stage = [p[min(k, len(p) - 1)] for p in paths]
            label = "; ".join(_label(law) for law in stage)
            tried.append(label)
            result = _newton(problem, stage, result, gauge, free, history)
            if result is None:
                break
            stages_done.append(label)
    if result is None:
        last = history[-1] if history else float("nan")
        raise NonNewtonianConvergenceError(
            f"no convergence to the normalized residual {_TOLERANCE:g} (last {last:.3e}) by Newton with line search "
            f"and continuation; stages tried: {tried}", history, tried)
    u, pressure, multiplier = result
    _eps, gamma = problem.strain(u)
    mu, _d = problem.viscosity(gamma)
    problem.A = problem.viscous_matrix(mu)
    return problem, u, pressure, multiplier, history, tuple(stages_done), False


def _newtonian(mesh, mu, laws, law_index, mass_density, prescribed, traction, force, initial_velocity):
    """The Newtonian path: galerkin.stokes (rho = 0 and no initial velocity) or galerkin.navier_stokes, unchanged."""
    rho_zero = not isinstance(mass_density, Mapping) and finite_scalar(mass_density, "mass_density") == 0.0
    if rho_zero and initial_velocity is None:
        problem, u, pressure, multiplier, _reaction = _stokes_solver._solve(
            mesh, dynamic_viscosity=mu, prescribed_velocity=prescribed, traction=traction, body_force_density=force)
        history = []
    else:
        problem, u, pressure, multiplier, _reaction, history = _navier_stokes._solve(
            mesh, mass_density=mass_density, dynamic_viscosity=mu, prescribed_velocity=prescribed, traction=traction,
            body_force_density=force, initial_velocity=initial_velocity)
    problem.laws, problem.law_index, problem.temperature = list(laws), law_index, None
    return problem, u, pressure, multiplier, list(history), (), True


def solve_non_newtonian_flow(mesh, *, viscosity_model, mass_density, prescribed_velocity=None, traction=None,
                             body_force_density=None, temperature=None, initial_velocity=None, element_order=2,
                             coordinate_system="cartesian"):
    """Solve 2D steady flow of a generalized Newtonian fluid on Taylor–Hood triangles; returns a
    NonNewtonianFlowResult.

    viscosity_model: a law (Newtonian, PowerLaw, Carreau, CarreauYasuda, Cross, Bingham, HerschelBulkley) or a
        {region name: law} table with exactly the mesh's region names.
    mass_density: rho in kg/m^3, a real scalar >= 0 or an exact region table (0: creeping flow).
    prescribed_velocity, traction, body_force_density, element_order: as in galerkin.stokes.solve_stokes.
    temperature: T in K at the quadrature points, a positive constant or a callback (x, y) -> (...,); required
        when, and only when, a law carries an ArrheniusShift.
    initial_velocity: None (start from the Newtonian solve with each law's start viscosity) or a (N + E, 2) array
        at the P2 degrees of freedom, as NonNewtonianFlowResult.velocity.
    coordinate_system: "cartesian" (planar, per metre of depth) only; "axisymmetric" is refused in this version.

    Raises NonNewtonianConvergenceError when Newton, line search and continuation do not reach a normalized
    residual of 1e-10.
    """
    problem, u, pressure, _multiplier, history, stages, newtonian = _solve(
        mesh, viscosity_model=viscosity_model, mass_density=mass_density, prescribed_velocity=prescribed_velocity,
        traction=traction, body_force_density=body_force_density, temperature=temperature,
        initial_velocity=initial_velocity, element_order=element_order, coordinate_system=coordinate_system)
    n2 = problem.n2
    if newtonian:
        flow, shear = _stokes.boundary_summaries(problem, mesh, u)
        _w, grad = _ns_common.NavierStokes._fields(problem, u)
        eps = 0.5 * (grad + np.swapaxes(grad, -1, -2))
        gamma = np.sqrt(2.0 * np.einsum("tqab,tqab->tq", eps, eps))
        mu = np.broadcast_to(problem.mu[:, None], gamma.shape).copy()
    else:
        flow = {}
        shear = {}
        for tag in mesh.boundary_edges:
            edges = problem.tag_edges(tag, "boundary_edges")
            if len(edges):
                flow[tag] = problem.boundary_flux(u, edges)
                listed = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
                shear[tag] = readonly_copy(_wall_shear(problem, u, edges, listed))
        _eps, gamma = problem.strain(u)
        mu, _d = problem.viscosity(gamma)
    stress = mu * gamma
    yield_laws = [getattr(law, "_yield_stress", None) for law in problem.laws]
    if any(v is not None for v in yield_laws):
        tau_y = np.array([np.inf if v is None else v for v in yield_laws])[problem.law_index]
        yielded = readonly_copy(np.where(np.isfinite(tau_y)[:, None], stress > tau_y[:, None], True))
    else:
        yielded = None
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    return NonNewtonianFlowResult(
        snapshot, readonly_copy(np.stack([u[:n2], u[n2:]], axis=1)), readonly_copy(problem.space.edges),
        readonly_copy(pressure), readonly_copy(problem.points), readonly_copy(gamma), readonly_copy(mu),
        readonly_copy(stress), yielded, flow, shear, problem.dissipation(u), tuple(history), len(history), stages)
