# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Elastohydrodynamic lubrication of a line contact: an oil film between two elastic cylinders, in SI.

Explicit submodule only (``from galerkin import elastohydrodynamic``). See docs/packages/galerkin/elastohydrodynamic.md.

``solve_line_contact``: steady, isothermal, Newtonian, smooth surfaces, with the load per depth prescribed. With u the mean wall speed,

    d/dx(rho h^3/(12 mu) dp/dx) = u d(rho h)/dx,   p >= 0 with the Swift-Stieber condition at the outlet,
    h = h0 + x^2/(2R) - (4/(pi E')) int p(s) ln|x - s| ds,   2/E' = (1 - nu1^2)/E1 + (1 - nu2^2)/E2,   int p dx = w.

P1 pressure on control volumes of a graded line of nodes: the deflection of a P1 pressure is exact, rho h crosses a face by a
second-order upstream difference, and Newton's method solves for all pressures and h0 at once with the exact dense Jacobian. The outlet is
found by an active set. Internally lengths are in units of c = sqrt(a^2 + 2 R h_r), with a Hertz's half width and h_r the smallest film
of rigid cylinders, pressures in P0 = 2w/(pi c) and films in c^2/R.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import math
import warnings

import numpy as np

from .core.checks import readonly_copy
from ._public import ResultSurface, refuse_text

__all__ = ["BarusViscosity", "RoelandsViscosity", "LineContactResult", "ElastohydrodynamicWarning", "ElastohydrodynamicConvergenceError",
           "solve_line_contact"]

ROELANDS_PRESSURE = 1.9608e8                                                                       # p0 of Roelands' law, Pa
RIGID_FILM = 2.4474842                          # h_min M in Moes' units of a rigid cylinder with constant viscosity (a quadrature)
#: limits of the validity checks (docs/packages/galerkin/elastohydrodynamic.md, "When the result cannot be trusted")
BARUS_LIMIT = 15.0
SPIKE_STEP_LIMIT = 0.1
SLOPE_LIMIT = 0.3
OUTLET_NODES = 10
STARVED_ELASTIC, STARVED_RIGID = 9.0, 45.0                              # there the smallest film is about 1 % low, measured

NEWTON_ITERATIONS = 60
NEWTON_TOLERANCE = 1e-11
START_NODES = 200
REGRIDS = 4

_G3, _W3 = np.polynomial.legendre.leggauss(3)
_T3, _W3 = 0.5 * (1 + _G3), 0.5 * _W3
_G4, _W4 = np.polynomial.legendre.leggauss(4)
_T4, _W4 = 0.5 * (1 + _G4), 0.5 * _W4


_UNBOUNDED = 'With compressibility="none" the pressure spike may have no bounded height here: use compressibility="dowson-higginson"'


class ElastohydrodynamicWarning(UserWarning):
    """A number of the solution is outside the range in which the model or the grid can be trusted."""


class ElastohydrodynamicConvergenceError(RuntimeError):
    """No solution was reached. The message says how far the calculation came; no unfinished film is returned."""


def _number(value, name, *, zero=False, sign=False):
    refuse_text(name, value)
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a) or (not sign and (a < 0 or (a == 0 and not zero))):
        raise ValueError(f"{name} must be a finite {'' if sign else 'nonnegative ' if zero else 'positive '}number")
    return float(a)


# -- the oil -----------------------------------------------------------------------------------------------------

@dataclass(frozen=True, kw_only=True)
class BarusViscosity:
    """mu = mu0 exp(alpha p): dynamic_viscosity mu0 in Pa s, pressure_viscosity_coefficient alpha in 1/Pa.

    It overstates the viscosity above a few hundred MPa.
    """
    dynamic_viscosity: float
    pressure_viscosity_coefficient: float

    def __post_init__(self):
        _number(self.dynamic_viscosity, "dynamic_viscosity")
        _number(self.pressure_viscosity_coefficient, "pressure_viscosity_coefficient", zero=True)


@dataclass(frozen=True, kw_only=True)
class RoelandsViscosity:
    """mu = mu0 exp((alpha p0/z)((1 + p/p0)^z - 1)), p0 = 1.9608e8 Pa, z = alpha p0/(ln(mu0 in Pa s) + 9.67).

    dynamic_viscosity mu0 in Pa s, pressure_viscosity_coefficient alpha in 1/Pa, the slope of ln mu at p = 0.
    """
    dynamic_viscosity: float
    pressure_viscosity_coefficient: float

    def __post_init__(self):
        mu = _number(self.dynamic_viscosity, "dynamic_viscosity")
        _number(self.pressure_viscosity_coefficient, "pressure_viscosity_coefficient")
        if math.log(mu) + 9.67 <= 0:
            raise ValueError("RoelandsViscosity needs a dynamic_viscosity above 6.31e-5 Pa s, the viscosity of its pole")

    @property
    def exponent(self):
        """z of the law."""
        return self.pressure_viscosity_coefficient * ROELANDS_PRESSURE / (math.log(self.dynamic_viscosity) + 9.67)


class _Oil:
    """Viscosity and density in units of their values at p = 0 over pressures in units of P0."""

    def __init__(self, viscosity, compressibility, unit):
        self.mu, self.alpha, self.z, self.p0, self.pr = viscosity, 0.0, None, None, None
        if isinstance(viscosity, (BarusViscosity, RoelandsViscosity)):
            self.mu, self.alpha = float(viscosity.dynamic_viscosity), float(viscosity.pressure_viscosity_coefficient) * unit
        if isinstance(viscosity, RoelandsViscosity):
            self.z, self.p0 = viscosity.exponent, ROELANDS_PRESSURE / unit
        if compressibility == "dowson-higginson":
            self.pr = 5.9e8 / unit

    def log_viscosity(self, p, share):
        """(ln(mu/mu0), its slope) at ``share`` of alpha."""
        a = self.alpha * share
        if self.z is None:
            return a * p, np.full_like(p, a)
        base = np.maximum(1 + p / self.p0, 1e-9)
        return a * self.p0 / self.z * (base**self.z - 1), a * base ** (self.z - 1)

    def density(self, p):
        if self.pr is None:
            return np.ones_like(p), np.zeros_like(p)
        return (self.pr + 1.34 * p) / (self.pr + p), 0.34 * self.pr / (self.pr + p) ** 2


# -- the line of nodes ---------------------------------------------------------------------------------------------

def _log_matrix(x):
    """int phi_j(s) ln|x_i - s| ds of the P1 functions phi_j: exact, by a 4-point rule where a cell is 30 of its lengths away."""
    h = np.diff(x)
    r = x[None, :] - x[:, None]
    size = np.abs(r)
    log = np.log(np.where(size > 0, size, 1.0))
    first, second = r * log - r, 0.5 * r * r * log - 0.75 * r * r                                  # integrals of ln|r|
    slope = np.diff(second, axis=1) / h
    left, right = slope - first[:, :-1], first[:, 1:] - slope
    far = np.minimum(size[:, :-1], size[:, 1:]) >= 30 * h
    far_left, far_right = np.zeros_like(left), np.zeros_like(left)
    for t, w in zip(_T4, _W4):
        value = w * h * np.log(np.abs(r[:, :-1] + t * h))
        far_left += (1 - t) * value
        far_right += t * value
    out = np.zeros((len(x), len(x)))
    out[:, :-1] += np.where(far, far_left, left)
    out[:, 1:] += np.where(far, far_right, right)
    return out


def _nodes(count, inlet, outlet, edge, width, spike=None):
    """Nodes from -inlet to outlet: even over the contact, clusters of ``width`` at -edge and +edge and one at the spike, coarser upstream."""
    s = np.unique(np.concatenate([-np.geomspace(inlet, 1.5, 4000), np.linspace(-1.5, outlet, 20000)]))
    parts = [(0.20, np.where(s < 0, 1 / (1 + np.maximum(-s - 1.0, 0.0) / 0.3), 0.0)), (0.35, ((s > -1.2) & (s < 1.25)).astype(float)),
             (0.20, 1 / (1 + ((s + edge) / width) ** 2)), (0.25, 1 / (1 + ((s - edge) / width) ** 2))]
    if spike is not None:
        parts = [(0.85 * share, f) for share, f in parts] + [(0.15, 1 / (1 + ((s - spike[0]) / spike[1]) ** 2))]
    mean = lambda f: 0.5 * (f[1:] + f[:-1]) * np.diff(s)
    density = sum(share * (f + 1e-9) / np.sum(mean(f + 1e-9)) for share, f in parts)
    reached = np.concatenate([[0.0], np.cumsum(mean(density))])
    x = np.interp(np.linspace(0, reached[-1], count), reached, s)
    x[0], x[-1] = -inlet, outlet
    return x


class _Contact:
    """The equations on one line of nodes."""

    def __init__(self, x, elastic, oil):
        self.x, self.d, self.n, self.elastic, self.oil = x, np.diff(x), len(x), elastic, oil
        self.bend = -elastic * _log_matrix(x) if elastic else np.zeros((self.n, self.n))
        self.weight = np.zeros(self.n)
        self.weight[:-1] += 0.5 * self.d
        self.weight[1:] += 0.5 * self.d
        self.reach = 0.5 * self.d[1:] / self.d[:-1]                             # half the cell over the one upstream of it

    def film(self, p, h0):
        return h0 + 0.5 * self.x**2 + self.bend @ p

    def flow(self, p, h0, share, drag, jacobian=False):
        """(film, flow through every face) in units of u c^2/R; with the Jacobian also its derivatives by the pressures and by h0."""
        film, d, oil, reach = self.film(p, h0), self.d, self.oil, self.reach
        rho, slope = oil.density(p)
        carried, middle, step = rho * film, 0.5 * (film[1:] + film[:-1]), np.diff(p)
        mean, by_left, by_right = np.zeros(self.n - 1), np.zeros(self.n - 1), np.zeros(self.n - 1)
        for t, w in zip(_T3, _W3):                                                                  # mean of rho mu0/mu along the cell
            at = (1 - t) * p[:-1] + t * p[1:]
            (log_mu, thick), (r, dr) = oil.log_viscosity(at, share), oil.density(at)
            value = w * r * np.exp(-log_mu)
            by = value * (dr / r - thick)
            mean, by_left, by_right = mean + value, by_left + (1 - t) * by, by_right + t * by
        c = middle**3 / (drag * d)
        flow = -c * mean * step
        flow[0] += 0.5 * (carried[0] + carried[1])
        flow[1:] += (1 + reach) * carried[1:-1] - reach * carried[:-2]
        if not jacobian:
            return film, flow
        i = np.arange(self.n - 1)
        k = i[1:]
        J = np.zeros((self.n - 1, self.n))
        J[i, i], J[i, i + 1] = c * (mean - by_left * step), -c * (mean + by_right * step)
        J[0, 0] += 0.5 * slope[0] * film[0]
        J[0, 1] += 0.5 * slope[1] * film[1]
        J[k, k] += (1 + reach) * slope[1:-1] * film[1:-1]
        J[k, k - 1] -= reach * slope[:-2] * film[:-2]
        here = -1.5 * middle**2 / (drag * d) * mean * step                                          # by the film at the cell's two ends
        after, before = here.copy(), np.zeros(self.n - 1)
        here[0] += 0.5 * rho[0]
        after[0] += 0.5 * rho[1]
        here[1:] += (1 + reach) * rho[1:-1]
        before[1:] = -reach * rho[:-2]
        if self.elastic:
            J += here[:, None] * self.bend[:-1] + after[:, None] * self.bend[1:]
            J[1:] += before[1:, None] * self.bend[:-2]
        return film, flow, J, here + after + before

    def solve(self, p, h0, share, drag):
        """Newton's method from (p, h0): (p, h0, iterations, residual), or None if it stops."""
        half = 0.5 * math.pi
        for iteration in range(NEWTON_ITERATIONS):
            _, flow, J, by_h0 = self.flow(p, h0, share, drag, True)
            balance, rows, column = np.diff(flow), np.diff(J, axis=0), np.diff(by_h0)               # of the inner nodes
            inner = np.arange(self.n - 2)
            own = np.maximum(np.abs(rows[inner, inner + 1]), 1e-300)
            full = np.zeros(self.n, dtype=bool)
            full[1:-1] = p[1:-1] - balance / own > 0
            index = np.flatnonzero(full)
            if len(index) == 0:
                return None
            residual = max(float(np.max(np.abs(balance[index - 1]))) / float(np.max(np.abs(flow))), abs(self.weight @ p - half),
                           float(np.max(np.abs(p[~full]))))
            if not np.isfinite(residual):
                return None
            if residual < NEWTON_TOLERANCE:
                return p, h0, iteration, residual
            m = len(index)
            step = np.where(full, 0.0, -p)
            block, right = np.zeros((m + 1, m + 1)), np.empty(m + 1)
            block[:m, :m], block[:m, m], block[m, :m] = rows[np.ix_(index - 1, index)], column[index - 1], self.weight[index]
            right[:m] = -balance[index - 1] - rows[index - 1] @ step
            right[m] = half - self.weight @ (p + step)
            scale = 1 / np.max(np.abs(block), axis=1)
            try:
                z = np.linalg.solve(block * scale[:, None], right * scale)
            except np.linalg.LinAlgError:
                return None
            step[index] += z[:m]
            if not np.all(np.isfinite(z)):
                return None
            film, change, t = self.film(p, h0), z[m] + self.bend @ step, 1.0
            falls = change < 0
            if np.any(falls):                                                                      # the film stays positive
                t = min(t, 0.7 * float(np.min(-film[falls] / change[falls])))
            stiff = self.oil.alpha * share * float(np.max(np.abs(step)))
            t = min(t, 4.0 / stiff) if stiff > 0 else t
            p = p + step if t == 1.0 else np.maximum(p + t * step, 0.0)
            h0 += t * z[m]
        return None


def _spike(contact, p, share=1.0):
    """(index, width) of the largest local maximum downstream of the contact's middle that stands out of the pressure upstream, or None."""
    x = contact.x
    peaks = [i for i in range(1, len(x) - 1) if p[i] > p[i - 1] and p[i] >= p[i + 1] and x[i] > 0.3]
    if not peaks or contact.oil.alpha == 0:
        return None
    i = max(peaks, key=lambda j: p[j])
    middle = np.searchsorted(x, 0.0)
    if not np.min(p[middle:i], initial=np.inf) < p[i] - 0.002:
        return None
    low = p[i] - 1 / float(contact.oil.log_viscosity(p[i:i + 1], share)[1][0])                       # there the viscosity is down by e
    left, right = i - int(np.argmax(p[i::-1] < low)), i + int(np.argmax(p[i:] < low))
    return i, float(np.clip(0.5 * (x[right] - x[left]), 1e-5, 0.02))


def _calculate(oil, elastic, edge, drag, inlet, outlet, count, first_film):
    """(contact, p, h0, iterations, residual) on ``count`` nodes: a start on few nodes with constant viscosity, the wall speed raised to its
    value, then alpha, then the nodes gathered where the solution needs them."""
    contact = _Contact(_nodes(min(START_NODES, count), inlet, outlet, edge, min(1.0, max(first_film, 1e-9) ** (2 / 3))), elastic, oil)
    x, total = contact.x, 0
    if edge > 0.5:
        slow = min(1.0, 3 * math.pi**2 / 8 / 100**2 / drag)
        p = np.sqrt(np.maximum(1 - (x / edge) ** 2, 0.0))
    else:
        slow, p = 1.0, ((x > -3) & (x < 0.4)).astype(float)
    p *= 0.5 * math.pi / (contact.weight @ p)
    guess = 2 * first_film * slow**0.5 if edge > 0.5 else 0.5
    state = contact.solve(p, guess - float(np.min(contact.film(p, 0.0))), 0.0, slow * drag)
    if state is None:
        raise ElastohydrodynamicConvergenceError(f"the start with constant viscosity at {slow:.3g} of the wall speed did not converge")
    speed, factor = slow, 4.0
    while speed < 1.0:
        trial = contact.solve(*state[:2], 0.0, min(1.0, factor * speed) * drag)
        if trial is None:
            factor = math.sqrt(factor)
            if factor < 1.01:
                raise ElastohydrodynamicConvergenceError(f"Newton's method stopped at {speed:.3g} of the wall speed with constant viscosity")
            continue
        state, speed, total = trial, min(1.0, factor * speed), total + trial[2]
    share, step = (0.0 if oil.alpha > 0 else 1.0), 0.25
    while share < 1.0:
        trial = contact.solve(*state[:2], min(1.0, share + step), drag)
        if trial is None:
            step /= 2
            if step < 1e-3:
                raise ElastohydrodynamicConvergenceError(
                    f"Newton's method stopped at {share:.3g} of the pressure-viscosity coefficient (full load and wall speed; the last residual "
                    f"reached there is {state[3]:.1e}). {_UNBOUNDED if oil.pr is None else 'Raise node_count.'}")
            continue
        state, share, step, total = trial, min(1.0, share + step), 1.5 * step, total + trial[2]
    for turn in range(REGRIDS):
        p, h0 = state[:2]
        spike = _spike(contact, p)
        smallest = float(np.min(contact.film(p, h0)))
        nodes = _nodes(count, inlet, outlet, edge, min(1.0, max(smallest ** (2 / 3), 1e-4)),
                       None if spike is None else (contact.x[spike[0]], spike[1]))
        finer = _Contact(nodes, elastic, oil)
        state = finer.solve(np.interp(nodes, contact.x, p), h0, 1.0, drag)
        if state is None:
            where = "" if spike is None else f"; the pressure spike had reached {p[spike[0]] / np.max(p[contact.x < 0.3]):.3g} of the central pressure"
            raise ElastohydrodynamicConvergenceError(
                f"at full load, wall speed and viscosity Newton's method did not converge on {count} nodes (gathering {turn + 1} of {REGRIDS}){where}. "
                f"{_UNBOUNDED if oil.pr is None else 'Raise node_count.'}")
        contact, total = finer, total + state[2]
    return contact, state[0], state[1], total, state[3]


# -- the result ----------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class LineContactResult(ResultSurface):
    """A lubricated line contact; x = 0 at the closest point of the undeformed cylinders. Arrays are read-only.

    position (N,) m, increasing; pressure (N,) Pa; gap (N,) m, the film between the walls; film_fraction (N,), 1 up to the outlet, then what the
    flow fills. smallest_gap, central_gap (at x = 0) in m; outlet_position in m, where the film breaks up.
    spike_position, spike_pressure: the largest local maximum of the pressure downstream of the contact's middle, or None.
    hertz_half_width in m and hertz_pressure in Pa of the dry contact, load_parameter M = w/(E' R (2U)^(1/2)) and material_parameter
    L = alpha E' (2U)^(1/4) with U = mu0 u/(E' R) (Moes); None for rigid cylinders without youngs_modulus.
    volumetric_flow_rate_per_depth in m^2/s at the density at p = 0, positive along x; film_friction_force_per_depth {"lower", "upper"}: N/m, the
    shear force of the film on that wall. force_per_depth: the load the pressure carries. iterations: Newton steps in all;
    residual: the last Newton residual, relative. validity: the numbers behind the warnings. statement: what the result assumes, in a line.
    """
    position: np.ndarray
    pressure: np.ndarray
    gap: np.ndarray
    film_fraction: np.ndarray
    smallest_gap: float
    central_gap: float
    outlet_position: float
    spike_position: float | None
    spike_pressure: float | None
    hertz_half_width: float | None
    hertz_pressure: float | None
    load_parameter: float | None
    material_parameter: float | None
    force_per_depth: float
    volumetric_flow_rate_per_depth: float
    film_friction_force_per_depth: Mapping
    iterations: int
    residual: float
    validity: Mapping
    statement: str

    UNITS = MappingProxyType({
        "position": "m", "pressure": "Pa", "gap": "m", "film_fraction": "1", "smallest_gap": "m", "central_gap": "m", "outlet_position": "m",
        "spike_position": "m", "spike_pressure": "Pa", "hertz_half_width": "m", "hertz_pressure": "Pa", "load_parameter": "1",
        "material_parameter": "1", "force_per_depth": "N/m", "volumetric_flow_rate_per_depth": "m^2/s",
        "film_friction_force_per_depth": "N/m", "residual": "1"})


def _elastic_modulus(youngs_modulus, poisson_ratio):
    """E' of 2/E' = sum (1 - nu^2)/E, or None."""
    refuse_text("youngs_modulus", youngs_modulus), refuse_text("poisson_ratio", poisson_ratio)
    if youngs_modulus is None and poisson_ratio is None:
        return None
    if youngs_modulus is None or poisson_ratio is None or np.shape(youngs_modulus) != (2,) or np.shape(poisson_ratio) != (2,):
        raise ValueError("youngs_modulus and poisson_ratio must be two values each, one per cylinder")
    compliance = 0.0
    for e, nu in zip(youngs_modulus, poisson_ratio):
        nu = _number(nu, "poisson_ratio", sign=True)
        if not -1.0 < nu <= 0.5:
            raise ValueError("poisson_ratio must lie above -1 and at most at 0.5")
        compliance += (1 - nu**2) / _number(e, "youngs_modulus")
    return 2 / compliance


def _warn(message):
    warnings.warn(message, ElastohydrodynamicWarning, stacklevel=4)


def _validity(contact, p, film, oil, edge, spike, barus, inlet, to_slope):
    """The numbers behind the warnings; ``edge`` is a/c and pressures are in P0 = p_H a/c."""
    x = contact.x
    hertz = 1.0 / edge if edge > 0 else 1.0                                                        # p_H in P0
    smallest = float(np.min(film))
    needed = STARVED_RIGID * math.sqrt(2 * smallest)
    if edge > 0:
        needed = edge + min(needed, STARVED_ELASTIC * edge ** (-1 / 3) * smallest ** (2 / 3))
    loaded = np.flatnonzero(p > 1e-2 * np.max(p))
    slope = float(np.max(np.abs(np.diff(film) / contact.d)[loaded[0]:loaded[-1]])) * to_slope
    last = int(np.flatnonzero(p > 0)[-1]) + 1
    narrow = last - int(np.argmin(film))                                                          # from the smallest film to the outlet
    jump = 0.0 if spike is None else float(max(abs(p[spike[0]] - p[spike[0] - 1]), abs(p[spike[0] + 1] - p[spike[0]]))) / hertz
    out = {"pressure_viscosity_exponent": oil.alpha * hertz, "gap_slope": slope, "outlet_nodes": narrow, "spike_step": jump,
           "inlet_length_ratio": inlet / needed}
    if barus and out["pressure_viscosity_exponent"] > BARUS_LIMIT:
        _warn(f"alpha p_H is {out['pressure_viscosity_exponent']:.3g}, above {BARUS_LIMIT:g}: the Barus law overstates the viscosity by orders of "
              "magnitude there; use RoelandsViscosity")
    if jump > SPIKE_STEP_LIMIT:
        _warn(f"the pressure spike is not resolved: neighbouring nodes differ by {jump:.3g} of the Hertz pressure, more than {SPIKE_STEP_LIMIT:g}. "
              "Its height is set by the grid, and with compressibility=\"none\" it may have no bound; the film thickness is less affected")
    if slope > SLOPE_LIMIT:
        _warn(f"the gap slope reaches {slope:.3g} in the loaded film, above {SLOPE_LIMIT:g}: the Reynolds equation and the parabolic gap do not hold")
    if narrow < OUTLET_NODES:
        _warn(f"only {narrow} nodes lie between the smallest film and the outlet, fewer than {OUTLET_NODES}: raise node_count")
    if out["inlet_length_ratio"] < 1:
        _warn(f"the inlet is {out['inlet_length_ratio']:.3g} of the length a flooded inlet needs: the film is starved by the start of the grid; "
              "raise inlet_length, or leave it out")
    return MappingProxyType(out)


def _wall_shear(x, p, film, fraction, oil, mu, slide):
    """(int theta mu (U_u - U_l)/h dx, int (h/2) dp/dx dx), mu in units of its value at p = 0."""
    d, shear = np.diff(x), 0.0
    for t, w in zip(_T3, _W3):
        at = lambda f: (1 - t) * f[:-1] + t * f[1:]
        shear += float(np.sum(w * d * at(fraction) * np.exp(oil.log_viscosity(at(p), 1.0)[0]) / at(film)))
    return mu * slide * shear, float(np.sum(0.25 * (film[1:] + film[:-1]) * np.diff(p)))


def solve_line_contact(*, reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus=None, poisson_ratio=None,
                       compressibility="dowson-higginson", inlet_length=None, node_count=800, rigid=False):
    """Solve the steady isothermal lubricated line contact of two cylinders; returns a LineContactResult.

    reduced_radius: R in m, 1/R = 1/R1 + 1/R2 (a hollow cylinder has a negative radius). force_per_depth: the load w in N/m, > 0.
    wall_velocity: (lower, upper) in m/s along x. The mean u = (u1 + u2)/2 carries the oil in and must not vanish; the difference only shears it.
    dynamic_viscosity: mu0 in Pa s (constant viscosity), a BarusViscosity or a RoelandsViscosity.
    youngs_modulus, poisson_ratio: two values each, of the lower and the upper cylinder; Pa and 1.
    compressibility: "dowson-higginson", rho/rho0 = (5.9e8 + 1.34 p)/(5.9e8 + p) with p in Pa (mineral oil), or "none". With a constant density the
        pressure spike of a thick oil has no bounded height above a limit of alpha that depends on the load; the call then raises.
    inlet_length: how far upstream of x = 0 the oil fills the gap, in m; None takes a length that floods the contact.
    node_count: nodes of the line, at least 100. The matrices are dense: 800 nodes take about a second, 3200 about a minute.
    rigid: True leaves the deformation out; youngs_modulus and poisson_ratio may then be left out.
    The surfaces are taken as smooth. Raises ElastohydrodynamicConvergenceError if no solution is reached, ValueError for invalid input, and warns
    (ElastohydrodynamicWarning) where the result cannot be trusted.
    """
    radius, load = _number(reduced_radius, "reduced_radius"), _number(force_per_depth, "force_per_depth")
    refuse_text("wall_velocity", wall_velocity), refuse_text("dynamic_viscosity", dynamic_viscosity)
    if np.shape(wall_velocity) != (2,):
        raise ValueError("wall_velocity must be two speeds along x, of the lower and the upper wall")
    lower, upper = (_number(v, "wall_velocity", sign=True) for v in wall_velocity)
    if lower + upper == 0:
        raise ValueError("the mean wall velocity must not vanish: nothing carries oil into the contact")
    viscosity = dynamic_viscosity
    if not isinstance(viscosity, (BarusViscosity, RoelandsViscosity)):
        viscosity = _number(viscosity, "dynamic_viscosity")
    if compressibility not in ("none", "dowson-higginson"):
        raise ValueError('compressibility must be "none" or "dowson-higginson"')
    if isinstance(node_count, bool) or not isinstance(node_count, (int, np.integer)) or node_count < 100:
        raise ValueError("node_count must be a whole number, at least 100")
    if not isinstance(rigid, (bool, np.bool_)):
        raise ValueError("rigid must be True or False")
    modulus = _elastic_modulus(youngs_modulus, poisson_ratio)
    if modulus is None and not rigid:
        raise ValueError("youngs_modulus and poisson_ratio are needed, or rigid=True")

    mu, speed = _Oil(viscosity, compressibility, 1.0).mu, 0.5 * abs(lower + upper)
    half_width = None if modulus is None else math.sqrt(8 * load * radius / (math.pi * modulus))
    a = 0.0 if rigid else half_width
    rigid_film = 2 * RIGID_FILM * mu * speed * radius / load                                       # of rigid cylinders, constant viscosity
    entry = math.sqrt(2 * radius * rigid_film)
    c = math.hypot(a, entry)
    unit, thickness = 2 * load / (math.pi * c), c**2 / radius
    oil = _Oil(viscosity, compressibility, unit)
    elastic = 0.0 if rigid else (a / c) ** 2 / math.pi
    drag = 12 * mu * speed * radius**2 / (unit * c**3)
    first = rigid_film / thickness
    if not rigid:
        first = max(first, math.sqrt(2 * mu * speed / (modulus * radius)) * radius / thickness)
    inlet = (4.5 * a + 100 * entry) / c if inlet_length is None else _number(inlet_length, "inlet_length") / c
    if inlet < 2.0:
        raise ValueError(f"inlet_length must be at least twice the contact's width, here {2 * c:.4g} m")
    contact, p, h0, iterations, residual = _calculate(oil, elastic, a / c, drag, inlet, 1.4, int(node_count), first)

    film, flow = contact.flow(p, h0, 1.0, drag)
    spike = _spike(contact, p)
    validity = _validity(contact, p, film, oil, a / c, spike, isinstance(viscosity, BarusViscosity), inlet, c / radius)
    last = int(np.flatnonzero(p > 0)[-1]) + 1
    carried = float(flow[last - 1])
    fraction = np.ones(contact.n)
    fraction[last:] = np.minimum(1.0, carried / film[last:])
    x = contact.x * c
    sign = 1.0 if lower + upper > 0 else -1.0
    shear, push = _wall_shear(x, p * unit, film * thickness, fraction, _Oil(viscosity, compressibility, 1.0), mu, upper - lower)
    push *= sign
    smallest = float(np.min(film)) * thickness
    turn = (lambda v: v) if sign > 0 else (lambda v: v[::-1])
    parameters = (None, None)
    if modulus is not None:
        root = math.sqrt(2 * mu * speed / (modulus * radius))
        parameters = load / (modulus * radius * root), oil.alpha / unit * modulus * math.sqrt(root)
    return LineContactResult(
        position=readonly_copy(turn(sign * x)), pressure=readonly_copy(turn(p * unit)), gap=readonly_copy(turn(film * thickness)),
        film_fraction=readonly_copy(turn(fraction)), smallest_gap=smallest, central_gap=float(np.interp(0.0, contact.x, film)) * thickness,
        outlet_position=sign * float(x[last]), spike_position=None if spike is None else sign * float(x[spike[0]]),
        spike_pressure=None if spike is None else float(p[spike[0]]) * unit, hertz_half_width=half_width,
        hertz_pressure=None if modulus is None else 2 * load / (math.pi * half_width), load_parameter=parameters[0],
        material_parameter=parameters[1], force_per_depth=float(contact.weight @ p) * unit * c,
        volumetric_flow_rate_per_depth=sign * carried * speed * thickness,
        film_friction_force_per_depth=MappingProxyType({"lower": shear - push, "upper": -shear - push}), iterations=iterations,
        residual=residual, validity=validity,
        statement=f"The surfaces are taken as smooth; the smallest film is {smallest * 1e6:.4g} um. Compare it with their roughness.")
