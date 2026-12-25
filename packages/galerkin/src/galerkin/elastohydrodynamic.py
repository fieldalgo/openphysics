# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Elastohydrodynamic lubrication: an oil film between two elastic bodies in line or point contact, in SI.

Explicit submodule only (``from galerkin import elastohydrodynamic``). See docs/packages/galerkin/elastohydrodynamic.md.

``solve_line_contact``: steady, isothermal, Newtonian, smooth surfaces, with the load per depth prescribed. With u the mean wall speed,

    d/dx(rho h^3/(12 mu) dp/dx) = u d(rho h)/dx,   p >= 0 with the Swift-Stieber condition at the outlet,
    h = h0 + x^2/(2R) - (4/(pi E')) int p(s) ln|x - s| ds,   2/E' = (1 - nu1^2)/E1 + (1 - nu2^2)/E2,   int p dx = w.

P1 pressure on control volumes of a graded line of nodes: the deflection of a P1 pressure is exact, rho h crosses a face by a
second-order upstream difference, and Newton's method solves for all pressures and h0 at once with the exact dense Jacobian. The outlet is
found by an active set. Internally lengths are in units of c = sqrt(a^2 + 2 R h_r), with a Hertz's half width and h_r the smallest film
of rigid cylinders, pressures in P0 = 2w/(pi c) and films in c^2/R.

``solve_thermal_line_contact``: the line contact with the temperature of the oil across and along the film; see ``_thermal_film`` and
docs/packages/galerkin/thermal_elastohydrodynamic.md.

``solve_point_contact``: the same for a circular or elliptic contact under a force F,

    d/dx(rho h^3/(12 mu) dp/dx) + d/dy(rho h^3/(12 mu) dp/dy) = u d(rho h)/dx,   int p dA = F,
    h = h0 + x^2/(2 Rx) + y^2/(2 Ry) + (2/(pi E')) int p/r dA.

A uniform grid of nodes over half the rectangle (y >= 0); the deflection is the sum of uniformly loaded rectangles (Love), taken by a zero-padded
fast Fourier transform. The fluxes are those of the line contact. Newton's method again, with GMRES for its equations: the preconditioner is the
sparse Reynolds operator with the deflection of the node's own cell. Lengths are in c = sqrt(a^2 + 2 Rx h_r), films in c^2/Rx.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, replace
from types import MappingProxyType, SimpleNamespace
import copy
import inspect
import math
import warnings

import numpy as np
from scipy import sparse
from scipy.fft import irfft2, next_fast_len, rfft2
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, gmres, splu
from scipy.special import ellipe, ellipk

from . import _thermal_film
from .core.checks import readonly_copy
from ._public import ResultSurface, refuse_text

__all__ = ["BarusViscosity", "RoelandsViscosity", "OilHeat", "BodyHeat", "LineContactResult", "ThermalLineContactResult", "PointContactResult",
           "ElastohydrodynamicWarning", "ElastohydrodynamicConvergenceError", "solve_line_contact", "solve_thermal_line_contact", "solve_point_contact"]

ROELANDS_PRESSURE = 1.9608e8                                                                       # p0 of Roelands' law, Pa
RIGID_FILM = 2.4474842                          # h_min M in Moes' units of a rigid cylinder with constant viscosity (a quadrature)
#: limits of the validity checks (docs/packages/galerkin/elastohydrodynamic.md, "When the result cannot be trusted")
BARUS_LIMIT = 15.0
SPIKE_STEP_LIMIT = 0.1
SLOPE_LIMIT = 0.3
WIDTH_LIMIT = 0.1
THINNEST = 1e-9                                                          # m; below it a film is a few molecules, no continuum
SOFTEST = 1e3                                                            # Pa; the softest gels have about that
STEEPEST = 1e-6                                                          # 1/Pa; oils have 5e-9 to 5e-8
OUTLET_NODES = 10
STARVED_ELASTIC, STARVED_RIGID = 9.0, 45.0                              # there the smallest film is about 1 % low, measured

NEWTON_ITERATIONS = 60
NEWTON_TOLERANCE = 1e-11
START_NODES = 200
REGRIDS, MOST_REGRIDS = 4, 12
TIME_STEPS, TIME_ITERATIONS = 200, 40
SLOPE_SHARE, SPREAD = 0.3, 4                                             # of the nodes, by the rises and falls of the pressure; passes of smoothing

_G3, _W3 = np.polynomial.legendre.leggauss(3)
_T3, _W3 = 0.5 * (1 + _G3), 0.5 * _W3
_G4, _W4 = np.polynomial.legendre.leggauss(4)
_T4, _W4 = 0.5 * (1 + _G4), 0.5 * _W4


_UNBOUNDED = 'With compressibility="none" the pressure spike may have no bounded height here: use compressibility="dowson-higginson"'

_RIGID = ("Between rigid cylinders the pressure of an oil that thickens with pressure may have no bounded value above some load: leave out rigid and "
          "give youngs_modulus and poisson_ratio")
_TOO_THIN = ("The pressure spike of an oil that thickens this strongly is thinner than the nodes can follow. Another node_count, smaller or larger, may "
             "get through")


class ElastohydrodynamicWarning(UserWarning):
    """A number of the solution is outside the range in which the model or the grid can be trusted. ``topic`` is its name in ``validity``, or
    ``smallest_gap`` for a film of a few molecules."""


class ElastohydrodynamicConvergenceError(RuntimeError):
    """No solution was reached. The message says how far the calculation came; no unfinished film is returned."""


def _number(value, name, *, zero=False, sign=False):
    refuse_text(name, value)
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a) or (not sign and (a < 0 or (a == 0 and not zero))):
        raise ValueError(f"{name} must be a finite {'' if sign else 'nonnegative ' if zero else 'positive '}number")
    return float(a)


# -- the oil -----------------------------------------------------------------------------------------------------

def _coefficient(value, zero=False):
    if _number(value, "pressure_viscosity_coefficient", zero=zero) > STEEPEST:
        raise ValueError(f"pressure_viscosity_coefficient is {value:g} 1/Pa, above {STEEPEST:g}: oils have 5e-9 to 5e-8 1/Pa. A value of 22 1/GPa is 2.2e-8 1/Pa")


@dataclass(frozen=True, kw_only=True)
class BarusViscosity:
    """mu = mu0 exp(alpha p): dynamic_viscosity mu0 in Pa s, pressure_viscosity_coefficient alpha in 1/Pa.

    It overstates the viscosity above a few hundred MPa.
    """
    dynamic_viscosity: float
    pressure_viscosity_coefficient: float

    def __post_init__(self):
        _number(self.dynamic_viscosity, "dynamic_viscosity")
        _coefficient(self.pressure_viscosity_coefficient, zero=True)


@dataclass(frozen=True, kw_only=True)
class RoelandsViscosity:
    """mu = mu0 exp((alpha p0/z)((1 + p/p0)^z - 1)), p0 = 1.9608e8 Pa, z = alpha p0/(ln(mu0 in Pa s) + 9.67).

    dynamic_viscosity mu0 in Pa s, pressure_viscosity_coefficient alpha in 1/Pa, the slope of ln mu at p = 0.
    """
    dynamic_viscosity: float
    pressure_viscosity_coefficient: float

    def __post_init__(self):
        mu = _number(self.dynamic_viscosity, "dynamic_viscosity")
        _coefficient(self.pressure_viscosity_coefficient)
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

    def part(self, share):
        """The same oil with ``share`` of alpha."""
        out = copy.copy(self)
        out.alpha = share * self.alpha
        return out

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


def _nodes(count, inlet, outlet, edge, width, spike=None, found=None):
    """Nodes from -inlet to outlet: even over the contact, clusters of ``width`` at -edge and +edge and one at the spike, coarser upstream.
    ``found``: (nodes, pressures) of a solution; SLOPE_SHARE of the nodes then share out its rises and falls evenly."""
    s = np.unique(np.concatenate([-np.geomspace(inlet, 1.5, 4000), np.linspace(-1.5, outlet, 20000)] + ([] if found is None else [found[0]])))
    parts = [(0.20, np.where(s < 0, 1 / (1 + np.maximum(-s - 1.0, 0.0) / 0.3), 0.0)), (0.35, ((s > -1.2) & (s < 1.25)).astype(float)),
             (0.20, 1 / (1 + ((s + edge) / width) ** 2)), (0.25, 1 / (1 + ((s - edge) / width) ** 2))]
    if spike is not None:
        parts = [(0.85 * share, f) for share, f in parts] + [(0.15, 1 / (1 + ((s - spike[0]) / spike[1]) ** 2))]
    mean = lambda f: 0.5 * (f[1:] + f[:-1]) * np.diff(s)
    cells = sum(share * mean(f + 1e-9) / np.sum(mean(f + 1e-9)) for share, f in parts)
    if found is not None:
        change = np.abs(np.diff(found[1]))
        for _ in range(SPREAD):
            change = np.convolve(np.pad(change, 1), (0.25, 0.5, 0.25), "valid")                      # also beside a rise: it moves a little with the nodes
        sums = np.concatenate([[0.0], np.cumsum(change)])
        cells = (1 - SLOPE_SHARE) * cells + SLOPE_SHARE * np.diff(np.interp(s, found[0], sums)) / sums[-1]
    reached = np.concatenate([[0.0], np.cumsum(cells)])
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
        self.eased = self.swept = 1.0                                           # by heat: the pressure flow of a cell, the carried flow of a node

    def film(self, p, h0):
        return h0 + 0.5 * self.x**2 + self.bend @ p

    def flow(self, p, h0, share, drag, jacobian=False):
        """(film, flow through every face) in units of u c^2/R; with the Jacobian also its derivatives by the pressures and by h0."""
        film, d, oil, reach = self.film(p, h0), self.d, self.oil, self.reach
        rho, slope = (v * self.swept for v in oil.density(p))
        carried, middle, step = rho * film, 0.5 * (film[1:] + film[:-1]), np.diff(p)
        mean, by_left, by_right = np.zeros(self.n - 1), np.zeros(self.n - 1), np.zeros(self.n - 1)
        for t, w in zip(_T3, _W3):                                                                  # mean of rho mu0/mu along the cell
            at = (1 - t) * p[:-1] + t * p[1:]
            (log_mu, thick), (r, dr) = oil.log_viscosity(at, share), oil.density(at)
            value = w * r * np.exp(-log_mu)
            by = value * (dr / r - thick)
            mean, by_left, by_right = mean + value, by_left + (1 - t) * by, by_right + t * by
        c = middle**3 / (drag * d) * self.eased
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
        here = -1.5 * middle**2 / (drag * d) * self.eased * mean * step                             # by the film at the cell's two ends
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
        """The steady state from (p, h0): (p, h0, iterations, residual), or None. Where Newton's method stops, the film is followed in time
        with growing steps first, and Newton's method tried again from there."""
        found, total, rate = self.newton(p, h0, share, drag), 0, 30.0
        if found is not None or not self.elastic or self.oil.pr is None:                # with a constant density there may be no steady state
            return found
        for _ in range(TIME_STEPS):
            trial = self.newton(p, h0, share, drag, rate, self.oil.density(p)[0] * self.film(p, h0))
            if trial is None:
                rate *= 4
                if rate > 1e6:
                    return None
                continue
            p, h0, total = trial[0], trial[1], total + trial[2]
            if trial[2] < 20:
                rate /= 2
            if rate < 0.01:
                found = self.newton(p, h0, share, drag)
                if found is not None:
                    return *found[:2], total + found[2], found[3]
        return None

    def newton(self, p, h0, share, drag, rate=0.0, before=None):
        """Newton's method from (p, h0): (p, h0, iterations, residual), or None if it stops. ``rate``: 1/dt of a step in time from rho h = ``before``."""
        half = 0.5 * math.pi
        for iteration in range(NEWTON_ITERATIONS if not rate else TIME_ITERATIONS):
            _, flow, J, by_h0 = self.flow(p, h0, share, drag, True)
            balance, rows, column = np.diff(flow), np.diff(J, axis=0), np.diff(by_h0)               # of the inner nodes
            inner = np.arange(self.n - 2)
            if rate:
                film, (rho, slope), w = self.film(p, h0)[1:-1], self.oil.density(p[1:-1]), rate * self.weight[1:-1]
                balance = balance + w * (rho * film - before[1:-1])
                rows = rows + (w * rho)[:, None] * self.bend[1:-1]
                rows[inner, inner + 1] += w * slope * film
                column = column + w * rho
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
            if not np.all(np.isfinite(block)):
                return None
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


class _Line:
    """The nodes and the oil on the middle line of a point contact, as _spike reads them."""

    def __init__(self, x, oil):
        self.x, self.oil = x, oil


def _spike(contact, p, share=1.0):
    """(index, width) of the pressure spike, or None: the largest local maximum anywhere from which the pressure drops by a fiftieth within 0.05 c, or that
    lies behind a dip. The dome of a dry contact drops by a thousandth there."""
    x = contact.x
    if contact.oil.alpha == 0:
        return None
    for i in sorted((i for i in range(1, len(x) - 1) if p[i] > p[i - 1] and p[i] >= p[i + 1]), key=lambda j: -p[j]):
        steep = np.min(p[np.abs(x - x[i]) < 0.05], initial=p[i]) < 0.98 * p[i]
        dip = np.maximum.accumulate(p[:i]) - p[:i] > 0.002                                          # places behind a higher one
        if steep or (np.any(dip) and np.min(p[:i][dip]) < p[i] - 0.002):
            low = p[i] - 1 / float(contact.oil.log_viscosity(p[i:i + 1], share)[1][0])               # there the viscosity is down by e
            left, right = i - int(np.argmax(p[i::-1] < low)), i + int(np.argmax(p[i:] < low))
            return i, float(np.clip(0.5 * (x[right] - x[left]), 1e-4, 0.02))
    return None


def _calculate(oil, elastic, edge, drag, inlet, outlet, count, first_film):
    """(contact, p, h0, iterations, residual) on ``count`` nodes: a start on few nodes with constant viscosity, the wall speed raised to its
    value, then alpha, with the nodes gathered anew at every step, then more nodes, gathered until no pressure step stays large."""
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
            if step < 1e-2:
                raise ElastohydrodynamicConvergenceError(
                    f"Newton's method stopped at {share:.3g} of the pressure-viscosity coefficient (full load and wall speed; the last residual "
                    f"reached there is {state[3]:.1e}). {_advice(oil, elastic)}")
            continue
        share, total = min(1.0, share + step), total + trial[2]
        contact, state, steps = _gather(contact, trial, share, drag, edge)
        total += steps
    while contact.n < count:                                                                        # more nodes, at most twice as many at a time
        size = min(count, 2 * contact.n)
        nodes = np.interp(np.linspace(0, contact.n - 1, size), np.arange(contact.n), contact.x)
        finer = _Contact(nodes, elastic, oil)
        trial = finer.solve(_carried(contact.x, state[0], nodes), state[1], 1.0, drag)
        if trial is None:
            high = float(np.max(state[0]) / np.interp(0.0, contact.x, state[0]))
            raise ElastohydrodynamicConvergenceError(
                f"at full load, wall speed and viscosity Newton's method converged on {contact.n} nodes and not on {size}; the largest pressure had "
                f"reached {high:.3g} of the central pressure. {_advice(oil, elastic)}")
        total += trial[2]
        contact, state, steps = _gather(finer, trial, 1.0, drag, edge)
        total += steps
    best, fine = None, 0.5 * SPIKE_STEP_LIMIT / (edge or 1.0)                                           # in P0
    for turn in range(MOST_REGRIDS):
        contact, state, steps = _gather(contact, state, 1.0, drag, edge)
        total += steps
        largest = float(np.max(np.abs(np.diff(state[0]))))
        if best is None or largest < best[0]:
            best = largest, contact, state
        if largest < fine and turn >= REGRIDS - 1:
            break
    else:
        largest, contact, state = best
    if oil.pr is None and edge and largest > 1 / edge:
        raise ElastohydrodynamicConvergenceError(
            f"at full load, wall speed and viscosity neighbouring nodes differ by {largest * edge:.3g} of the Hertz pressure on {count} nodes; the largest "
            f"pressure had reached {float(np.max(state[0]) / np.interp(0.0, contact.x, state[0])):.3g} of the central pressure. {_UNBOUNDED}")
    return contact, state[0], state[1], total, state[3]


def _advice(oil, elastic):
    return _RIGID if not elastic else _UNBOUNDED if oil.pr is None else _TOO_THIN


def _carried(x, p, nodes):
    return np.maximum(PchipInterpolator(x, p)(nodes), 0.0)


def _gather(contact, state, share, drag, edge):
    """(contact, state, Newton steps) with the nodes moved to where the solution needs them, or as far as Newton follows."""
    (p, h0), x = state[:2], contact.x
    spike = _spike(contact, p, share)
    smallest = float(np.min(contact.film(p, h0)))
    nodes = _nodes(contact.n, -x[0], x[-1], edge, min(1.0, max(smallest ** (2 / 3), 1e-4)), None if spike is None else (x[spike[0]], spike[1]), (x, p))
    for part in (1.0, 0.5, 0.25, 0.125):
        moved = _Contact(x + part * (nodes - x), contact.elastic, contact.oil)
        trial = moved.newton(_carried(x, p, moved.x), h0, share, drag)
        if trial is not None:
            return moved, trial, trial[2]
    return contact, state, 0


# -- the result ----------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class LineContactResult(ResultSurface):
    """A lubricated line contact; x = 0 at the closest point of the undeformed cylinders. Arrays are read-only.

    position (N,) m, increasing; pressure (N,) Pa; gap (N,) m, the film between the walls; film_fraction (N,), 1 up to the outlet, then what the
    flow fills. smallest_gap, central_gap (at x = 0) in m; outlet_position in m, where the film breaks up.
    spike_position, spike_pressure: the largest local maximum of the pressure from which it falls steeply or that lies behind a dip, or None.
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
        raise ValueError("youngs_modulus and poisson_ratio must be two values each, one per body")
    compliance = 0.0
    for e, nu in zip(youngs_modulus, poisson_ratio):
        nu = _number(nu, "poisson_ratio", sign=True)
        if not -1.0 < nu <= 0.5:
            raise ValueError("poisson_ratio must lie above -1 and at most at 0.5")
        if _number(e, "youngs_modulus") < SOFTEST:
            raise ValueError(f"youngs_modulus is {e:g} Pa, softer than a gel: is it written in GPa? 210 GPa is 2.1e11 Pa")
        compliance += (1 - nu**2) / float(e)
    return 2 / compliance


def _warn(topic, message):
    """Warn at the line that called into this package."""
    frame, level = inspect.currentframe().f_back, 2
    while frame.f_back is not None and frame.f_globals.get("__name__", "").startswith("galerkin."):
        frame, level = frame.f_back, level + 1
    warning = ElastohydrodynamicWarning(message)
    warning.topic = topic
    warnings.warn(warning, stacklevel=level)


def _smooth(smallest):
    return f"The surfaces are taken as smooth; the smallest film is {smallest * 1e6:.4g} um. Compare it with their roughness."


def _too_thin(smallest):
    if smallest < THINNEST:
        _warn("smallest_gap", f"the smallest film is {smallest * 1e9:.2g} nm, a few molecules or less: the oil is no continuum there and the surfaces touch")


def _oil_warnings(numbers, barus):
    if barus and numbers["pressure_viscosity_exponent"] > BARUS_LIMIT:
        _warn("pressure_viscosity_exponent",
              f"alpha p_H is {numbers['pressure_viscosity_exponent']:.3g}, above {BARUS_LIMIT:g}: the Barus law overstates the viscosity by orders of "
              "magnitude there; use RoelandsViscosity")
    z = numbers["roelands_exponent"]
    if z is not None and z > 1:
        _warn("roelands_exponent",
              f"the exponent z of the Roelands law is {z:.3g}, above 1: the viscosity then rises faster than with the Barus law, which no oil does; "
              "dynamic_viscosity and pressure_viscosity_coefficient do not belong to one oil")


def _validity(contact, p, film, oil, edge, spike, barus, inlet, to_slope):
    """The numbers behind the warnings; ``edge`` is a/c and pressures are in P0 = p_H a/c."""
    x = contact.x
    hertz = 1.0 / edge if edge > 0 else 1.0                                                        # p_H in P0
    smallest = float(np.min(film))
    needed = STARVED_RIGID * math.sqrt(2 * smallest)
    if edge > 0:
        needed = edge + min(needed, STARVED_ELASTIC * edge ** (-1 / 3) * smallest ** (2 / 3))
    loaded = np.flatnonzero(p > 1e-2 * np.max(p))
    first, final = loaded[0], loaded[-1]
    slopes, begin = np.gradient(film, x), x[first]
    if first > 0:                                                                                  # where the pressure passes 1 %, between two nodes
        begin = np.interp(1e-2 * np.max(p), p[first - 1:first + 1], x[first - 1:first + 1])
    slope = max(abs(float(np.interp(begin, x, slopes))), float(np.max(np.abs(slopes[first:final + 1])))) * to_slope
    last = int(np.flatnonzero(p > 0)[-1]) + 1
    narrow = last - int(np.argmin(film))                                                          # from the smallest film to the outlet
    jump = float(np.max(np.abs(np.diff(p)))) / hertz
    out = {"pressure_viscosity_exponent": oil.alpha * hertz, "gap_slope": slope, "outlet_nodes": narrow, "spike_step": jump,
           "inlet_length_ratio": inlet / needed, "contact_width_ratio": edge * to_slope, "roelands_exponent": oil.z}
    _oil_warnings(out, barus)
    if jump > SPIKE_STEP_LIMIT:
        _warn("spike_step", f"the pressure is not resolved: neighbouring nodes differ by {jump:.3g} of the Hertz pressure, more than {SPIKE_STEP_LIMIT:g}. "
              "The height of its spike is set by the grid, and with compressibility=\"none\" it may have no bound; the film thickness is less affected")
    if slope > SLOPE_LIMIT:
        _warn("gap_slope", f"the gap slope reaches {slope:.3g} in the loaded film, above {SLOPE_LIMIT:g}: the Reynolds equation and the parabolic gap do not hold")
    if out["contact_width_ratio"] > WIDTH_LIMIT:
        _warn("contact_width_ratio", f"the contact's half width is {out['contact_width_ratio']:.3g} of the reduced radius, above {WIDTH_LIMIT:g}: the bodies do not deform as "
              "half-spaces and the gap between them is no parabola")
    if narrow < OUTLET_NODES:
        _warn("outlet_nodes", f"only {narrow} nodes lie between the smallest film and the outlet, fewer than {OUTLET_NODES}: raise node_count")
    if out["inlet_length_ratio"] < 1:
        _warn("inlet_length_ratio", f"the inlet is {out['inlet_length_ratio']:.3g} of the length a flooded inlet needs: the film is starved by the start of the grid; "
              "raise inlet_length, or leave it out")
    return MappingProxyType(out)


def _wall_shear(x, p, film, fraction, oil, mu, slide):
    """(int theta mu (U_u - U_l)/h dx, int (h/2) dp/dx dx), mu in units of its value at p = 0."""
    d, shear = np.diff(x), 0.0
    for t, w in zip(_T3, _W3):
        at = lambda f: (1 - t) * f[:-1] + t * f[1:]
        shear += float(np.sum(w * d * at(fraction) * np.exp(oil.log_viscosity(at(p), 1.0)[0]) / at(film)))
    return mu * slide * shear, float(np.sum(0.25 * (film[1:] + film[:-1]) * np.diff(p)))


def _inputs(wall_velocity, dynamic_viscosity, compressibility, youngs_modulus, poisson_ratio, rigid):
    """(lower speed, upper speed, viscosity, E') of a call, checked."""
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
    if not isinstance(rigid, (bool, np.bool_)):
        raise ValueError("rigid must be True or False")
    modulus = _elastic_modulus(youngs_modulus, poisson_ratio)
    if modulus is None and not rigid:
        raise ValueError("youngs_modulus and poisson_ratio are needed, or rigid=True")
    return lower, upper, viscosity, modulus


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
    node_count: nodes of the line, at least 100. The matrices are dense: 800 nodes take about 2 s, for a thick oil some minutes;
        400 take a quarter of that and change the smallest film by less than 1 %.
    rigid: True leaves the deformation out; youngs_modulus and poisson_ratio may then be left out.
    The surfaces are taken as smooth. Raises ElastohydrodynamicConvergenceError if no solution is reached, ValueError for invalid input, and warns
    (ElastohydrodynamicWarning) where the result cannot be trusted.
    """
    line = _line(reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus, poisson_ratio, compressibility, inlet_length,
                 node_count, rigid)
    return _line_result(line, *line.calculate())


def _line(reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus, poisson_ratio, compressibility, inlet_length, node_count,
          rigid):
    """The checked inputs of a line contact and its scales, as a namespace."""
    radius, load = _number(reduced_radius, "reduced_radius"), _number(force_per_depth, "force_per_depth")
    lower, upper, viscosity, modulus = _inputs(wall_velocity, dynamic_viscosity, compressibility, youngs_modulus, poisson_ratio, rigid)
    if isinstance(node_count, bool) or not isinstance(node_count, (int, np.integer)) or node_count < 100:
        raise ValueError("node_count must be a whole number, at least 100")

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
    calculate = lambda oil=oil: _calculate(oil, elastic, a / c, drag, inlet, 1.4, int(node_count), first)
    return SimpleNamespace(radius=radius, load=load, lower=lower, upper=upper, viscosity=viscosity, compressibility=compressibility, modulus=modulus,
                           mu=mu, speed=speed, half_width=half_width, a=a, c=c, unit=unit, thickness=thickness, oil=oil, drag=drag, inlet=inlet,
                           elastic=elastic, calculate=calculate)


def _line_result(line, contact, p, h0, iterations, residual):
    """The LineContactResult of a solution of ``line``."""
    radius, load, lower, upper, viscosity, compressibility, modulus = (
        line.radius, line.load, line.lower, line.upper, line.viscosity, line.compressibility, line.modulus)
    mu, speed, half_width, a, c, unit, thickness, oil, drag, inlet = (
        line.mu, line.speed, line.half_width, line.a, line.c, line.unit, line.thickness, line.oil, line.drag, line.inlet)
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
    _too_thin(smallest)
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
        statement=_smooth(smallest))


# -- the line contact with heat ------------------------------------------------------------------------------------

GENTLE = 8.0                                                              # alpha times the Hertz pressure where a thinned oil starts
FIRST_SHARE, LEAST_SHARE = 0.5, 0.01                                      # of the heat, raised in steps
HEAT_SETTLED, HEAT_NOISE = 1e-9, 1e-7                                     # change of a turn over the largest rise: aimed at, and taken where rounding stops it
FILM_SETTLED = 1e-6                                                       # change of the film's factors that a finished answer may leave
HEAT_BALANCE_LIMIT = 1e-6                                                 # of the heat made, that a finished answer may leave
SLOWEST = 10.0                                                            # Peclet number of a body over the contact's half width
HOTTEST = 100.0                                                           # K
SLIDING = 0.01                                                            # of the mean speed
#: heat data beyond these ranges are in another unit: the oil's from gases to water, the body's from polymers to diamond and tungsten; SI
OIL_RANGES = {"mass_density": (100, 5000), "thermal_conductivity": (0.01, 2), "specific_heat_capacity": (200, 2e4)}
BODY_RANGES = {"mass_density": (300, 3e4), "thermal_conductivity": (0.02, 5000), "specific_heat_capacity": (50, 5000)}
HEAT_UNITS = {"mass_density": "kg/m^3", "thermal_conductivity": "W/(m K)", "specific_heat_capacity": "J/(kg K)"}


def _heat_data(record, ranges, what):
    for name, (least, most) in ranges.items():
        value = _number(getattr(record, name), name)
        if not least <= value <= most:
            raise ValueError(f"{name} is {value:g} {HEAT_UNITS[name]}, outside the {least:g} to {most:g} {HEAT_UNITS[name]} of any {what}: is it in "
                             "another unit?")


@dataclass(frozen=True, kw_only=True)
class OilHeat:
    """The oil as a carrier of heat; SI.

    temperature: of the oil that enters, K, at which dynamic_viscosity, pressure_viscosity_coefficient and mass_density hold.
    temperature_viscosity_coefficient: -d ln(mu)/dT there, 1/K, > 0 for a liquid. isobaric_expansion_coefficient: beta, 1/K.
    density_follows_temperature: False leaves the density a function of the pressure only; compression still heats the oil by beta.
    """
    temperature: float
    temperature_viscosity_coefficient: float
    mass_density: float
    thermal_conductivity: float
    specific_heat_capacity: float
    isobaric_expansion_coefficient: float
    density_follows_temperature: bool = True

    def __post_init__(self):
        if _number(self.temperature, "temperature") < 150:
            raise ValueError(f"temperature is {self.temperature:g} K; give the absolute temperature of the oil in kelvin")
        gamma = _number(self.temperature_viscosity_coefficient, "temperature_viscosity_coefficient", zero=True)
        if gamma > 0.5:
            raise ValueError(f"temperature_viscosity_coefficient is {gamma:g} 1/K; oils have 0.01 to 0.1 1/K")
        _heat_data(self, OIL_RANGES, "oil")
        if abs(_number(self.isobaric_expansion_coefficient, "isobaric_expansion_coefficient", sign=True)) > 0.01:
            raise ValueError("isobaric_expansion_coefficient is above 0.01 1/K; oils have 5e-4 to 1e-3 1/K")
        if not isinstance(self.density_follows_temperature, (bool, np.bool_)):
            raise ValueError("density_follows_temperature must be True or False")


@dataclass(frozen=True, kw_only=True)
class BodyHeat:
    """A cylinder as a carrier of heat: thermal_conductivity in W/(m K), mass_density in kg/m^3, specific_heat_capacity in J/(kg K)."""
    thermal_conductivity: float
    mass_density: float
    specific_heat_capacity: float

    def __post_init__(self):
        _heat_data(self, BODY_RANGES, "solid")


@dataclass(frozen=True, kw_only=True)
class CarreauThinning:
    """An oil that thins under shear: eta = mu (1 + (tau/critical_shear_stress)^2)^((1 - 1/exponent)/2), with mu its viscosity at low shear.

    critical_shear_stress in Pa, about where the thinning starts. exponent: n of the power law far above it, above 0.1 and at most 1, where nothing thins.
    """
    critical_shear_stress: float
    exponent: float

    def __post_init__(self):
        if _number(self.critical_shear_stress, "critical_shear_stress") < 1:
            raise ValueError(f"critical_shear_stress is {self.critical_shear_stress:g} Pa; oils have 1e3 to 1e8 Pa: is it in another unit?")
        if not 0.1 < _number(self.exponent, "exponent") <= 1:
            raise ValueError(f"exponent is {self.exponent:g}; it must lie above 0.1 and be at most 1, where the oil does not thin")


@dataclass(frozen=True)
class ThermalLineContactResult(ResultSurface):
    """A lubricated line contact with heat. ``contact``: the LineContactResult of the film, whose film_friction_force_per_depth is that of the warm oil.

    position (N,) m, the columns from the inlet to the outlet, increasing; layer_position (K,), the middles of the layers over the gap, from the lower
    wall; temperature_rise (N, K) and wall_temperature_rise (2, N), lower and upper, K, above the oil that enters; velocity (N, K) m/s along x;
    dynamic_viscosity (N, K) Pa s, as the heat and the shear leave it; shear_stress (N, K) Pa on a plane whose normal points up. maximum_temperature_rise K. heat_rate_per_depth in W/m: {"shear", "compression", "lower", "upper", "carried"}, made by
    the first two, taken by the walls and by the oil that leaves. friction_coefficient {"lower", "upper"}: the friction force over the load.
    turns: of the film and the heat. validity: the numbers behind this function's own warnings. statement: what the result assumes, in a line.
    """
    contact: LineContactResult
    position: np.ndarray
    layer_position: np.ndarray
    temperature_rise: np.ndarray
    wall_temperature_rise: np.ndarray
    velocity: np.ndarray
    dynamic_viscosity: np.ndarray
    shear_stress: np.ndarray
    maximum_temperature_rise: float
    heat_rate_per_depth: Mapping
    friction_coefficient: Mapping
    turns: int
    validity: Mapping
    statement: str

    UNITS = MappingProxyType({
        "position": "m", "layer_position": "1", "temperature_rise": "K", "wall_temperature_rise": "K", "velocity": "m/s", "dynamic_viscosity": "Pa s",
        "shear_stress": "Pa",
        "maximum_temperature_rise": "K", "heat_rate_per_depth": "W/m", "friction_coefficient": "1"})


def solve_thermal_line_contact(*, reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus, poisson_ratio, oil_heat, body_heat,
                               compressibility="dowson-higginson", inlet_length=None, node_count=800, layer_count=32, shear_thinning=None):
    """Solve the steady lubricated line contact of two cylinders with the heat made in the film; returns a ThermalLineContactResult.

    reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus, poisson_ratio, compressibility, inlet_length, node_count: as in
        galerkin.elastohydrodynamic.solve_line_contact; the viscosity is that of the oil that enters. No wall may stand still relative to the contact.
    oil_heat: an OilHeat. body_heat: two BodyHeat, of the lower and the upper cylinder. layer_count: layers across the film, at least 8.
    shear_thinning: a CarreauThinning, or None for a Newtonian oil, whose friction and heat may come out too large at high pressure. Raises ElastohydrodynamicConvergenceError if
    no solution is reached, ValueError for invalid input, and warns (ElastohydrodynamicWarning) where the result cannot be trusted.
    """
    line = _line(reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus, poisson_ratio, compressibility, inlet_length,
                 node_count, False)
    if not isinstance(oil_heat, OilHeat) or not isinstance(body_heat, (tuple, list)) or len(body_heat) != 2 or not all(
            isinstance(b, BodyHeat) for b in body_heat):
        raise TypeError("oil_heat must be an OilHeat and body_heat two BodyHeat, of the lower and the upper cylinder")
    if shear_thinning is not None and not isinstance(shear_thinning, CarreauThinning):
        raise TypeError("shear_thinning must be a CarreauThinning or None")
    if isinstance(layer_count, bool) or not isinstance(layer_count, (int, np.integer)) or layer_count < 8:
        raise ValueError("layer_count must be a whole number, at least 8")
    if line.lower == 0 or line.upper == 0:
        raise ValueError("a wall that stands still relative to the contact never cools: its temperature has no steady value in this model")
    line.thins = shear_thinning is not None
    sign = 1.0 if line.lower + line.upper > 0 else -1.0
    speeds, faces = (sign * line.lower, sign * line.upper), _thermal_film.layers(int(layer_count))
    oil = _thermal_film.WarmOil(_Oil(line.viscosity, line.compressibility, 1.0), oil_heat, shear_thinning)
    start = line.calculate()
    walls = lambda part: tuple(0.5 * sum(speeds) + part * (u - 0.5 * sum(speeds)) for u in speeds)
    straight, few, count = [lambda done: (done, speeds, 1.0)], min(START_NODES, int(node_count)), int(node_count)
    if oil.gamma == oil.beta == 0 and shear_thinning is None:                                                        # the film without heat, on its own nodes
        routes = [(count, straight)]
    else:                                                                                       # a rough answer first, then carried to all the nodes
        routes = [(few, straight)]
        if speeds[0] != speeds[1]:                                                              # where the cold oil would make far too much heat
            routes.append((few, [lambda done: (done, walls(0.0), 1.0), lambda done: (1.0, walls(done), 1.0)]))
        if few < count:
            routes.append((count, straight))
    gentle = min(1.0, GENTLE / max(oil.cold.alpha * line.unit * line.c / line.a, 1e-9))         # share of alpha without a sharp spike
    if shear_thinning is not None and gentle < 1:                                               # the spike of an oil that does not thin stops Newton's method
        raised = lambda done: (1.0, speeds, gentle + (1 - gentle) * done)
        rolled = [lambda done: (1.0, walls(0.0), gentle + (1 - gentle) * done), lambda done: (1.0, walls(done), 1.0)]
        cold = [lambda done: (0.0, speeds, gentle + (1 - gentle) * done), lambda done: (done, speeds, 1.0)]
        routes = [(few, straight), (few, [raised]), (few, cold)] + [(few, rolled)] * (speeds[0] != speeds[1]) + [(count, [raised])] * (few < count)
    turns, stopped = 0, None
    for size, legs in routes:
        share = legs[0](0.0)[2]
        begun = start
        if size < count or share < 1:
            part = _line(reduced_radius, force_per_depth, wall_velocity, dynamic_viscosity, youngs_modulus, poisson_ratio, compressibility, inlet_length,
                         size, False)
            begun = part.calculate(part.oil.part(share))
        state, tried, found = _warmed_up(line, begun, oil, body_heat, faces, legs)
        turns += tried
        if found is None and size < count:
            state, tried, found = _refined(line, state, count, oil, body_heat, speeds, faces)
            turns += tried
        stopped = stopped or found
        if found is None:
            break
    else:
        raise ElastohydrodynamicConvergenceError(stopped)
    contact, p, h0, rise = state
    pair = _thermal_film.Pair(line, contact, p, h0, oil, body_heat, speeds, faces, 1.0)
    for change in (HEAT_SETTLED, HEAT_NOISE):
        rise, settled = _thermal_film.settle(pair, rise, change * max(1.0, float(np.max(rise))), 3, _thermal_film.NEWTON_TURNS)
        if settled:
            break
    else:
        raise ElastohydrodynamicConvergenceError("the film and its temperature nearly settled and then did not; another node_count may get through")
    if pair.moved > FILM_SETTLED:
        raise ElastohydrodynamicConvergenceError(f"the film of the thinned oil settled only to {pair.moved:.2g}; another node_count may get through")
    return _thermal_result(line, contact, pair.p, pair.h0, oil, body_heat, speeds, sign, faces, rise, pair.wall, pair.balance, start[3], turns + pair.turns)


def _attempt(pair, guess):
    """``settle`` to 1e-3 on the way to the answer. Too large a step may overflow: it does not settle and is taken again, smaller, so numpy keeps
    silent here. The last ``settle``, which gives the result, is not covered."""
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        return _thermal_film.settle(pair, guess, 1e-3 * max(1.0, float(np.max(guess))), _thermal_film.MIXED, _thermal_film.NEWTON_TURNS)


def _refined(line, state, count, oil, body_heat, speeds, faces):
    """``_warmed_up``'s answer, from the answer ``state`` on fewer nodes: at most twice as many at a time, then gathered where the pressure needs them."""
    (contact, p, h0, rise), edge, turns, gathered = state, line.a / line.c, 0, 0
    while contact.n < count or (gathered < REGRIDS and np.max(np.abs(np.diff(p))) * edge >= 0.5 * SPIKE_STEP_LIMIT):
        old, more = (contact, p, h0, rise), contact.n < count
        if more:
            size = min(count, 2 * contact.n)
            contact, p, h0, rise = _on_nodes(line, *old, np.interp(np.linspace(0, contact.n - 1, size), np.arange(contact.n), contact.x)) or old
        else:
            gathered += 1
            contact, p, h0, rise = _gather_warm(line, *old, edge)
        pair = _thermal_film.Pair(line, contact, p, h0, oil, body_heat, speeds, faces, 1.0)
        found, settled = _attempt(pair, rise)
        turns += pair.turns
        if settled and not (more and contact.n < size):
            p, h0, rise = pair.p, pair.h0, found
        elif more:
            return None, turns, f"the film and its temperature settled on {old[0].n} nodes and not on {size}; another node_count may get through"
        else:
            contact, p, h0, rise = old
            break
    return (contact, p, h0, rise), turns, None


def _warmed_up(line, start, oil, body_heat, faces, legs):
    """((contact, p, h0, rise), turns, None or what stopped it): from the contact without heat along ``legs``, each a function that gives
    (share of the heat, speeds of the walls, share of alpha) for a number that is raised from 0 to 1 in steps."""
    contact, p, h0 = start[:3]
    contact.eased, contact.swept = np.ones(contact.n - 1), np.ones(contact.n)
    rise, edge, turns = np.zeros((contact.n, len(faces) - 1)), line.a / line.c, 0
    for number, leg in enumerate(legs):
        done, stride = 0.0, FIRST_SHARE
        while done < 1.0:
            ahead = min(1.0, done + stride)
            strength, speeds, share = leg(ahead)
            kept = contact, p, h0, rise, contact.eased, contact.swept
            guess = rise * strength / leg(done)[0] if done and leg(done)[0] else rise
            contact.oil, warm = line.oil.part(share), oil if share == 1 else _thermal_film.WarmOil(oil.cold.part(share), oil.heat, oil.thinning)
            pair = _thermal_film.Pair(line, contact, p, h0, warm, body_heat, speeds, faces, strength)
            found, settled = _attempt(pair, guess)
            turns += pair.turns
            if not settled:
                contact, p, h0, rise, contact.eased, contact.swept = kept
                stride /= 2
                if stride < LEAST_SHARE:
                    what = "sliding" if number else "heat" if leg(0.0)[2] == 1 else "way to the full pressure-viscosity coefficient"
                    return None, turns, (f"the film and its temperature settled with {done:.3g} of the {what} and not with more; the largest rise was "
                                         f"{float(np.max(rise)):.3g} K. Another node_count may get through")
                continue
            done, p, h0, rise = ahead, pair.p, pair.h0, found
            stride *= 1.5 if pair.turns < 12 else 1.0
            for _ in range(REGRIDS if done == 1.0 and number + 1 == len(legs) else 1):              # the nodes follow the pressure
                if np.max(np.abs(np.diff(p))) * edge < 0.5 * SPIKE_STEP_LIMIT:
                    break
                old = contact, p, h0, rise
                contact, p, h0, rise = _gather_warm(line, contact, p, h0, rise, edge)
                pair = _thermal_film.Pair(line, contact, p, h0, warm, body_heat, speeds, faces, strength)
                found, settled = _attempt(pair, rise)
                turns += pair.turns
                if not settled:
                    contact, p, h0, rise = old
                    break
                p, h0, rise = pair.p, pair.h0, found
    return (contact, p, h0, rise), turns, None


def _gather_warm(line, contact, p, h0, rise, edge):
    """The nodes moved to where the warm pressure needs them, with its fields."""
    x, spike = contact.x, _spike(contact, p)
    smallest = float(np.min(contact.film(p, h0)))
    nodes = _nodes(contact.n, -x[0], x[-1], edge, min(1.0, max(smallest ** (2 / 3), 1e-4)), None if spike is None else (x[spike[0]], spike[1]), (x, p))
    for part in (1.0, 0.5, 0.25):
        state = _on_nodes(line, contact, p, h0, rise, x + part * (nodes - x))
        if state is not None:
            return state
    return contact, p, h0, rise


def _on_nodes(line, contact, p, h0, rise, nodes):
    """(contact, p, h0, rise) of the same oil on other nodes; None where Newton's method does not find the film there."""
    x, moved = contact.x, _Contact(nodes, contact.elastic, contact.oil)
    into, back = (np.log, np.exp) if line.thins else (lambda f: f, lambda f: f)                   # thinning raises eased by powers of ten at a spike
    moved.eased = back(np.interp(0.5 * (nodes[1:] + nodes[:-1]), 0.5 * (x[1:] + x[:-1]), into(contact.eased)))
    moved.swept = back(np.interp(nodes, x, into(contact.swept)))
    state = moved.newton(_carried(x, p, nodes), h0, 1.0, line.drag)
    return None if state is None else (moved, state[0], state[1], np.stack([np.interp(nodes, x, r) for r in rise.T], axis=1))


def _thermal_result(line, contact, p, h0, oil, bodies, speeds, sign, faces, rise, wall, balance, iterations, turns):
    last, made = _thermal_film.outlet(p), abs(balance["shear"]) + abs(balance["made"] - balance["shear"])
    lost = balance["made"] - balance["lower"] - balance["upper"] - balance["carried"]
    if made > 0 and not abs(lost) <= HEAT_BALANCE_LIMIT * made:
        raise ElastohydrodynamicConvergenceError(f"{abs(lost) / made:.2g} of the heat made is not accounted for, more than {HEAT_BALANCE_LIMIT:g}")
    x, pressure = contact.x[:last + 1] * line.c, p[:last + 1] * line.unit
    gap = contact.film(p, h0) * line.thickness
    heat = _thermal_film.Heat(contact.x * line.c, last, oil, bodies, speeds, faces)
    eta, _, d, stress, rate = heat.fields(pressure, gap[:last + 1], rise[:last + 1])
    middle = 0.5 * (faces[1:] + faces[:-1])
    # u at the middle of a layer: from the wall, whole layers and half of this one
    dz = np.diff(faces)[None, :] * gap[:last + 1, None]
    velocity = speeds[0] + np.cumsum(rate * dz, axis=1) - 0.5 * rate * dz
    warm = _line_result(line, contact, p, h0, iterations, contact.newton(p, h0, 1.0, line.drag)[3])
    behind = np.arange(last, contact.n)
    carried = warm.film_fraction[::int(sign)][behind]
    thick = np.full((len(behind), 1), oil.viscosity(0.0, rise[last].mean())[0])                 # behind the full film the walls shear what is left
    if oil.thinning is not None:
        thick = _thermal_film.thinned(thick, np.zeros(len(behind)), gap[behind], np.array([0.0, 1.0]), speeds[1] - speeds[0], oil.thinning)[1]
    left = np.trapezoid(carried * thick[:, 0] * (speeds[1] - speeds[0]) / gap[behind], contact.x[behind] * line.c)
    forces = {"lower": float(np.trapezoid(stress, x) + left), "upper": -float(np.trapezoid(stress + d * gap[:last + 1], x) + left)}
    turn = (lambda v: v) if sign > 0 else (lambda v: v[::-1])
    contact_result = replace(warm, film_friction_force_per_depth=MappingProxyType({k: sign * v for k, v in forces.items()}))
    walls = np.stack([wall[:last + 1], wall[last + 1:]])
    peclet = [abs(u) * line.a * b.mass_density * b.specific_heat_capacity / b.thermal_conductivity for u, b in zip(speeds, bodies)]
    hottest = float(max(rise[:last + 1].max(), walls.max()))
    slide = abs(speeds[1] - speeds[0]) / line.speed
    validity = MappingProxyType({"smallest_peclet_number": min(peclet), "maximum_temperature_rise": hottest, "slide_to_roll_ratio": slide})
    if min(peclet) < SLOWEST:
        _warn("smallest_peclet_number",
              f"the Peclet number of a cylinder is {min(peclet):.3g}, below {SLOWEST:g}: heat then also runs along its surface, which is left out")
    if hottest > HOTTEST:
        _warn("maximum_temperature_rise",
              f"the oil warms by {hottest:.3g} K, more than {HOTTEST:g} K: its constants were given for the oil that enters")
    if warm.validity["spike_step"] > SPIKE_STEP_LIMIT:
        _warn("maximum_temperature_rise",
              f"maximum_temperature_rise is {hottest:.3g} K, but compression heats the oil at the pressure spike, which the nodes do not resolve: if the "
              "hottest place is there, the number may be off by a factor of 2, and more nodes need not help. The film and the rest of the temperature do "
              "not depend on it")
    if slide > SLIDING:
        _warn("slide_to_roll_ratio",
              f"the walls slide at {slide:.2g} of their mean speed: " + (
                  "the oil is Newtonian here, so the friction and the heat are too large where a real oil thins under shear" if oil.thinning is None else
                  "the friction and the heat rest on the thinning law and on the viscosity at the pressures of the contact"))
    return ThermalLineContactResult(
        contact=contact_result, position=readonly_copy(turn(sign * x)), layer_position=readonly_copy(middle),
        temperature_rise=readonly_copy(turn(rise[:last + 1])), wall_temperature_rise=readonly_copy(walls[:, ::int(sign)]),
        velocity=readonly_copy(turn(sign * velocity)), dynamic_viscosity=readonly_copy(turn(eta)),
        shear_stress=readonly_copy(turn(sign * (stress[:, None] + d[:, None] * middle[None, :] * gap[:last + 1, None]))), maximum_temperature_rise=hottest,
        heat_rate_per_depth=MappingProxyType({"shear": balance["shear"], "compression": balance["made"] - balance["shear"], "lower": balance["lower"],
                                              "upper": balance["upper"], "carried": balance["carried"]}),
        friction_coefficient=MappingProxyType({k: abs(v) / line.load for k, v in forces.items()}), turns=turns, validity=validity,
        statement=_smooth(contact_result.smallest_gap) + (
            " The oil is Newtonian" if oil.thinning is None else " The oil thins under shear by the given law") + " and the cylinders are thick half-spaces to the heat.")


# -- the point contact ---------------------------------------------------------------------------------------------

POINT_TOLERANCE = 1e-10
POINT_COARSEST = 80                                                       # nodes a direction may have on the first grid
INLET_REACH, SIDE_REACH = 3.5, 2.5                                        # of the grid beyond the contact, in lengths sqrt(2 Rx h)
POINT_STEP_LIMIT = 0.5                                                   # above it the statement says so; the film was within 1 %
BALANCE_LIMIT = 1e-8                                                      # of what a finished answer may leave of the equations
EDGE_LIMIT = 0.01                                                         # 134 sound contacts leave at most 0.0015, a grid cut inside one 0.2 or more
LOST_LIMIT = 0.02
GRID_LIMIT = 0.03
SURROUND_TURNS = 30
INLET_NEEDED = 3.5                                                        # of an inlet given: the film is then about 1 % low, measured


def _hertz_ellipse(across, force, modulus):
    """(a, b, p_H, approach) in units of Rx = 1 of the dry contact, a along x; ``across`` = Ry/Rx."""
    if abs(across - 1) < 1e-10:
        a = (1.5 * force / modulus) ** (1 / 3)
        return a, a, 1.5 * force / (math.pi * a * a), a * a
    ratio = max(across, 1 / across)                                                               # of the radii along the longer and the shorter axis

    def shapes(k):
        m = 1 - k * k
        first, second = float(ellipk(m)), float(ellipe(m))
        return first, (second / k**2 - first) / m, (first - second) / m                            # K and the curvatures along the short and the long axis

    def excess(k):
        _, short, long = shapes(k)
        return short / long - ratio
    k = brentq(excess, 0.3 * ratio**-0.75, 1 - 1e-7, xtol=1e-15)
    first, short, _ = shapes(k)
    tight = min(1.0, across)                                                                      # the smaller radius
    longer = (6 * force / (math.pi * modulus) * short * tight) ** (1 / 3)
    shorter = k * longer
    pressure = 1.5 * force / (math.pi * longer * shorter)
    a, b = (shorter, longer) if across > 1 else (longer, shorter)
    return a, b, pressure, 2 * pressure / modulus * shorter * first


def _rectangle(x, y, dx, dy):
    """int dA/r at (x, y) over a rectangle dx by dy about the origin (Love 1929)."""
    def corner(u, v):
        return u * np.arcsinh(v / np.abs(u)) + v * np.arcsinh(u / np.abs(v))
    left, right, low, high = x - 0.5 * dx, x + 0.5 * dx, y - 0.5 * dy, y + 0.5 * dy
    return corner(right, high) - corner(left, high) - corner(right, low) + corner(left, low)


class _Point:
    """The equations on a uniform grid. y runs from 0 with ``half`` (the plane y = 0 is a mirror), over the whole width without."""

    def __init__(self, x, y, across, elastic, oil, half=True):
        self.x, self.y, self.elastic, self.oil, self.half = x, y, elastic, oil, half
        nx, ny = self.shape = len(x), len(y)
        self.dx, self.dy = dx, dy = float(x[1] - x[0]), float(y[1] - y[0])
        self.parabola = 0.5 * x[:, None] ** 2 + 0.5 / across * y[None, :] ** 2
        self.weight = np.full(self.shape, (2.0 if half else 1.0) * dx * dy)
        for edge in (np.s_[0], np.s_[-1], np.s_[:, 0], np.s_[:, -1]):
            self.weight[edge] /= 2
        wide = 2 * ny - 1 if half else ny
        self.wide, self.own = wide, elastic * float(_rectangle(0.0, 0.0, dx, dy))
        if elastic:
            self.padded = next_fast_len(2 * nx - 1), next_fast_len(2 * wide - 1, real=True)
            i, j = np.arange(1 - nx, nx), np.arange(1 - wide, wide)
            kernel = np.zeros(self.padded)
            kernel[i[:, None] % self.padded[0], j[None, :] % self.padded[1]] = elastic * _rectangle(i[:, None] * dx, j[None, :] * dy, dx, dy)
            self.kernel = rfft2(kernel)
        node = self.node = np.arange(nx * ny).reshape(self.shape)
        self.inner = np.zeros(self.shape, dtype=bool)
        self.inner[1:-1, 0 if half else 1:-1] = True
        self.border = np.zeros(self.shape)                                                        # the pressures held there
        i, j = np.nonzero(self.inner)
        row, one = node[i, j], np.ones(len(i))
        along, sideways = np.arange((nx - 1) * ny).reshape(nx - 1, ny), np.arange(nx * (ny - 1)).reshape(nx, ny - 1)
        self.net_x = sparse.csr_matrix((np.concatenate([one, -one]) / dx, (np.tile(row, 2), np.concatenate([along[i, j], along[i - 1, j]]))),
                                       shape=(node.size, along.size))
        off = j > 0                                                                               # on the mirror the flow out is twice that of one side
        self.net_y = sparse.csr_matrix((np.concatenate([np.where(off, 1.0, 2.0), -one[off]]) / dy,
                                        (np.concatenate([row, row[off]]), np.concatenate([sideways[i, j], sideways[i[off], j[off] - 1]]))),
                                       shape=(node.size, sideways.size))

    def bend(self, p):
        """The deflection under the nodal pressures p, each uniform over the node's cell."""
        if not self.elastic:
            return np.zeros(self.shape)
        whole = np.concatenate([p[:, :0:-1], p], axis=1) if self.half else p
        out = irfft2(rfft2(whole, self.padded) * self.kernel, self.padded)
        return out[:self.shape[0], self.wide - self.shape[1]:self.wide]

    def film(self, p, h0):
        return h0 + self.parabola + self.bend(p)

    def thinness(self, p, share, axis):
        """(mean of rho mu0/mu between neighbours, its slopes by the two pressures, their difference), rho mu0/mu integrated along the line."""
        a, b = (p[:-1], p[1:]) if axis == 0 else (p[:, :-1], p[:, 1:])
        mean, by_left, by_right = np.zeros_like(a), np.zeros_like(a), np.zeros_like(a)
        for t, w in zip(_T3, _W3):
            at = (1 - t) * a + t * b
            (log_mu, thick), (r, dr) = self.oil.log_viscosity(at, share), self.oil.density(at)
            value = w * r * np.exp(-log_mu)
            by = value * (dr / r - thick)
            mean, by_left, by_right = mean + value, by_left + (1 - t) * by, by_right + t * by
        return mean, by_left, by_right, b - a

    def flow(self, p, film, share, drag, jacobian=False):
        """Flows through the faces along x and across, per width, in units of u c^2/Rx; with the Jacobian the net flow's sparse derivatives by the
        pressures and by the films instead."""
        (rho, slope), node = self.oil.density(p), self.node
        mean, by_left, by_right, step = self.thinness(p, share, 0)
        middle = 0.5 * (film[1:] + film[:-1])
        c, carried = middle**3 / (drag * self.dx), rho * film
        along = -c * mean * step
        along[0] += 0.5 * (carried[0] + carried[1])
        along[1:] += 1.5 * carried[1:-1] - 0.5 * carried[:-2]
        mean_y, by_low, by_high, rise = self.thinness(p, share, 1)
        middle_y = 0.5 * (film[:, 1:] + film[:, :-1])
        c_y = middle_y**3 / (drag * self.dy)
        sideways = -c_y * mean_y * rise
        if not jacobian:
            return along, sideways
        by_film = -1.5 * middle**2 / (drag * self.dx) * mean * step
        pressures = [c * (mean - by_left * step), -c * (mean + by_right * step), np.zeros_like(c)]
        films = [by_film, by_film.copy(), np.zeros_like(c)]
        for terms, d in ((pressures, slope * film), (films, rho)):
            terms[0][0] += 0.5 * d[0]
            terms[1][0] += 0.5 * d[1]
            terms[0][1:] += 1.5 * d[1:-1]
            terms[2][1:] -= 0.5 * d[:-2]
        places = [node[:-1], node[1:], np.maximum(node[:-1] - self.shape[1], 0)]
        by_film_y = -1.5 * middle_y**2 / (drag * self.dy) * mean_y * rise

        def matrix(terms, columns):
            face = np.tile(np.arange(columns[0].size), len(columns))
            return sparse.csr_matrix((np.concatenate([t.ravel() for t in terms]), (face, np.concatenate([k.ravel() for k in columns]))),
                                     shape=(columns[0].size, node.size))
        beside = [node[:, :-1], node[:, 1:]]
        by_p = self.net_x @ matrix(pressures, places) + self.net_y @ matrix([c_y * (mean_y - by_low * rise), -c_y * (mean_y + by_high * rise)], beside)
        by_h = self.net_x @ matrix(films, places) + self.net_y @ matrix([by_film_y, by_film_y], beside)
        return along, sideways, by_p.tocsr(), by_h.tocsr()

    def solve(self, p, h0, load, share, drag):
        """The steady state from (p, h0): (p, h0, Newton steps, residual), or None; in time where Newton's method stops, as the line contact."""
        found, total, rate = self.newton(p, h0, load, share, drag), 0, 30.0
        if found is not None or (self.elastic and self.oil.pr is None and share > 0):
            return found
        for _ in range(TIME_STEPS):
            trial = self.newton(p, h0, load, share, drag, rate, self.oil.density(p)[0] * self.film(p, h0))
            if trial is None:
                rate *= 4
                if rate > 1e6:
                    return None
                continue
            p, h0, total = trial[0], trial[1], total + trial[2]
            if trial[2] < 20:
                rate /= 2
            if rate < 0.1:
                found = self.newton(p, h0, load, share, drag)
                if found is not None:
                    return *found[:2], total + found[2], found[3]
            if rate < 1e-3:
                return None
        return None

    def left_over(self, p, h0, load, drag):
        """What the finished (p, h0) leaves of the Reynolds equation where the film is full, and of the load, relative."""
        along, sideways = self.flow(p, self.film(p, h0), 1.0, drag)
        balance = (self.net_x @ along.ravel() + self.net_y @ sideways.ravel()).reshape(self.shape)
        lost = float(np.max(np.abs(balance[self.inner & (p > 0)]), initial=0.0)) * self.dx / float(np.max(np.abs(along)))
        return max(lost, abs(float(np.sum(self.weight * p)) - load) / load)

    def newton(self, p, h0, load, share, drag, rate=0.0, before=None):
        """Newton's method from (p, h0): (p, h0, steps, residual), or None if it stops. ``rate``: 1/dt of a step in time from rho h = ``before``."""
        weight = self.weight.ravel()
        for iteration in range(TIME_ITERATIONS):
            film = self.film(p, h0)
            along, sideways, by_p, by_h = self.flow(p, film, share, drag, True)
            balance, q = self.net_x @ along.ravel() + self.net_y @ sideways.ravel(), p.ravel()
            if rate:
                rho, slope = self.oil.density(p)
                balance = balance + rate * (self.inner * (rho * film - before)).ravel()
                by_p = by_p + sparse.diags(rate * (self.inner * slope * film).ravel())
                by_h = by_h + sparse.diags(rate * (self.inner * rho).ravel())
            near = (by_p + self.own * by_h).tocsr()
            own = np.maximum(np.abs(near.diagonal()), 1e-300)
            full = self.inner.ravel() & (q - balance / own > 0)
            index = np.flatnonzero(full)
            if len(index) == 0:
                return None
            residual = max(float(np.max(np.abs(balance[index]))) * self.dx / float(np.max(np.abs(along))), abs(weight @ q - load) / load,
                           float(np.max(np.abs((q - self.border.ravel())[~full]))))
            if not np.isfinite(residual):
                return None
            if residual < POINT_TOLERANCE:
                return p, h0, iteration, residual
            step = np.where(full, 0.0, self.border.ravel() - q)
            z = self.linear(near, by_p, by_h, index, -balance[index] - (by_p @ step + by_h @ self.bend(step.reshape(self.shape)).ravel())[index],
                            load - weight @ (q + step), weight[index])
            if z is None:
                return None
            step[index] += z[:-1]
            step = step.reshape(self.shape)
            change, t = z[-1] + self.bend(step), 1.0
            falls = change < 0
            if np.any(falls):                                                                      # the film stays positive
                t = min(t, 0.7 * float(np.min(-film[falls] / change[falls])))
            stiff = self.oil.alpha * share * float(np.max(np.abs(step)))
            t = min(t, 4.0 / stiff) if stiff > 0 else t
            p = p + step if t == 1.0 else np.maximum(p + t * step, 0.0)
            h0 += t * z[-1]
        return None

    def linear(self, near, by_p, by_h, index, right, missing, weight):
        """One Newton step (pressures at ``index``, h0) by GMRES, or None."""
        m, block = len(index), near[index][:, index]
        if not np.all(np.isfinite(block.data)):                                                    # SuperLU may crash the process on them
            return None
        scale = 1 / np.maximum(abs(block).max(axis=1).toarray().ravel(), 1e-300)
        column = np.asarray(by_h.sum(axis=1)).ravel()[index] * scale
        try:
            factors = splu((sparse.diags(scale) @ block).tocsc())
        except RuntimeError:                                                                       # singular
            return None
        lifted = factors.solve(column)
        carried, spread = weight @ lifted, np.zeros(self.node.size)
        if carried == 0 or not np.isfinite(carried):
            return None

        def roughly(v):
            a = factors.solve(v[:m])
            y = (weight @ a - v[m]) / carried
            return np.append(a - y * lifted, y)

        def exactly(v):
            spread[index] = v[:m]
            out = by_p @ spread + by_h @ self.bend(spread.reshape(self.shape)).ravel()
            return np.append(scale * out[index] + column * v[m], weight @ v[:m])
        z, _ = gmres(LinearOperator((m + 1, m + 1), exactly), np.append(scale * right, missing), M=LinearOperator((m + 1, m + 1), roughly),
                     rtol=1e-6, restart=150, maxiter=3)
        return z if np.all(np.isfinite(z)) else None


def _counts(count):
    """Nodes of a direction on the grids, the coarsest first."""
    out = [count]
    while out[0] > POINT_COARSEST:
        out.insert(0, (out[0] + 1) // 2)
    return out


def _calculate_point(oil, across, elastic, edges, load, drag, inlet, counts, first_film, half=True):
    """(contact, p, h0, steps, residual, load outside the grid, estimated error of the film): a start on a coarse grid with constant viscosity, then alpha raised, the grid fitted to the film found, then
    finer grids. ``edges``: a/c and b/c of the dry contact."""
    (edge, side_edge), root = edges, math.sqrt(across)
    along, sideways = _counts(counts[0]), [(n + 1) // 2 if half else n for n in _counts(counts[1])]
    levels = max(len(along), len(sideways))
    along, sideways = along[:1] * (levels - len(along)) + along, sideways[:1] * (levels - len(sideways)) + sideways

    def grid(level, reach, side):
        y = np.linspace(0.0 if half else -side, side, sideways[level])
        return _Point(np.linspace(-reach, 1.4, along[level]), y, across, elastic, oil, half)

    entry = math.sqrt(max(1 - edge**2, 1e-3))
    contact = grid(0, inlet or edge + 6 * entry + 2, math.hypot(side_edge, root * entry) + 3 * entry + 1)
    x, y = contact.x[:, None], contact.y[None, :]
    if edge > 0.5:
        p, smallest = np.sqrt(np.maximum(1 - (x / edge) ** 2 - (y / side_edge) ** 2, 0.0)), first_film
    else:                                                                                         # half of the full film's solution between rigid bodies
        p, smallest = np.maximum(-x, 0.0) / (0.5 + contact.parabola) ** 2, 0.5
    p[~contact.inner] = 0.0
    p *= load / np.sum(contact.weight * p)
    lowest = float(np.min(contact.film(p, 0.0)))
    for haste in (1.0, 4.0, 16.0, 64.0, 256.0):                                                    # a faster wall, a thicker film
        state = contact.newton(p, smallest * haste ** (2 / 3) - lowest, load, 0.0, haste * drag)
        if state is not None:
            break
    else:
        haste, state = 1.0, contact.solve(p, smallest - lowest, load, 0.0, drag)
        if state is None:
            raise ElastohydrodynamicConvergenceError("the start with constant viscosity did not converge, not even with a faster wall")
    total, share, step, reached = state[2], (0.0 if oil.alpha > 0 else 1.0), 0.25, state[3]
    while share < 1.0:
        trial = contact.newton(*state[:2], load, min(1.0, share + step), haste * drag)
        if trial is None:
            step /= 2
            if step < 1e-2:
                state = contact.solve(*state[:2], load, 1.0, haste * drag)                          # straight there, in time
                if state is not None:
                    break
                raise ElastohydrodynamicConvergenceError(
                    f"Newton's method stopped at {share:.3g} of the pressure-viscosity coefficient (full load, {haste:.3g} times the wall speed; the last "
                    f"residual reached there is {reached:.1e}). {_point_advice(oil, elastic)}")
            continue
        state, share, total, reached = trial, min(1.0, share + step), total + trial[2], trial[3]
        if haste > 1:                                                                             # the oil has thickened: slow the wall down
            trial = contact.newton(*state[:2], load, share, max(1.0, haste / 4) * drag)
            if trial is not None:
                state, haste, total = trial, max(1.0, haste / 4), total + trial[2]
    state, haste, total = _slowed(contact, state, load, drag, haste, total)
    films = []
    for level in range(levels):
        entry = math.sqrt(2 * float(contact.film(*state[:2])[_middle(contact)]))
        wider = _reach(entry, edge)
        reach = inlet or edge + INLET_REACH * wider
        finer = grid(level, reach, math.hypot(side_edge, root * entry) + SIDE_REACH * wider)
        trial = finer.solve(_moved(contact, state[0], finer), state[1], load, 1.0, haste * drag)
        if trial is None:
            on = lambda grid: f"{grid.shape[0]} by {grid.shape[1] * 2 - 1 if half else grid.shape[1]} nodes"
            raise ElastohydrodynamicConvergenceError(
                f"at full load, wall speed and viscosity Newton's method converged on {on(contact)} and not on the next grid, {on(finer)} "
                f"fitted to the film just found; the largest pressure had reached {float(np.max(state[0]) / state[0][_middle(contact)]):.3g} of the central pressure. "
                f"{_point_advice(oil, elastic)}")
        contact = finer
        state, haste, total = _slowed(contact, trial, load, drag, haste, total + trial[2])
        film = contact.film(*state[:2])
        films.append((float(film[_middle(contact)]), float(np.min(film))))
    before = films[-2] if levels > 1 and along[-2] < along[-1] and sideways[-2] < sideways[-1] else None
    if haste == 1 and before is None:                                                              # no grid was coarser in both directions: one is, now
        coarse = _Point(np.linspace(contact.x[0], contact.x[-1], (along[-1] + 1) // 2), np.linspace(contact.y[0], contact.y[-1], (sideways[-1] + 1) // 2),
                        across, elastic, oil, half)
        trial = coarse.newton(_moved(contact, state[0], coarse), state[1], load, 1.0, drag)
        if trial is not None:
            total, film = total + trial[2], coarse.film(*trial[:2])
            before = float(film[_middle(coarse)]), float(np.min(film))
    change = None if haste > 1 or before is None else max(abs(b / a - 1) for a, b in zip(before, films[-1])) / 3   # the scheme is of second order
    beyond = 0.0
    if inlet is None and haste == 1:                                                               # flooded: the oil goes on outside the grid
        for _ in range(SURROUND_TURNS):
            border, beyond = _surround(contact, contact.film(*state[:2]), across, drag)
            contact.border = border
            trial = contact.solve(np.where(contact.inner, state[0], border), state[1], load - beyond, 1.0, drag)
            if trial is None:
                raise ElastohydrodynamicConvergenceError(f"Newton's method stopped with the oil around the grid. {_point_advice(oil, elastic)}")
            moved, state, total = abs(trial[1] - state[1]), trial, total + trial[2]
            if moved < POINT_TOLERANCE * abs(contact.parabola[0, 0]):
                break
    if haste > 1:
        raise ElastohydrodynamicConvergenceError(
            f"on {contact.shape[0]} nodes along the motion Newton's method stopped at {haste:.3g} times the wall speed (full load and viscosity): the film "
            "is too thin or the oil too thick for this grid. Another node_count, larger first, may get through")
    left = contact.left_over(*state[:2], load - beyond, drag)
    if not left < BALANCE_LIMIT:
        raise ElastohydrodynamicConvergenceError(
            f"the pressure found leaves {left:.2g} of the flow or of the load unbalanced, more than {BALANCE_LIMIT:g}")
    jump = _largest_step(contact, state[0]) * edge * side_edge * math.pi / (1.5 * load)
    if oil.pr is None and elastic and jump > 1:
        raise ElastohydrodynamicConvergenceError(
            f"at full load, wall speed and viscosity neighbouring nodes differ by {jump:.3g} of the Hertz pressure. {_UNBOUNDED}")
    return contact, state[0], state[1], total, state[3], beyond, change


def _slowed(contact, state, load, drag, haste, total):
    """(state, haste, Newton steps) with the wall slowed from ``haste`` times its speed towards 1, as far as Newton follows."""
    factor = 2.0
    while haste > 1.0 and factor > 1.05:
        lower = max(1.0, haste / factor)
        trial = contact.newton(*state[:2], load, 1.0, lower * drag)
        if trial is None:
            factor = math.sqrt(factor)
        else:
            state, haste, total = trial, lower, total + trial[2]
    return state, haste, total


def _reach(entry, edge):
    """``entry``, up to four times that for stiff bodies, whose pressure fades more slowly."""
    return entry * (1 + 3 * _stiffness(entry, edge) ** 2)


def _stiffness(entry, edge):
    """From 0 for a film much thinner than the bodies are flattened to 1 for rigid bodies."""
    return entry**2 / (edge**2 + entry**2)


def _surround(contact, film, across, drag):
    """(pressures at the border of the grid, the load of the oil outside it) of p = 12 mu u |x|/((3 + 2 Rx/Ry) h^2), x < 0, which solves the Reynolds
    equation with constant viscosity between parabolic bodies: far from the contact the gap is one and the pressure is low."""
    scale, h = drag / (3 + 2 / across), max(float(film[_middle(contact)]), 1e-12)
    p = np.where(contact.inner, 0.0, scale * np.maximum(-contact.x, 0.0)[:, None] / film**2)
    s, t = -contact.x[0] / math.sqrt(2 * h), contact.y[-1] / math.sqrt(2 * h * across)
    root = math.sqrt(1 + s * s)
    inside = (math.atan(t) - math.atan(t / root) / root) / (0.5 * math.pi)
    return p, scale * math.pi * math.sqrt(2 * across / h) * (1 - inside)


def _middle(contact):
    return int(np.argmin(np.abs(contact.x))), int(np.argmin(np.abs(contact.y)))


def _moved(contact, p, finer):
    """The pressures between the nodes of ``contact``, linearly; none beyond them."""
    points = np.stack(np.meshgrid(finer.x, finer.y, indexing="ij"), axis=-1)
    return finer.inner * RegularGridInterpolator((contact.x, contact.y), p, bounds_error=False, fill_value=0.0)(points)


def _largest_step(contact, p):
    return max(float(np.max(np.abs(np.diff(p, axis=k)))) for k in (0, 1))


def _point_advice(oil, elastic):
    return _RIGID.replace("cylinders", "bodies") if not elastic else _UNBOUNDED if oil.pr is None else "Another node_count may get through"


@dataclass(frozen=True)
class PointContactResult(ResultSurface):
    """A lubricated circular or elliptic contact; x = y = 0 at the closest point of the undeformed bodies. Arrays are read-only.

    position_x (nx,), position_y (ny,) m, increasing, x along the motion; pressure (nx, ny) Pa; gap (nx, ny) m, the film between the bodies;
    film_fraction (nx, ny), 1 up to the outlet, then what the flow fills. smallest_gap, the smallest at a node, and central_gap (at x = y = 0) in m.
    spike_position, spike_pressure: on the line y = 0, the largest local maximum of the pressure from which it falls steeply or that lies behind a
    dip, or None. hertz_half_widths (a along x, b along y) in m, hertz_pressure in Pa and hertz_approach in m, of the dry contact.
    load_parameter M = F/(E' Rx^2 (2U)^(3/4)), material_parameter L = alpha E' (2U)^(1/4) with U = mu0 u/(E' Rx) (Moes); None for rigid bodies
    without youngs_modulus. film_friction_force {"lower", "upper"}: N, along x, the shear force of the film on that body. force: the load the
    pressure carries, force_beyond_grid of it outside the grid (0 with inlet_length given). iterations: Newton steps in all; residual: the last Newton residual, relative. validity: the numbers behind the warnings.
    statement: what the result assumes, and whether the grid sets the height of the pressure spike, in a line.
    """
    position_x: np.ndarray
    position_y: np.ndarray
    pressure: np.ndarray
    gap: np.ndarray
    film_fraction: np.ndarray
    smallest_gap: float
    central_gap: float
    spike_position: float | None
    spike_pressure: float | None
    hertz_half_widths: tuple | None
    hertz_pressure: float | None
    hertz_approach: float | None
    load_parameter: float | None
    material_parameter: float | None
    force: float
    force_beyond_grid: float
    film_friction_force: Mapping
    iterations: int
    residual: float
    validity: Mapping
    statement: str

    UNITS = MappingProxyType({
        "position_x": "m", "position_y": "m", "pressure": "Pa", "gap": "m", "film_fraction": "1", "smallest_gap": "m", "central_gap": "m",
        "spike_position": "m", "spike_pressure": "Pa", "hertz_half_widths": "m", "hertz_pressure": "Pa", "hertz_approach": "m",
        "load_parameter": "1", "material_parameter": "1", "force": "N", "force_beyond_grid": "N", "film_friction_force": "N", "residual": "1"})


def _point_validity(contact, p, film, oil, hertz, edges, barus, inlet, to_slope, beyond, grid_error):
    """The numbers behind the warnings; ``hertz`` is p_H in P0, ``edges`` a/c and b/c, ``beyond`` the load missed outside the grid."""
    entry = math.sqrt(2 * float(film[_middle(contact)]))
    needed = edges[0] + INLET_NEEDED * _reach(entry, edges[0])
    slopes = np.hypot(np.gradient(film, contact.x, axis=0), np.gradient(film, contact.y, axis=1))
    slope = float(np.max(slopes[p > 1e-2 * np.max(p)])) * to_slope
    jump = _largest_step(contact, p) / hertz
    out = {"pressure_viscosity_exponent": oil.alpha * hertz, "gap_slope": slope, "spike_step": jump,
           "inlet_length_ratio": None if inlet is None else inlet / needed,
           "contact_width_ratio": edges[0] * to_slope, "roelands_exponent": oil.z,
           "film_lost_beyond_grid": 2 * beyond * _stiffness(entry, edges[0]) ** 2,                 # between rigid bodies h goes as 1/F^2
           "grid_error": grid_error, "edge_pressure_step": _step_at_the_edge(p, inlet is None)}
    _oil_warnings(out, barus)
    if out["edge_pressure_step"] > EDGE_LIMIT:
        _warn("edge_pressure_step", f"the grid ends inside the contact: next to its edge the pressure falls by {out['edge_pressure_step']:.2g} of its largest value, above "
              f"{EDGE_LIMIT:g}. The film near that edge is wrong")
    if slope > SLOPE_LIMIT:
        _warn("gap_slope", f"the gap slope reaches {slope:.3g} in the loaded film, above {SLOPE_LIMIT:g}: the Reynolds equation and the parabolic gap do not hold")
    if out["contact_width_ratio"] > WIDTH_LIMIT:
        _warn("contact_width_ratio", f"the contact's half width is {out['contact_width_ratio']:.3g} of the reduced radius, above {WIDTH_LIMIT:g}: the bodies do not deform as "
              "half-spaces and the gap between them is no paraboloid")
    if grid_error is not None and grid_error > GRID_LIMIT:
        _warn("grid_error", f"the film changed so much from the coarser grid to this one that its error is about {grid_error:.2g} of itself, above {GRID_LIMIT:g}; "
              f"the true error may be several times this. Raise node_count; the next grid is {2 * max(contact.shape[0], 2 * contact.shape[1] - 1) - 1} "
              "(with 257 nodes half of the contacts tried took less than 26 s, the longest half an hour)")
    if grid_error is None:
        _warn("grid_error", "the error of the film is not estimated, because the coarser grid it is compared with did not converge. Raise node_count")
    if inlet is not None and out["inlet_length_ratio"] < 1:
        _warn("inlet_length_ratio", f"the inlet is {out['inlet_length_ratio']:.3g} of the length a flooded inlet needs: the film is starved by the start of the grid; "
              "raise inlet_length, or leave it out")
    if out["film_lost_beyond_grid"] > LOST_LIMIT:
        _warn("film_lost_beyond_grid", f"the film is too thin by about {out['film_lost_beyond_grid']:.2g} of itself, more than {LOST_LIMIT:g}: the pressure between stiff bodies fades "
              "slowly, and oil outside the grid would carry a part of the load")
    return MappingProxyType(out)


def _coarse_spike(step):
    return "" if step <= POINT_STEP_LIMIT else (f" Neighbouring nodes differ by {step:.2g} of the Hertz pressure: the grid sets the height of the "
                                                "pressure spike, and the film is hardly affected.")


def _step_at_the_edge(p, inlet):
    """The largest pressure step between the outermost nodes of the grid and the next ones, over the largest pressure; at the inlet only with ``inlet``
    (one that was given has its own warning)."""
    steps = [p[-2] - p[-1], p[:, -2] - p[:, -1]] + [p[1] - p[0]] * inlet
    return max(float(np.max(np.abs(s))) for s in steps) / float(np.max(p))


def _mirrored(field):
    return np.concatenate([field[:, :0:-1], field], axis=1)


def solve_point_contact(*, reduced_radius, force, wall_velocity, dynamic_viscosity, youngs_modulus=None, poisson_ratio=None,
                        compressibility="dowson-higginson", inlet_length=None, node_count=129, rigid=False):
    """Solve the steady isothermal lubricated circular or elliptic contact of two bodies; returns a PointContactResult.

    reduced_radius: (Rx, Ry) in m, along and across the motion, 1/Rx = 1/Rx1 + 1/Rx2 and 1/Ry = 1/Ry1 + 1/Ry2 (a hollow side has a negative radius);
        a ball on a plate has (R, R). The motion runs along one of the two directions of principal curvature.
    force: the load F in N, > 0. wall_velocity: (lower, upper) in m/s along x, as in solve_line_contact.
    dynamic_viscosity, youngs_modulus, poisson_ratio, compressibility, rigid: as in solve_line_contact.
    inlet_length: how far upstream of x = 0 the oil fills the gap, in m; None takes a length that floods the contact.
    node_count: nodes along and across the rectangle, one number or two, at least 33; the number across is odd.
    The surfaces are taken as smooth. Raises ElastohydrodynamicConvergenceError if no solution is reached, ValueError for invalid input, and warns
    (ElastohydrodynamicWarning) where the result cannot be trusted.
    """
    refuse_text("reduced_radius", reduced_radius)
    if np.shape(reduced_radius) != (2,):
        raise ValueError("reduced_radius must be two radii, along and across the motion")
    radius, beside = (_number(r, "reduced_radius") for r in reduced_radius)
    load = _number(force, "force")
    lower, upper, viscosity, modulus = _inputs(wall_velocity, dynamic_viscosity, compressibility, youngs_modulus, poisson_ratio, rigid)
    counts = (node_count, node_count) if np.ndim(node_count) == 0 else tuple(node_count)
    if len(counts) != 2 or any(isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 33 for n in counts) or counts[1] % 2 == 0:
        raise ValueError("node_count must be one or two whole numbers, at least 33, and the one across the motion odd")

    across, mu, speed = beside / radius, _Oil(viscosity, compressibility, 1.0).mu, 0.5 * abs(lower + upper)
    dry = None if modulus is None else _hertz_ellipse(across, load / radius**2, modulus)
    a, b = (0.0, 0.0) if rigid else (dry[0] * radius, dry[1] * radius)
    rigid_film = 2 * beside * (12 * math.pi * mu * speed * radius / ((3 + 2 / across) * load)) ** 2     # half of the full film between rigid bodies
    entry = math.sqrt(2 * radius * rigid_film)
    c, c_y = math.hypot(a, entry), math.hypot(b, entry * math.sqrt(across))
    unit, thickness = 1.5 * load / (math.pi * c * c_y), c**2 / radius
    oil = _Oil(viscosity, compressibility, unit)
    elastic = 0.0 if rigid else 2 * unit * radius / (math.pi * modulus * c)
    drag = 12 * mu * speed * radius**2 / (unit * c**3)
    inlet = None if inlet_length is None else _number(inlet_length, "inlet_length") / c
    if inlet is not None and inlet < 1.5:
        raise ValueError(f"inlet_length must be at least one and a half times the contact's half width, here {1.5 * c:.4g} m")
    first = rigid_film / thickness if rigid else max(rigid_film, 1.5 * radius * math.sqrt(2 * mu * speed / (modulus * radius))) / thickness
    contact, p, h0, iterations, residual, beyond, grid_error = _calculate_point(
        oil, across, elastic, (a / c, b / c), load / (unit * c**2), drag, inlet, [int(n) for n in counts],
        first)

    film = contact.film(p, h0)
    along, _ = contact.flow(p, film, 1.0, drag)
    hertz = c * c_y / (a * b) if a else 1.0
    spike = _spike(_Line(contact.x, oil), p[:, 0])
    validity = _point_validity(contact, p, film, oil, hertz, (a / c, b / c), isinstance(viscosity, BarusViscosity), inlet, c / radius,
                               0.0 if beyond else _surround(contact, film, across, drag)[1] * unit * c**2 / load, grid_error)
    fraction = np.ones(contact.shape)
    for j in np.flatnonzero(np.any(p > 0, axis=0)):
        last = int(np.flatnonzero(p[:, j] > 0)[-1]) + 1
        fraction[last:, j] = np.minimum(1.0, along[last - 1, j] / film[last:, j])
    sign = 1.0 if lower + upper > 0 else -1.0
    shear, push = 0.0, 0.0
    plain = _Oil(viscosity, compressibility, 1.0)
    for j, width in enumerate(contact.weight[1] / contact.dx * c):
        one, two = _wall_shear(contact.x * c, p[:, j] * unit, film[:, j] * thickness, fraction[:, j], plain, mu, upper - lower)
        shear, push = shear + float(width) * one, push + sign * float(width) * two
    turn = (lambda f: f) if sign > 0 else (lambda f: f[::-1])
    whole = lambda f: readonly_copy(turn(_mirrored(f)))
    x, y = contact.x * c, contact.y * c
    smallest = float(np.min(film)) * thickness
    _too_thin(smallest)
    parameters = (None, None)
    if modulus is not None:
        twice = 2 * mu * speed / (modulus * radius)
        parameters = load / (modulus * radius**2 * twice**0.75), oil.alpha / unit * modulus * twice**0.25
    return PointContactResult(
        position_x=readonly_copy(turn(sign * x)), position_y=readonly_copy(np.concatenate([-y[:0:-1], y])), pressure=whole(p * unit),
        gap=whole(film * thickness), film_fraction=whole(fraction), smallest_gap=smallest,
        central_gap=float(PchipInterpolator(contact.x, film[:, 0])(0.0)) * thickness,
        spike_position=None if spike is None else sign * float(x[spike[0]]), spike_pressure=None if spike is None else float(p[spike[0], 0]) * unit,
        hertz_half_widths=None if dry is None else (dry[0] * radius, dry[1] * radius), hertz_pressure=None if dry is None else dry[2],
        hertz_approach=None if dry is None else dry[3] * radius, load_parameter=parameters[0], material_parameter=parameters[1],
        force=(float(np.sum(contact.weight * p)) + beyond) * unit * c**2, force_beyond_grid=beyond * unit * c**2,
        film_friction_force=MappingProxyType({"lower": shear - push, "upper": -shear - push}), iterations=iterations, residual=residual,
        validity=validity, statement=_smooth(smallest) + _coarse_spike(validity["spike_step"]))
