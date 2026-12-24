# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One-third octave band values of a power coefficient (transmission, absorption) from its values at single frequencies.

The bands are the base-ten ones of IS 6964:2001 (the Indian adoption of IEC 61260:1995), clauses 3.2, 3.5 and 3.7: G = 10^(3/10),
exact midband frequencies 1000 G^(x/3) Hz, edges at G^(-1/6) and G^(1/6) of them. The band value is the mean of the coefficient
over frequency between the edges: what a source with the same power in every hertz gives. In decibels, the mean comes first.

``band_average`` integrates the values as they are (trapezoid). A resonance narrower than the step makes that wrong, and halving the
step can miss it: a peak midway between two frequencies is passed over by both. So the complex amplitude, which is nearly a
rational function of frequency, is fitted by the AAA algorithm (Nakatsukasa, Sete, Trefethen, SIAM J. Sci. Comput. 40, A1494,
2018), and the band is reported as unresolved where the fitted curve has another band value. The fit judges; it is never the value."""
import math

import numpy as np

from .diagnostics import DocumentError

#: a decade of nominal midband frequencies (table A.1 there), of the bands x = 0 to 9 at 1 to 8 kHz
NOMINAL = (1.0, 1.25, 1.6, 2.0, 2.5, 3.15, 4.0, 5.0, 6.3, 8.0)
#: a band value and its fitted one that differ by more are unresolved: in dB for a transmission loss, else in the coefficient
DECIBELS, SHARE = 0.5, 0.02
#: fewest frequencies a fit is made on
LEAST_POINTS = 8
#: the fit stops at this residual over the largest value; it is settled at or below the second with at most half as many
#: terms as there are frequencies
FIT_TOLERANCE, SETTLED = 1e-9, 1e-5
#: most steps in a band that are ever advised
MOST_STEPS = 1000


def edge(j):
    """Edge j of all bands in Hz: band x lies between edges x and x + 1. Neighbours share the number itself."""
    return 1000.0 * 10.0 ** ((2 * j - 1) / 20)


def midband(x):
    return 1000.0 * 10.0 ** (x / 10)


def nominal(x):
    value = NOMINAL[x % 10] * 10.0 ** (3 + x // 10)
    return float(f"{value:.6g}")


def index(frequency):
    """The band x of a nominal midband frequency, or None."""
    x = round(10 * math.log10(frequency / 1000.0)) if frequency > 0 else None
    return x if x is not None and abs(nominal(x) / frequency - 1) < 1e-9 else None


def sweep(first, last, steps):
    """The frequencies of the bands ``first`` to ``last`` (x) with ``steps`` equal steps in each, the edges shared."""
    out = [edge(first)]
    for x in range(first, last + 1):
        out += np.linspace(edge(x), edge(x + 1), steps + 1)[1:-1].tolist() + [edge(x + 1)]
    return out


# ----------------------------------------------------------------------------- the fit

class RationalFit:
    """A rational function through ``values`` (complex) at ``points`` in barycentric form; ``settled`` says whether it holds."""

    def __init__(self, points, values):
        z, f = np.asarray(points, dtype=float), np.asarray(values, dtype=complex)
        self.centre, self.scale = (z[0] + z[-1]) / 2, max((z[-1] - z[0]) / 2, np.finfo(float).tiny)
        z = (z - self.centre) / self.scale
        size = np.abs(f).max(initial=0.0)
        most = len(z) // 2
        chosen, rest, fitted = [], np.ones(len(z), dtype=bool), np.full(len(z), f.mean())
        self.settled = size == 0.0
        self.z, self.f, self.w = z[:1], f[:1], np.ones(1)
        while len(chosen) < most and size > 0.0:
            chosen.append(int(np.argmax(np.where(rest, np.abs(f - fitted), -1.0))))
            rest[chosen[-1]] = False
            cauchy = 1.0 / (z[rest, None] - z[chosen][None, :])
            loewner = (f[rest, None] - f[chosen][None, :]) * cauchy
            weights = np.linalg.svd(loewner)[2][-1].conj()
            self.z, self.f, self.w = z[chosen], f[chosen], weights
            with np.errstate(divide="ignore", invalid="ignore"):
                fitted = f.copy()
                fitted[rest] = (cauchy @ (weights * f[chosen])) / (cauchy @ weights)
            residual = np.abs(f - fitted).max() / size
            self.settled = bool(residual <= SETTLED)
            if residual <= FIT_TOLERANCE:
                break

    def __call__(self, points):
        z = (np.asarray(points, dtype=float) - self.centre) / self.scale
        with np.errstate(divide="ignore", invalid="ignore"):
            cauchy = 1.0 / (z[:, None] - self.z[None, :])
            out = (cauchy @ (self.w * self.f)) / (cauchy @ self.w)
        for i, at in zip(*np.nonzero(z[:, None] == self.z[None, :])):
            out[i] = self.f[at]
        return out

    def poles(self):
        """Complex poles in Hz."""
        from scipy.linalg import eigvals
        m = len(self.z)
        if m < 2:
            return np.zeros(0, dtype=complex)
        a, b = np.zeros((m + 1, m + 1), dtype=complex), np.eye(m + 1)
        a[0, 1:], a[1:, 0], b[0, 0] = self.w, 1.0, 0.0
        a[np.arange(1, m + 1), np.arange(1, m + 1)] = self.z
        found = eigvals(a, b)
        return found[np.isfinite(found)] * self.scale + self.centre


def _breaks(low, high, poles):
    """Break points between which the fitted curve is smooth: they close in on every pole near the band."""
    out = {low, high}
    for p in poles:
        reach = max(abs(p.imag), 1e-9 * high)
        if not low - (high - low) <= p.real <= high + (high - low):
            continue
        step = reach
        out.add(p.real)
        while step < high - low:
            out |= {p.real - step, p.real + step}
            step *= 2
    return np.array(sorted(v for v in out if low <= v <= high))


def _fitted_mean(fit, low, high, poles):
    x, w = np.polynomial.legendre.leggauss(12)
    ends = _breaks(low, high, poles)
    half, middle = np.diff(ends) / 2, (ends[1:] + ends[:-1]) / 2
    points = (middle[:, None] + half[:, None] * x).ravel()
    return float(np.sum(np.abs(fit(points)) ** 2 * (half[:, None] * w).ravel())) / (high - low)


def _trapezoid(x, y):
    return float(np.sum(np.diff(x) * (y[1:] + y[:-1])) / 2 / (x[-1] - x[0]))


# ----------------------------------------------------------------------------- the average

def _far(one, two, loss):
    """How far two band means are apart, over what is allowed."""
    if not loss:
        return abs(one - two) / SHARE
    if one <= 0 or two <= 0:
        return 0.0 if one == two else math.inf
    return abs(10 * math.log10(one / two)) / DECIBELS


def _advice(fit, low, high, poles, exact, loss, reflected):
    """The fewest steps in the band, a multiple of 2, whose band value holds, for the fitted curve, with room to spare."""
    steps = 2
    while steps <= MOST_STEPS:
        x = np.linspace(low, high, steps + 1)
        y = np.abs(fit(x)) ** 2
        if _far(1 - _trapezoid(x, y) if reflected else _trapezoid(x, y), exact, loss) <= 0.5 and (high - low) / steps <= _narrowest(low, high, poles):
            return steps
        steps += 2
    return None


def _narrowest(low, high, poles):
    inside = [2 * abs(p.imag) for p in poles if low <= p.real <= high]
    return min(inside, default=math.inf)


def band_average(frequency, coefficient, amplitude=None, *, transmission_loss=False):
    """The one-third octave band values of a power ``coefficient`` given at each ``frequency`` (Hz, any order).

    ``coefficient``: transmission or absorption, None where there is no value. ``amplitude``: complex, with the square of its size the
    coefficient of transmission, or for ``transmission_loss=False`` the reflection factor R with coefficient 1 - |R|^2; it lets
    each band be judged. With ``transmission_loss`` the result is -10 log10 of the mean and carries the unit dB.

    A list with one entry per band that the frequencies touch, each ``{"nominal", "midband", "lower", "upper", "value", "reason",
    "resolution", "fitted_value", "resonances", "advised_steps"}``: ``value`` is None with a ``reason`` where the frequencies do not cover the
    band; ``resolution`` is "resolved", "unresolved" or "not judged"."""
    f = np.asarray(frequency, dtype=float)
    if f.ndim != 1 or len(f) != len(coefficient) or len(f) and not (np.isfinite(f).all() and (f > 0).all()) or len(set(f.tolist())) != len(f):
        raise ValueError("band_average: frequency holds different finite values above 0 Hz, one for each coefficient")
    if amplitude is not None and len(amplitude) != len(f):
        raise ValueError("band_average: amplitude holds one value for each frequency")
    if not len(f):
        return []
    order = np.argsort(f)
    f, c = f[order], [coefficient[i] for i in order]
    fit = poles = None
    if amplitude is not None:
        a = np.array([np.nan if coefficient[i] is None or amplitude[i] is None else complex(amplitude[i]) for i in order], dtype=complex)
        good = np.isfinite(a)
        if good.sum() >= LEAST_POINTS:
            fit = RationalFit(f[good], a[good])
            poles = fit.poles() if fit.settled else None
    slack = 1e-9
    first = math.floor(10 * math.log10(f[0] / 1000.0) + 0.5)
    last = math.floor(10 * math.log10(f[-1] / 1000.0) + 0.5)
    out = []
    for x in range(first - 1, last + 2):
        low, high = edge(x), edge(x + 1)
        if not np.any((f > low * (1 + slack)) & (f < high * (1 - slack))):
            continue                                                         # at most an edge of it
        row = {"nominal": nominal(x), "midband": midband(x), "lower": low, "upper": high, "value": None, "reason": None, "resolution": None,
               "fitted_value": None, "resonances": [], "advised_steps": None}
        out.append(row)
        if f[0] > low * (1 + slack) or f[-1] < high * (1 - slack):
            row["reason"] = f"the frequencies do not reach from edge to edge, {low:.6g} to {high:.6g} Hz"
            continue
        i, j = np.searchsorted(f, low * (1 + slack), side="right") - 1, np.searchsorted(f, high * (1 - slack), side="left")
        if any(v is None for v in c[i:j + 1]):
            row["reason"] = "there is no coefficient at a frequency of the band"
            continue
        held, y = np.clip(f[i:j + 1], low, high), np.array(c[i:j + 1], dtype=float)
        y[0], y[-1] = np.interp([low, high], f[i:j + 1], y)
        held[0], held[-1] = low, high
        mean = _trapezoid(held, y)
        row["value"] = _value(mean, transmission_loss)
        if poles is None:
            row["resolution"] = "not judged"
            continue
        size = _fitted_mean(fit, low, high, poles)
        fitted = size if transmission_loss else 1 - size
        row["fitted_value"] = _value(fitted, transmission_loss)
        row["resolution"] = "unresolved" if _far(mean, fitted, transmission_loss) > 1 else "resolved"
        if row["resolution"] == "unresolved":
            row["advised_steps"] = _advice(fit, low, high, poles, fitted, transmission_loss, not transmission_loss)
            step = float(np.diff(held).max())
            row["resonances"] = sorted((float(p.real), 2 * abs(float(p.imag))) for p in poles if low <= p.real <= high and 2 * abs(p.imag) < 2 * step)
    return out


def _value(mean, loss):
    if not loss:
        return mean
    return -10 * math.log10(mean) if mean > 0 else math.inf
