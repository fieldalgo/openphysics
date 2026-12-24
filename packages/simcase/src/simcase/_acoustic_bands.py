# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One-third octave band values of a power coefficient (transmission, absorption) from its values at single frequencies.

The bands are the base-ten ones of IS 6964:2001 (the Indian adoption of IEC 61260:1995), clauses 3.2, 3.5 and 3.7: G = 10^(3/10),
exact midband frequencies 1000 G^(x/3) Hz, edges at G^(-1/6) and G^(1/6) of them. The band value is the mean of the coefficient
over frequency between the edges: what a source with the same power in every hertz gives. In decibels, the mean comes first.

``band_average`` integrates the values as they are (trapezoid). A resonance narrower than the step makes that wrong, and halving the
step can miss it: a peak midway between two frequencies is passed over by both. So the complex amplitude, which is nearly a
rational function of frequency, is fitted by the AAA algorithm (Nakatsukasa, Sete, Trefethen, SIAM J. Sci. Comput. 40, A1494,
2018), and the band is reported as unresolved where the fitted curve has another band value. The fit judges; it is never the value. A fit
with too many terms for its frequencies goes through all of them and says nothing about what lies between: it calls no band resolved. Nor does one that fails to predict the frequencies that are left out of it in turn."""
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
#: a fit calls a band resolved only with at most this many terms per frequency, and with at least so many frequencies (steps) in the band. With
#: 14 terms for 33 frequencies one went through all to 1e-9 and was 100 % off between them, in bands wrong by up to 57 dB
MOST_TERMS, LEAST_STEPS = 0.4, 3
#: every so many-th frequency is left out in turn, and the fit of the others predicts it to this share of the largest amplitude in the band (of 1
#: for a reflection factor): films in a duct gave a fit with 0.34 terms per frequency and a band 55 dB wrong that only this shows
LEFT_OUT, PREDICTED = 5, 1e-3
#: a fitted amplitude above 1 by more, where the solved ones are not, is no wave: the band is not judged
LARGEST_EXCESS = 1e-3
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


def band_frequencies(first, last, frequencies_per_band):
    """The frequencies in Hz that solve the one-third octave bands from ``first`` to ``last`` (nominal midband frequencies in Hz)
    with ``frequencies_per_band`` equal steps in each; neighbouring bands share their edge."""
    ends = index(float(first)), index(float(last))
    if None in ends or ends[1] < ends[0] or frequencies_per_band != int(frequencies_per_band) or frequencies_per_band < 1:
        raise ValueError("band_frequencies: two nominal midband frequencies such as 100 and 3150, the lower one first, and a whole number of steps")
    return sweep(*ends, int(frequencies_per_band))


# ----------------------------------------------------------------------------- the fit

def _null_vector(matrix):
    """The unit vector w with the smallest |matrix w|. NumPy returns the rows of V^H, so the last one is conjugated; no pressure is."""
    return np.linalg.svd(matrix)[2][-1].conj()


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
            weights = _null_vector(loewner)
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
    """(the mean of the fitted amplitude's square over the band, its largest size at the points of that mean)."""
    x, w = np.polynomial.legendre.leggauss(12)
    ends = _breaks(low, high, poles)
    half, middle = np.diff(ends) / 2, (ends[1:] + ends[:-1]) / 2
    points = (middle[:, None] + half[:, None] * x).ravel()
    size = np.abs(fit(points))
    return float(np.sum(size ** 2 * (half[:, None] * w).ravel())) / (high - low), float(size.max())


def _left_out(points, values):
    """How far the fit of the other frequencies is from each value, (N,), every ``LEFT_OUT``-th left out in turn; the two ends never are."""
    off, turn = np.zeros(len(points)), np.arange(len(points)) % LEFT_OUT
    turn[[0, -1]] = -1
    for k in range(LEFT_OUT):
        out = turn == k
        off[out] = np.abs(RationalFit(points[~out], values[~out])(points[out]) - values[out])
    return off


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


def _predicted(astray, f, a, low, high, loss):
    """The largest error of a prediction in the band, over the largest amplitude there for a transmission, over 1 for a reflection."""
    own = (f >= low) & (f <= high)
    size = np.abs(a[own]).max() if loss else 1.0
    return float(astray[own].max() / size) if size > 0 else 0.0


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
    "resolution", "fitted_value", "resonances", "advised_steps", "impossible", "doubt"}``: ``value`` is None with a ``reason`` where the frequencies do
    not cover the band; ``resolution`` is "resolved", "unresolved" or "not judged", the last also where the fitted wave is
    larger than the one that arrives (``impossible``) and where the fit cannot vouch for the band: ``doubt`` says why, with fewer than 3 steps in the
    band, more than 0.4 terms in the fit per frequency, or a fit that does not predict the frequencies left out of it. An unresolved band stays so then, without a ``fitted_value``."""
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
            astray = _left_out(f[good], a[good]) if fit.settled else None
            crowded = len(fit.z) > MOST_TERMS * good.sum()
            passive = np.abs(a[good]).max() <= 1 + LARGEST_EXCESS
    slack = 1e-9
    first = math.floor(10 * math.log10(f[0] / 1000.0) + 0.5)
    last = math.floor(10 * math.log10(f[-1] / 1000.0) + 0.5)
    out = []
    for x in range(first - 1, last + 2):
        low, high = edge(x), edge(x + 1)
        if not np.any((f > low * (1 + slack)) & (f < high * (1 - slack))):
            continue                                                         # at most an edge of it
        row = {"nominal": nominal(x), "midband": midband(x), "lower": low, "upper": high, "value": None, "reason": None, "resolution": None,
               "fitted_value": None, "resonances": [], "advised_steps": None, "impossible": False, "doubt": None}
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
        # like with like: the amplitude's own band mean from the same frequencies, against that of its fit
        power = np.interp(held, f[good], np.abs(a[good]) ** 2)
        own, (size, largest) = _trapezoid(held, power), _fitted_mean(fit, low, high, poles)
        if largest > 1 + LARGEST_EXCESS and passive:
            row["resolution"], row["impossible"] = "not judged", True
            continue
        own, fitted = (own, size) if transmission_loss else (1 - own, 1 - size)
        if len(held) - 1 < LEAST_STEPS:
            row["doubt"] = f"fewer than {LEAST_STEPS} frequencies per band"
        elif crowded:
            row["doubt"] = f"the fit takes {len(fit.z)} terms for {good.sum()} frequencies, too many to say what lies between them"
        elif _predicted(astray, f[good], a[good], low * (1 - slack), high * (1 + slack), transmission_loss) > PREDICTED:
            row["doubt"] = "the fit does not predict a frequency it is not shown"
        else:
            row["fitted_value"] = _value(mean * fitted / own if own > 0 else fitted, True) if transmission_loss else mean + fitted - own
        row["resolution"] = "unresolved" if _far(own, fitted, transmission_loss) > 1 else "not judged" if row["doubt"] else "resolved"
        if row["resolution"] == "unresolved":
            advised = _advice(fit, low, high, poles, fitted, transmission_loss, not transmission_loss)
            row["advised_steps"] = advised and max(advised, len(held) + len(held) % 2)               # never fewer than were solved
            step = float(np.diff(held).max())
            row["resonances"] = sorted((float(p.real), 2 * abs(float(p.imag))) for p in poles if low <= p.real <= high and 2 * abs(p.imag) < 2 * step)
    return out


def _value(mean, loss):
    if not loss:
        return mean
    return -10 * math.log10(mean) if mean > 0 else math.inf


# ----------------------------------------------------------------------------- in a document

DEFINITION = ("means over frequency (the same power in every hertz) between the edges of base-ten one-third octave bands, IS 6964:2001 = IEC 61260:1995")


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def frequency_slots(p, slot):
    """The ``frequency`` slot ``slot`` with the form ``{"bands": {...}}`` beside its own, and the slots inside."""
    f, b = f"{p}.frequency", f"{p}.frequency.bands"
    edges = {"kind": "quantity", "quantity": "frequency", "forms": ["QS"], "required": True}
    return [{**slot, "forms": [*slot["forms"], "OBJECT"]}, {"pattern": b, "kind": "structural", "forms": ["OBJECT"], "required": True},
            {"pattern": f"{b}.from", **edges}, {"pattern": f"{b}.to", **edges},
            {"pattern": f"{b}.frequencies_per_band", "kind": "quantity", "quantity": "frequencies_per_band", "forms": ["BC"], "required": True},
            {"pattern": f"{b}.accept", "kind": "accept"}]


def spec(p):
    """The ``bands`` of the entry's ``frequency``, or None."""
    f = p.get("frequency")
    return f.get("bands") if isinstance(f, dict) else None


def frequencies(p):
    """The frequencies of the entry's ``bands``, in Hz."""
    b = spec(p)
    return band_frequencies(b["from"], b["to"], b["frequencies_per_band"])


def _steps_that_fit(count, most):
    return (most - 1) // count


def validate(p, path, most, averaged=("transmission", "absorption")):
    """Every check of the bands. ``averaged``: the keys whose results can be averaged."""
    b, asked = spec(p), [key for key in averaged if (p.get(key) or {}).get("bands")]
    if b is None:
        return
    at = f"{path}.frequency.bands"
    if not any(p.get(key) for key in averaged):
        _refuse(f"there is nothing to average: bands need {' or '.join(averaged)}", at)
    if asked:
        _refuse("frequency gives the bands already; leave this out", f"{path}.{asked[0]}.bands")
    ends = {}
    for key in ("from", "to"):
        ends[key] = index(b[key])
        if ends[key] is None:
            near = round(10 * math.log10(b[key] / 1000.0)) if b[key] > 0 and math.isfinite(b[key]) else 0
            _refuse(f"{b[key]:.6g} Hz is no nominal midband frequency of a one-third octave band; near it are "
                    f"{', '.join(f'{nominal(x):g}' for x in (near - 1, near, near + 1))} Hz", f"{at}.{key}", "E-DOMAIN")
    if ends["to"] < ends["from"]:
        _refuse(f"{b['to']:g} Hz lies below from, {b['from']:g} Hz", f"{at}.to", "E-DOMAIN")
    steps, count = b["frequencies_per_band"], ends["to"] - ends["from"] + 1
    if steps < 2:
        _refuse("at least 2: a smooth curve needs about 4, a resonance a step no wider than itself", f"{at}.frequencies_per_band", "E-DOMAIN")
    if steps * count + 1 > most:
        fits = _steps_that_fit(count, most)
        _refuse(f"{count} bands of {steps} steps are {steps * count + 1} frequencies, above {most}; " + (f"these bands fit with {fits}, or " if fits >= 2 else "")
                + "solve the bands in several runs", f"{at}.frequencies_per_band", "E-DOMAIN")


def wanted(p, key):
    """Whether the result of ``key`` is averaged."""
    return bool(p.get(key)) and (spec(p) is not None or bool(p[key].get("bands")))


NAMES = {"transmission": "transmission_loss", "absorption": "sound_absorption_coefficient"}


def rows(doc, p, path, key, frequency, coefficient, amplitude):
    """The band rows of ``key``, with ``W-BAND-RESOLUTION`` noted for each band that is unresolved or not judged."""
    from ._porous_absorbers import accepted, note
    loss = key == "transmission"
    found = band_average(frequency, coefficient, amplitude, transmission_loss=loss)
    b = spec(p)
    if b is not None:                                                         # one row per band asked for
        found = [r for r in found if index(b["from"]) <= index(r["nominal"]) <= index(b["to"])]
    unit = " dB" if loss else ""
    for r in found:
        if r["value"] is None or r["resolution"] == "resolved":
            continue
        where, what = f"{path}.frequency", f"{NAMES[key]} in the {r['nominal']:g} Hz band"
        if r["resolution"] == "not judged":
            why = (f"fewer than {LEAST_POINTS} frequencies" if len(frequency) < LEAST_POINTS else r["doubt"] or (
                "the fit between the frequencies is larger than the wave that arrives" if r["impossible"] else "no fit through the frequencies settles"))
            message = (f"{what} is {r['value']:.4g}{unit}, not judged: {why}, so a resonance between two of them would go unseen. "
                       "Solve again with more frequencies per band and compare")
        else:
            message = f"{what} is {r['value']:.4g}{unit} from the frequencies solved"
            if r["doubt"]:
                message += f", which do not resolve it; what it would be is not known ({r['doubt']})"
            else:
                message += f", but about {r['fitted_value']:.4g}{unit} with what lies between them"
                if r["resonances"]:
                    f0, width = min(r["resonances"], key=lambda v: v[1])
                    message += f": a resonance near {f0:.5g} Hz is about {width:.2g} Hz wide"
            message += (f". Solve again with about {r['advised_steps']} frequencies per band and read the warning again" if r["advised_steps"] else
                        ". Solve again with more frequencies per band and read the warning again")
        note(doc, "W-BAND-RESOLUTION", where, message, accepted(doc, path, "frequency", "bands"))
    return found


def summary(p, held):
    """``held`` {key: rows} as the summary gives them."""
    from .results_common import value_object as vo
    out = {"definition": DEFINITION}
    if spec(p) is not None:
        out["frequencies_per_band"] = int(spec(p)["frequencies_per_band"])
    for key, found in held.items():
        name = NAMES[key]
        value = lambda v: None if v is None or not math.isfinite(v) else vo(float(v), name)
        out[name] = [{"nominal_frequency": vo(r["nominal"], "frequency"), "midband_frequency": vo(r["midband"], "frequency"),
                      "lower_edge": vo(r["lower"], "frequency"), "upper_edge": vo(r["upper"], "frequency"), "value": value(r["value"]),
                      **({"reason": r["reason"]} if r["reason"] else {"resolution": r["resolution"], "fitted_value": value(r["fitted_value"])}),
                      **({"resonances": [{"frequency": vo(f, "frequency"), "width": vo(w, "frequency")} for f, w in r["resonances"]],
                          "advised_frequencies_per_band": r["advised_steps"]} if r["resolution"] == "unresolved" else {})} for r in found]
    return out


def lines(held):
    """The band values as the run prints them."""
    out = []
    for key, found in held.items():
        unit = " dB" if key == "transmission" else ""
        out.append(f"{NAMES[key].replace('_', ' ')} per one-third octave band:")
        out += [f"  {r['nominal']:g} Hz: " + (f"no value ({r['reason']})" if r["value"] is None else f"{r['value']:.4g}{unit}"
                                              + ("" if r["resolution"] == "resolved" else f" ({r['resolution']}, see W-BAND-RESOLUTION)")) for r in found]
        held_rows = [r["resolution"] for r in found if r["value"] is not None]
        out.append("  of these " + ", ".join(f"{held_rows.count(what)} {what}" for what in ("resolved", "unresolved", "not judged")))
    return out
