# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Fatigue crack growth life by the Paris law from a table of stress intensity factors.

Import this submodule explicitly; see docs/packages/galerkin/crack_growth.md for the contract.

The table gives k(a), the stress intensity factor at a load factor of 1, at crack lengths a_0 < a_1 < ... One pass
through the load history advances the crack by the sum over its rainflow cycles

    da/dB = v sum_i n_i (k(a) s_i / K_ref)^m,
    s_i = (P_max - max(P_min, 0)) / (1 - R)^(1 - gamma),     R = max(P_min, 0) / P_max

(gamma = 1 without the Walker correction), over the cycles whose range k(a) (P_max - max(P_min, 0)) exceeds the
threshold. Between table points log k is linear in log a, k = k_0 (a / a_0)^b, so between the lengths at which a
cycle crosses the threshold the number of passes is a closed form,

    B = a_0 / (v S (k_0 / K_ref)^m) ((a / a_0)^(1 - b m) - 1) / (1 - b m),     S = sum_i n_i s_i^m,

with the logarithm in place of the last factor when b m = 1. Nothing is stepped in time.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

from ._public import ResultSurface, refuse_text
from .core.checks import positive_real, real_array
from .fatigue import RainflowCycles, rainflow_count

__all__ = ["CrackGrowthLife", "CrackGrowthScaleWarning", "crack_growth_life"]

# Bounds of the check for an input in another unit: chosen for plausibility, not taken from a publication.
_FAR = 1e3              # K, the threshold and the toughness of one crack lie closer together than this factor
_SLOW, _FAST = 1e-16, 0.1       # growth of one cycle over the crack length


class CrackGrowthScaleWarning(UserWarning):
    """The K table and the material constants are so far apart that one of them is probably in another unit."""


@dataclass(frozen=True, eq=False)
class CrackGrowthLife(ResultSurface):
    """Growth of one crack under repeated passes of a load history.

    ``status`` says why the growth ended: "final_length" (the table's last length was reached), "fracture" (the largest
    K reached the fracture toughness at ``final_crack_length``) or "arrested" (every cycle's range is at or below the
    threshold at ``final_crack_length``, so the crack stops there and ``repeats_to_end`` is inf). ``crack_length`` and
    ``repeats`` are the lengths passed on the way, the table's and those where a cycle crosses the threshold, and the
    passes needed to reach them; both stop at ``final_crack_length``. ``cycles`` are the rainflow cycles of one pass.
    """
    UNITS = MappingProxyType({"repeats_to_end": "1", "final_crack_length": "m", "crack_length": "m", "repeats": "1"})
    BASIS = "3d"

    status: str
    repeats_to_end: float
    final_crack_length: float
    crack_length: np.ndarray
    repeats: np.ndarray
    cycles: RainflowCycles
    _rates: np.ndarray = field(repr=False)
    _powers: np.ndarray = field(repr=False)

    def crack_length_after(self, *, load_repeats):
        """Crack length (m) after ``load_repeats`` passes, a scalar or an array; refused beyond ``repeats_to_end``."""
        refuse_text("load_repeats", load_repeats)
        n = real_array(load_repeats, "load_repeats")
        if np.any(n < 0) or np.any(n > self.repeats_to_end):
            raise ValueError("load_repeats must lie between 0 and repeats_to_end")
        if not len(self._rates):
            return np.full(n.shape, self.final_crack_length)[()]
        at = np.clip(np.searchsorted(self.repeats, n, side="right") - 1, 0, len(self._rates) - 1)
        start, rate, power = self.crack_length[at], self._rates[at], self._powers[at]
        x = (n - self.repeats[at]) * rate / start                      # = (g^e - 1) / e with g = a / start
        with np.errstate(divide="ignore", invalid="ignore"):
            log = np.where(power == 0, x, np.log1p(np.maximum(power * x, -1.0)) / np.where(power == 0, 1.0, power))
        end = self.crack_length[np.minimum(at + 1, len(self.crack_length) - 1)]
        return np.clip(start * np.exp(log), start, end)[()]


def _check_scales(a, k, peak, opening, effective, speed, reference, m, threshold, toughness):
    """Warn once when the K of the cycles and the material constants cannot be in the same unit."""
    span, largest = float(k.max() * opening.max()), float(k.max() * peak)
    unit, found = "Pa m^(1/2)", []
    if threshold > 0 and not 1 / _FAR <= span / threshold <= _FAR:
        found.append(f"the largest Delta K is {span:.3g} {unit} and the threshold {threshold:.3g}")
    if np.isfinite(toughness) and not 1 / _FAR <= largest / toughness <= _FAR:
        found.append(f"the largest K is {largest:.3g} {unit} and the fracture toughness {toughness:.3g}")
    if span / reference < 1 / _FAR:             # K_ref = 1 is right for a coefficient published for Pa m^(1/2)
        found.append(f"the largest Delta K is {span:.3g} {unit} and reference_stress_intensity_range {reference:.3g}")
    acting = np.where(np.outer(k, opening) > threshold, effective, 0.0).max(axis=1)
    with np.errstate(over="ignore", under="ignore"):
        growth = speed * (k * acting / reference) ** m / a
    whole = np.where(k * peak < toughness, growth, 0.0)         # lengths at which the crack is not broken yet
    ask = "Is every K in Pa m^(1/2)? 1 MPa m^(1/2) is 1e6."
    if acting.any() and growth.max() < _SLOW or whole.max() > _FAST:
        at = int(np.argmax(whole if whole.max() > _FAST else growth))
        found.append(f"one cycle grows the crack of {a[at]:.3g} m by {growth[at] * a[at]:.3g} m")
        ask += " Are crack_length in m and reference_growth_rate in m per cycle?"
    if found:
        warnings.warn("; ".join(found) + f". {ask} If these values are meant, the result stands",
                      CrackGrowthScaleWarning, stacklevel=3)


def crack_growth_life(*, crack_length, stress_intensity_factor, load_factor, reference_growth_rate,
                      reference_stress_intensity_range, paris_exponent, threshold_stress_intensity_range=None,
                      fracture_toughness=None, walker_exponent=None, periodic=True):
    """Passes of ``load_factor`` that grow a crack from the first to the last length of a K table by the Paris law.

    crack_length: (P,) increasing lengths in m. stress_intensity_factor: (P,) K in Pa m^(1/2) at a load factor of 1;
    every value must be positive. load_factor: (S,) multipliers of that load, in order; their cycles are counted by
    ``galerkin.fatigue.rainflow_count`` with ``periodic``. The part of a cycle below zero load is left out, because the
    crack is then closed.

    The law is da/dN = v (Delta K / K_ref)^m: reference_growth_rate v in m per cycle, reference_stress_intensity_range
    K_ref in Pa m^(1/2), paris_exponent m > 0. A coefficient C published for da/dN in m per cycle and Delta K in
    MPa m^(1/2) is v = C at K_ref = 1e6. threshold_stress_intensity_range: cycles with Delta K at or below it do not
    grow the crack. fracture_toughness: growth stops where the largest K reaches it. Leave either out to do without it. walker_exponent: gamma in (0, 1],
    which replaces Delta K in the law (not in the threshold) by Delta K / (1 - R)^(1 - gamma).

    ``CrackGrowthScaleWarning`` is issued when K and these constants are too far apart to be in the same unit, for example
    a K table in MPa m^(1/2). The result is not changed.
    """
    for name, value in (("crack_length", crack_length),
                        ("stress_intensity_factor", stress_intensity_factor),
                        ("load_factor", load_factor), ("reference_growth_rate", reference_growth_rate),
                        ("reference_stress_intensity_range", reference_stress_intensity_range),
                        ("paris_exponent", paris_exponent),
                        ("threshold_stress_intensity_range", threshold_stress_intensity_range),
                        ("fracture_toughness", fracture_toughness), ("walker_exponent", walker_exponent)):
        refuse_text(name, value)
    a = real_array(crack_length, "crack_length")
    k = real_array(stress_intensity_factor, "stress_intensity_factor")
    if a.ndim != 1 or len(a) < 2 or a[0] <= 0 or np.any(np.diff(a) <= 0):
        raise ValueError("crack_length must hold two or more increasing positive lengths")
    if k.shape != a.shape:
        raise ValueError("stress_intensity_factor must have one value per crack length")
    if np.any(k <= 0):
        raise ValueError("stress_intensity_factor must be positive: a crack with K <= 0 is closed and has no "
                         "Paris growth")
    speed = positive_real(reference_growth_rate, "reference_growth_rate")
    reference = positive_real(reference_stress_intensity_range, "reference_stress_intensity_range")
    m = positive_real(paris_exponent, "paris_exponent")
    threshold = (0.0 if threshold_stress_intensity_range is None
                 else positive_real(threshold_stress_intensity_range, "threshold_stress_intensity_range"))
    toughness = np.inf if fracture_toughness is None else positive_real(fracture_toughness, "fracture_toughness")
    gamma = 1.0 if walker_exponent is None else positive_real(walker_exponent, "walker_exponent")
    if gamma > 1:
        raise ValueError("walker_exponent must lie in (0, 1]")

    loads = real_array(load_factor, "load_factor")
    if loads.ndim != 1 or not len(loads):
        raise ValueError("load_factor must be a one-dimensional series")
    cycles = rainflow_count(loads, periodic=periodic)
    top = np.maximum(cycles.mean + cycles.range / 2, 0.0)
    bottom = np.maximum(cycles.mean - cycles.range / 2, 0.0)
    opening = top - bottom
    active = opening > 0
    opening, count, ratio = opening[active], cycles.count[active], bottom[active] / top[active]
    effective = opening / (1 - ratio) ** (1 - gamma)
    peak = max(float(loads.max()), 0.0)

    if len(opening):
        _check_scales(a, k, peak, opening, effective, speed, reference, m, threshold, toughness)

    lengths, passes, rates, powers = [a[0]], [0.0], [], []

    def result(status, repeats_to_end):
        return CrackGrowthLife(status, float(repeats_to_end), float(lengths[-1]), np.array(lengths), np.array(passes),
                               cycles, np.array(rates), np.array(powers))

    for i in range(len(a) - 1):
        if k[i] * peak >= toughness:
            return result("fracture", passes[-1])
        span = np.log(a[i + 1] / a[i])
        slope = np.log(k[i + 1] / k[i]) / span
        power = 1 - slope * m
        # lengths inside the segment at which a cycle crosses the threshold, or the peak the toughness
        cuts, critical = [], None
        if slope != 0:
            for level in (threshold / opening if threshold > 0 else ()):
                u = np.log(level / k[i]) / slope
                if 0 < u < span:
                    cuts.append(u)
            if peak > 0 and np.isfinite(toughness):
                u = np.log(toughness / (peak * k[i])) / slope
                if 0 < u <= span and slope > 0:
                    critical = u
        stops = sorted({u for u in cuts if critical is None or u < critical}) + [span if critical is None else critical]
        begin = 0.0
        for end in stops:
            now = k[i] * np.exp(slope * begin)
            if not len(opening) or now * opening.max() <= threshold * (1 + 1e-12):
                return result("arrested", np.inf)
            inner = k[i] * np.exp(slope * (begin + end) / 2)
            growing = inner * opening > threshold
            rate = speed * float(np.sum(count[growing] * (effective[growing] * now / reference) ** m))
            step = end - begin
            factor = step if power == 0 else np.expm1(power * step) / power
            passes.append(passes[-1] + lengths[-1] * factor / rate)
            rates.append(rate), powers.append(power)
            lengths.append(a[i + 1] if end == span else a[i] * np.exp(end))
            begin = end
        if critical is not None:
            return result("fracture", passes[-1])
    if k[-1] * peak >= toughness:
        return result("fracture", passes[-1])
    return result("final_length", passes[-1])
