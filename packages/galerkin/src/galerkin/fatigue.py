# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Fatigue life from a load history: rainflow counting and Miner's sum (post-processing, SI).

``rainflow_count`` counts the cycles of a series with the 3-point rainflow method of ASTM E1049-85
(section 5.4.4); ``periodic=True`` counts a history that repeats. ``basquin_damage`` sums Miner's
damage of a stress history over a Basquin S-N curve, with an optional mean stress correction
(Goodman, Gerber or Smith-Watson-Topper); ``coffin_manson_damage`` does the same for a plastic strain
history with the low-cycle Coffin-Manson law. ``equivalent_stress`` turns stress tensors, for example
the element stresses of a 3D thermal-stress history, into one signed scalar per tensor. Contract and
validation: docs/packages/galerkin/fatigue.md.

Cycle counting
--------------
The series is first reduced to its reversals: a run of equal values keeps its first point, and points
inside a monotone run are dropped. With X the newest range and Y the one before it, when |X| >= |Y| the
range Y is one cycle, or half a cycle when Y contains the starting point (its first point is dropped and
the start moves on); at the end every range left is half a cycle. With ``periodic=True`` the series is
one period of a repeating history: it is rotated to start at its value of largest magnitude, that value
is appended at the end, and every range is counted as a full cycle.

Damage
------
A cycle of range r and mean m has amplitude S_a = r/2. Basquin: S_a = sigma_f' (2 N_f)^b with b < 0;
Coffin-Manson: Delta eps_p / 2 = eps_f' (2 N_f)^c with c < 0. A cycle counted n times (1 or 1/2)
adds n / N_f to Miner's sum D; the history repeats 1/D times to failure. Mean stress correction gives the
fully reversed amplitude S_ar used in place of S_a:

    goodman  S_ar = S_a / (1 - S_m/S_u)          S_m >= 0 (S_ar = S_a for S_m < 0; inf for S_m >= S_u)
    gerber   S_ar = S_a / (1 - (S_m/S_u)^2)      S_m >= 0 (S_ar = S_a for S_m < 0; inf for S_m >= S_u)
    swt      S_ar = sqrt(S_max S_a)              S_max = S_m + S_a > 0 (no damage for S_max <= 0)

Limitations: no hysteresis gate, binning or 4-point method; no endurance limit, surface, size or
reliability factor; equivalent_stress is a scalar reduction, not a multiaxial criterion; the plastic
part of the strain-life law only; the count is a Python loop per series.
"""

from __future__ import annotations

import dataclasses

import numpy as np

from ._public import refuse_text
from .core.checks import finite_scalar, positive_real, real_array

__all__ = ["RainflowCycles", "FatigueDamage", "rainflow_count", "basquin_damage", "coffin_manson_damage",
           "equivalent_stress", "reference_stress"]

MEAN_STRESS_CORRECTIONS = (None, "goodman", "gerber", "swt")
MEASURES = ("signed_von_mises", "maximum_principal")


@dataclasses.dataclass(frozen=True)
class RainflowCycles:
    """The counted cycles of one series, in counting order.

    ``range`` (|a - b|) and ``mean`` ((a + b)/2) are in the unit of the series; ``count`` is 1.0 for a
    full cycle and 0.5 for a half cycle; ``start_index`` and ``end_index`` are the indices, in the given
    series, of the two reversals a and b that bound the range.
    """

    range: np.ndarray
    mean: np.ndarray
    count: np.ndarray
    start_index: np.ndarray
    end_index: np.ndarray
    periodic: bool


@dataclasses.dataclass(frozen=True)
class FatigueDamage:
    """Miner's sum of one history, or of each column of a (S, P) history.

    For a (S,) history ``miner_sum`` and ``repeats_to_failure`` are floats, ``cycles`` is a
    RainflowCycles and ``cycle_damage`` the (C,) damage of each counted cycle. For a (S, P) history they
    are (P,) arrays and tuples of P entries. ``repeats_to_failure`` = 1 / ``miner_sum`` (inf when no
    cycle damages).
    """

    miner_sum: float | np.ndarray
    repeats_to_failure: float | np.ndarray
    cycles: RainflowCycles | tuple[RainflowCycles, ...]
    cycle_damage: np.ndarray | tuple[np.ndarray, ...]


# ---- counting ---------------------------------------------------------------------------------------------------

def _series(values, name):
    refuse_text(name, values)
    a = real_array(values, name)
    if a.ndim != 1:
        raise ValueError(f"{name} must be a one-dimensional series")
    return a


def _reversals(x):
    """Indices of the reversals of x: first point of each run of equal values, slope changes, both ends."""
    if x.size == 0:
        return np.zeros(0, dtype=np.int64)
    distinct = np.concatenate(([0], np.flatnonzero(x[1:] != x[:-1]) + 1))
    if distinct.size <= 2:
        return distinct
    rising = x[distinct[1:]] > x[distinct[:-1]]
    turn = np.flatnonzero(rising[1:] != rising[:-1]) + 1
    return np.concatenate(([distinct[0]], distinct[turn], [distinct[-1]]))


def _three_point(points, x, *, half_at_start):
    """The 3-point rule on reversal indices ``points``; returns (first, second, count) lists."""
    first, second, count = [], [], []
    stack = []
    for p in points:
        stack.append(p)
        while len(stack) >= 3:
            x_range = abs(x[stack[-1]] - x[stack[-2]])
            y_range = abs(x[stack[-2]] - x[stack[-3]])
            if x_range < y_range:
                break
            if half_at_start and len(stack) == 3:
                first.append(stack[0]), second.append(stack[1]), count.append(0.5)
                del stack[0]
            else:
                first.append(stack[-3]), second.append(stack[-2]), count.append(1.0)
                del stack[-3:-1]
    for a, b in zip(stack[:-1], stack[1:]):
        first.append(a), second.append(b), count.append(0.5)
    return first, second, count


def _count(x, periodic):
    n = x.size
    if periodic and n:
        k = int(np.argmax(np.abs(x)))
        order = np.concatenate((np.arange(k, n), np.arange(0, k), [k]))
        closed = x[order]
        # count on positions in the closed series, so that the start and the appended end are distinct
        first, second, count = _three_point(list(_reversals(closed)), closed, half_at_start=False)
        first = order[np.asarray(first, dtype=np.int64)]
        second = order[np.asarray(second, dtype=np.int64)]
    else:
        first, second, count = _three_point(list(_reversals(x)), x, half_at_start=True)
        first = np.asarray(first, dtype=np.int64)
        second = np.asarray(second, dtype=np.int64)
    a, b = x[first], x[second]
    out = (np.abs(a - b), (a + b) / 2.0, np.asarray(count, dtype=float), first, second)
    for arr in out:
        arr.flags.writeable = False
    return RainflowCycles(*out, periodic=bool(periodic))


def _flag(value, name):
    if not isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be True or False")
    return bool(value)


def rainflow_count(values, *, periodic=False):
    """Rainflow cycles of a one-dimensional series (ASTM E1049-85 3-point method).

    ``values`` is a series in any unit. With ``periodic=False`` ranges containing the starting point and
    the residue are half cycles; with ``periodic=True`` the series is one period of a repeating history
    and every cycle is full. A series with fewer than two reversals has no cycles.
    """
    x = _series(values, "values")
    return _count(x, _flag(periodic, "periodic"))


# ---- damage -----------------------------------------------------------------------------------------------------

def _history(value, name):
    refuse_text(name, value)
    a = real_array(value, name)
    if a.ndim not in (1, 2) or a.shape[0] == 0:
        raise ValueError(f"{name} must be a history of shape (S,) or (S, P) with S >= 1")
    return a


def _negative(value, name):
    refuse_text(name, value)
    v = finite_scalar(value, name)
    if v >= 0:
        raise ValueError(f"{name} must be negative")
    return v


def _positive(value, name):
    refuse_text(name, value)
    return positive_real(value, name)


def _damage(history, periodic, cycle_damage):
    columns = history[:, None] if history.ndim == 1 else history
    sums, all_cycles, all_damage = [], [], []
    for j in range(columns.shape[1]):
        cycles = _count(np.ascontiguousarray(columns[:, j]), periodic)
        d = cycle_damage(cycles)
        d.flags.writeable = False
        all_cycles.append(cycles), all_damage.append(d)
        sums.append(float(np.sum(d)))
    sums = np.asarray(sums, dtype=float)
    with np.errstate(divide="ignore"):
        repeats = np.where(sums > 0, 1.0 / np.where(sums > 0, sums, 1.0), np.inf)
    if history.ndim == 1:
        return FatigueDamage(float(sums[0]), float(repeats[0]), all_cycles[0], all_damage[0])
    sums.flags.writeable = False
    repeats.flags.writeable = False
    return FatigueDamage(sums, repeats, tuple(all_cycles), tuple(all_damage))


def _life_damage(amplitude, count, coefficient, exponent):
    """count / N_f with N_f = (1/2) (amplitude / coefficient)^(1/exponent); inf amplitude gives inf."""
    with np.errstate(over="ignore"):
        return count * 2.0 * (amplitude / coefficient) ** (-1.0 / exponent)


def basquin_damage(*, stress, fatigue_strength_coefficient, fatigue_strength_exponent,
                   mean_stress_correction=None, ultimate_tensile_strength=None, periodic=False):
    """Miner's sum of a stress history (Pa) over the Basquin curve S_a = sigma_f' (2 N_f)^b.

    ``stress`` is (S,) or (S, P), one history per column. ``mean_stress_correction`` is None,
    "goodman", "gerber" (both need ``ultimate_tensile_strength``) or "swt".
    """
    s = _history(stress, "stress")
    sf = _positive(fatigue_strength_coefficient, "fatigue_strength_coefficient")
    b = _negative(fatigue_strength_exponent, "fatigue_strength_exponent")
    if not (mean_stress_correction is None or isinstance(mean_stress_correction, str)) \
            or mean_stress_correction not in MEAN_STRESS_CORRECTIONS:
        raise ValueError(f"mean_stress_correction must be one of {MEAN_STRESS_CORRECTIONS}")
    if mean_stress_correction in ("goodman", "gerber"):
        if ultimate_tensile_strength is None:
            raise ValueError(f"mean_stress_correction={mean_stress_correction!r} needs ultimate_tensile_strength")
        su = _positive(ultimate_tensile_strength, "ultimate_tensile_strength")
    elif ultimate_tensile_strength is not None:
        refuse_text("ultimate_tensile_strength", ultimate_tensile_strength)
        raise ValueError("ultimate_tensile_strength is used only with mean_stress_correction 'goodman' or 'gerber'")
    periodic = _flag(periodic, "periodic")

    def cycle_damage(c):
        sa, sm = c.range / 2.0, c.mean
        if mean_stress_correction is None:
            sar = sa
        elif mean_stress_correction == "swt":
            smax = sm + sa
            sar = np.sqrt(np.where(smax > 0, smax, 0.0) * sa)
        else:
            ratio = sm / su if mean_stress_correction == "goodman" else (sm / su) ** 2
            with np.errstate(divide="ignore"):
                sar = np.where(sm < 0, sa, np.where(sm >= su, np.inf, sa / np.where(sm >= su, 1.0, 1.0 - ratio)))
        return _life_damage(sar, c.count, sf, b)

    return _damage(s, periodic, cycle_damage)


def coffin_manson_damage(*, plastic_strain, fatigue_ductility_coefficient, fatigue_ductility_exponent,
                         periodic=False):
    """Miner's sum of a plastic strain history over Coffin-Manson Delta eps_p / 2 = eps_f' (2 N_f)^c.

    ``plastic_strain`` is (S,) or (S, P), one history of one plastic strain component (or a signed
    equivalent) per column; the rainflow range of each cycle is Delta eps_p.
    """
    e = _history(plastic_strain, "plastic_strain")
    ef = _positive(fatigue_ductility_coefficient, "fatigue_ductility_coefficient")
    c_exp = _negative(fatigue_ductility_exponent, "fatigue_ductility_exponent")
    periodic = _flag(periodic, "periodic")
    return _damage(e, periodic, lambda c: _life_damage(c.range / 2.0, c.count, ef, c_exp))


# ---- equivalent stress ------------------------------------------------------------------------------------------

def equivalent_stress(*, stress, measure):
    """One signed scalar per stress tensor: stress (..., 3, 3), Pa, gives (...), Pa.

    ``measure`` "signed_von_mises" is the von Mises stress with the sign of the trace (a zero trace
    counts as positive); "maximum_principal" is the algebraically largest principal stress. The symmetric
    part of each tensor is used.
    """
    refuse_text("stress", stress)
    if not isinstance(measure, str) or measure not in MEASURES:
        raise ValueError(f"measure must be one of {MEASURES}")
    s = real_array(stress, "stress")
    if s.ndim < 2 or s.shape[-2:] != (3, 3):
        raise ValueError("stress must have shape (..., 3, 3)")
    s = 0.5 * (s + np.swapaxes(s, -1, -2))
    if measure == "maximum_principal":
        return np.linalg.eigvalsh(s)[..., -1]
    trace = np.trace(s, axis1=-2, axis2=-1)
    dev = s - (trace / 3.0)[..., None, None] * np.eye(3)
    vm = np.sqrt(1.5 * np.sum(dev * dev, axis=(-2, -1)))
    return np.where(trace >= 0, vm, -vm)


def _largest_change(s, size):
    """The change between the two states of each point's history that lie farthest apart by ``size``: from the state
    farthest from the first one, twice over. Exact for a stress that moves along one line, whatever constant stress is added;
    for several that move out of step it can fall short, by up to a quarter where measured."""
    start = s[:1]
    for _ in range(3):
        at = np.argmax(size(s - start), axis=0)
        found = np.take_along_axis(s, at[None, ..., None, None], axis=0)
        start, before = found, start
    return (start - before)[0]


def _von_mises(s):
    dev = s - (np.trace(s, axis1=-2, axis2=-1) / 3.0)[..., None, None] * np.eye(3)
    return dev, np.sqrt(1.5 * np.sum(dev * dev, axis=(-2, -1)))


def reference_stress(*, stress, measure):
    """The history of a stress along its largest change: stress (S, ..., 3, 3), Pa, over S times gives (S, ...), Pa.

    ``equivalent_stress`` looks at one time alone and cannot follow every change: "maximum_principal" reads compression as
    0, "signed_von_mises" reads both senses of a pure shear as positive, and a constant stress across the one that swings
    hides a part of either. Here the two states of each point that lie farthest apart give a change D. "maximum_principal"
    gives the normal stress on the plane of D's largest principal value in magnitude; "signed_von_mises" gives the part of the
    deviator along D's, in von Mises stress, positive in the sense in which D pulls. The range is that of D: the true
    one for a stress that swings along one direction, with any constant stress added. A comparison, not a critical-plane
    criterion.
    """
    refuse_text("stress", stress)
    if not isinstance(measure, str) or measure not in MEASURES:
        raise ValueError(f"measure must be one of {MEASURES}")
    s = real_array(stress, "stress")
    if s.ndim < 3 or s.shape[-2:] != (3, 3) or s.shape[0] == 0:
        raise ValueError("stress must have shape (S, ..., 3, 3) with S >= 1 times")
    s = 0.5 * (s + np.swapaxes(s, -1, -2))
    if measure == "maximum_principal":
        change = _largest_change(s, lambda d: np.abs(np.linalg.eigvalsh(d)[..., [0, -1]]).max(axis=-1))
        value, vector = np.linalg.eigh(change)
        column = np.where(np.abs(value[..., 0]) > np.abs(value[..., -1]), 0, 2)
        normal = np.take_along_axis(vector, column[..., None, None], axis=-1)[..., 0]
        return np.einsum("...i,s...ij,...j->s...", normal, s, normal)
    moved = _largest_change(s, lambda d: _von_mises(d)[1])
    change, size = _von_mises(moved)
    along = 1.5 * np.sum(_von_mises(s)[0] * change, axis=(-2, -1)) / np.where(size > 0, size, 1.0)
    # D and -D are the same change: the sense that pulls (a shear has none, and takes its larger side as positive)
    pull = np.trace(moved, axis1=-2, axis2=-1)
    larger = np.take_along_axis(along, np.argmax(np.abs(along), axis=0)[None], axis=0)[0]
    return along * np.where(np.where(np.abs(pull) <= 1e-9 * size, larger, pull) >= 0, 1.0, -1.0)
