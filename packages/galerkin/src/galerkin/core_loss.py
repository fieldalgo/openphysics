# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Magnetic core loss from flux densities already computed (post-processing, SI, NumPy).

``sinusoidal_core_loss`` takes peak phasors, ``waveform_core_loss`` one period of a waveform; both take the
in-plane or meridian components of B per element, as the 2D and axisymmetric magnetic solvers return them. Two
laws: ``SteinmetzLoss`` (a total: the Steinmetz equation for sinusoidal fields, the improved generalized Steinmetz
equation, iGSE, for waveforms) and ``BertottiLoss`` (hysteresis, classical and excess parts). ``core_loss_total``
integrates a density over regions. Nothing here changes the field: the loss has no feedback on the solve.
Contract, limits and validation: docs/packages/galerkin/core_loss.md.

Coefficients are the loss at one reference point, P = P_ref (f/f_ref)^alpha (B/B_ref)^beta with B the peak of
a sine, because the unit of the usual k = P_ref / (f_ref^alpha B_ref^beta) changes with the exponents.

Two components. A sinusoidal field traces an ellipse with semi-axes a >= b; hysteresis and Steinmetz losses are
P(a) + P(b), a convention, not a model of rotational hysteresis. A waveform is split along the principal axes of its
time covariance in the same way. The classical and excess parts use the magnitude of dB/dt.

Waveforms are piecewise linear. Along one axis the iGSE is

    P = (1/T) int k_i |dB/dt|^alpha (Delta B)^(beta - alpha) dt,
    k_i = k / ((2 pi)^(alpha - 1) int_0^{2 pi} |cos x|^alpha 2^(beta - alpha) dx),

with every closed minor loop cut out and given its own Delta B. A gap between the ends of the period is removed as a
linear drift and returned as ``periodicity_gap``.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.special import gammaln, hyp2f1

from ._public import ResultSurface, refuse_text
from .core.checks import positive_real, readonly_copy, real_array, real_scalar, refuse_live
from .core.triangles import triangle_geometry
from .mesh import Mesh

__all__ = ["SteinmetzLoss", "BertottiLoss", "CoreLossResult", "sinusoidal_core_loss", "waveform_core_loss",
           "core_loss_total"]

# A waveform whose ends differ by more than this fraction of its range is refused; elements whose range is below
# NEGLIGIBLE_RANGE of the largest one are exempt.
PERIODICITY_TOLERANCE = 1e-2
NEGLIGIBLE_RANGE = 1e-6
# Two levels of a waveform closer than this fraction of its range are the same level when its loops are closed. Peaks that
# are equal by symmetry, such as those of sin(wt) + h sin(3wt), come out of a solve with its rounding (1e-10 of the range
# in a linear transient solve) or its iteration tolerance (1e-10 in A), and which of them is the higher must not decide
# how the loops are cut: that changes the loss by several per cent. Treating levels as equal changes it by about 1e-6.
EQUAL_LEVELS = 1e-6


def _exponent(value, name, least):
    refuse_text(name, value)
    number = real_scalar(value, name)
    if number < least:
        raise ValueError(f"{name} must be at least {least:g}")
    return number


def _nonnegative(value, name):
    refuse_text(name, value)
    number = real_scalar(value, name)
    if number < 0:
        raise ValueError(f"{name} must be >= 0")
    return number


def _positive(value, name):
    refuse_text(name, value)
    return positive_real(value, name)


def _set(law, **values):
    for name, value in values.items():
        object.__setattr__(law, name, value)


@dataclass(frozen=True, kw_only=True)
class SteinmetzLoss:
    """The Steinmetz law P = P_ref (f/f_ref)^alpha (B/B_ref)^beta, a total core loss.

    reference_core_loss_density: P_ref >= 0 in W/m^3, the time-averaged loss under a sinusoidal flux density of
        reference_frequency (f_ref > 0, Hz) and peak reference_magnetic_flux_density (B_ref > 0, T).
    frequency_exponent, flux_density_exponent: 1 <= alpha <= beta.

    The coefficients hold in the range they were fitted in; nothing checks that range.
    """
    reference_core_loss_density: float
    reference_frequency: float
    reference_magnetic_flux_density: float
    frequency_exponent: float
    flux_density_exponent: float

    def __post_init__(self):
        alpha = _exponent(self.frequency_exponent, "frequency_exponent", 1.0)
        _set(self, reference_core_loss_density=_nonnegative(self.reference_core_loss_density,
                                                            "reference_core_loss_density"),
             reference_frequency=_positive(self.reference_frequency, "reference_frequency"),
             reference_magnetic_flux_density=_positive(self.reference_magnetic_flux_density,
                                                       "reference_magnetic_flux_density"),
             frequency_exponent=alpha,
             flux_density_exponent=_exponent(self.flux_density_exponent, "flux_density_exponent", alpha))


@dataclass(frozen=True, kw_only=True)
class BertottiLoss:
    """Loss separation: hysteresis, classical eddy-current and excess parts of a laminated core.

    Under a sine of frequency f and peak B: hysteresis P_h (f/f_ref) (B/B_ref)^beta, classical
    pi^2 sigma d^2 f^2 B^2 / 6 and excess P_e (f/f_ref)^1.5 (B/B_ref)^1.5.

    reference_hysteresis_loss_density, reference_excess_loss_density: P_h, P_e >= 0 in W/m^3 at
        reference_frequency (f_ref > 0, Hz) and peak reference_magnetic_flux_density (B_ref > 0, T).
    flux_density_exponent: beta >= 1 of the hysteresis part.
    electrical_conductivity: sigma > 0 of the lamination in S/m; thickness: d > 0 of one lamination in m.

    The classical part assumes a skin depth much larger than d. Do not use this law in a region whose eddy
    currents the field solve already resolves: the classical part would count them twice.
    """
    reference_hysteresis_loss_density: float
    reference_excess_loss_density: float
    reference_frequency: float
    reference_magnetic_flux_density: float
    flux_density_exponent: float
    electrical_conductivity: float
    thickness: float

    def __post_init__(self):
        _set(self, **{name: _nonnegative(getattr(self, name), name)
                      for name in ("reference_hysteresis_loss_density", "reference_excess_loss_density")},
             **{name: _positive(getattr(self, name), name)
                for name in ("reference_frequency", "reference_magnetic_flux_density", "electrical_conductivity",
                             "thickness")},
             flux_density_exponent=_exponent(self.flux_density_exponent, "flux_density_exponent", 1.0))


@dataclass(frozen=True, eq=False)
class CoreLossResult(ResultSurface):
    """Time-averaged core loss per element.

    core_loss_density (M,) W/m^3, the total. hysteresis_loss_density, classical_loss_density and excess_loss_density (M,)
    W/m^3, its parts, only when every law is a BertottiLoss, else None: the Steinmetz law is a total. periodicity_gap
    (M,), only for a waveform: the largest component's difference between the ends of the period over that component's
    range, removed as a linear drift before the loss was computed. Arrays are read-only.
    """
    core_loss_density: np.ndarray
    hysteresis_loss_density: np.ndarray | None
    classical_loss_density: np.ndarray | None
    excess_loss_density: np.ndarray | None
    periodicity_gap: np.ndarray | None

    BASIS = "3d"
    UNITS = MappingProxyType({
        "core_loss_density": "W/m^3", "hysteresis_loss_density": "W/m^3", "classical_loss_density": "W/m^3",
        "excess_loss_density": "W/m^3", "periodicity_gap": "1"})


# -- laws per element ------------------------------------------------------------------------------------------------

def _mean_cos_power(alpha):
    """The mean of |cos x|^alpha over a period."""
    return np.exp(gammaln((alpha + 1) / 2) - gammaln(alpha / 2 + 1)) / np.sqrt(np.pi)


def _laws(loss, mesh, count):
    """[(law, element ids)] of one law or a {region: law} table."""
    if isinstance(loss, (SteinmetzLoss, BertottiLoss)):
        if mesh is not None:
            _check_mesh(mesh, count)
        return [(loss, np.arange(count))]
    if not isinstance(loss, Mapping) or not loss:
        raise ValueError("loss must be a SteinmetzLoss, a BertottiLoss or a {region name: law} table")
    if mesh is None:
        raise ValueError("a {region name: law} table needs mesh")
    _check_mesh(mesh, count)
    out = []
    for name, law in loss.items():
        if not isinstance(law, (SteinmetzLoss, BertottiLoss)):
            raise ValueError(f"loss[{name!r}] must be a SteinmetzLoss or a BertottiLoss")
        out.append((law, _region_elements(mesh, name)))
    return out


def _check_mesh(mesh, count):
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if len(mesh.triangles) != count:
        raise ValueError(f"the values have {count} elements and the mesh {len(mesh.triangles)}")


def _region_elements(mesh, name):
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("region names need a mesh with regions and region_names")
    names = list(mesh.region_names)
    if name not in names:
        raise ValueError(f"region {name!r} is not in mesh.region_names")
    return np.flatnonzero(np.asarray(mesh.regions) == names.index(name))


def _result(count, laws, parts, gap=None):
    """Gather [(law, ids)] and each law's tuple of densities into the element arrays."""
    separated = all(isinstance(law, BertottiLoss) for law, _ in laws)
    arrays = np.zeros((3 if separated else 1, count))
    for (_law, ids), values in zip(laws, parts, strict=True):
        if separated:
            arrays[:, ids] = values
        else:
            arrays[0, ids] = sum(values)
    if not np.all(np.isfinite(arrays)):
        raise ValueError("the core loss exceeds floating-point range")
    split = [readonly_copy(a) for a in arrays] if separated else [None] * 3
    return CoreLossResult(readonly_copy(arrays.sum(axis=0)), *split, None if gap is None else readonly_copy(gap))


def _excess_factor(law):
    """C in P_excess = C mean(|dB/dt|^1.5)."""
    slope = 2 * np.pi * law.reference_frequency * law.reference_magnetic_flux_density
    return law.reference_excess_loss_density / (slope ** 1.5 * _mean_cos_power(1.5))


# -- sinusoidal fields -----------------------------------------------------------------------------------------------

def _semi_axes(b):
    """Semi-axes a >= c of the ellipse Re(b exp(i phase)) for (M, 2) phasors."""
    re, im = b.real, b.imag
    xx, yy = re[:, 0] ** 2 + im[:, 0] ** 2, re[:, 1] ** 2 + im[:, 1] ** 2
    xy = re[:, 0] * re[:, 1] + im[:, 0] * im[:, 1]
    major = np.sqrt((xx + yy + np.hypot(xx - yy, 2 * xy)) / 2)
    area = np.abs(re[:, 0] * im[:, 1] - re[:, 1] * im[:, 0])
    return major, np.divide(area, major, out=np.zeros_like(major), where=major > 0)


def sinusoidal_core_loss(*, magnetic_flux_density, frequency, loss, mesh=None):
    """Core loss of a sinusoidal field, per element.

    magnetic_flux_density: (M, 2) peak phasors of B in T, real or complex (either time convention), such as
        ``magnetic_flux_density`` of galerkin.eddy_current.solve_eddy_current.
    frequency: f >= 0 in Hz, one number.
    loss: a SteinmetzLoss or BertottiLoss for every element, or a {region name: law} table; elements of regions not
        named get 0.
    mesh: the mesh of the elements, needed for a table.

    The field must be sinusoidal: use ``waveform_core_loss`` for anything else. Returns a CoreLossResult.
    """
    for name, value in (("magnetic_flux_density", magnetic_flux_density), ("frequency", frequency)):
        refuse_text(name, value)
        refuse_live(value, name)
    b = np.asarray(magnetic_flux_density)
    if b.ndim != 2 or b.shape[1] != 2 or not len(b) or b.dtype.kind not in "iufc" or not np.all(np.isfinite(b)):
        raise ValueError("magnetic_flux_density must be finite (M, 2) peak phasors in T")
    f = _nonnegative(frequency, "frequency")
    laws = _laws(loss, mesh, len(b))
    major, minor = _semi_axes(b.astype(complex))
    parts = []
    for law, ids in laws:
        a, c = major[ids], minor[ids]
        x, y = a / law.reference_magnetic_flux_density, c / law.reference_magnetic_flux_density
        beta = law.flux_density_exponent
        if isinstance(law, SteinmetzLoss):
            scale = law.reference_core_loss_density * (f / law.reference_frequency) ** law.frequency_exponent
            parts.append((scale * (x ** beta + y ** beta),))
            continue
        hysteresis = law.reference_hysteresis_loss_density * (f / law.reference_frequency) * (x ** beta + y ** beta)
        omega = 2 * np.pi * f
        classical = law.electrical_conductivity * law.thickness ** 2 * omega ** 2 * (a ** 2 + c ** 2) / 24
        ratio = np.divide(c, a, out=np.zeros_like(a), where=a > 0)
        # mean (a^2 cos^2 + c^2 sin^2)^(3/4) = a^1.5 2F1(-3/4, 1/2; 1; 1 - (c/a)^2)
        excess = _excess_factor(law) * (omega * a) ** 1.5 * hyp2f1(-0.75, 0.5, 1.0, 1 - ratio ** 2)
        parts.append((hysteresis, classical, excess))
    return _result(len(b), laws, parts)


# -- waveforms -------------------------------------------------------------------------------------------------------

def _cut(pieces, level, tolerance):
    """Split a monotone run of (start, end, duration) pieces where it reaches ``level``: (before, after).

    A piece that ends within ``tolerance`` of the level, or starts there, is not divided. Both parts of a divided
    piece therefore keep a duration > 0: a rounded one of 0 or below has no slope."""
    rising = pieces[0][1] > pieces[0][0]
    before = []
    for index, (p, q, h) in enumerate(pieces):
        short, past = (level - q, p - level) if rising else (q - level, level - p)
        if short >= -tolerance:                                              # ends before the level or at it
            before.append((p, q, h))
            continue
        if past >= -tolerance:                                               # starts at the level
            return before, pieces[index:]
        part = h * (level - p) / (q - p)
        return before + [(p, level, part)], [(level, q, h - part)] + pieces[index + 1:]
    return before, []


def _closed_loops(y, steps):
    """[(Delta B, pieces)] of the closed loops of one period (y[-1] == y[0]), nested minor loops cut out.

    ``pieces`` are (start, end, duration) of the monotone straight parts of the loop. The path starts at the largest
    value and is divided wherever it reaches that value again: each excursion is closed by itself, so the loops do not
    depend on the instant the period starts at. Levels within EQUAL_LEVELS of the range count as equal."""
    n = len(steps)
    tolerance = EQUAL_LEVELS * np.ptp(y)
    start = int(np.argmax(y[:-1]))
    values = np.concatenate([y[start:n], y[:start + 1]])
    steps = np.concatenate([steps[start:], steps[:start]]).tolist()
    tops = np.flatnonzero(values >= values[0] - tolerance).tolist()          # the first and the last instant included
    values = values.tolist()
    loops = []
    for first, last in zip(tops[:-1], tops[1:]):
        loops.extend(_excursion_loops(values[first:last + 1], steps[first:last], tolerance))
    return loops


def _excursion_loops(values, steps, tolerance):
    """The closed loops of a path that leaves the largest value and first reaches it again at its end."""
    loops, stack = [], []                                    # stack of monotone runs [first, last, pieces]
    runs = []
    for p, q, h in zip(values[:-1], values[1:], steps):
        if p == q:
            continue
        if runs and (runs[-1][1] > runs[-1][0]) == (q > p):
            runs[-1][1] = q
            runs[-1][2].append((p, q, h))
        else:
            runs.append([p, q, [(p, q, h)]])
    for run in runs:
        stack.append(run)
        while len(stack) >= 3:
            outer, minor, back = stack[-3:]
            size = abs(minor[1] - minor[0])
            if size > abs(back[1] - back[0]) + tolerance or size > abs(outer[1] - outer[0]) + tolerance:
                break
            closing, rest = _cut(back[2], minor[0], tolerance)
            loops.append((size, minor[2] + closing))
            stack[-3:] = [[outer[0], back[1], outer[2] + rest]]
    if stack:
        loops.append((abs(stack[0][1] - stack[0][0]), [piece for run in stack for piece in run[2]]))
    return loops


def _igse_mean(series, steps, alpha, beta):
    """(m,) time means of |dB/dt|^alpha (Delta B)^(beta - alpha) for (S+1, m) closed series."""
    rise = np.diff(series, axis=0)
    span = np.ptp(series, axis=0)
    period = steps.sum()
    out = np.zeros(series.shape[1])
    # one fall and one rise need no loop search
    signs = np.sign(rise)
    filled = signs.copy()                                    # a flat step takes the direction of the step before it
    for k in range(1, len(filled)):
        filled[k] = np.where(filled[k] == 0, filled[k - 1], filled[k])
    filled = np.where(filled == 0, filled[-1], filled)
    turns = np.count_nonzero(filled != np.roll(filled, 1, axis=0), axis=0)
    simple = (turns == 2) & (span > 0)
    if np.any(simple):
        work = np.sum(np.abs(rise[:, simple]) ** alpha * steps[:, None] ** (1 - alpha), axis=0)
        out[simple] = work * span[simple] ** (beta - alpha) / period
    for m in np.flatnonzero((turns > 2) & (span > 0)):
        out[m] = sum(size ** (beta - alpha) * sum(abs(q - p) ** alpha * h ** (1 - alpha) for p, q, h in pieces)
                     for size, pieces in _closed_loops(series[:, m], steps)) / period
    return out


def _principal_series(b, steps):
    """The two (S+1, M) series of closed (S+1, M, 2) waveforms along the principal axes of their time covariance."""
    period = steps.sum()
    mean = np.einsum("s,smd->md", steps, b[1:] + b[:-1]) / (2 * period)
    c = b - mean
    product = lambda i, j: np.einsum("s,sm->m", steps, (                                              # noqa: E731
        2 * c[:-1, :, i] * c[:-1, :, j] + 2 * c[1:, :, i] * c[1:, :, j]
        + c[:-1, :, i] * c[1:, :, j] + c[1:, :, i] * c[:-1, :, j]) / 6)
    angle = 0.5 * np.arctan2(2 * product(0, 1), product(0, 0) - product(1, 1))
    cos, sin = np.cos(angle), np.sin(angle)
    major, minor = b[:, :, 0] * cos + b[:, :, 1] * sin, b[:, :, 1] * cos - b[:, :, 0] * sin
    minor[:, np.ptp(minor, axis=0) <= 1e-12 * np.ptp(major, axis=0)] = 0.0            # rounding of a linear field
    return major, minor


def _closed_waveform(b, t, used):
    """The waveforms with the gap between their ends removed as a linear drift, and the relative gap (M,)."""
    span = np.ptp(b, axis=0)
    difference = b[-1] - b[0]
    largest = span.max(axis=1)
    gap = np.divide(np.abs(difference).max(axis=1), largest, out=np.zeros(len(largest)), where=largest > 0)
    judged = used & (largest > NEGLIGIBLE_RANGE * largest[used].max(initial=0.0))
    if np.any(gap[judged] > PERIODICITY_TOLERANCE):
        worst = int(np.flatnonzero(judged)[np.argmax(gap[judged])])
        raise ValueError(f"magnetic_flux_density is not one period: in element {worst} its ends differ by "
                         f"{gap[worst]:.3g} of its range (at most {PERIODICITY_TOLERANCE:g}). Pass exactly one period of "
                         "a settled solution, first and last instant included")
    closed = b - difference * ((t - t[0]) / (t[-1] - t[0]))[:, None, None]
    closed[-1] = closed[0]
    return closed, gap


def waveform_core_loss(*, magnetic_flux_density, time, loss, mesh=None):
    """Core loss of one period of a periodic field, per element.

    magnetic_flux_density: (S+1, M, 2) real B in T at the instants of ``time``, linear in between; the last instant
        closes the period (B equal to the first), such as a slice of a settled transient solve.
    time: (S+1,) strictly increasing instants in s, at least 3; the period is time[-1] - time[0].
    loss, mesh: as in ``sinusoidal_core_loss``.

    A gap between the ends is removed as a linear drift and returned as ``periodicity_gap``; above 1e-2 of the
    range it is refused. A small gap does not prove a settled solution: compare the loss of two successive periods.
    DC bias has no effect and constant flux no loss. Returns a CoreLossResult.
    """
    refuse_text("magnetic_flux_density", magnetic_flux_density)
    refuse_text("time", time)
    t = real_array(time, "time")
    if t.ndim != 1 or len(t) < 3 or np.any(np.diff(t) <= 0):
        raise ValueError("time must be a strictly increasing 1-D array of at least 3 instants in s")
    b = real_array(magnetic_flux_density, "magnetic_flux_density")
    if b.ndim != 3 or b.shape[0] != len(t) or b.shape[2] != 2 or not b.shape[1]:
        raise ValueError("magnetic_flux_density must have shape (len(time), M, 2)")
    laws = _laws(loss, mesh, b.shape[1])
    used = np.zeros(b.shape[1], dtype=bool)
    for _law, ids in laws:
        used[ids] = True
    b, gap = _closed_waveform(b, t, used)
    steps = np.diff(t)
    period = steps.sum()
    parts = []
    for law, ids in laws:
        own = b[:, ids]
        steinmetz = isinstance(law, SteinmetzLoss)
        alpha, beta = law.frequency_exponent if steinmetz else 1.0, law.flux_density_exponent
        reference = law.reference_core_loss_density if steinmetz else law.reference_hysteresis_loss_density
        # with B in units of B_ref and time in units of 1/f_ref, k = P_ref
        k_i = reference / ((2 * np.pi) ** alpha * 2 ** (beta - alpha) * _mean_cos_power(alpha))
        scale = k_i * law.reference_frequency ** -alpha / law.reference_magnetic_flux_density ** beta
        repeating = scale * sum(_igse_mean(axis, steps, alpha, beta) for axis in _principal_series(own, steps))
        if steinmetz:
            parts.append((repeating,))
            continue
        slope = np.linalg.norm(np.diff(own, axis=0), axis=2) / steps[:, None]
        mean = lambda power: np.einsum("s,sm->m", steps, slope ** power) / period                    # noqa: B023, E731
        parts.append((repeating, law.electrical_conductivity * law.thickness ** 2 / 12 * mean(2.0),
                      _excess_factor(law) * mean(1.5)))
    return _result(b.shape[1], laws, parts, gap)


# -- totals ----------------------------------------------------------------------------------------------------------

def core_loss_total(mesh, *, core_loss_density, regions=None, axisymmetric=False):
    """The integral of a loss density over regions of a 2D mesh.

    core_loss_density: (M,) W/m^3, such as ``CoreLossResult.core_loss_density`` or one of its parts.
    regions: a region name or a list of them; None integrates over the whole mesh.
    axisymmetric: False for a planar mesh, a loss per metre of depth in W/m; True for an (r, z) mesh, the loss of
        the full revolution in W. Multiply by the stacking factor where the metal fills only part of the volume.

    Returns a float.
    """
    refuse_text("core_loss_density", core_loss_density)
    q = real_array(core_loss_density, "core_loss_density")
    if not isinstance(axisymmetric, (bool, np.bool_)):
        raise ValueError("axisymmetric must be True or False")
    if q.ndim != 1:
        raise ValueError("core_loss_density must have shape (M,)")
    _check_mesh(mesh, len(q))
    nodes, triangles, area = triangle_geometry(mesh)[:3]
    measure = area
    if axisymmetric:
        if np.any(nodes[:, 0] < 0):
            raise ValueError("an axisymmetric mesh needs r >= 0")
        measure = 2 * np.pi * area * nodes[triangles, 0].mean(axis=1)
    if regions is None:
        return float(q @ measure)
    names = [regions] if isinstance(regions, str) else list(regions)
    if not names:
        raise ValueError("regions must name at least one region")
    ids = np.unique(np.concatenate([_region_elements(mesh, name) for name in names]))
    return float(q[ids] @ measure[ids])
