# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether the elements are short enough for the waves that the drives of an explicit run send into a body.

On linear elements with a lumped mass a wave of wavenumber k is slower than it should be by about (k h)^2/24, h the element's
size. Over a way D its phase then falls behind by (k h)^2/24 k D, more for its short parts, so that a pulse spreads and its peak
falls. This module takes one frequency from the history of each drive and adds that phase over the regions; it changes no result."""
from __future__ import annotations

import warnings

import numpy as np

#: phase (rad) by which a wave falls behind on one way through the body before it is reported
PHASE_LIMIT = 0.05
#: a middle frequency below this over the length of the run says only that the run ended: a steady drive has 0.2
_WHOLE_RUN = 0.5
#: samples of a drive's history
_SAMPLES = 4096


class WavelengthWarning(UserWarning):
    """The elements are too long for the waves that a load or a prescribed motion sends into the body."""


def middle_frequency(values, step):
    """The frequency (Hz) with half of the spectral energy of the series ``values`` (M, C), sampled every ``step`` s and zero outside,
    below it; 0 for a series of zeros."""
    energy = np.sum(np.abs(np.fft.rfft(values, 4*len(values), axis=0))**2, axis=1)
    energy[1:] *= 2
    total = np.cumsum(energy)
    if not total[-1] > 0:
        return 0.0
    k = int(np.searchsorted(total, total[-1]/2))
    before = total[k - 1] if k else 0.0
    return max(k - 1 + (total[-1]/2 - before)/energy[k], 0.0)/(4*len(values)*step)


def phase_lag(frequency, speed, size, way):
    """(R,) rad: how far a wave of ``frequency`` (Hz) falls behind in each region of wave speed (m/s), element size (m) and way (m)."""
    k = 2*np.pi*frequency/speed
    return (k*size)**2/24*k*way


def region_waves(points, tets, volumes, regions, stiffness, density):
    """``(speed, size, way)``, one per region present: the bar speed sqrt(E/rho), the leg of a tetrahedron of the mean size, and
    the largest side of the region's box. stiffness, density: one value, or one per tetrahedron."""
    out = []
    regions, stiffness, density = (np.broadcast_to(np.asarray(v).reshape(-1), (len(tets),)) for v in (regions, stiffness, density))
    for r in np.unique(regions):
        mine = regions == r
        x = points[tets[mine]].reshape(-1, 3)
        weight = volumes[mine]/volumes[mine].sum()
        out.append((np.sqrt(weight @ stiffness[mine]/(weight @ density[mine])), weight @ np.cbrt(6*volumes[mine]), np.ptp(x, axis=0).max()))
    return np.array(out).T


def report(drives, span, steps, waves, stacklevel=3):
    """Warn for the drive whose waves fall behind most. drives: [(name, function of time -> values, whether it is a displacement, whose
    velocity then counts)]; span: (start, end) s; steps: of
    the run; waves: ``region_waves``."""
    count = int(min(max(steps, 64), _SAMPLES))
    step = (span[1] - span[0])/count
    middles, ends = span[0] + (np.arange(count) + 0.5)*step, np.linspace(span[0], span[1], count + 1)
    speed, size, way = waves
    worst = (0.0, 0.0, "")
    for name, function, moved in drives:
        values = np.array([np.atleast_1d(function(float(t))) for t in (ends if moved else middles)], dtype=float)
        frequency = middle_frequency((np.diff(values, axis=0)/step if moved else values).reshape(count, -1), step)
        if frequency*(span[1] - span[0]) < _WHOLE_RUN:
            continue
        lag = float(phase_lag(frequency, speed, size, np.minimum(way, speed*(span[1] - span[0]))).sum())
        worst = max(worst, (lag, frequency, name))
    lag, frequency, name = worst
    if lag > PHASE_LIMIT:
        cells = float((speed/(frequency*size)).min())
        warnings.warn(f"the elements are too long for the waves that {name} sends into the body: half of its history's spectrum lies above "
                      f"{frequency:.4g} Hz, a wave of about {cells:.3g} elements. On one way through the body such a wave falls behind by about "
                      f"{lag:.2g} rad (limit {PHASE_LIMIT:g}): a pulse spreads and its peak falls. Elements {np.sqrt(lag/PHASE_LIMIT):.2g} times "
                      "shorter would do", WavelengthWarning, stacklevel=stacklevel)
