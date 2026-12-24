# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether the elements are short enough for the waves that the drives of an explicit run send into a body.

On linear elements with a lumped mass a wave of wavenumber k is slower than it should be by about (k h)^2/24, h the element's
size. Over a way D its phase then falls behind by (k h)^2/24 k D, more for its short parts, so that a pulse spreads and its peak
falls. This module takes one frequency from the history of each drive and adds that phase over the regions; it changes no result.
A drive along the face it acts on sends shear waves, slower than those of a bar and so shorter at the same frequency."""
from __future__ import annotations

import warnings

import numpy as np
from scipy.ndimage import grey_closing, grey_opening

#: phase (rad) by which a wave falls behind on one way through the body before it is reported
PHASE_LIMIT = 0.05
#: a middle frequency below this over the length of the run says only that the run ended: a steady drive has 0.2
_WHOLE_RUN = 0.5
#: a drive with more than this share of its square along the face it acts on is judged by the shear speed
SIDE_SHARE = 0.1
#: a narrow part of a history is a pulse on the rest when twice the width takes away at most this many times as much: the tip of a
#: wide pulse grows with the width
GROWTH = 1.25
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


def pulses(values):
    """``[(part, share)]``: what stands on a history ``values`` (M, C) for a short time, and its largest size over that of the history.
    Peaks and troughs narrower than a width are taken away by an opening and a closing, which leave steps and ramps as they are."""
    size = np.sqrt(np.max(np.sum(values**2, axis=1), initial=0.0))
    if not size > 0:
        return []

    def narrow(width):
        """The peaks and the troughs of less than ``width`` samples; the history is zero outside the run."""
        window = (width, 1)
        padded = np.pad(values, ((width, width), (0, 0)))
        inner = slice(width, -width)
        return values - grey_opening(padded, window)[inner], values - grey_closing(padded, window)[inner]

    def height(parts):
        """Of a pulse its height; of an oscillation, whose peaks and troughs both span it whole, half of that."""
        low, high = sorted(np.sqrt(np.max(np.sum(part**2, axis=1))) for part in parts)
        return high - low/2
    out, width = [], 3
    now = narrow(width)
    while 2*width < len(values):
        wider = narrow(2*width)
        if 0 < height(wider) <= GROWTH*height(now):
            out.append((wider[0] + wider[1], min(height(wider)/size, 1.0)))      # an oscillation comes off whole at the wider one
        now, width = wider, 2*width
    return out


def phase_lag(frequency, speed, size, way):
    """(R,) rad: how far a wave of ``frequency`` (Hz) falls behind in each region of wave speed (m/s), element size (m) and way (m)."""
    k = 2*np.pi*frequency/speed
    return (k*size)**2/24*k*way


def exterior_faces(tets):
    """(F, 3) nodes of the faces that belong to one tetrahedron."""
    faces = np.sort(np.concatenate([tets[:, k] for k in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])]), axis=1)
    found, count = np.unique(faces, axis=0, return_counts=True)
    return found[count == 1]


def along(points, faces):
    """(N, 3, 3): at every node the area-weighted mean of I - n n^T over ``faces``, so that v . P v is the square of the part of v
    along them; zero at a node without one."""
    x = points[faces]
    normal = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    area = np.linalg.norm(normal, axis=1)
    normal = normal/area[:, None]
    part = area[:, None, None]*(np.eye(3) - normal[:, :, None]*normal[:, None, :])
    out, total = np.zeros((len(points), 3, 3)), np.zeros(len(points))
    for k in range(3):
        np.add.at(out, faces[:, k], part)
        np.add.at(total, faces[:, k], area)
    return out/np.where(total > 0, total, 1.0)[:, None, None]


def region_waves(points, tets, volumes, regions, stiffness, shear, density):
    """``(speed, slow, size, way)``, one per region present: the bar speed sqrt(E/rho), the shear speed sqrt(G/rho), the leg of a tetrahedron of the mean size, and
    the largest side of the region's box. stiffness (E), shear (G), density: one value, or one per tetrahedron."""
    out = []
    regions, stiffness, shear, density = (np.broadcast_to(np.asarray(v).reshape(-1), (len(tets),))
                                          for v in (regions, stiffness, shear, density))
    for r in np.unique(regions):
        mine = regions == r
        x = points[tets[mine]].reshape(-1, 3)
        weight = volumes[mine]/volumes[mine].sum()
        speeds = (np.sqrt(weight @ modulus[mine]/(weight @ density[mine])) for modulus in (stiffness, shear))
        out.append((*speeds, weight @ np.cbrt(6*volumes[mine]), np.ptp(x, axis=0).max()))
    return np.array(out).T


def report(drives, span, steps, waves, stacklevel=3):
    """Warn for the drive whose waves fall behind most. drives: [(name, function of time -> values, whether it is a displacement, whose
    velocity then counts, or None for a body force, which counts by the velocity that it gives while a wave goes through the body and
    back; None or its share along its face, a function of the time and the values there)]; span: (start, end) s; steps: of
    the run; waves: ``region_waves``."""
    count = int(min(max(steps, 64), _SAMPLES))
    step = (span[1] - span[0])/count
    middles, ends = span[0] + (np.arange(count) + 0.5)*step, np.linspace(span[0], span[1], count + 1)
    bar, shear, size, way = waves
    worst = (0.0, 0.0, "", False, True)
    for name, function, moved, side in drives:
        values = np.array([np.atleast_1d(function(float(t))) for t in (ends if moved else middles)], dtype=float)
        values = (np.diff(values, axis=0)/step if moved else values).reshape(count, -1)
        largest = int(np.argmax(np.sum(values**2, axis=1)))
        aside = side is not None and side(float(middles[largest]), values[largest]) > SIDE_SHARE
        speed = shear if aside else bar
        if moved is None:
            gained = np.concatenate([np.zeros((1, values.shape[1])), np.cumsum(values, axis=0)*step])
            back = max(int(round(2*float((way/speed).sum())/step)), 1)
            values = gained[1:] - gained[np.maximum(np.arange(1, count + 1) - back, 0)]
        for part, share in [(values, 1.0), *pulses(values)]:
            frequency = middle_frequency(part, step)
            if frequency*(span[1] - span[0]) < _WHOLE_RUN:
                continue
            lag = share*float(phase_lag(frequency, speed, size, np.minimum(way, speed*(span[1] - span[0]))).sum())
            worst = max(worst, (lag, frequency, name, aside, part is values))
    lag, frequency, name, aside, whole = worst
    if lag > PHASE_LIMIT:
        cells = float(((shear if aside else bar)/(frequency*size)).min())
        warnings.warn(f"the elements are too long for the waves that {name} sends into the body: half of the spectrum of {'its history' if whole else 'a pulse or vibration on its history'} lies above "
                      f"{frequency:.4g} Hz, a {'shear ' if aside else ''}wave of about {cells:.3g} elements. On one way through the body such a wave falls behind by "
                      f"{'' if whole else 'its part of the load times '}about "
                      f"{lag:.2g} rad (limit {PHASE_LIMIT:g}): a pulse spreads and its peak falls. Elements {np.sqrt(lag/PHASE_LIMIT):.2g} times "
                      "shorter would do", WavelengthWarning, stacklevel=stacklevel)
