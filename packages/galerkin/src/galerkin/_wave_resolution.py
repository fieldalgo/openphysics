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

#: phase (rad) by which a wave falls behind on one way through the body before it is reported
PHASE_LIMIT = 0.05
#: a middle frequency below this over the length of the run says only that the run ended: a steady drive has 0.2
_WHOLE_RUN = 0.5
#: a drive with more than this share of its square along the face it acts on is judged by the shear speed
SIDE_SHARE = 0.1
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
    velocity then counts, None or its share along its face, a function of the time and the values there)]; span: (start, end) s; steps: of
    the run; waves: ``region_waves``."""
    count = int(min(max(steps, 64), _SAMPLES))
    step = (span[1] - span[0])/count
    middles, ends = span[0] + (np.arange(count) + 0.5)*step, np.linspace(span[0], span[1], count + 1)
    bar, shear, size, way = waves
    worst = (0.0, 0.0, "", False)
    for name, function, moved, side in drives:
        values = np.array([np.atleast_1d(function(float(t))) for t in (ends if moved else middles)], dtype=float)
        values = (np.diff(values, axis=0)/step if moved else values).reshape(count, -1)
        frequency = middle_frequency(values, step)
        if frequency*(span[1] - span[0]) < _WHOLE_RUN:
            continue
        largest = int(np.argmax(np.sum(values**2, axis=1)))
        aside = side is not None and side(float(middles[largest]), values[largest]) > SIDE_SHARE
        speed = shear if aside else bar
        lag = float(phase_lag(frequency, speed, size, np.minimum(way, speed*(span[1] - span[0]))).sum())
        worst = max(worst, (lag, frequency, name, aside))
    lag, frequency, name, aside = worst
    if lag > PHASE_LIMIT:
        cells = float(((shear if aside else bar)/(frequency*size)).min())
        warnings.warn(f"the elements are too long for the waves that {name} sends into the body: half of its history's spectrum lies above "
                      f"{frequency:.4g} Hz, a {'shear ' if aside else ''}wave of about {cells:.3g} elements. On one way through the body such a wave falls behind by about "
                      f"{lag:.2g} rad (limit {PHASE_LIMIT:g}): a pulse spreads and its peak falls. Elements {np.sqrt(lag/PHASE_LIMIT):.2g} times "
                      "shorter would do", WavelengthWarning, stacklevel=stacklevel)
