# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal: the grounded bottom of the grounded-rectangle panel solvers split into x bands.

Both grounded-bottom solvers describe the bottom's current density by its Neumann cosine
series sigma(x) = c_0 + sum_m c_m cos(k_m x), k_m = m pi / W, and return the whole-bottom Gram
by Parseval. On a band [a, b] the same coefficients integrate in closed form:

    integral_a^b sigma_i sigma_j dx = c_i^T M c_j,  M_mn = (S_{|m-n|} + S_{m+n}) / 2,
    S_0 = b - a,  S_j = (sin(j pi b / W) - sin(j pi a / W)) / (j pi / W),
    integral_a^b sigma_i dx = c_i^T S_{0..K}.

Bands that cover [0, W] sum to diag(W, W/2, ...), the Parseval weights, so the band values sum
to the whole bottom up to rounding. No quantity is approximated beyond the solvers' own series.
Use ``laplace_boundary.solve_grounded_rectangle_ground_bands`` and
``solve_grounded_corner_rectangle_ground_bands``.
"""
from dataclasses import dataclass

import numpy as np

from . import _laplace_panels as kernel

__all__ = []

#: largest number of band breaks
MAX_BREAKS = 64
#: rows of M built at once
_ROWS = 256


@dataclass(frozen=True)
class RectangleBoundaryGroundBandsResult:
    """A grounded-bottom edges result and its bottom split into bands along x.

    ``edges`` is the edges result of the same solve, bit for bit. Band k spans
    ``band_starts[k]``..``band_ends[k]`` (m), left to right, covering the bottom.
    ``band_current_gram[k]`` is integral over the band of j_i*j_j dx (1/m) and
    ``band_current_integrals[k]`` integral of j_i dx (dimensionless) for unit
    integrated current on conductor i; the bands of conductor i sum to -1.
    ``band_partition_error`` is the larger of the bands' Gram sum against the
    whole bottom (entrywise, relative to sqrt(G_ii G_jj) of the whole bottom) and
    their current sum (absolute); ``band_refinement_error`` the largest band
    change between the Fourier/quadrature levels the solver already compares,
    relative to the band's sqrt(G_ii G_jj).
    """

    edges: object
    band_starts: np.ndarray
    band_ends: np.ndarray
    band_current_gram: np.ndarray
    band_current_integrals: np.ndarray
    band_partition_error: float
    band_refinement_error: float

    def __post_init__(self):
        for name in ('band_starts', 'band_ends', 'band_current_gram', 'band_current_integrals'):
            value = np.asarray(getattr(self, name), dtype=float)
            frozen = np.frombuffer(value.tobytes(), dtype=float).reshape(value.shape)
            object.__setattr__(self, name, frozen)


def breaks_m(ground_breaks, width):
    """Validated band breaks in m: 1..64 finite, strictly increasing, strictly inside (0, width)."""
    if isinstance(ground_breaks, (str, bytes)):
        raise ValueError('ground_breaks must be a sequence of 1..64 x positions in m')  # noqa: TRY004
    try:
        raw = np.asarray(ground_breaks)
    except (TypeError, ValueError) as exc:
        raise ValueError('ground_breaks must be a sequence of 1..64 x positions in m') from exc
    if raw.ndim != 1 or not 1 <= len(raw) <= MAX_BREAKS or raw.dtype.kind not in 'fiu':
        raise ValueError('ground_breaks must be a sequence of 1..64 x positions in m')
    breaks = raw.astype(float)
    if not np.all(np.isfinite(breaks)):
        raise ValueError('ground_breaks must be finite')
    tolerance = 128 * np.finfo(float).eps * width
    if breaks[0] <= tolerance or breaks[-1] >= width - tolerance or np.any(np.diff(breaks) <= tolerance):
        raise ValueError('ground_breaks must increase strictly inside (0, width)')
    return breaks


def _moments(edges, w, modes):
    """S_j for j = 0..2*modes on each band of normalized ``edges`` (shape bands x (2*modes + 1))."""
    j = np.arange(1, 2 * modes + 1)
    k = j * np.pi / w
    upper = np.sin(k[None] * edges[1:, None])
    lower = np.sin(k[None] * edges[:-1, None])
    return np.column_stack((edges[1:] - edges[:-1], (upper - lower) / k[None]))


def band_values(c, edges, w, unit):
    """Band Grams (1/m) and integrals of cosine coefficients ``c`` ((modes + 1) x conductors).

    ``edges`` are the normalized band boundaries 0 = e_0 < ... < e_B = w.
    """
    modes = c.shape[0] - 1
    moments = _moments(edges, w, modes)
    index = np.arange(modes + 1)
    grams = np.zeros((len(edges) - 1, c.shape[1], c.shape[1]))
    for start in range(0, modes + 1, _ROWS):
        rows = index[start:start + _ROWS]
        difference = abs(rows[:, None] - index[None])
        total = rows[:, None] + index[None]
        for band, s in enumerate(moments):
            block = (s[difference] + s[total]) / 2
            grams[band] += c[rows].T @ (block @ c)
    grams = (grams + np.transpose(grams, (0, 2, 1))) / 2
    integrals = moments[:, :modes + 1] @ c
    return grams / unit, integrals


def _scale(grams):
    diagonal = np.sqrt(np.clip(np.diagonal(grams, axis1=-2, axis2=-1), 0, None))
    return diagonal[..., :, None] * diagonal[..., None, :]


def scaled_difference(a, b):
    """Largest |a - b| relative to b's sqrt(G_ii G_jj), per band."""
    scale = _scale(b)
    difference = abs(a - b)
    if not np.isfinite(difference).all():
        return float('inf')
    return float(np.max(np.divide(difference, scale, out=np.where(difference == 0, 0.0, np.inf), where=scale > 0)))


def check(grams, integrals, whole_gram, whole_integral, refinement):
    """Partition, symmetry/PSD and refinement checks at 1e-12 / 1e-10; return the partition error."""
    partition = max(scaled_difference(grams.sum(axis=0)[None], whole_gram[None]),
                    float(np.max(abs(integrals.sum(axis=0) - whole_integral))))
    if not partition <= 1e-12:
        raise ValueError('ground bands do not sum to the whole bottom')
    if not refinement <= 1e-10:
        raise ValueError('ground band Fourier/quadrature refinement did not converge')
    for gram in grams:
        trace = float(np.trace(gram))
        if np.max(abs(gram - gram.T)) > 1e-10 * max(trace, np.finfo(float).tiny):
            raise ValueError('ground band Gram is not symmetric')
        if np.linalg.eigvalsh(gram).min() < -1e-10 * trace:
            raise ValueError('ground band Gram is not positive semidefinite')
    return partition


def normalized_edges(breaks, unit, w):
    return np.concatenate(([0.0], breaks / unit, [w]))


def constant(polygons, *, width, height, ground_breaks, panels_per_edge, ground_modes, interpolation_degree):
    """Bands of ``laplace_boundary.solve_grounded_rectangle_edges`` (constant panels)."""
    from . import laplace_boundary as boundary
    width_m, height_m = kernel.positive(width, 'width'), kernel.positive(height, 'height')
    breaks = breaks_m(ground_breaks, width_m)
    whole, raw = boundary._rectangle_result(polygons, width=width, height=height, panels_per_edge=panels_per_edge,
                                            ground_modes=ground_modes, interpolation_degree=interpolation_degree)
    n = len(whole.capacitance_per_permittivity)
    edges_result = boundary.RectangleBoundaryEdgesResult(whole, *kernel.edge_currents(
        raw['current'], raw['a'], raw['b'], raw['owners'], raw['count'], raw['unit'],
        whole.current_gram[:n], whole.current_integrals[:n]))
    unit = raw['unit']
    w, h = width_m / unit, height_m / unit
    edges = normalized_edges(breaks, unit, w)
    modes = int(ground_modes)
    # The bottom's density for the panel currents, as ``ground_part`` sums it: the whole bottom
    # is that function at 2*modes and order 8, checked against modes and order 6.
    fine = -_coefficients(raw['a'], raw['b'], raw['current'], w, h, 2 * modes, 8)
    coarse = -_coefficients(raw['a'], raw['b'], raw['current'], w, h, modes, 6)
    grams, integrals = band_values(fine, edges, w, unit)
    coarse_grams, _ = band_values(coarse, edges, w, unit)
    refinement = scaled_difference(coarse_grams, grams)
    partition = check(grams, integrals, whole.current_gram[n], whole.current_integrals[n], refinement)
    return RectangleBoundaryGroundBandsResult(edges_result, edges[:-1] * unit, edges[1:] * unit, grams, integrals,
                                              partition, refinement)


def _coefficients(a, b, current, w, h, modes, order):
    """c of the bottom density of panel ``current`` (the terms of ``_laplace_panels.ground_part``)."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    p = (a[:, None] + (nodes[None, :, None] + 1) / 2 * (b - a)[:, None]).reshape(-1, 2)
    q = (current[:, None, :] * (weights[None, :, None] / 2)).reshape(-1, current.shape[1])
    out = np.zeros((modes + 1, current.shape[1]))
    out[0] = current.sum(axis=0) / w
    for first in range(1, modes + 1, 128):
        m = np.arange(first, min(first + 128, modes + 1))
        k = (m * np.pi / w)[:, None]
        ratio = np.exp(-k * p[None, :, 1]) * (1 + np.exp(-2 * k * (h - p[None, :, 1]))) / (1 + np.exp(-2 * k * h))
        out[m] = 2 / w * (np.cos(k * p[None, :, 0]) * ratio @ q)
    return out


def corner(polygons, *, width, height, ground_breaks, panels_per_edge, ground_modes, interpolation_degree,
           extrapolate, extrapolation_stages):
    """Bands of ``laplace_boundary.solve_grounded_corner_rectangle_edges``, combined like its levels."""
    from ._laplace_grounded_corner_field import solve
    width_m = kernel.positive(width, 'width')
    breaks = breaks_m(ground_breaks, width_m)
    levels = []
    edges_result = solve(polygons, width=width, height=height, panels_per_edge=panels_per_edge,
                         ground_modes=ground_modes, interpolation_degree=interpolation_degree,
                         extrapolate=extrapolate, extrapolation_stages=extrapolation_stages, ground=levels)
    _, w, unit = levels[0]
    edges = normalized_edges(breaks, unit, w)
    modes = levels[0][0][1].shape[0] - 1
    values, refinement = [], 0.0
    for (low, high), _, _ in levels:
        grams, integrals = band_values(high, edges, w, unit)
        quadrature, _ = band_values(low, edges, w, unit)
        truncated, _ = band_values(high[:modes // 2 + 1], edges, w, unit)
        refinement = max(refinement, scaled_difference(quadrature, grams), scaled_difference(truncated, grams))
        values.append((grams, integrals))
    # The combination of ``_laplace_grounded_corner_field.solve``, in its solve order.
    if len(values) == 1:
        grams, integrals = values[0]
    elif len(values) == 2:
        grams = 2 * values[1][0] - values[0][0]
        integrals = 2 * values[1][1] - values[0][1]
    else:
        grams = (values[0][0] - 18 * values[1][0] + 32 * values[2][0]) / 15
        integrals = (values[0][1] - 18 * values[1][1] + 32 * values[2][1]) / 15
    whole = edges_result.whole
    n = len(whole.capacitance_per_permittivity)
    partition = check(grams, integrals, whole.current_gram[n], whole.current_integrals[n], refinement)
    return RectangleBoundaryGroundBandsResult(edges_result, edges[:-1] * unit, edges[1:] * unit, grams, integrals,
                                              partition, refinement)
