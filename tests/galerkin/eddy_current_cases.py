# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and closed forms of the pre-registered eddy-current cases E1-E5 (test support).

The cases, parameters and criteria were fixed before the solver existed (pre-registration
of 2026-12-07 in the project's private research notes); they are summarized in docs/packages/galerkin/eddy_current.md. Lengths in metres, SI throughout.

Meshes are structured and graded toward the conductor surfaces. ``level`` bisects every
interval of the level-0 grid ``level`` times (radially or along x) and doubles the angular
or transverse division, so each level halves every mesh size. The level-0 grid already
meets the pre-registered resolution condition: within 3 skin depths of a conducting
surface the element size normal to it is at most delta/2.

The closed forms are written in exp(+i omega t) with k = sqrt(-i omega mu sigma) (Re k > 0);
the public solver values are their complex conjugates.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.special import hankel1e, hankel2e, jve

from galerkin.mesh import Mesh

SIGMA = 5.8e7


def frequency_for(delta, *, mu_r=1.0, sigma=SIGMA):
    """The frequency in Hz at which the skin depth sqrt(2/(omega mu sigma)) equals delta."""
    return 1.0 / (np.pi * mu_0 * mu_r * sigma * delta ** 2)


def wavenumber(f, *, mu_r=1.0, sigma=SIGMA):
    """k = sqrt(-i omega mu sigma) = (1 - i)/delta, exp(+i omega t)."""
    return np.sqrt(-1j * 2 * np.pi * f * mu_0 * mu_r * sigma)


# -- graded 1D grids -------------------------------------------------------------------------

def _graded(length, first, ratio=1.5, largest=None):
    """Steps from a surface into a body of thickness ``length``: 6 steps of ``first`` (3 skin
    depths at first = delta/2), then growth by ``ratio`` up to ``largest``; the last step is
    merged so the steps sum exactly to ``length``."""
    largest = length / 4 if largest is None else largest
    first = min(first, largest)
    steps = []
    while sum(steps) < length:
        steps.append(first if len(steps) < 6 else min(steps[-1] * ratio, largest))
    steps[-1] = length - sum(steps[:-1])
    if len(steps) > 1 and steps[-1] < 0.5 * steps[-2]:
        steps[-2] += steps.pop()
    return np.asarray(steps)


def _bisect(points, level):
    for _ in range(level):
        mid = 0.5 * (points[1:] + points[:-1])
        out = np.empty(2 * len(points) - 1)
        out[0::2], out[1::2] = points, mid
        points = out
    return points


# -- polar meshes (E1, E2) -------------------------------------------------------------------

def _polar_mesh(radii, band_region, region_names, n_theta, outer_tag="outer"):
    """Triangulated disk: ring radii (radii[0] = 0 is the centre), one region per band."""
    radii = np.asarray(radii)
    n_rings = len(radii) - 1
    theta = np.linspace(0.0, 2 * np.pi, n_theta, endpoint=False)
    ring = radii[1:, None] * np.stack([np.cos(theta), np.sin(theta)])[:, None, :]
    nodes = np.concatenate([[[0.0, 0.0]], np.stack(ring, axis=-1).reshape(-1, 2)])
    it, itp = np.arange(n_theta), (np.arange(n_theta) + 1) % n_theta
    nid = lambda r, i: 1 + (r - 1) * n_theta + i                                     # noqa: E731
    fan = np.stack([np.zeros(n_theta, dtype=int), nid(1, it), nid(1, itp)], axis=1)
    k = np.arange(1, n_rings)[:, None]
    n00, n01, n10, n11 = nid(k, it), nid(k, itp), nid(k + 1, it), nid(k + 1, itp)
    # alternate the diagonal so the mesh has no preferred rotation sense
    flip = ((k + it[None, :]) % 2).astype(bool)
    t1 = np.where(flip[..., None], np.stack([n00, n01, n10], -1), np.stack([n00, n01, n11], -1))
    t2 = np.where(flip[..., None], np.stack([n01, n11, n10], -1), np.stack([n00, n11, n10], -1))
    triangles = np.concatenate([fan, np.stack([t1, t2], axis=2).reshape(-1, 3)])
    band = np.asarray(band_region)
    regions = np.concatenate([np.full(n_theta, band[0]), np.repeat(band[1:], 2 * n_theta)])
    outer = nid(n_rings, it)
    return Mesh(nodes, triangles, {outer_tag: outer}, {outer_tag: np.stack([outer, nid(n_rings, itp)], 1)},
                regions, region_names)


def wire_mesh(a, b, delta, level, n_theta0=16):
    """E1: round wire radius a ('wire') in air ('air') out to the ground circle r = b ('outer')."""
    inside = _graded(a, delta / 2)                 # steps from r = a inward
    outside = _graded(b - a, delta / 2)            # steps from r = a outward
    radii0 = np.unique(np.concatenate([[0.0], a - np.cumsum(inside)[:-1], [a], a + np.cumsum(outside)]))
    radii0[-1] = b
    if radii0[1] <= 0:
        raise ValueError("graded radii must start at the centre")
    radii = _bisect(radii0, level)
    band = (0.5 * (radii[1:] + radii[:-1]) > a).astype(int)
    return _polar_mesh(radii, band, ["wire", "air"], n_theta0 * 2 ** level)


def coax_mesh(a, b, c, delta, level, n_theta0=16):
    """E2: inner conductor r < a ('inner'), air a..b ('air'), outer tube b..c ('outer_conductor');
    the boundary r = c is tagged 'outer'."""
    inner = a - np.cumsum(_graded(a, delta / 2))[:-1]
    gap_lo = a + np.cumsum(_graded((b - a) / 2, delta / 2))
    gap_hi = b - np.cumsum(_graded((b - a) / 2, delta / 2))
    tube_lo = b + np.cumsum(_graded((c - b) / 2, delta / 2))
    tube_hi = c - np.cumsum(_graded((c - b) / 2, delta / 2))
    radii0 = np.unique(np.round(np.concatenate([[0.0, a, b, c], inner, gap_lo, gap_hi, tube_lo, tube_hi]),
                                decimals=15))
    radii = _bisect(radii0, level)
    mid = 0.5 * (radii[1:] + radii[:-1])
    band = np.where(mid < a, 0, np.where(mid < b, 1, 2))
    return _polar_mesh(radii, band, ["inner", "air", "outer_conductor"], n_theta0 * 2 ** level)


# -- rectangular mesh (E3, C-E1) -------------------------------------------------------------

def tensor_mesh(xs, ys, region_of):
    """Triangles of the tensor grid xs x ys, regions from region_of(xc, yc) -> index."""
    nx, ny = len(xs), len(ys)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    i, j = np.meshgrid(np.arange(nx - 1), np.arange(ny - 1), indexing="ij")
    n00 = (i * ny + j).ravel()
    n10, n01, n11 = n00 + ny, n00 + 1, n00 + ny + 1
    flip = ((i + j) % 2).ravel().astype(bool)
    t1 = np.where(flip[:, None], np.stack([n00, n10, n01], 1), np.stack([n00, n10, n11], 1))
    t2 = np.where(flip[:, None], np.stack([n10, n11, n01], 1), np.stack([n00, n11, n01], 1))
    triangles = np.concatenate([t1, t2])
    centre = nodes[triangles].mean(axis=1)
    return nodes, triangles, region_of(centre[:, 0], centre[:, 1])


def slab_mesh(t, w, g, delta, level, ny0=2):
    """E3: conductor x in [0, t] ('slab'), air gap x in [-g, 0] ('air'), height w; the
    ground line x = -g is boundary 'ground'."""
    into = np.cumsum(_graded(t, delta / 2))
    gap = -np.cumsum(_graded(g, delta / 2))
    into[-1], gap[-1] = t, -g
    xs = _bisect(np.unique(np.concatenate([[0.0], into, gap])), level)
    ys = np.linspace(0.0, w, ny0 * 2 ** level + 1)
    nodes, triangles, regions = tensor_mesh(xs, ys, lambda x, y: (x < 0).astype(int))
    ground = np.flatnonzero(np.isclose(nodes[:, 0], -g, rtol=0, atol=1e-15))
    return Mesh(nodes, triangles, {"ground": ground}, None, regions, ["slab", "air"])


# -- closed forms (exp(+i omega t)) ----------------------------------------------------------

def wire_internal_impedance(a, f, *, mu_r=1.0, sigma=SIGMA):
    """Internal impedance per metre of a round wire: k J0(ka) / (2 pi a sigma J1(ka))."""
    k = wavenumber(f, mu_r=mu_r, sigma=sigma)
    # jve/yve carry exp(-|Im z|); the scale is common to numerator and denominator
    return k * jve(0, k * a) / (2 * np.pi * a * sigma * jve(1, k * a))


def wire_impedance(a, b, f, *, mu_r=1.0, sigma=SIGMA):
    """E1: wire radius a with an ideal coaxial return at r = b (air between)."""
    return wire_internal_impedance(a, f, mu_r=mu_r, sigma=sigma) + 1j * 2 * np.pi * f * mu_0 * np.log(b / a) / (2 * np.pi)


def tube_internal_impedance(b, c, f, *, sigma=SIGMA):
    """Internal impedance per metre of a tube b < r < c carrying the return of an inner current,
    with no field outside r = c (H(c) = 0)."""
    k = wavenumber(f, sigma=sigma)
    # E_z = alpha (J0(kr) Y1(kc) - Y0(kr) J1(kc)) has H_phi(c) = 0; with H_phi(b) = I/(2 pi b)
    # and Z = -E_z(b)/I (the tube carries -I), Z = -k num / (2 pi b sigma den), where
    # num = J0(kb) Y1(kc) - Y0(kb) J1(kc) and den = J1(kb) Y1(kc) - Y1(kb) J1(kc). Written with
    # Hankel functions, 2i num = H2_0(kb) H1_1(kc) - H1_0(kb) H2_1(kc) (den alike), and with the
    # scaled hankel1e = H1 e^{-iz}, hankel2e = H2 e^{iz} the common factor e^{ik(c-b)} divides
    # out, leaving e^{-2ik(c-b)} (|.| = e^{-2(c-b)/delta}) on the small terms: no cancellation.
    small = np.exp(-2j * k * (c - b))
    num = hankel2e(0, k * b) * hankel1e(1, k * c) - hankel1e(0, k * b) * hankel2e(1, k * c) * small
    den = hankel2e(1, k * b) * hankel1e(1, k * c) - hankel1e(1, k * b) * hankel2e(1, k * c) * small
    return -k * num / (2 * np.pi * b * sigma * den)


def coax_impedance(a, b, c, f, *, sigma=SIGMA):
    """E2: loop impedance of the inner conductor against the outer tube."""
    return (wire_internal_impedance(a, f, sigma=sigma) + 1j * f * mu_0 * np.log(b / a)
            + tube_internal_impedance(b, c, f, sigma=sigma))


def slab_impedance(t, w, g, f, *, sigma=SIGMA):
    """E3: gamma coth(gamma t) / (sigma w) + i omega mu0 g / w, gamma = sqrt(i omega mu0 sigma) = i k
    (A'' = gamma^2 A in the slab, H = 0 at its back face x = t)."""
    gamma = 1j * wavenumber(f, sigma=sigma)
    return gamma / np.tanh(gamma * t) / (sigma * w) + 1j * 2 * np.pi * f * mu_0 * g / w


def wire_dc_inductance(a, b, *, mu_r=1.0):
    """E4: mu/(8 pi) + mu0 ln(b/a)/(2 pi)."""
    return mu_0 * mu_r / (8 * np.pi) + mu_0 * np.log(b / a) / (2 * np.pi)


def observed_order(errors):
    """log2 of successive error ratios (each level halves h)."""
    e = np.abs(np.asarray(errors, dtype=float))
    return np.log2(e[:-1] / e[1:])


def richardson(values, order=2.0):
    """Richardson extrapolation of the last two levels at the given order."""
    v = np.asarray(values)
    return v[-1] + (v[-1] - v[-2]) / (2 ** order - 1)


# -- strips in a box (C-E1, C-E2; reciprocity and the two-definition checks) -----------------

def _graded_line(breaks, delta, level, largest):
    """Grid through ``breaks`` (sorted), graded toward every break from both sides."""
    points = [breaks[0]]
    for lo, hi in zip(breaks[:-1], breaks[1:]):
        half = (hi - lo) / 2
        left = lo + np.cumsum(_graded(half, delta / 2, largest=min(largest, half / 2)))
        right = hi - np.concatenate([np.cumsum(_graded(half, delta / 2, largest=min(largest, half / 2)))[::-1],
                                     [0.0]])
        left[-1] = right[0] = lo + half
        right[-1] = hi
        points.extend(left[:-1])
        points.extend(right)
    return _bisect(np.asarray(points), level)


STRIP_WIDTH, STRIP_HEIGHT, BOX = 1.0e-3, 0.2e-3, 10e-3


def strips_mesh(delta, level, centres=(-0.75e-3, 0.75e-3)):
    """Rectangular conductors 1.0 x 0.2 mm centred at (cx, 0), regions 'strip0', 'strip1', ...,
    in an air box 10 x 10 mm centred at the origin whose boundary is tagged 'box'."""
    hw, hh, hb = STRIP_WIDTH / 2, STRIP_HEIGHT / 2, BOX / 2
    xb = sorted({-hb, hb, *(c - hw for c in centres), *(c + hw for c in centres)})
    xs = _graded_line(np.asarray(xb), delta, level, largest=0.5e-3)
    ys = _graded_line(np.asarray([-hb, -hh, hh, hb]), delta, level, largest=0.5e-3)

    def region_of(x, y):
        out = np.full(x.shape, len(centres))
        for i, c in enumerate(centres):
            out[(np.abs(x - c) < hw) & (np.abs(y) < hh)] = i
        return out

    nodes, triangles, regions = tensor_mesh(xs, ys, region_of)
    box = np.flatnonzero(np.isclose(np.abs(nodes[:, 0]), hb, rtol=0, atol=1e-15)
                         | np.isclose(np.abs(nodes[:, 1]), hb, rtol=0, atol=1e-15))
    names = [f"strip{i}" for i in range(len(centres))] + ["air"]
    return Mesh(nodes, triangles, {"box": box}, None, regions, names)
