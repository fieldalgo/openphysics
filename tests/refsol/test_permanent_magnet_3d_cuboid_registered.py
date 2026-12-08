# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The block gates K1 and K5(a)(b) as first registered, on the first implementation (corner sums in double).

This module is outside the landing batch: it keeps the first registration's assertions that fail. The first
implementation summed the face-charge corner terms in double precision; it was replaced by 32-digit mpmath sums
(registration R2), under which K1 and K5(a)(b) pass (tests/refsol/test_permanent_magnet_3d_cuboid.py). Its double
corner sums are kept verbatim in _cuboid_double_first.py (the functions _lnp to _block_interaction of that
implementation); here cuboid and two_cuboids are thin wrappers around them, followed by the rewrite, the cases and
K1, K5(a)(b) as first written. Registered gates:
K1 double against the 50-digit rewrite <= 1e-13; K5(a) Newton's third law and (b) mirror symmetry <= 1e-13. First
recorded: K1 1.07e-11, K5(a) 1.9e-12, K5(b) 2.2e-12.
"""

import random
from types import SimpleNamespace

import mpmath as mp
import numpy as np

from _cuboid_double_first import _block_h, _block_interaction, _faces
from refsol import permanent_magnet_3d as _product


# ---- wrappers around the first implementation's double corner sums -------------------------------------------------


def _cuboid(x, *, box_size, position, remanent_flux_density):
    size, c, br = (np.asarray(v, float) for v in (box_size, position, remanent_flux_density))
    x = np.atleast_2d(np.asarray(x, float))
    lo, hi = c - size / 2, c + size / 2
    m = br / _product.MU0
    h = _block_h(x, lo, hi, m)
    b = _product.MU0 * h
    inside = np.all((x > lo) & (x < hi), axis=1)
    b[inside] += _product.MU0 * m
    return SimpleNamespace(magnetic_flux_density=b, magnetic_field=h)


def _two_cuboids(*, box_size, position, remanent_flux_density):
    size, c, br = (np.asarray(v, float) for v in (box_size, position, remanent_flux_density))
    lo, hi = c - size / 2, c + size / 2
    m = br / _product.MU0
    _, f2 = _block_interaction(lo[0], hi[0], m[0], lo[1], hi[1], m[1])
    return SimpleNamespace(force=np.array([-f2, f2]))


pm = SimpleNamespace(MU0=_product.MU0, cuboid=_cuboid, two_cuboids=_two_cuboids, _faces=_faces)
mp.mp.dps = 50
MU0 = mp.mpf(pm.MU0)
PI = mp.pi
SEED = 20261207


# ---- the mpmath rewrite ---------------------------------------------------------------------------------------------

def lnp(x, y, z):
    r = mp.sqrt(x * x + y * y + z * z)
    if x >= 0:
        return mp.log(x + r) if x + r > 0 else mp.mpf(0)
    rho2 = y * y + z * z
    return (mp.log(rho2) if rho2 > 0 else 0) - mp.log(r - x)


def at(num, den):
    return mp.atan(num / den) if den != 0 else mp.mpf(0)


def faces(lo, hi, m):
    return [(k, z, s * m[k]) for k in range(3) if m[k] != 0 for z, s in ((hi[k], 1), (lo[k], -1))]


def block_h(x, lo, hi, m):
    h = [mp.mpf(0)] * 3
    for k, z, sigma in faces(lo, hi, m):
        p, q = (k + 1) % 3, (k + 2) % 3
        c = x[k] - z
        for pp, sa in ((lo[p], 1), (hi[p], -1)):
            for qq, sb in ((lo[q], 1), (hi[q], -1)):
                a, b = x[p] - pp, x[q] - qq
                s = sa * sb * sigma / (4 * PI)
                r = mp.sqrt(a * a + b * b + c * c)
                h[p] -= s * lnp(b, a, c)
                h[q] -= s * lnp(a, b, c)
                h[k] += s * at(a * b, c * r)
    return h


def block_b(x, lo, hi, m, inside=None):
    h = block_h(x, lo, hi, m)
    if inside is None:
        inside = all(lo[i] < x[i] < hi[i] for i in range(3))
    return [MU0 * (h[i] + (m[i] if inside else 0)) for i in range(3)], h


def psi_par(a, b, c):
    r = mp.sqrt(a * a + b * b + c * c)
    return (a * (b * b - c * c) / 2 * lnp(a, b, c) + b * (a * a - c * c) / 2 * lnp(b, a, c) - a * b * c * at(a * b, c * r)
            + (2 * c * c - a * a - b * b) * r / 6)


def psi_perp(s1, b, s2):
    r = mp.sqrt(s1 * s1 + b * b + s2 * s2)
    return ((s1 * b * b / 2 - s1 ** 3 / 6) * lnp(s2, s1, b) + (s2 * b * b / 2 - s2 ** 3 / 6) * lnp(s1, b, s2)
            + s1 * b * s2 * lnp(b, s1, s2) - s1 * s1 * b / 2 * at(b * s2, s1 * r) - b ** 3 / 6 * at(s1 * s2, b * r)
            - b * s2 * s2 / 2 * at(s1 * b, s2 * r) - s1 * s2 * r / 3)


def double(lo2, hi2, lo1, hi1):
    return [(x2 - x1, t2 * t1) for x2, t2 in ((hi2, 1), (lo2, -1)) for x1, t1 in ((hi1, -1), (lo1, 1))]


def energy(lo1, hi1, m1, lo2, hi2, m2):
    """U = mu0/(4 pi) sum sigma1 sigma2 K."""
    u = mp.mpf(0)
    for k1, z1, s1g in faces(lo1, hi1, m1):
        for k2, z2, s2g in faces(lo2, hi2, m2):
            if k1 == k2:
                p, q = (k1 + 1) % 3, (k1 + 2) % 3
                kk = sum(ta * tb * psi_par(a, b, z2 - z1) for a, ta in double(lo2[p], hi2[p], lo1[p], hi1[p])
                         for b, tb in double(lo2[q], hi2[q], lo1[q], hi1[q]))
            else:
                mm = 3 - k1 - k2
                kk = sum(t1 * t2 * tb * psi_perp(s1, b, s2)
                         for s1, t1 in ((hi2[k1] - z1, 1), (lo2[k1] - z1, -1))
                         for s2, t2 in ((z2 - lo1[k2], 1), (z2 - hi1[k2], -1))
                         for b, tb in double(lo2[mm], hi2[mm], lo1[mm], hi1[mm]))
            u += MU0 * s1g * s2g / (4 * PI) * kk
    return u


def mpv(v):
    return [mp.mpf(float(x)) for x in v]


def dipole_b(x, c, m):
    r = [x[i] - c[i] for i in range(3)]
    d = mp.sqrt(sum(t * t for t in r))
    u = [t / d for t in r]
    mu = sum(m[i] * u[i] for i in range(3))
    return [MU0 * (3 * mu * u[i] - m[i]) / (4 * PI * d ** 3) for i in range(3)]


def dipole_force(c1, m1, c2, m2):
    r = [c2[i] - c1[i] for i in range(3)]
    d = mp.sqrt(sum(t * t for t in r))
    u = [t / d for t in r]
    a, b = sum(m1[i] * u[i] for i in range(3)), sum(m2[i] * u[i] for i in range(3))
    mm = sum(m1[i] * m2[i] for i in range(3))
    return [3 * MU0 / (4 * PI * d ** 4) * (a * m2[i] + b * m1[i] + mm * u[i] - 5 * a * b * u[i]) for i in range(3)]


def norm(v):
    return mp.sqrt(sum(t * t for t in v))


# ---- cases -----------------------------------------------------------------------------------------------------------

L0 = 0.01
BLOCK = dict(size=np.array([1.0, 0.6, 0.3]) * L0, centre=np.array([0.001, -0.002, 0.0015]),
             br=np.array([0.4, -0.7, 0.9]))


def bounds(size, centre):
    return centre - size / 2, centre + size / 2


def surface_distance(x, lo, hi):
    inside = np.all((x > lo) & (x < hi))
    if inside:
        return float(np.min(np.minimum(x - lo, hi - x)))
    return float(np.linalg.norm(np.maximum(0, np.maximum(lo - x, x - hi))))


def points(rng, n, lo, hi, rmax, inside=None):
    size = hi - lo
    centre = (lo + hi) / 2
    big = float(size.max())
    out = []
    while len(out) < n:
        x = centre + np.array([rng.uniform(-rmax, rmax) for _ in range(3)])
        if np.linalg.norm(x - centre) > rmax or surface_distance(x, lo, hi) < 0.05 * big:
            continue
        if inside is not None and bool(np.all((x > lo) & (x < hi))) != inside:
            continue
        out.append(x)
    return np.array(out)


def rel(a, b):
    return float(norm([a[i] - b[i] for i in range(3)]) / norm(b))


# ---- K1 ---------------------------------------------------------------------------------------------------------------

def test_k1_double_against_the_rewrite():
    rng = random.Random(SEED)
    lo, hi = bounds(BLOCK["size"], BLOCK["centre"])
    L = float(BLOCK["size"].max())
    x = np.vstack([points(rng, 40, lo, hi, 0.6 * L, inside=True), points(rng, 160, lo, hi, 10 * L, inside=False)])
    res = pm.cuboid(x, box_size=BLOCK["size"], position=BLOCK["centre"], remanent_flux_density=BLOCK["br"])
    m = mpv(BLOCK["br"] / pm.MU0)
    worst = 0.0
    for k, p in enumerate(x):
        b, h = block_b(mpv(p), mpv(lo), mpv(hi), m)
        worst = max(worst, rel(mpv(res.magnetic_flux_density[k]), b), rel(mpv(res.magnetic_field[k]), h))
    assert worst <= 1e-13, worst


# ---- K5 ---------------------------------------------------------------------------------------------------------------

def arrangements():
    rng = random.Random(SEED + 5)
    out = []
    for i in range(20):
        size = np.array([[rng.uniform(0.3, 1.0) * L0 for _ in range(3)] for _ in range(2)])
        c1 = np.array([rng.uniform(-L0, L0) for _ in range(3)])
        short = float(size.min())
        axis = rng.randrange(3)
        offset = np.array([rng.uniform(-L0, L0) for _ in range(3)])
        gap = rng.uniform(0.1 * short, L0)
        offset[axis] = rng.choice([-1, 1]) * ((size[0, axis] + size[1, axis]) / 2 + gap)
        c2 = c1 + offset
        if i < 18:
            k1, k2 = divmod(i // 2, 3)
            br = np.zeros((2, 3))
            br[0, k1] = rng.choice([-1, 1]) * 1.2
            br[1, k2] = rng.choice([-1, 1]) * 1.0
        else:
            br = np.array([[rng.uniform(-1, 1) for _ in range(3)] for _ in range(2)])
        out.append((size, np.array([c1, c2]), br))
    return out


def force(size, centre, br):
    return pm.two_cuboids(box_size=size, position=centre, remanent_flux_density=br).force


def test_k5ab_newton_and_mirror_as_registered():
    worst = dict(newton=0.0, mirror=0.0)
    for size, centre, br in arrangements():
        f = force(size, centre, br)
        scale = float(np.linalg.norm(f[1]))
        swapped = force(size[::-1], centre[::-1], br[::-1])
        worst["newton"] = max(worst["newton"], float(np.linalg.norm(swapped[1] + f[1])) / scale)
        for e in range(3):
            flip = np.ones(3)
            flip[e] = -1
            mirrored = force(size, centre * flip, br * flip)
            worst["mirror"] = max(worst["mirror"], float(np.linalg.norm(mirrored[1] - f[1] * flip)) / scale)
    print("K5(a)(b) as registered, double corner sums:", worst)
    assert worst["newton"] <= 1e-13 and worst["mirror"] <= 1e-13, worst
