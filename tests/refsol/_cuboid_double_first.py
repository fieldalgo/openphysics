# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first block implementation's double-precision corner sums, kept verbatim for the registered-failure tests
(test_permanent_magnet_3d_cuboid_registered.py); not used by the product."""

import math

import numpy as np
from scipy.constants import mu_0 as MU0


def _lnp(x, y, z):
    """ln(x + R), R = |(x, y, z)|, without cancellation for x < 0 (0 where it is singular: y = z = 0, x <= 0)."""
    r = math.sqrt(x * x + y * y + z * z)
    if x >= 0:
        return math.log(x + r) if x + r > 0 else 0.0
    rho2 = y * y + z * z
    return (math.log(rho2) if rho2 > 0 else 0.0) - math.log(r - x)


def _at(num, den):
    """atan(num/den), 0 where den = 0 (every caller's coefficient vanishes there)."""
    return math.atan(num / den) if den != 0 else 0.0


def _psi_par(a, b, c):
    r = math.sqrt(a * a + b * b + c * c)
    return (a * (b * b - c * c) / 2 * _lnp(a, b, c) + b * (a * a - c * c) / 2 * _lnp(b, a, c)
            - a * b * c * _at(a * b, c * r) + (2 * c * c - a * a - b * b) * r / 6)


def _dpsi_par_da(a, b, c):
    r = math.sqrt(a * a + b * b + c * c)
    return (b * b - c * c) / 2 * _lnp(a, b, c) + a * b * _lnp(b, a, c) - b * c * _at(a * b, c * r) - a * r / 2


def _dpsi_par_dc(a, b, c):
    r = math.sqrt(a * a + b * b + c * c)
    return -a * c * _lnp(a, b, c) - b * c * _lnp(b, a, c) - a * b * _at(a * b, c * r) + c * r


def _psi_perp(s1, b, s2):
    r = math.sqrt(s1 * s1 + b * b + s2 * s2)
    return ((s1 * b * b / 2 - s1 ** 3 / 6) * _lnp(s2, s1, b) + (s2 * b * b / 2 - s2 ** 3 / 6) * _lnp(s1, b, s2)
            + s1 * b * s2 * _lnp(b, s1, s2) - s1 * s1 * b / 2 * _at(b * s2, s1 * r) - b ** 3 / 6 * _at(s1 * s2, b * r)
            - b * s2 * s2 / 2 * _at(s1 * b, s2 * r) - s1 * s2 * r / 3)


def _dpsi_perp_ds1(s1, b, s2):
    r = math.sqrt(s1 * s1 + b * b + s2 * s2)
    return ((b * b - s1 * s1) / 2 * _lnp(s2, s1, b) + b * s2 * _lnp(b, s1, s2) - s1 * b * _at(b * s2, s1 * r)
            - s2 * r / 2)


def _dpsi_perp_db(s1, b, s2):
    r = math.sqrt(s1 * s1 + b * b + s2 * s2)
    return (s1 * b * _lnp(s2, s1, b) + b * s2 * _lnp(s1, b, s2) + s1 * s2 * _lnp(b, s1, s2)
            - s1 * s1 / 2 * _at(b * s2, s1 * r) - b * b / 2 * _at(s1 * s2, b * r) - s2 * s2 / 2 * _at(s1 * b, s2 * r))


def _faces(lo, hi, m):
    """Charged faces of a block: (axis k, coordinate z, sigma) for sigma = +-M_k on the faces normal to k."""
    return [(k, z, s * m[k]) for k in range(3) if m[k] != 0.0 for z, s in ((hi[k], 1.0), (lo[k], -1.0))]


def _lnp_v(x, y, z):
    """Vectorized _lnp."""
    r = np.sqrt(x * x + y * y + z * z)
    rho2 = y * y + z * z
    with np.errstate(divide="ignore", invalid="ignore"):
        pos = np.where(x + r > 0, np.log(np.where(x >= 0, x + r, 1.0)), 0.0)
        neg = np.where(rho2 > 0, np.log(np.where(rho2 > 0, rho2, 1.0)), 0.0) - np.log(np.where(x < 0, r - x, 1.0))
    return np.where(x >= 0, pos, neg)


def _block_h(x, lo, hi, m):
    """H at the points x (N, 3) of a block [lo, hi] with magnetization m (A/m), from its face charges."""
    x = np.atleast_2d(x)
    h = np.zeros((len(x), 3))
    for k, z, sigma in _faces(lo, hi, m):
        p, q = (k + 1) % 3, (k + 2) % 3
        c = x[:, k] - z
        for pp, sa in ((lo[p], 1.0), (hi[p], -1.0)):
            a = x[:, p] - pp
            for qq, sb in ((lo[q], 1.0), (hi[q], -1.0)):
                b = x[:, q] - qq
                s = sa * sb * sigma / (4 * math.pi)
                r = np.sqrt(a * a + b * b + c * c)
                h[:, p] -= s * _lnp_v(b, a, c)
                h[:, q] -= s * _lnp_v(a, b, c)
                den = c * r
                with np.errstate(divide="ignore", invalid="ignore"):
                    h[:, k] += s * np.where(den != 0, np.arctan(a * b / np.where(den != 0, den, 1.0)), 0.0)
    return h


def _double(lo2, hi2, lo1, hi1):
    """Difference coordinates x2 - x1 at the corner pairs of two intervals, with the signs of a double integral."""
    return [(x2 - x1, s2 * s1) for x2, s2 in ((hi2, 1.0), (lo2, -1.0)) for x1, s1 in ((hi1, -1.0), (lo1, 1.0))]


def _pair(face1, face2, lo1, hi1, lo2, hi2):
    """(K, dK/d(shift of face 2) as a 3-vector) of two charged faces (without sigma)."""
    k1, z1, _ = face1
    k2, z2, _ = face2
    grad = np.zeros(3)
    if k1 == k2:
        k = k1
        p, q = (k + 1) % 3, (k + 2) % 3
        c = z2 - z1
        total = 0.0
        for a, sa in _double(lo2[p], hi2[p], lo1[p], hi1[p]):
            for b, sb in _double(lo2[q], hi2[q], lo1[q], hi1[q]):
                s = sa * sb
                total += s * _psi_par(a, b, c)
                grad[p] += s * _dpsi_par_da(a, b, c)
                grad[q] += s * _dpsi_par_da(b, a, c)
                grad[k] += s * _dpsi_par_dc(a, b, c)
        return total, grad
    m = 3 - k1 - k2
    total = 0.0
    for s1, t1 in ((hi2[k1] - z1, 1.0), (lo2[k1] - z1, -1.0)):          # face 2 spans axis k1, face 1 sits at z1
        for s2, t2 in ((z2 - lo1[k2], 1.0), (z2 - hi1[k2], -1.0)):      # face 1 spans axis k2, face 2 sits at z2
            for b, tb in _double(lo2[m], hi2[m], lo1[m], hi1[m]):
                s = t1 * t2 * tb
                total += s * _psi_perp(s1, b, s2)
                grad[k1] += s * _dpsi_perp_ds1(s1, b, s2)
                grad[k2] += s * _dpsi_perp_ds1(s2, b, s1)
                grad[m] += s * _dpsi_perp_db(s1, b, s2)
    return total, grad


def _block_interaction(lo1, hi1, m1, lo2, hi2, m2):
    """(U, force on block 2): U = mu0/(4 pi) sum sigma1 sigma2 K, F2 = -grad U."""
    u, f = 0.0, np.zeros(3)
    for face1 in _faces(lo1, hi1, m1):
        for face2 in _faces(lo2, hi2, m2):
            k, g = _pair(face1, face2, lo1, hi1, lo2, hi2)
            w = MU0 * face1[2] * face2[2] / (4 * math.pi)
            u += w * k
            f -= w * g
    return u, f
