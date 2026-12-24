# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.permanent_magnet_3d's blocks (cuboid, two_cuboids) against their own physics, gates fixed before the results.

The face-charge formulas of the module text are rewritten here in mpmath (50 digits). L is a block's longest side,
l the shortest side of the two blocks; differences are fourth-order central with h = 1e-8 L; random numbers come
from random.Random(20261207).
K1  double against the mpmath rewrite: 200 points 0.05 L or more from the surface, within 10 L: <= 1e-13;
K2  div B = 0, curl H = 0 at 200 points 0.05 L or more from the surface: <= 1e-12 of |B|/r (|H|/r); at 100 face
    points 0.05 L or more from the face's edges, B.n and H x n continuous: <= 1e-12 (both sides evaluated 1e-30 L
    off the face in the rewrite);
K3  the field against the face-charge Coulomb integral by mpmath 2D quadrature at 20 and 30 digits (a point whose two
    quadratures differ by more than 1e-13 is undecidable): 50 points 0.05 L or more outside:
    <= 1e-12;
K4  far field of a 1 : 0.6 : 0.3 block against the dipole M V, d = 10, 20, 40 L, in the rewrite: observed order
    >= 1.9 (the cube is reported, predicted 4);
K5  forces, 20 arrangements (each of the 9 axis pairs of magnetization twice, 2 arbitrary), gap >= 0.1 l:
    (a) Newton's third law and (b) mirror symmetry <= 1e-13; (c) the force against the position derivative of the
    rewrite's co-energy <= 1e-10; (d) against the quadrature of sigma2 mu0 H1 over block 2's faces (double, as K3)
    <= 1e-10 (block 2's faces carry the private double field _block_h_fast); (e) against the dipole-dipole force at d = 10, 20, 40 L in the rewrite: observed order >= 1.9;
K6  torques, the same 20 arrangements: (a) the closed-form torque on block 2 about o = block 1's
    centre and about o = block 2's centre against the quadrature of (r - o) x sigma2 mu0 H1 over block 2's faces with
    K5(d)'s rule (double _block_h_fast, 24 and 48 panels of 10-point Gauss-Legendre; an arrangement whose two
    quadratures differ by more than 1e-11, a tenth of the gate, is undecidable and not a pass): <= 1e-10 of |tau|;
    (b) moving the reference point, tau(c2) = tau(c1) + (c1 - c2) x F: <= 1e-13; (c) block 1's torque from the
    identity tau1 + tau2 = 0 against the closed form with the blocks swapped: <= 1e-13; (b) and (c) of |tau| + d |F|,
    d = |c2 - c1|. Report only: the force from the exact derivatives against two_cuboids' force.
"""

import math
import random

import mpmath as mp
import numpy as np
import pytest
from mpmath import libmp

from refsol import permanent_magnet_3d as pm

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


# ---- K2 ---------------------------------------------------------------------------------------------------------------

def jacobian(f, x, h):
    cols = []
    for j in range(3):
        def g(t):
            y = list(x)
            y[j] += t
            return f(y)
        f2, f1, m1, m2 = g(2 * h), g(h), g(-h), g(-2 * h)
        cols.append([(-f2[i] + 8 * f1[i] - 8 * m1[i] + m2[i]) / (12 * h) for i in range(3)])
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def test_k2_differential_identities_and_face_conditions():
    rng = random.Random(SEED + 2)
    lo, hi = bounds(BLOCK["size"], BLOCK["centre"])
    L = float(BLOCK["size"].max())
    mlo, mhi, m = mpv(lo), mpv(hi), mpv(BLOCK["br"] / pm.MU0)
    h = mp.mpf(1e-8) * mp.mpf(L)
    centre = mpv(BLOCK["centre"])
    worst_div = worst_curl = 0.0
    for p in np.vstack([points(rng, 60, lo, hi, 0.6 * L, inside=True), points(rng, 140, lo, hi, 3 * L, inside=False)]):
        x = mpv(p)
        inside = bool(np.all((p > lo) & (p < hi)))
        r = norm([x[i] - centre[i] for i in range(3)])
        b, hh = block_b(x, mlo, mhi, m, inside)
        JB = jacobian(lambda y: block_b(y, mlo, mhi, m, inside)[0], x, h)
        JH = jacobian(lambda y: block_h(y, mlo, mhi, m), x, h)
        worst_div = max(worst_div, float(abs(JB[0][0] + JB[1][1] + JB[2][2]) / (norm(b) / r)))
        curl = [JH[2][1] - JH[1][2], JH[0][2] - JH[2][0], JH[1][0] - JH[0][1]]
        worst_curl = max(worst_curl, float(norm(curl) / (norm(hh) / r)))
    worst_face = 0.0
    eps = mp.mpf(1e-30) * mp.mpf(L)
    count = 0
    while count < 100:
        k = rng.randrange(3)
        side = rng.choice([0, 1])
        x = [mp.mpf(rng.uniform(float(lo[i]), float(hi[i]))) for i in range(3)]
        x[k] = mlo[k] if side == 0 else mhi[k]
        if min(min(x[i] - mlo[i], mhi[i] - x[i]) for i in range(3) if i != k) < 0.05 * L:
            continue
        n = [0, 0, 0]
        n[k] = -1 if side == 0 else 1
        xin = [x[i] - eps * n[i] for i in range(3)]
        xout = [x[i] + eps * n[i] for i in range(3)]
        bi, hi_ = block_b(xin, mlo, mhi, m, True)
        bo, ho = block_b(xout, mlo, mhi, m, False)
        jump_bn = abs(sum((bi[i] - bo[i]) * n[i] for i in range(3)))
        dh = [hi_[i] - ho[i] for i in range(3)]
        cross = [dh[1] * n[2] - dh[2] * n[1], dh[2] * n[0] - dh[0] * n[2], dh[0] * n[1] - dh[1] * n[0]]
        worst_face = max(worst_face, float(jump_bn / norm(bo)), float(norm(cross) / norm(ho)))
        count += 1
    print("K2 div B", worst_div, "curl H", worst_curl, "faces", worst_face)
    assert max(worst_div, worst_curl, worst_face) <= 1e-12, (worst_div, worst_curl, worst_face)


# ---- K3 (double quadrature) ------------------------------------------------------------------------------------------

def gl_panels(lo, hi, panels, order):
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(lo, hi, panels + 1)
    nodes = ((edges[:-1, None] + edges[1:, None]) / 2 + (edges[1:, None] - edges[:-1, None]) / 2 * x).ravel()
    weights = ((edges[1:, None] - edges[:-1, None]) / 2 * w).ravel()
    return nodes, weights


def face_quadrature(lo, hi, k, panels, order):
    p, q = (k + 1) % 3, (k + 2) % 3
    up, wp = gl_panels(lo[p], hi[p], panels, order)
    uq, wq = gl_panels(lo[q], hi[q], panels, order)
    P, Q = np.meshgrid(up, uq, indexing="ij")
    W = np.outer(wp, wq).ravel()
    pts = np.zeros((P.size, 3))
    pts[:, p], pts[:, q] = P.ravel(), Q.ravel()
    return pts, W


def coulomb_field(x, lo, hi, m, panels, order):
    h = np.zeros(3)
    for k, z, sigma in pm._faces(lo, hi, m):
        pts, w = face_quadrature(lo, hi, k, panels, order)
        pts[:, k] = z
        d = x - pts
        r3 = np.linalg.norm(d, axis=1) ** 3
        h += sigma / (4 * math.pi) * (w[:, None] * d / r3[:, None]).sum(axis=0)
    return h


def mp_coulomb_field(p, lo, hi, m, dps):
    """H from the face charges by mpmath 2D quadrature of the bare Coulomb kernel (no closed form).

    The three components of a face are quadratures over the same nodes, so (x - y, |x - y|^3) at a node is worked out
    once, in the arithmetic under mpmath's numbers (``mpmath.libmp``, rounded as ``mpf`` rounds: the same digits as
    d[comp] / sqrt(d.d)**3 written with ``mpf``, in half the time)."""
    with mp.workdps(dps):
        h = [mp.mpf(0)] * 3
        x = [mp.mpf(float(v)) for v in p]
        for k, z, sigma in pm._faces(lo, hi, m):
            pp, qq = (k + 1) % 3, (k + 2) % 3
            normal, seen = (x[k] - mp.mpf(float(z)))._mpf_, {}

            def distance(u, v, k=k, pp=pp, qq=qq, normal=normal, seen=seen):
                node = u._mpf_, v._mpf_
                if node not in seen:
                    rounding = mp.mp._prec_rounding
                    d = [normal] * 3
                    d[pp] = libmp.mpf_sub(x[pp]._mpf_, node[0], *rounding)
                    d[qq] = libmp.mpf_sub(x[qq]._mpf_, node[1], *rounding)
                    a, b, c = (libmp.mpf_pow_int(e, 2, *rounding) for e in d)
                    r = libmp.mpf_sqrt(libmp.mpf_add(libmp.mpf_add(a, b, *rounding), c, *rounding), *rounding)
                    seen[node] = d, libmp.mpf_pow_int(r, 3, *rounding)
                return seen[node]

            for comp in range(3):
                def f(u, v, comp=comp, distance=distance):
                    d, cube = distance(u, v)
                    return mp.make_mpf(libmp.mpf_div(d[comp], cube, *mp.mp._prec_rounding))
                h[comp] += mp.mpf(float(sigma)) / (4 * mp.pi) * mp.quad(f, [float(lo[pp]), float(hi[pp])],
                                                                        [float(lo[qq]), float(hi[qq])])
        return np.array([float(v) for v in h]), h


@pytest.mark.slow
def test_k3_field_against_the_coulomb_integral():
    """R2 rule: mpmath quadrature at 20 and 30 digits; a point whose two differ by more than 1e-13 is undecidable."""
    rng = random.Random(SEED + 3)
    lo, hi = bounds(BLOCK["size"], BLOCK["centre"])
    L = float(BLOCK["size"].max())
    m = BLOCK["br"] / pm.MU0
    x = points(rng, 50, lo, hi, 3 * L, inside=False)
    res = pm.cuboid(x, box_size=BLOCK["size"], position=BLOCK["centre"], remanent_flux_density=BLOCK["br"])
    counts = {"pass": 0, "undecidable": 0, "fail": 0}
    worst = quad_worst = 0.0
    for k, p in enumerate(x):
        low, _ = mp_coulomb_field(p, lo, hi, m, 20)
        high, _ = mp_coulomb_field(p, lo, hi, m, 30)
        q = float(np.linalg.norm(high - low) / np.linalg.norm(high))
        quad_worst = max(quad_worst, q)
        d = float(np.linalg.norm(res.magnetic_field[k] - high) / np.linalg.norm(high))
        if q > 1e-13:
            counts["undecidable"] += 1
        elif d <= 1e-12:
            counts["pass"] += 1
            worst = max(worst, d)
        else:
            counts["fail"] += 1
    print("K3", counts, "worst pass", worst, "quadrature dps 20 vs 30", quad_worst)
    assert counts["fail"] == 0 and counts["undecidable"] == 0, counts


# ---- K4 ---------------------------------------------------------------------------------------------------------------

def far_errors(size, br, direction):
    lo, hi = bounds(size, np.zeros(3))
    L = float(size.max())
    m = mpv(br / pm.MU0)
    moment = [m[i] * mp.mpf(float(np.prod(size))) for i in range(3)]
    u = direction / np.linalg.norm(direction)
    errs = []
    for d in (10, 20, 40):
        x = [mp.mpf(d) * mp.mpf(L) * mp.mpf(float(u[i])) for i in range(3)]
        b, _ = block_b(x, mpv(lo), mpv(hi), m, False)
        errs.append(rel(dipole_b(x, [0, 0, 0], moment), b))
    return errs


def test_k4_far_field_of_a_block_against_the_dipole():
    errs = far_errors(BLOCK["size"], BLOCK["br"], np.array([1.0, 0.7, 0.4]))
    orders = [math.log2(errs[0] / errs[1]), math.log2(errs[1] / errs[2])]
    cube = far_errors(np.full(3, L0), BLOCK["br"], np.array([1.0, 0.7, 0.4]))
    cube_orders = [math.log2(cube[0] / cube[1]), math.log2(cube[1] / cube[2])]
    print("K4 block", errs, orders, "cube (report)", cube, cube_orders)
    assert orders[-1] >= 1.9, (errs, orders)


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


def test_k5_forces():
    worst = dict(newton=0.0, mirror=0.0, energy=0.0, quadrature=0.0, quad_err=0.0)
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
        lo, hi = centre - size / 2, centre + size / 2
        m = br / pm.MU0
        L = float(size.max())
        h = mp.mpf(1e-8) * mp.mpf(L)
        grad = []
        for e in range(3):
            def u(t):
                shift = [mp.mpf(0)] * 3
                shift[e] = t
                return energy(mpv(lo[0]), mpv(hi[0]), mpv(m[0]), [mp.mpf(float(lo[1][i])) + shift[i] for i in range(3)],
                              [mp.mpf(float(hi[1][i])) + shift[i] for i in range(3)], mpv(m[1]))
            grad.append(-(-u(2 * h) + 8 * u(h) - 8 * u(-h) + u(-2 * h)) / (12 * h))
        worst["energy"] = max(worst["energy"], rel(mpv(f[1]), grad))
        coarse = quadrature_force(lo, hi, m, 24, 10)
        fine = quadrature_force(lo, hi, m, 48, 10)
        worst["quad_err"] = max(worst["quad_err"], float(np.linalg.norm(fine - coarse) / np.linalg.norm(fine)))
        worst["quadrature"] = max(worst["quadrature"], float(np.linalg.norm(f[1] - fine) / np.linalg.norm(fine)))
    print("K5", worst)
    assert worst["newton"] <= 1e-13 and worst["mirror"] <= 1e-13, worst
    assert worst["energy"] <= 1e-10 and worst["quadrature"] <= 1e-10, worst


def quadrature_force(lo, hi, m, panels, order):
    """F2 = mu0 sum over block 2's charged faces of sigma2 int H1 dS (module's double H1, composite Gauss-Legendre)."""
    total = np.zeros(3)
    for k, z, sigma in pm._faces(lo[1], hi[1], m[1]):
        pts, w = face_quadrature(lo[1], hi[1], k, panels, order)
        pts[:, k] = z
        h1 = pm._block_h_fast(pts, lo[0], hi[0], m[0])
        total += pm.MU0 * sigma * (w[:, None] * h1).sum(axis=0)
    return total


def test_k5e_far_force_against_dipoles():
    size = np.array([BLOCK["size"], BLOCK["size"][::-1] * 0.8])
    br = np.array([BLOCK["br"], [-0.3, 0.8, 0.5]])
    L = float(size.max())
    u = np.array([0.6, -0.5, 0.7]) / np.linalg.norm([0.6, -0.5, 0.7])
    errs = []
    for d in (10, 20, 40):
        c2 = d * L * u
        lo = np.array([-size[0] / 2, c2 - size[1] / 2])
        hi = np.array([size[0] / 2, c2 + size[1] / 2])
        m = br / pm.MU0
        h = mp.mpf(1e-8) * mp.mpf(L)
        grad = []
        for e in range(3):
            def uu(t):
                shift = [mp.mpf(0)] * 3
                shift[e] = t
                return energy(mpv(lo[0]), mpv(hi[0]), mpv(m[0]), [mp.mpf(float(lo[1][i])) + shift[i] for i in range(3)],
                              [mp.mpf(float(hi[1][i])) + shift[i] for i in range(3)], mpv(m[1]))
            grad.append(-(-uu(2 * h) + 8 * uu(h) - 8 * uu(-h) + uu(-2 * h)) / (12 * h))
        moments = [[mp.mpf(float(m[j][i])) * mp.mpf(float(np.prod(size[j]))) for i in range(3)] for j in range(2)]
        dip = dipole_force([0, 0, 0], moments[0], mpv(c2), moments[1])
        errs.append(rel(dip, grad))
    orders = [math.log2(errs[0] / errs[1]), math.log2(errs[1] / errs[2])]
    print("K5e", errs, orders)
    assert orders[-1] >= 1.9, (errs, orders)


# ---- K6 ---------------------------------------------------------------------------------------------------------------

def quadrature_torque(lo, hi, m, o, panels, order):
    """Torque on block 2 about o: sum over its charged faces of int (r - o) x sigma2 mu0 H1 dS (as quadrature_force)."""
    total = np.zeros(3)
    for k, z, sigma in pm._faces(lo[1], hi[1], m[1]):
        pts, w = face_quadrature(lo[1], hi[1], k, panels, order)
        pts[:, k] = z
        h1 = pm._block_h_fast(pts, lo[0], hi[0], m[0])
        total += np.cross(pts - o, pm.MU0 * sigma * w[:, None] * h1).sum(axis=0)
    return total


def test_k6_torques():
    worst = dict(quadrature=0.0, quad_err=0.0, shift=0.0, swap=0.0, force=0.0)
    counts = {"pass": 0, "undecidable": 0, "fail": 0}
    for size, centre, br in arrangements():
        lo, hi = centre - size / 2, centre + size / 2
        m = br / pm.MU0
        c = (lo + hi) / 2
        result = pm.two_cuboids(box_size=size, position=centre, remanent_flux_density=br)
        tau_c1, f_exact = pm._block_torque(lo[0], hi[0], m[0], lo[1], hi[1], m[1], c[0])
        tau_c2 = result.torque[1]
        f = result.force[1]
        worst["force"] = max(worst["force"], float(np.linalg.norm(f_exact - f) / np.linalg.norm(f)))
        for o, tau in ((c[0], tau_c1), (c[1], tau_c2)):
            coarse = quadrature_torque(lo, hi, m, o, 24, 10)
            fine = quadrature_torque(lo, hi, m, o, 48, 10)
            q_err = float(np.linalg.norm(fine - coarse) / np.linalg.norm(fine))
            err = float(np.linalg.norm(tau - fine) / np.linalg.norm(fine))
            worst["quad_err"] = max(worst["quad_err"], q_err)
            worst["quadrature"] = max(worst["quadrature"], err)
            counts["undecidable" if q_err > 1e-11 else "pass" if err <= 1e-10 else "fail"] += 1
        d = float(np.linalg.norm(c[1] - c[0]))
        scale = float(np.linalg.norm(tau_c2)) + d * float(np.linalg.norm(f))
        worst["shift"] = max(worst["shift"], float(np.linalg.norm(tau_c1 + np.cross(c[0] - c[1], f) - tau_c2)) / scale)
        swapped = pm.two_cuboids(box_size=size[::-1], position=centre[::-1], remanent_flux_density=br[::-1])
        scale1 = float(np.linalg.norm(result.torque[0])) + d * float(np.linalg.norm(f))
        worst["swap"] = max(worst["swap"], float(np.linalg.norm(swapped.torque[1] - result.torque[0])) / scale1)
    print("K6", worst, counts)
    assert counts["fail"] == 0 and counts["undecidable"] == 0, (counts, worst)
    assert worst["quadrature"] <= 1e-10, worst
    assert worst["shift"] <= 1e-13 and worst["swap"] <= 1e-13, worst


# ---- refusals ---------------------------------------------------------------------------------------------------------

def test_cuboid_refusals():
    base = dict(box_size=(0.01, 0.006, 0.003), position=(0, 0, 0), remanent_flux_density=(0, 0, 1.2))
    with pytest.raises(ValueError, match="box_size must be > 0"):
        pm.cuboid([[1, 0, 0]], **{**base, "box_size": (0.01, 0.0, 0.003)})
    with pytest.raises(ValueError, match="finite"):
        pm.cuboid([[1, 0, 0]], **{**base, "remanent_flux_density": (0, np.nan, 1)})
    with pytest.raises(TypeError, match="SI numbers only"):
        pm.cuboid([[1, 0, 0]], **{**base, "box_size": "1 cm"})
    with pytest.raises(ValueError, match="mu_rec != 1"):
        pm.cuboid([[1, 0, 0]], **base, recoil_relative_permeability=1.05)
    for p in ([0.005, 0.0, 0.0], [0.005, 0.003, 0.0], [0.005, 0.003, 0.0015]):           # face, edge, corner
        with pytest.raises(ValueError, match="surface"):
            pm.cuboid([p], **base)
    pair = dict(box_size=[[0.01, 0.006, 0.003]] * 2, remanent_flux_density=[[0, 0, 1.2]] * 2)
    with pytest.raises(ValueError, match="touch or overlap"):
        pm.two_cuboids(**pair, position=[[0, 0, 0], [0.005, 0, 0]])
    with pytest.raises(ValueError, match="touch or overlap"):
        pm.two_cuboids(**pair, position=[[0, 0, 0], [0.01, 0, 0]])                     # faces touching
    with pytest.raises(ValueError, match="mu_rec != 1"):
        pm.two_cuboids(**pair, position=[[0, 0, 0], [0.05, 0, 0]], recoil_relative_permeability=2.0)


def test_dps_sensitivity_report():
    """Report only: the module's results at 32 digits against the same at 50 digits."""
    rng = random.Random(SEED)
    lo, hi = bounds(BLOCK["size"], BLOCK["centre"])
    L = float(BLOCK["size"].max())
    x = np.vstack([points(rng, 40, lo, hi, 0.6 * L, inside=True), points(rng, 160, lo, hi, 10 * L, inside=False)])
    args = dict(box_size=BLOCK["size"], position=BLOCK["centre"], remanent_flux_density=BLOCK["br"])
    old = pm._DPS
    try:
        pm._DPS = 32
        b32 = pm.cuboid(x, **args).magnetic_flux_density
        f32 = [force(*arr)[1] for arr in arrangements()]
        pm._DPS = 50
        b50 = pm.cuboid(x, **args).magnetic_flux_density
        f50 = [force(*arr)[1] for arr in arrangements()]
    finally:
        pm._DPS = old
    field = float(np.max(np.linalg.norm(b32 - b50, axis=1) / np.linalg.norm(b50, axis=1)))
    forces = max(float(np.linalg.norm(a - b) / np.linalg.norm(b)) for a, b in zip(f32, f50))
    print("dps 32 vs 50: K1 field", field, "K5 forces", forces)
    assert np.isfinite(field) and np.isfinite(forces)

