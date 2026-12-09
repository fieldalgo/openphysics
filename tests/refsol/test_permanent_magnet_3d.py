# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.permanent_magnet_3d against its own physics (self-consistency), gates fixed before the results.

Every formula is rewritten here in mpmath (50 digits) from the module text, and the module's double values must
agree with the rewrite to 1e-13 relative (fixed with the gates). On the rewrite:
J1  div B = 0 everywhere off the interface, curl H = 0 outside the magnet, curl A = B and div A = 0, by
    fourth-order central differences (h = 1e-10 m): <= 1e-12 of the local |B|/r (|H|/r, |A|/r);
J2  at r = a: B.n and H x n continuous (and B.n = 0 on the flux wall r = R): <= 1e-12 of |B| (|H|);
J3  force = gradient of the co-energy in position, torque = its derivative in the rotation angle of the
    magnetization, mpmath differences: <= 1e-10 relative, 20 random arrangements per case;
J4  force and torque from the Maxwell stress (B B - B^2 I/2)/mu0 on a sphere around the magnet (Gauss-Legendre
    in theta x trapezoid in phi, mpmath): <= 1e-10 relative;
J5  W (and W' = -W) against the volume integral of the rewrite's fields (tail beyond R_big analytic): <= 1e-12;
J6  limits: mu_rec = 1 is the rigid sphere, a far flux wall is the free sphere, B_r and B0 superpose: <= 1e-12.
"""

import math
import random

import mpmath as mp
import numpy as np
import pytest

from refsol import permanent_magnet_3d as pm

_IMPORT_DPS = mp.mp.dps     # restored at the end of this module; the constants below are built at 50 digits
mp.mp.dps = 50
MU0 = mp.mpf(pm.MU0)                  # the same double mu0, carried exactly
PI = mp.pi


# ---- the mpmath rewrite -------------------------------------------------------------------------------------------

def V(*x):
    return mp.matrix([mp.mpf(v) for v in x]) if len(x) == 3 else mp.matrix([mp.mpf(v) for v in x[0]])


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return mp.matrix([u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]])


def norm(u):
    return mp.sqrt(dot(u, u))


def dipole_b(x, c, m):
    r = x - c
    d = norm(r)
    u = r / d
    return MU0 * (3 * dot(m, u) * u - m) / (4 * PI * d ** 3)


def state(a, br, mu, b0):
    h0 = b0 / MU0
    h_in = (3 * h0 - br / MU0) / (mu + 2)
    return h_in, MU0 * mu * h_in + br, 4 * PI * a ** 3 * (h0 - h_in)


def sphere_fields(x, a, c, br, mu, b0, side=None):
    """(B, H) of the sphere; side 'in'/'out' forces the branch (for the interface)."""
    h_in, b_in, m = state(a, br, mu, b0)
    inside = norm(x - c) < a if side is None else side == "in"
    if inside:
        return b_in, h_in
    b = b0 + dipole_b(x, c, m)
    return b, b / MU0


def sphere_a(x, a, c, br, mu, b0):
    _, b_in, m = state(a, br, mu, b0)
    r = x - c
    if norm(r) < a:
        return cross(b_in, r) / 2
    return cross(b0, r) / 2 + MU0 * cross(m, r) / (4 * PI * norm(r) ** 3)


def wall_fields(x, a, wall, c, br, mu, side=None):
    e = br / norm(br)
    d = norm(br) / (MU0 * (2 / a ** 3 - 2 / wall ** 3 + mu * (2 / wall ** 3 + 1 / a ** 3)))
    cc, hi = 2 * d / wall ** 3, -d * (2 / wall ** 3 + 1 / a ** 3)
    r = x - c
    inside = norm(r) < a if side is None else side == "in"
    if inside:
        return MU0 * mu * hi * e + br, hi * e
    rr = norm(r)
    u = r / rr
    h = -cc * e + d * (3 * dot(u, e) * u - e) / rr ** 3
    return MU0 * h, h


def to_np(v):
    return np.array([float(v[i]) for i in range(3)])


def rel(a, b, scale):
    return float(norm(a - b) / scale)


# ---- cases ---------------------------------------------------------------------------------------------------------

rng = random.Random(20261207)


def rvec(scale=1.0):
    return V(*(scale * rng.uniform(-1, 1) for _ in range(3)))


def unit(v):
    return v / norm(v)


S1 = [dict(a=mp.mpf("0.01"), c=V("0.001", "-0.002", "0.003"), br=V("0.3", "-0.4", "1.1"), mu=mp.mpf("1.05"),
           b0=V(0, 0, 0)),
      dict(a=mp.mpf("0.02"), c=V(0, 0, 0), br=V("0", "0.9", "0.5"), mu=mp.mpf("1"), b0=V("0.05", "0", "-0.02")),
      dict(a=mp.mpf("0.005"), c=V("0.01", "0", "0"), br=V("1.2", "0", "0"), mu=mp.mpf("3.5"),
           b0=V("0.1", "0.2", "0.05"))]
S5 = [dict(a=mp.mpf("0.01"), wall=mp.mpf("0.03"), c=V("0.001", "0", "-0.001"), br=V("0.2", "0.5", "1.0"),
           mu=mp.mpf("1.1"))]


def np_args(case):
    return dict(radius=float(case["a"]), position=to_np(case["c"]), remanent_flux_density=to_np(case["br"]),
                recoil_relative_permeability=float(case["mu"]))


def random_point(case, rmax, avoid=()):
    while True:
        x = case["c"] + rvec(rmax)
        r = norm(x - case["c"])
        if r <= rmax and all(abs(r - s) > mp.mpf("0.02") * case["a"] for s in avoid):
            return x


# ---- double against the rewrite (1e-13) ---------------------------------------------------------------------------

def test_double_values_agree_with_the_mpmath_rewrite():
    worst = 0.0
    for case in S1:
        pts = [random_point(case, 4 * case["a"], (case["a"],)) for _ in range(50)]
        res = pm.sphere(np.array([to_np(p) for p in pts]), **np_args(case), magnetic_flux_density=to_np(case["b0"]))
        a_np = pm._vector_potential(np.array([to_np(p) for p in pts]), **np_args(case),
                                    magnetic_flux_density=to_np(case["b0"]))
        for k, p in enumerate(pts):
            b, h = sphere_fields(p, case["a"], case["c"], case["br"], case["mu"], case["b0"])
            av = sphere_a(p, case["a"], case["c"], case["br"], case["mu"], case["b0"])
            worst = max(worst, rel(V(res.magnetic_flux_density[k]), b, norm(b)),
                        rel(V(res.magnetic_field[k]), h, norm(h)), rel(V(a_np[k]), av, norm(av)))
    for case in S5:
        pts = [random_point(case, case["wall"] * mp.mpf("0.999"), (case["a"],)) for _ in range(50)]
        res = pm.sphere_in_flux_wall(np.array([to_np(p) for p in pts]), radius=(float(case["a"]), float(case["wall"])),
                                     position=to_np(case["c"]), remanent_flux_density=to_np(case["br"]),
                                     recoil_relative_permeability=float(case["mu"]))
        for k, p in enumerate(pts):
            b, h = wall_fields(p, case["a"], case["wall"], case["c"], case["br"], case["mu"])
            worst = max(worst, rel(V(res.magnetic_flux_density[k]), b, norm(b)), rel(V(res.magnetic_field[k]), h, norm(h)))
    assert worst <= 1e-13, worst


# ---- J1: differential identities -----------------------------------------------------------------------------------

STEP = mp.mpf("1e-10")


def jacobian(f, x):
    """J[i][j] = d f_i / d x_j by fourth-order central differences."""
    cols = []
    for j in range(3):
        e = mp.matrix([STEP if k == j else 0 for k in range(3)])
        d = (-f(x + 2 * e) + 8 * f(x + e) - 8 * f(x - e) + f(x - 2 * e)) / (12 * STEP)
        cols.append(d)
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def div(J):
    return J[0][0] + J[1][1] + J[2][2]


def curl(J):
    return mp.matrix([J[2][1] - J[1][2], J[0][2] - J[2][0], J[1][0] - J[0][1]])


def test_j1_differential_identities():
    worst = {"div B": 0.0, "curl H": 0.0, "curl A - B": 0.0, "div A": 0.0}
    for case in S1:
        a, c = case["a"], case["c"]
        args = (a, c, case["br"], case["mu"], case["b0"])
        for _ in range(200 // len(S1) + 1):
            x = random_point(case, 4 * a, (a,))
            r = norm(x - c)
            b, h = sphere_fields(x, *args)
            JB = jacobian(lambda y: sphere_fields(y, *args)[0], x)
            JA = jacobian(lambda y: sphere_a(y, *args), x)
            av = sphere_a(x, *args)
            worst["div B"] = max(worst["div B"], float(abs(div(JB)) / (norm(b) / r)))
            if r > a:
                JH = jacobian(lambda y: sphere_fields(y, *args)[1], x)
                worst["curl H"] = max(worst["curl H"], float(norm(curl(JH)) / (norm(h) / r)))
            worst["curl A - B"] = max(worst["curl A - B"], float(norm(curl(JA) - b) / norm(b)))
            worst["div A"] = max(worst["div A"], float(abs(div(JA)) / (norm(av) / r)))
    for case in S5:
        args = (case["a"], case["wall"], case["c"], case["br"], case["mu"])
        for _ in range(60):
            x = random_point(case, case["wall"] * mp.mpf("0.98"), (case["a"],))
            r = norm(x - case["c"])
            b, h = wall_fields(x, *args)
            JB = jacobian(lambda y: wall_fields(y, *args)[0], x)
            worst["div B"] = max(worst["div B"], float(abs(div(JB)) / (norm(b) / r)))
            if r > case["a"]:
                JH = jacobian(lambda y: wall_fields(y, *args)[1], x)
                worst["curl H"] = max(worst["curl H"], float(norm(curl(JH)) / (norm(h) / r)))
    assert max(worst.values()) <= 1e-12, worst


# ---- J2: interface and wall conditions -----------------------------------------------------------------------------

def test_j2_interface_conditions():
    worst = 0.0
    for case in S1:
        args = (case["a"], case["c"], case["br"], case["mu"], case["b0"])
        for _ in range(100 // len(S1) + 1):
            n = unit(rvec())
            x = case["c"] + case["a"] * n
            bi, hi = sphere_fields(x, *args, side="in")
            bo, ho = sphere_fields(x, *args, side="out")
            worst = max(worst, float(abs(dot(bi - bo, n)) / norm(bo)), float(norm(cross(hi - ho, n)) / norm(ho)))
    for case in S5:
        args = (case["a"], case["wall"], case["c"], case["br"], case["mu"])
        for _ in range(100):
            n = unit(rvec())
            bi, hi = wall_fields(case["c"] + case["a"] * n, *args, side="in")
            bo, ho = wall_fields(case["c"] + case["a"] * n, *args, side="out")
            bw, _ = wall_fields(case["c"] + case["wall"] * n, *args, side="out")
            worst = max(worst, float(abs(dot(bi - bo, n)) / norm(bo)), float(norm(cross(hi - ho, n)) / norm(ho)),
                        float(abs(dot(bw, n)) / norm(bo)))
    assert worst <= 1e-12, worst


# ---- J3: forces and torques from the co-energy ---------------------------------------------------------------------

def rotation(k, theta):
    """Rotation matrix about the unit axis k (Rodrigues)."""
    K = mp.matrix([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return mp.eye(3) + mp.sin(theta) * K + (1 - mp.cos(theta)) * K * K


def m_rigid(a, br):
    return 4 * PI * a ** 3 * br / (3 * MU0)


def two_random():
    a = [mp.mpf(rng.uniform(0.005, 0.02)) for _ in range(2)]
    c1 = rvec(0.05)
    while True:
        c2 = c1 + rvec(0.1)
        if norm(c2 - c1) > (a[0] + a[1]) * mp.mpf("1.2"):
            break
    return a, [c1, c2], [rvec(1.2), rvec(1.2)]


def coenergy_two(a, c, br, theta=0, k=None):
    m1, m2 = m_rigid(a[0], br[0]), m_rigid(a[1], br[1])
    if k is not None:
        m2 = rotation(k, theta) * m2
    return dot(m2, dipole_b(c[1], c[0], m1))


def iron_random():
    a = mp.mpf(rng.uniform(0.005, 0.02))
    c = V(rng.uniform(-0.05, 0.05), rng.uniform(-0.05, 0.05), float(a) * rng.uniform(1.1, 4.0))
    return a, c, rvec(1.2)


def coenergy_iron(a, c, br, theta=0, k=None):
    m = m_rigid(a, br)
    if k is not None:
        m = rotation(k, theta) * m
    mi = V(-m[0], -m[1], m[2])
    return dot(m, dipole_b(c, V(c[0], c[1], -c[2]), mi)) / 2


def test_j3_force_and_torque_from_the_coenergy():
    worst = 0.0
    axes = [V(1, 0, 0), V(0, 1, 0), V(0, 0, 1)]
    for _ in range(20):
        a, c, br = two_random()
        res = pm.two_spheres(radius=(float(a[0]), float(a[1])), position=np.array([to_np(c[0]), to_np(c[1])]),
                             remanent_flux_density=np.array([to_np(br[0]), to_np(br[1])]))
        grad = V(*(mp.diff(lambda t: coenergy_two(a, [c[0], c[1] + t * e], br), 0) for e in axes))
        torque = V(*(mp.diff(lambda t: coenergy_two(a, c, br, t, k), 0) for k in axes))
        worst = max(worst, rel(V(res.force[1]), grad, norm(grad)), rel(V(res.force[0]), -grad, norm(grad)),
                    rel(V(res.moment[1]), torque, norm(torque)))
        # torque on sphere 1 from rotating m1 (the co-energy is symmetric in the pair)
        torque1 = V(*(mp.diff(lambda t: coenergy_two(a[::-1], c[::-1], br[::-1], t, k), 0) for k in axes))
        worst = max(worst, rel(V(res.moment[0]), torque1, norm(torque1)))
    for _ in range(20):
        a, c, br = iron_random()
        res = pm.sphere_above_iron(np.zeros((0, 3)), radius=float(a), position=to_np(c),
                                   remanent_flux_density=to_np(br))
        grad = V(*(mp.diff(lambda t: coenergy_iron(a, c + t * e, br), 0) for e in axes))
        torque = V(*(mp.diff(lambda t: coenergy_iron(a, c, br, t, k), 0) for k in axes))
        worst = max(worst, rel(V(res.force), grad, norm(grad)), rel(V(res.moment), torque, norm(torque)))
    for _ in range(20):
        a, br, b0, mu = mp.mpf(rng.uniform(0.005, 0.02)), rvec(1.2), rvec(0.2), mp.mpf(rng.uniform(0.8, 4.0))
        res = pm.sphere_in_uniform_field(radius=float(a), remanent_flux_density=to_np(br),
                                         magnetic_flux_density=to_np(b0), recoil_relative_permeability=float(mu))
        mr = 4 * PI * a ** 3 * br / (MU0 * (2 + mu))
        torque = V(*(mp.diff(lambda t: dot(rotation(k, t) * mr, b0), 0) for k in axes))
        worst = max(worst, rel(V(res.moment), torque, norm(torque)))
        assert np.all(res.force == 0.0)
    assert worst <= 1e-10, worst


# ---- J4: Maxwell stress ------------------------------------------------------------------------------------------

def stress_integral(field, centre, rho, n_theta=48, n_phi=96):
    """(force, torque about centre) from the Maxwell stress of field(x) -> B on the sphere |x - centre| = rho."""
    xs, ws = mp.gauss_legendre_nodes(n_theta) if hasattr(mp, "gauss_legendre_nodes") else _gl(n_theta)
    force, torque = mp.matrix(3, 1), mp.matrix(3, 1)
    for t, w in zip(xs, ws):
        theta = (t + 1) * PI / 2
        wt = w * PI / 2 * mp.sin(theta) * rho ** 2
        for j in range(n_phi):
            phi = 2 * PI * j / n_phi
            n = V(mp.sin(theta) * mp.cos(phi), mp.sin(theta) * mp.sin(phi), mp.cos(theta))
            b = field(centre + rho * n)
            traction = (dot(b, n) * b - dot(b, b) / 2 * n) / MU0
            weight = wt * 2 * PI / n_phi
            force += weight * traction
            torque += weight * cross(rho * n, traction)
    return force, torque


def _gl(n):
    xs, ws = [], []
    for k in range(1, n + 1):
        x = mp.cos(PI * (k - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x ** 2 - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-45):
                break
        xs.append(x)
        ws.append(2 / ((1 - x ** 2) * dp ** 2))
    return xs, ws


def test_j4_maxwell_stress():
    worst = 0.0
    old = mp.mp.dps
    mp.mp.dps = 30
    try:
        a = [mp.mpf("0.01"), mp.mpf("0.015")]
        c = [V("0", "0", "0"), V("0.04", "0.01", "-0.02")]
        br = [V("0.2", "-0.5", "1.0"), V("-0.7", "0.3", "0.6")]
        res = pm.two_spheres(radius=(0.01, 0.015), position=np.array([to_np(c[0]), to_np(c[1])]),
                             remanent_flux_density=np.array([to_np(br[0]), to_np(br[1])]))
        m = [m_rigid(a[i], br[i]) for i in range(2)]
        total = lambda x: dipole_b(x, c[0], m[0]) + dipole_b(x, c[1], m[1])
        f, t = stress_integral(total, c[1], mp.mpf("0.025"))
        worst = max(worst, rel(V(res.force[1]), f, norm(f)), rel(V(res.moment[1]), t, norm(t)))
        a3, c3, br3 = mp.mpf("0.01"), V("0.003", "-0.002", "0.02"), V("0.4", "0.1", "1.1")
        res = pm.sphere_above_iron(np.zeros((0, 3)), radius=0.01, position=to_np(c3), remanent_flux_density=to_np(br3))
        m3 = m_rigid(a3, br3)
        mi = V(-m3[0], -m3[1], m3[2])
        total = lambda x: dipole_b(x, c3, m3) + dipole_b(x, V(c3[0], c3[1], -c3[2]), mi)
        f, t = stress_integral(total, c3, mp.mpf("0.015"))
        worst = max(worst, rel(V(res.force), f, norm(f)), rel(V(res.moment), t, norm(t)))
        a4, br4, b04, mu4 = mp.mpf("0.01"), V("0.3", "0.8", "-0.4"), V("0.05", "-0.02", "0.1"), mp.mpf("2.5")
        res = pm.sphere_in_uniform_field(radius=0.01, remanent_flux_density=to_np(br4), magnetic_flux_density=to_np(b04),
                                         recoil_relative_permeability=2.5)
        _, _, m4 = state(a4, br4, mu4, b04)
        total = lambda x: b04 + dipole_b(x, V(0, 0, 0), m4)
        f, t = stress_integral(total, V(0, 0, 0), mp.mpf("0.02"))
        worst = max(worst, float(norm(f) / (norm(m4) * norm(b04) / a4)), rel(V(res.moment), t, norm(t)))
    finally:
        mp.mp.dps = old
    assert worst <= 1e-10, worst


# ---- J5: energies --------------------------------------------------------------------------------------------------

def energy_quadrature(fields_of_r_theta, inner, outer, n=40):
    """2 pi int int w(r, theta) r^2 sin(theta) dr dtheta on [inner, outer] x [0, pi] by Gauss-Legendre."""
    xs, ws = _gl(n)
    total = mp.mpf(0)
    for tr, wr in zip(xs, ws):
        r = inner + (outer - inner) * (tr + 1) / 2
        for tt, wt in zip(xs, ws):
            theta = PI * (tt + 1) / 2
            total += wr * wt * fields_of_r_theta(r, theta) * r ** 2 * mp.sin(theta)
    return 2 * PI * total * (outer - inner) / 2 * PI / 2


def test_j5_energies():
    worst = 0.0
    for mu in (mp.mpf("1"), mp.mpf("1.05"), mp.mpf("3.5")):
        a, br = mp.mpf("0.01"), V("0", "0", "1.2")
        h_in, b_in, m = state(a, br, mu, V(0, 0, 0))
        inside = (MU0 * mu * dot(h_in, h_in) / 2) * 4 * PI * a ** 3 / 3        # 1/2 nu |B - B_r|^2, uniform
        dens = lambda r, th: dot(dipole_b(V(r * mp.sin(th), 0, r * mp.cos(th)), V(0, 0, 0), m),
                                 dipole_b(V(r * mp.sin(th), 0, r * mp.cos(th)), V(0, 0, 0), m)) / (2 * MU0)
        r_big = 4 * a
        outside = sum(energy_quadrature(dens, a * 2 ** k, a * 2 ** (k + 1)) for k in range(2))
        tail = MU0 * dot(m, m) / (12 * PI * r_big ** 3)
        w = inside + outside + tail
        w_np = pm.sphere_energy(radius=0.01, remanent_flux_density=[0, 0, 1.2], recoil_relative_permeability=float(mu))
        coenergy = (MU0 * mu * dot(h_in, h_in) / 2 + dot(br, h_in)) * 4 * PI * a ** 3 / 3 + outside + tail
        worst = max(worst, float(abs(w_np - w) / w), float(abs(coenergy + w) / w),
                    float(abs(pm._coenergy_sphere(radius=0.01, remanent_flux_density=[0, 0, 1.2],
                                                  recoil_relative_permeability=float(mu)) + w) / w))
    a, wall, mu, br = mp.mpf("0.01"), mp.mpf("0.03"), mp.mpf("1.1"), V("0", "0", "1.0")
    _, hi = wall_fields(V(0, 0, 0), a, wall, V(0, 0, 0), br, mu, side="in")
    inside = MU0 * mu * dot(hi, hi) / 2 * 4 * PI * a ** 3 / 3
    dens = lambda r, th: (lambda h: MU0 * dot(h, h) / 2)(wall_fields(V(r * mp.sin(th), 0, r * mp.cos(th)), a, wall,
                                                                      V(0, 0, 0), br, mu, side="out")[1])
    outside = energy_quadrature(dens, a, wall)
    res = pm.sphere_in_flux_wall(np.zeros((0, 3)), radius=(0.01, 0.03), position=[0, 0, 0],
                                 remanent_flux_density=[0, 0, 1.0], recoil_relative_permeability=1.1)
    worst = max(worst, float(abs(res.magnetic_energy - (inside + outside)) / (inside + outside)))
    assert worst <= 1e-12, worst


# ---- J6: limits ----------------------------------------------------------------------------------------------------

def test_j6_limits():
    nrng = np.random.default_rng(7)
    args = dict(radius=0.01, position=[0.001, 0.0, -0.002])
    pts = np.vstack([nrng.uniform(-0.05, 0.05, (300, 3)),                         # mostly outside
                     args["position"] + nrng.uniform(-0.005, 0.005, (100, 3))])  # inside (|x - c| < 0.0087)
    br, b0 = np.array([0.2, -0.3, 1.1]), np.array([0.05, 0.02, -0.04])
    rigid = pm.sphere(pts, **args, remanent_flux_density=br)
    inside = np.linalg.norm(pts - args["position"], axis=1) < 0.01
    worst = float(np.max(np.abs(rigid.magnetic_field[inside] + br / (3 * pm.MU0))) / np.linalg.norm(br / pm.MU0))
    far = pm.sphere_in_flux_wall(pts, radius=(0.01, 1e4), position=args["position"], remanent_flux_density=br,
                                 recoil_relative_permeability=1.7)
    free = pm.sphere(pts, **args, remanent_flux_density=br, recoil_relative_permeability=1.7)
    scale = np.max(np.linalg.norm(free.magnetic_flux_density, axis=1))
    worst = max(worst, float(np.max(np.abs(far.magnetic_flux_density - free.magnetic_flux_density)) / scale),
                abs(far.magnetic_energy - pm.sphere_energy(radius=0.01, remanent_flux_density=br,
                                                           recoil_relative_permeability=1.7))
                / far.magnetic_energy)
    both = pm.sphere(pts, **args, remanent_flux_density=br, magnetic_flux_density=b0, recoil_relative_permeability=2.0)
    one = pm.sphere(pts, **args, remanent_flux_density=br, recoil_relative_permeability=2.0)
    two = pm.sphere(pts, **args, remanent_flux_density=[0, 0, 0], magnetic_flux_density=b0,
                    recoil_relative_permeability=2.0)
    scale = np.max(np.linalg.norm(both.magnetic_flux_density, axis=1))
    worst = max(worst, float(np.max(np.abs(both.magnetic_flux_density - one.magnetic_flux_density
                                           - two.magnetic_flux_density)) / scale),
                float(np.max(np.abs(both.magnetic_moment - one.magnetic_moment - two.magnetic_moment))
                      / np.linalg.norm(both.magnetic_moment)))
    assert worst <= 1e-12, worst


def test_closed_form_spot_values():
    """The registered formulas at one point each, written out (S3's coaxial force, S1's moment)."""
    a, h, b = 0.01, 0.03, 1.2
    m = 4 * math.pi * a ** 3 * b / (3 * pm.MU0)
    res = pm.sphere_above_iron(np.zeros((0, 3)), radius=a, position=[0, 0, h], remanent_flux_density=[0, 0, b])
    assert abs(res.force[2] - (-3 * pm.MU0 * m ** 2 / (2 * math.pi * (2 * h) ** 4))) <= 1e-12 * abs(res.force[2])
    s = pm.sphere(np.zeros((0, 3)), radius=a, position=[0, 0, 0], remanent_flux_density=[0, 0, b],
                  recoil_relative_permeability=1.4)
    assert abs(s.magnetic_moment[2] - 4 * math.pi * a ** 3 * b / (pm.MU0 * 3.4)) <= 1e-14 * s.magnetic_moment[2]


# ---- refusals -------------------------------------------------------------------------------------------------------

def test_refusals():
    p = np.zeros((1, 3)) + 0.5
    base = dict(radius=0.01, position=[0, 0, 0], remanent_flux_density=[0, 0, 1.0])
    for bad, words in ((dict(radius=0.0), "radius"), (dict(radius=-1.0), "radius"), (dict(radius=np.nan), "radius"),
                       (dict(recoil_relative_permeability=0.0), "recoil"), (dict(position=[0, 0]), "position"),
                       (dict(remanent_flux_density=[0, 0, np.inf]), "remanent"),
                       (dict(remanent_flux_density=[0, 0, 1j]), "real")):
        with pytest.raises(ValueError, match=words):
            pm.sphere(p, **{**base, **bad})
    with pytest.raises(TypeError, match="SI numbers only"):
        pm.sphere(p, **{**base, "radius": "1 cm"})
    with pytest.raises(ValueError, match="points"):
        pm.sphere([[0, 0]], **base)
    pair = dict(radius=(0.01, 0.01), remanent_flux_density=[[0, 0, 1], [0, 0, 1]])
    with pytest.raises(ValueError, match="touch or overlap"):
        pm.two_spheres(**pair, position=[[0, 0, 0], [0.02, 0, 0]])
    with pytest.raises(ValueError, match="mu_rec != 1"):
        pm.two_spheres(**pair, position=[[0, 0, 0], [0.05, 0, 0]], recoil_relative_permeability=1.1)
    with pytest.raises(ValueError, match="above the plane"):
        pm.sphere_above_iron(p, **{**base, "position": [0, 0, 0.01]})
    with pytest.raises(ValueError, match="mu_rec != 1"):
        pm.sphere_above_iron(p, **{**base, "position": [0, 0, 0.05]}, recoil_relative_permeability=2.0)
    with pytest.raises(ValueError, match="z >= 0"):
        pm.sphere_above_iron([[0, 0, -0.1]], **{**base, "position": [0, 0, 0.05]})
    with pytest.raises(ValueError, match="magnet < wall"):
        pm.sphere_in_flux_wall(p, **{**base, "radius": (0.02, 0.01)})
    with pytest.raises(ValueError, match="inside the wall"):
        pm.sphere_in_flux_wall(p, **{**base, "radius": (0.01, 0.1)})


@pytest.fixture(autouse=True)
def _fifty_digits():
    """Every mpmath reference here works at 50 digits, whatever global precision earlier tests left."""
    with mp.workdps(50):
        yield


mp.mp.dps = _IMPORT_DPS
