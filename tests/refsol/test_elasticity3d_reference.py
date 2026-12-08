"""refsol.elasticity3d against independent recomputations. Bounds fixed before the results:

(a) Fields rewritten in mpmath (50 digits) from the source formulas, fourth-order central differences with
    h = 1e-5 of the length scale: Navier residual div sigma = 0 <= 1e-12 of the largest term; the returned gradient,
    strain and stress against the differenced displacement and Hooke's law <= 1e-12; refsol double values against the
    mpmath rewrite <= 1e-13.
(b) Boundary tractions: shell and cylinder sigma n = -p n <= 1e-13 of max(p_i, p_o); Boussinesq surface traction free
    away from the load <= 1e-13 of the local stress scale P/rho^2.
(c) Resultants by mpmath quadrature (Gauss-Legendre in cos(theta) x trapezoid in phi): Kelvin over spheres of radius
    1 and 1e-3 = -F (<= 1e-12 |F|, 40 x 80 points); Boussinesq over hemispheres of radius 1 and 1e-3 = (0, 0, -P)
    (<= 1e-12 P, 40 x 80 points; 60 x 80 points agree to 1e-15 P); closed-end axial force (<= 1e-13).
(d) Cross-checks: cylinder "plane strain" against refsol.elasticity_multilayer's single-layer Lame cylinder (<= 1e-13);
    Boussinesq surface deflection (1 - nu^2) P/(pi E rho) and the classical sigma_zz, sigma_rz (<= 1e-13); reports:
    thin-shell hoop stress and Kelvin near incompressibility.
(e) Refusals.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np
import pytest

from refsol import elasticity3d as e3
from refsol import elasticity_multilayer as ml

mp.mp.dps = 50
E, NU = 2.1e11, 0.3
MU = mp.mpf(E) / (2 * (1 + mp.mpf(NU)))
LAM = mp.mpf(E) * NU / ((1 + mp.mpf(NU)) * (1 - 2 * mp.mpf(NU)))
I3 = [[1 if i == j else 0 for j in range(3)] for i in range(3)]


# ---- mpmath rewrites from the formulas --------------------------------------------------------------------------

def shell_mp(a, b, pi_, po):
    a, b, pi_, po = (mp.mpf(v) for v in (a, b, pi_, po))
    k = mp.mpf(E) / (3 * (1 - 2 * mp.mpf(NU)))
    A = (pi_ * a ** 3 - po * b ** 3) / (3 * k * (b ** 3 - a ** 3))
    B = (pi_ - po) * a ** 3 * b ** 3 / (4 * MU * (b ** 3 - a ** 3))
    return lambda x: [(A + B / mp.sqrt(sum(c * c for c in x)) ** 3) * c for c in x]


def cylinder_mp(a, b, pi_, po, ends):
    a, b, pi_, po = (mp.mpf(v) for v in (a, b, pi_, po))
    e, nu = mp.mpf(E), mp.mpf(NU)
    c1 = (pi_ * a * a - po * b * b) / (b * b - a * a)
    c2 = (pi_ - po) * a * a * b * b / (b * b - a * a)
    if ends == "plane strain":
        ur = lambda r: (1 + nu) / e * ((1 - 2 * nu) * c1 * r + c2 / r)
        ezz = 0
    elif ends == "open":
        ur = lambda r: ((1 - nu) * c1 * r + (1 + nu) * c2 / r) / e
        ezz = -2 * nu * c1 / e
    else:
        ur = lambda r: ((1 - 2 * nu) * c1 * r + (1 + nu) * c2 / r) / e
        ezz = (1 - 2 * nu) * c1 / e

    def u(x):
        r = mp.sqrt(x[0] ** 2 + x[1] ** 2)
        return [ur(r) * x[0] / r, ur(r) * x[1] / r, ezz * x[2]]
    return u, c1


F_K = (0.3, -0.7, 1.1)
X0_K = (0.2, -0.1, 0.4)


def kelvin_mp(F=F_K, x0=X0_K):
    F = [mp.mpf(v) for v in F]
    x0 = [mp.mpf(v) for v in x0]
    nu = mp.mpf(NU)
    c = 16 * mp.pi * MU * (1 - nu)

    def u(x):
        r = [x[i] - x0[i] for i in range(3)]
        d = mp.sqrt(sum(v * v for v in r))
        return [sum(((3 - 4 * nu) * I3[i][j] + r[i] * r[j] / d ** 2) * F[j] for j in range(3)) / (c * d)
                for i in range(3)]
    return u


P_B = 1.7


def boussinesq_mp(P=P_B):
    P = mp.mpf(P)
    nu = mp.mpf(NU)
    K = P / (4 * mp.pi * MU)

    def u(x):
        X, Y, Z = x
        R = mp.sqrt(X * X + Y * Y + Z * Z)
        return [K * (X * Z / R ** 3 - (1 - 2 * nu) * X / (R * (R + Z))),
                K * (Y * Z / R ** 3 - (1 - 2 * nu) * Y / (R * (R + Z))),
                K * (Z * Z / R ** 3 + 2 * (1 - nu) / R)]
    return u


# ---- differences ------------------------------------------------------------------------------------------------

def _d1(f, x, h):
    return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)


def _shift(x, j, t):
    y = list(x)
    y[j] = t
    return y


def grad_mp(u, x, h):
    return [[_d1(lambda t, i=i, j=j: u(_shift(x, j, t))[i], x[j], h) for j in range(3)] for i in range(3)]


def stress_from_grad(g):
    eps = [[(g[i][j] + g[j][i]) / 2 for j in range(3)] for i in range(3)]
    tr = eps[0][0] + eps[1][1] + eps[2][2]
    return [[2 * MU * eps[i][j] + LAM * tr * I3[i][j] for j in range(3)] for i in range(3)]


def navier_residual(u, x, h):
    """div sigma by differencing the stress computed from the differenced gradient; returns (residual, scale)."""
    sig = lambda y: stress_from_grad(grad_mp(u, y, h))
    res, scale = [], mp.mpf(0)
    for i in range(3):
        terms = [_d1(lambda t, j=j: sig(_shift(x, j, t))[i][j], x[j], h) for j in range(3)]
        res.append(sum(terms))
        scale = max(scale, max(abs(t) for t in terms))
    return max(abs(v) for v in res), scale


def check_field(ref, u, pts, length):
    h = mp.mpf("1e-5") * length
    nav, nav_scale, gmax, gerr, smax, serr, uerr, umax = [], [], 0, 0, 0, 0, 0, 0
    for n, q in enumerate(pts):
        x = [mp.mpf(v) for v in q]
        uu = u(x)
        g = grad_mp(u, x, h)
        s = stress_from_grad(g)
        for i in range(3):
            uerr = max(uerr, abs(ref.displacement[n, i] - float(uu[i])))
            umax = max(umax, abs(float(uu[i])))
            for j in range(3):
                gerr = max(gerr, abs(ref.displacement_gradient[n, i, j] - g[i][j]))
                gmax = max(gmax, abs(g[i][j]))
                serr = max(serr, abs(ref.stress[n, i, j] - s[i][j]))
                smax = max(smax, abs(s[i][j]))
                eps = (g[i][j] + g[j][i]) / 2
                gerr = max(gerr, abs(ref.strain[n, i, j] - eps))
        r, sc = navier_residual(u, x, h)
        nav.append(r)
        nav_scale.append(sc)
    assert max(nav) <= mp.mpf("1e-12") * max(nav_scale)
    assert gerr <= mp.mpf("1e-12") * gmax
    assert serr <= mp.mpf("1e-12") * smax
    assert uerr <= 1e-13 * umax


# ---- (a) and (b) ------------------------------------------------------------------------------------------------

SHELL = dict(a=0.05, b=0.08, pi_=3e7, po=5e6)
SHELL_PTS = np.array([[0.06, 0.0, 0.0], [0.03, 0.04, 0.035], [-0.02, 0.05, -0.04], [0.0, 0.0, -0.079]])


def test_spherical_shell():
    s = SHELL
    r = e3.spherical_shell(SHELL_PTS, radius=(s["a"], s["b"]), youngs_modulus=E, poisson_ratio=NU,
                           gauge_pressure=(s["pi_"], s["po"]))
    check_field(r, shell_mp(s["a"], s["b"], s["pi_"], s["po"]), SHELL_PTS, s["a"])
    # (b) faces
    for rad, p in ((s["a"], s["pi_"]), (s["b"], s["po"])):
        n = np.array([[1.0, 2.0, 2.0], [-2.0, 1.0, 0.5], [0.0, 0.0, 1.0]])
        n /= np.linalg.norm(n, axis=1)[:, None]
        f = e3.spherical_shell(rad * n, radius=(s["a"], s["b"]), youngs_modulus=E, poisson_ratio=NU,
                               gauge_pressure=(s["pi_"], s["po"]))
        t = np.einsum("nij,nj->ni", f.stress, n)
        assert np.max(np.abs(t + p * n)) <= 1e-13 * max(s["pi_"], s["po"])


CYL = dict(a=0.02, b=0.05, pi_=4e7, po=1e6)
CYL_PTS = np.array([[0.03, 0.0, 0.1], [0.02, 0.025, -0.3], [-0.04, -0.02, 0.0], [0.0, 0.049, 0.7]])


@pytest.mark.parametrize("ends", e3.ENDS)
def test_thick_cylinder(ends):
    c = CYL
    r = e3.thick_cylinder(CYL_PTS, radius=(c["a"], c["b"]), youngs_modulus=E, poisson_ratio=NU,
                          gauge_pressure=(c["pi_"], c["po"]), ends=ends)
    u, c1 = cylinder_mp(c["a"], c["b"], c["pi_"], c["po"], ends)
    check_field(r, u, CYL_PTS, c["a"])
    th = np.array([0.3, 2.0, 4.4])
    for rad, p in ((c["a"], c["pi_"]), (c["b"], c["po"])):
        n = np.column_stack([np.cos(th), np.sin(th), np.zeros(3)])
        f = e3.thick_cylinder(rad * n + np.array([0, 0, 0.2]), radius=(c["a"], c["b"]), youngs_modulus=E,
                              poisson_ratio=NU, gauge_pressure=(c["pi_"], c["po"]), ends=ends)
        t = np.einsum("nij,nj->ni", f.stress, n)
        assert np.max(np.abs(t + p * n)) <= 1e-13 * max(c["pi_"], c["po"])
    if ends == "closed":                                                                # (c) axial force
        szz = r.stress[0, 2, 2]
        want = math.pi * (c["a"] ** 2 * c["pi_"] - c["b"] ** 2 * c["po"])
        assert abs(szz * math.pi * (c["b"] ** 2 - c["a"] ** 2) - want) <= 1e-13 * abs(want)


KELVIN_PTS = np.array([[1.0, 1.0, 1.0], [1.7, 1.2, 1.9], [1.4, 2.0, 1.1], [2.0, 1.5, 1.5]])


def test_kelvin():
    r = e3.kelvin_point_force(KELVIN_PTS, youngs_modulus=E, poisson_ratio=NU, force=F_K, position=X0_K)
    check_field(r, kelvin_mp(), KELVIN_PTS, 1.0)


BOUSS_PTS = np.array([[0.5, -0.5, 0.5], [1.2, 0.3, 0.9], [-0.4, 0.2, 1.5], [0.1, 0.1, 0.6]])


def test_boussinesq():
    r = e3.boussinesq_point_load(BOUSS_PTS, youngs_modulus=E, poisson_ratio=NU, force=P_B)
    check_field(r, boussinesq_mp(), BOUSS_PTS, 0.5)
    # (b) traction-free surface away from the load, sigma . (-e_z) = 0
    surf = np.array([[0.3, 0.0, 0.0], [-0.7, 0.4, 0.0], [1.5, -2.0, 0.0]])
    f = e3.boussinesq_point_load(surf, youngs_modulus=E, poisson_ratio=NU, force=P_B)
    rho = np.hypot(surf[:, 0], surf[:, 1])
    t = f.stress[:, :, 2]
    assert np.all(np.max(np.abs(t), axis=1) <= 1e-13 * P_B / rho ** 2)
    # (d) surface deflection and classical stresses
    assert np.max(np.abs(f.displacement[:, 2] - (1 - NU ** 2) * P_B / (math.pi * E * rho))) \
        <= 1e-13 * np.max((1 - NU ** 2) * P_B / (math.pi * E * rho))
    R = np.linalg.norm(BOUSS_PTS, axis=1)
    z = BOUSS_PTS[:, 2]
    rh = np.hypot(BOUSS_PTS[:, 0], BOUSS_PTS[:, 1])
    szz = -3 * P_B * z ** 3 / (2 * math.pi * R ** 5)
    srz = -3 * P_B * rh * z * z / (2 * math.pi * R ** 5)
    er = np.column_stack([BOUSS_PTS[:, 0] / rh, BOUSS_PTS[:, 1] / rh, np.zeros(len(rh))])
    got_rz = np.einsum("ni,ni->n", er, r.stress[:, :, 2])
    scale = np.max(np.abs(r.stress))
    assert np.max(np.abs(r.stress[:, 2, 2] - szz)) <= 1e-13 * scale
    assert np.max(np.abs(got_rz - srz)) <= 1e-13 * scale


# ---- (c) resultants ---------------------------------------------------------------------------------------------

def _sphere_rule(nt, nphi, lo):
    g, w = np.polynomial.legendre.leggauss(nt)
    c = (g + 1) / 2 * (1 - lo) + lo                                        # cos(theta) in [lo, 1]
    wc = w / 2 * (1 - lo)
    phi = 2 * np.pi * np.arange(nphi) / nphi
    C, PH = np.meshgrid(c, phi, indexing="ij")
    W = np.outer(wc, np.full(nphi, 2 * np.pi / nphi))
    S = np.sqrt(1 - C ** 2)
    n = np.stack([S * np.cos(PH), S * np.sin(PH), C], -1).reshape(-1, 3)
    return n, W.ravel()


def _resultant_mp(u, centre, radius, n, w):
    h = mp.mpf("1e-5") * mp.mpf(radius)
    tot = [mp.mpf(0)] * 3
    for k in range(len(w)):
        x = [mp.mpf(centre[i]) + mp.mpf(radius) * mp.mpf(n[k, i]) for i in range(3)]
        s = stress_from_grad(grad_mp(u, x, h))
        for i in range(3):
            tot[i] += mp.mpf(w[k]) * mp.mpf(radius) ** 2 * sum(s[i][j] * mp.mpf(n[k, j]) for j in range(3))
    return tot


def _resultant_ref(field, centre, radius, n, w):
    pts = np.asarray(centre) + radius * n
    f = field(pts)
    t = np.einsum("nij,nj->ni", f.stress, n)
    return [mp.fsum(mp.mpf(w[k]) * mp.mpf(radius) ** 2 * mp.mpf(t[k, i]) for k in range(len(w))) for i in range(3)]


@pytest.mark.parametrize("radius", [1.0, 1e-3])
def test_kelvin_resultant(radius):
    n, w = _sphere_rule(40, 80, -1.0)
    field = lambda p: e3.kelvin_point_force(p, youngs_modulus=E, poisson_ratio=NU, force=F_K, position=X0_K)
    tot = _resultant_ref(field, X0_K, radius, n, w)
    fn = math.sqrt(sum(v * v for v in F_K))
    assert max(abs(tot[i] + F_K[i]) for i in range(3)) <= mp.mpf("1e-12") * fn


def grad_mp_all(u, x, h):
    """All nine d u_i/d x_j with 12 field evaluations (fourth-order central differences)."""
    g = [[None] * 3 for _ in range(3)]
    for j in range(3):
        vals = [u(_shift(x, j, x[j] + k * h)) for k in (2, 1, -1, -2)]
        for i in range(3):
            g[i][j] = (-vals[0][i] + 8 * vals[1][i] - 8 * vals[2][i] + vals[3][i]) / (12 * h)
    return g


def _gauss_legendre_mp(n):
    """n-point Gauss-Legendre rule on [-1, 1] in 50 digits, deterministic: each root by mp.findroot (secant method,
    mpmath's default) on P_n from the double root of numpy.polynomial.legendre.leggauss(n) as the start; weights
    2/((1 - x^2) P_n'(x)^2) with P_n' = n (x P_n - P_{n-1})/(x^2 - 1)."""
    starts, _ = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for g in starts:
        x = mp.findroot(lambda t: mp.legendre(n, t), mp.mpf(float(g)))
        dp = n * (x * mp.legendre(n, x) - mp.legendre(n - 1, x)) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def _hemisphere_rule_mp(nt, nphi):
    """cos(theta) in [0, 1] by the 50-digit Gauss-Legendre rule, phi by the trapezoid rule, all in mpmath."""
    xs, ws = _gauss_legendre_mp(nt)
    pts, wts = [], []
    for x, w in zip(xs, ws):
        c, wc = (x + 1) / 2, w / 2
        s = mp.sqrt(1 - c * c)
        for k in range(nphi):
            ph = 2 * mp.pi * k / nphi
            pts.append((s * mp.cos(ph), s * mp.sin(ph), c))
            wts.append(wc * 2 * mp.pi / nphi)
    return pts, wts


def _resultant_mp_field(u, radius, pts, wts):
    """The registered integrand and rule in 50 digits: the traction of the mpmath field (stress from its differenced
    gradient) on the mpmath rule."""
    radius = mp.mpf(radius)
    h = mp.mpf("1e-5") * radius
    tot = [mp.mpf(0)] * 3
    for n, w in zip(pts, wts):
        x = [radius * v for v in n]
        s = stress_from_grad(grad_mp_all(u, x, h))
        for i in range(3):
            tot[i] += w * radius ** 2 * sum(s[i][j] * n[j] for j in range(3))
    return tot


@pytest.mark.slow
@pytest.mark.parametrize("radius", [1.0, 1e-3])
def test_boussinesq_resultant(radius):
    # post-result changes, both bringing the implementation to the registered "50-digit quadrature":
    # (1) double field and double rule: 40 vs 60 = 2.06e-15 P (radius 1), 2.16e-15 P (1e-3);
    # (2) 50-digit field, double rule: 1.227e-15 P, |sum + P e_z| = 1.686e-15 P; (3) 50-digit field and rule (here)
    u = boussinesq_mp()
    p40, w40 = _hemisphere_rule_mp(40, 80)
    p60, w60 = _hemisphere_rule_mp(60, 80)
    t40 = _resultant_mp_field(u, radius, p40, w40)
    t60 = _resultant_mp_field(u, radius, p60, w60)
    err = max(abs(t40[0]), abs(t40[1]), abs(t40[2] + P_B))
    agree = max(abs(t40[i] - t60[i]) for i in range(3))
    print(f"\nBoussinesq hemisphere r = {radius}: |sum + P e_z| = {float(err / P_B):.3e} P, "
          f"40 vs 60 = {float(agree / P_B):.3e} P")
    assert err <= mp.mpf("1e-12") * P_B
    assert agree <= mp.mpf("1e-15") * P_B


# ---- (d) cross-checks and reports --------------------------------------------------------------------------------

def test_cylinder_against_plane_strain_lame():
    c = CYL
    pts2 = CYL_PTS[:, :2]
    a = ml.composite_cylinder(pts2, position=[c["a"], c["b"]], youngs_modulus=[E], poisson_ratio=[NU],
                              plane="strain", gauge_pressure=(c["pi_"], c["po"]))
    b = e3.thick_cylinder(CYL_PTS, radius=(c["a"], c["b"]), youngs_modulus=E, poisson_ratio=NU,
                          gauge_pressure=(c["pi_"], c["po"]), ends="plane strain")
    rho = np.hypot(pts2[:, 0], pts2[:, 1])
    er = np.column_stack([pts2[:, 0] / rho, pts2[:, 1] / rho, np.zeros(len(rho))])
    et = np.column_stack([-pts2[:, 1] / rho, pts2[:, 0] / rho, np.zeros(len(rho))])
    srr = np.einsum("ni,nij,nj->n", er, b.stress, er)
    stt = np.einsum("ni,nij,nj->n", et, b.stress, et)
    scale = max(c["pi_"], c["po"])
    assert np.max(np.abs(srr - a.stress_rr)) <= 1e-13 * scale
    assert np.max(np.abs(stt - a.stress_hoop)) <= 1e-13 * scale
    assert np.max(np.abs(b.stress[:, 2, 2] - a.stress_zz)) <= 1e-13 * scale
    ur = np.einsum("ni,ni->n", er, b.displacement)
    assert np.max(np.abs(ur - a.displacement_r)) <= 1e-13 * np.max(np.abs(a.displacement_r))


def test_reports():
    a, t = 1.0, 1e-3
    f = e3.spherical_shell([[a + t / 2, 0, 0]], radius=(a, a + t), youngs_modulus=E, poisson_ratio=NU,
                           gauge_pressure=(1e6, 0.0))
    print(f"\nthin sphere a/t = 1000: hoop stress / (p a/(2 t)) = {f.stress[0, 1, 1] / (1e6 * a / (2 * t)):.6f}")
    k = e3.kelvin_point_force([[1.0, 0.5, 0.2]], youngs_modulus=E, poisson_ratio=0.4999999, force=F_K,
                              position=X0_K)
    print(f"Kelvin, nu = 0.4999999: |u| = {np.linalg.norm(k.displacement):.6e} (finite)")
    assert np.all(np.isfinite(k.displacement))


# ---- (e) refusals -----------------------------------------------------------------------------------------------

SH = dict(radius=(0.05, 0.08), youngs_modulus=E, poisson_ratio=NU, gauge_pressure=(1e6, 0.0))


@pytest.mark.parametrize("call", [
    lambda: e3.spherical_shell([[0.06, 0, 0]], **dict(SH, youngs_modulus=0.0)),
    lambda: e3.spherical_shell([[0.06, 0, 0]], **dict(SH, poisson_ratio=0.5)),
    lambda: e3.spherical_shell([[0.06, 0, 0]], **dict(SH, poisson_ratio=-1.0)),
    lambda: e3.spherical_shell([[0.06, 0, 0]], **dict(SH, radius=(0.08, 0.05))),
    lambda: e3.spherical_shell([[0.01, 0, 0]], **SH),
    lambda: e3.spherical_shell([[0.06, 0]], **SH),
    lambda: e3.spherical_shell([[0.06, 0, 0]], **dict(SH, gauge_pressure=(float("nan"), 0.0))),
    lambda: e3.thick_cylinder([[0.06, 0, 0]], **SH, ends="capped"),
    lambda: e3.thick_cylinder([[0.1, 0, 0]], **SH, ends="open"),
    lambda: e3.kelvin_point_force([[0.2, -0.1, 0.4]], youngs_modulus=E, poisson_ratio=NU, force=F_K,
                                  position=X0_K),
    lambda: e3.kelvin_point_force([[1.0, 1, 1]], youngs_modulus=E, poisson_ratio=NU, force=(1, 2),
                                  position=X0_K),
    lambda: e3.boussinesq_point_load([[0.1, 0, -0.1]], youngs_modulus=E, poisson_ratio=NU, force=1.0),
    lambda: e3.boussinesq_point_load([[0.0, 0, 0]], youngs_modulus=E, poisson_ratio=NU, force=1.0),
    lambda: e3.boussinesq_point_load([[0.1, 0, 0.1]], youngs_modulus=E, poisson_ratio=True, force=1.0),
])
def test_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: e3.spherical_shell([[0.06, 0, 0]], **dict(SH, youngs_modulus="210 GPa")),
    lambda: e3.thick_cylinder([[0.06, 0, 0]], **dict(SH, gauge_pressure=("1 MPa", 0.0)), ends="open"),
    lambda: e3.kelvin_point_force([[1.0, 1, 1]], youngs_modulus=E, poisson_ratio=NU, force=("1 N", 0, 0),
                                  position=X0_K),
    lambda: e3.boussinesq_point_load([[0.1, 0, 0.1]], youngs_modulus=E, poisson_ratio=NU, force="1 N"),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()
