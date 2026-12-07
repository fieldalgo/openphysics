# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.eddy_current_axisymmetric against field integrals, limits, the transcribed Dodd-Deeds formulas and
elliptic-integral inductances (pre-registered 2026-12-07, HQ work file openphysics-galerkin-eddy-current-
axisymmetric, blocks of 22:xx and 23:05 UTC).

exp(-i omega t); one turn (multiply by N^2 for N turns).
"""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import mu_0
from scipy.special import ellipe, ellipkm1, j0, j1, struve

from refsol import eddy_current_axisymmetric as ea
from refsol.eddy_current_axisymmetric import _gamma, _plate_integrals


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12), which would swamp small SI values such as
    inductances in H: with no ``abs`` the comparison is purely relative (rel 1e-6 if none is given)."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)

MM = 1e-3

# ---- A: coil on a cylinder (H's X-E1 geometry) -------------------------------------------------------------------

CYL = dict(position=(1 * MM, 2 * MM, 2.2 * MM), length=0.5 * MM, electrical_conductivity=5.8e7)


def _f(ratio, length, mu_r=1.0, sigma=5.8e7):
    """Frequency at which length/delta = ratio."""
    delta = length / ratio
    return 2 / (delta ** 2 * mu_0 * mu_r * sigma) / (2 * np.pi)


@pytest.mark.parametrize("ratio, mu_r", [(1 / 3, 1.0), (1.0, 1.0), (3.0, 1.0), (10.0, 1.0), (1.0, 100.0),
                                         (10.0, 100.0)])
def test_a_impedance_from_field_integrals_and_equations(ratio, mu_r):
    kw = dict(CYL, frequency=_f(ratio, 1 * MM, mu_r), relative_permeability=mu_r)
    a, b, c = CYL["position"]
    h = CYL["length"]
    z = ea.coil_on_cylinder_impedance(**kw)
    omega = 2 * np.pi * kw["frequency"]
    cur = 1.3 - 0.4j
    f = lambda r: ea.coil_on_cylinder_fields(np.array([[r, 0.0]]), current=cur, **kw)
    sigma = CYL["electrical_conductivity"]
    mu = mu_0 * mu_r

    def quad(fn, lo, hi):
        return integrate.quad(fn, lo, hi, epsabs=0, epsrel=1e-12, limit=400)[0]

    # R = h int |J|^2/sigma dA / |I|^2 over the cylinder; L = h int mu |H|^2 dA / |I|^2 over r < c
    r_int = h * quad(lambda r: abs(f(r).current_density[0]) ** 2 / sigma * 2 * np.pi * r, 0, a) / abs(cur) ** 2
    l_int = h * (quad(lambda r: mu * abs(f(r).magnetic_field[0, 1]) ** 2 * 2 * np.pi * r, 0, a)
                 + sum(quad(lambda r: mu_0 * abs(f(r).magnetic_field[0, 1]) ** 2 * 2 * np.pi * r, lo, hi)
                       for lo, hi in ((a, b), (b, c)))) / abs(cur) ** 2
    assert r_int == _approx(z.resistance, rel=1e-9)
    assert l_int == _approx(z.inductance, rel=1e-9)
    assert z.impedance == _approx(z.resistance - 1j * omega * z.inductance, rel=1e-15)
    # governing equations by fourth-order differences: H'' + H'/r + k^2 H = 0 in the cylinder,
    # J_phi = -dH_z/dr, B_z = (1/r) d(r A_phi)/dr, E_phi = i omega A_phi = J/sigma in the cylinder
    k2 = 1j * omega * mu * sigma
    d = lambda fn, x, hh: (fn(x - 2 * hh) - 8 * fn(x - hh) + 8 * fn(x + hh) - fn(x + 2 * hh)) / (12 * hh)
    d2 = lambda fn, x, hh: (-fn(x - 2 * hh) + 16 * fn(x - hh) - 30 * fn(x) + 16 * fn(x + hh) - fn(x + 2 * hh)) / (12 * hh ** 2)
    hz = lambda r: f(r).magnetic_field[0, 1]
    for r0 in (0.3 * MM, 0.8 * MM):
        hh = 1e-3 * MM
        scale = abs(k2 * hz(r0)) + abs(d2(hz, r0, hh))
        assert abs(d2(hz, r0, hh) + d(hz, r0, hh) / r0 + k2 * hz(r0)) <= 1e-6 * scale
        assert -d(hz, r0, hh) == _approx(f(r0).current_density[0], rel=1e-7)
        assert 1j * omega * f(r0).magnetic_vector_potential[0] == _approx(f(r0).current_density[0] / sigma,
                                                                                rel=1e-10)
    for r0 in (0.5 * MM, 1.5 * MM, 2.1 * MM, 2.6 * MM):
        hh = 1e-4 * MM
        ra = lambda r: r * f(r).magnetic_vector_potential[0]
        assert d(ra, r0, hh) / r0 == _approx(f(r0).magnetic_flux_density[0, 1], rel=1e-7, abs=1e-12)
    # interfaces: H_z continuous at a, b, c; zero outside; Ampere across the winding
    for rad in (a, b, c):
        lo, hi = f(rad * (1 - 1e-12)), f(rad * (1 + 1e-12))
        assert lo.magnetic_field[0, 1] == _approx(hi.magnetic_field[0, 1], rel=1e-9, abs=1e-9 * abs(cur / h))
        assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-9)
    assert f(1.5 * MM).magnetic_field[0, 1] == _approx(cur / h, rel=1e-14)
    assert f(2.5 * MM).magnetic_field[0, 1] == 0


@pytest.mark.parametrize("mu_r", [1.0, 100.0])
def test_a_dc_limit(mu_r):
    a, b, c = CYL["position"]
    h = CYL["length"]
    lo = ea.coil_on_cylinder_impedance(**CYL, frequency=_f(1e-3, a, mu_r), relative_permeability=mu_r)
    w = c * ((c ** 3 - b ** 3) / 3 - b ** 2 * (c - b)) / 2 - ((c ** 4 - b ** 4) / 4 - b ** 3 * (c - b)) / 3
    l_dc = (np.pi * a ** 2 * mu_0 * mu_r + np.pi * mu_0 * (b ** 2 - a ** 2) + 2 * np.pi * mu_0 * w / (c - b) ** 2) / h
    assert lo.inductance == _approx(l_dc, rel=1e-5)
    # R -> 0 as omega^2: doubling f quadruples R
    lo2 = ea.coil_on_cylinder_impedance(**CYL, frequency=2 * _f(1e-3, a, mu_r), relative_permeability=mu_r)
    assert lo2.resistance / lo.resistance == _approx(4.0, rel=1e-3)
    # the winding's own inductance, independently: (2 pi mu0/h) int_b^c H(r)... equals the W term
    winding = integrate.quad(lambda r: (c - r) ** 2 / (c - b) ** 2 * 2 * np.pi * r, b, c, epsabs=0, epsrel=1e-13)[0]
    gap = np.pi * (b ** 2 - a ** 2)
    assert (np.pi * mu_0 * (b ** 2 - a ** 2) + 2 * np.pi * mu_0 * w / (c - b) ** 2) == _approx(
        mu_0 * (gap + winding), rel=1e-12)


@pytest.mark.parametrize("ratio, mu_r", [(100.0, 1.0), (1000.0, 1.0), (100.0, 100.0), (1000.0, 100.0)])
def test_a_skin_limit_first_order(ratio, mu_r):
    # pre-registered (before the results): Z_cyl = (omega pi a mu delta/h)(1 - i)[1 - (1 + i) delta/(4a)] + O((delta/a)^2)
    a, b, c = CYL["position"]
    h = CYL["length"]
    f = _f(ratio, a, mu_r)
    omega = 2 * np.pi * f
    z = ea.coil_on_cylinder_impedance(**CYL, frequency=f, relative_permeability=mu_r)
    w = c * ((c ** 3 - b ** 3) / 3 - b ** 2 * (c - b)) / 2 - ((c ** 4 - b ** 4) / 4 - b ** 3 * (c - b)) / 3
    z_rest = -1j * omega * (np.pi * mu_0 * (b ** 2 - a ** 2) + 2 * np.pi * mu_0 * w / (c - b) ** 2) / h
    z_cyl = z.impedance - z_rest
    delta = z.skin_depth
    eps = delta / a
    z0 = omega * np.pi * a * mu_0 * mu_r * delta / h * (1 - 1j)
    z1 = z0 * (1 - (1 + 1j) * eps / 4)
    assert abs(z_cyl - z1) / abs(z0) <= 5 * eps ** 2
    assert z0.real == _approx(2 * np.pi * a / (CYL["electrical_conductivity"] * delta * h), rel=1e-12)


def test_a_far_skin_is_finite():
    z = ea.coil_on_cylinder_impedance(**CYL, frequency=_f(1e4, 1 * MM))
    assert np.isfinite(z.impedance)
    g = ea.coil_on_cylinder_fields(np.array([[0.0, 0.0], [0.5 * MM, 0.0], [1 * MM, 0.0]]), **CYL,
                                   frequency=_f(1e4, 1 * MM), current=1.0)
    assert np.all(np.isfinite(g.magnetic_field))


# ---- B: coil above a plate (H's X-E2 geometry) --------------------------------------------------------------------

COIL = dict(position=(2 * MM, 4 * MM), length=(0.5 * MM, 2.5 * MM))
SIG = 3.5e7
C = 1 * MM


def _transcribed(alpha, omega, sigma1, sigma2, c, mu=mu_0):
    """LLNL-TR-830542 Eq. (1)'s layered factor (Dodd-Deeds), e^{j omega t}, one mu, as printed:
    [(a + a1)(a1 - a2) + (a - a1)(a2 + a1) e^{2 a1 c}] / [(a - a1)(a1 - a2) + (a + a1)(a2 + a1) e^{2 a1 c}],
    a_n = sqrt(a^2 + j omega mu sigma_n); c = inf gives Eq. (6)'s (a - a1)/(a + a1). Converted to the public
    convention by conjugation (j -> -i on a real-coefficient expression)."""
    a1 = np.sqrt(alpha ** 2 + 1j * omega * mu * sigma1)
    if np.isinf(c):
        g = (alpha - a1) / (alpha + a1)
    else:
        a2 = np.sqrt(alpha ** 2 + 1j * omega * mu * sigma2)
        e = np.exp(-2 * a1 * c)            # divide numerator and denominator by e^{2 a1 c}
        g = ((alpha + a1) * (a1 - a2) * e + (alpha - a1) * (a2 + a1)) / (
            (alpha - a1) * (a1 - a2) * e + (alpha + a1) * (a2 + a1))
    return np.conj(g)


def _transcribed_impedance(r1, r2, l1, l2, omega, sigma1, sigma2, c):
    """LLNL Eqs. (1)/(6) reflected part and (8), N = 1, integrated here with scipy quad (not the module's panels)."""
    def p(alpha):                           # Eq. (3)
        x1, x2 = alpha * r1, alpha * r2
        return np.pi * alpha / 2 * (-r1 * j1(x1) * struve(0, x1) + r2 * j1(x2) * struve(0, x2)
                                    + r1 * j0(x1) * struve(1, x1) - r2 * j0(x2) * struve(1, x2))
    pre = np.pi * mu_0 / ((l2 - l1) ** 2 * (r2 - r1) ** 2)

    def refl(alpha):
        geo = np.exp(-2 * alpha * l2) + np.exp(-2 * alpha * l1) - 2 * np.exp(-alpha * (l2 + l1))
        return p(alpha) ** 2 / alpha ** 6 * geo * _transcribed(alpha, omega, sigma1, sigma2, c)
    breaks = np.linspace(0, 80 / l1, 401)
    rough = np.abs(np.trapezoid(refl(np.linspace(1e-3 / l1, 80 / l1, 20001)), dx=80 / l1 / 20000))
    tol = 1e-15 * rough                      # absolute floor for the vanishing tail intervals
    re = sum(integrate.quad(lambda x: refl(x).real, lo, hi, epsabs=tol, epsrel=1e-13, limit=200)[0]
             for lo, hi in zip(breaks, breaks[1:]))
    im = sum(integrate.quad(lambda x: refl(x).imag, lo, hi, epsabs=tol, epsrel=1e-13, limit=200)[0]
             for lo, hi in zip(breaks, breaks[1:]))
    # kernel j omega -> public -i omega
    return -1j * omega * pre * (re + 1j * im)


@pytest.mark.parametrize("ratio", [3.0, 1.0, 0.3])
@pytest.mark.parametrize("thick", [True, False])
def test_b_against_the_transcribed_dodd_deeds(ratio, thick):
    f = _f(1 / ratio, C, sigma=SIG)        # delta/c = ratio
    omega = 2 * np.pi * f
    if thick:
        z = ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[SIG, 0.0], frequency=f)
        ref = _transcribed_impedance(2 * MM, 4 * MM, 0.5 * MM, 2.5 * MM, omega, SIG, 0.0, C)
    else:
        z = ea.coil_above_plate_impedance(**COIL, thickness=[], electrical_conductivity=[SIG], frequency=f)
        ref = _transcribed_impedance(2 * MM, 4 * MM, 0.5 * MM, 2.5 * MM, omega, SIG, 0.0, np.inf)
    assert z.impedance_change == _approx(ref, rel=1e-10)
    # the reflection factors point by point (two-layer closed form vs the module's recursion)
    alpha = np.geomspace(1, 1e6, 61)
    t, s = ([C], [SIG, 0.0]) if thick else ([], [SIG])
    np.testing.assert_allclose(_gamma(alpha, omega, np.array(t), np.array(s), np.ones(len(s))),
                               _transcribed(alpha, omega, SIG, 0.0, C if thick else np.inf), rtol=1e-12, atol=1e-15)


def test_b_air_inductance_against_eq8_and_elliptic():
    r1, r2, l1, l2 = 2 * MM, 4 * MM, 0.5 * MM, 2.5 * MM
    z = ea.coil_above_plate_impedance(**COIL, thickness=[], electrical_conductivity=[0.0], frequency=1e3)
    # second quadrature of Eq. (8): finer panels, different order
    other = _plate_integrals(r1, r2, l1, l2, 2 * np.pi * 1e3, np.zeros(0), np.array([0.0]), np.array([1.0]),
                             width_factor=0.5, order=20, upper_factor=8000.0)[1]
    assert other == _approx(z.air_inductance, rel=1e-10)
    # independent: n^2 int int M dS dS' with Maxwell's elliptic M, polar around each point (corner-split angles)
    assert _rectangle_self_inductance(r1, r2, l1, l2) == _approx(z.air_inductance, rel=1e-8)


def _mutual(r1, z1, r2, z2):
    den = (r1 + r2) ** 2 + (z1 - z2) ** 2
    one_minus = ((r1 - r2) ** 2 + (z1 - z2) ** 2) / den
    m = 1 - one_minus
    k = np.sqrt(m)
    return mu_0 * np.sqrt(r1 * r2) * ((2 / k - k) * ellipkm1(one_minus) - (2 / k) * ellipe(m))


def _graded(lo, hi, n):
    """Gauss-Legendre on panels graded geometrically toward both ends of [lo, hi]."""
    cuts = np.array([0, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999, 0.9999, 1.0])
    g, w = np.polynomial.legendre.leggauss(n)
    a, b = lo + (hi - lo) * cuts[:-1], lo + (hi - lo) * cuts[1:]
    return ((b - a)[:, None] * (g + 1)[None, :] / 2 + a[:, None]).ravel(), ((b - a)[:, None] * w[None, :] / 2).ravel()


def _rectangle_self_inductance(r1, r2, l1, l2, n=24):
    """n^2 int int M dS dS' over the rectangle, independently of the Hankel form.

    The two z integrals reduce to one: int int f(z - z') dz dz' = 2 int_0^D (D - u) f(u) du (D = l2 - l1, M even
    in u), done adaptively (QUADPACK) because of the logarithm at u = 0 when r = r'. G(r, r') is symmetric with a
    kink on the diagonal, so L = 2 n^2 int_{r1}^{r2} dr int_{r1}^{r} G(r, r') dr' with Gauss-Legendre in r and in
    r' = r - (r - r1) t^2 (graded toward the diagonal)."""
    d = l2 - l1
    g, w = np.polynomial.legendre.leggauss(n)
    x = (g + 1) / 2
    wx = w / 2

    def big_g(r, rp):
        f = lambda u: (d - u) * _mutual(r, 0.0, rp, u)
        x = abs(r - rp)
        pts = [p for p in (x, 10 * x, 100 * x) if 0 < p < d]
        scale = mu_0 * r * d * d
        return 2 * integrate.quad(f, 0, d, points=pts or None, epsabs=1e-16 * scale, epsrel=1e-13, limit=400)[0]

    total = 0.0
    for xi, wi in zip(x, wx):
        r = r1 + (r2 - r1) * xi
        inner = 0.0
        for tj, wj in zip(x, wx):
            rp = r - (r - r1) * tj ** 2
            inner += wj * 2 * tj * (r - r1) * big_g(r, rp)
        total += wi * (r2 - r1) * inner
    return 2 * total / ((r2 - r1) * d) ** 2


def _mirror_mutual(r1, r2, l1, l2):
    xr, wr = np.polynomial.legendre.leggauss(40)
    rr = (r2 - r1) * (xr + 1) / 2 + r1
    wr = wr * (r2 - r1) / 2
    zz = (l2 - l1) * (xr + 1) / 2 + l1
    wz = wr * (l2 - l1) / (r2 - r1)
    R1, Z1, R2, Z2 = np.meshgrid(rr, zz, rr, -zz, indexing="ij")
    W = np.einsum("i,j,k,l->ijkl", wr, wz, wr, wz)
    return np.sum(W * _mutual(R1, Z1, R2, Z2)) / ((r2 - r1) * (l2 - l1)) ** 2


def test_b_perfect_conductor_is_the_mirror_coil_and_skin_first_order():
    r1, r2, l1, l2 = 2 * MM, 4 * MM, 0.5 * MM, 2.5 * MM
    m_mirror = _mirror_mutual(r1, r2, l1, l2)
    omega = 2 * np.pi * 1e5
    dz_pec = _plate_integrals(r1, r2, l1, l2, omega, np.zeros(0), np.array([SIG]), np.array([1.0]),
                              gamma=lambda a: -np.ones_like(a))[0]
    assert dz_pec / (-1j * omega) == _approx(-m_mirror, rel=1e-8)
    # pre-registered first order: Gamma = -1 + (1 + i) alpha delta, bound 5 (delta/l1)^2 relative to |dZ_pec|
    for ratio in (0.02, 0.005):
        delta = ratio * l1
        f = 2 / (delta ** 2 * mu_0 * SIG) / (2 * np.pi)
        om = 2 * np.pi * f
        dz = ea.coil_above_plate_impedance(**COIL, thickness=[], electrical_conductivity=[SIG], frequency=f)
        pec = _plate_integrals(r1, r2, l1, l2, om, np.zeros(0), np.array([SIG]), np.array([1.0]),
                               gamma=lambda a: -np.ones_like(a))[0]
        first = _plate_integrals(r1, r2, l1, l2, om, np.zeros(0), np.array([SIG]), np.array([1.0]),
                                 gamma=lambda a: -1 + (1 + 1j) * a * delta)[0]
        assert abs(dz.impedance_change - first) / abs(pec) <= 5 * ratio ** 2


def test_b_limits_and_signs():
    r1, r2, l1, l2 = 2 * MM, 4 * MM, 0.5 * MM, 2.5 * MM
    # sigma = 0, mu_r = 1: no change
    z0 = ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[0.0, 0.0], frequency=1e3)
    assert abs(z0.impedance_change) <= 1e-14 * 2 * np.pi * 1e3 * z0.air_inductance
    # DC magnetic half-space: Gamma = (mu_r - 1)/(mu_r + 1), Delta L = Gamma M(mirror)
    alpha = np.geomspace(1, 1e6, 7)
    np.testing.assert_allclose(_gamma(alpha, 2 * np.pi, np.zeros(0), np.array([0.0]), np.array([100.0])),
                               99 / 101, rtol=1e-12)
    zm = ea.coil_above_plate_impedance(**COIL, thickness=[], electrical_conductivity=[0.0], frequency=1e3,
                                       relative_permeability=100.0)
    assert zm.inductance_change == _approx(99 / 101 * _mirror_mutual(r1, r2, l1, l2), rel=1e-8)
    # a plate many skin depths thick is a half-space
    f = _f(20 / C, 1.0, sigma=SIG)       # c/delta = 20
    thick = ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[SIG, 0.0], frequency=f)
    half = ea.coil_above_plate_impedance(**COIL, thickness=[], electrical_conductivity=[SIG], frequency=f)
    assert thick.impedance_change == _approx(half.impedance_change, rel=1e-12)
    # passive, and a nonmagnetic plate lowers the inductance
    for ratio in (5.0, 1.0, 0.1):
        z = ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[SIG, 0.0],
                                          frequency=_f(1 / ratio, C, sigma=SIG))
        assert z.resistance > 0 and z.inductance_change < 0
        assert z.impedance_change == _approx(z.resistance - 1j * 2 * np.pi * _f(1 / ratio, C, sigma=SIG)
                                                   * z.inductance_change, rel=1e-15)
    # magnetic plate (mu_r = 100) at moderate frequency: loss still positive
    zmag = ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[SIG, 0.0],
                                         relative_permeability=[100.0, 1.0], frequency=1e3)
    assert zmag.resistance > 0


def test_b_two_quadratures_of_the_change():
    r1, r2, l1, l2 = 2 * MM, 4 * MM, 0.5 * MM, 2.5 * MM
    for ratio in (3.0, 1.0, 0.3):
        f = _f(1 / ratio, C, sigma=SIG)
        om = 2 * np.pi * f
        t, s, m = np.array([C]), np.array([SIG, 0.0]), np.array([1.0, 1.0])
        a = _plate_integrals(r1, r2, l1, l2, om, t, s, m)[0]
        b = _plate_integrals(r1, r2, l1, l2, om, t, s, m, width_factor=0.5, order=20)[0]
        assert a == _approx(b, rel=1e-10)


# ---- refusals -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("call", [
    lambda: ea.coil_on_cylinder_impedance(**dict(CYL, length="0.5 mm"), frequency=1e3),
    lambda: ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=["35 MS/m", 0.0],
                                          frequency=1e3),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: ea.coil_on_cylinder_impedance(**dict(CYL, position=(2 * MM, 1 * MM, 3 * MM)), frequency=1e3),
    lambda: ea.coil_on_cylinder_impedance(**CYL, frequency=0.0),
    lambda: ea.coil_on_cylinder_impedance(**CYL, frequency=1e3, relative_permeability=1 + 1j),
    lambda: ea.coil_on_cylinder_impedance(**CYL, frequency=1e3, relative_permeability=0.0),
    lambda: ea.coil_on_cylinder_impedance(**dict(CYL, electrical_conductivity=-1.0), frequency=1e3),
    lambda: ea.coil_above_plate_impedance(position=(4 * MM, 2 * MM), length=(0.5 * MM, 2.5 * MM), thickness=[],
                                          electrical_conductivity=[SIG], frequency=1e3),
    lambda: ea.coil_above_plate_impedance(position=(2 * MM, 4 * MM), length=(0.0, 2.5 * MM), thickness=[],
                                          electrical_conductivity=[SIG], frequency=1e3),
    lambda: ea.coil_above_plate_impedance(**COIL, thickness=[-C], electrical_conductivity=[SIG, 0.0], frequency=1e3),
    lambda: ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[SIG], frequency=1e3),
    lambda: ea.coil_above_plate_impedance(**COIL, thickness=[C], electrical_conductivity=[SIG, -1.0], frequency=1e3),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
