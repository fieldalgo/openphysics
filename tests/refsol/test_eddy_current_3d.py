# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.eddy_current_3d against Landau-Lifshitz, quadrature of the loss, Maxwell's equations and limits.

exp(-i omega t): curl E = i omega B, curl H = J inside a conductor (quasi-static).
"""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import mu_0

from refsol import eddy_current_3d as e3
from refsol.eddy_current_3d import _loop_quadrature


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12), which would swamp small SI values such as
    inductances in H: with no ``abs`` the comparison is purely relative (rel 1e-6 if none is given)."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)

SIGMA = 5.8e7
A = 1e-2
B0 = 1e-3


def _freq(ratio, length, mu_r=1.0):
    """Frequency at which length/delta = ratio."""
    delta = length / ratio
    return 2 / (delta ** 2 * mu_0 * mu_r * SIGMA) / (2 * np.pi)


def _kw(ratio, mu_r=1.0, b0=B0):
    return dict(radius=A, electrical_conductivity=SIGMA, frequency=_freq(ratio, A, mu_r),
                magnetic_flux_density=b0, relative_permeability=mu_r)


def _d(f, x, h):
    return (f(x - 2 * h) - 8 * f(x - h) + 8 * f(x + h) - f(x + 2 * h)) / (12 * h)


def _curl(fn, p, h):
    """Curl of a (Q,3)-valued field function at one point by fourth-order central differences."""
    jac = np.zeros((3, 3), complex)
    for j in range(3):
        e = np.zeros(3)
        e[j] = 1.0
        jac[:, j] = _d(lambda s: fn(p + s * e), 0.0, h)
    return np.array([jac[2, 1] - jac[1, 2], jac[0, 2] - jac[2, 0], jac[1, 0] - jac[0, 1]])


# ---- sphere -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ratio", [0.5, 1.0, 3.0, 10.0, 40.0])
def test_sphere_matches_landau_lifshitz(ratio):
    x = (1 + 1j) * ratio
    ll = -2 * np.pi * A ** 3 * (B0 / mu_0) * (1 - 3 / x ** 2 + 3 / x / np.tan(x))
    assert e3.sphere_response(**_kw(ratio)).magnetic_dipole_moment == _approx(ll, rel=1e-12)


@pytest.mark.parametrize("ratio, mu_r", [(0.7, 1.0), (3.0, 1.0), (2.0, 50.0)])
def test_sphere_maxwell_and_interface(ratio, mu_r):
    kw = _kw(ratio, mu_r, b0=B0 * (1 - 0.3j))
    omega = 2 * np.pi * kw["frequency"]
    fld = lambda q: e3.sphere_fields(q[None, :], **kw)
    h = 1e-4 * A
    for q in (np.array([0.3, 0.2, 0.4]) * A, np.array([-0.5, 0.1, -0.6]) * A, np.array([0.9, 0.7, 0.8]) * A,
              np.array([0.0, 0.0, 0.5]) * A):
        f = fld(q)
        inside = np.linalg.norm(q) < A
        # B = curl A, curl E = i omega B, curl H = J (inside) or 0 (outside)
        np.testing.assert_allclose(_curl(lambda s: fld(s).magnetic_vector_potential[0], q, h),
                                   f.magnetic_flux_density[0], atol=1e-7 * np.abs(f.magnetic_flux_density).max())
        np.testing.assert_allclose(_curl(lambda s: fld(s).electric_field[0], q, h),
                                   1j * omega * f.magnetic_flux_density[0],
                                   atol=1e-7 * omega * np.abs(f.magnetic_flux_density).max())
        scale = (np.abs(fld(np.array([0.5 * A, 0.0, 0.0])).current_density).max() if inside
                 else np.abs(f.magnetic_field).max() / A)
        np.testing.assert_allclose(_curl(lambda s: fld(s).magnetic_field[0], q, h), f.current_density[0],
                                   atol=1e-6 * scale)
    # r = a: normal B and tangential H continuous
    n = np.array([0.36, 0.48, 0.8])
    lo, hi = fld(n * A * (1 - 1e-11)), fld(n * A * (1 + 1e-11))
    bn = lambda g: g.magnetic_flux_density[0] @ n
    ht = lambda g: g.magnetic_field[0] - (g.magnetic_field[0] @ n) * n
    assert bn(lo) == _approx(bn(hi), rel=1e-8)
    np.testing.assert_allclose(ht(lo), ht(hi), rtol=1e-8, atol=1e-10 * np.abs(ht(hi)).max())
    # far away: the uniform field plus the dipole
    far = fld(np.array([0.0, 0.0, 50 * A]))
    m = e3.sphere_response(**kw).magnetic_dipole_moment
    assert far.magnetic_flux_density[0, 2] == _approx(kw["magnetic_flux_density"]
                                                            + mu_0 * 2 * m / (4 * np.pi * (50 * A) ** 3), rel=1e-12)


@pytest.mark.parametrize("ratio, mu_r", [(0.3, 1.0), (1.0, 1.0), (5.0, 1.0), (2.0, 50.0), (20.0, 1.0)])
def test_sphere_loss_by_quadrature_and_surface_flux(ratio, mu_r):
    kw = _kw(ratio, mu_r)
    resp = e3.sphere_response(**kw)

    def jsq(rr, th):
        g = e3.sphere_fields(np.array([[rr * np.sin(th), 0.0, rr * np.cos(th)]]), **kw)
        return np.sum(np.abs(g.current_density[0]) ** 2) / (2 * SIGMA) * 2 * np.pi * rr ** 2 * np.sin(th)

    delta = A / ratio
    cuts = [0, max(A - 8 * delta, 0), A] if ratio > 3 else [0, A]
    loss = sum(integrate.dblquad(lambda th, rr: jsq(rr, th), lo, hi, 0, np.pi, epsabs=0, epsrel=1e-11)[0]
               for lo, hi in zip(cuts, cuts[1:]))
    assert loss == _approx(resp.absorbed_power, rel=1e-9)

    def inflow(th):         # -1/2 Re(E x H*) . e_r on r = a
        q = np.array([[A * np.sin(th), 0.0, A * np.cos(th)]])
        g = e3.sphere_fields(q * (1 - 1e-13), **kw)
        s = np.cross(g.electric_field[0], np.conj(g.magnetic_field[0])).real / 2
        return -(s @ (q[0] / A)) * 2 * np.pi * A ** 2 * np.sin(th)

    assert integrate.quad(inflow, 0, np.pi, epsabs=0, epsrel=1e-12)[0] == _approx(resp.absorbed_power,
                                                                                        rel=1e-9)


@pytest.mark.parametrize("mu_r", [1.0, 4.0, 100.0])
def test_sphere_low_frequency_limit(mu_r):
    kw = _kw(1e-3, mu_r)
    r = e3.sphere_response(**kw)
    omega = 2 * np.pi * kw["frequency"]
    h0 = B0 / mu_0
    assert r.magnetic_dipole_moment.real == _approx(4 * np.pi * A ** 3 * h0 * (mu_r - 1) / (mu_r + 2),
                                                          rel=1e-5, abs=1e-9 * A ** 3 * h0)
    p_lf = np.pi * SIGMA * omega ** 2 * A ** 5 * B0 ** 2 / 15 * (3 * mu_r / (mu_r + 2)) ** 2
    assert r.absorbed_power == _approx(p_lf, rel=1e-5)


@pytest.mark.parametrize("ratio, mu_r", [(50.0, 1.0), (200.0, 1.0), (200.0, 10.0)])
def test_sphere_skin_limit(ratio, mu_r):
    # an added check (after the results), not a replacement: first order in eps = mu_r delta / a with a
    # second-order bound. The pre-registered zeroth-order bound on m is test_sphere_skin_limit_preregistered_dipole
    # below, which fails: the exact first-order term of m is -(3/2) eps (1 + i), of size 2.12 eps > 2 delta/a.
    kw = _kw(ratio, mu_r)
    r = e3.sphere_response(**kw)
    delta = A / ratio
    eps = mu_r * delta / A
    rs = 1 / (SIGMA * delta)
    h0 = B0 / mu_0
    assert r.absorbed_power == _approx(3 * np.pi * A ** 2 * h0 ** 2 * rs * (1 - eps), rel=2 * eps ** 2)
    assert r.magnetic_dipole_moment == _approx(-2 * np.pi * A ** 3 * h0 * (1 - 1.5 * eps * (1 + 1j)),
                                                     rel=2 * eps ** 2)
    if mu_r == 1.0:     # the pre-registered zeroth-order bound for the power holds as written
        assert r.absorbed_power == _approx(3 * np.pi * A ** 2 * h0 ** 2 * rs, rel=2 * delta / A)


@pytest.mark.parametrize("ratio", [50.0, 200.0])
def test_sphere_skin_limit_preregistered_dipole(ratio):
    # Pre-registered criterion (d), dipole part, as written: m -> -2 pi a^3 H0 within 2 delta/a (mu_r = 1).
    # It is NOT met: measured |m/m_inf - 1| = 0.04200 at a/delta = 50 and 0.01058 at 200 (2.10 and 2.12 delta/a),
    # because the exact first-order term is -(3/2)(delta/a)(1 + i). Kept as written; the outcome is for the user.
    r = e3.sphere_response(**_kw(ratio))
    h0 = B0 / mu_0
    assert abs(r.magnetic_dipole_moment / (-2 * np.pi * A ** 3 * h0) - 1) <= 2 / ratio


def test_sphere_far_skin_is_finite_and_center_is_regular():
    r = e3.sphere_response(**_kw(1e4))
    assert np.isfinite(r.magnetic_dipole_moment) and np.isfinite(r.absorbed_power)
    g = e3.sphere_fields(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1e-9 * A], [0.3 * A, 0, 0]]), **_kw(1e4))
    assert np.all(np.isfinite(g.magnetic_flux_density))
    c = e3.sphere_fields(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1e-7 * A]]), **_kw(2.0))
    np.testing.assert_allclose(c.magnetic_flux_density[0], c.magnetic_flux_density[1], rtol=1e-8)


# ---- cylinder -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ratio, mu_r", [(0.5, 1.0), (3.0, 1.0), (2.0, 30.0)])
def test_cylinder_maxwell_and_loss(ratio, mu_r):
    kw = _kw(ratio, mu_r)
    omega = 2 * np.pi * kw["frequency"]
    fld = lambda q: e3.cylinder_fields(q[None, :], **kw)
    h = 1e-4 * A
    for q in (np.array([0.3, 0.4, 0.0]) * A, np.array([-0.6, 0.5, 2.0]) * A, np.array([1.5, -0.4, 0.0]) * A):
        f = fld(q)
        inside = np.hypot(q[0], q[1]) < A
        np.testing.assert_allclose(_curl(lambda s: fld(s).magnetic_vector_potential[0], q, h),
                                   f.magnetic_flux_density[0], atol=1e-7 * np.abs(f.magnetic_flux_density).max())
        np.testing.assert_allclose(_curl(lambda s: fld(s).electric_field[0], q, h),
                                   1j * omega * f.magnetic_flux_density[0],
                                   atol=1e-7 * omega * np.abs(f.magnetic_flux_density).max())
        scale = np.abs(fld(np.array([0.5 * A, 0, 0])).current_density).max() if inside else B0 / mu_0 / A
        np.testing.assert_allclose(_curl(lambda s: fld(s).magnetic_field[0], q, h), f.current_density[0],
                                   atol=1e-6 * scale)
    r = e3.cylinder_response(**kw)
    jsq = lambda rr: np.sum(np.abs(fld(np.array([rr, 0.0, 0.0])).current_density[0]) ** 2) / (2 * SIGMA) * 2 * np.pi * rr
    assert integrate.quad(jsq, 0, A, epsabs=0, epsrel=1e-12, limit=200)[0] == _approx(
        r.absorbed_power_per_length, rel=1e-9)
    # mean B inside over mu0 H0
    mean = integrate.quad(lambda rr: fld(np.array([rr, 0, 0])).magnetic_flux_density[0, 2].real * 2 * np.pi * rr,
                          0, A, epsabs=0, epsrel=1e-12)[0] + 1j * integrate.quad(
        lambda rr: fld(np.array([rr, 0, 0])).magnetic_flux_density[0, 2].imag * 2 * np.pi * rr, 0, A, epsabs=0,
        epsrel=1e-12)[0]
    assert mean / (np.pi * A ** 2 * B0) == _approx(r.effective_relative_permeability, rel=1e-9)


def test_cylinder_limits():
    lf = _kw(1e-3, 7.0)
    omega = 2 * np.pi * lf["frequency"]
    assert e3.cylinder_response(**lf).absorbed_power_per_length == _approx(
        np.pi * SIGMA * omega ** 2 * (7.0 * B0) ** 2 * A ** 4 / 16, rel=1e-5)
    assert e3.cylinder_response(**lf).effective_relative_permeability == _approx(7.0, rel=1e-5)
    for ratio in (50.0, 200.0):
        r = e3.cylinder_response(**_kw(ratio))
        rs = 1 / (SIGMA * r.skin_depth)
        # surface impedance of a half space in exp(-i omega t): (1 - i) Rs; power pi a |H0|^2 Rs
        assert r.surface_impedance == _approx(-(1 - 1j) * rs, rel=1 / ratio)
        assert r.absorbed_power_per_length == _approx(np.pi * A * (B0 / mu_0) ** 2 * rs, rel=1 / ratio)
    assert np.isfinite(e3.cylinder_response(**_kw(1e4)).absorbed_power_per_length)


# ---- loop ---------------------------------------------------------------------------------------------------------

def test_coaxial_mutual_inductance_by_line_integral():
    # Neumann: M = mu0/(4 pi) closed integral closed integral dl1 . dl2 / |r1 - r2|
    for r1, r2, d in [(1.0, 0.7, 0.3), (0.5, 0.5, 0.1), (1.0, 2.0, 1.5)]:
        neumann = integrate.quad(lambda phi: mu_0 / 2 * r1 * r2 * np.cos(phi)
                                 / np.sqrt(r1 ** 2 + r2 ** 2 - 2 * r1 * r2 * np.cos(phi) + d ** 2),
                                 0, 2 * np.pi, epsabs=0, epsrel=1e-13)[0]
        assert e3.coaxial_loop_mutual_inductance(position=(r1, r2), length=d) == _approx(neumann, rel=1e-10)


@pytest.mark.parametrize("rho", [1e-3, 1e-2, 0.05, 0.2])
def test_loop_inductance_two_quadratures_and_asymptote(rho):
    big_r = 1.0
    l = e3.loop_inductance(position=(big_r, rho))
    other = _loop_quadrature(big_r, rho, 32, 64, 200, 96, False)       # plain Gauss in s and theta
    assert other == _approx(l, rel=1e-8)
    finer = _loop_quadrature(big_r, rho, 32, 64, 60, 96, True)
    assert finer == _approx(l, rel=1e-10)
    asym = mu_0 * big_r * (np.log(8 * big_r / rho) - 7 / 4)
    assert abs(l - asym) / l <= 0.5 * (rho / big_r) ** 2 * np.log(8 * big_r / rho)
    # scaling: L is proportional to size
    assert e3.loop_inductance(position=(3.0, 3 * rho)) == _approx(3 * l, rel=1e-12)


def test_uniform_field_flux_through_a_loop():
    # the axial field of the sphere's applied part threads pi R^2 B0 (A_phi 2 pi R)
    kw = _kw(2.0)
    big_r = 30 * A
    g = e3.sphere_fields(np.array([[big_r, 0.0, 0.0]]), **dict(kw, magnetic_flux_density=B0))
    m = e3.sphere_response(**kw).magnetic_dipole_moment
    flux = g.magnetic_vector_potential[0, 1] * 2 * np.pi * big_r
    assert flux == _approx(np.pi * big_r ** 2 * B0 + mu_0 * m / (2 * big_r), rel=1e-12)


# ---- refusals ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("call", [
    lambda: e3.sphere_response(**dict(_kw(1.0), radius="1 cm")),
    lambda: e3.cylinder_response(**dict(_kw(1.0), frequency="1 kHz")),
    lambda: e3.loop_inductance(position=("1 m", 0.01)),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: e3.sphere_response(**dict(_kw(1.0), frequency=0.0)),
    lambda: e3.sphere_response(**dict(_kw(1.0), relative_permeability=-1.0)),
    lambda: e3.sphere_response(**dict(_kw(1.0), relative_permeability=2 + 1j)),
    lambda: e3.sphere_response(**dict(_kw(1.0), electrical_conductivity=0.0)),
    lambda: e3.sphere_fields(np.zeros((2, 2)), **_kw(1.0)),
    lambda: e3.cylinder_response(**dict(_kw(1.0), magnetic_flux_density=np.inf)),
    lambda: e3.loop_inductance(position=(1.0, 1.0)),
    lambda: e3.coaxial_loop_mutual_inductance(position=(1.0, 1.0), length=0.0),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
