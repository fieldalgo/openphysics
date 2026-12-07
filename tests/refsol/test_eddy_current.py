# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.eddy_current against its governing equations, interfaces, boundaries, energies and limits.

Public phasors follow exp(-i omega t), so in a conductor J = sigma (E_k + i omega A) with E_k
constant per conductor, Laplacian J = -i omega mu sigma J, and everywhere -(1/mu) Laplacian A = J.
Each identity is checked on the returned public fields by fourth-order central differences; the
loss and the inductance by scipy.integrate of |J|^2 / (2 sigma) and mu |H|^2; the low- and
high-frequency limits against the DC closed forms and refsol.magnetostatics.
"""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import mu_0

from refsol import eddy_current as ec
from refsol import magnetostatics as ms


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12), which would swamp small SI values such as
    inductances in H: with no ``abs`` the comparison is purely relative (rel 1e-6 if none is given)."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)

MM = 1e-3
SIGMA = 5.8e7
I0 = 2.0 - 0.5j


def _freq(radius_over_delta, length, mu_r=1.0):
    """Frequency (Hz) at which ``length / delta`` equals ``radius_over_delta``."""
    delta = length / radius_over_delta
    return 2 / (delta ** 2 * mu_0 * mu_r * SIGMA) / (2 * np.pi)


def _d(f, h):
    m2, m1, c, p1, p2 = (f(k * h) for k in (-2, -1, 0, 1, 2))
    return (m2 - 8 * m1 + 8 * p1 - p2) / (12 * h), (-m2 + 16 * m1 - 30 * c + 16 * p1 - p2) / (12 * h ** 2)


def _check_point(fn, x, y, h, sigma, mu, omega, conductor, **kw):
    """-(1/mu) Laplacian A = J, B = curl A, H = B/mu and, in a conductor, Laplacian J = -i omega mu sigma J."""
    at = lambda u, v: fn(np.array([[u, v]]), **kw)
    f = at(x, y)
    pot = lambda u, v: at(u, v).magnetic_vector_potential[0]
    cur = lambda u, v: at(u, v).current_density[0]
    ax, axx = _d(lambda t: pot(x + t, y), h)
    ay, ayy = _d(lambda t: pot(x, y + t), h)
    j = f.current_density[0]
    jscale = abs(j) if conductor else abs(f.magnetic_field[0]).max() / (100 * h)
    assert abs(-(axx + ayy) / mu - j) <= 1e-5 * jscale
    bscale = np.abs(f.magnetic_flux_density[0]).max()
    np.testing.assert_allclose([ay, -ax], f.magnetic_flux_density[0], atol=1e-6 * bscale)
    np.testing.assert_allclose(f.magnetic_field[0], f.magnetic_flux_density[0] / mu, rtol=1e-14)
    if conductor:
        jx, jxx = _d(lambda t: cur(x + t, y), h)
        jy, jyy = _d(lambda t: cur(x, y + t), h)
        assert abs(jxx + jyy + 1j * omega * mu * sigma * j) <= 1e-5 * abs(omega * mu * sigma * j)


def _ray(fn, r, **kw):
    c, s = np.cos(0.4), np.sin(0.4)
    return fn(np.array([[r * c, r * s]]), **kw)


def _hphi(f):
    c, s = np.cos(0.4), np.sin(0.4)
    return f.magnetic_field[0] @ np.array([-s, c])


def _quad(fn, lo, hi):
    re = integrate.quad(lambda r: np.real(fn(r)), lo, hi, epsabs=0, epsrel=1e-12, limit=400)[0]
    im = integrate.quad(lambda r: np.imag(fn(r)), lo, hi, epsabs=0, epsrel=1e-12, limit=400)[0]
    return re + 1j * im


# ---- round wire -------------------------------------------------------------------------------------------------

A_W = 1 * MM


@pytest.mark.parametrize("ratio, mu_r", [(0.7, 1.0), (3.0, 1.0), (2.0, 40.0)])
def test_wire_equations_interface_and_current(ratio, mu_r):
    kw = dict(radius=A_W, electrical_conductivity=SIGMA, frequency=_freq(ratio, A_W, mu_r), current=I0,
              relative_permeability=mu_r)
    omega = 2 * np.pi * kw["frequency"]
    for x, y, inside in [(0.3 * MM, 0.2 * MM, True), (-0.1 * MM, -0.85 * MM, True), (1.6 * MM, 0.4 * MM, False)]:
        _check_point(ec.wire_fields, x, y, 1e-3 * MM, SIGMA, mu_0 * (mu_r if inside else 1.0), omega, inside, **kw)
    # J - i omega sigma A = sigma E_k is one constant inside the wire
    pts = np.array([[0.0, 0.0], [0.5 * MM, 0.1 * MM], [-0.2 * MM, 0.9 * MM]])
    f = ec.wire_fields(pts, **kw)
    ek = f.current_density - 1j * omega * SIGMA * f.magnetic_vector_potential
    np.testing.assert_allclose(ek, ek[0], rtol=1e-10)
    lo, hi = _ray(ec.wire_fields, A_W * (1 - 1e-12), **kw), _ray(ec.wire_fields, A_W * (1 + 1e-12), **kw)
    assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], abs=1e-10 * abs(I0) * mu_0 * mu_r)
    assert _hphi(lo) == _approx(_hphi(hi), rel=1e-9)
    assert _hphi(hi) * 2 * np.pi * A_W == _approx(I0, rel=1e-9)
    tot = _quad(lambda r: _ray(ec.wire_fields, r, **kw).current_density[0] * 2 * np.pi * r, 0, A_W)
    assert tot == _approx(I0, rel=1e-10)


@pytest.mark.parametrize("ratio, mu_r", [(0.7, 1.0), (3.0, 1.0), (8.0, 1.0), (2.0, 40.0)])
def test_wire_loss_and_inductance_identities(ratio, mu_r):
    kw = dict(radius=A_W, electrical_conductivity=SIGMA, frequency=_freq(ratio, A_W, mu_r),
              relative_permeability=mu_r)
    z = ec.wire_impedance(**kw)
    omega = 2 * np.pi * kw["frequency"]
    f = lambda r: _ray(ec.wire_fields, r, current=I0, **kw)
    loss = _quad(lambda r: abs(f(r).current_density[0]) ** 2 / (2 * SIGMA) * 2 * np.pi * r, 0, A_W).real
    assert loss == _approx(z.resistance_per_length * abs(I0) ** 2 / 2, rel=1e-10)
    lint = _quad(lambda r: mu_0 * mu_r * abs(_hphi(f(r))) ** 2 * 2 * np.pi * r, 0, A_W).real / abs(I0) ** 2
    assert lint == _approx(z.inductance_per_length, rel=1e-10)
    # the public convention: Z = R - i omega L, a passive loss and a positive inductance
    assert z.impedance_per_length == _approx(z.resistance_per_length - 1j * omega * z.inductance_per_length, rel=1e-15)
    assert z.resistance_per_length > 0 and z.inductance_per_length > 0
    assert z.skin_depth == _approx(A_W / ratio, rel=1e-12)


def test_wire_limits():
    a = A_W
    dc = ec.wire_impedance(radius=a, electrical_conductivity=SIGMA, frequency=_freq(1e-3, a), relative_permeability=3.0)
    assert dc.resistance_per_length == _approx(1 / (SIGMA * np.pi * a ** 2), rel=1e-6)
    assert dc.inductance_per_length == _approx(3.0 * mu_0 / (8 * np.pi), rel=1e-6)
    for ratio in (1e3, 1e5):     # also far beyond exp overflow of unscaled Bessel functions
        hf = ec.wire_impedance(radius=a, electrical_conductivity=SIGMA, frequency=_freq(ratio, a))
        delta = hf.skin_depth
        surface = 1 / (2 * np.pi * a * SIGMA * delta)
        assert np.isfinite(hf.impedance_per_length)
        assert hf.resistance_per_length == _approx(surface, rel=1 / ratio)
        # omega L_int -> R: the surface impedance (1 + i)/(sigma delta) per perimeter
        assert hf.inductance_per_length * 2 * np.pi * _freq(ratio, a) == _approx(surface, rel=1 / ratio)
    # textbook form: k J0(ka) / (2 pi a sigma J1(ka)) with k^2 = -i omega mu sigma in exp(+i omega t)
    from scipy.special import jv
    f = _freq(2.5, a)
    omega = 2 * np.pi * f
    k = np.sqrt(-1j * omega * mu_0 * SIGMA)
    z_textbook = k * jv(0, k * a) / (2 * np.pi * a * SIGMA * jv(1, k * a))
    z = ec.wire_impedance(radius=a, electrical_conductivity=SIGMA, frequency=f)
    assert z.impedance_per_length == _approx(np.conj(z_textbook), rel=1e-12)


def test_wire_with_a_thin_return_matches_magnetostatic_p1():
    # internal L at DC plus the gap term equals refsol.magnetostatics P1 (core mu_r, vacuum gap)
    a, b = A_W, 3 * A_W
    dc = ec.wire_impedance(radius=a, electrical_conductivity=SIGMA, frequency=_freq(1e-4, a), relative_permeability=50.0)
    total = dc.inductance_per_length + mu_0 / (2 * np.pi) * np.log(b / a)
    assert total == _approx(ms.coax_inductance_per_depth(position=(a, b), relative_permeability=(50.0, 1.0)),
                                  rel=1e-7)


# ---- coax -------------------------------------------------------------------------------------------------------

COAX = (1 * MM, 3 * MM, 3.5 * MM)


@pytest.mark.parametrize("ratio", [0.5, 2.0, 6.0])
def test_coax_equations_interfaces_and_boundary(ratio):
    a, b, c = COAX
    kw = dict(position=COAX, electrical_conductivity=SIGMA, frequency=_freq(ratio, c - b), current=I0)
    omega = 2 * np.pi * kw["frequency"]
    for x, y, cond in [(0.3 * MM, 0.4 * MM, True), (1.8 * MM, -0.9 * MM, False), (0.0, 3.2 * MM, True),
                       (-2.4 * MM, -2.2 * MM, True)]:
        _check_point(ec.coax_fields, x, y, 1e-4 * MM, SIGMA, mu_0, omega, cond, **kw)
    for rad in (a, b):
        lo, hi = _ray(ec.coax_fields, rad * (1 - 1e-12), **kw), _ray(ec.coax_fields, rad * (1 + 1e-12), **kw)
        assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-9)
        assert _hphi(lo) == _approx(_hphi(hi), rel=1e-9)
    edge = _ray(ec.coax_fields, c, **kw)
    assert abs(_hphi(edge)) < 1e-10 * abs(I0) / (2 * np.pi * b)      # natural: H_t(c) = 0
    assert abs(edge.magnetic_vector_potential[0]) < 1e-14            # the gauge A(c) = 0
    outer = _quad(lambda r: _ray(ec.coax_fields, r, **kw).current_density[0] * 2 * np.pi * r, b, c)
    assert outer == _approx(-I0, rel=1e-9)
    # one sigma E_k per conductor
    for rs in ([0.0, 0.4 * MM, 0.95 * MM], [3.05 * MM, 3.3 * MM, 3.5 * MM]):
        f = ec.coax_fields(np.column_stack([rs, np.zeros(3)]), **kw)
        ek = f.current_density - 1j * omega * SIGMA * f.magnetic_vector_potential
        np.testing.assert_allclose(ek, ek[0], rtol=1e-9)


@pytest.mark.parametrize("ratio", [0.5, 2.0, 6.0, 20.0])
def test_coax_impedance_from_fields(ratio):
    a, b, c = COAX
    kw = dict(position=COAX, electrical_conductivity=SIGMA, frequency=_freq(ratio, c - b))
    omega = 2 * np.pi * kw["frequency"]
    z = ec.coax_impedance(**kw)
    f = lambda r: _ray(ec.coax_fields, r, current=I0, **kw)
    loss = sum(_quad(lambda r: abs(f(r).current_density[0]) ** 2 / (2 * SIGMA) * 2 * np.pi * r, lo, hi).real
               for lo, hi in ((0, a), (b, c)))
    assert loss == _approx(z.resistance_per_length * abs(I0) ** 2 / 2, rel=1e-9)
    ind = sum(_quad(lambda r: mu_0 * abs(_hphi(f(r))) ** 2 * 2 * np.pi * r, lo, hi).real
              for lo, hi in ((0, a), (a, b), (b, c))) / abs(I0) ** 2
    assert ind == _approx(z.inductance_per_length, rel=1e-9)
    # Z = (E_k,inner - E_k,outer) / I from the fields, public: sigma E_k = J - i omega sigma A
    g = ec.coax_fields(np.array([[0.2 * MM, 0.0], [3.2 * MM, 0.0]]), current=I0, **kw)
    ek = (g.current_density - 1j * omega * SIGMA * g.magnetic_vector_potential) / SIGMA
    assert (ek[0] - ek[1]) / I0 == _approx(z.impedance_per_length, rel=1e-9)
    assert z.impedance_per_length == _approx(z.resistance_per_length - 1j * omega * z.inductance_per_length, rel=1e-15)


@pytest.mark.parametrize("ratio", [3.0, 1.0])
def test_coax_against_the_preregistered_e2_form(ratio):
    # E2 as pre-registered in J/Y (kernel convention, k = sqrt(-j omega mu sigma)). Its Z_tube enters
    # with the opposite sign: Z = Z_in + gap - Z_tube(as written); with + the DC resistance would be
    # R_in - R_out. Reported to the coordinating session. Unscaled J/Y overflow near delta/a = 0.1.
    from scipy.special import jv, yv
    a, b, c = COAX
    f = _freq(1 / ratio, a)
    omega = 2 * np.pi * f
    k = np.sqrt(-1j * omega * mu_0 * SIGMA)
    z_in = k * jv(0, k * a) / (2 * np.pi * a * SIGMA * jv(1, k * a))
    z_tube = k * (jv(0, k * b) * yv(1, k * c) - yv(0, k * b) * jv(1, k * c)) / (
        2 * np.pi * b * SIGMA * (jv(1, k * b) * yv(1, k * c) - yv(1, k * b) * jv(1, k * c)))
    z_pre = z_in + 1j * omega * mu_0 * np.log(b / a) / (2 * np.pi) - z_tube
    z = ec.coax_impedance(position=COAX, electrical_conductivity=SIGMA, frequency=f)
    assert z.impedance_per_length == _approx(np.conj(z_pre), rel=1e-12)


def test_coax_limits():
    a, b, c = COAX
    dc = ec.coax_impedance(position=COAX, electrical_conductivity=SIGMA, frequency=_freq(1e-4, c - b))
    assert dc.resistance_per_length == _approx(1 / (SIGMA * np.pi * a ** 2) + 1 / (SIGMA * np.pi * (c ** 2 - b ** 2)),
                                                     rel=1e-7)
    assert dc.inductance_per_length == _approx(ms.thick_coax_inductance_per_depth(position=COAX), rel=1e-7)
    hf = ec.coax_impedance(position=COAX, electrical_conductivity=SIGMA, frequency=_freq(1e3, c - b))
    delta = hf.skin_depth
    surface = 1 / (2 * np.pi * SIGMA * delta) * (1 / a + 1 / b)
    assert hf.resistance_per_length == _approx(surface, rel=2e-3)
    omega = 2 * np.pi * _freq(1e3, c - b)
    assert hf.inductance_per_length == _approx(mu_0 / (2 * np.pi) * np.log(b / a) + surface / omega, rel=2e-3)
    assert np.isfinite(ec.coax_impedance(position=COAX, electrical_conductivity=SIGMA,
                                         frequency=_freq(1e5, c - b)).impedance_per_length)


# ---- wire with an ideal return (E1) ------------------------------------------------------------------------------

@pytest.mark.parametrize("ratio, mu_r", [(0.1, 1.0), (1.0, 1.0), (10.0, 1.0), (1.0, 50.0), (3.3, 50.0)])
def test_wire_return_matches_the_preregistered_e1_form(ratio, mu_r):
    from scipy.special import jv
    a, b = A_W, 3 * A_W
    f = _freq(ratio, a, mu_r)
    omega = 2 * np.pi * f
    kw = dict(position=(a, b), electrical_conductivity=SIGMA, frequency=f, relative_permeability=mu_r)
    k = np.sqrt(-1j * omega * mu_0 * mu_r * SIGMA)                 # the pre-registered kernel form
    z_pre = k * jv(0, k * a) / (2 * np.pi * a * SIGMA * jv(1, k * a)) + 1j * omega * mu_0 * np.log(b / a) / (2 * np.pi)
    z = ec.wire_return_impedance(**kw)
    assert z.impedance_per_length == _approx(np.conj(z_pre), rel=1e-12)
    # fields: A = 0 on r = b, the wire's equations inside, and the energy identity over r <= b
    g = ec.wire_return_fields(3 * MM * np.array([[1.0, 0.0], [0.0, -1.0]]), current=I0, **kw)
    np.testing.assert_allclose(g.magnetic_vector_potential, 0.0, atol=1e-14)
    for x, y, inside in [(0.3 * MM, 0.2 * MM, True), (1.6 * MM, 0.4 * MM, False)]:
        _check_point(ec.wire_return_fields, x, y, 1e-4 * MM, SIGMA, mu_0 * (mu_r if inside else 1.0), omega, inside,
                     current=I0, **kw)
    h = lambda r: _ray(ec.wire_return_fields, r, current=I0, **kw)
    ind = (_quad(lambda r: mu_0 * mu_r * abs(_hphi(h(r))) ** 2 * 2 * np.pi * r, 0, a).real
           + _quad(lambda r: mu_0 * abs(_hphi(h(r))) ** 2 * 2 * np.pi * r, a, b).real) / abs(I0) ** 2
    assert ind == _approx(z.inductance_per_length, rel=1e-9)
    ek = (g.current_density - 1j * omega * SIGMA * g.magnetic_vector_potential)
    inner = ec.wire_return_fields(np.array([[0.2 * MM, 0.0]]), current=I0, **kw)
    ek = (inner.current_density[0] - 1j * omega * SIGMA * inner.magnetic_vector_potential[0]) / SIGMA
    assert ek / I0 == _approx(z.impedance_per_length, rel=1e-10)        # the return's E_k is 0 (A = 0, J = 0 there)


def test_wire_return_high_frequency_slope():
    # E5: the local slope d ln R / d ln f at delta/a = 0.1 and 0.05 approaches 1/2 from below,
    # R = 1/(2 pi a sigma delta) + 1/(4 pi sigma a^2) + O(delta)
    a, b = A_W, 3 * A_W
    r = lambda f: ec.wire_return_impedance(position=(a, b), electrical_conductivity=SIGMA,
                                           frequency=f).resistance_per_length
    slopes = []
    for ratio in (10.0, 20.0):
        f = _freq(ratio, a)
        slopes.append((np.log(r(f * 1.001)) - np.log(r(f / 1.001))) / (2 * np.log(1.001)))
        surface = 1 / (2 * np.pi * a * SIGMA * (a / ratio)) + 1 / (4 * np.pi * SIGMA * a ** 2)
        assert r(f) == _approx(surface, rel=0.5 / ratio ** 2)
    assert 0.44 < slopes[0] < slopes[1] < 0.5
    assert slopes[1] == _approx(0.5 * (1 - 1 / (2 * 20.0 + 1)), abs=2e-3)


def test_wire_return_dc_limit():
    a, b = A_W, 3 * A_W
    dc = ec.wire_return_impedance(position=(a, b), electrical_conductivity=SIGMA, frequency=_freq(1e-3, a))
    assert dc.resistance_per_length == _approx(1 / (SIGMA * np.pi * a ** 2), rel=1e-6)
    assert dc.inductance_per_length == _approx(mu_0 / (8 * np.pi) + mu_0 * np.log(b / a) / (2 * np.pi), rel=1e-6)


# ---- slot bar (E3) ----------------------------------------------------------------------------------------------

T, W, G = 1 * MM, 0.5 * MM, 0.5 * MM


@pytest.mark.parametrize("ratio, gap, mu_r", [(1 / 3, 0.0, 1.0), (1.0, G, 1.0), (10.0, G, 1.0), (2.0, G, 20.0)])
def test_slot_bar_equations_boundaries_and_identities(ratio, gap, mu_r):
    kw = dict(thickness=(T, gap), length=W, electrical_conductivity=SIGMA, frequency=_freq(ratio, T, mu_r),
              relative_permeability=mu_r)
    omega = 2 * np.pi * kw["frequency"]
    for x in (0.1 * MM, 0.5 * MM, 0.9 * MM):
        _check_point(ec.slot_bar_fields, x, 0.2 * MM, 1e-3 * MM, SIGMA, mu_0 * mu_r, omega, True, current=I0, **kw)
    if gap:
        _check_point(ec.slot_bar_fields, -0.25 * MM, 0.2 * MM, 1e-4 * MM, SIGMA, mu_0, omega, False, current=I0, **kw)
    f = ec.slot_bar_fields(np.array([[T, 0.0], [-gap, 0.4 * MM], [0.0, 0.1 * MM], [0.3 * MM, 0.0]]), current=I0, **kw)
    assert abs(f.magnetic_field[0, 1]) < 1e-12 * abs(I0) / W            # natural at the free face x = t
    assert abs(f.magnetic_vector_potential[1]) < 1e-14                  # A = 0 at x = -g
    assert f.magnetic_field[2, 1] == _approx(-I0 / W, rel=1e-12)   # Ampere at the conductor face
    np.testing.assert_array_equal(f.magnetic_field[:, 0], 0)            # natural on the y faces
    if gap:
        lo, hi = (ec.slot_bar_fields(np.array([[x, 0.0]]), current=I0, **kw) for x in (-1e-12 * T, 1e-12 * T))
        assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-9)
        assert lo.magnetic_field[0, 1] == _approx(hi.magnetic_field[0, 1], rel=1e-9)
    z = ec.slot_bar_impedance(**kw)
    g = lambda x: ec.slot_bar_fields(np.array([[x, 0.0]]), current=I0, **kw)
    assert _quad(lambda x: g(x).current_density[0] * W, 0, T) == _approx(I0, rel=1e-10)
    loss = _quad(lambda x: abs(g(x).current_density[0]) ** 2 / (2 * SIGMA) * W, 0, T).real
    assert loss == _approx(z.resistance_per_length * abs(I0) ** 2 / 2, rel=1e-10)
    ind = _quad(lambda x: mu_0 * mu_r * abs(g(x).magnetic_field[0, 1]) ** 2 * W, 0, T).real / abs(I0) ** 2
    if gap:
        ind += _quad(lambda x: mu_0 * abs(g(x).magnetic_field[0, 1]) ** 2 * W, -gap, 0).real / abs(I0) ** 2
    assert ind == _approx(z.inductance_per_length, rel=1e-10)
    ek = (f.current_density[3] - 1j * omega * SIGMA * f.magnetic_vector_potential[3]) / SIGMA
    assert ek / I0 == _approx(z.impedance_per_length, rel=1e-10)
    # the pre-registered E3 form, kernel convention, k = sqrt(-j omega mu sigma). Written there as
    # k coth(k t), which has Im < 0 (a negative inductance); with q = j k the correct form is
    # q coth(q t) = k cot(k t), used here. Reported to the coordinating session.
    k = np.sqrt(-1j * omega * mu_0 * mu_r * SIGMA)
    z_pre = k / np.tan(k * T) / (SIGMA * W) + 1j * omega * mu_0 * gap / W
    assert z.impedance_per_length == _approx(np.conj(z_pre), rel=1e-10)


def test_slot_bar_scalar_thickness_is_no_gap():
    kw = dict(length=W, electrical_conductivity=SIGMA, frequency=1e4)
    assert ec.slot_bar_impedance(thickness=T, **kw).impedance_per_length == ec.slot_bar_impedance(thickness=(T, 0.0), **kw).impedance_per_length


def test_slot_bar_limits():
    dc = ec.slot_bar_impedance(thickness=(T, G), length=W, electrical_conductivity=SIGMA,
                               frequency=_freq(1e-4, T, 7.0), relative_permeability=7.0)
    assert dc.resistance_per_length == _approx(1 / (SIGMA * W * T), rel=1e-7)
    assert dc.inductance_per_length == _approx(7.0 * mu_0 * T / (3 * W) + mu_0 * G / W, rel=1e-7)
    # the same DC field as refsol.magnetostatics P3: gap then conductor, A = 0 at the gap's outer face
    i = 1.0
    w_ms = ms.layered_slab_energy_per_depth(position=[0.0, G, G + T], relative_permeability=[1.0, 7.0],
                                            current_density=[0.0, i / (W * T)], length=W)
    assert dc.inductance_per_length == _approx(2 * w_ms / i ** 2, rel=1e-7)
    for ratio in (10.0, 33.3):    # the pre-registered half-space range delta/t in {0.1, 0.03}
        hf = ec.slot_bar_impedance(thickness=(T, G), length=W, electrical_conductivity=SIGMA, frequency=_freq(ratio, T))
        omega = 2 * np.pi * _freq(ratio, T)
        surface = 1 / (SIGMA * W * hf.skin_depth)
        assert hf.resistance_per_length == _approx(surface, rel=1e-6)
        assert hf.inductance_per_length == _approx(surface / omega + mu_0 * G / W, rel=1e-6)
    assert np.isfinite(ec.slot_bar_impedance(thickness=T, length=W, electrical_conductivity=SIGMA,
                                             frequency=_freq(1e5, T)).impedance_per_length)


# ---- refusals ---------------------------------------------------------------------------------------------------

P = np.array([[0.1 * MM, 0.2 * MM]])
WIRE = dict(radius=MM, electrical_conductivity=SIGMA, frequency=1e3)


@pytest.mark.parametrize("call", [
    lambda: ec.wire_impedance(radius="1 mm", electrical_conductivity=SIGMA, frequency=1e3),
    lambda: ec.wire_fields(P, **WIRE, current="1 A"),
    lambda: ec.coax_impedance(position=COAX, electrical_conductivity=SIGMA, frequency="1 kHz"),
    lambda: ec.slot_bar_impedance(thickness=T, length=W, electrical_conductivity="58 MS/m", frequency=1e3),
    lambda: ec.wire_return_impedance(position=("1 mm", 3 * MM), electrical_conductivity=SIGMA, frequency=1e3),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: ec.wire_impedance(radius=MM, electrical_conductivity=SIGMA, frequency=0.0),
    lambda: ec.wire_impedance(radius=MM, electrical_conductivity=-1.0, frequency=1e3),
    lambda: ec.wire_impedance(**WIRE, relative_permeability=1.0 + 0.1j),
    lambda: ec.wire_impedance(**WIRE, relative_permeability=0.0),
    lambda: ec.wire_fields(P, **WIRE, current=np.nan),
    lambda: ec.coax_impedance(position=(1 * MM, 0.5 * MM, 2 * MM), electrical_conductivity=SIGMA, frequency=1e3),
    lambda: ec.coax_fields(np.array([[4 * MM, 0.0]]), position=COAX, electrical_conductivity=SIGMA, frequency=1e3,
                           current=1.0),
    lambda: ec.slot_bar_fields(np.array([[3 * MM, 0.0]]), thickness=T, length=W, electrical_conductivity=SIGMA,
                               frequency=1e3, current=1.0),
    lambda: ec.slot_bar_fields(np.array([[-0.1 * MM, 0.0]]), thickness=T, length=W, electrical_conductivity=SIGMA,
                               frequency=1e3, current=1.0),
    lambda: ec.slot_bar_impedance(thickness=(T, -G), length=W, electrical_conductivity=SIGMA, frequency=1e3),
    lambda: ec.wire_return_fields(np.array([[4 * MM, 0.0]]), position=(MM, 3 * MM), electrical_conductivity=SIGMA,
                                  frequency=1e3, current=1.0),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
