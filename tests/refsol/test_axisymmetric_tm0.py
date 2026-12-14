# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.axisymmetric_tm0 against independent forms, Maxwell's equations, power and reciprocity.

exp(-i omega t) throughout: curl E = i omega mu H, curl H = -i omega eps E, an inductor is
-i omega L and a capacitor's admittance -i omega C.
"""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import epsilon_0, mu_0
from scipy.special import hankel1, hankel2, j0, y0

from refsol import axisymmetric_tm0 as tm


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12), which would swamp small SI values such as
    inductances in H: with no ``abs`` the comparison is purely relative (rel 1e-6 if none is given)."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)

MM = 1e-3
C0 = 1 / np.sqrt(mu_0 * epsilon_0)


def _f(k, eps_r=1.0, mu_r=1.0):
    """Frequency (Hz) at which the wavenumber in the medium is k."""
    return k / np.sqrt(eps_r * mu_r).real * C0 / (2 * np.pi)


# ---- T1, T2 -----------------------------------------------------------------------------------------------------

T1 = dict(position=(0.2 * MM, 0.5 * MM))
L1 = 10 * MM


@pytest.mark.parametrize("eps_r, mu_r", [(1.0, 1.0), (4 * (1 + 0.02j), 1.0), (1.0, 2.0)])
@pytest.mark.parametrize("kl", [2 * np.pi, 4.3 * np.pi, 6 * np.pi])
def test_t1_matched_line(eps_r, mu_r, kl):
    f = _f(kl / L1, eps_r, mu_r)
    c = tm.coax_cascade(**T1, length=[L1], frequency=f, relative_permittivity=eps_r, relative_permeability=mu_r)
    omega = 2 * np.pi * f
    gamma = omega * np.sqrt(mu_0 * mu_r * epsilon_0 * eps_r)
    z0 = np.sqrt(mu_0 * mu_r / (epsilon_0 * eps_r)) * np.log(2.5) / (2 * np.pi)
    assert c.propagation_constant[0] == _approx(gamma, rel=1e-14)
    assert c.propagation_constant[0].imag >= 0
    assert c.characteristic_impedance[0] == _approx(z0, rel=1e-14)
    np.testing.assert_allclose(np.diag(c.scattering_parameter), 0, atol=1e-13)
    np.testing.assert_allclose(c.scattering_parameter[[1, 0], [0, 1]], np.exp(1j * gamma * L1), rtol=1e-12)
    # passive: |S21| = exp(-Im gamma L) <= 1
    assert abs(c.scattering_parameter[1, 0]) == _approx(np.exp(-gamma.imag * L1), rel=1e-12)


def _port1_load(s, gamma_load):
    return s[0, 0] + s[0, 1] * s[1, 0] * gamma_load / (1 - s[1, 1] * gamma_load)


@pytest.mark.parametrize("mu_r, eps_r", [(1.0, 1.0), (2.0, 4.0)])
def test_t1_low_frequency_l_and_c(mu_r, eps_r):
    a, b = T1["position"]
    f = _f(1e-5 / L1, eps_r, mu_r)
    omega = 2 * np.pi * f
    c = tm.coax_cascade(**T1, length=[L1], frequency=f, relative_permittivity=eps_r, relative_permeability=mu_r)
    z = c.reference_impedance[0]
    g_short, g_open = _port1_load(c.scattering_parameter, -1), _port1_load(c.scattering_parameter, 1)
    z_short = z * (1 + g_short) / (1 - g_short)
    y_open = (1 - g_open) / (z * (1 + g_open))
    assert z_short == _approx(-1j * omega * mu_0 * mu_r * np.log(b / a) / (2 * np.pi) * L1, rel=1e-9)
    assert y_open == _approx(-1j * omega * 2 * np.pi * epsilon_0 * eps_r / np.log(b / a) * L1, rel=1e-9)


@pytest.mark.parametrize("eps_slab", [4.0, 4 * (1 + 0.02j)])
@pytest.mark.parametrize("k0", [200.0, 700.0, 1500.0])
def test_t2_dielectric_section_against_fabry_perot(eps_slab, k0):
    la, l2, lb = 3.5 * MM, 3 * MM, 3.5 * MM
    f = _f(k0)
    c = tm.coax_cascade(**T1, length=[la, l2, lb], frequency=f, relative_permittivity=[1.0, eps_slab, 1.0])
    s = c.scattering_parameter
    z1, z2 = c.characteristic_impedance[0], c.characteristic_impedance[1]
    g1, g2 = c.propagation_constant[0], c.propagation_constant[1]
    gam = (z2 - z1) / (z2 + z1)
    e2 = np.exp(2j * g2 * l2)
    den = 1 - gam ** 2 * e2
    s11 = np.exp(2j * g1 * la) * gam * (1 - e2) / den
    s21 = np.exp(1j * g1 * (la + lb)) * (1 - gam ** 2) * np.exp(1j * g2 * l2) / den
    assert s[0, 0] == _approx(s11, rel=1e-11, abs=1e-14)
    assert s[1, 0] == _approx(s21, rel=1e-11)
    assert s[0, 1] == _approx(s[1, 0], rel=1e-12)
    power = abs(s[0, 0]) ** 2 + abs(s[1, 0]) ** 2
    if np.isreal(eps_slab):
        assert power == _approx(1.0, abs=1e-12)
    else:
        assert power < 1.0


def test_cascade_with_a_real_reference():
    c = tm.coax_cascade(**T1, length=[L1], frequency=_f(300.0), reference_impedance=50.0)
    s = c.scattering_parameter
    z0 = c.characteristic_impedance[0].real
    gam = (z0 - 50) / (z0 + 50)
    assert abs(s[0, 0]) > 0 and s[0, 1] == _approx(s[1, 0], rel=1e-12)
    assert abs(s[0, 0]) ** 2 + abs(s[1, 0]) ** 2 == _approx(1.0, abs=1e-12)
    assert abs(s[0, 0]) <= 2 * abs(gam) / (1 + gam ** 2) + 1e-12      # the single-section maximum


# ---- T3 -----------------------------------------------------------------------------------------------------------

STEP = (0.2 * MM, 0.5 * MM, 1.0 * MM)


def test_cutoffs_are_roots_and_ordered():
    a, b = 0.2 * MM, 0.5 * MM
    kc = tm.tm0_cutoff_wavenumbers(position=(a, b), terms=40)
    f = j0(kc * a) * y0(kc * b) - y0(kc * a) * j0(kc * b)
    scale = np.abs(j0(kc * a) * y0(kc * b)) + np.abs(y0(kc * a) * j0(kc * b))
    np.testing.assert_array_less(np.abs(f), 1e-12 * scale)
    assert np.all(np.diff(kc) > 0)
    # McMahon: kc_n (b - a) -> n pi, and the spacing is about pi/(b - a) (none skipped)
    np.testing.assert_allclose(np.diff(kc) * (b - a), np.pi, rtol=0.05)
    assert kc[-1] * (b - a) == _approx(40 * np.pi, rel=2e-3)


def test_mode_overlaps_and_norms_by_quadrature():
    # the closed-form Lommel overlaps and norms of the module against Gauss-Kronrod quadrature
    from refsol.axisymmetric_tm0 import _c, _cutoffs, _norms, _overlap
    a, b1, b2 = STEP
    kc1, kc2 = _cutoffs(a, b1, 4), _cutoffs(a, b2, 7)
    prof = lambda r, kc: 1 / r if kc is None else _c(1, kc * r, kc, a)
    p = _overlap(a, b1, kc1, kc2)
    for m, km in enumerate([None, *kc2]):
        for n, kn in enumerate([None, *kc1]):
            scale = np.sqrt(integrate.quad(lambda r: prof(r, km) ** 2 * r, a, b1)[0]
                            * integrate.quad(lambda r: prof(r, kn) ** 2 * r, a, b1)[0])
            q = integrate.quad(lambda r: prof(r, km) * prof(r, kn) * r, a, b1, epsabs=1e-13 * scale, epsrel=1e-12,
                               limit=200)[0]
            assert abs(p[m, n] - q) <= 1e-10 * scale
    for b, kcs in ((b1, kc1), (b2, kc2)):
        nn = _norms(a, b, kcs)
        for n, kn in enumerate([None, *kcs]):
            assert nn[n] == _approx(integrate.quad(lambda r: prof(r, kn) ** 2 * r, a, b, epsabs=0,
                                                         epsrel=1e-12, limit=200)[0], rel=1e-10)
        # orthogonality of each side's own profiles with weight r
        for i, ki in enumerate(kcs[:3]):
            for kj in kcs[i + 1:4]:
                ref = np.sqrt(nn[1 + i] * nn[1 + list(kcs).index(kj)])
                off = integrate.quad(lambda r: prof(r, ki) * prof(r, kj) * r, a, b, epsabs=1e-13 * ref, epsrel=1e-12,
                                     limit=200)[0]
                assert abs(off) <= 1e-9 * ref


@pytest.mark.parametrize("kb", [0.05, 0.8, 2.0])
def test_t3_step_is_lossless_and_reciprocal(kb):
    s = tm.coax_step(position=STEP, frequency=_f(kb / STEP[2]), terms=60).scattering_parameter
    np.testing.assert_allclose(s.conj().T @ s, np.eye(2), atol=1e-12)
    assert abs(s[0, 1] - s[1, 0]) <= 1e-12 * abs(s[1, 0])
    # swapping the ports gives the transposed problem
    t = tm.coax_step(position=(STEP[0], STEP[2], STEP[1]), frequency=_f(kb / STEP[2]), terms=60).scattering_parameter
    np.testing.assert_allclose(t, s[::-1, ::-1], rtol=1e-12, atol=1e-14)


def test_t3_tem_limit_of_a_tiny_step():
    # as b2 -> b1 the evanescent modes vanish and S -> the TEM impedance step
    a, b1 = 0.2 * MM, 0.5 * MM
    b2 = b1 * (1 + 1e-4)
    s = tm.coax_step(position=(a, b1, b2), frequency=_f(500.0), terms=30)
    z1, z2 = s.characteristic_impedance
    assert s.scattering_parameter[0, 0] == _approx((z2 - z1) / (z2 + z1), rel=1e-3)


def test_t3_converges_in_the_number_of_modes():
    f = _f(1.0 / STEP[2])
    seq = [tm.coax_step(position=STEP, frequency=f, terms=n).scattering_parameter for n in (25, 50, 100, 200, 400)]
    diffs = [np.abs(seq[i + 1] - seq[i]).max() for i in range(len(seq) - 1)]
    assert all(d2 < d1 for d1, d2 in zip(diffs, diffs[1:]))
    assert diffs[-1] <= 1e-6


def _dynamic_capacitance(kb, terms):
    """The shunt C seen by port 1 beyond the TEM load 1/Z2, from coax_step's S at a low frequency."""
    f = _f(kb / STEP[2])
    st = tm.coax_step(position=STEP, frequency=f, terms=terms)
    z1, z2 = st.characteristic_impedance
    g = st.scattering_parameter[0, 0]
    y_load = (1 - g) / ((1 + g) * z1)
    return -(y_load - 1 / z2).imag / (2 * np.pi * f), (y_load - 1 / z2).real * z2


def test_t3_low_frequency_shunt_capacitance():
    # the step's whole O(k) effect is a shunt C: the dynamic C(k) = C0 + O(k^2) and the TEM load is unchanged
    c = [_dynamic_capacitance(kb, 400) for kb in (0.02, 0.01, 0.005)]
    assert (c[0][0] - c[1][0]) / (c[1][0] - c[2][0]) == _approx(4.0, rel=2e-2)
    assert max(abs(x[1]) for x in c) < 1e-6
    c_dyn = c[2][0] + (c[2][0] - c[1][0]) / 3                      # Richardson in k^2
    # the separate static (Laplace) matching converges to the same C from above
    stat = [tm.coax_step_capacitance(position=STEP, terms=n) for n in (100, 200, 400, 800)]
    assert all(x > y > c_dyn for x, y in zip(stat, stat[1:]))
    assert stat[-1] == _approx(c_dyn, rel=2e-5)
    a, b1, b2 = STEP
    assert tm.coax_step_capacitance(position=(a, b2, b1), terms=200) == stat[1]
    assert tm.coax_step_capacitance(position=STEP, terms=200, relative_permittivity=3.0) == _approx(3 * stat[1],
                                                                                                         rel=1e-14)


def test_t3_port_planes_of_the_preregistered_geometry():
    # Registered case T3: ports at z = -2 and +2 mm, f = 10, 50, 100 GHz; shifting the planes only rotates phases
    for f in (10e9, 50e9, 100e9):
        at = tm.coax_step(position=STEP, frequency=f, terms=200).scattering_parameter
        pp = tm.coax_step(position=STEP, frequency=f, terms=200, length=(2 * MM, 2 * MM)).scattering_parameter
        k = 2 * np.pi * f / C0
        np.testing.assert_allclose(np.abs(pp), np.abs(at), rtol=1e-14)
        assert pp[1, 0] == _approx(at[1, 0] * np.exp(4j * k * MM), rel=1e-13)
        assert pp[0, 0] == _approx(at[0, 0] * np.exp(4j * k * MM), rel=1e-13)
        np.testing.assert_allclose(pp.conj().T @ pp, np.eye(2), atol=1e-12)
        # 2 mm is many gaps: the slowest evanescent mode is down by exp(-2 mm * kc1) there
        kc1 = tm.tm0_cutoff_wavenumbers(position=(STEP[0], STEP[1]), terms=1)[0]
        assert np.exp(-np.sqrt(kc1 ** 2 - k ** 2) * 2 * MM) < 1e-4


def test_t3_rejects_frequencies_above_the_first_cutoff():
    kc = tm.tm0_cutoff_wavenumbers(position=(STEP[0], STEP[2]), terms=1)[0]
    with pytest.raises(ValueError):
        tm.coax_step(position=STEP, frequency=_f(kc * 1.01), terms=10)


# ---- T4 -----------------------------------------------------------------------------------------------------------

R1, RR, D = 0.5 * MM, 5 * MM, 0.2 * MM


def _fd(f, x, h):
    return (f(x - 2 * h) - 8 * f(x - h) + 8 * f(x + h) - f(x + 2 * h)) / (12 * h)


@pytest.mark.parametrize("k", [100.0, 900.0, 3000.0])
def test_t4_outgoing_wave_satisfies_maxwell_and_the_dtn(k):
    f = _f(k)
    omega = 2 * np.pi * f
    eta = np.sqrt(mu_0 / epsilon_0)
    fld = lambda r: tm.radial_outgoing_fields(np.array([[r, 0.1 * MM]]), frequency=f)
    for r in (0.7 * MM, 2.0 * MM, 4.5 * MM):
        g = fld(r)
        ez, hp = g.electric_field[0, 1], g.magnetic_field[0]
        h = 1e-3 * MM
        # curl E: -dE_z/dr = i omega mu H_phi; curl H: (1/r) d(r H_phi)/dr = -i omega eps E_z
        assert -_fd(lambda s: fld(s).electric_field[0, 1], r, h) == _approx(1j * omega * mu_0 * hp, rel=1e-8)
        assert _fd(lambda s: s * fld(s).magnetic_field[0], r, h) / r == _approx(-1j * omega * epsilon_0 * ez,
                                                                                       rel=1e-8)
        assert ez / hp == _approx(1j * eta * hankel1(0, k * r) / hankel1(1, k * r), rel=1e-13)
    # outward power -1/2 Re(E_z H_phi*) 2 pi r d is the same at every radius (Wronskian)
    pw = [(-0.5 * (lambda g: g.electric_field[0, 1] * np.conj(g.magnetic_field[0]))(fld(r))).real * 2 * np.pi * r
          for r in (0.6 * MM, 3 * MM, 9 * MM)]
    np.testing.assert_allclose(pw, pw[0], rtol=1e-12)
    # and equals 2/(k eta) per metre of height (the Wronskian J1 Y0 - J0 Y1 = 2/(pi x))
    assert pw[0] == _approx(2 / (k * eta), rel=1e-12)


@pytest.mark.parametrize("k", [100.0, 900.0, 3000.0])
def test_t4_matched_and_short(k):
    f = _f(k)
    omega = 2 * np.pi * f
    eta = np.sqrt(mu_0 / epsilon_0)
    m = tm.radial_line(position=(R1, RR), thickness=D, frequency=f, kind="matched")
    assert m.scattering_parameter == 0
    assert m.input_impedance.real > 0
    g = tm.radial_outgoing_fields(np.array([[R1, 0.0]]), frequency=f)
    assert m.input_impedance == _approx(-D * g.electric_field[0, 1] / (2 * np.pi * R1 * g.magnetic_field[0]),
                                              rel=1e-13)
    # the short from Hankel functions: E_z = H0^(1)(kr) + G H0^(2)(kr) with E_z(R) = 0
    gam = -hankel1(0, k * RR) / hankel2(0, k * RR)
    ez = hankel1(0, k * R1) + gam * hankel2(0, k * R1)
    hp = -1j / eta * (hankel1(1, k * R1) + gam * hankel2(1, k * R1))
    s = tm.radial_line(position=(R1, RR), thickness=D, frequency=f, kind="short")
    assert s.input_impedance == _approx(-D * ez / (2 * np.pi * R1 * hp), rel=1e-10)
    assert abs(s.input_impedance.real) < 1e-10 * abs(s.input_impedance)   # lossless: reactive
    # a reactive load reflects fully on a real reference (pseudo-waves on the complex mode impedance do not)
    real = tm.radial_line(position=(R1, RR), thickness=D, frequency=f, kind="short", reference_impedance=3.0)
    assert abs(real.scattering_parameter) == _approx(1.0, rel=1e-12)


def test_t4_low_frequency_short_is_an_inductor():
    f = _f(1e-2)
    omega = 2 * np.pi * f
    s = tm.radial_line(position=(R1, RR), thickness=D, frequency=f, kind="short")
    assert s.input_impedance == _approx(-1j * omega * mu_0 * D * np.log(RR / R1) / (2 * np.pi), rel=1e-8)


def test_t4_lossy_and_reference():
    f = _f(900.0)
    s = tm.radial_line(position=(R1, RR), thickness=D, frequency=f, kind="short",
                       relative_permittivity=4 * (1 + 0.02j))
    assert s.input_impedance.real > 0              # loss
    r = tm.radial_line(position=(R1, RR), thickness=D, frequency=f, kind="matched", reference_impedance=5.0)
    assert r.scattering_parameter == _approx((r.input_impedance - 5) / (r.input_impedance + 5), rel=1e-15)


# ---- T6 -----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("l", [1, 2, 3])
def test_t6_multipole_maxwell(l):
    k = 2000.0
    f = _f(k)
    omega = 2 * np.pi * f
    fld = lambda r, z: tm.tm_multipole_fields(np.array([[r, z]]), l=l, frequency=f)
    h = 1e-4 * MM
    for r, z in [(0.6 * MM, 0.4 * MM), (1.5 * MM, -0.8 * MM), (0.3 * MM, 2.0 * MM)]:
        g = fld(r, z)
        hp, (er, ez) = g.magnetic_field[0], g.electric_field[0]
        der_z = lambda fn: _fd(lambda s: fn(r, s), z, h)
        der_r = lambda fn: _fd(lambda s: fn(s, z), r, h)
        # curl H = -i omega eps E: E_r = (i/(omega eps)) (-dH/dz), E_z = (i/(omega eps)) (1/r) d(r H)/dr
        assert er == _approx(1j / (omega * epsilon_0) * -der_z(lambda a, b: fld(a, b).magnetic_field[0]),
                                   rel=1e-7)
        assert ez == _approx(1j / (omega * epsilon_0) * der_r(lambda a, b: a * fld(a, b).magnetic_field[0]) / r,
                                   rel=1e-7)
        # curl E = i omega mu H: dE_r/dz - dE_z/dr = i omega mu H_phi
        curl = der_z(lambda a, b: fld(a, b).electric_field[0, 0]) - der_r(lambda a, b: fld(a, b).electric_field[0, 1])
        assert curl == _approx(1j * omega * mu_0 * hp, rel=1e-6)


@pytest.mark.parametrize("l", [1, 3])
def test_t6_odd_multipoles_meet_a_pec_plane_and_radiate(l):
    k = 2000.0
    f = _f(k)
    r = np.linspace(0.1, 3, 9) * MM
    g = tm.tm_multipole_fields(np.column_stack([r, np.zeros_like(r)]), l=l, frequency=f)
    np.testing.assert_allclose(g.electric_field[:, 0], 0, atol=1e-12 * np.abs(g.electric_field[:, 1]).max())
    # power through spheres of several radii (exact for an outgoing wave) equals the closed form
    for rad in (0.4 * MM, 2.0 * MM, 30 * MM):
        def flux(th):
            p = np.array([[rad * np.sin(th), rad * np.cos(th)]])
            gg = tm.tm_multipole_fields(p, l=l, frequency=f)
            er, ez = gg.electric_field[0]
            e_th = er * np.cos(th) - ez * np.sin(th)
            return 0.5 * (e_th * np.conj(gg.magnetic_field[0])).real * 2 * np.pi * rad ** 2 * np.sin(th)
        half = integrate.quad(flux, 1e-9, np.pi / 2, epsabs=0, epsrel=1e-12, limit=200)[0]
        assert half == _approx(tm.tm_multipole_radiated_power(l=l, frequency=f, kind="half"), rel=1e-9)
        assert 2 * half == _approx(tm.tm_multipole_radiated_power(l=l, frequency=f), rel=1e-9)
        # the spherical DtN on that sphere
        th = 0.7
        gg = tm.tm_multipole_fields(np.array([[rad * np.sin(th), rad * np.cos(th)]]), l=l, frequency=f)
        er, ez = gg.electric_field[0]
        assert (er * np.cos(th) - ez * np.sin(th)) / gg.magnetic_field[0] == _approx(
            tm.tm_multipole_wave_impedance(l=l, radius=rad, frequency=f), rel=1e-11)
    # far field: the DtN tends to eta
    far = tm.tm_multipole_wave_impedance(l=l, radius=1e4 / k, frequency=f)
    assert far == _approx(np.sqrt(mu_0 / epsilon_0), rel=1e-3)


# ---- refusals ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("call", [
    lambda: tm.coax_cascade(position=("0.2 mm", 0.5 * MM), length=[L1], frequency=1e9),
    lambda: tm.coax_cascade(**T1, length=[L1], frequency="1 GHz"),
    lambda: tm.radial_line(position=(R1, RR), thickness="0.2 mm", frequency=1e9),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: tm.coax_cascade(**T1, length=[L1], frequency=0.0),
    lambda: tm.coax_cascade(**T1, length=[L1], frequency=1e9 + 1j),
    lambda: tm.coax_cascade(**T1, length=[L1], frequency=np.inf),
    lambda: tm.coax_cascade(**T1, length=[L1], frequency=1e9, relative_permittivity=4 - 0.1j),
    lambda: tm.coax_cascade(**T1, length=[L1], frequency=1e9, relative_permeability=-1.0),
    lambda: tm.coax_cascade(position=(0.5 * MM, 0.2 * MM), length=[L1], frequency=1e9),
    lambda: tm.coax_cascade(**T1, length=[L1, -1.0], frequency=1e9),
    lambda: tm.coax_step(position=(0.2 * MM, 0.5 * MM, 0.5 * MM), frequency=1e9, terms=5),
    lambda: tm.coax_step(position=STEP, frequency=1e9, terms=0),
    lambda: tm.coax_step(position=STEP, frequency=1e9, terms=5, relative_permittivity=4 + 0.1j),
    lambda: tm.coax_step(position=STEP, frequency=1e9, terms=5, length=(-1e-3, 0.0)),
    lambda: tm.radial_line(position=(R1, RR), thickness=D, frequency=1e9, kind="open"),
    lambda: tm.radial_line(position=(R1, RR), thickness=D, frequency=_f(np.pi / D * 1.01)),
    lambda: tm.tm_multipole_fields(np.array([[0.0, 0.0]]), l=1, frequency=1e9),
    lambda: tm.tm_multipole_fields(np.array([[1e-3, 0.0]]), l=0, frequency=1e9),
    lambda: tm.tm_multipole_radiated_power(l=1, frequency=1e9, kind="quarter"),
    lambda: tm.radial_outgoing_fields(np.array([[-1e-3, 0.0]]), frequency=1e9),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
