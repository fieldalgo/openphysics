"""refsol.acoustics against independent recomputations. Bounds fixed before the results:

(a) Governing equations: every field rewritten in mpmath (50 digits) with its constants solved again in mpmath from
    the boundary conditions, differenced by fourth-order central stencils with h = 1e-5 of the length scale. The
    Helmholtz residual and the momentum balance v = grad p/(i omega rho) at most 1e-12 of the largest term over all
    points; the sphere is differenced with the Cartesian 3D Laplacian. refsol's double values against the mpmath
    rewrite within 1e-13 of the largest value (added at implementation, before any result).
(b) Boundary conditions within 1e-13 (relative).
(c) Independent recomputations within 1e-13: box frequencies against a separate brute-force enumeration (count and
    multiplicity), the Rayleigh quotient of each mode = k^2, R and the input impedance from the fields, intensity
    conserved along the lossless tube and |R| <= 1, the shell with the free-field impedance at r = b reproducing the
    free field.
(d) Dispersion: P1 closed form and the P2 condensed form against the Bloch eigenvalue of the assembled 3-node cell
    (mpmath) within 1e-13; the leading-term ratio [(k_h - k)/k]/[-C_p (kh)^(2p)] within 1e-3 of 1 at kh = 1e-2, and
    |ratio - 1| shrinking by a factor 3.5-4.5 when kh halves.
(e) Refusals.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np
import pytest

from refsol import acoustics as ac


@pytest.fixture(autouse=True)
def _fifty_digits():
    """Every mpmath reference here works at 50 digits, whatever global precision earlier tests left."""
    with mp.workdps(50):
        yield


C, RHO = 343.0, 1.204
V0 = 1e-3 * (1 + 0.5j)       # outward_normal_velocity: along the outward normal of the fluid
U0 = -V0                      # the velocity into the fluid (+x at x = 0, +r at r = a)
I = mp.mpc(0, 1)


def _fd1(f, x, h):
    return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)


def _fd2(f, x, h):
    return (-f(x + 2 * h) + 16 * f(x + h) - 30 * f(x) + 16 * f(x - h) - f(x - 2 * h)) / (12 * h * h)


def _shift(p, axis, d):
    q = list(p)
    q[axis] = q[axis] + d
    return q


def _lap3(f, p, h):
    return sum(_fd2(lambda t, ax=ax: f(_shift(p, ax, t - p[ax])), p[ax], h) for ax in range(3))


def _grad3(f, p, h):
    return [_fd1(lambda t, ax=ax: f(_shift(p, ax, t - p[ax])), p[ax], h) for ax in range(3)]


# ---- rigid box ----------------------------------------------------------------------------------------------------

BOX = (1.0, 0.7, 0.5)


def _brute_box(length, c, fmax):
    out = []
    n = [int(2 * fmax * L / c) + 3 for L in length]
    for l in range(n[0]):
        for m in range(n[1]):
            for k in range(n[2]):
                f = c / 2 * math.sqrt((l / length[0]) ** 2 + (m / length[1]) ** 2 + (k / length[2]) ** 2)
                if f <= fmax:
                    out.append((f, l, m, k))
    return sorted(out)


@pytest.mark.parametrize("fmax", [200.0, 800.0])
def test_box_enumeration(fmax):
    r = ac.rigid_box_modes(length=BOX, speed_of_sound=C, frequency_limit=fmax)
    want = _brute_box(BOX, C, fmax)
    assert len(r.resonant_frequency) == len(want)
    assert [tuple(i) for i in r.mode_index] == [w[1:] for w in want]
    for f, w in zip(r.resonant_frequency, want):
        assert abs(f - w[0]) <= 1e-13 * w[0]
    # multiplicity: groups of equal frequency (mpmath exact squares) have the same sizes
    sq = [mp.mpf(int(l)) ** 2 / mp.mpf(BOX[0]) ** 2 + mp.mpf(int(m)) ** 2 / mp.mpf(BOX[1]) ** 2
          + mp.mpf(int(k)) ** 2 / mp.mpf(BOX[2]) ** 2 for l, m, k in r.mode_index]
    for i in range(1, len(sq)):
        assert sq[i] >= sq[i - 1] - mp.mpf("1e-40")


def _box_mode(idx):
    L = [mp.mpf(v) for v in BOX]
    idx = [int(i) for i in idx]
    return lambda p: mp.cos(idx[0] * mp.pi * p[0] / L[0]) * mp.cos(idx[1] * mp.pi * p[1] / L[1]) \
        * mp.cos(idx[2] * mp.pi * p[2] / L[2])


def test_box_helmholtz_walls_rayleigh():
    r = ac.rigid_box_modes(length=BOX, speed_of_sound=C, frequency_limit=800.0)
    pts = [[mp.mpf(v) for v in q] for q in ([0.13, 0.41, 0.07], [0.77, 0.12, 0.33], [0.5, 0.6, 0.45])]
    h = mp.mpf("1e-5") * min(BOX)
    for f, idx in zip(r.resonant_frequency[1:], r.mode_index[1:]):
        k2 = (2 * mp.pi * mp.mpf(f) / C) ** 2
        p = _box_mode(idx)
        terms = [(_lap3(p, q, h), k2 * p(q)) for q in pts]
        scale = max(max(abs(a), abs(b)) for a, b in terms)
        assert max(abs(a + b) for a, b in terms) <= mp.mpf("1e-12") * scale
        # (b) rigid walls: dp/dn = 0 on all six faces
        for ax in range(3):
            for wall in (0, BOX[ax]):
                q = [mp.mpf("0.31"), mp.mpf("0.29"), mp.mpf("0.17")]
                q[ax] = mp.mpf(wall)
                d = mp.diff(lambda t: p(_shift(q, ax, t - q[ax])), q[ax])
                assert abs(d) <= mp.mpf("1e-13") * mp.sqrt(k2)
        # (c) Rayleigh quotient from 1D integrals
        parts = []
        for ax in range(3):
            L, n = mp.mpf(BOX[ax]), int(idx[ax])
            c2 = mp.quad(lambda t: mp.cos(n * mp.pi * t / L) ** 2, [0, L])
            s2 = mp.quad(lambda t: (n * mp.pi / L * mp.sin(n * mp.pi * t / L)) ** 2, [0, L])
            parts.append((c2, s2))
        den = parts[0][0] * parts[1][0] * parts[2][0]
        num = sum(parts[a][1] * parts[(a + 1) % 3][0] * parts[(a + 2) % 3][0] for a in range(3))
        assert abs(num / den - k2) <= mp.mpf("1e-13") * k2


# ---- tube ---------------------------------------------------------------------------------------------------------

LT, FT = 0.8, 700.0
Z0 = RHO * C
TUBE_Z = [Z0, 0.0, Z0 * (2 - 1.5j), Z0 * (0.3 + 2j)]


def _tube_mp(z):
    """Constants solved again in mpmath: v(0) = v0 and p(L) = Z v(L)."""
    k = 2 * mp.pi * mp.mpf(FT) / C
    w = 2 * mp.pi * mp.mpf(FT)
    zz = mp.mpc(z)
    ep = lambda x: mp.exp(I * k * x)
    # p = A e^{ikx} + B e^{-ikx}; v = p'/(i w rho)
    m11, m12 = I * k / (I * w * RHO), -I * k / (I * w * RHO)
    m21 = ep(LT) - zz * I * k * ep(LT) / (I * w * RHO)
    m22 = ep(-LT) + zz * I * k * ep(-LT) / (I * w * RHO)
    det = m11 * m22 - m12 * m21
    a = mp.mpc(U0) * m22 / det
    b = -mp.mpc(U0) * m21 / det
    return (lambda x: a * ep(x) + b * ep(-x)), k, w


@pytest.mark.parametrize("z", TUBE_Z)
def test_tube(z):
    xs = np.linspace(0.0, LT, 9)
    r = ac.tube(xs, length=LT, speed_of_sound=C, mass_density=RHO, frequency=FT, outward_normal_velocity=V0,
                specific_acoustic_impedance=z)
    p, k, w = _tube_mp(z)
    h = mp.mpf("1e-5") * LT
    terms = [(_fd2(p, mp.mpf(x), h), k ** 2 * p(mp.mpf(x))) for x in xs]
    scale = max(max(abs(a), abs(b)) for a, b in terms)
    assert max(abs(a + b) for a, b in terms) <= mp.mpf("1e-12") * scale
    vel = [_fd1(p, mp.mpf(x), h) / (I * w * RHO) for x in xs]
    vs = max(abs(v) for v in vel)
    assert max(abs(complex(v) - rv) for v, rv in zip(vel, r.particle_velocity)) <= 1e-12 * float(vs)
    ps = max(abs(p(mp.mpf(x))) for x in xs)
    assert max(abs(complex(p(mp.mpf(x))) - rp) for x, rp in zip(xs, r.acoustic_pressure)) <= 1e-13 * float(ps)
    # (b) sign: dp/dx(0) = i omega rho v0 with v0 = -outward_normal_velocity (the piston pushing into the fluid)
    assert abs(_fd1(p, mp.mpf(0), h) - I * w * RHO * mp.mpc(-V0)) <= mp.mpf("1e-12") * abs(w * RHO * V0)
    assert abs(r.particle_velocity[0] - U0) <= 1e-13 * abs(U0)
    assert abs(r.acoustic_pressure[-1] - z * r.particle_velocity[-1]) <= 1e-13 * max(
        abs(r.acoustic_pressure[-1]), abs(z * r.particle_velocity[-1]), Z0 * abs(r.particle_velocity[-1]))
    # (c) R from the fields at x = L, input impedance in the tan form, intensity, |R| <= 1
    pf = (r.acoustic_pressure[-1] + Z0 * r.particle_velocity[-1]) / 2
    pb = (r.acoustic_pressure[-1] - Z0 * r.particle_velocity[-1]) / 2
    assert abs(pb / pf - r.reflection_coefficient) <= 1e-13 * max(1.0, abs(r.reflection_coefficient))
    t = mp.tan(k * LT)
    zin = Z0 * (mp.mpc(z) - I * Z0 * t) / (Z0 - I * mp.mpc(z) * t)
    # returned in the registry form p/outward_normal_velocity: the negative of the input impedance p/v_x(0)
    assert abs(complex(zin) + r.specific_acoustic_impedance) <= 1e-13 * abs(complex(zin))
    assert abs(r.acoustic_pressure[0] / -r.particle_velocity[0] - r.specific_acoustic_impedance) <= 1e-13 * abs(zin)
    i0 = 0.5 * (r.acoustic_pressure[0] * np.conj(r.particle_velocity[0])).real
    il = 0.5 * (r.acoustic_pressure[-1] * np.conj(r.particle_velocity[-1])).real
    assert abs(i0 - il) <= 1e-13 * 0.5 * max(abs(r.acoustic_pressure[0] * r.particle_velocity[0]),
                                             abs(r.acoustic_pressure[-1] * r.particle_velocity[-1]))
    assert abs(r.reflection_coefficient) <= 1.0 + 1e-15


# ---- spheres ------------------------------------------------------------------------------------------------------

A_S, B_S, FS = 0.05, 0.4, 1500.0
SPHERE_PTS = np.array([[0.05, 0.0, 0.0], [0.0, 0.03, 0.04], [0.1, -0.12, 0.05], [0.2, 0.15, -0.2], [0.0, 0.0, 0.4],
                       [-0.23094, 0.23094, 0.23094]])


def _sphere_mp(outer_z=None):
    """p = (A e^{ikr} + B e^{-ikr})/r, constants solved in mpmath with mp.diff for the radial derivative."""
    k = 2 * mp.pi * mp.mpf(FS) / C
    w = 2 * mp.pi * mp.mpf(FS)
    fa = lambda r: mp.exp(I * k * r) / r
    fb = lambda r: mp.exp(-I * k * r) / r
    va = lambda r: mp.diff(fa, r) / (I * w * RHO)
    vb = lambda r: mp.diff(fb, r) / (I * w * RHO)
    a_, b_ = mp.mpf(A_S), mp.mpf(B_S)
    if outer_z is None:
        A, B = mp.mpc(U0) / va(a_), mp.mpc(0)
    else:
        z = mp.mpc(outer_z)
        m = mp.matrix([[va(a_), vb(a_)], [fa(b_) - z * va(b_), fb(b_) - z * vb(b_)]])
        sol = mp.lu_solve(m, mp.matrix([mp.mpc(U0), 0]))
        A, B = sol[0], sol[1]
    p = lambda q: (A * fa(mp.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2)) + B * fb(mp.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2)))
    return p, k, w


def _check_sphere(r, p, k, w, pts):
    h = mp.mpf("1e-5") * A_S
    qs = [[mp.mpf(v) for v in q] for q in pts]
    terms = [(_lap3(p, q, h), k ** 2 * p(q)) for q in qs]
    scale = max(max(abs(a), abs(b)) for a, b in terms)
    assert max(abs(a + b) for a, b in terms) <= mp.mpf("1e-12") * scale
    vel = [[g / (I * w * RHO) for g in _grad3(p, q, h)] for q in qs]
    vs = max(abs(c) for v in vel for c in v)
    assert max(abs(complex(v[j]) - r.particle_velocity[i, j]) for i, v in enumerate(vel) for j in range(3)) \
        <= 1e-12 * float(vs)
    ps = max(abs(p(q)) for q in qs)
    assert max(abs(complex(p(q)) - rp) for q, rp in zip(qs, r.acoustic_pressure)) <= 1e-13 * float(ps)


def test_pulsating_sphere():
    r = ac.pulsating_sphere(SPHERE_PTS, radius=A_S, speed_of_sound=C, mass_density=RHO, frequency=FS,
                            outward_normal_velocity=V0)
    p, k, w = _sphere_mp()
    _check_sphere(r, p, k, w, SPHERE_PTS)
    vr = r.particle_velocity[0] @ (SPHERE_PTS[0] / A_S)
    assert abs(vr - U0) <= 1e-13 * abs(U0)
    assert abs(r.acoustic_pressure[0] / -vr - r.specific_acoustic_impedance) <= 1e-13 * abs(r.specific_acoustic_impedance)
    ka = float(k) * A_S
    assert abs(r.specific_acoustic_impedance + Z0 * 1j * ka / (1j * ka - 1)) <= 1e-13 * Z0   # minus the radiation impedance
    assert r.specific_acoustic_impedance.real < 0


@pytest.mark.parametrize("z", [Z0, Z0 * (1.7 + 0.4j)])
def test_spherical_shell(z):
    r = ac.spherical_shell(SPHERE_PTS, radius=(A_S, B_S), speed_of_sound=C, mass_density=RHO, frequency=FS,
                           outward_normal_velocity=V0, specific_acoustic_impedance=z)
    p, k, w = _sphere_mp(z)
    _check_sphere(r, p, k, w, SPHERE_PTS)
    vr_a = r.particle_velocity[0] @ (SPHERE_PTS[0] / A_S)
    assert abs(vr_a - U0) <= 1e-13 * abs(U0)
    n_b = SPHERE_PTS[4] / B_S
    vr_b = r.particle_velocity[4] @ n_b
    assert abs(r.acoustic_pressure[4] - z * vr_b) <= 1e-13 * max(abs(r.acoustic_pressure[4]), abs(z * vr_b))


def test_shell_with_free_field_impedance_is_the_free_field():
    kb = 2 * math.pi * FS / C * B_S
    z_free = Z0 * 1j * kb / (1j * kb - 1)
    s = ac.spherical_shell(SPHERE_PTS, radius=(A_S, B_S), speed_of_sound=C, mass_density=RHO, frequency=FS,
                           outward_normal_velocity=V0, specific_acoustic_impedance=z_free)
    f = ac.pulsating_sphere(SPHERE_PTS, radius=A_S, speed_of_sound=C, mass_density=RHO, frequency=FS,
                            outward_normal_velocity=V0)
    assert np.max(np.abs(s.acoustic_pressure - f.acoustic_pressure)) <= 1e-13 * np.max(np.abs(f.acoustic_pressure))
    assert np.max(np.abs(s.particle_velocity - f.particle_velocity)) <= 1e-13 * np.max(np.abs(f.particle_velocity))
    assert abs(s.specific_acoustic_impedance - f.specific_acoustic_impedance) <= 1e-13 * abs(f.specific_acoustic_impedance)


def test_truncation_report():
    s = ac.spherical_shell(SPHERE_PTS, radius=(A_S, B_S), speed_of_sound=C, mass_density=RHO, frequency=FS,
                           outward_normal_velocity=V0, specific_acoustic_impedance=Z0)
    f = ac.pulsating_sphere(SPHERE_PTS, radius=A_S, speed_of_sound=C, mass_density=RHO, frequency=FS,
                            outward_normal_velocity=V0)
    err = np.max(np.abs(s.acoustic_pressure - f.acoustic_pressure)) / np.max(np.abs(f.acoustic_pressure))
    print(f"\nplane-wave truncation at kb = {2 * math.pi * FS / C * B_S:.4f}: max |p_shell - p_free|/max |p| = {err:.6e}")
    assert err > 0


# ---- dispersion ---------------------------------------------------------------------------------------------------

def _element(order):
    """Reference element [0, 1] matrices (h = 1) by mpmath quadrature of the Lagrange shape functions."""
    if order == 1:
        n = [lambda s: 1 - s, lambda s: s]
        dn = [lambda s: -1, lambda s: 1]
    else:
        n = [lambda s: 2 * (s - mp.mpf(1) / 2) * (s - 1), lambda s: -4 * s * (s - 1),
             lambda s: 2 * s * (s - mp.mpf(1) / 2)]
        dn = [lambda s: 4 * s - 3, lambda s: 4 - 8 * s, lambda s: 4 * s - 1]
    m = len(n)
    ke, me = mp.matrix(m, m), mp.matrix(m, m)
    for a in range(m):
        for b in range(m):
            ke[a, b] = mp.quad(lambda s: dn[a](s) * dn[b](s), [0, 1])
            me[a, b] = mp.quad(lambda s: n[a](s) * n[b](s), [0, 1])
    return ke, me


with mp.workdps(50):   # built at import, before any test fixture runs
    ELEMENTS = {1: _element(1), 2: _element(2)}


def _bloch_x(order, theta):
    """Smallest generalized eigenvalue of the assembled periodic cell for phase theta, as kh (h = 1)."""
    ke, me = ELEMENTS[order]
    t = mp.matrix([[1], [mp.exp(I * theta)]]) if order == 1 else mp.matrix([[1, 0], [0, 1], [mp.exp(I * theta), 0]])
    kc, mc = t.H * ke * t, t.H * me * t
    if kc.rows == 1:
        return mp.sqrt(mp.re(kc[0, 0] / mc[0, 0]))
    a = mc[0, 0] * mc[1, 1] - mc[0, 1] * mc[1, 0]
    b = -(kc[0, 0] * mc[1, 1] + kc[1, 1] * mc[0, 0] - kc[0, 1] * mc[1, 0] - kc[1, 0] * mc[0, 1])
    c = kc[0, 0] * kc[1, 1] - kc[0, 1] * kc[1, 0]
    disc = mp.sqrt(b * b - 4 * a * c)
    return mp.sqrt(min(mp.re((-b - disc) / (2 * a)), mp.re((-b + disc) / (2 * a))))


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("kh", [1e-3, 1e-2, 0.1, 0.5, 1.0, 2.0, 3.0])
def test_dispersion_against_bloch(order, kh):
    h = 1e-3
    f = kh / h * C / (2 * math.pi)
    r = ac.discrete_dispersion(element_order=order, element_size=h, frequency=f, speed_of_sound=C, length=1.0)
    x = mp.mpf(r.acoustic_wavenumber) * h
    assert abs(x - kh) <= 1e-15 * kh
    theta = mp.findroot(lambda t: _bloch_x(order, t) - x, mp.mpf(r.discrete_wavenumber) * h)
    rel = (theta - x) / x
    assert abs(r.discrete_wavenumber * h - theta) <= mp.mpf("1e-13") * theta
    assert abs(r.relative_phase_error - rel) <= mp.mpf("1e-13") * abs(rel)
    if order == 1:
        want = mp.acos((1 - x ** 2 / 3) / (1 + x ** 2 / 6))
        assert abs(theta - want) <= mp.mpf("1e-40") * want
    assert r.accumulated_phase_error == pytest.approx(abs(r.relative_phase_error) * r.acoustic_wavenumber,
                                                      rel=1e-13, abs=0)


@pytest.mark.parametrize("order", [1, 2])
def test_leading_term(order):
    cp = {1: 1 / 24, 2: 1 / 1440}[order]
    devs = []
    for kh in (1e-2, 5e-3):
        h = 1e-3
        f = kh / h * C / (2 * math.pi)
        args = dict(element_order=order, element_size=h, frequency=f, speed_of_sound=C, length=2.0)
        r = ac.discrete_dispersion(**args)
        lead = ac.leading_phase_error(**args)
        x = r.acoustic_wavenumber * h
        assert lead.relative_phase_error == pytest.approx(-cp * x ** (2 * order), rel=1e-15, abs=0)
        assert lead.accumulated_phase_error == pytest.approx(cp * r.acoustic_wavenumber * 2.0 * x ** (2 * order),
                                                             rel=1e-15, abs=0)
        devs.append(abs(r.relative_phase_error / lead.relative_phase_error - 1))
        print(f"\nP{order} kh = {kh}: ratio - 1 = {devs[-1]:.6e}")
    assert devs[0] <= 1e-3
    assert 3.5 <= devs[0] / devs[1] <= 4.5


# ---- refusals -----------------------------------------------------------------------------------------------------

TUBE = dict(length=LT, speed_of_sound=C, mass_density=RHO, frequency=FT, outward_normal_velocity=V0,
            specific_acoustic_impedance=Z0)
SPH = dict(radius=A_S, speed_of_sound=C, mass_density=RHO, frequency=FS, outward_normal_velocity=V0)
SHELL = dict(SPH, radius=(A_S, B_S), specific_acoustic_impedance=Z0)
DISP = dict(element_order=1, element_size=1e-3, frequency=1000.0, speed_of_sound=C, length=1.0)


@pytest.mark.parametrize("call", [
    lambda: ac.rigid_box_modes(length=(1.0, 0.0, 1.0), speed_of_sound=C, frequency_limit=100.0),
    lambda: ac.rigid_box_modes(length=(1.0, 1.0), speed_of_sound=C, frequency_limit=100.0),
    lambda: ac.rigid_box_modes(length=BOX, speed_of_sound=-C, frequency_limit=100.0),
    lambda: ac.rigid_box_modes(length=BOX, speed_of_sound=C, frequency_limit=float("nan")),
    lambda: ac.rigid_box_modes(length=BOX, speed_of_sound=C, frequency_limit=1e5),
    lambda: ac.tube([0.0], **dict(TUBE, specific_acoustic_impedance=-1.0 + 2j)),
    lambda: ac.tube([0.9], **TUBE),
    lambda: ac.tube([0.0], **dict(TUBE, mass_density=0.0)),
    lambda: ac.tube([0.0], **dict(TUBE, frequency=True)),
    lambda: ac.tube([0.0], **dict(TUBE, outward_normal_velocity=float("inf"))),
    lambda: ac.tube([0.0], **dict(TUBE, specific_acoustic_impedance=0.0, frequency=C / (4 * LT))),
    lambda: ac.pulsating_sphere([[0.01, 0.0, 0.0]], **SPH),
    lambda: ac.pulsating_sphere([[0.1, 0.0]], **SPH),
    lambda: ac.spherical_shell([[0.1, 0.0, 0.0]], **dict(SHELL, radius=(B_S, A_S))),
    lambda: ac.spherical_shell([[0.5, 0.0, 0.0]], **SHELL),
    lambda: ac.spherical_shell([[0.1, 0.0, 0.0]], **dict(SHELL, specific_acoustic_impedance=complex("nan"))),
    lambda: ac.discrete_dispersion(**dict(DISP, element_order=3)),
    lambda: ac.discrete_dispersion(**dict(DISP, element_order=True)),
    lambda: ac.discrete_dispersion(**dict(DISP, element_size=0.0)),
    lambda: ac.discrete_dispersion(**dict(DISP, frequency=4 * C / (2 * math.pi * 1e-3))),
    lambda: ac.discrete_dispersion(**dict(DISP, element_order=2, frequency=3.3 * C / (2 * math.pi * 1e-3))),
    lambda: ac.leading_phase_error(**dict(DISP, length=-1.0)),
])
def test_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: ac.rigid_box_modes(length=("1 m", 1.0, 1.0), speed_of_sound=C, frequency_limit=100.0),
    lambda: ac.tube([0.0], **dict(TUBE, speed_of_sound="343 m/s")),
    lambda: ac.pulsating_sphere([[0.1, 0.0, 0.0]], **dict(SPH, radius="5 cm")),
    lambda: ac.spherical_shell([[0.1, 0.0, 0.0]], **dict(SHELL, specific_acoustic_impedance="413 Pa s/m")),
    lambda: ac.discrete_dispersion(**dict(DISP, element_size="1 mm")),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()
