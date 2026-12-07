# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.magnetostatics_magnets: forces and torques by two paths (Maxwell stress on two contours, virtual work),
Maxwell's equations and interfaces by finite differences, energies by quadrature, limits.

Pre-registered (HQ work/openphysics-galerkin-magnetostatics.md, 2026-12-08 00:10 UTC): stress-tensor forces and
torques within 1e-8 of the closed forms on each of two contours (estimated roundoff 1e-15..1e-14); virtual work by
fourth-order central differences (step 1e-4 L) within 1e-6 (estimated 1e-11); FD equations and interfaces 1e-6.
"""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import mu_0

from refsol import magnetostatics as ms
from refsol import magnetostatics_magnets as mm


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12): purely relative unless abs is given."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)


MM = 1e-3
WIRES = dict(position=[[1.5 * MM, 0.0], [-1.5 * MM, 0.0]], current=[10.0, -10.0], radius=(0.5 * MM, 15 * MM))


def _stress_2d(field, centre, rad, n=512, torque=False):
    """Force (and torque about the centre) per metre from the vacuum Maxwell stress on a circle (trapezoid)."""
    th = 2 * np.pi * np.arange(n) / n
    nrm = np.column_stack([np.cos(th), np.sin(th)])
    pts = np.asarray(centre) + rad * nrm
    b = field(pts)
    bn = np.sum(b * nrm, axis=1)
    b2 = np.sum(b * b, axis=1)
    t = (b * bn[:, None] - 0.5 * b2[:, None] * nrm) / mu_0          # T . n
    dl = 2 * np.pi * rad / n
    f = np.sum(t, axis=0) * dl
    if not torque:
        return f
    arm = pts - np.asarray(centre)
    return f, np.sum(arm[:, 0] * t[:, 1] - arm[:, 1] * t[:, 0]) * dl


def _d4(fn, x, h):
    return (fn(x - 2 * h) - 8 * fn(x - h) + 8 * fn(x + h) - fn(x + 2 * h)) / (12 * h)


# ---- F1: two wires in the flux-wall circle (A's case) ----------------------------------------------------------

def test_f1_force_by_stress_and_virtual_work():
    f = mm.wire_forces(**WIRES)
    fld = lambda p: mm.wire_fields(p, **WIRES).magnetic_flux_density
    for rad in (0.7 * MM, 1.2 * MM):        # around wire 1 only (its disc r0 = 0.5, the other wire at 3 mm)
        np.testing.assert_allclose(_stress_2d(fld, [1.5 * MM, 0.0], rad), f[0], rtol=1e-8, atol=1e-8 * abs(f[0, 0]))
    # coenergy at fixed currents: F_x = +dW'/dx1
    from refsol.magnetostatics_magnets import _wire_coenergy
    p0 = np.array(WIRES["position"])
    i = np.array(WIRES["current"])

    def w(x):
        p = p0.copy()
        p[0, 0] = x
        return _wire_coenergy(p, i, 0.5 * MM, 15 * MM)
    assert _d4(w, 1.5 * MM, 1e-4 * MM) == _approx(f[0, 0], rel=1e-6)
    # symmetric pair, opposite currents: repulsion, equal and opposite; slightly below the free-space pair
    assert f[0, 0] > 0 and f[0] == _approx(-f[1], rel=1e-14, abs=1e-14 * abs(f[0, 0]))
    free = mu_0 * 100 / (2 * np.pi * 3 * MM)
    assert 0.9 * free < f[0, 0] < free


def test_f1_fields_equations_wall_and_conductor():
    fld = lambda p: mm.wire_fields(p, **WIRES)
    th = np.linspace(0, 2 * np.pi, 13)
    wall = fld(15 * MM * np.column_stack([np.cos(th), np.sin(th)]))
    assert np.abs(wall.magnetic_vector_potential).max() <= 1e-14 * np.abs(fld(np.array([[1.5 * MM, 0.0]])).magnetic_vector_potential).max()
    h = 1e-4 * MM
    for q in ([1.7 * MM, 0.1 * MM], [5 * MM, 3 * MM], [-1.5 * MM, 0.3 * MM], [1.4 * MM, -0.2 * MM]):
        q = np.array(q)
        pot = lambda s, j: fld((q + s * np.eye(2)[j])[None, :]).magnetic_vector_potential[0]
        ax, ay = _d4(lambda s: pot(s, 0), 0.0, h), _d4(lambda s: pot(s, 1), 0.0, h)
        b = fld(q[None, :]).magnetic_flux_density[0]
        np.testing.assert_allclose([ay, -ax], b, rtol=1e-7, atol=1e-7 * np.abs(b).max())
        hy = lambda s: fld((q + s * np.eye(2)[0])[None, :]).magnetic_field[0, 1]
        hx = lambda s: fld((q + s * np.eye(2)[1])[None, :]).magnetic_field[0, 0]
        j = fld(q[None, :]).current_density[0]
        scale = 10.0 / (np.pi * (0.5 * MM) ** 2)
        assert abs(_d4(hy, 0.0, h) - _d4(hx, 0.0, h) - j) <= 1e-6 * scale
    # conductor surface: B continuous
    n = np.array([0.6, 0.8])
    lo, hi = fld(np.array([[1.5 * MM, 0] + 0.5 * MM * (1 - 1e-12) * n])), fld(np.array([[1.5 * MM, 0] + 0.5 * MM * (1 + 1e-12) * n]))
    np.testing.assert_allclose(lo.magnetic_flux_density, hi.magnetic_flux_density, rtol=1e-9)


# ---- F1': line current near a permeable cylinder -------------------------------------------------------------------

@pytest.mark.parametrize("mu_r", [1.0, 5.0, 1000.0])
def test_f1prime_permeable_cylinder(mu_r):
    kw = dict(position=(3 * MM, 1 * MM), current=7.0, radius=2 * MM, relative_permeability=mu_r)
    f = mm.wire_near_cylinder_force(**kw)
    fld = lambda p: mm.wire_near_cylinder_fields(p, **kw)
    if mu_r == 1.0:
        assert np.all(f == 0)
        return
    for rad in (0.3 * MM, 0.8 * MM):
        np.testing.assert_allclose(_stress_2d(lambda p: fld(p).magnetic_flux_density, kw["position"], rad), f,
                                   rtol=1e-8, atol=1e-8 * np.abs(f).max())
    # attraction toward the cylinder
    assert f @ np.array(kw["position"]) < 0
    # interfaces on r = a: A, B_n, H_t continuous
    for th in (0.2, 1.9, 4.0):
        n = np.array([np.cos(th), np.sin(th)])
        lo, hi = fld((2 * MM * (1 - 1e-12) * n)[None, :]), fld((2 * MM * (1 + 1e-12) * n)[None, :])
        assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-9)
        assert lo.magnetic_flux_density[0] @ n == _approx(hi.magnetic_flux_density[0] @ n, rel=1e-8,
                                                           abs=1e-10 * np.abs(hi.magnetic_flux_density).max())
        t = np.array([-n[1], n[0]])
        assert lo.magnetic_field[0] @ t == _approx(hi.magnetic_field[0] @ t, rel=1e-8,
                                                   abs=1e-10 * np.abs(hi.magnetic_field).max())
    # coenergy path: W' = 1/2 I A_images(p) at fixed current, F = +grad W'
    from refsol.magnetostatics_magnets import _line
    p0 = np.array(kw["position"])
    kappa = (mu_r - 1) / (mu_r + 1)

    def w(p):
        d = np.hypot(*p)
        a_img = _line(p[None, :], np.array([4 * MM ** 2 * p / d ** 2, [0.0, 0.0]]), 7.0 * np.array([kappa, -kappa]))[0][0]
        return 0.5 * 7.0 * a_img
    grad = [_d4(lambda s: w(p0 + s * np.eye(2)[j]), 0.0, 1e-4 * MM) for j in range(2)]
    np.testing.assert_allclose(grad, f, rtol=1e-6)


# ---- F2, T1: magnet cylinder ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("mu_rec", [1.0, 1.05])
def test_f2_fields_interfaces_and_energy(mu_rec):
    kw = dict(radius=2 * MM, remanent_flux_density=(1.2, 0.0), recoil_relative_permeability=mu_rec)
    fld = lambda p: mm.magnet_cylinder_fields(p, **kw)
    m = mm.magnet_cylinder_response(**kw).magnetic_dipole_moment_per_depth
    assert m == _approx(np.array([2 * np.pi * (2 * MM) ** 2 * 1.2 / (mu_0 * (1 + mu_rec)), 0.0]), rel=1e-14)
    # isolated magnet: no force, no torque
    f, tq = _stress_2d(lambda p: fld(p).magnetic_flux_density, [0, 0], 3 * MM, torque=True)
    assert np.abs(f).max() <= 1e-10 * np.abs(fld(np.array([[3 * MM, 0]])).magnetic_flux_density).max() ** 2 / mu_0 * MM
    for th in (0.3, 2.2, 5.0):
        n = np.array([np.cos(th), np.sin(th)])
        lo, hi = fld((2 * MM * (1 - 1e-12) * n)[None, :]), fld((2 * MM * (1 + 1e-12) * n)[None, :])
        assert lo.magnetic_flux_density[0] @ n == _approx(hi.magnetic_flux_density[0] @ n, rel=1e-8, abs=1e-10)
        t = np.array([-n[1], n[0]])
        assert lo.magnetic_field[0] @ t == _approx(hi.magnetic_field[0] @ t, rel=1e-8, abs=1e-3)
        assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-9, abs=1e-15)
    # B = curl A outside and inside; div B = 0, curl H = 0 outside
    h = 1e-4 * MM
    for q in ([0.5 * MM, 0.3 * MM], [3 * MM, -1 * MM], [-5 * MM, 4 * MM]):
        q = np.array(q)
        comp = lambda s, j, attr, c: getattr(fld((q + s * np.eye(2)[j])[None, :]), attr)[0] if c is None \
            else getattr(fld((q + s * np.eye(2)[j])[None, :]), attr)[0, c]
        b = fld(q[None, :]).magnetic_flux_density[0]
        np.testing.assert_allclose([_d4(lambda s: comp(s, 1, "magnetic_vector_potential", None), 0, h),
                                    -_d4(lambda s: comp(s, 0, "magnetic_vector_potential", None), 0, h)], b,
                                   rtol=1e-7, atol=1e-7 * np.abs(b).max())
        div = _d4(lambda s: comp(s, 0, "magnetic_flux_density", 0), 0, h) + _d4(
            lambda s: comp(s, 1, "magnetic_flux_density", 1), 0, h)
        assert abs(div) <= 1e-6 * np.abs(b).max() / MM
    # energy within R = 15 mm ("open"): closed form vs quadrature of 1/2 nu |B - B_r|^2
    big_r = 15 * MM
    nu_in = 1 / (mu_0 * mu_rec)

    def dens(r, t):
        p = np.array([[r * np.cos(t), r * np.sin(t)]])
        g = fld(p)
        if r < 2 * MM:
            d = g.magnetic_flux_density[0] - np.array([1.2, 0.0])
            return 0.5 * nu_in * (d @ d) * r
        return 0.5 / mu_0 * (g.magnetic_flux_density[0] @ g.magnetic_flux_density[0]) * r
    w = sum(integrate.dblquad(lambda t, r: dens(r, t), lo, hi, 0, 2 * np.pi, epsabs=0, epsrel=1e-11)[0]
            for lo, hi in ((0, 2 * MM), (2 * MM, big_r)))
    assert mm.magnet_cylinder_energy(position=(2 * MM, big_r), remanent_flux_density=(1.2, 0.0),
                                     recoil_relative_permeability=mu_rec) == _approx(w, rel=1e-9)


@pytest.mark.parametrize("kind", ["flux_wall", "natural"])
def test_energy_boundaries_satisfy_their_conditions(kind):
    from refsol.magnetostatics_magnets import _shell
    for n in (2, 3):
        a, big_r, br, mu_rec = 2 * MM, 15 * MM, 1.2, 1.05
        h_in, c, d, w = _shell(n, a, big_r, br, mu_rec, kind)
        phi = lambda rho: -c * rho + d * rho ** (1 - n)
        dphi = lambda rho: -c - (n - 1) * d * rho ** (-n)
        if kind == "flux_wall":
            assert abs(dphi(big_r)) <= 1e-12 * abs(dphi(a))
        else:
            assert abs(phi(big_r)) <= 1e-12 * abs(phi(a))
        assert -h_in * a == _approx(phi(a), rel=1e-12)
        assert mu_0 * mu_rec * h_in + br == _approx(-mu_0 * dphi(a), rel=1e-12)
        # the shell energy by quadrature of the mode
        if n == 2:
            dens = lambda rho: np.pi * (dphi(rho) ** 2 + phi(rho) ** 2 / rho ** 2) * rho
            v_in = np.pi * a * a
        else:
            dens = lambda rho: np.pi * (4 / 3 * dphi(rho) ** 2 + 8 / 3 * phi(rho) ** 2 / rho ** 2) * rho ** 2
            v_in = 4 * np.pi * a ** 3 / 3
        shell = integrate.quad(dens, a, big_r, epsabs=0, epsrel=1e-13)[0]
        assert w == _approx(0.5 * mu_0 * mu_rec * h_in ** 2 * v_in + 0.5 * mu_0 * shell, rel=1e-11)
        # R -> infinity: every boundary gives the open energy
        far = _shell(n, a, 1e4 * a, br, mu_rec, kind)[3]
        assert far == _approx(_shell(n, a, 1e4 * a, br, mu_rec, "open")[3], rel=1e-6)


@pytest.mark.parametrize("mu_rec", [1.0, 1.05])
def test_t1_torque_by_stress_and_energy(mu_rec):
    kw = dict(radius=2 * MM, remanent_flux_density=(1.2, 0.0), recoil_relative_permeability=mu_rec,
              magnetic_flux_density=(0.0, 0.1))
    r = mm.magnet_cylinder_response(**kw)
    fld = lambda p: mm.magnet_cylinder_fields(p, **kw).magnetic_flux_density
    for rad in (2.5 * MM, 6 * MM):
        f, tq = _stress_2d(fld, [0, 0], rad, torque=True)
        assert tq == _approx(r.moment_per_depth, rel=1e-8)
        assert np.abs(f).max() <= 1e-8 * abs(r.moment_per_depth) / MM
    # rigid (mu_rec = 1): W(theta) = -m(theta) . B0, T = -dW/dtheta
    if mu_rec == 1.0:
        m0 = np.pi * (2 * MM) ** 2 * 1.2 / mu_0
        w = lambda t: -m0 * (np.cos(t) * 0.0 + np.sin(t) * 0.1)
        assert -_d4(w, 0.0, 1e-4) == _approx(r.moment_per_depth, rel=1e-6)
        assert r.moment_per_depth == _approx(m0 * 0.1, rel=1e-14)


# ---- F3: magnet cylinder above iron ----------------------------------------------------------------------------------

F3 = dict(radius=2 * MM, remanent_flux_density=(0.0, 1.2), position=4 * MM)


def test_f3_force_by_stress_and_energy():
    f = mm.magnet_cylinder_above_iron_force(**F3)
    m = np.pi * (2 * MM) ** 2 * 1.2 / mu_0
    assert f == _approx(np.array([0.0, -mu_0 * m * m / (np.pi * (8 * MM) ** 3)]), rel=1e-12,
                        abs=1e-14 * abs(f[1]))
    fld = lambda p: mm.magnet_cylinder_above_iron_fields(p, **F3).magnetic_flux_density
    for rad in (2.5 * MM, 3.5 * MM):
        np.testing.assert_allclose(_stress_2d(fld, [0, 4 * MM], rad), f, rtol=1e-8, atol=1e-8 * abs(f[1]))
    # energy: W(h) = const - 1/2 m . B_img(centre); F_y = -dW/dh
    from refsol.magnetostatics_magnets import _dipole2
    mv = np.array([0.0, m])

    def w(h):
        return -0.5 * mv @ _dipole2(np.array([[0.0, h]]), mv, np.array([0.0, -h]))[1][0]
    assert -_d4(w, 4 * MM, 1e-4 * MM) == _approx(f[1], rel=1e-6)


def test_f3_energy_cross_term_by_quadrature():
    # the h-dependent energy is the cross term int_{y>0} mu0 H_self . H_img, which must equal -1/2 m . B_img(centre)
    from refsol.magnetostatics_magnets import _dipole2
    a, h = 2 * MM, 4 * MM
    m = np.pi * a * a * 1.2 / mu_0
    mv = np.array([0.0, m])
    h_in = np.array([0.0, -1.2 / (2 * mu_0)])

    def cross(rho, t):
        p = np.array([[rho * np.cos(t), h + rho * np.sin(t)]])
        b_img = _dipole2(p, mv, np.array([0.0, -h]))[1][0]
        if rho < a:
            hs = h_in
        else:
            hs = _dipole2(p, mv, np.array([0.0, h]))[1][0] / mu_0
        return mu_0 * (hs @ b_img / mu_0) * rho

    def t_lo(rho):
        return -np.pi / 2 if rho <= h else -np.arcsin(h / rho)
    ref = -0.5 * mv @ _dipole2(np.array([[0.0, h]]), mv, np.array([0.0, -h]))[1][0]
    tol = 1e-12 * abs(ref) / a           # inner integrals are per metre of rho: scale |ref|/a
    total = integrate.dblquad(lambda t, rho: cross(rho, t), 0, a, -np.pi, np.pi, epsabs=tol, epsrel=1e-11)[0]
    total += integrate.dblquad(lambda t, rho: cross(rho, t), a, h, -np.pi, np.pi, epsabs=tol, epsrel=1e-11)[0]
    # beyond rho = h the half-plane keeps the angles with y > 0
    # rho = h/u maps [h, inf) to (0, 1]: d rho = h du/u^2
    total += integrate.dblquad(lambda t, u: cross(h / u, t) * h / u ** 2, 1e-12, 1.0, lambda u: t_lo(h / u),
                               lambda u: np.pi - t_lo(h / u), epsabs=tol, epsrel=1e-11)[0]
    assert total == _approx(ref, rel=1e-8)


def test_f3_iron_boundary_and_refusal():
    fld = mm.magnet_cylinder_above_iron_fields(np.array([[x, 0.0] for x in (-5 * MM, 0.0, 1 * MM, 7 * MM)]), **F3)
    assert np.abs(fld.magnetic_field[:, 0]).max() <= 1e-12 * np.abs(fld.magnetic_field[:, 1]).max()   # H_t = 0
    with pytest.raises(ValueError):
        mm.magnet_cylinder_above_iron_force(**F3, recoil_relative_permeability=1.05)


# ---- A1, A2: sphere -------------------------------------------------------------------------------------------------

def test_a1_sphere_fields_and_energy():
    kw = dict(radius=2 * MM, remanent_flux_density=1.2)
    fld = lambda p: mm.magnet_sphere_fields(p, **kw)
    # B = curl(A_phi e_phi): B_r = -dA/dz, B_z = (1/r) d(r A)/dr; interfaces on the sphere
    h = 1e-4 * MM
    for q in ([0.5 * MM, 0.4 * MM], [3 * MM, 1 * MM], [1 * MM, -4 * MM]):
        r, z = q
        a_f = lambda rr, zz: fld(np.array([[rr, zz]])).magnetic_vector_potential[0]
        b = fld(np.array([q])).magnetic_flux_density[0]
        br_fd = -_d4(lambda s: a_f(r, z + s), 0, h)
        bz_fd = _d4(lambda s: (r + s) * a_f(r + s, z), 0, h) / r
        np.testing.assert_allclose([br_fd, bz_fd], b, rtol=1e-7, atol=1e-7 * np.abs(b).max())
    for th in (0.3, 1.2, 2.5):
        n = np.array([np.sin(th), np.cos(th)])
        lo, hi = fld((2 * MM * (1 - 1e-12) * n)[None, :]), fld((2 * MM * (1 + 1e-12) * n)[None, :])
        assert lo.magnetic_flux_density[0] @ n == _approx(hi.magnetic_flux_density[0] @ n, rel=1e-8, abs=1e-10)
        t = np.array([n[1], -n[0]])
        assert lo.magnetic_field[0] @ t == _approx(hi.magnetic_field[0] @ t, rel=1e-8, abs=1e-3)
    m = 4 * np.pi * (2 * MM) ** 3 * 1.2 / (3 * mu_0)
    big_r = 15 * MM

    def dens(rho, th):
        p = np.array([[rho * np.sin(th), rho * np.cos(th)]])
        b = fld(p).magnetic_flux_density[0]
        d = b - np.array([0.0, 1.2]) if rho < 2 * MM else b
        return 0.5 / mu_0 * (d @ d) * 2 * np.pi * rho ** 2 * np.sin(th)
    w = sum(integrate.dblquad(lambda th, rho: dens(rho, th), lo, hi, 0, np.pi, epsabs=0, epsrel=1e-11)[0]
            for lo, hi in ((0, 2 * MM), (2 * MM, big_r)))
    assert mm.magnet_sphere_energy(position=(2 * MM, big_r), remanent_flux_density=1.2) == _approx(w, rel=1e-9)
    assert m == _approx(4 * np.pi * (2 * MM) ** 3 * 1.2 / (mu_0 * 3), rel=1e-15)


def test_a2_sphere_above_iron():
    f = mm.magnet_sphere_above_iron_force(radius=2 * MM, remanent_flux_density=1.2, position=4 * MM)
    m = 4 * np.pi * (2 * MM) ** 3 * 1.2 / (3 * mu_0)
    assert f == _approx(-3 * mu_0 * m * m / (2 * np.pi * (8 * MM) ** 4), rel=1e-14)
    # stress path: the sphere's own dipole + the image dipole at (0, -h), integrated on two spheres around (0, h)
    h = 4 * MM

    def field(p):            # p (Q,2) as (r, z)
        own = mm.magnet_sphere_fields(p - np.array([0.0, h]), radius=2 * MM, remanent_flux_density=1.2)
        img = mm.magnet_sphere_fields(p + np.array([0.0, h]), radius=2 * MM, remanent_flux_density=1.2)
        return own.magnetic_flux_density + img.magnetic_flux_density

    for rad in (2.5 * MM, 3.5 * MM):
        def fz(th):
            n = np.array([np.sin(th), np.cos(th)])
            p = np.array([[rad * n[0], h + rad * n[1]]])
            b = field(p)[0]
            tz = (b[1] * (b @ n) - 0.5 * (b @ b) * n[1]) / mu_0
            return tz * 2 * np.pi * rad * np.sin(th) * rad
        assert integrate.quad(fz, 0, np.pi, epsabs=0, epsrel=1e-12, limit=200)[0] == _approx(f, rel=1e-8)
    # energy path: W(h) = const - 1/2 m B_img,z(centre), B_img,z = mu0 2 m/(4 pi (2h)^3)
    w = lambda hh: -0.5 * m * mu_0 * 2 * m / (4 * np.pi * (2 * hh) ** 3)
    assert -_d4(w, h, 1e-4 * MM) == _approx(f, rel=1e-6)
    with pytest.raises(ValueError):
        mm.magnet_sphere_above_iron_force(radius=2 * MM, remanent_flux_density=1.2, position=4 * MM,
                                          recoil_relative_permeability=1.05)


# ---- limits and refusals ---------------------------------------------------------------------------------------------

def test_limits():
    kw = dict(position=(3 * MM, 0.0), current=5.0, radius=2 * MM)
    small = mm.wire_near_cylinder_force(**kw, relative_permeability=1 + 1e-9)
    big = mm.wire_near_cylinder_force(**kw, relative_permeability=1e12)
    assert np.abs(small).max() <= 1e-8 * np.abs(big).max()
    # mu_r -> infinity: kappa -> 1, the full image of a superconductor's opposite (attraction)
    p, a = 3 * MM, 2 * MM
    full = -mu_0 * 25 / (2 * np.pi) * (1 / (p - a * a / p) - 1 / p)
    assert big[0] == _approx(full, rel=1e-11)
    # far wire: force falls as 1/d^3
    f1 = mm.wire_near_cylinder_force(position=(100 * MM, 0.0), current=5.0, radius=2 * MM, relative_permeability=3.0)
    f2 = mm.wire_near_cylinder_force(position=(200 * MM, 0.0), current=5.0, radius=2 * MM, relative_permeability=3.0)
    assert f1[0] / f2[0] == _approx(8.0, rel=1e-3)
    # B_r -> 0: no field
    z = mm.magnet_cylinder_fields(np.array([[3 * MM, 0.0]]), radius=2 * MM, remanent_flux_density=(0.0, 0.0))
    assert np.all(z.magnetic_flux_density == 0)


@pytest.mark.parametrize("call", [
    lambda: mm.wire_forces(position=[["1 mm", 0.0]], current=[1.0], radius=(0.5 * MM, 15 * MM)),
    lambda: mm.magnet_cylinder_response(radius=2 * MM, remanent_flux_density=("1.2 T", 0.0)),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: mm.wire_forces(position=[[14.8 * MM, 0.0]], current=[1.0], radius=(0.5 * MM, 15 * MM)),
    lambda: mm.wire_forces(position=[[0.0, 0.0], [0.8 * MM, 0.0]], current=[1.0, 1.0], radius=(0.5 * MM, 15 * MM)),
    lambda: mm.wire_near_cylinder_force(position=(1 * MM, 0.0), current=1.0, radius=2 * MM, relative_permeability=3.0),
    lambda: mm.wire_near_cylinder_force(position=(3 * MM, 0.0), current=1.0, radius=2 * MM, relative_permeability=0.0),
    lambda: mm.magnet_cylinder_response(radius=2 * MM, remanent_flux_density=(1.2, 0.0), recoil_relative_permeability=-1.0),
    lambda: mm.magnet_cylinder_energy(position=(2 * MM, 1 * MM), remanent_flux_density=(1.2, 0.0)),
    lambda: mm.magnet_cylinder_energy(position=(2 * MM, 15 * MM), remanent_flux_density=(1.2, 0.0), kind="closed"),
    lambda: mm.magnet_cylinder_above_iron_force(radius=2 * MM, remanent_flux_density=(0.0, 1.2), position=1 * MM),
    lambda: mm.magnet_sphere_above_iron_force(radius=2 * MM, remanent_flux_density=1.2, position=4 * MM,
                                              recoil_relative_permeability=2.0),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
