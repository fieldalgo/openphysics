# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.magnetostatics against its governing equations, interfaces, boundaries and energies.

Each closed form is checked without the solver it will grade: the PDE by central finite
differences of the returned A, B = curl A by finite differences, A and tangential H continuous
at material interfaces, the boundary conditions of the pre-registered case, and the stored
energy by independent scipy.integrate quadrature of B^2/(2 mu) and of 1/2 A J.
"""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import mu_0

from refsol import magnetostatics as ms


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12), which would swamp small SI values such as
    inductances in H: with no ``abs`` the comparison is purely relative (rel 1e-6 if none is given)."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)

MM = 1e-3
I0 = 2.5


def _a(fn, x, y, **kw):
    return fn(np.array([[x, y]]), **kw).magnetic_vector_potential[0]


def _d1(f, h):
    """Fourth-order central first and second derivatives of f(t) at t = 0."""
    m2, m1, c, p1, p2 = (f(k * h) for k in (-2, -1, 0, 1, 2))
    return (m2 - 8 * m1 + 8 * p1 - p2) / (12 * h), (-m2 + 16 * m1 - 30 * c + 16 * p1 - p2) / (12 * h ** 2), c


def _fd_planar(fn, x, y, h, **kw):
    """Laplacian and curl of A_z at (x, y) by fourth-order central differences."""
    ax, axx, _ = _d1(lambda t: _a(fn, x + t, y, **kw), h)
    ay, ayy, _ = _d1(lambda t: _a(fn, x, y + t, **kw), h)
    return axx + ayy, np.array([ay, -ax])


def _fd_axisymmetric(fn, r, z, h, **kw):
    """mu J_phi and B = curl(A e_phi) at (r, z) by fourth-order central differences."""
    ar, arr, c = _d1(lambda t: _a(fn, r + t, z, **kw), h)
    az, azz, _ = _d1(lambda t: _a(fn, r, z + t, **kw), h)
    return -(arr + ar / r - c / r ** 2 + azz), np.array([-az, c / r + ar])


def _check_planar_pde(fn, pts, h, rtol, **kw):
    f = fn(np.asarray(pts), **kw)
    for k, (x, y) in enumerate(pts):
        lap, curl = _fd_planar(fn, x, y, h, **kw)
        mu = mu_0 * f.relative_permeability[k]
        scale_j = max(abs(f.current_density).max(), 1e-300)
        assert abs(-lap / mu - f.current_density[k]) <= rtol * scale_j + 1e-6 * scale_j
        scale_b = np.abs(f.magnetic_flux_density).max()
        np.testing.assert_allclose(curl, f.magnetic_flux_density[k], atol=rtol * scale_b)
        np.testing.assert_allclose(f.magnetic_field[k], f.magnetic_flux_density[k] / mu, rtol=1e-14)


def _check_axisymmetric_pde(fn, pts, h, rtol, scale_j=None, **kw):
    f = fn(np.asarray(pts), **kw)
    scale_b = np.abs(f.magnetic_flux_density).max()
    scale_j = scale_j if scale_j is not None else np.abs(f.current_density).max()
    for k, (r, z) in enumerate(pts):
        mu_j, b = _fd_axisymmetric(fn, r, z, h, **kw)
        mu = mu_0 * f.relative_permeability[k]
        assert abs(mu_j / mu - f.current_density[k]) <= rtol * scale_j
        np.testing.assert_allclose(b, f.magnetic_flux_density[k], atol=rtol * scale_b)
        np.testing.assert_allclose(f.magnetic_field[k], f.magnetic_flux_density[k] / mu, rtol=1e-14)


def _radial(fn, r, **kw):
    """Fields of a radially symmetric planar case at radius r along a 30-degree ray."""
    c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
    return fn(np.array([[r * c, r * s]]), **kw)


def _bphi(f):
    c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
    return f.magnetic_flux_density[0] @ np.array([-s, c])


# ---- P1 ---------------------------------------------------------------------------------------------------------

P1 = [(1.0, 1.0), (50.0, 1.0)]


@pytest.mark.parametrize("mu_r", P1)
def test_p1_pde_curl_and_boundary(mu_r):
    kw = dict(position=(1 * MM, 3 * MM), current=I0, relative_permeability=mu_r)
    pts = [(0.3 * MM, 0.4 * MM), (-0.5 * MM, 0.1 * MM), (1.5 * MM, 0.7 * MM), (-1.2 * MM, -2.0 * MM)]
    _check_planar_pde(ms.coax_fields, pts, 1e-3 * MM, 1e-5, **kw)
    edge = ms.coax_fields(3 * MM * np.array([[1.0, 0.0], [0.0, 1.0], [-0.6, -0.8]]), **kw)
    np.testing.assert_allclose(edge.magnetic_vector_potential, 0.0, atol=1e-22)
    # the current through the conductor is I
    tot = integrate.quad(lambda r: _radial(ms.coax_fields, r, **kw).current_density[0] * 2 * np.pi * r, 0, 1 * MM)[0]
    assert tot == _approx(I0, rel=1e-12)


@pytest.mark.parametrize("mu_r", P1)
def test_p1_interface_continuity(mu_r):
    kw = dict(position=(1 * MM, 3 * MM), current=I0, relative_permeability=mu_r)
    lo, hi = _radial(ms.coax_fields, MM * (1 - 1e-12), **kw), _radial(ms.coax_fields, MM * (1 + 1e-12), **kw)
    assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-10)
    h = lambda f: _bphi(f) / (mu_0 * f.relative_permeability[0])    # tangential H = H_phi
    assert h(lo) == _approx(h(hi), rel=1e-10)
    # Ampere: H_phi 2 pi r = I outside the conductor
    assert h(hi) * 2 * np.pi * MM == _approx(I0, rel=1e-10)


@pytest.mark.parametrize("mu_r", P1)
def test_p1_energy_by_quadrature_and_inductance_rederived(mu_r):
    a, b = 1 * MM, 3 * MM
    kw = dict(position=(a, b), current=I0, relative_permeability=mu_r)

    def b2(r):
        f = _radial(ms.coax_fields, r, **kw)
        return _bphi(f) ** 2 / (2 * mu_0 * f.relative_permeability[0]) * 2 * np.pi * r

    def aj(r):
        f = _radial(ms.coax_fields, r, **kw)
        return 0.5 * f.magnetic_vector_potential[0] * f.current_density[0] * 2 * np.pi * r

    w_b = integrate.quad(b2, 0, a, epsabs=0, epsrel=1e-13)[0] + integrate.quad(b2, a, b, epsabs=0, epsrel=1e-13)[0]
    w_aj = integrate.quad(aj, 0, a, epsabs=0, epsrel=1e-13)[0]
    w = ms.coax_energy_per_depth(**kw)
    assert w_b == _approx(w, rel=1e-11)
    assert w_aj == _approx(w, rel=1e-11)
    # L' re-derived from the field energy: L' = 2 W' / I^2 against the closed form
    mu_c, mu_d = mu_r
    assert 2 * w_b / I0 ** 2 == _approx(mu_0 / (2 * np.pi) * (mu_c / 4 + mu_d * np.log(b / a)), rel=1e-11)
    assert ms.coax_inductance_per_depth(position=(a, b), relative_permeability=mu_r) == _approx(
        2 * w_b / I0 ** 2, rel=1e-11)


def test_p1_cartesian_quadrature():
    # independent 2D check of the coax energy in Cartesian coordinates over the r <= b disc
    a, b = 1 * MM, 3 * MM
    kw = dict(position=(a, b), current=I0, relative_permeability=(50.0, 1.0))

    def dens(y, x):
        f = ms.coax_fields(np.array([[x, y]]), **kw)
        return f.magnetic_flux_density[0] @ f.magnetic_field[0] / 2

    w = 0.0
    for lo, hi in ((0, a), (a, b)):          # split at the interface: annuli in polar, as a 2D integral
        w += integrate.dblquad(lambda t, r: dens(r * np.sin(t), r * np.cos(t)) * r, lo, hi, 0, 2 * np.pi,
                               epsabs=0, epsrel=1e-10)[0]
    assert w == _approx(ms.coax_energy_per_depth(**kw), rel=1e-9)


# ---- P2 ---------------------------------------------------------------------------------------------------------

P2 = (1 * MM, 3 * MM, 3.5 * MM)


def test_p2_pde_interfaces_and_boundary():
    kw = dict(position=P2, current=I0)
    pts = [(0.5 * MM, 0.2 * MM), (2.0 * MM, -0.4 * MM), (-1.0 * MM, 3.0 * MM), (0.0, -3.3 * MM)]
    _check_planar_pde(ms.thick_coax_fields, pts, 1e-3 * MM, 1e-5, **kw)
    for rad in P2[:2]:
        lo, hi = _radial(ms.thick_coax_fields, rad * (1 - 1e-12), **kw), _radial(ms.thick_coax_fields,
                                                                                rad * (1 + 1e-12), **kw)
        assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-10)
        assert _bphi(lo) == _approx(_bphi(hi), rel=1e-10)
    edge = _radial(ms.thick_coax_fields, P2[2], **kw)
    assert abs(_bphi(edge)) < 1e-12 * abs(_bphi(_radial(ms.thick_coax_fields, P2[1], **kw)))   # natural: H_t = 0
    assert edge.magnetic_vector_potential[0] == 0.0                                            # the gauge
    net = sum(integrate.quad(lambda r: _radial(ms.thick_coax_fields, r, **kw).current_density[0] * 2 * np.pi * r,
                             lo, hi, epsabs=0, epsrel=1e-13)[0] for lo, hi in ((0, P2[0]), P2[1:]))
    assert abs(net) < 1e-12 * I0


@pytest.mark.parametrize("mu_r", [1.0, 7.0])
def test_p2_energy_matches_the_preregistered_inductance(mu_r):
    kw = dict(position=P2, current=I0, relative_permeability=mu_r)
    a, b, c = P2
    cuts = [(0, a), (a, b), (b, c)]

    def b2(r):
        f = _radial(ms.thick_coax_fields, r, **kw)
        return _bphi(f) ** 2 / (2 * mu_0 * mu_r) * 2 * np.pi * r

    def aj(r):
        f = _radial(ms.thick_coax_fields, r, **kw)
        return 0.5 * f.magnetic_vector_potential[0] * f.current_density[0] * 2 * np.pi * r

    w_b = sum(integrate.quad(b2, lo, hi, epsabs=0, epsrel=1e-13)[0] for lo, hi in cuts)
    w_aj = sum(integrate.quad(aj, lo, hi, epsabs=0, epsrel=1e-13)[0] for lo, hi in cuts)
    w = ms.thick_coax_energy_per_depth(**kw)
    assert w_b == _approx(w, rel=1e-11)
    assert w_aj == _approx(w, rel=1e-11)
    assert 2 * w_b / I0 ** 2 == _approx(
        ms.thick_coax_inductance_per_depth(position=P2, relative_permeability=mu_r), rel=1e-11)


def test_p2_gauge_does_not_enter_the_energy():
    # zero net current: a constant added to A leaves 1/2 integral(A J) unchanged
    kw = dict(position=P2, current=I0)
    a, b, c = P2
    shift = 0.37
    cuts = [(0, a), (b, c)]
    aj = lambda r, s: 0.5 * (_radial(ms.thick_coax_fields, r, **kw).magnetic_vector_potential[0] + s) \
        * _radial(ms.thick_coax_fields, r, **kw).current_density[0] * 2 * np.pi * r
    w0 = sum(integrate.quad(aj, lo, hi, args=(0.0,), epsabs=0, epsrel=1e-13)[0] for lo, hi in cuts)
    w1 = sum(integrate.quad(aj, lo, hi, args=(shift,), epsabs=0, epsrel=1e-13)[0] for lo, hi in cuts)
    assert w1 == _approx(w0, rel=1e-8)


# ---- P3 ---------------------------------------------------------------------------------------------------------

P3 = dict(position=[0.0, 1 * MM, 2 * MM], relative_permeability=[1.0, 100.0], current_density=3e6)


def test_p3_pde_interface_and_boundaries():
    pts = [(0.3 * MM, 0.2 * MM), (0.8 * MM, 0.9 * MM), (1.4 * MM, 0.5 * MM), (1.9 * MM, 0.1 * MM)]
    _check_planar_pde(ms.layered_slab_fields, pts, 1e-3 * MM, 1e-5, **P3)
    f = ms.layered_slab_fields(np.array([[0.0, 0.3 * MM], [MM * (1 - 1e-12), 0.0], [MM * (1 + 1e-12), 0.0],
                                         [2 * MM, 0.7 * MM]]), **P3)
    assert f.magnetic_vector_potential[0] == 0.0                          # A = 0 at x = 0
    assert f.magnetic_vector_potential[1] == _approx(f.magnetic_vector_potential[2], rel=1e-10)
    assert f.magnetic_field[1, 1] == _approx(f.magnetic_field[2, 1], rel=1e-10)   # tangential H_y
    assert f.magnetic_field[3, 1] == 0.0                                  # natural at x = 2 mm
    np.testing.assert_allclose(f.magnetic_flux_density[:, 0], 0.0)        # natural on y faces: H_x = 0
    # the pre-registered |H| = J (2 - x): H_y = -J (x_n - x)
    x = np.linspace(0, 2 * MM, 9)
    g = ms.layered_slab_fields(np.column_stack([x, np.zeros_like(x)]), **P3)
    np.testing.assert_allclose(g.magnetic_field[:, 1], -3e6 * (2 * MM - x), rtol=1e-13, atol=1e-9)


@pytest.mark.parametrize("mu_r", [[1.0, 100.0], [1.0, 1000.0], [3.0, 0.5]])
def test_p3_energy_by_quadrature(mu_r):
    kw = dict(P3, relative_permeability=mu_r)
    height = 1 * MM

    def line(fn):
        return sum(integrate.quad(fn, lo, hi, epsabs=0, epsrel=1e-13)[0] for lo, hi in ((0, MM), (MM, 2 * MM)))

    def field(x):
        return ms.layered_slab_fields(np.array([[x, 0.4 * MM]]), **kw)

    w_b = height * line(lambda x: (lambda f: f.magnetic_flux_density[0] @ f.magnetic_field[0] / 2)(field(x)))
    w_aj = height * line(lambda x: (lambda f: f.magnetic_vector_potential[0] * f.current_density[0] / 2)(field(x)))
    w = ms.layered_slab_energy_per_depth(**kw, length=height)
    assert w_b == _approx(w, rel=1e-12)
    assert w_aj == _approx(w, rel=1e-12)


def test_p3_per_layer_current_density():
    kw = dict(position=[0.0, 1.0, 3.0], relative_permeability=[2.0, 5.0], current_density=[4.0, -1.0])
    pts = [(0.5, 0.1), (2.0, 0.3)]
    _check_planar_pde(ms.layered_slab_fields, pts, 1e-4, 1e-5, **kw)
    f = ms.layered_slab_fields(np.array([[3.0, 0.0]]), **kw)
    assert f.magnetic_field[0, 1] == 0.0


# ---- P4 ---------------------------------------------------------------------------------------------------------

def test_p4_pde_boundary_and_energy():
    pts = [(0.2, 0.3), (0.5, 0.5), (0.81, 0.12)]
    _check_planar_pde(ms.sine_fields, pts, 1e-4, 1e-6)
    t = np.linspace(0, 1, 7)
    edge = np.concatenate([np.column_stack([t, 0 * t]), np.column_stack([t, 0 * t + 1]),
                           np.column_stack([0 * t, t]), np.column_stack([0 * t + 1, t])])
    np.testing.assert_allclose(ms.sine_fields(edge).magnetic_vector_potential, 0.0, atol=1e-15)

    def dens(y, x, which):
        f = ms.sine_fields(np.array([[x, y]]))
        return (f.magnetic_flux_density[0] @ f.magnetic_field[0] / 2 if which == "b"
                else f.magnetic_vector_potential[0] * f.current_density[0] / 2)

    w = ms.sine_energy_per_depth()
    for which in ("b", "aj"):
        assert integrate.dblquad(dens, 0, 1, 0, 1, args=(which,), epsabs=0, epsrel=1e-12)[0] == _approx(
            w, rel=1e-10)
    assert ms.sine_energy_per_depth(relative_permeability=4.0) == _approx(w / 4, rel=1e-15)


# ---- X1 ---------------------------------------------------------------------------------------------------------

def test_x1_patch_fields_and_energy():
    kw = dict(magnetic_flux_density=1.0)
    pts = [(0.2, 0.3), (0.7, 0.9), (0.5, 0.05)]
    _check_axisymmetric_pde(ms.uniform_patch_fields, pts, 1e-4, 1e-6, scale_j=1.0 / mu_0, **kw)
    f = ms.uniform_patch_fields(np.array([[0.0, 0.5], [1.0, 0.2], [0.4, 1.0]]), **kw)
    np.testing.assert_allclose(f.magnetic_vector_potential, [0.0, 0.5, 0.2], rtol=1e-15)
    np.testing.assert_array_equal(f.magnetic_flux_density, [[0.0, 1.0]] * 3)
    np.testing.assert_array_equal(f.current_density, 0.0)

    def dens(z, r):
        g = ms.uniform_patch_fields(np.array([[r, z]]), **kw)
        return g.magnetic_flux_density[0] @ g.magnetic_field[0] / 2 * 2 * np.pi * r

    w = integrate.dblquad(dens, 0, 1, 0, 1, epsabs=0, epsrel=1e-12)[0]
    assert w == _approx(ms.uniform_patch_energy(**kw, length=(1.0, 1.0)), rel=1e-12)
    assert ms.uniform_patch_energy(**kw, length=(1.0, 1.0)) == _approx(np.pi / (2 * mu_0), rel=1e-15)


# ---- X2 ---------------------------------------------------------------------------------------------------------

X2 = dict(position=(2 * MM, 3 * MM), current_density=4e6)


@pytest.mark.parametrize("mu_core", [1.0, 1000.0])
def test_x2_pde_interfaces_and_boundaries(mu_core):
    kw = dict(X2, relative_permeability=mu_core)
    pts = [(0.7 * MM, 0.5 * MM), (2.4 * MM, 1.0 * MM), (2.9 * MM, 1.7 * MM), (4.5 * MM, 0.2 * MM)]
    _check_axisymmetric_pde(ms.solenoid_fields, pts, 1e-3 * MM, 1e-5, scale_j=4e6, **kw)
    j, (a, b) = 4e6, X2["position"]
    r = np.array([a * (1 - 1e-12), a * (1 + 1e-12), b * (1 - 1e-12), b * (1 + 1e-12)])
    f = ms.solenoid_fields(np.column_stack([r, np.full(4, MM)]), **kw)
    for k in (0, 2):
        assert f.magnetic_vector_potential[k] == _approx(f.magnetic_vector_potential[k + 1], rel=1e-10)
        assert f.magnetic_field[k, 1] == _approx(f.magnetic_field[k + 1, 1], rel=1e-9, abs=1e-3)  # H_z
    # the pre-registered B_z and the boundaries: axis A = 0, natural outer faces (H_t = 0)
    rr = np.array([0.0, 1.0, 2.0, 2.5, 3.0, 4.0, 6.0]) * MM
    g = ms.solenoid_fields(np.column_stack([rr, np.zeros_like(rr)]), **kw)
    expect = np.where(rr < a, mu_core * mu_0 * j * (b - a), np.where(rr <= b, mu_0 * j * (b - rr), 0.0))
    np.testing.assert_allclose(g.magnetic_flux_density[:, 1], expect, rtol=1e-14, atol=1e-18)
    assert g.magnetic_vector_potential[0] == 0.0
    np.testing.assert_array_equal(g.magnetic_field[:, 0], 0.0)     # H_r = 0 on z = 0 and z = 2 mm
    assert g.magnetic_field[-1, 1] == 0.0                           # H_z = 0 at r = 6 mm
    # outside the winding the potential is the flux Phi / (2 pi r)
    phi = integrate.quad(lambda s: ms.solenoid_fields(np.array([[s, 0.0]]), **kw).magnetic_flux_density[0, 1]
                         * 2 * np.pi * s, 0, b, points=[a], epsabs=0, epsrel=1e-13)[0]
    assert g.magnetic_vector_potential[-1] == _approx(phi / (2 * np.pi * 6 * MM), rel=1e-11)


@pytest.mark.parametrize("mu_core", [1.0, 1000.0])
def test_x2_energy_and_inductance(mu_core):
    kw = dict(X2, relative_permeability=mu_core)
    height = 2 * MM
    a, b = X2["position"]
    cuts = [(0, a), (a, b), (b, 6 * MM)]

    def f(r):
        return ms.solenoid_fields(np.array([[r, 0.0]]), **kw)

    w_b = height * sum(integrate.quad(lambda r: (lambda g: g.magnetic_flux_density[0] @ g.magnetic_field[0] / 2)(f(r))
                                      * 2 * np.pi * r, lo, hi, epsabs=0, epsrel=1e-13)[0] for lo, hi in cuts)
    w_aj = height * sum(integrate.quad(lambda r: (lambda g: g.magnetic_vector_potential[0] * g.current_density[0] / 2)(
        f(r)) * 2 * np.pi * r, lo, hi, epsabs=0, epsrel=1e-13)[0] for lo, hi in cuts)
    w = ms.solenoid_energy(**kw, length=height)
    assert w_b == _approx(w, rel=1e-11)
    # the natural boundaries carry no boundary term (A x H_t = 0 there), so 1/2 integral(A J) = W
    assert w_aj == _approx(w, rel=1e-11)
    current = X2["current_density"] * (b - a) * height
    assert ms.solenoid_inductance(position=X2["position"], length=height, relative_permeability=mu_core) \
        == _approx(2 * w_b / current ** 2, rel=1e-11)


# ---- X3 ---------------------------------------------------------------------------------------------------------

def test_x3_pde_boundary_and_energy():
    pts = [(0.2, 0.3), (0.5, 0.5), (0.81, 0.12), (0.05, 0.7)]
    _check_axisymmetric_pde(ms.axisymmetric_sine_fields, pts, 1e-4, 1e-6)
    t = np.linspace(0, 1, 7)
    edge = np.concatenate([np.column_stack([t, 0 * t]), np.column_stack([t, 0 * t + 1]),
                           np.column_stack([0 * t, t]), np.column_stack([0 * t + 1, t])])
    np.testing.assert_allclose(ms.axisymmetric_sine_fields(edge).magnetic_vector_potential, 0.0, atol=1e-15)

    def dens(z, r, which):
        f = ms.axisymmetric_sine_fields(np.array([[r, z]]))
        v = (f.magnetic_flux_density[0] @ f.magnetic_field[0] / 2 if which == "b"
             else f.magnetic_vector_potential[0] * f.current_density[0] / 2)
        return v * 2 * np.pi * r

    w = ms.axisymmetric_sine_energy()
    for which in ("b", "aj"):
        assert integrate.dblquad(dens, 0, 1, 0, 1, args=(which,), epsabs=0, epsrel=1e-12)[0] == _approx(
            w, rel=1e-10)


# ---- refusals ---------------------------------------------------------------------------------------------------

P = np.array([[0.1 * MM, 0.2 * MM]])


@pytest.mark.parametrize("call", [
    lambda: ms.coax_fields(P, position=("1 mm", 3 * MM), current=1.0),
    lambda: ms.coax_fields(P, position=(MM, 3 * MM), current="1 A"),
    lambda: ms.solenoid_energy(position=(MM, 2 * MM), current_density=1.0, length="2 mm"),
    lambda: ms.uniform_patch_fields(P, magnetic_flux_density="1 T"),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: ms.coax_fields(P, position=(MM, 3 * MM), current=1.0, relative_permeability=(0.0, 1.0)),
    lambda: ms.coax_fields(P, position=(MM, 3 * MM), current=1.0, relative_permeability=(1.0 + 0.1j, 1.0)),
    lambda: ms.thick_coax_fields(P, position=(MM, 3 * MM, 2 * MM), current=1.0),
    lambda: ms.coax_fields(P, position=(3 * MM, MM), current=1.0),
    lambda: ms.coax_fields(np.array([[4 * MM, 0.0]]), position=(MM, 3 * MM), current=1.0),
    lambda: ms.layered_slab_fields(P, position=[0.0, MM, 2 * MM], relative_permeability=[1.0, -2.0],
                                   current_density=1.0),
    lambda: ms.layered_slab_fields(P, position=[0.0, MM, 2 * MM], relative_permeability=[1.0, 2.0 + 1j],
                                   current_density=1.0),
    lambda: ms.layered_slab_fields(np.array([[3 * MM, 0.0]]), position=[0.0, MM, 2 * MM],
                                   relative_permeability=[1.0, 2.0], current_density=1.0),
    lambda: ms.sine_fields(np.array([[1.5, 0.5]])),
    lambda: ms.axisymmetric_sine_fields(np.array([[-0.1, 0.5]])),
    lambda: ms.solenoid_fields(np.array([[-1.0, 0.0]]), position=(MM, 2 * MM), current_density=1.0),
    lambda: ms.solenoid_inductance(position=(MM, 2 * MM), length=0.0),
    lambda: ms.sine_energy_per_depth(relative_permeability=-1.0),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
