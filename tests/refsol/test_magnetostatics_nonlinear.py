# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.magnetostatics_nonlinear against quadrature, Maxwell's equations, energy identities and linear limits."""
import numpy as np
import pytest
from scipy import integrate
from scipy.constants import mu_0

from refsol import magnetostatics as ms
from refsol import magnetostatics_nonlinear as nl


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12), which would swamp small SI values such as
    inductances in H: with no ``abs`` the comparison is purely relative (rel 1e-6 if none is given)."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)

MM = 1e-3
MAT = dict(initial_relative_permeability=1000.0, saturation_flux_density=1.6)


def _b_of_h(h, mu_i=1000.0, b_s=1.6):
    """Froehlich B(H) written out here, independent of the module."""
    alpha, beta = 1 / (mu_0 * (mu_i - 1)), 1 / b_s
    return mu_0 * h + h / (alpha + beta * np.abs(h))


def _quad(fn, lo, hi, points=None):
    return integrate.quad(fn, lo, hi, epsabs=0, epsrel=1e-13, limit=400, points=points)[0]


# ---- the curve ----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("b", [1e-6, 0.01, 0.8, 1.6, 2.4, 3.2, 10.0])
def test_curve_inverse_energy_and_coenergy(b):
    c = nl.froehlich_curve(magnetic_flux_density=b, **MAT)
    h = float(c.magnetic_field)
    assert _b_of_h(h) == _approx(b, rel=1e-13)
    hb = lambda s: float(nl.froehlich_curve(magnetic_flux_density=s, **MAT).magnetic_field)
    assert float(c.energy_density) == _approx(_quad(hb, 0, b), rel=1e-10)
    assert float(c.coenergy_density) == _approx(_quad(_b_of_h, 0, h), rel=1e-10)
    assert float(c.energy_density + c.coenergy_density) == _approx(b * h, rel=1e-13)
    assert float(c.relative_permeability) == _approx(b / (mu_0 * h), rel=1e-14)
    dh = 1e-6 * h
    assert float(c.differential_relative_permeability) == _approx(
        (_b_of_h(h + dh) - _b_of_h(h - dh)) / (2 * dh) / mu_0, rel=1e-7)


def test_curve_shape_and_symmetry():
    c0 = nl.froehlich_curve(magnetic_flux_density=0.0, **MAT)
    assert float(c0.relative_permeability) == _approx(1000.0, rel=1e-14)
    assert float(c0.differential_relative_permeability) == _approx(1000.0, rel=1e-14)
    far = nl.froehlich_curve(magnetic_flux_density=1e3, **MAT)
    assert float(far.differential_relative_permeability) == _approx(1.0, rel=1e-6)
    assert 1e3 - mu_0 * float(far.magnetic_field) == _approx(1.6, rel=1e-3)     # B - mu0 H -> B_s
    b = np.array([-2.0, -0.3, 0.3, 2.0])
    c = nl.froehlich_curve(magnetic_flux_density=b, **MAT)
    np.testing.assert_allclose(c.magnetic_field, -c.magnetic_field[::-1], rtol=1e-15)
    np.testing.assert_allclose(c.energy_density, c.energy_density[::-1], rtol=1e-15)


def test_curve_series_branch_is_continuous():
    # x = beta H / alpha crosses the series threshold 0.1: no jump in w'
    from refsol.magnetostatics_nonlinear import _Froehlich, _q, _r2, _r3
    for fn in (_r2, _r3, _q):
        lo, hi = fn(np.array([0.1 * (1 - 1e-12)])), fn(np.array([0.1 * (1 + 1e-12)]))
        assert lo[0] == _approx(hi[0], rel=1e-10)
    x = np.array([0.03, 0.09])
    np.testing.assert_allclose(_r2(x), x - np.log1p(x), rtol=1e-10)
    np.testing.assert_allclose(_r3(x), x ** 2 / 2 - (1 + x) * np.log1p(x) + x, rtol=1e-7)
    np.testing.assert_allclose(_q(x), x ** 2 / 2 - x + np.log1p(x), rtol=1e-7)


# ---- N1 slab ------------------------------------------------------------------------------------------------------

SLAB = dict(position=(0.0, 1 * MM, 2 * MM), **MAT)


def _slab_j(target):
    """J such that the nonlinear layer's max |B| (at x = p1) is ``target`` T."""
    h = float(nl.froehlich_curve(magnetic_flux_density=target, **MAT).magnetic_field)
    return h / (1 * MM)


@pytest.mark.parametrize("level", [0.5 * 1.6, 2.0 * 1.6])
def test_n1_fields(level):
    j = _slab_j(level)
    kw = dict(SLAB, current_density=j)
    x = np.array([0.0, 0.4 * MM, MM * (1 - 1e-12), MM * (1 + 1e-12), 1.6 * MM, 2 * MM])
    f = nl.slab_fields(np.column_stack([x, np.full(6, 0.3 * MM)]), **kw)
    assert f.magnetic_vector_potential[0] == 0.0
    assert abs(f.magnetic_flux_density[3, 1]) == _approx(level, rel=1e-12)
    assert f.magnetic_field[-1, 1] == 0.0
    np.testing.assert_allclose(f.magnetic_field[:, 1], -j * (2 * MM - x), rtol=1e-13, atol=1e-9)
    # the two points are 2e-12 p1 apart: A differs by |A'| times that (A' = |B_y| there), plus roundoff
    gap = 2e-12 * MM * abs(f.magnetic_flux_density[3, 1])
    assert abs(f.magnetic_vector_potential[2] - f.magnetic_vector_potential[3]) <= 1.5 * gap + 1e-15 * abs(
        f.magnetic_vector_potential[3])
    assert f.magnetic_field[2, 1] == _approx(f.magnetic_field[3, 1], rel=1e-10)
    np.testing.assert_allclose(f.magnetic_flux_density[3:, 1], _b_of_h(f.magnetic_field[3:, 1]), rtol=1e-13)
    # B_y = -dA/dx by fourth-order differences on both sides of the interface
    pot = lambda s: nl.slab_fields(np.array([[s, 0.0]]), **kw).magnetic_vector_potential[0]
    for x0 in (0.5 * MM, 1.5 * MM):
        h = 1e-4 * MM
        da = (pot(x0 - 2 * h) - 8 * pot(x0 - h) + 8 * pot(x0 + h) - pot(x0 + 2 * h)) / (12 * h)
        b = nl.slab_fields(np.array([[x0, 0.0]]), **kw).magnetic_flux_density[0, 1]
        assert -da == _approx(b, rel=1e-8)


@pytest.mark.parametrize("level", [0.5 * 1.6, 2.0 * 1.6])
def test_n1_integrals_by_quadrature_and_identities(level):
    j = _slab_j(level)
    height = 1 * MM
    kw = dict(SLAB, current_density=j)
    it = nl.slab_integrals(**kw, length=height)
    f = lambda x: nl.slab_fields(np.array([[x, 0.0]]), **kw)
    cuts = ((0, MM), (MM, 2 * MM))
    pot = sum(_quad(lambda x: f(x).magnetic_vector_potential[0], lo, hi) for lo, hi in cuts) / (2 * MM)
    bh = height * sum(_quad(lambda x: f(x).magnetic_flux_density[0] @ f(x).magnetic_field[0], lo, hi) for lo, hi in cuts)
    co_lin = height * _quad(lambda x: mu_0 * f(x).magnetic_field[0, 1] ** 2 / 2, 0, MM)
    co_non = height * _quad(lambda x: _quad(_b_of_h, 0, abs(f(x).magnetic_field[0, 1])), MM, 2 * MM)
    assert it.flux_linkage_per_depth == _approx(pot, rel=1e-10)
    assert it.magnetic_coenergy_per_depth == _approx(co_lin + co_non, rel=1e-9)
    assert it.magnetic_energy_per_depth + it.magnetic_coenergy_per_depth == _approx(bh, rel=1e-10)
    # energy from the curve's w(B) pointwise
    w_lin = height * _quad(lambda x: f(x).magnetic_flux_density[0, 1] ** 2 / (2 * mu_0), 0, MM)
    w_non = height * _quad(lambda x: float(nl.froehlich_curve(
        magnetic_flux_density=f(x).magnetic_flux_density[0, 1], **MAT).energy_density), MM, 2 * MM)
    assert it.magnetic_energy_per_depth == _approx(w_lin + w_non, rel=1e-9)
    assert it.current == _approx(j * 2 * MM * height, rel=1e-15)
    # dW'/dI = Lambda (central difference, h = 1e-4 I)
    dj = 1e-4 * j
    up = nl.slab_integrals(**dict(kw, current_density=j + dj), length=height)
    dn = nl.slab_integrals(**dict(kw, current_density=j - dj), length=height)
    slope = (up.magnetic_coenergy_per_depth - dn.magnetic_coenergy_per_depth) / (up.current - dn.current)
    assert slope == _approx(it.flux_linkage_per_depth, rel=1e-6)


@pytest.mark.parametrize("mat, mu_layer", [(dict(initial_relative_permeability=1 + 1e-9, saturation_flux_density=1.6), 1.0),
                                           (dict(initial_relative_permeability=300.0, saturation_flux_density=1e9), 300.0)])
def test_n1_linear_limits(mat, mu_layer):
    j = 2e6
    kw = dict(position=(0.0, MM, 2 * MM), current_density=j, relative_permeability=3.0, **mat)
    it = nl.slab_integrals(**kw, length=MM)
    w_lin = ms.layered_slab_energy_per_depth(position=[0.0, MM, 2 * MM], relative_permeability=[3.0, mu_layer],
                                             current_density=j, length=MM)
    assert it.magnetic_energy_per_depth == _approx(w_lin, rel=1e-6)
    assert it.magnetic_coenergy_per_depth == _approx(w_lin, rel=1e-6)
    x = np.array([[0.3 * MM, 0.0], [1.7 * MM, 0.0]])
    a_nl = nl.slab_fields(x, **kw).magnetic_vector_potential
    a_li = ms.layered_slab_fields(x, position=[0.0, MM, 2 * MM], relative_permeability=[3.0, mu_layer],
                                  current_density=j).magnetic_vector_potential
    np.testing.assert_allclose(a_nl, a_li, rtol=1e-6)
    # linear: Lambda I = 2 W
    assert it.flux_linkage_per_depth * it.current == _approx(2 * w_lin, rel=1e-6)


# ---- N2 coax ------------------------------------------------------------------------------------------------------

COAX = dict(position=(1 * MM, 3 * MM), **MAT)


@pytest.mark.parametrize("current", [5.0, 60.0, 2e4, -2e4])
def test_n2_fields_and_integrals(current):
    kw = dict(COAX, current=current)
    a, b = 1 * MM, 3 * MM
    c, s = np.cos(0.3), np.sin(0.3)
    f = lambda r: nl.coax_fields(np.array([[r * c, r * s]]), **kw)
    bphi = lambda g: g.magnetic_flux_density[0] @ np.array([-s, c])
    hphi = lambda g: g.magnetic_field[0] @ np.array([-s, c])
    assert abs(f(b).magnetic_vector_potential[0]) <= 1e-12 * abs(f(a).magnetic_vector_potential[0])
    assert hphi(f(2 * MM)) == _approx(current / (2 * np.pi * 2 * MM), rel=1e-14)
    assert bphi(f(2 * MM)) == _approx(_b_of_h(current / (2 * np.pi * 2 * MM)), rel=1e-13)
    lo, hi = f(a * (1 - 1e-12)), f(a * (1 + 1e-12))
    assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-10)
    assert hphi(lo) == _approx(hphi(hi), rel=1e-10)
    for r0 in (0.5 * MM, 1.8 * MM):    # B_phi = -dA/dr
        h = 1e-4 * MM
        pot = lambda r: f(r).magnetic_vector_potential[0]
        da = (pot(r0 - 2 * h) - 8 * pot(r0 - h) + 8 * pot(r0 + h) - pot(r0 + 2 * h)) / (12 * h)
        assert -da == _approx(bphi(f(r0)), rel=1e-8)
    it = nl.coax_integrals(**kw)
    cuts = ((0, a), (a, b))
    lam = _quad(lambda r: f(r).magnetic_vector_potential[0] * 2 * np.pi * r, 0, a) / (np.pi * a ** 2)
    bh = sum(_quad(lambda r: bphi(f(r)) * hphi(f(r)) * 2 * np.pi * r, lo_, hi_) for lo_, hi_ in cuts)
    co = (_quad(lambda r: mu_0 * hphi(f(r)) ** 2 / 2 * 2 * np.pi * r, 0, a)
          + _quad(lambda r: _quad(_b_of_h, 0, abs(hphi(f(r)))) * 2 * np.pi * r, a, b))
    assert it.flux_linkage_per_depth == _approx(lam, rel=1e-10)
    assert it.magnetic_coenergy_per_depth == _approx(co, rel=1e-9)
    assert it.magnetic_energy_per_depth + it.magnetic_coenergy_per_depth == _approx(bh, rel=1e-10)
    di = 1e-4 * current
    up, dn = (nl.coax_integrals(**dict(kw, current=current + e)) for e in (di, -di))
    assert (up.magnetic_coenergy_per_depth - dn.magnetic_coenergy_per_depth) / (2 * di) == _approx(
        it.flux_linkage_per_depth, rel=1e-6)


def test_n2_saturation_levels_reached():
    # 2e4 A saturates the inner edge of the ring deeply; 5 A keeps it near the linear branch
    c = nl.froehlich_curve(magnetic_flux_density=0.0, **MAT)
    g = nl.coax_fields(np.array([[1 * MM * (1 + 1e-9), 0.0]]), **COAX, current=2e4)
    assert np.abs(g.magnetic_flux_density).max() > 2 * 1.6
    g = nl.coax_fields(np.array([[1 * MM * (1 + 1e-9), 0.0]]), **COAX, current=5.0)
    assert np.abs(g.magnetic_flux_density).max() < 0.5 * 1.6
    assert float(c.relative_permeability) == _approx(1000.0, rel=1e-14)


@pytest.mark.parametrize("mat, mu_ring", [(dict(initial_relative_permeability=1 + 1e-9, saturation_flux_density=1.6), 1.0),
                                          (dict(initial_relative_permeability=50.0, saturation_flux_density=1e9), 50.0)])
def test_n2_linear_limits(mat, mu_ring):
    i = 3.0
    it = nl.coax_integrals(position=(MM, 3 * MM), current=i, relative_permeability=4.0, **mat)
    l_lin = ms.coax_inductance_per_depth(position=(MM, 3 * MM), relative_permeability=(4.0, mu_ring))
    assert it.flux_linkage_per_depth / i == _approx(l_lin, rel=1e-6)
    assert it.magnetic_energy_per_depth == _approx(l_lin * i ** 2 / 2, rel=1e-6)
    assert it.magnetic_coenergy_per_depth == _approx(l_lin * i ** 2 / 2, rel=1e-6)


# ---- N3 solenoid ----------------------------------------------------------------------------------------------------

SOL = dict(position=(2 * MM, 3 * MM), **MAT)


@pytest.mark.parametrize("j", [1e5, 4e6, 5e8])
def test_n3_core_fields_and_integrals(j):
    a, b = SOL["position"]
    height = 2 * MM
    kw = dict(SOL, current_density=j)
    f = lambda r: nl.solenoid_fields(np.array([[r, 0.5 * MM]]), **kw)
    b_core = f(0.5 * MM).magnetic_flux_density[0, 1]
    assert b_core == _approx(_b_of_h(j * (b - a)), rel=1e-13)
    assert f(2.5 * MM).magnetic_flux_density[0, 1] == _approx(mu_0 * j * (b - 2.5 * MM), rel=1e-13)
    assert f(4 * MM).magnetic_field[0, 1] == 0.0
    lo, hi = f(a * (1 - 1e-12)), f(a * (1 + 1e-12))
    assert lo.magnetic_field[0, 1] == _approx(hi.magnetic_field[0, 1], rel=1e-9)       # tangential H
    assert lo.magnetic_vector_potential[0] == _approx(hi.magnetic_vector_potential[0], rel=1e-10)
    for r0 in (1.0 * MM, 2.6 * MM, 4.0 * MM):      # B_z = (1/r) d(r A)/dr
        h = 1e-4 * MM
        ra = lambda r: r * f(r).magnetic_vector_potential[0]
        d = (ra(r0 - 2 * h) - 8 * ra(r0 - h) + 8 * ra(r0 + h) - ra(r0 + 2 * h)) / (12 * h) / r0
        assert d == _approx(f(r0).magnetic_flux_density[0, 1], rel=1e-8, abs=1e-12 * abs(b_core))
    it = nl.solenoid_integrals(**kw, length=height)
    assert it.current == _approx(j * (b - a) * height, rel=1e-15)
    cuts = ((0, a), (a, b))
    w = height * _quad(lambda r: float(nl.froehlich_curve(magnetic_flux_density=f(r).magnetic_flux_density[0, 1],
                                                          **MAT).energy_density) * 2 * np.pi * r, 0, a)
    w += height * _quad(lambda r: f(r).magnetic_flux_density[0, 1] ** 2 / (2 * mu_0) * 2 * np.pi * r, a, b)
    assert it.magnetic_energy == _approx(w, rel=1e-9)
    lam = 2 * np.pi / (b - a) * _quad(lambda r: r * f(r).magnetic_vector_potential[0], a, b)
    assert it.flux_linkage == _approx(lam, rel=1e-10)
    bh = height * sum(_quad(lambda r: f(r).magnetic_flux_density[0] @ f(r).magnetic_field[0] * 2 * np.pi * r, lo_, hi_)
                      for lo_, hi_ in cuts)
    assert it.magnetic_energy + it.magnetic_coenergy == _approx(bh, rel=1e-10)
    dj = 1e-4 * j
    up, dn = (nl.solenoid_integrals(**dict(kw, current_density=j + e), length=height) for e in (dj, -dj))
    assert (up.magnetic_coenergy - dn.magnetic_coenergy) / (up.current - dn.current) == _approx(
        it.flux_linkage, rel=1e-6)


@pytest.mark.parametrize("mat, mu_core", [(dict(initial_relative_permeability=1 + 1e-9, saturation_flux_density=1.6), 1.0),
                                          (dict(initial_relative_permeability=1000.0, saturation_flux_density=1e9), 1000.0)])
def test_n3_linear_limits(mat, mu_core):
    j, height = 4e6, 2 * MM
    it = nl.solenoid_integrals(position=(2 * MM, 3 * MM), current_density=j, length=height, **mat)
    w = ms.solenoid_energy(position=(2 * MM, 3 * MM), current_density=j, length=height, relative_permeability=mu_core)
    l_lin = ms.solenoid_inductance(position=(2 * MM, 3 * MM), length=height, relative_permeability=mu_core)
    assert it.magnetic_energy == _approx(w, rel=1e-6)
    assert it.flux_linkage / it.current == _approx(l_lin, rel=1e-6)


# ---- refusals ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("call", [
    lambda: nl.froehlich_curve(magnetic_flux_density="1 T", **MAT),
    lambda: nl.coax_integrals(position=(MM, 3 * MM), current="1 A", **MAT),
    lambda: nl.slab_integrals(**SLAB, current_density=1e6, length="1 mm"),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


@pytest.mark.parametrize("call", [
    lambda: nl.froehlich_curve(magnetic_flux_density=1.0, initial_relative_permeability=1.0, saturation_flux_density=1.6),
    lambda: nl.froehlich_curve(magnetic_flux_density=1.0, initial_relative_permeability=1000.0, saturation_flux_density=0),
    lambda: nl.froehlich_curve(magnetic_flux_density=1.0 + 1j, **MAT),
    lambda: nl.froehlich_curve(magnetic_flux_density=1.0, initial_relative_permeability=1000.0 + 1j,
                               saturation_flux_density=1.6),
    lambda: nl.slab_fields(np.array([[3 * MM, 0.0]]), **SLAB, current_density=1e6),
    lambda: nl.slab_integrals(position=(0.0, 2 * MM, 1 * MM), current_density=1e6, length=MM, **MAT),
    lambda: nl.slab_integrals(**SLAB, current_density=0.0, length=MM),
    lambda: nl.coax_fields(np.array([[4 * MM, 0.0]]), position=(MM, 3 * MM), current=1.0, **MAT),
    lambda: nl.coax_integrals(position=(MM, 3 * MM), current=1.0, relative_permeability=-1.0, **MAT),
    lambda: nl.solenoid_integrals(position=(3 * MM, 2 * MM), current_density=1e6, length=MM, **MAT),
    lambda: nl.solenoid_fields(np.array([[-1.0, 0.0]]), **SOL, current_density=1e6),
])
def test_bad_values_are_refused(call):
    with pytest.raises(ValueError):
        call()
