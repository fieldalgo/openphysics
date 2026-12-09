# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.piezoelectric against criteria fixed before the results.

(a) Governing equations by fourth-order central differences in mpmath (50 digits), h = 1e-3 of the length scale:
    uniform cases (thickness mode, patch) at most 1e-12 of the largest term; the manufactured case's body force and
    free charge recomputed independently within 1e-10 (truncation about (pi 1e-3)^4/90 ~ 1e-12, a factor 100 of
    margin); the constitutive law substituted back within 1e-13.
(b) Boundary conditions and edge tractions and charges within 1e-13.
(c) k_t^2 three ways, the strain-charge conversion round trip, positive definiteness: 1e-13.
(d) The 2D reduced matrices (c11, c13, c33, c55, e15, e31, e33, eps11, eps33) against refsol's full 3D path
    with S2 = E2 = 0: 1e-13.
(e) Refusals. The thickness-mode resonance is report only (its root against mpmath within 1e-13).
"""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.constants import epsilon_0

from refsol import piezoelectric as pz


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12): purely relative unless abs is given."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)


def _mp():
    import mpmath
    return mpmath


@pytest.fixture(autouse=True)
def _fifty_digits():
    """Every mpmath reference here works at 50 digits, whatever global precision earlier tests left."""
    import mpmath
    with mpmath.workdps(50):
        yield


def _d1(f, x, h):
    return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)


MATERIALS = {"PZT-5H": pz.strain_charge_to_e_form(**pz.PZT_5H), "PZT-4": pz.strain_charge_to_e_form(**pz.PZT_4)}


def _kw(m):
    return dict(elasticity_tensor=m.elasticity_tensor, piezoelectric_stress_coefficient=m.piezoelectric_stress_coefficient,
                relative_permittivity=m.relative_permittivity)


def _reduced(m, mp):
    """The registered 2D reduction, written out: c_r, e_r, eps_r (absolute) in mpmath."""
    c, e, r = m.elasticity_tensor, m.piezoelectric_stress_coefficient, m.relative_permittivity
    f = lambda v: mp.mpf(float(v))
    cr = mp.matrix([[f(c[0, 0]), f(c[0, 2]), 0], [f(c[0, 2]), f(c[2, 2]), 0], [0, 0, f(c[4, 4])]])
    er = mp.matrix([[0, 0, f(e[0, 4])], [f(e[2, 0]), f(e[2, 2]), 0]])
    epsr = mp.matrix([[f(r[0, 0]) * f(epsilon_0), 0], [0, f(r[2, 2]) * f(epsilon_0)]])
    return cr, er, epsr


def _reduced_law(cr, er, epsr, grad_u, grad_phi, mp):
    """sigma (xx, yy, xy) and D (x, y) from the reduced matrices; grad_u [[ux_x, ux_y], [uy_x, uy_y]]."""
    S = mp.matrix([grad_u[0][0], grad_u[1][1], grad_u[0][1] + grad_u[1][0]])
    E = mp.matrix([-grad_phi[0], -grad_phi[1]])
    sig = cr * S - er.T * E
    D = er * S + epsr * E
    return [sig[0], sig[1], sig[2]], [D[0], D[1]]


# ---- thickness mode ---------------------------------------------------------------------------------------------

T_CASES = [("open", dict(traction=2.0e6)), ("short", dict(traction=-1.5e6)), ("voltage", dict(electric_potential=100.0))]


@pytest.mark.parametrize("mat", list(MATERIALS))
@pytest.mark.parametrize("kind, load", T_CASES)
def test_thickness_mode(mat, kind, load):
    mp = _mp()
    m = MATERIALS[mat]
    t = 1e-3
    c33, e33, eps33 = (mp.mpf(float(v)) for v in (m.elasticity_tensor[2, 2], m.piezoelectric_stress_coefficient[2, 2],
                                                   m.relative_permittivity[2, 2] * epsilon_0))
    # independent: solve the 1D law with the case's two conditions for (S, E)
    if kind == "open":
        S, E = mp.lu_solve(mp.matrix([[c33, -e33], [e33, eps33]]), mp.matrix([mp.mpf(load["traction"]), 0]))
    elif kind == "short":
        S, E = mp.mpf(load["traction"]) / c33, mp.mpf(0)
    else:
        E = -mp.mpf(load["electric_potential"]) / t
        S = e33 / c33 * E                                      # sigma = c S - e E = 0
    sig, D = c33 * S - e33 * E, e33 * S + eps33 * E
    z = np.linspace(0.0, t, 11)
    r = pz.thickness_mode(z, thickness=t, kind=kind, **_kw(m), **load)
    for got, want in ((r.strain, S), (r.electric_field, E), (r.stress, sig), (r.electric_flux_density, D),
                      (r.surface_charge_density, -D)):
        scale = max(abs(float(want)), 1e-300)
        if want == 0:
            assert abs(got) <= 1e-13 * float(max(abs(sig), abs(D) * abs(c33 / e33)))
        else:
            assert abs(got - float(want)) <= 1e-13 * scale
    assert np.max(np.abs(r.displacement - float(S) * z)) <= 1e-13 * abs(float(S)) * t
    assert np.max(np.abs(r.electric_potential + float(E) * z)) <= 1e-13 * max(abs(float(E)) * t, 1e-300)
    # (a) differences of refsol's own fields: d sigma/dz and dD/dz vanish (uniform fields)
    h = mp.mpf(t) / 1000
    def fields(zz):
        out = pz.thickness_mode(np.array([float(zz)]), thickness=t, kind=kind, **_kw(m), **load)
        return out.displacement[0], out.electric_potential[0]
    zz = [mp.mpf(t) * mp.mpf(f) for f in ("0.3", "0.5", "0.7")]
    Sd = [_d1(lambda q: mp.mpf(fields(q)[0]), x, h) for x in zz]
    Ed = [-_d1(lambda q: mp.mpf(fields(q)[1]), x, h) for x in zz]
    scale_s = abs(c33 * S) + abs(e33 * E)
    for s_, e_ in zip(Sd, Ed):
        assert abs((c33 * s_ - e33 * e_) - sig) <= 1e-12 * scale_s
        assert abs((e33 * s_ + eps33 * e_) - D) <= 1e-12 * (abs(e33 * S) + abs(eps33 * E))
    # (b) boundary conditions
    assert r.displacement[0] == 0.0 and r.electric_potential[0] == 0.0
    if kind == "open":
        assert abs(r.electric_flux_density) <= 1e-13 * abs(float(e33 * S)) and r.stress == _approx(2.0e6, rel=1e-13)
    elif kind == "short":
        assert abs(r.electric_potential[-1]) == 0.0 and r.stress == _approx(-1.5e6, rel=1e-13)
    else:
        assert r.electric_potential[-1] == _approx(100.0, rel=1e-13) and abs(r.stress) <= 1e-13 * float(abs(c33 * S))


@pytest.mark.parametrize("mat", list(MATERIALS))
def test_coupling_three_ways(mat):
    mp = _mp()
    m = MATERIALS[mat]
    T, t = 1.0e6, 2e-3
    op = pz.thickness_mode([0.0, t], thickness=t, kind="open", traction=T, **_kw(m))
    sh = pz.thickness_mode([0.0, t], thickness=t, kind="short", traction=T, **_kw(m))
    c33, e33, eps33 = (mp.mpf(float(v)) for v in (m.elasticity_tensor[2, 2], m.piezoelectric_stress_coefficient[2, 2],
                                                   m.relative_permittivity[2, 2] * epsilon_0))
    c33d = c33 + e33 ** 2 / eps33
    k2 = e33 ** 2 / (c33d * eps33)
    # work of the traction, 1/2 T u(t), recomputed by mpmath quadrature of 1/2 sigma S over the thickness
    w_open = mp.quad(lambda z: mp.mpf(op.stress) * mp.mpf(op.strain) / 2, [0, t])
    w_short = mp.quad(lambda z: mp.mpf(sh.stress) * mp.mpf(sh.strain) / 2, [0, t])
    assert abs(mp.mpf(op.displacement[1]) * T / 2 - w_open) <= mp.mpf(1e-13) * w_open
    assert op.electromechanical_coupling_squared == _approx(float(k2), rel=1e-13)
    assert float(1 - c33 / c33d) == _approx(float(k2), rel=1e-13)
    assert float((w_short - w_open) / w_short) == _approx(float(k2), rel=1e-13)


@pytest.mark.parametrize("mat", list(MATERIALS))
def test_conversion_round_trip(mat):
    data = pz.PZT_5H if mat == "PZT-5H" else pz.PZT_4
    m = MATERIALS[mat]
    s = np.linalg.inv(m.elasticity_tensor)
    d = m.piezoelectric_stress_coefficient @ s
    eps_t = m.relative_permittivity + (d @ m.elasticity_tensor @ d.T) / epsilon_0
    assert np.max(np.abs(s - data["elastic_compliance"])) <= 1e-13 * np.max(np.abs(data["elastic_compliance"]))
    assert np.max(np.abs(d - data["piezoelectric_strain_coefficient"])) <= 1e-13 * np.max(
        np.abs(data["piezoelectric_strain_coefficient"]))
    assert np.max(np.abs(eps_t - data["relative_permittivity"])) <= 1e-13 * np.max(data["relative_permittivity"])
    np.linalg.cholesky(m.elasticity_tensor)
    np.linalg.cholesky(m.relative_permittivity)
    assert np.max(np.abs(m.elasticity_tensor - m.elasticity_tensor.T)) == 0.0


@pytest.mark.parametrize("mat", list(MATERIALS))
def test_resonance_report(mat):
    mp = _mp()
    m = MATERIALS[mat]
    r = pz.thickness_mode_resonance(thickness=1e-3, mass_density=pz.PZT_DENSITY, **_kw(m))
    k2 = mp.mpf(r.electromechanical_coupling_squared)
    x = mp.findroot(lambda x: mp.pi * x / 2 * mp.tan(mp.pi * (1 - x) / 2) - k2, mp.mpf(r.resonant_frequency) /
                    mp.mpf(r.antiresonant_frequency))
    print(f"report {mat}: f_a = {r.antiresonant_frequency:.6e} Hz, f_r = {r.resonant_frequency:.6e} Hz, "
          f"k_t^2 = {r.electromechanical_coupling_squared:.6f}")
    assert r.resonant_frequency == _approx(float(x) * r.antiresonant_frequency, rel=1e-13)
    c33d = m.elasticity_tensor[2, 2] + m.piezoelectric_stress_coefficient[2, 2] ** 2 / (
        m.relative_permittivity[2, 2] * epsilon_0)
    assert r.antiresonant_frequency == _approx(math.sqrt(c33d / pz.PZT_DENSITY) / 2e-3, rel=1e-13)


# ---- plane strain -----------------------------------------------------------------------------------------------

G = np.array([[1.2e-4, -0.7e-4], [0.4e-4, -2.1e-4]])
EF = np.array([3.0e4, -5.0e4])


@pytest.mark.parametrize("mat", list(MATERIALS))
def test_uniform_patch_and_reduction(mat):
    mp = _mp()
    m = MATERIALS[mat]
    cr, er, epsr = _reduced(m, mp)
    pts = np.array([[0.3e-3, 0.1e-3], [1.0e-3, 0.9e-3], [-0.4e-3, 0.5e-3]])
    r = pz.uniform_plane_strain(pts, displacement_gradient=G, electric_field=EF, **_kw(m))
    gu = [[mp.mpf(float(G[0, 0])), mp.mpf(float(G[0, 1]))], [mp.mpf(float(G[1, 0])), mp.mpf(float(G[1, 1]))]]
    gp = [-mp.mpf(float(EF[0])), -mp.mpf(float(EF[1]))]
    sig, D = _reduced_law(cr, er, epsr, gu, gp, mp)
    s_scale = max(abs(v) for v in sig)
    d_scale = max(abs(v) for v in D)
    for k in range(len(pts)):                                   # (d) reduced matrices against the full 3D path
        got = r.stress[k]
        for (i, j), want in zip(((0, 0), (1, 1), (0, 1)), sig):
            assert abs(got[i, j] - float(want)) <= 1e-13 * float(s_scale)
        assert abs(got[1, 0] - got[0, 1]) == 0.0
        for i in range(2):
            assert abs(r.electric_flux_density[k, i] - float(D[i])) <= 1e-13 * float(d_scale)
    # out-of-plane stress sigma_zz = c12 S1 + c13 S3 - e31 E3
    c, e = m.elasticity_tensor, m.piezoelectric_stress_coefficient
    szz = c[1, 0] * G[0, 0] + c[1, 2] * G[1, 1] - e[2, 1] * EF[1]
    assert np.max(np.abs(r.stress[:, 2, 2] - szz)) <= 1e-13 * float(s_scale)
    assert np.all(r.body_force_density == 0.0) and np.all(r.free_charge_density == 0.0)
    assert np.max(np.abs(r.displacement - pts @ G.T)) <= 1e-13 * np.max(np.abs(pts @ G.T))
    # (b) edges of a rectangle
    lo, hi = (-0.5e-3, 0.0), (1.5e-3, 1.0e-3)
    edge = np.array([[-0.5e-3, 0.4e-3], [1.5e-3, 0.7e-3], [0.2e-3, 0.0], [0.9e-3, 1.0e-3]])
    normals = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]])
    b = pz.uniform_plane_strain_boundary(edge, displacement_gradient=G, electric_field=EF, lower_corner_position=lo,
                                         upper_corner_position=hi, **_kw(m))
    st = np.array([[float(sig[0]), float(sig[2])], [float(sig[2]), float(sig[1])]])
    dd = np.array([float(D[0]), float(D[1])])
    assert np.max(np.abs(b.traction - normals @ st.T)) <= 1e-13 * float(s_scale)
    assert np.max(np.abs(b.surface_charge_density + normals @ dd)) <= 1e-13 * float(d_scale)


def _m1_mp(mp, Lx, Ly):
    a, b = mp.pi / Lx, mp.pi / Ly
    p1, p2, p3, p4, p5, p6 = (mp.mpf(v) for v in ("0.3", "0.2", "0.5", "0.1", "0.4", "0.7"))
    U0, PHI0 = mp.mpf("1e-9"), mp.mpf(10)
    ux = lambda x, y: U0 * mp.sin(a * x + p1) * mp.cos(b * y + p2)
    uy = lambda x, y: U0 * mp.cos(a * x + p3) * mp.sin(b * y + p4)
    phi = lambda x, y: PHI0 * mp.sin(a * x + p5) * mp.cos(b * y + p6)
    return ux, uy, phi


@pytest.mark.parametrize("mat", list(MATERIALS))
def test_manufactured(mat):
    mp = _mp()
    m = MATERIALS[mat]
    Lx, Ly = 2e-3, 1e-3
    lx, ly = mp.mpf(Lx), mp.mpf(Ly)
    cr, er, epsr = _reduced(m, mp)
    ux, uy, phi = _m1_mp(mp, lx, ly)
    h = mp.mpf("1e-3") * ly

    def grads(x, y):
        gu = [[_d1(lambda s: ux(s, y), x, h), _d1(lambda s: ux(x, s), y, h)],
              [_d1(lambda s: uy(s, y), x, h), _d1(lambda s: uy(x, s), y, h)]]
        gp = [_d1(lambda s: phi(s, y), x, h), _d1(lambda s: phi(x, s), y, h)]
        return gu, gp

    def law(x, y):
        return _reduced_law(cr, er, epsr, *grads(x, y), mp)

    pts = [(lx * mp.mpf(fx), ly * mp.mpf(fy)) for fx, fy in (("0.21", "0.33"), ("0.5", "0.5"), ("0.83", "0.71"))]
    out = pz.manufactured_plane_strain(np.array([[float(x), float(y)] for x, y in pts]), length=(Lx, Ly), **_kw(m))
    rows_f, rows_q = [], []
    for k, (x, y) in enumerate(pts):
        dsx = _d1(lambda s: law(s, y)[0][0], x, h) + _d1(lambda s: law(x, s)[0][2], y, h)   # d sxx/dx + d sxy/dy
        dsy = _d1(lambda s: law(s, y)[0][2], x, h) + _d1(lambda s: law(x, s)[0][1], y, h)   # d sxy/dx + d syy/dy
        ddv = _d1(lambda s: law(s, y)[1][0], x, h) + _d1(lambda s: law(x, s)[1][1], y, h)
        rows_f.append((-dsx, -dsy, out.body_force_density[k]))
        rows_q.append((ddv, out.free_charge_density[k]))
        # the constitutive law substituted back: refsol's stress and D against the reduced law at exact (mpmath)
        # derivatives of the mpmath fields (1e-13)
        gu = [[mp.diff(lambda s: ux(s, y), x), mp.diff(lambda s: ux(x, s), y)],
              [mp.diff(lambda s: uy(s, y), x), mp.diff(lambda s: uy(x, s), y)]]
        gp = [mp.diff(lambda s: phi(s, y), x), mp.diff(lambda s: phi(x, s), y)]
        sig, D = _reduced_law(cr, er, epsr, gu, gp, mp)
        s_scale = float(max(abs(v) for v in sig))
        for (i, j), want in zip(((0, 0), (1, 1), (0, 1)), sig):
            assert abs(out.stress[k, i, j] - float(want)) <= 1e-13 * s_scale
        d_scale = float(max(abs(v) for v in D))
        for i in range(2):
            assert abs(out.electric_flux_density[k, i] - float(D[i])) <= 1e-13 * d_scale
    f_scale = max(max(abs(r[0]), abs(r[1])) for r in rows_f)
    q_scale = max(abs(r[0]) for r in rows_q)
    worst_f = max(max(abs(r[2][0] - float(r[0])), abs(r[2][1] - float(r[1]))) for r in rows_f) / float(f_scale)
    worst_q = max(abs(r[1] - float(r[0])) for r in rows_q) / float(q_scale)
    print(f"(a) manufactured {mat}: body force {worst_f:.1e}, free charge {worst_q:.1e} (of the largest term)")
    assert worst_f <= 1e-10 and worst_q <= 1e-10
    # exact fields at the points
    want_u = np.array([[float(ux(x, y)), float(uy(x, y))] for x, y in pts])
    want_p = np.array([float(phi(x, y)) for x, y in pts])
    assert np.max(np.abs(out.displacement - want_u)) <= 1e-13 * 1e-9
    assert np.max(np.abs(out.electric_potential - want_p)) <= 1e-13 * 10.0
    # (b) edge tractions and charges against sigma . n and -D . n from refsol's own fields
    edge = np.array([[0.0, 0.4e-3], [Lx, 0.7e-3], [0.6e-3, 0.0], [1.3e-3, Ly]])
    normals = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]])
    b = pz.manufactured_plane_strain_boundary(edge, length=(Lx, Ly), **_kw(m))
    f = pz.manufactured_plane_strain(edge, length=(Lx, Ly), **_kw(m))
    t_want = np.einsum("nij,nj->ni", f.stress[:, :2, :2], normals)
    q_want = -np.einsum("ni,ni->n", f.electric_flux_density, normals)
    assert np.max(np.abs(b.traction - t_want)) <= 1e-13 * np.max(np.abs(f.stress))
    assert np.max(np.abs(b.surface_charge_density - q_want)) <= 1e-13 * np.max(np.abs(f.electric_flux_density))


# ---- (e) refusals ------------------------------------------------------------------------------------------

M5H = MATERIALS["PZT-5H"]


def _bad_c():
    c = M5H.elasticity_tensor.copy()
    c[0, 1] *= 1.01
    return c


@pytest.mark.parametrize("call", [
    lambda: pz.thickness_mode([0.0], thickness=1e-3, kind="open", traction=1.0,
                              **dict(_kw(M5H), elasticity_tensor=_bad_c())),
    lambda: pz.thickness_mode([0.0], thickness=1e-3, kind="open", traction=1.0,
                              **dict(_kw(M5H), relative_permittivity=-np.eye(3))),
    lambda: pz.thickness_mode([0.0], thickness=0.0, kind="open", traction=1.0, **_kw(M5H)),
    lambda: pz.thickness_mode([0.0], thickness=1e-3, kind="closed", traction=1.0, **_kw(M5H)),
    lambda: pz.thickness_mode([0.0], thickness=1e-3, kind="voltage", traction=1.0, **_kw(M5H)),
    lambda: pz.thickness_mode([0.0], thickness=1e-3, kind="open", **_kw(M5H)),
    lambda: pz.thickness_mode([2e-3], thickness=1e-3, kind="open", traction=1.0, **_kw(M5H)),
    lambda: pz.thickness_mode([0.0], thickness=1e-3, kind="open", traction=float("nan"), **_kw(M5H)),
    lambda: pz.thickness_mode([0.0], thickness=True, kind="open", traction=1.0, **_kw(M5H)),
    lambda: pz.thickness_mode_resonance(thickness=1e-3, mass_density=0.0, **_kw(M5H)),
    lambda: pz.uniform_plane_strain([[0.0, 0.0]], displacement_gradient=np.eye(3), electric_field=EF, **_kw(M5H)),
    lambda: pz.uniform_plane_strain([[0.0, 0.0]], displacement_gradient=G, electric_field=EF,
                                    **dict(_kw(M5H), piezoelectric_stress_coefficient=np.zeros((2, 6)))),
    lambda: pz.uniform_plane_strain_boundary([[0.0, 0.0]], displacement_gradient=G, electric_field=EF,
                                             lower_corner_position=(0.0, 0.0), upper_corner_position=(1.0, 1.0),
                                             **_kw(M5H)),
    lambda: pz.uniform_plane_strain_boundary([[0.5, 0.5]], displacement_gradient=G, electric_field=EF,
                                             lower_corner_position=(0.0, 0.0), upper_corner_position=(1.0, 1.0),
                                             **_kw(M5H)),
    lambda: pz.manufactured_plane_strain([[3e-3, 0.0]], length=(2e-3, 1e-3), **_kw(M5H)),
    lambda: pz.manufactured_plane_strain([[0.0, 0.0]], length=(2e-3, -1e-3), **_kw(M5H)),
    lambda: pz.strain_charge_to_e_form(**dict(pz.PZT_5H, elastic_compliance=np.zeros((6, 6)))),
])
def test_e_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: pz.thickness_mode([0.0], thickness="1 mm", kind="open", traction=1.0, **_kw(M5H)),
    lambda: pz.uniform_plane_strain([[0.0, 0.0]], displacement_gradient=G, electric_field=("1 V/m", 0.0), **_kw(M5H)),
    lambda: pz.manufactured_plane_strain([[0.0, 0.0]], length=("2 mm", 1e-3), **_kw(M5H)),
])
def test_e_text_is_refused(call):
    with pytest.raises(TypeError):
        call()
