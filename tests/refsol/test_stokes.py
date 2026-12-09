# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.stokes against criteria fixed before the results.

(a) The fields are written again here in mpmath (50 digits) and differenced with fourth-order central
    stencils (h = 1e-3 of the length scale): the momentum and continuity residuals are at most 1e-9 of each
    equation's largest term over the sample points (continuity: of U/l when every term vanishes); refsol's double
    values match the mpmath fields within 1e-13 of the largest component.
(b) Wall values within 1e-15 of the velocity scale; Kovasznay on the box boundary within 1e-13.
(c) Flow rates, wall shear stresses and moments recomputed by mpmath quadrature and differentiation, and
    Kovasznay's lambda by mpmath's root, within 1e-13.
(d) Zero-mean pressure within 1e-13 of the pressure scale.
(e) Refusals.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from refsol import stokes as st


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


def _d(f, x, h, order):
    """Fourth-order central difference of f at x (first or second derivative)."""
    if order == 1:
        return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)
    return (-f(x + 2 * h) + 16 * f(x + h) - 30 * f(x) + 16 * f(x - h) - f(x - 2 * h)) / (12 * h * h)


def _residuals(equations, floor=0):
    """equations: {name: list over points of term lists}; the largest |sum| over the largest |term|. The momentum
    components are one vector equation: their common scale is the largest term of all of them (a component whose
    terms all vanish, such as v in a channel, is measured against the same scale). ``floor`` is the physical scale
    mu U/l^2 for flows whose momentum terms all vanish (plane Couette flow)."""
    scale = max([abs(t) for rows in equations.values() for row in rows for t in row] + [floor])
    return {name: max(abs(sum(row)) for row in rows) / scale for name, rows in equations.items()}


# ---- channel ---------------------------------------------------------------------------------------------------

CHANNEL = [dict(mu=1e-3, G=12.0, U=0.05, L=2.0, h=0.1), dict(mu=2.5e-2, G=0.0, U=-0.3, L=1.0, h=0.02),
           dict(mu=1e-3, G=-4.0, U=0.0, L=0.5, h=0.05)]


def _channel_mp(c):
    mp = _mp()
    mu, G, U, L, h = (mp.mpf(c[k]) for k in ("mu", "G", "U", "L", "h"))
    u = lambda x, y: U * y / h + G * y * (h - y) / (2 * mu)
    v = lambda x, y: mp.mpf(0)
    p = lambda x, y: -G * x + G * L / 2
    return mp, mu, u, v, p


@pytest.mark.parametrize("c", CHANNEL)
def test_channel(c):
    mp, mu, u, v, p = _channel_mp(c)
    L, h = mp.mpf(c["L"]), mp.mpf(c["h"])
    s = h * mp.mpf("1e-3")
    pts = [(L * fx, h * fy) for fx, fy in ((mp.mpf("0.2"), mp.mpf("0.3")), (mp.mpf("0.5"), mp.mpf("0.5")),
                                           (mp.mpf("0.8"), mp.mpf("0.9")))]
    eq = {"x": [], "y": [], "div": []}
    for x, y in pts:
        uxx = _d(lambda t: u(t, y), x, s, 2)
        uyy = _d(lambda t: u(x, t), y, s, 2)
        vxx = _d(lambda t: v(t, y), x, s, 2)
        vyy = _d(lambda t: v(x, t), y, s, 2)
        eq["x"].append([-mu * uxx, -mu * uyy, _d(lambda t: p(t, y), x, s, 1)])
        eq["y"].append([-mu * vxx, -mu * vyy, _d(lambda t: p(x, t), y, s, 1)])
        eq["div"].append([_d(lambda t: u(t, y), x, s, 1), _d(lambda t: v(x, t), y, s, 1)])
    uscale = max(abs(u(0, h * t / 20)) for t in range(21))
    res = _residuals({k: eq[k] for k in ("x", "y")}, floor=mu * uscale / h ** 2)
    div = max(abs(sum(row)) for row in eq["div"]) / (uscale / h)
    print(f"(a) channel {c}: residuals {dict((k, float(r)) for k, r in res.items())}, div {float(div):.1e}")
    assert max(res.values()) <= 1e-9 and div <= 1e-9
    # refsol against the mpmath fields
    xy = np.array([[0.3 * c["L"], 0.0], [0.5 * c["L"], 0.37 * c["h"]], [c["L"], c["h"]], [0.0, 0.81 * c["h"]]])
    r = st.channel_flow(xy, dynamic_viscosity=c["mu"], pressure_gradient=c["G"], wall_velocity=c["U"],
                        length=(c["L"], c["h"]))
    want_u = np.array([[float(u(mp.mpf(a), mp.mpf(b))), 0.0] for a, b in xy])
    want_p = np.array([float(p(mp.mpf(a), mp.mpf(b))) for a, b in xy])
    assert np.max(np.abs(r.velocity - want_u)) <= 1e-13 * float(uscale)
    pscale = abs(c["G"]) * c["L"] / 2 or 1.0
    assert np.max(np.abs(r.pressure - want_p)) <= 1e-13 * pscale
    # (b) walls
    assert abs(r.velocity[0, 0]) <= 1e-15 * float(uscale) and abs(r.velocity[2, 0] - c["U"]) <= 1e-15 * float(uscale)
    # (c) flow rate and wall shear stresses
    q = mp.quad(lambda t: u(0, t), [0, h])
    assert r.volumetric_flow_rate_per_depth == _approx(float(q), rel=1e-13, abs=1e-13 * float(uscale * h))
    tb = mu * mp.diff(lambda t: u(0, t), 0)
    tt = -mu * mp.diff(lambda t: u(0, t), h)
    tscale = float(max(abs(tb), abs(tt)))
    assert abs(r.wall_shear_stress[0] - float(tb)) <= 1e-13 * tscale
    assert abs(r.wall_shear_stress[1] - float(tt)) <= 1e-13 * tscale
    # (d) zero-mean pressure over [0, L] x [0, h] (p depends on x only)
    mean = mp.quad(lambda t: p(t, 0), [0, L]) / L
    assert abs(mean) <= 1e-13 * pscale


# ---- pipe ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("mu, G, R, L", [(1e-3, 8.0, 0.01, 0.5), (0.9, -150.0, 0.2, 3.0)])
def test_pipe(mu, G, R, L):
    mp = _mp()
    m, g, rr, ll = (mp.mpf(v) for v in (mu, G, R, L))
    uz = lambda r, z: g * (rr ** 2 - r ** 2) / (4 * m)
    ur = lambda r, z: mp.mpf(0)
    p = lambda r, z: -g * z + g * ll / 2
    s = rr * mp.mpf("1e-3")
    eq = {"z": [], "r": [], "div": []}
    for fr, fz in (("0.2", "0.4"), ("0.55", "0.5"), ("0.9", "0.1")):
        r, z = rr * mp.mpf(fr), ll * mp.mpf(fz)
        eq["z"].append([-m * _d(lambda t: uz(t, z), r, s, 2), -m * _d(lambda t: uz(t, z), r, s, 1) / r,
                        -m * _d(lambda t: uz(r, t), z, s, 2), _d(lambda t: p(r, t), z, s, 1)])
        eq["r"].append([-m * _d(lambda t: ur(t, z), r, s, 2), -m * _d(lambda t: ur(t, z), r, s, 1) / r,
                        m * ur(r, z) / r ** 2, -m * _d(lambda t: ur(r, t), z, s, 2), _d(lambda t: p(t, z), r, s, 1)])
        eq["div"].append([_d(lambda t: ur(t, z), r, s, 1), ur(r, z) / r, _d(lambda t: uz(r, t), z, s, 1)])
    res = _residuals({k: eq[k] for k in ("z", "r")})
    uscale = abs(uz(0, 0))
    div = max(abs(sum(row)) for row in eq["div"]) / (uscale / rr)
    print(f"(a) pipe: residuals {dict((k, float(v)) for k, v in res.items())}, div {float(div):.1e}")
    assert max(res.values()) <= 1e-9 and div <= 1e-9
    pts = np.array([[0.0, 0.0], [0.3 * R, 0.6 * L], [R, L]])
    out = st.pipe_flow(pts, dynamic_viscosity=mu, pressure_gradient=G, radius=R, length=L)
    want = np.array([[0.0, float(uz(mp.mpf(a), mp.mpf(b)))] for a, b in pts])
    assert np.max(np.abs(out.velocity - want)) <= 1e-13 * float(uscale)
    assert abs(out.velocity[2, 1]) <= 1e-15 * float(uscale)
    pscale = abs(G) * L / 2
    assert np.max(np.abs(out.pressure - [float(p(mp.mpf(a), mp.mpf(b))) for a, b in pts])) <= 1e-13 * pscale
    Q = mp.quad(lambda t: 2 * mp.pi * t * uz(t, 0), [0, rr])
    assert out.volumetric_flow_rate == _approx(float(Q), rel=1e-13)
    tau = -m * mp.diff(lambda t: uz(t, 0), rr)               # drag on the wall along z
    assert out.wall_shear_stress == _approx(float(tau), rel=1e-13)
    assert abs(mp.quad(lambda t: p(0, t), [0, ll]) / ll) <= 1e-13 * pscale


# ---- Taylor-Couette ----------------------------------------------------------------------------------------------

TC = [dict(mu=1e-3, a=0.02, b=0.05, w1=10.0, w2=0.0, rho=1000.0), dict(mu=0.5, a=1.0, b=1.3, w1=-2.0, w2=3.0, rho=870.0)]


@pytest.mark.parametrize("c", TC)
def test_taylor_couette(c):
    mp = _mp()
    mu, a, b, w1, w2, rho = (mp.mpf(c[k]) for k in ("mu", "a", "b", "w1", "w2", "rho"))
    A = (w2 * b ** 2 - w1 * a ** 2) / (b ** 2 - a ** 2)
    B = (w1 - w2) * a ** 2 * b ** 2 / (b ** 2 - a ** 2)
    ut = lambda r: A * r + B / r
    ux = lambda x, y: -ut(mp.sqrt(x * x + y * y)) * y / mp.sqrt(x * x + y * y)
    uy = lambda x, y: ut(mp.sqrt(x * x + y * y)) * x / mp.sqrt(x * x + y * y)
    s = (b - a) * mp.mpf("1e-3")
    pts = [((a + (b - a) * mp.mpf(fr)) * mp.cos(t), (a + (b - a) * mp.mpf(fr)) * mp.sin(t))
           for fr, t in (("0.2", mp.mpf("0.3")), ("0.5", mp.mpf("2.1")), ("0.8", mp.mpf("-1.2")))]
    eq = {"x": [], "y": [], "div": []}
    for x, y in pts:
        eq["x"].append([-mu * _d(lambda t: ux(t, y), x, s, 2), -mu * _d(lambda t: ux(x, t), y, s, 2)])
        eq["y"].append([-mu * _d(lambda t: uy(t, y), x, s, 2), -mu * _d(lambda t: uy(x, t), y, s, 2)])
        eq["div"].append([_d(lambda t: ux(t, y), x, s, 1), _d(lambda t: uy(x, t), y, s, 1)])
    res = _residuals({k: eq[k] for k in ("x", "y")})
    uscale = max(abs(ut(a)), abs(ut(b)), abs(ut((a + b) / 2)))
    div = max(abs(sum(row)) for row in eq["div"]) / (uscale / (b - a))
    # Navier-Stokes centrifugal pressure: dp/dr = rho u_theta^2 / r
    pns_raw = lambda r: rho * (A ** 2 * r ** 2 / 2 + 2 * A * B * mp.log(r) - B ** 2 / (2 * r ** 2))
    cmean = mp.quad(lambda r: pns_raw(r) * r, [a, b]) / ((b ** 2 - a ** 2) / 2)
    pns = lambda r: pns_raw(r) - cmean
    ns = [[_d(pns, r, s, 1), -rho * ut(r) ** 2 / r] for r in (a + (b - a) * mp.mpf(f) for f in ("0.2", "0.5", "0.8"))]
    res["ns_radial"] = _residuals({"ns": ns})["ns"]
    print(f"(a) Taylor-Couette: residuals {dict((k, float(v)) for k, v in res.items())}, div {float(div):.1e}")
    assert max(res.values()) <= 1e-9 and div <= 1e-9
    ang = np.array([0.4, 1.9, -2.7, 0.0])
    rad = np.array([c["a"], 0.5 * (c["a"] + c["b"]), c["b"], 0.7 * c["a"] + 0.3 * c["b"]])
    xy = np.stack([rad * np.cos(ang), rad * np.sin(ang)], -1)
    out = st.taylor_couette(xy, dynamic_viscosity=c["mu"], radius=(c["a"], c["b"]), angular_velocity=(c["w1"], c["w2"]))
    want = np.array([[float(ux(mp.mpf(px), mp.mpf(py))), float(uy(mp.mpf(px), mp.mpf(py)))] for px, py in xy])
    assert np.max(np.abs(out.velocity - want)) <= 1e-13 * float(uscale)
    assert np.all(out.pressure == 0.0)
    # (b) walls turn with the cylinders: u = Omega z x r
    for i, w in ((0, c["w1"]), (2, c["w2"])):
        wall = np.array([-w * xy[i, 1], w * xy[i, 0]])
        assert np.max(np.abs(out.velocity[i] - wall)) <= 1e-15 * float(uscale)
    # (c) moments: 2 pi a^2 tau_r_theta(a), tau_r_theta = mu r d(u_theta/r)/dr
    tau = lambda r: mu * r * mp.diff(lambda t: ut(t) / t, r)
    m_in, m_out = 2 * mp.pi * a ** 2 * tau(a), -2 * mp.pi * b ** 2 * tau(b)
    mscale = float(max(abs(m_in), abs(m_out)))
    assert abs(out.moment_per_depth[0] - float(m_in)) <= 1e-13 * mscale
    assert abs(out.moment_per_depth[1] - float(m_out)) <= 1e-13 * mscale
    # Navier-Stokes pressure (report only) against the mpmath one, and its zero mean (d)
    ns_out = st.taylor_couette(xy, dynamic_viscosity=c["mu"], radius=(c["a"], c["b"]),
                               angular_velocity=(c["w1"], c["w2"]), mass_density=c["rho"])
    pwant = np.array([float(pns(mp.mpf(float(v)))) for v in rad])
    pscale = float(max(abs(pns(a)), abs(pns(b))))
    assert np.max(np.abs(ns_out.pressure - pwant)) <= 1e-13 * pscale
    assert abs(mp.quad(lambda r: pns(r) * r, [a, b])) / ((b ** 2 - a ** 2) / 2) <= 1e-13 * pscale


# ---- Kovasznay -------------------------------------------------------------------------------------------------

KOV = [dict(mu=1e-3, rho=1000.0, U=0.04, ell=1.0), dict(mu=0.02, rho=1.2, U=3.0, ell=0.25)]


def _kov_mp(c):
    mp = _mp()
    mu, rho, U, ell = (mp.mpf(c[k]) for k in ("mu", "rho", "U", "ell"))
    re = rho * U * ell / mu
    lam = mp.findroot(lambda t: t * t - re * t - 4 * mp.pi ** 2, -1)
    lo, hi = (-ell / 2, -ell / 2), (ell, 3 * ell / 2)
    u = lambda x, y: U * (1 - mp.exp(lam * x / ell) * mp.cos(2 * mp.pi * y / ell))
    v = lambda x, y: U * lam / (2 * mp.pi) * mp.exp(lam * x / ell) * mp.sin(2 * mp.pi * y / ell)
    praw = lambda x: -rho * U ** 2 / 2 * mp.exp(2 * lam * x / ell)
    cmean = mp.quad(praw, [lo[0], hi[0]]) / (hi[0] - lo[0])
    p = lambda x, y: praw(x) - cmean
    return mp, mu, rho, U, ell, re, lam, lo, hi, u, v, p


@pytest.mark.parametrize("c", KOV)
def test_kovasznay(c):
    mp, mu, rho, U, ell, re, lam, lo, hi, u, v, p = _kov_mp(c)
    assert lam < 0 and abs(lam - (re / 2 - mp.sqrt(re ** 2 / 4 + 4 * mp.pi ** 2))) <= mp.mpf(10) ** -40 * abs(lam)
    s = ell * mp.mpf("1e-3")
    pts = [(ell * mp.mpf(fx), ell * mp.mpf(fy)) for fx, fy in (("-0.3", "0.1"), ("0.2", "0.7"), ("0.8", "1.3"))]
    eq = {"x": [], "y": [], "div": []}
    conv = []
    for x, y in pts:
        ux, uy_ = _d(lambda t: u(t, y), x, s, 1), _d(lambda t: u(x, t), y, s, 1)
        vx, vy = _d(lambda t: v(t, y), x, s, 1), _d(lambda t: v(x, t), y, s, 1)
        cx, cy = rho * (u(x, y) * ux + v(x, y) * uy_), rho * (u(x, y) * vx + v(x, y) * vy)
        conv.append((cx, cy))
        # Navier-Stokes: rho (u.grad) u + grad p - mu Laplacian u = 0
        eq["x"].append([cx, _d(lambda t: p(t, y), x, s, 1), -mu * _d(lambda t: u(t, y), x, s, 2),
                        -mu * _d(lambda t: u(x, t), y, s, 2)])
        eq["y"].append([cy, _d(lambda t: p(x, t), y, s, 1), -mu * _d(lambda t: v(t, y), x, s, 2),
                        -mu * _d(lambda t: v(x, t), y, s, 2)])
        eq["div"].append([ux, vy])
    res = _residuals(eq)
    print(f"(a) Kovasznay Re={float(re):.4g}: residuals {dict((k, float(v)) for k, v in res.items())}")
    assert max(res.values()) <= 1e-9
    ell_f = c["ell"]
    xy = np.array([[float(a), float(b)] for a, b in pts] + [[float(lo[0]), float(lo[1])], [float(hi[0]), 0.3 * ell_f],
                                                            [0.1 * ell_f, float(hi[1])], [float(lo[0]), 0.9 * ell_f]])
    out = st.kovasznay(xy, dynamic_viscosity=c["mu"], mass_density=c["rho"], characteristic_velocity=c["U"],
                       length=c["ell"], lower_corner_position=(float(lo[0]), float(lo[1])),
                       upper_corner_position=(float(hi[0]), float(hi[1])))
    want = np.array([[float(u(mp.mpf(a), mp.mpf(b))), float(v(mp.mpf(a), mp.mpf(b)))] for a, b in xy])
    uscale = float(np.max(np.abs(want)))
    assert np.max(np.abs(out.velocity - want)) <= 1e-13 * uscale           # includes the box boundary (b)
    pwant = np.array([float(p(mp.mpf(a), mp.mpf(b))) for a, b in xy])
    pscale = float(np.max(np.abs(pwant)))
    assert np.max(np.abs(out.pressure - pwant)) <= 1e-13 * pscale
    # the Stokes body force is -rho (u.grad) u (differenced in mpmath)
    fscale = max(float(max(abs(cx), abs(cy))) for cx, cy in conv)
    for k, (cx, cy) in enumerate(conv):
        assert abs(out.body_force_density[k, 0] + float(cx)) <= 1e-9 * fscale
        assert abs(out.body_force_density[k, 1] + float(cy)) <= 1e-9 * fscale
    # (d) zero mean over the box (p depends on x only)
    assert abs(mp.quad(lambda t: p(t, 0), [lo[0], hi[0]])) / (hi[0] - lo[0]) <= 1e-13 * pscale


def test_kovasznay_stokes_form():
    # -mu Laplacian u + grad p = f with refsol's f: the Stokes reading of the same fields
    c = KOV[0]
    mp, mu, rho, U, ell, re, lam, lo, hi, u, v, p = _kov_mp(c)
    s = ell * mp.mpf("1e-3")
    xy = np.array([[-0.3, 0.1], [0.2, 0.7], [0.8, 1.3]]) * c["ell"]
    out = st.kovasznay(xy, dynamic_viscosity=c["mu"], mass_density=c["rho"], characteristic_velocity=c["U"],
                       length=c["ell"], lower_corner_position=(-c["ell"] / 2, -c["ell"] / 2),
                       upper_corner_position=(c["ell"], 1.5 * c["ell"]))
    rows = {"x": [], "y": []}
    for k, (px, py) in enumerate(xy):
        x, y = mp.mpf(float(px)), mp.mpf(float(py))
        rows["x"].append([-mu * _d(lambda t: u(t, y), x, s, 2), -mu * _d(lambda t: u(x, t), y, s, 2),
                          _d(lambda t: p(t, y), x, s, 1), -mp.mpf(float(out.body_force_density[k, 0]))])
        rows["y"].append([-mu * _d(lambda t: v(t, y), x, s, 2), -mu * _d(lambda t: v(x, t), y, s, 2),
                          _d(lambda t: p(x, t), y, s, 1), -mp.mpf(float(out.body_force_density[k, 1]))])
    res = _residuals(rows)
    print(f"(a) Kovasznay Stokes form: {dict((k, float(v)) for k, v in res.items())}")
    assert max(res.values()) <= 1e-9


# ---- (e) refusals ----------------------------------------------------------------------------------------------

_CH = dict(dynamic_viscosity=1e-3, pressure_gradient=1.0, wall_velocity=0.0, length=(1.0, 0.1))
_TCK = dict(dynamic_viscosity=1e-3, radius=(1.0, 2.0), angular_velocity=(1.0, 0.0))
_KV = dict(dynamic_viscosity=1e-3, mass_density=1000.0, characteristic_velocity=0.04, length=1.0,
           lower_corner_position=(-0.5, -0.5), upper_corner_position=(1.0, 1.5))


@pytest.mark.parametrize("call", [
    lambda: st.channel_flow([[0.5, 0.05]], **dict(_CH, dynamic_viscosity=0.0)),
    lambda: st.channel_flow([[0.5, 0.05]], **dict(_CH, length=(1.0, -0.1))),
    lambda: st.channel_flow([[0.5, 0.2]], **_CH),
    lambda: st.channel_flow([[-0.1, 0.05]], **_CH),
    lambda: st.channel_flow([[0.5, 0.05]], **dict(_CH, pressure_gradient=float("nan"))),
    lambda: st.channel_flow([[0.5, 0.05]], **dict(_CH, wall_velocity=True)),
    lambda: st.pipe_flow([[0.0, 0.5]], dynamic_viscosity=1e-3, pressure_gradient=1.0, radius=0.0, length=1.0),
    lambda: st.pipe_flow([[0.2, 0.5]], dynamic_viscosity=1e-3, pressure_gradient=1.0, radius=0.1, length=1.0),
    lambda: st.taylor_couette([[1.5, 0.0]], **dict(_TCK, radius=(2.0, 1.0))),
    lambda: st.taylor_couette([[0.5, 0.0]], **_TCK),
    lambda: st.taylor_couette([[1.5, 0.0]], **dict(_TCK, mass_density=-1.0)),
    lambda: st.kovasznay([[0.0, 0.0]], **dict(_KV, mass_density=0.0)),
    lambda: st.kovasznay([[0.0, 0.0]], **dict(_KV, characteristic_velocity=-1.0)),
    lambda: st.kovasznay([[0.0, 0.0]], **dict(_KV, upper_corner_position=(-1.0, 1.5))),
    lambda: st.kovasznay([[2.0, 0.0]], **_KV),
    lambda: st.channel_flow([0.5, 0.05], **_CH),
])
def test_e_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: st.channel_flow([[0.5, 0.05]], **dict(_CH, dynamic_viscosity="1 mPa s")),
    lambda: st.pipe_flow([[0.0, 0.5]], dynamic_viscosity=1e-3, pressure_gradient="1 Pa/m", radius=0.1, length=1.0),
    lambda: st.taylor_couette([[1.5, 0.0]], **dict(_TCK, angular_velocity=("1 rad/s", 0.0))),
    lambda: st.kovasznay([[0.0, 0.0]], **dict(_KV, length="1 m")),
])
def test_e_text_is_refused(call):
    with pytest.raises(TypeError):
        call()
