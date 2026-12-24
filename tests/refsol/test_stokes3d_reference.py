"""refsol.stokes3d against independent recomputations. Bounds fixed before the results (registration and its
correction before results):

(a) Beltrami and elliptic pipe: fields rewritten in mpmath (50 digits) from the source formulas and differenced with
    fourth-order central stencils, h = 1e-5 of the length scale. Momentum residual -mu Lap u + grad p - f and
    continuity <= 1e-12 of the largest term; refsol double values against mpmath <= 1e-13; Beltrami:
    (u . grad) u + grad p/rho = 0 and -mu Lap u = mu (d/l)^2 u, each <= 1e-12.
(b) Duct: the truncated sum (parabola + harmonic remainder) satisfies Lap u = -G/mu exactly; the mpmath difference
    residual <= 1e-12 of G/mu; refsol against the mpmath sum with the same terms <= 1e-13 of the scale.
(c) Duct truncation bounds: the actual difference between N and 4N terms <= the returned bound (velocity at 50
    points, flow rate, wall shear); the y- and z-expansions agree within their two bounds + 1e-14 of the scale.
(d) Flow rate against quadrature (duct <= 1e-12, ellipse <= 1e-13).
(e) Force balance: the wall shear integrated around the perimeter = G x area, <= 1e-12 (duct and ellipse).
(f) Reports: the circular limit against refsol.stokes.pipe_flow (<= 1e-14), the square-duct Darcy f Re, the
    plane-Poiseuille limit of a wide duct.
(g) Wall values: duct velocity on the walls is 0 (its series vanish term by term), ellipse <= 1e-14 of the scale.
(h) Refusals.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np
import pytest

from refsol import stokes as stokes2d
from refsol import stokes3d as s3

mp.mp.dps = 50
H = mp.mpf("1e-5")


def _fd1(f, x, h):
    return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)


def _fd2(f, x, h):
    return (-f(x + 2 * h) + 16 * f(x + h) - 30 * f(x) + 16 * f(x - h) - f(x - 2 * h)) / (12 * h * h)


def _shift(p, axis, d):
    q = list(p)
    q[axis] = q[axis] + d
    return q


def _partial(f, p, axis, h, second=False):
    g = lambda t: f(_shift(p, axis, t - p[axis]))
    return (_fd2 if second else _fd1)(g, p[axis], h)


# ---- Beltrami ---------------------------------------------------------------------------------------------------

ELL, U, MU, RHO = 0.02, 0.3, 1.5e-3, 998.0
A_, D_ = mp.pi / 4, mp.pi / 2


def _es_u(p):
    x, y, z = (mp.mpf(v) / ELL for v in p)

    def c(x1, x2, x3):
        return -A_ * (mp.exp(A_ * x1) * mp.sin(A_ * x2 + D_ * x3) + mp.exp(A_ * x3) * mp.cos(A_ * x1 + D_ * x2))
    return [U * c(x, y, z), U * c(y, z, x), U * c(z, x, y)]


def _es_p(p):
    x, y, z = (mp.mpf(v) / ELL for v in p)
    a, d = A_, D_
    return -RHO * U * U * (a * a / 2) * (
        mp.exp(2 * a * x) + mp.exp(2 * a * y) + mp.exp(2 * a * z)
        + 2 * mp.sin(a * x + d * y) * mp.cos(a * z + d * x) * mp.exp(a * (y + z))
        + 2 * mp.sin(a * y + d * z) * mp.cos(a * x + d * y) * mp.exp(a * (z + x))
        + 2 * mp.sin(a * z + d * x) * mp.cos(a * y + d * z) * mp.exp(a * (x + y)))


BELTRAMI_PTS = np.array([[0.0, 0.0, 0.0], [0.013, -0.007, 0.004], [-0.019, 0.011, -0.016], [0.02, 0.02, -0.02],
                         [0.005, 0.017, 0.009]])


def test_beltrami():
    r = s3.beltrami_flow(BELTRAMI_PTS, length=ELL, characteristic_velocity=U, dynamic_viscosity=MU,
                         mass_density=RHO)
    h = H * ELL
    mom, cont, ns, lap = [], [], [], []
    for n, q in enumerate(BELTRAMI_PTS):
        p = [mp.mpf(v) for v in q]
        u = _es_u(p)
        # refsol double values against the mpmath rewrite
        for i in range(3):
            assert abs(r.velocity[n, i] - float(u[i])) <= 1e-13 * U
        assert abs(r.pressure[n] - float(_es_p(p))) <= 1e-13 * RHO * U * U
        grad = [[_partial(lambda pp, i=i: _es_u(pp)[i], p, j, h) for j in range(3)] for i in range(3)]
        lapl = [sum(_partial(lambda pp, i=i: _es_u(pp)[i], p, j, h, True) for j in range(3)) for i in range(3)]
        gp = [_partial(_es_p, p, j, h) for j in range(3)]
        for i in range(3):
            visc, pres, f = -MU * lapl[i], gp[i], mp.mpf(r.body_force_density[n, i])
            mom.append((abs(visc + pres - f), max(abs(visc), abs(pres), abs(f))))
            conv = sum(u[j] * grad[i][j] for j in range(3))
            ns.append((abs(RHO * conv + gp[i]), max(abs(RHO * conv), abs(gp[i]))))
            lap.append((abs(-MU * lapl[i] - MU * (D_ / ELL) ** 2 * u[i]), abs(MU * lapl[i])))
        cont.append((abs(grad[0][0] + grad[1][1] + grad[2][2]), max(abs(grad[i][i]) for i in range(3))))
    for rows in (mom, cont, ns, lap):
        scale = max(s for _, s in rows)
        assert max(e for e, _ in rows) <= mp.mpf("1e-12") * scale


# ---- elliptic pipe ----------------------------------------------------------------------------------------------

A_E, B_E, G, MUP = 0.003, 0.0012, 250.0, 1e-3
K_E = mp.mpf(A_E) ** 2 * mp.mpf(B_E) ** 2 / (mp.mpf(A_E) ** 2 + mp.mpf(B_E) ** 2)


def _ell_u(p):
    x, y = p
    return G / (2 * mp.mpf(MUP)) * K_E * (1 - (x / A_E) ** 2 - (y / B_E) ** 2)


def test_elliptic_pipe():
    pts = np.array([[0.0, 0.0], [0.001, 0.0004], [-0.0025, 0.0003], [0.0, -0.0011]])
    r = s3.elliptic_pipe(pts, length=(2 * A_E, 2 * B_E), pressure_gradient=G, dynamic_viscosity=MUP)
    h = H * B_E
    scale = G / (2 * MUP) * float(K_E)
    res = []
    for n, q in enumerate(pts):
        p = [mp.mpf(v) for v in q]
        assert abs(r.velocity[n] - float(_ell_u(p))) <= 1e-13 * scale
        lap = _partial(_ell_u, p, 0, h, True) + _partial(_ell_u, p, 1, h, True)
        res.append(abs(MUP * lap + G))
    assert max(res) <= mp.mpf("1e-12") * G
    # (g) wall
    th = np.linspace(0, 2 * np.pi, 13)
    wall = np.column_stack([A_E * np.cos(th), B_E * np.sin(th)])
    rw = s3.elliptic_pipe(wall, length=(2 * A_E, 2 * B_E), pressure_gradient=G, dynamic_viscosity=MUP)
    assert np.max(np.abs(rw.velocity)) <= 1e-14 * scale
    # (d) flow rate by mpmath quadrature
    q = mp.quad(lambda x: mp.quad(lambda y: _ell_u([x, y]),
                                  [-B_E * mp.sqrt(1 - (x / A_E) ** 2), B_E * mp.sqrt(1 - (x / A_E) ** 2)]), [-A_E, A_E])
    assert abs(r.volumetric_flow_rate - float(q)) <= 1e-13 * float(q)
    # wall shear: normal derivative by differences, and (e) the force balance
    ws = s3.elliptic_pipe_wall_shear(wall[:-1], length=(2 * A_E, 2 * B_E), pressure_gradient=G,
                                     dynamic_viscosity=MUP)
    for n, (x, y) in enumerate(wall[:-1]):
        nx, ny = x / A_E ** 2, y / B_E ** 2
        norm = math.hypot(nx, ny)
        p = [mp.mpf(x), mp.mpf(y)]
        dudn = (_partial(_ell_u, p, 0, h) * nx + _partial(_ell_u, p, 1, h) * ny) / norm
        assert abs(ws.wall_shear_stress[n] - float(-MUP * dudn)) <= 1e-12 * G * A_E
    m = 400
    tt = 2 * np.pi * np.arange(m) / m
    xs, ys = A_E * np.cos(tt), B_E * np.sin(tt)
    tau = s3.elliptic_pipe_wall_shear(np.column_stack([xs, ys]), length=(2 * A_E, 2 * B_E), pressure_gradient=G,
                                      dynamic_viscosity=MUP).wall_shear_stress
    ds = np.hypot(A_E * np.sin(tt), B_E * np.cos(tt)) * 2 * np.pi / m           # periodic trapezoid
    assert abs(np.sum(tau * ds) - G * math.pi * A_E * B_E) <= 1e-12 * G * math.pi * A_E * B_E


def test_circle_limit_report():
    R = 0.002
    pts = np.array([[0.0, 0.0], [0.0007, 0.001], [0.0015, -0.0003]])
    e = s3.elliptic_pipe(pts, length=(2 * R, 2 * R), pressure_gradient=G, dynamic_viscosity=MUP)
    rr = np.hypot(pts[:, 0], pts[:, 1])
    c = stokes2d.pipe_flow(np.column_stack([rr, np.full(3, 0.5)]), dynamic_viscosity=MUP, pressure_gradient=G,
                           radius=R, length=1.0)
    assert np.max(np.abs(e.velocity - c.velocity[:, 1])) <= 1e-14 * np.max(c.velocity[:, 1])
    assert abs(e.volumetric_flow_rate - c.volumetric_flow_rate) <= 1e-14 * c.volumetric_flow_rate


# ---- rectangular duct -------------------------------------------------------------------------------------------

LY, LZ, GD, MUD = 0.004, 0.0025, 120.0, 2e-3
AD, BD = mp.mpf(LY) / 2, mp.mpf(LZ) / 2
SCALE = GD * min(LY, LZ) ** 2 / 4 / MUD


def _duct_mp(y, z, a, b, n):
    """y-expansion with odd indices up to n (half-widths a in y, b in z), in mpmath."""
    c = 16 * a * a * GD / (MUD * mp.pi ** 3)
    tot = mp.mpf(0)
    for i in range(1, n + 1, 2):
        s = i * mp.pi / (2 * a)
        tot += (-1) ** ((i - 1) // 2) * mp.cosh(s * z) / mp.cosh(s * b) * mp.cos(s * y) / mp.mpf(i) ** 3
    return GD / (2 * mp.mpf(MUD)) * (a * a - y * y) - c * tot


def _which(y, z):
    """The expansion refsol uses at (y, z): 'y' or 'z'."""
    return "y" if (float(BD) - abs(z)) / float(AD) >= (float(AD) - abs(y)) / float(BD) else "z"


def _duct_mp_point(y, z, n):
    y, z = mp.mpf(y), mp.mpf(z)
    return _duct_mp(y, z, AD, BD, n) if _which(float(y), float(z)) == "y" else _duct_mp(z, y, BD, AD, n)


RNG = np.random.default_rng(3)
DUCT_PTS = np.column_stack([RNG.uniform(-0.95, 0.95, 50) * LY / 2, RNG.uniform(-0.95, 0.95, 50) * LZ / 2])


def _duct(pts):
    return s3.rectangular_duct(pts, length=(LY, LZ), pressure_gradient=GD, dynamic_viscosity=MUD)


def test_duct_pde_and_values():
    r = _duct(DUCT_PTS[:8])
    for n, (y, z) in enumerate(DUCT_PTS[:8]):
        N = int(r.term_count[n])
        f = lambda p: _duct_mp_point(p[0], p[1], N)
        p = [mp.mpf(y), mp.mpf(z)]
        assert abs(r.velocity[n] - float(f(p))) <= 1e-13 * SCALE
        h = H * mp.mpf(min(LY, LZ))
        lap = _partial(f, p, 0, h, True) + _partial(f, p, 1, h, True)
        assert abs(lap + GD / mp.mpf(MUD)) <= mp.mpf("1e-12") * GD / MUD


def test_duct_truncation_bounds():
    r = _duct(DUCT_PTS)
    for n, (y, z) in enumerate(DUCT_PTS):
        N = int(r.term_count[n])
        d = abs(_duct_mp_point(y, z, N) - _duct_mp_point(y, z, 4 * N + 1))
        assert d <= r.truncation_bound[n]
    # the two expansions agree (each with its own bound at 4x the terms of refsol's choice)
    for y, z in DUCT_PTS[:10]:
        yy, zz = mp.mpf(y), mp.mpf(z)
        uy = _duct_mp(yy, zz, AD, BD, 801)
        uz = _duct_mp(zz, yy, BD, AD, 801)
        c_y = 16 * AD ** 2 * GD / (MUD * mp.pi ** 3)
        c_z = 16 * BD ** 2 * GD / (MUD * mp.pi ** 3)
        bound = c_y / (4 * 801 ** 2) + c_z / (4 * 801 ** 2)
        assert abs(uy - uz) <= bound + mp.mpf("1e-14") * SCALE
    # flow rate: N against 4N terms
    a, b = sorted((AD, BD))                                   # the orientation refsol sums in (a the smaller)
    cq = 4 * b * a ** 3 * GD / (3 * mp.mpf(MUD))

    def q(n):
        return cq * (1 - 192 * a / (mp.pi ** 5 * b) * mp.fsum(mp.tanh(i * mp.pi * b / (2 * a)) / mp.mpf(i) ** 5
                                                                for i in range(1, n + 1, 2)))
    n = r.flow_rate_term_count
    k = mp.pi * b / (2 * a)
    tail = mp.fsum(2 / (mp.exp(2 * k * i) + 1) / mp.mpf(i) ** 5 for i in range(n + 2, 4 * n + 3, 2))
    assert cq * 192 * a / (mp.pi ** 5 * b) * tail <= r.flow_rate_truncation_bound
    qref = q(200001)
    assert abs(r.volumetric_flow_rate - float(qref)) <= 1e-13 * float(qref)


def _shear_mp(along, half_along, h, n):
    tot = mp.fsum(mp.cosh(j * mp.pi / (2 * h) * along) / mp.cosh(j * mp.pi / (2 * h) * half_along) / mp.mpf(j) ** 2
                  for j in range(1, n + 1, 2))
    return GD * h - 8 * h * GD / mp.pi ** 2 * tot


WALL_PTS = np.array([[0.0, LZ / 2], [0.0011, -LZ / 2], [-0.0019, LZ / 2], [LY / 2, 0.0], [-LY / 2, 0.0009],
                     [LY / 2, -0.0012]])


def test_duct_wall_shear_bounds():
    w = s3.rectangular_duct_wall_shear(WALL_PTS, length=(LY, LZ), pressure_gradient=GD, dynamic_viscosity=MUD)
    for n, (y, z) in enumerate(WALL_PTS):
        N = int(w.term_count[n])
        if abs(z) == LZ / 2:
            a1, a2 = _shear_mp(mp.mpf(y), AD, BD, N), _shear_mp(mp.mpf(y), AD, BD, 4 * N + 1)
        else:
            a1, a2 = _shear_mp(mp.mpf(z), BD, AD, N), _shear_mp(mp.mpf(z), BD, AD, 4 * N + 1)
        assert abs(a1 - a2) <= w.truncation_bound[n]
        assert abs(w.wall_shear_stress[n] - float(a1)) <= 1e-13 * GD * float(max(AD, BD))
        # the wall shear as -mu du/dn of the velocity series (normal derivative by differences into the fluid)
        h = H * mp.mpf(min(LY, LZ))
        if abs(z) == LZ / 2:
            f = lambda t: _duct_mp(t, mp.mpf(y), BD, AD, 4 * N + 1)        # z-expansion, t = z
            zz = mp.mpf(z)
            d = (-3 * f(zz) + 4 * f(zz - mp.sign(zz) * h) - f(zz - 2 * mp.sign(zz) * h)) / (2 * h)
        else:
            f = lambda t: _duct_mp(t, mp.mpf(z), AD, BD, 4 * N + 1)        # y-expansion, t = y
            yy = mp.mpf(y)
            d = (-3 * f(yy) + 4 * f(yy - mp.sign(yy) * h) - f(yy - 2 * mp.sign(yy) * h)) / (2 * h)
        # added at implementation, before results: the wall formula against a one-sided second-order difference of
        # the velocity series (truncation ~ h^2 |u'''|/|u'| ~ 1e-10, bound 1e-6)
        assert abs(w.wall_shear_stress[n] - float(MUD * d)) <= 1e-6 * w.wall_shear_stress[n]


def _graded_gauss(lo, hi, levels=30, order=20):
    """Composite Gauss-Legendre on [lo, hi], each half graded geometrically towards its end (the corners)."""
    g, w = np.polynomial.legendre.leggauss(order)
    mid, half = (lo + hi) / 2, (hi - lo) / 2
    marks = [0.0] + [half * (1 - 2.0 ** (-k)) for k in range(1, levels)] + [half]   # distance from mid
    xs, ws = [], []
    for k in range(len(marks) - 1):
        d0, d1 = marks[k], marks[k + 1]
        for sgn in (1, -1):
            a, b = sorted((mid + sgn * d0, mid + sgn * d1))
            xs.append((b - a) / 2 * g + (b + a) / 2)
            ws.append((b - a) / 2 * w)
    return np.concatenate(xs), np.concatenate(ws)


@pytest.mark.slow
def test_duct_force_balance():
    # about a minute: graded points come within 2^-30 of the corners, where the shear series need up to 2e6 terms
    a, b = LY / 2, LZ / 2
    ys, wy = _graded_gauss(-a, a)
    zs, wz = _graded_gauss(-b, b)
    top = s3.rectangular_duct_wall_shear(np.column_stack([ys, np.full_like(ys, b)]), length=(LY, LZ),
                                         pressure_gradient=GD, dynamic_viscosity=MUD).wall_shear_stress
    side = s3.rectangular_duct_wall_shear(np.column_stack([np.full_like(zs, a), zs]), length=(LY, LZ),
                                          pressure_gradient=GD, dynamic_viscosity=MUD).wall_shear_stress
    total = 2 * np.sum(top * wy) + 2 * np.sum(side * wz)
    assert abs(total - GD * LY * LZ) <= 1e-12 * GD * LY * LZ


@pytest.mark.slow
def test_duct_flow_rate_quadrature():
    # flow rate: inner integral over y term by term (exact), outer over z by mpmath quadrature
    A, B = AD, BD
    c = 16 * A * A * GD / (MUD * mp.pi ** 3)
    n = 4001

    def qz(z):
        s = mp.fsum(mp.cosh(k * z) * factor for k, factor in terms)
        return GD / (2 * mp.mpf(MUD)) * (4 * A ** 3 / 3) - c * s
    mp.mp.dps = 25
    rates = [(i, i * mp.pi / (2 * A)) for i in range(1, n + 1, 2)]
    terms = [(k, 2 / (mp.cosh(k * B) * k * mp.mpf(i) ** 3)) for i, k in rates]
    q = mp.quad(qz, [-B, 0, B])
    mp.mp.dps = 50
    r = _duct(np.zeros((1, 2)))
    assert abs(r.volumetric_flow_rate - float(q)) <= 1e-12 * float(q)


def test_duct_reports():
    r = s3.rectangular_duct(np.zeros((1, 2)), length=(1.0, 1.0), pressure_gradient=1.0, dynamic_viscosity=1.0)
    u_mean = r.volumetric_flow_rate / 1.0
    d_h = 4 * 1.0 / 4.0
    fre = 2 * 1.0 * d_h ** 2 / (1.0 * u_mean)
    print(f"\nsquare duct: Darcy f Re (D_h = 4 A/P) = {fre:.6f} (literature 56.91; Fanning {fre / 4:.6f})")
    assert abs(fre - 56.91) <= 0.005
    wide = s3.rectangular_duct(np.zeros((1, 2)), length=(1.0, 40.0), pressure_gradient=1.0, dynamic_viscosity=1.0)
    print(f"aspect 40: centre velocity / plane Poiseuille = {wide.velocity[0] / 0.125:.15f}")
    assert abs(wide.velocity[0] / 0.125 - 1) <= 1e-12


def test_duct_walls_zero():
    a, b = LY / 2, LZ / 2
    pts = np.array([[a, 0.0], [-a, 0.0007], [0.001, b], [-0.0013, -b], [a, b]])
    assert np.all(_duct(pts).velocity == 0.0)


# ---- refusals ---------------------------------------------------------------------------------------------------

D = dict(length=(LY, LZ), pressure_gradient=GD, dynamic_viscosity=MUD)


@pytest.mark.parametrize("call", [
    lambda: s3.rectangular_duct([[0.0, 0.0]], **dict(D, length=(0.0, LZ))),
    lambda: s3.rectangular_duct([[0.0, 0.0]], **dict(D, dynamic_viscosity=-1.0)),
    lambda: s3.rectangular_duct([[0.0, 0.0]], **dict(D, pressure_gradient=float("nan"))),
    lambda: s3.rectangular_duct([[LY, 0.0]], **D),
    lambda: s3.rectangular_duct([[0.0, 0.0, 0.0]], **D),
    lambda: s3.rectangular_duct([[0.0, 0.0]], **dict(D, dynamic_viscosity=True)),
    lambda: s3.rectangular_duct_wall_shear([[0.0, 0.0]], **D),
    lambda: s3.rectangular_duct_wall_shear([[LY / 2, LZ / 2]], **D),
    lambda: s3.elliptic_pipe([[A_E, B_E]], length=(2 * A_E, 2 * B_E), pressure_gradient=G, dynamic_viscosity=MUP),
    lambda: s3.elliptic_pipe_wall_shear([[0.0, 0.0]], length=(2 * A_E, 2 * B_E), pressure_gradient=G,
                                        dynamic_viscosity=MUP),
    lambda: s3.beltrami_flow([[0.0, 0.0, 0.0]], length=0.0, characteristic_velocity=U, dynamic_viscosity=MU,
                             mass_density=RHO),
    lambda: s3.beltrami_flow([[0.0, 0.0]], length=ELL, characteristic_velocity=U, dynamic_viscosity=MU,
                             mass_density=RHO),
    lambda: s3.beltrami_flow([[0.0, 0.0, 0.0]], length=ELL, characteristic_velocity=U, dynamic_viscosity=MU,
                             mass_density=float("inf")),
])
def test_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: s3.rectangular_duct([[0.0, 0.0]], **dict(D, length=("4 mm", LZ))),
    lambda: s3.elliptic_pipe([[0.0, 0.0]], length=(2 * A_E, 2 * B_E), pressure_gradient="250 Pa/m",
                             dynamic_viscosity=MUP),
    lambda: s3.beltrami_flow([[0.0, 0.0, 0.0]], length=ELL, characteristic_velocity="0.3 m/s", dynamic_viscosity=MU,
                             mass_density=RHO),
])
def test_text_is_refused(call):
    with pytest.raises(TypeError):
        call()


def _duct_np(y, z, a, b, n):
    """y-expansion with odd indices up to n in double precision with math.fsum (for sums too long for mpmath)."""
    i = np.arange(1, n + 1, 2, dtype=float)
    s = i * np.pi / (2 * a)
    sign = np.where(((i - 1) / 2) % 2 == 0, 1.0, -1.0)
    ratio = np.exp(s * (abs(z) - b)) * (1 + np.exp(-2 * s * abs(z))) / (1 + np.exp(-2 * s * b))
    c = 16 * a * a * GD / (MUD * np.pi ** 3)
    return GD / (2 * MUD) * (a * a - y * y) - c * math.fsum(sign * ratio * np.cos(s * y) / i ** 3)


def test_duct_term_cap_points():
    """Points next to a corner reach the 2e6-term cap; the returned bound still covers the change to 4N terms."""
    a, b = LY / 2, LZ / 2
    pts = np.array([[a * (1 - 1e-7), b * (1 - 1e-7)], [-a * (1 - 3e-8), b * (1 - 2e-8)]])
    r = _duct(pts)
    for n, (y, z) in enumerate(pts):
        N = int(r.term_count[n])
        print(f"\ncap check: point ({y:.9e}, {z:.9e}) terms {N} bound {r.truncation_bound[n]:.3e} "
              f"(scale {SCALE:.3e})")
        assert N == s3.TERM_LIMIT
        if _which(y, z) == "y":
            d = abs(_duct_np(y, z, LY / 2, LZ / 2, N) - _duct_np(y, z, LY / 2, LZ / 2, 4 * N + 1))
        else:
            d = abs(_duct_np(z, y, LZ / 2, LY / 2, N) - _duct_np(z, y, LZ / 2, LY / 2, 4 * N + 1))
        assert d <= r.truncation_bound[n] + 1e-16 * SCALE        # rounding of the double sums
        assert abs(r.velocity[n]) <= 1e-9 * SCALE                 # next to the corner the velocity is tiny


def test_duct_expansion_switch_is_continuous():
    """On (b - |z|)/a = (a - |y|)/b the choice of expansion flips; both expansions agree there and the values on
    the two sides are continuous within the bounds."""
    a, b = LY / 2, LZ / 2
    rows = []
    for y in (0.0, 0.3 * a, 0.7 * a, 0.95 * a):
        z = b - a * (a - y) / b                                   # the switching line
        if not 0 <= z < b:
            continue
        for eps in (-1e-13, 1e-13):
            rows.append((y, z + eps))
    pts = np.array(rows)
    r = _duct(pts)
    for k in range(0, len(pts), 2):
        assert _which(*pts[k]) != _which(*pts[k + 1])
        # each side against one fixed expansion (y) with many terms: no jump beyond the bounds
        for j in (k, k + 1):
            y, z = (mp.mpf(v) for v in pts[j])
            n = 4001
            c = 16 * AD ** 2 * GD / (MUD * mp.pi ** 3)
            delta = BD - abs(z)                                   # > 0 on the switching line away from the corner
            ref_bound = c * 2 * mp.exp(-(n + 2) * mp.pi / (2 * AD) * delta) / ((n + 2) ** 3
                                                                             * (1 - mp.exp(-mp.pi / AD * delta)))
            assert abs(r.velocity[j] - float(_duct_mp(y, z, AD, BD, n))) <= r.truncation_bound[j] + ref_bound \
                + 1e-14 * SCALE
    for y, z in pts:
        yy, zz = mp.mpf(y), mp.mpf(z)
        uy = _duct_mp(yy, zz, AD, BD, 801)
        uz = _duct_mp(zz, yy, BD, AD, 801)
        bound = 16 * (AD ** 2 + BD ** 2) * GD / (MUD * mp.pi ** 3) / (4 * 801 ** 2)
        assert abs(uy - uz) <= bound + mp.mpf("1e-14") * SCALE


@pytest.mark.parametrize("length", [(1.0, 0.05), (0.3, 0.3), (0.01, 0.07), (2.0, 7.0)])
def test_duct_flow_rate_bound_new_parameters(length):
    """Cases chosen after the flow-rate tail was changed and before computing them (G = mu = 1): the returned bound
    covers the actual tail to 4n terms, and Q matches the direct 200001-term series to 1e-13."""
    r = s3.rectangular_duct(np.zeros((1, 2)), length=length, pressure_gradient=1.0, dynamic_viscosity=1.0)
    a, b = sorted((mp.mpf(length[0]) / 2, mp.mpf(length[1]) / 2))   # the orientation refsol sums in
    n = r.flow_rate_term_count
    cq = 4 * b * a ** 3 / 3
    k = mp.pi * b / (2 * a)
    tail = cq * 192 * a / (mp.pi ** 5 * b) * mp.fsum(2 / (mp.exp(2 * k * i) + 1) / mp.mpf(i) ** 5
                                                    for i in range(n + 2, 4 * n + 3, 2))
    assert tail <= r.flow_rate_truncation_bound
    direct = cq * (1 - 192 * a / (mp.pi ** 5 * b) * mp.fsum(mp.tanh(k * i) / mp.mpf(i) ** 5
                                                           for i in range(1, 200002, 2)))
    assert abs(r.volumetric_flow_rate - float(direct)) <= 1e-13 * float(direct)
