# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks of the Richards-equation references in richards_references.py, each by an independent route.

The soil laws against Mualem's integral and central differences; the steady states against Darcy's law; the
Srivastava-Yeh type series against a numerical projection of its initial state and a Crank-Nicolson solution of
the same linear equation; Tracy's 2D series against the residual of its equation, its boundary data and its
initial state. Values printed to ten digits by the earlier evaluations of the same formulas are compared at the
precision they were printed with. No engine is imported.
"""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import solve_banded

import richards_references as rr


def relative(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b) / np.abs(b)))


# ------------------------------------------------------------------------------------------------ van Genuchten-Mualem
CELIA_POINTS = np.array([-0.1, -0.75, -1.0, -10.0])
# Se, theta, K (m/s), C (1/m) of the Celia soil, printed to ten or eleven significant digits.
CELIA_PRINTED = {
    "se": [0.9482081278, 0.3697961800, 0.2860355264, 0.0298374556],
    "theta": [0.3542233620, 0.2003657839, 0.1780854500, 0.1099367632],
    "k": [4.1802042503e-05, 2.8173871041e-07, 8.6079213773e-08, 3.1571291887e-12],
    "c": [2.5449676818e-01, 1.1321912024e-01, 6.9860418314e-02, 7.9296973087e-04],
}


def test_van_genuchten_values_of_the_celia_soil(record_property):
    soil = rr.CELIA_SOIL
    got = {"se": soil.effective_saturation(CELIA_POINTS), "theta": soil.water_content(CELIA_POINTS),
           "k": soil.conductivity(CELIA_POINTS), "c": soil.capacity(CELIA_POINTS)}
    # half a unit of the last printed digit: ten decimals for Se and theta, eleven significant digits for K and C
    gaps = {name: float(np.max(np.abs(got[name] - CELIA_PRINTED[name]))) for name in ("se", "theta")}
    gaps.update({name: relative(got[name], CELIA_PRINTED[name]) for name in ("k", "c")})
    record_property("celia_soil_printed_gaps", gaps)
    assert max(gaps.values()) <= 5e-11, gaps
    # Two of these values are also stated (to five digits) by an independent restatement of the case.
    assert round(float(soil.water_content(-0.75)), 5) == 0.20037
    assert round(float(soil.water_content(-10.0)), 5) == 0.10994


def test_van_genuchten_closed_forms_against_their_definitions():
    soil = rr.CELIA_SOIL
    tr, ts, al, n, m = 0.102, 0.368, 3.35, 2.0, 0.5
    h = CELIA_POINTS
    se = (1 + (al * np.abs(h)) ** n) ** (-m)
    assert relative(soil.water_content(h), tr + (ts - tr) * se) <= 1e-15
    plain = 9.22e-5 * se ** 0.5 * (1 - (1 - se ** (1 / m)) ** m) ** 2          # the textbook form, with cancellation
    assert relative(soil.conductivity(h), plain) <= 1e-12
    # Mualem's integral, Kr = Se^l [int_0^Se dx/|h(x)| / int_0^1 dx/|h(x)|]^2, by quadrature, for n = 2 and n = 1.5.
    for n_ in (2.0, 1.5):
        s = rr.VanGenuchtenMualemSoil(tr, ts, al, n_, 9.22e-5)
        m_ = 1 - 1 / n_
        inverse = lambda x: al / (x ** (-1 / m_) - 1) ** (1 / n_)                 # 1/|h| at saturation x
        whole = quad(inverse, 0, 1, limit=400, epsabs=0, epsrel=1e-12)[0]
        for hh in h:
            se_ = float(s.effective_saturation(hh))
            part = quad(inverse, 0, se_, limit=400, epsabs=0, epsrel=1e-12)[0]
            kr = se_ ** 0.5 * (part / whole) ** 2
            assert abs(float(s.conductivity(hh)) / 9.22e-5 - kr) <= 1e-9 * kr, (n_, hh)


def test_van_genuchten_capacity_is_the_derivative_of_theta():
    for soil in (rr.CELIA_SOIL, rr.VanGenuchtenMualemSoil(0.05, 0.43, 1.2, 1.4, 1e-6, -0.7)):
        for h in (*CELIA_POINTS, -0.02, -3.0):
            d = 1e-6 * abs(h)
            fd = (soil.water_content(h + d) - soil.water_content(h - d)) / (2 * d)
            assert abs(float(soil.capacity(h)) - fd) <= 1e-7 * abs(fd), h


def test_van_genuchten_saturated_branch():
    soil = rr.CELIA_SOIL
    h = np.array([0.0, 0.3, 5.0])
    assert np.all(soil.water_content(h) == 0.368) and np.all(soil.conductivity(h) == 9.22e-5)
    assert np.all(soil.capacity(h) == 0.0) and np.all(soil.effective_saturation(h) == 1.0)
    assert abs(float(soil.conductivity(-1e-9)) - 9.22e-5) <= 1e-6 * 9.22e-5
    assert abs(float(soil.water_content(-1e-9)) - 0.368) <= 1e-12


# ------------------------------------------------------------------------------------------------ Gardner
def test_gardner_functions():
    soil = rr.GardnerSoil(0.06, 0.40, 1.0, 1.0e-5)
    h = np.array([-0.5, -2.0, -7.0])
    assert relative(soil.conductivity(h), 1.0e-5 * np.exp(h)) <= 1e-15
    assert relative(soil.water_content(h), 0.06 + 0.34 * np.exp(h)) <= 1e-15
    for hh in h:
        d = 1e-6
        fd = (soil.water_content(hh + d) - soil.water_content(hh - d)) / (2 * d)
        assert abs(float(soil.capacity(hh)) - fd) <= 1e-8 * fd
        fk = (soil.kirchhoff_potential(hh + d) - soil.kirchhoff_potential(hh - d)) / (2 * d)
        assert abs(fk - float(soil.conductivity(hh))) <= 1e-8 * fk
    sat = np.array([0.0, 1.0])
    assert np.all(soil.conductivity(sat) == 1e-5) and np.all(soil.water_content(sat) == 0.40)
    assert np.all(soil.capacity(sat) == 0.0)
    assert abs(float(soil.kirchhoff_potential(-1e-12)) - float(soil.kirchhoff_potential(0.0))) <= 1e-16
    assert abs(float(soil.kirchhoff_potential(2.0)) - (1e-5 + 2e-5)) <= 1e-20
    assert soil.time_unit() == pytest.approx(34000.0, rel=1e-14)


# ------------------------------------------------------------------------------------------------ steady states
def darcy_downward_flux(soil, head, z, d=1e-5):
    """-q_z = K(h) (dh/dz + 1) by a central difference."""
    dh = (head(z + d) - head(z - d)) / (2 * d)
    return soil.conductivity(head(z)) * (dh + 1.0)


def test_free_drainage_and_water_table_steady_states():
    soil = rr.GardnerSoil(0.06, 0.40, 1.0, 1.0e-5)
    h = rr.free_drainage_head(soil, 0.5e-5)
    assert h == pytest.approx(math.log(0.5), rel=1e-15) and float(soil.conductivity(h)) == pytest.approx(0.5e-5)
    with pytest.raises(ValueError):
        rr.free_drainage_head(soil, 1.0e-5)
    for q in (0.1e-5, 0.5e-5, 0.9e-5):
        head = lambda z: rr.water_table_steady_head(soil, q, z)
        z = np.linspace(0.1, 9.9, 12)
        assert relative(darcy_downward_flux(soil, head, z), np.full_like(z, q)) <= 1e-9
        assert float(head(0.0)) == 0.0
    # the drained lysimeter, inflow 0.5 Ks, printed to ten digits
    lysimeter = rr.water_table_steady_head(soil, 0.5e-5, np.array([0.5, 1.0, 2.0, 5.0]))
    assert np.max(np.abs(lysimeter - [-0.2190701964, -0.3798854930, -0.5662191695, -0.6864318321])) <= 1e-10
    top = [float(rr.water_table_steady_head(soil, q, 10.0)) for q in (0.1e-5, 0.9e-5)]
    assert np.max(np.abs(np.array(top) - [-2.302177, -0.105355])) <= 1e-6


def test_layered_steady_state(record_property):
    lower, upper = rr.GardnerSoil(0.05, 0.40, 2.0, 1.0e-5), rr.GardnerSoil(0.05, 0.40, 0.5, 2.0e-6)
    layers, q = [(1.0, lower), (2.0, upper)], 1.0e-6
    h = rr.layered_steady_head(layers, q, np.array([0.0, 1.0, 2.0]))
    assert h[0] == 0.0
    assert abs(h[1] - (-0.7529856460)) <= 1e-10 and abs(h[2] - (-0.9788627339)) <= 1e-10
    assert float(lower.conductivity(h[1])) == pytest.approx(2.218018e-06, rel=1e-6)
    assert float(upper.conductivity(h[1])) == pytest.approx(1.372528e-06, rel=1e-6)
    for soil, z in ((lower, np.linspace(0.05, 0.95, 7)), (upper, np.linspace(1.05, 1.95, 7))):
        head = lambda zz: rr.layered_steady_head(layers, q, zz)
        assert relative(darcy_downward_flux(soil, head, z), np.full_like(z, q)) <= 1e-9
    # one layer is the water-table solution
    z = np.linspace(0, 2, 9)
    one = rr.layered_steady_head([(2.0, lower)], q, z)
    assert np.max(np.abs(one - rr.water_table_steady_head(lower, q, z))) <= 1e-15
    with pytest.raises(ValueError):
        rr.layered_steady_head(layers, q, np.array([2.5]))
    # LAY-W: the stored water of the stack per unit width; the reference's quadrature route, its closed form and an
    # independent quadrature written here (fixed Gauss-Legendre in each layer) agree
    by_quadrature = rr.layered_steady_water(layers, q, method="quadrature")
    closed = rr.layered_steady_water(layers, q)
    x, w = np.polynomial.legendre.leggauss(200)
    fixed = sum(float(np.sum(0.5 * (top - base) * w * soil.water_content(
        rr.layered_steady_head(layers, q, base + 0.5 * (top - base) * (x + 1)))))
        for base, (top, soil) in zip((0.0, 1.0), layers))
    record_property("lay_w_stored_water_m2_per_m", {"quadrature": by_quadrature, "closed": closed, "fixed": fixed})
    assert abs(closed - by_quadrature) <= 1e-13 * closed and abs(fixed - by_quadrature) <= 1e-13 * closed
    with pytest.raises(ValueError):
        rr.layered_steady_water(layers, q, method="trapezoid")


def test_rectangular_dam_discharge_and_the_rough_capillary_excess():
    ks, length, h1, h2 = 1e-5, 2.0, 1.0, 0.2
    q_d = rr.rectangular_dam_discharge(ks, length, h1, h2)
    assert q_d == pytest.approx(0.24 * ks, rel=1e-14)
    excess = [ks * (h1 - h2) / (alpha * length) / q_d for alpha in (5.0, 10.0, 20.0)]
    assert excess[0] == pytest.approx(1 / 3, rel=1e-12) and excess[-1] == pytest.approx(1 / 12, rel=1e-12)


# ------------------------------------------------------------------------------------------------ Srivastava-Yeh column
SY = rr.SY_COLUMN
SY_Z = np.array([0.0, 2.0, 5.0, 8.0, 9.5, 10.0])
# Kr at SY_Z printed to ten digits, at T = 0.25, 1, 4.
SY_PRINTED = {
    0.25: [1.0, 0.2218017549, 0.1060641523, 0.1021377237, 0.268182941, 0.460737437],
    1.0: [1.0, 0.2218018675, 0.1070221832, 0.2428934382, 0.5583797237, 0.6761537449],
    4.0: [1.0, 0.2742014431, 0.3751991676, 0.7102652029, 0.8286566951, 0.854608761],
}


def sy_crank_nicolson(scaled_times, cells=4000, steps=8000):
    """Kr at SY_Z by Crank-Nicolson with central differences, one run per time; the Robin row by a ghost node."""
    ls, qa, qb = SY.scaled_length, 0.1, 0.9
    z = np.linspace(0, ls, cells + 1)
    dz = z[1] - z[0]
    lo, di, up = 1 / dz ** 2 - 1 / (2 * dz), -2 / dz ** 2, 1 / dz ** 2 + 1 / (2 * dz)
    op = np.zeros((3, cells))
    op[0, :-1], op[1], op[2, 1:] = up, di, lo
    op[1, -1], op[2, -1] = di - 2 * dz * up, lo + up          # ghost: u_{N+1} = u_{N-1} + 2 dz (qb - u_N)
    const = np.zeros(cells)
    const[0], const[-1] = lo * 1.0, up * 2 * dz * qb
    out = {}
    for tend in scaled_times:
        dt = tend / steps
        ab = np.zeros((3, cells))
        ab[0, 1:] = -0.5 * dt * op[0, :-1]
        ab[1] = 1 - 0.5 * dt * op[1]
        ab[2, :-1] = -0.5 * dt * op[2, 1:]
        v = (qa + (1 - qa) * np.exp(-z))[1:]
        for _ in range(steps):
            lv = op[1] * v
            lv[1:] += op[2, 1:] * v[:-1]
            lv[:-1] += op[0, :-1] * v[1:]
            v = solve_banded((1, 1), ab, v + 0.5 * dt * (lv + 2 * const))
        out[tend] = np.interp(SY.soil.alpha * SY_Z, z, np.concatenate([[1.0], v]))
    return out


def test_sy_roots():
    lam = SY.roots(400)
    ls = SY.scaled_length
    assert np.max(np.abs(np.tan(lam * ls) + 2 * lam)) <= 1e-9 * np.max(lam)
    k = np.arange(1, 401)
    assert np.all(lam * ls > (k - 0.5) * math.pi) and np.all(lam * ls < k * math.pi)
    assert np.max(np.abs(lam[:5] - [0.26536624, 0.5454353755, 0.839134555, 1.1408626522, 1.4469868025])) <= 1e-10


def test_sy_coefficients_against_a_numerical_projection(record_property):
    """b_k = int e^(Z/2) (Kr_A - Kr_B) sin(l_k Z) dZ / int sin^2(l_k Z) dZ, by adaptive sine-weighted quadrature."""
    ls, terms = SY.scaled_length, 200
    lam = SY.roots(terms)
    f = lambda z: np.exp(z / 2) * (0.1 - 0.9) * (1 - np.exp(-z))
    num = np.array([quad(f, 0, ls, weight="sin", wvar=lm, limit=200, epsabs=0, epsrel=1e-12)[0] for lm in lam])
    den = ls / 2 - np.sin(2 * lam * ls) / (4 * lam)
    b = SY.coefficients(terms)
    gap = float(np.max(np.abs(num / den - b)) / np.max(np.abs(b)))
    # and in Kr, at the points and times of the Crank-Nicolson comparison
    zs = SY.soil.alpha * SY_Z
    kr_gap = max(float(np.max(np.abs(np.exp(-zs / 2 - tt / 4) * (np.sin(np.outer(zs, lam))
                                                                  @ ((num / den - b) * np.exp(-lam ** 2 * tt))))))
                 for tt in (0.25, 1.0, 4.0))
    record_property("sy_projection_gap", {"coefficients_relative": gap, "kr": kr_gap})
    assert gap <= 1e-13 and kr_gap <= 1e-13, (gap, kr_gap)


def test_sy_series_against_crank_nicolson(record_property):
    fd = sy_crank_nicolson((0.25, 1.0, 4.0))
    gaps = {}
    for tt, printed in SY_PRINTED.items():
        series = SY.relative_conductivity(SY_Z, tt * SY.soil.time_unit())
        assert np.max(np.abs(series - printed)) <= 1e-10, tt
        assert np.max(np.abs(series - SY.relative_conductivity(SY_Z, tt * SY.soil.time_unit(), terms=800))) <= 1e-15
        gaps[tt] = float(np.max(np.abs(series - fd[tt])))
    record_property("sy_crank_nicolson_gaps", gaps)
    assert max(gaps.values()) <= 1.3e-7, gaps


def test_sy_equation_boundary_and_initial_values(record_property):
    unit = SY.soil.time_unit()
    zs = np.linspace(0.5, 9.5, 10)
    worst = 0.0
    for tt in (0.1, 1.0, 4.0):
        kr = lambda z, t: SY.relative_conductivity(z, t * unit)
        d, dt = 1e-3, 1e-4 * tt
        k0 = kr(zs, tt)
        kzz = (kr(zs + d, tt) - 2 * k0 + kr(zs - d, tt)) / d ** 2
        kz = (kr(zs + d, tt) - kr(zs - d, tt)) / (2 * d)
        kt = (kr(zs, tt + dt) - kr(zs, tt - dt)) / (2 * dt)
        scale = np.max(np.abs(kzz)) + np.max(np.abs(kz)) + np.max(np.abs(kt))
        worst = max(worst, float(np.max(np.abs(kt - kzz - kz)) / scale))
        # the Robin row at the surface, by the termwise derivative of e^(-Z/2) sin(l Z)
        lam, b = SY.roots(), SY.coefficients()
        ls = SY.scaled_length
        e = b * np.exp(-lam ** 2 * tt)
        deriv = -(1 - 0.9) * math.exp(-ls) + math.exp(-ls / 2 - tt / 4) * np.sum(
            e * (lam * np.cos(lam * ls) - 0.5 * np.sin(lam * ls)))
        assert abs(deriv + float(kr(10.0, tt)) - 0.9) <= 1e-12
        assert float(kr(0.0, tt)) == 1.0
    record_property("sy_pde_residual", worst)
    assert worst <= 1e-6, worst
    # the initial state (the series converges there as the terms grow) and the final state
    z = np.array([0.0, 2.0, 5.0, 8.0, 9.5])
    initial = np.max(np.abs(SY.relative_conductivity(z, 0.0, terms=3000) - np.exp(SY.initial_head(z))))
    record_property("sy_initial_gap_3000_terms", float(initial))
    assert initial <= 1e-8
    assert np.max(np.abs(SY.pressure_head(SY_Z, 200 * unit) - SY.final_head(SY_Z))) <= 1e-14


# ------------------------------------------------------------------------------------------------ Tracy (2006)
def tracy_residual(case, t, terms=400, d=1e-3, dt_rel=1e-4):
    """Relative residual of div grad hbar + alpha d hbar/dz - c d hbar/dt at 7 x 7 interior points."""
    x, z = np.meshgrid(np.linspace(1.0, case.width - 1.0, 7), np.linspace(1.0, case.height - 1.0, 7))
    hb = lambda xx, zz, tt: case.hbar(xx, zz, tt, terms)
    centre = hb(x, z, t)
    lap = (hb(x + d, z, t) + hb(x - d, z, t) + hb(x, z + d, t) + hb(x, z - d, t) - 4 * centre) / d ** 2
    dz = (hb(x, z + d, t) - hb(x, z - d, t)) / (2 * d)
    if t is None:
        dht = np.zeros_like(centre)
    else:
        dt = dt_rel * t
        dht = (hb(x, z, t + dt) - hb(x, z, t - dt)) / (2 * dt)
    r = lap + case.alpha * dz - case.c * dht
    return float(np.max(np.abs(r)) / (np.max(np.abs(lap)) + case.alpha * np.max(np.abs(dz))
                                      + case.c * np.max(np.abs(dht))))


DRY, SMOOTH = rr.tracy_case(-10.0), rr.tracy_case(-2.0)


def test_tracy_constants():
    assert DRY.c == pytest.approx(1.5e4, rel=1e-14)
    assert DRY.slowest_decay_time == pytest.approx(9.3054e4, rel=1e-5)
    assert SMOOTH.slowest_decay_time == DRY.slowest_decay_time


def test_tracy_equation_residual(record_property):
    tau = DRY.slowest_decay_time
    residuals = {f"{case.reference_head:g}m_{frac}tau": tracy_residual(case, frac * tau)
                 for case in (DRY, SMOOTH) for frac in (0.05, 0.2, 1.0)}
    residuals.update({f"{case.reference_head:g}m_steady": tracy_residual(case, None) for case in (DRY, SMOOTH)})
    record_property("tracy_pde_residuals", residuals)
    assert max(residuals.values()) <= 1e-6, residuals


def test_tracy_values_and_boundary_data():
    tau = DRY.slowest_decay_time
    xs = np.array([0.0, 2.5, 5.0, 7.5, 10.0])
    printed = {   # h (m) of the dry case at z = 9, 7.5, 5, 2.5, t = 0.2 tau, printed to six or seven digits
        9.0: [-5.625204, -2.20476, -1.007995, -2.20476, -5.625204],
        7.5: [-6.750801, -4.492346, -3.45867, -4.492346, -6.750801],
        5.0: [-9.766197, -9.382477, -9.060659, -9.382477, -9.766197],
        2.5: [-9.999372, -9.998278, -9.997185, -9.998278, -9.999372],
    }
    for z, values in printed.items():
        assert np.max(np.abs(DRY.pressure_head(xs, np.full(5, z), 0.2 * tau) - values)) <= 1e-5, z
    steady = {7.5: [-2.254761, -1.40648, -0.812698, -1.40648, -2.254761],
              5.0: [-1.798806, -1.528447, -1.290321, -1.528447, -1.798806]}
    for z, values in steady.items():
        assert np.max(np.abs(DRY.pressure_head(xs, np.full(5, z)) - values)) <= 1e-5, z
    x = np.linspace(0, 10, 41)
    for case in (DRY, SMOOTH):
        for t in (None, 0.05 * tau, tau):
            top = case.pressure_head(x, np.full_like(x, 10.0), t)
            assert np.max(np.abs(top - case.top_head(x))) <= 1e-12
            assert np.max(np.abs(case.pressure_head(x, np.zeros_like(x), t) - case.reference_head)) <= 1e-12
            # no flow at x = 0 and x = a: the x-dependence is through cos(2 pi x/a) only
            d = 1e-4
            for edge, sign in ((0.0, 1.0), (10.0, -1.0)):
                one_sided = (case.pressure_head(edge + sign * d, 5.0, t) - case.pressure_head(edge, 5.0, t)) / d
                two_sided = (case.pressure_head(edge + sign * 2 * d, 5.0, t)
                             - case.pressure_head(edge, 5.0, t)) / (2 * d)
                assert abs(2 * one_sided - two_sided) <= 1e-6        # a zero slope leaves only the O(d) curvature term
        assert np.max(np.abs(case.pressure_head(x, np.full_like(x, 5.0), 60 * tau)
                             - case.pressure_head(x, np.full_like(x, 5.0)))) <= 1e-12
    assert float(DRY.top_head(5.0)) == pytest.approx(0.0, abs=1e-15)


def test_tracy_initial_state(record_property):
    x, z = np.meshgrid(np.linspace(0, 10, 11), np.linspace(0.5, 9.5, 10))
    gaps = {n: float(np.max(np.abs(DRY.hbar(x, z, 0.0, terms=n)))) for n in (400, 1600, 6400)}
    record_property("tracy_initial_gaps", gaps)
    assert gaps[400] <= 1.2e-2 and gaps[6400] <= 7.5e-4
    assert 3.5 <= gaps[400] / gaps[1600] <= 4.5 and 3.5 <= gaps[1600] / gaps[6400] <= 4.5
    tau = DRY.slowest_decay_time
    p = lambda n: DRY.pressure_head(np.array([0.0, 2.5, 5.0]), np.full(3, 7.5), 0.05 * tau, terms=n)
    assert np.max(np.abs(p(400) - p(1600))) <= 1e-12


def test_tracy_misprinted_gamma2_fails_the_equation(record_property):
    """For fault injection only: the variant without l_k^2 in g2 has the right steady state, but its residual is
    of order one and it does not start from h_r."""
    wrong = rr.TracyMisprintedGamma2(**{f: getattr(DRY, f) for f in DRY.__dataclass_fields__})
    tau = DRY.slowest_decay_time
    residual = tracy_residual(wrong, 0.2 * tau)
    x, z = np.meshgrid(np.linspace(0, 10, 11), np.linspace(0.5, 9.5, 10))
    start = float(np.max(np.abs(wrong.hbar(x, z, 0.0, terms=1600))))
    record_property("tracy_misprint", {"residual": residual, "initial_max_hbar": start})
    assert 0.9 <= residual <= 1.1, residual
    assert start >= 100.0, start
    xs = np.linspace(0, 10, 5)
    assert np.array_equal(wrong.hbar(xs, np.full(5, 5.0)), DRY.hbar(xs, np.full(5, 5.0)))


# ------------------------------------------------------------------------------------------------ profile measures
def test_front_depth():
    z = np.linspace(0.0, 1.0, 11)
    theta = np.where(z >= 0.55, 0.3, 0.1)
    theta[5] = 0.15                                   # z = 0.5
    assert rr.front_depth(z, theta, 0.2) == pytest.approx(1.0 - (0.5 + 0.05 / 0.15 * 0.1), rel=1e-14)
    assert rr.front_depth(z, np.full(11, 0.1), 0.2) is None
    assert rr.front_depth(z, theta, 0.2, top=2.0) == pytest.approx(2.0 - (0.5 + 0.05 / 0.15 * 0.1), rel=1e-14)
