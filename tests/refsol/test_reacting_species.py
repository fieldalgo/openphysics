# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.reacting_species against independent solutions.

The boundary-value references are checked against SciPy's ``solve_bvp`` (tol 1e-10, on the dimensionless problem) and ``quad``.
The rotating Gaussian is checked symbolically by SymPy (the PDE residual simplifies to zero). The
Taylor-Aris coefficient is checked against the exact polynomial integral ``1/210`` of its cell problem.
The Fisher-KPP speed and position are an asymptotic expansion: they are checked against the published three
terms (and the position against the speed by differencing), not against a numerical front.
"""
from fractions import Fraction

import numpy as np
import pytest
from scipy.integrate import quad, solve_bvp

from refsol import reacting_species as rs

BOUND = 1e-10


def _grid(length, n=401):
    x = np.linspace(0.0, length, n)
    return x, np.stack([x, np.zeros_like(x)], axis=-1)


@pytest.mark.parametrize("peclet", [1.0, 10.0, 200.0])
def test_danckwerts_profile_and_exit_ratio_against_solve_bvp(peclet):
    L, u, k = 0.1, 1e-3, 1e-2
    D = u * L / peclet
    ref = rs.danckwerts_reactor(length=L, advection_velocity=(u, 0.0), diffusion_coefficient=D, first_order_rate_constant=k,
                                reference_concentration=2.0)
    pe, da = u * L / D, k * L / u
    xi = np.linspace(0.0, 1.0, 2001)
    sol = solve_bvp(lambda xi, y: np.vstack([y[1], pe * y[1] + pe * da * y[0]]),
                    lambda a, b: np.array([a[0] - a[1] / pe - 2.0, b[1]]),
                    xi, np.vstack([np.full_like(xi, 2.0), np.zeros_like(xi)]), tol=1e-10, max_nodes=1000000)
    assert sol.status == 0, sol.message
    x, points = _grid(L, 2001)
    exact = ref.concentration(points)
    assert np.all(np.isfinite(exact))
    assert np.max(np.abs(sol.sol(x / L)[0] - exact)) <= BOUND * 2.0
    assert abs(exact[-1] / 2.0 - ref.exit_ratio) <= BOUND
    assert ref.peclet_number == pytest.approx(peclet) and ref.damkohler_number == pytest.approx(1.0)


@pytest.mark.parametrize("phi", [0.5, 2.0, 5.0])
def test_thiele_slab_and_cylinder_against_solve_bvp(phi):
    D, L = 1e-9, 1e-3
    k = D * (phi / L) ** 2
    slab = rs.thiele_slab(thickness=L, diffusion_coefficient=D, first_order_rate_constant=k, prescribed_concentration=3.0)
    xi = np.linspace(0.0, 1.0, 401)
    s = solve_bvp(lambda xi, y: np.vstack([y[1], phi ** 2 * y[0]]), lambda a, b: np.array([a[1], b[0] - 3.0]),
                  xi, np.vstack([np.full_like(xi, 3.0), np.zeros_like(xi)]), tol=1e-10, max_nodes=1000000)
    assert s.status == 0, s.message
    assert slab.thiele_modulus == pytest.approx(phi)
    x, points = _grid(L)
    assert np.max(np.abs(s.sol(x / L)[0] - slab.concentration(points))) <= BOUND * 3.0
    eta = quad(lambda t: s.sol(t)[0], 0, 1, epsabs=1e-16, epsrel=1e-13)[0] / 3.0
    assert abs(eta - slab.effectiveness_factor) <= BOUND
    cyl = rs.thiele_cylinder(radius=L, diffusion_coefficient=D, first_order_rate_constant=k, prescribed_concentration=3.0)
    # c'' + c'/r = phi^2 c as y' = S y / r + f with the singular term S (solve_bvp's form), from r = 0
    rho = np.linspace(0.0, 1.0, 401)
    d = solve_bvp(lambda r, y: np.vstack([y[1], phi ** 2 * y[0]]), lambda a, b: np.array([a[1], b[0] - 3.0]),
                  rho, np.vstack([np.full_like(rho, 3.0), np.zeros_like(rho)]), S=np.array([[0.0, 0.0], [0.0, -1.0]]),
                  tol=1e-10, max_nodes=1000000)
    assert d.status == 0, d.message
    angle = np.linspace(0, 2 * np.pi, rho.size)
    on_rays = np.stack([L * rho * np.cos(angle), L * rho * np.sin(angle)], axis=-1)
    assert np.max(np.abs(d.sol(rho)[0] - cyl.concentration(on_rays))) <= BOUND * 3.0
    eta = 2 * quad(lambda t: d.sol(t)[0] * t, rho[0], 1.0, epsabs=1e-16, epsrel=1e-13)[0] / 3.0
    assert abs(eta - cyl.effectiveness_factor) <= BOUND


@pytest.mark.parametrize("network", ["series", "reversible", "three-way"])
def test_linear_network_slab_against_solve_bvp(network):
    L = 1e-3
    if network == "series":                    # A -> B -> C
        D, K = [1e-9, 2e-9, 1.5e-9], [[0, 4e-6, 0], [0, 0, 1e-6], [0, 0, 0]]
    elif network == "reversible":              # A <=> B
        D, K = [1e-9, 2e-9], [[0, 3e-6], [1e-6, 0]]
    else:                                      # A <=> B <=> C, A -> C
        D, K = [1e-9, 2e-9, 5e-10], [[0, 3e-6, 1e-6], [1e-6, 0, 2e-6], [0, 5e-7, 0]]
    D, K = np.array(D), np.array(K, dtype=float)
    n = D.size
    c0 = np.zeros(n)
    c0[0] = 1.0
    ref = rs.linear_network_slab(length=L, diffusion_coefficient=D, first_order_rate_constant=K, prescribed_concentration=c0)
    M = np.diag(K.sum(axis=1)) - K.T

    A = L * L * (M / D[:, None])

    def f(xi, y):
        return np.vstack([y[n:], A @ y[:n]])

    def bc(a, b):
        return np.concatenate([a[:n] - c0, b[n:]])

    xi = np.linspace(0.0, 1.0, 401)
    s = solve_bvp(f, bc, xi, np.vstack([np.tile(c0[:, None], xi.size), np.zeros((n, xi.size))]), tol=1e-10,
                  max_nodes=1000000)
    assert s.status == 0, s.message
    x, points = _grid(L)
    assert np.max(np.abs(s.sol(x / L)[:n] - ref.concentration(points))) <= BOUND


def test_linear_network_slab_refuses_negative_rates_and_mismatched_shapes():
    with pytest.raises(ValueError):
        rs.linear_network_slab(length=1.0, diffusion_coefficient=[1.0, 1.0], first_order_rate_constant=[[0, -1], [0, 0]],
                               prescribed_concentration=[1.0, 0.0])
    with pytest.raises(ValueError):
        rs.linear_network_slab(length=1.0, diffusion_coefficient=[1.0, 1.0], first_order_rate_constant=[[0, 1]],
                               prescribed_concentration=[1.0, 0.0])


def test_taylor_aris_coefficient_is_the_cell_problem_integral():
    # D_eff - D = U^2 h^2 / D * int_0^1 F^2, F(eta) = 3 eta^2 - 2 eta^3 - eta (the cell problem integrated once)
    F2 = np.polynomial.Polynomial([0, -1, 3, -2]) ** 2
    integral = F2.integ()(1.0) - F2.integ()(0.0)
    assert Fraction(integral).limit_denominator(100000) == Fraction(1, 210)
    D, h, U = 1e-6, 1e-3, 0.02
    value = rs.taylor_aris_dispersion(gap=h, diffusion_coefficient=D, advection_velocity=(U, 0.0))
    assert abs(value - (D + U * U * h * h / D * integral)) <= BOUND * value
    assert value == pytest.approx(D * (1 + (U * h / D) ** 2 / 210), rel=1e-15)


def test_rotating_gaussian_satisfies_the_pde_symbolically():
    sympy = pytest.importorskip("sympy")
    x, y, t = sympy.symbols("x y t", real=True)
    om, D, s0, x0, y0, c0 = sympy.symbols("omega D s0 x0 y0 c0", positive=True)
    xc = sympy.cos(om * t) * x0 - sympy.sin(om * t) * y0
    yc = sympy.sin(om * t) * x0 + sympy.cos(om * t) * y0
    s2 = s0 ** 2 + 2 * D * t
    c = c0 * s0 ** 2 / s2 * sympy.exp(-((x - xc) ** 2 + (y - yc) ** 2) / (2 * s2))
    residual = (sympy.diff(c, t) + om * (-y) * sympy.diff(c, x) + om * x * sympy.diff(c, y)
                - D * (sympy.diff(c, x, 2) + sympy.diff(c, y, 2)))
    assert sympy.simplify(residual / c) == 0
    ref = rs.rotating_gaussian(angular_velocity=2.0, diffusion_coefficient=1e-4, length=0.05, position=(0.25, 0.1),
                               reference_concentration=3.0)
    # at the moving centre and within two standard deviations of it, where c is of order c0
    point = ref.centre(time=0.7) + np.array([[0.0, 0.0], [0.03, -0.02], [-0.05, 0.08], [0.1, 0.0]])
    expected = sympy.lambdify((x, y, t, om, D, s0, x0, y0, c0), c)(point[:, 0], point[:, 1], 0.7, 2.0, 1e-4, 0.05,
                                                                   0.25, 0.1, 3.0)
    assert np.min(expected) > 1e-3 * 3.0
    assert np.max(np.abs(ref.concentration(point, time=0.7) / expected - 1)) <= BOUND


def test_fisher_kpp_speed_and_position_are_the_published_three_term_expansion():
    D, k = 1e-4, 1.0
    v = lambda t: rs.fisher_kpp_front_speed(diffusion_coefficient=D, first_order_rate_constant=k, time=t)  # noqa: E731
    assert v(1e12) == pytest.approx(2 * np.sqrt(D * k), rel=1e-12)
    # Ebert and van Saarloos 2000: v = 2 - 3/(2t) + 3 sqrt(pi)/(2 t^1.5) in units sqrt(Dk), 1/k
    assert v(30.0) == pytest.approx(np.sqrt(D * k) * (2 - 3 / 60 + 3 * np.sqrt(np.pi) / (2 * 30 ** 1.5)), rel=1e-15)
    assert 3 * np.sqrt(np.pi) / (2 * 30 ** 1.5) / 2 == pytest.approx(0.0081, abs=1e-4)   # 0.8 % of 2 at t = 30
    # the position is the speed's integral: its central difference gives the speed
    t, dt = np.array([20.0, 30.0, 40.0]), 1e-3
    x = lambda t: rs.fisher_kpp_front_position(diffusion_coefficient=D, first_order_rate_constant=k, time=t)  # noqa: E731
    assert np.max(np.abs((x(t + dt) - x(t - dt)) / (2 * dt) / np.array([v(s) for s in t]) - 1)) <= 1e-8
    with pytest.raises(ValueError):
        rs.fisher_kpp_front_position(diffusion_coefficient=D, first_order_rate_constant=k, time=[1.0, 0.0])


@pytest.mark.parametrize("peclet", [0.5, 10.0, 400.0])
def test_outflow_layer_against_solve_bvp(peclet):
    L, u = 1.0, 1.0
    D = u * L / peclet
    x, points = _grid(L, 4001)
    s = solve_bvp(lambda x, y: np.vstack([y[1], u * y[1] / D]), lambda a, b: np.array([a[0] - 0.5, b[0] - 2.0]),
                  x, np.vstack([0.5 + 1.5 * x, np.full_like(x, 1.5)]), tol=1e-10, max_nodes=1000000)
    assert s.status == 0, s.message
    exact = rs.outflow_layer(points=points, length=L, advection_velocity=(u, 0.0), diffusion_coefficient=D,
                             prescribed_concentration=(0.5, 2.0))
    assert np.all(np.isfinite(exact)) and exact[0] == pytest.approx(0.5) and exact[-1] == pytest.approx(2.0)
    assert np.max(np.abs(s.sol(x)[0] - exact)) <= BOUND * 2.0


@pytest.mark.parametrize("call", [
    lambda: rs.thiele_slab(thickness="1 mm", diffusion_coefficient=1e-9, first_order_rate_constant=1.0, prescribed_concentration=1.0),
    lambda: rs.danckwerts_reactor(length=0.1, advection_velocity=(1e-3, 0.0), diffusion_coefficient="1e-5 m^2/s",
                                  first_order_rate_constant=1e-2, reference_concentration=1.0),
])
def test_text_quantities_raise_type_error(call):
    with pytest.raises(TypeError):
        call()


def test_velocity_must_be_along_x():
    with pytest.raises(ValueError):
        rs.taylor_aris_dispersion(gap=1e-3, diffusion_coefficient=1e-6, advection_velocity=(0.02, 0.001))


def test_large_parameters_do_not_overflow():
    """At parameters where the direct formulas overflow to nan, the results are finite and match asymptotics."""
    # Danckwerts, Pe = 2000, Da = 1: the exit ratio equals the profile at x = L, and tends to plug flow e^{-Da}
    L, u, k = 0.1, 1e-3, 1e-2
    reactor = rs.danckwerts_reactor(length=L, advection_velocity=(u, 0.0), diffusion_coefficient=u * L / 2000,
                                    first_order_rate_constant=k, reference_concentration=1.0)
    ratio = reactor.exit_ratio
    assert np.isfinite(ratio) and ratio == pytest.approx(reactor.concentration(np.array([[L, 0.0]]))[0], rel=1e-12)
    assert ratio == pytest.approx(np.exp(-1.0), rel=1e-3)
    # Thiele, phi = 1000: the profile is e^{-phi (1 - x/L)} near the surface; the factors tend to 1/phi and 2/phi
    slab = rs.thiele_slab(thickness=1.0, diffusion_coefficient=1.0, first_order_rate_constant=1e6,
                          prescribed_concentration=1.0)
    x = np.array([[0.0, 0.0], [0.999, 0.0], [1.0, 0.0]])
    assert np.allclose(slab.concentration(x), [2 * np.exp(-1000.0) / (1 + np.exp(-2000.0)), np.exp(-1.0), 1.0],
                       rtol=1e-12, atol=0)
    assert slab.effectiveness_factor == pytest.approx(1e-3, rel=1e-12)
    cyl = rs.thiele_cylinder(radius=1.0, diffusion_coefficient=1.0, first_order_rate_constant=1e6,
                             prescribed_concentration=1.0)
    c = cyl.concentration(np.array([[0.0, 0.0], [0.999, 0.0], [1.0, 0.0]]))
    assert np.all(np.isfinite(c)) and c[2] == pytest.approx(1.0) and c[1] == pytest.approx(np.exp(-1.0) / np.sqrt(0.999),
                                                                                           rel=2e-3)
    assert cyl.effectiveness_factor == pytest.approx(2e-3 * (1 - 0.5e-3), rel=1e-6)   # 2 I1/(phi I0) ~ (2/phi)(1 - 1/(2 phi))
    # linear network with sqrt(lambda) L = 3000: the modes stay finite
    net = rs.linear_network_slab(length=1.0, diffusion_coefficient=[1.0, 1.0], first_order_rate_constant=[[0, 9e6], [0, 0]],
                                 prescribed_concentration=[1.0, 0.0])
    values = net.concentration(np.array([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]]))
    assert np.all(np.isfinite(values)) and values[0, 0] == pytest.approx(1.0) and values[0, 1] == pytest.approx(0.0, abs=1e-300)


@pytest.mark.parametrize("case", ["cycle", "defective"])
def test_linear_network_slab_refuses_networks_without_a_closed_form(case):
    if case == "cycle":                       # A -> B -> C -> A, equal rates: complex eigenvalues
        D, k = [1e-9] * 3, [[0, 1e-6, 0], [0, 0, 1e-6], [1e-6, 0, 0]]
        message = "complex or negative"
    else:                                     # A -> B -> C with k1/D_A = k2/D_B: one repeated eigenvalue
        D, k = [1e-9, 2e-9, 1.5e-9], [[0, 4e-6, 0], [0, 0, 8e-6], [0, 0, 0]]
        message = "defective"
    with pytest.raises(ValueError, match=message):
        rs.linear_network_slab(length=1e-3, diffusion_coefficient=D, first_order_rate_constant=k,
                               prescribed_concentration=[1.0, 0.0, 0.0])
