# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.electroquasistatic against the equations it solves, by numerical integration, to 1e-10.

The step responses are compared with SciPy's DOP853 on ``dq/dt = [conduction current into the interface]``, the
potentials being solved from q at each instant; the sphere's harmonic potential against its interface and boundary
conditions, with the normal derivative by central differences of the closed form itself.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.integrate import solve_ivp

from refsol import electroquasistatic as eqs

EPS, SIGMA = (2.0, 5.0), (1e-10, 3e-11)


@pytest.mark.parametrize("kind", ["plate", "shell"])
def test_step_responses_solve_the_charge_equation(kind):
    if kind == "plate":
        factors = 1.0 / np.array([0.4e-3, 0.6e-3])
        solve = lambda t: eqs.two_layer_plate_step(thickness=(0.4e-3, 0.6e-3), relative_permittivity=EPS,
                                                   electrical_conductivity=SIGMA, electric_potential=10.0, time=t)
    else:
        factors = 4 * np.pi * np.array([0.5 * 0.75 / 0.25, 0.75 * 1.0 / 0.25])
        solve = lambda t: eqs.two_shell_step(position=(0.5, 0.75, 1.0), relative_permittivity=EPS,
                                             electrical_conductivity=SIGMA, electric_potential=10.0, time=t)
    C, G = epsilon_0 * factors * EPS, factors * SIGMA
    unit = C.sum() * 10.0

    def rate(t, y):
        middle = (y[0] * unit + C[0] * 10.0) / C.sum()
        into = G[0] * (10.0 - middle)
        return [(into - G[1] * middle) / unit, into / unit]

    t = np.linspace(0.0, 3 * C.sum() / G.sum(), 7)
    done = solve_ivp(rate, (0, t[-1]), [0.0, 0.0], method="DOP853", t_eval=t, rtol=1e-13, atol=1e-14)
    middle, interface, delivered = solve(t)
    exact_middle = (done.y[0] * unit + C[0] * 10.0) / C.sum()
    assert np.max(np.abs(middle - exact_middle)) <= 1e-10 * 10.0
    assert np.max(np.abs(interface - done.y[0] * unit)) <= 1e-10 * unit
    assert np.max(np.abs(delivered - (C[0] * (10.0 - exact_middle) + done.y[1] * unit))) <= 1e-10 * unit


def test_admittances_are_the_series_of_their_parts():
    f = 0.7
    kappa = np.array(SIGMA) - 2j * np.pi * f * epsilon_0 * np.array(EPS)
    y = eqs.layered_plate_admittance(thickness=(1e-3, 2e-3), relative_permittivity=EPS, electrical_conductivity=SIGMA,
                                     frequency=f)
    assert abs(y * (1e-3 / kappa[0] + 2e-3 / kappa[1]) - 1) <= 1e-14
    # shells: 1/Y is the integral of dr / (4 pi r^2 kappa), by Gauss-Legendre
    x, w = np.polynomial.legendre.leggauss(40)
    z = sum(np.sum(w * h / (4 * np.pi * (m + h * x) ** 2)) / k for m, h, k in
            ((0.625, 0.125, kappa[0]), (0.875, 0.125, kappa[1])))
    y = eqs.two_shell_admittance(position=(0.5, 0.75, 1.0), relative_permittivity=EPS, electrical_conductivity=SIGMA,
                                 frequency=f)
    assert abs(y * z - 1) <= 1e-13


def _radial(potential, r, direction):
    h = 1e-3
    values = [potential((r + k * h) * direction) for k in (-2, -1, 1, 2)]
    return (values[0] - 8 * values[1] + 8 * values[2] - values[3]) / (12 * h)


def test_harmonic_sphere_meets_its_interface_and_boundary_conditions():
    a, R, f = 1.0, 3.0, 0.4
    eps, sigma = (4.0, 2.0), (5e-10, 1e-11)
    solve = lambda x: eqs.sphere_in_ball_potential(position=x, radius=(a, R), relative_permittivity=eps,
                                                   electrical_conductivity=sigma, electric_field=2.0, frequency=f)
    n = np.array([0.6, 0.8])
    assert abs(solve(R * n) + 2.0 * R * 0.8) <= 1e-13
    assert abs(solve(a * n * (1 - 1e-13)) - solve(a * n * (1 + 1e-13))) <= 1e-11
    # flux on each side: the inside is linear; outside, B z + D z/r^3 is fitted from two radii
    kappa = np.array(sigma) - 2j * np.pi * f * epsilon_0 * np.array(eps)
    inner = solve(0.5 * n) / 0.5
    radii = np.array([1.5, 2.5])
    B, D = np.linalg.solve(np.stack([radii, radii ** -2.0], axis=1), np.array([solve(r * n) for r in radii]))
    assert abs(kappa[0] * inner - kappa[1] * (B - 2 * D)) <= 1e-12 * abs(kappa[0] * inner)
    assert abs(_radial(solve, 2.0, n) - (B - 2 * D / 8.0)) <= 1e-10 * abs(B)


def test_sphere_step_solves_the_surface_charge_equation():
    a, R = 1.0, 3.0
    eps, sigma = np.array([4.0, 2.0]), np.array([5e-10, 1e-11])
    q = (a / R) ** 3

    def dipole(charge):                               # eps_o E_o - eps_i E_i = charge cos(theta), E0 = 1
        return (eps[1] - eps[0] - charge) / (eps[0] * (1 - q) + eps[1] * (2 + q))

    def rate(t, y):
        x = dipole(y[0])
        inner, outer = 1 + (1 - q) * x, 1 - q * x - 2 * x
        return [(sigma[0] * inner - sigma[1] * outer) / epsilon_0]

    end = 0.05
    done = solve_ivp(rate, (0, end), [0.0], method="DOP853", rtol=1e-13, atol=1e-14)
    got = eqs.sphere_in_ball_step(position=np.array([0.0, 0.5]), radius=(a, R), relative_permittivity=tuple(eps),
                                  electrical_conductivity=tuple(sigma), electric_field=1.0, time=end)
    assert abs(got + 0.5 * (1 + (1 - q) * dipole(done.y[0, -1]))) <= 1e-10


def test_text_and_bad_radii_are_refused():
    with pytest.raises(TypeError):
        eqs.layered_plate_admittance(thickness="1 mm", relative_permittivity=1.0, electrical_conductivity=1.0,
                                     frequency=1.0)
    with pytest.raises(ValueError):
        eqs.two_shell_admittance(position=(1.0, 0.5, 2.0), relative_permittivity=EPS, electrical_conductivity=SIGMA,
                                 frequency=1.0)
