# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent reference for impact ionisation in a one-sided abrupt p+n junction (no solver code).

The field comes from the 1D Poisson equation with each carrier in equilibrium with its own side's contact (flat
quasi-Fermi levels), solved by ``scipy.integrate.solve_bvp`` on the two sides of the junction mapped onto [0, 1]. On
that field: Chynoweth's ``alpha = a exp(-b / E)``, the multiplication ``M(x)`` of a pair born at x (electrons move to
+x), the SRH generation of the depleted region, the long-diode diffusion currents of the neutral sides, the
generation-weighted ``I / I_0`` and the breakdown voltage where the ionisation integral reaches 1.
"""
from dataclasses import dataclass

import numpy as np
from scipy.constants import e, epsilon_0, k
from scipy.integrate import cumulative_trapezoid, solve_bvp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.optimize import brentq


@dataclass(frozen=True)
class Junction:
    n_a: float = 1e25                 # p+ side (m^-3)
    n_d: float = 1e22                 # n side (m^-3)
    ni: float = 1e16
    eps_r: float = 11.7
    temperature: float = 300.0
    mu_n: float = 0.14
    mu_p: float = 0.045
    tau: float = 1e-7                 # both carriers; SRH with traps at midgap
    p_side: float = 0.2e-6            # the p+ side's length in the field solve (m)
    n_side: float = 8e-6              # the n side's length in the field solve (m)
    coefficients: tuple = (7.03e7, 1.231e8, 1.582e8, 2.036e8)   # a_n (1/m), b_n (V/m), a_p, b_p


def thermal_voltage(j):
    return k * j.temperature / e


def field(j, volts, points=8001, tol=1e-6):
    """(x, psi, E) with x from the junction (p side negative), for the anode (p side) at ``volts`` against the
    cathode at 0 V. Carriers: n with the n side's level 0, p with the p side's level ``volts``. Solved in u = psi / V_T
    with the charge in units of N_D."""
    vt, eps = thermal_voltage(j), j.eps_r * epsilon_0
    u_p = volts / vt + np.arcsinh(-j.n_a / (2 * j.ni))
    u_n = np.arcsinh(j.n_d / (2 * j.ni))
    v = volts / vt
    scale = e * j.n_d / (eps * vt)                       # 1/m^2

    def charge(u, doping):                               # in units of N_D
        n = j.ni / j.n_d * np.exp(np.clip(u, -700, 700))
        p = j.ni / j.n_d * np.exp(np.clip(v - u, -700, 700))
        return p - n + doping / j.n_d

    def rhs(s, y):
        return np.vstack([y[1], -scale * j.p_side ** 2 * charge(y[0], -j.n_a),
                          y[3], -scale * j.n_side ** 2 * charge(y[2], j.n_d)])

    def bc(a, b):
        return np.array([a[0] - a[2], -a[1] / j.p_side - a[3] / j.n_side, b[0] - u_p, b[2] - u_n])

    width = np.sqrt(2 * eps * vt * (u_n - u_p) / (e * j.n_d))
    edge = min(width / j.n_side, 0.95)
    s = np.unique(np.concatenate([np.linspace(0, 1, 2001), np.linspace(max(edge - 0.05, 0), min(edge + 0.05, 1), 2001),
                                  np.geomspace(1e-6, 0.05, 2001)]))
    guess = np.zeros((4, len(s)))
    xn = s * j.n_side
    inside = xn < width
    u_j = u_p + 1e-3 / vt
    guess[2] = np.where(inside, u_n - (u_n - u_j) * (1 - xn / width) ** 2, u_n)
    guess[3] = np.where(inside, 2 * (u_n - u_j) * (1 - xn / width) / width * j.n_side, 0.0)
    guess[0] = u_p + (u_j - u_p) * np.exp(-s * 200)
    guess[1] = np.gradient(guess[0], s)
    sol = solve_bvp(rhs, bc, s, guess, tol=tol, max_nodes=2000000)
    if not sol.success:
        raise RuntimeError(f"the field solve did not converge at {volts} V: {sol.message}")
    s_fine = np.unique(np.concatenate([np.linspace(0, 1, points), sol.x]))
    yp, yn = sol.sol(s_fine)[0:2], sol.sol(s_fine)[2:4]
    x = np.concatenate([-(s_fine[::-1] * j.p_side), s_fine[1:] * j.n_side])
    psi = vt * np.concatenate([yp[0][::-1], yn[0][1:]])
    dpsi = vt * np.concatenate([(-yp[1] / j.p_side)[::-1], (yn[1] / j.n_side)[1:]])
    return x, psi, np.abs(dpsi)


def alphas(j, E):
    a_n, b_n, a_p, b_p = j.coefficients
    with np.errstate(divide="ignore", over="ignore"):
        return (np.where(E > 0, a_n * np.exp(-b_n / np.where(E > 0, E, 1.0)), 0.0),
                np.where(E > 0, a_p * np.exp(-b_p / np.where(E > 0, E, 1.0)), 0.0))


def multiplication(j, x, E):
    """(M(x) for a pair born at x, the breakdown denominator D). Electrons move to +x and holes to -x; with
    phi(x) = int_0^x (alpha_n - alpha_p), the currents dJ_n/dx = (alpha_n - alpha_p) J_n + alpha_p J + G give
    J = [J_p(W) + e^phi(W) (J_n(0) + int G e^-phi)] / D, D = 1 - e^phi(W) int_0^W alpha_p e^-phi, so a pair born at x
    is multiplied by M(x) = e^(phi(W) - phi(x)) / D (amendment 1, post hoc: the registered form had the exponent's
    sign reversed, which the equal-coefficient check cannot see; alpha_p = 0 gives M_n = e^int alpha_n)."""
    an, ap = alphas(j, E)
    phi = cumulative_trapezoid(an - ap, x, initial=0.0)
    denominator = 1.0 - np.exp(phi[-1]) * np.trapezoid(ap * np.exp(-phi), x)
    return np.exp(phi[-1] - phi) / denominator, 1.0 - denominator


def currents(j, volts, x, psi):
    """(G(x) of the depleted region, J_n into the p+ side, J_p into the n side), particles per m^3 s and per m^2 s."""
    vt = thermal_voltage(j)
    n = j.ni * np.exp(psi / vt)
    p = j.ni * np.exp((volts - psi) / vt)
    generation = (j.ni ** 2 - n * p) / (j.tau * (n + j.ni) + j.tau * (p + j.ni))
    depleted = (n < 0.1 * j.n_d) & (p < 0.1 * j.n_a) & (n * p < 0.5 * j.ni ** 2)
    d_n, d_p = j.mu_n * vt, j.mu_p * vt
    factor = 1.0 - np.exp(volts / vt)
    j_n = j.ni ** 2 / j.n_a * np.sqrt(d_n / j.tau) * factor
    j_p = j.ni ** 2 / j.n_d * np.sqrt(d_p / j.tau) * factor
    return np.where(depleted, generation, 0.0), j_n, j_p


def current_ratio(j, volts):
    """The generation-weighted I / I_0 at ``volts`` (reverse: negative) and the diffusion share of I_0."""
    x, psi, E = field(j, volts)
    M, _ = multiplication(j, x, E)
    G, j_n, j_p = currents(j, volts, x, psi)
    base = np.trapezoid(G, x) + j_n + j_p
    multiplied = np.trapezoid(G * M, x) + j_n * M[0] + j_p * M[-1]
    return multiplied / base, (j_n + j_p) / base


def ionisation_integral(j, volts):
    x, _, E = field(j, volts)
    return multiplication(j, x, E)[1]


def breakdown_voltage(j, low=-5.0, high=-100.0):
    return brentq(lambda v: ionisation_integral(j, v) - 1.0, low, high, xtol=1e-6)


def bias_for(j, target, low=-5.0, high=None):
    """The reverse bias where the reference I / I_0 is ``target`` (below breakdown)."""
    high = high if high is not None else breakdown_voltage(j) * 0.9999
    return brentq(lambda v: current_ratio(j, v)[0] - target, low, high, xtol=1e-6)


# ---- a graded junction (the held-out breakdown case) -------------------------------------------------------------

@dataclass(frozen=True)
class GradedJunction(Junction):
    """A Gaussian p+ diffusion into a uniform n side: N_A(x) = n_a exp(-(x / spread)^2) from the anode at x = 0,
    N_D = n_d everywhere. The junction is where N_A = N_D. The field solve runs over [0, length]."""
    spread: float = 0.1e-6
    length: float = 8e-6

    def net(self, x):
        return self.n_d - self.n_a * np.exp(-(np.asarray(x) / self.spread) ** 2)

    @property
    def junction(self):
        return self.spread * np.sqrt(np.log(self.n_a / self.n_d))


def graded_grid(j, points=40001):
    """A grid on [0, length], fine (0.2 nm) to 1 um past the junction, then geometric."""
    fine = np.linspace(0.0, j.junction + 1e-6, int((j.junction + 1e-6) / 0.2e-9) + 1)
    coarse = j.junction + 1e-6 + np.cumsum(np.geomspace(0.2e-9, 2e-8, points // 4))
    x = np.concatenate([fine, coarse[coarse < j.length], [j.length]])
    return x


def graded_field(j, volts, x=None):
    """(x, psi, E) of the graded junction (x from the anode), each carrier at its own contact's level (holes at
    ``volts``, electrons at 0 V): the 1D Poisson equation alone, in u = psi / V_T, by three-point differences on
    ``graded_grid`` and damped Newton (steps of at most 1 in u), ramped from 0 V in 1 V steps. E from the centred
    difference."""
    x = graded_grid(j) if x is None else x
    vt, eps = thermal_voltage(j), j.eps_r * epsilon_0
    c = e / (eps * vt)
    h = np.diff(x)
    hm = np.r_[h[0], h]
    hp = np.r_[h, h[-1]]
    vol = (hm + hp) / 2
    net = j.net(x)
    u = np.arcsinh(net / (2 * j.ni))
    steps = np.linspace(0.0, volts, int(np.ceil(abs(volts))) + 1)[1:] if volts else [0.0]
    for v in steps:
        w = v / vt
        u[0] = w + np.arcsinh(net[0] / (2 * j.ni))
        u[-1] = np.arcsinh(net[-1] / (2 * j.ni))
        for _ in range(200):
            n = j.ni * np.exp(u)
            p = j.ni * np.exp(w - u)
            lap = np.zeros_like(u)
            lap[1:-1] = (u[2:] - u[1:-1]) / h[1:] - (u[1:-1] - u[:-2]) / h[:-1]
            f = lap + c * vol * (p - n + net)
            f[0] = f[-1] = 0.0
            diag = np.zeros_like(u)
            diag[1:-1] = -1 / h[1:] - 1 / h[:-1] - c * vol[1:-1] * (p[1:-1] + n[1:-1])
            diag[0] = diag[-1] = 1.0
            upper = np.r_[0.0, 1 / h[1:]]
            lower = np.r_[1 / h[:-1], 0.0]
            ab = np.zeros((3, len(u)))
            ab[0, 1:] = upper
            ab[1] = diag
            ab[2, :-1] = lower
            du = solve_banded((1, 1), ab, -f)
            du = np.clip(du, -1.0, 1.0)
            u += du
            if np.max(np.abs(du)) < 1e-12:
                break
        else:
            raise RuntimeError(f"the graded field did not converge at {v} V")
    psi = vt * u
    return x, psi, np.abs(np.gradient(psi, x))


def graded_current_ratio(j, volts):
    """I / I_0 of the graded junction: SRH generation where both carriers are below a tenth of |N| and n p below
    half of ni^2, weighted by M; the neutral sides' diffusion is left out (its share is about 1e-5 on the abrupt
    junction). Returns (I / I_0, M(0), ionisation integral)."""
    x, psi, E = graded_field(j, volts)
    M, integral = multiplication(j, x, E)
    vt = thermal_voltage(j)
    n = j.ni * np.exp(psi / vt)
    p = j.ni * np.exp((volts - psi) / vt)
    generation = (j.ni ** 2 - n * p) / (j.tau * (n + j.ni) + j.tau * (p + j.ni))
    net = np.abs(j.net(x))
    depleted = (n < 0.1 * net) & (p < 0.1 * net) & (n * p < 0.5 * j.ni ** 2)
    G = np.where(depleted, generation, 0.0)
    return np.trapezoid(G * M, x) / np.trapezoid(G, x), M[0], integral


def graded_breakdown_voltage(j, low=-5.0, high=-120.0):
    return brentq(lambda v: multiplication(j, *graded_field(j, v)[::2])[1] - 1.0, low, high, xtol=1e-6)
