# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor against an independent 1D reference, scipy's solve_bvp (registered gate G8).

The same equations in 1D in quasi-Fermi form: psi, E, phi_n, phi_p, J_n, J_p with
``n = ni exp((psi - phi_n)/V_T)``, ``p = ni exp((phi_p - psi)/V_T)``, SRH with the trap at the intrinsic level, an
erf-graded junction (``N = N_max erf((x - x_j)/a)``, a callable doping here) and ohmic contacts.

G8 asks for solve_bvp at tol 1e-8 at -2, 0, 0.3 and 0.6 V. solve_bvp certifies that tolerance only at 0.3 V
on this long diode (100 um, tau 1e-9 s, N_max 1e22 m^-3, a = 200 nm; inputs chosen after the first attempts,
post hoc). At -2, 0 and 0.6 V it stops with residuals of 1.5e-6, 7.8e-4 and 0.96 (registered, not met: the
reference does not converge; the results list the agreement found there). This test runs the certified point:
relative current difference <= 1e-3 and max |psi - psi_bvp| <= 1e-4 V on the finest strip, both decreasing over
three levels. solve_bvp starts from the finest level's solution (an initial guess only; the converged
collocation solution does not depend on it).
"""
import numpy as np
import pytest
from scipy.constants import e, epsilon_0, k
from scipy.integrate import solve_bvp
from scipy.special import erf

from galerkin.mesh import layered_rectangle_mesh
from galerkin.semiconductor import solve_drift_diffusion

T = 300.0
VT = k * T / e
NI, N_MAX, GRADING, LENGTH = 1e16, 1e22, 200e-9, 100e-6
JUNCTION = LENGTH / 2
MU_N, MU_P, TAU, EPS_R = 0.14, 0.045, 1e-9, 11.7
HEIGHT = 1e-7


def net(x):
    return N_MAX * erf((x - JUNCTION) / GRADING)


def strip(level):
    return layered_rectangle_mesh([JUNCTION - 1e-6, JUNCTION + 1e-6, LENGTH], HEIGHT, [200 * level] * 3, 1)


def solve_strip(level, volts):
    mesh = strip(level)
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity=EPS_R, temperature=T, intrinsic_carrier_concentration=NI, electron_mobility=MU_N,
        hole_mobility=MU_P, donor_concentration=lambda x, y: np.clip(net(x), 0.0, None),
        acceptor_concentration=lambda x, y: np.clip(-net(x), 0.0, None), electron_lifetime=TAU, hole_lifetime=TAU,
        ohmic_contacts={"left": volts, "right": 0.0})
    bottom = np.flatnonzero(mesh.nodes[:, 1] == 0.0)
    return mesh, sweep[0], bottom[np.argsort(mesh.nodes[bottom, 0])]


def bvp_reference(volts, guess_mesh, guess, bottom):
    """solve_bvp on s = x / L with psi, phi in V_T, J in units of e ni L / tau."""
    lam = epsilon_0 * EPS_R * VT / (e * N_MAX * LENGTH ** 2)
    js = e * NI * LENGTH / TAU
    cn = NI * LENGTH ** 2 / (TAU * MU_N * VT)
    cp = NI * LENGTH ** 2 / (TAU * MU_P * VT)

    def fun(s, y):
        psi, field, fn, fp, jn, jp = y
        n, p = NI * np.exp(psi - fn), NI * np.exp(fp - psi)
        r = (n * p - NI ** 2) / (TAU * (n + NI) + TAU * (p + NI))
        return np.vstack([-field, (p - n + net(s * LENGTH)) / N_MAX / lam, -jn * cn / n, -jp * cp / p,
                          r * TAU / NI, -r * TAU / NI])

    def bc(ya, yb):
        return np.array([ya[0] - volts / VT - np.arcsinh(net(0.0) / (2 * NI)), ya[2] - volts / VT, ya[3] - volts / VT,
                         yb[0] - np.arcsinh(net(LENGTH) / (2 * NI)), yb[2], yb[3]])

    x = guess_mesh.nodes[bottom, 0]
    s = x / LENGTH
    psi = guess.electric_potential[bottom] / VT
    n, p = guess.electron_concentration[bottom], guess.hole_concentration[bottom]
    # the edge currents of the guess (Scharfetter-Gummel on the guess itself), interpolated to the nodes
    from galerkin._drift_diffusion import bernoulli
    h, d = np.diff(x), np.diff(psi)
    jn = e * MU_N * VT / h * (n[1:] * bernoulli(d) - n[:-1] * bernoulli(-d))
    jp = e * MU_P * VT / h * (p[:-1] * bernoulli(d) - p[1:] * bernoulli(-d))
    mid = (s[1:] + s[:-1]) / 2
    y = np.vstack([psi, -np.gradient(psi, s), psi - np.log(n / NI), psi + np.log(p / NI),
                   np.interp(s, mid, jn) / js, np.interp(s, mid, jp) / js])
    sol = solve_bvp(fun, bc, s, y, tol=1e-8, max_nodes=300000)
    return sol, js


@pytest.mark.slow
def test_g8_against_solve_bvp_at_the_certified_bias():
    volts = 0.3
    levels = [solve_strip(level, volts) for level in (1, 2, 4)]
    sol, js = bvp_reference(volts, *levels[-1][:2], levels[-1][2])
    assert sol.status == 0, sol.message
    reference = (sol.y[4, 0] + sol.y[5, 0]) * js
    current, potential = [], []
    for mesh, result, bottom in levels:
        density = result.inward_current_per_depth["left"] / HEIGHT
        current.append(abs(density / reference - 1.0))
        psi_ref = sol.sol(mesh.nodes[bottom, 0] / LENGTH)[0] * VT
        potential.append(float(np.max(np.abs(result.electric_potential[bottom] - psi_ref))))
    print("G8 at 0.3 V: relative current", current, "potential (V)", potential)
    assert current[-1] <= 1e-3 and potential[-1] <= 1e-4
    assert current[0] > current[1] > current[2] and potential[0] > potential[1] > potential[2]
