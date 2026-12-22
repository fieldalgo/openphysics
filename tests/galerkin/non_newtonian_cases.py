# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and independent references for galerkin.non_newtonian (test support).

The cases and criteria were fixed before the solver's results (pre-registration of 2026-12-22 and its amendment 1,
in the project's private research notes; summarized in docs/packages/galerkin/non_newtonian.md).

The viscosity laws are written here again from their formulas, independently of galerkin.non_newtonian, and the
plane Poiseuille references come from them alone: the shear stress of the channel is tau = G xi exactly (xi the
distance from the centre line), whatever the law, so the shear rate is the root of mu(gamma) gamma = tau
(scipy.optimize.brentq), the velocity its integral from the wall and the flow rate 2 int xi gamma dxi
(scipy.integrate.quad); the clipped power law and the exact Bingham and Herschel–Bulkley fluids have closed forms.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from stokes_cases import box_mesh, p2_points

H, G = 1.0, 6.0                 # channel height (m) and pressure gradient -dp/dx (Pa/m)
HALF = H / 2


# -- the laws, written again ------------------------------------------------------------------------

def power_mu(gamma, mu_r, gamma_r, n, mu_min, mu_max):
    with np.errstate(divide="ignore"):
        return min(max(mu_r * (gamma / gamma_r) ** (n - 1), mu_min), mu_max) if gamma > 0 else (
            mu_max if n < 1 else (mu_min if n > 1 else mu_r))


def carreau_yasuda_mu(gamma, mu0, mu_inf, lam, n, a):
    return mu_inf + (mu0 - mu_inf) * (1 + (lam * gamma) ** a) ** ((n - 1) / a)


def cross_mu(gamma, mu0, mu_inf, lam, m):
    return mu_inf + (mu0 - mu_inf) / (1 + (lam * gamma) ** m)


def papanastasiou_stress(gamma, tau_y, m_r):
    """tau_y (1 - exp(-m_r gamma)): the regularized yield part of mu gamma."""
    return tau_y * -np.expm1(-m_r * gamma)


# -- the channel ------------------------------------------------------------------------------------

def channel_mesh(ny):
    """[0, H/2] x [0, H], 2 cells along x and ny across (amendment 1, item 1)."""
    return box_mesh(HALF, H, 2, ny)


def channel_conditions():
    """No slip on the walls; the full traction of the exact solution (p = -G x, tau_xy = -G (y - H/2)) on the
    ends: sigma n = (p, -tau_xy) at x = 0 (n = -x) and (-p, tau_xy) at x = H/2 (n = +x)."""
    tau = lambda y: -G * (y - HALF)                                                       # noqa: E731
    traction = {"left": lambda x, y: np.stack([0 * y, -tau(y)], axis=-1),
                "right": lambda x, y: np.stack([G * HALF + 0 * y, tau(y)], axis=-1)}
    return {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, traction


def profile(mesh, result, x=HALF / 2):
    """(y, u_x) at the P2 degrees of freedom on the cross-section x (default H/4), sorted by y."""
    pts = p2_points(mesh, result.edges)
    sel = np.isclose(pts[:, 0], x)
    order = np.argsort(pts[sel, 1])
    return pts[sel, 1][order], result.velocity[sel, 0][order]


def rate_of_stress(stress_of_rate, tau):
    """The shear rate gamma >= 0 with stress_of_rate(gamma) = tau (stress_of_rate increasing, 0 at 0)."""
    if tau <= 0:
        return 0.0
    hi = 1.0
    while stress_of_rate(hi) < tau:
        hi *= 2.0
    return brentq(lambda g: stress_of_rate(g) - tau, 0.0, hi, xtol=1e-300, rtol=4 * np.finfo(float).eps,
                  maxiter=500)


def root_reference(stress_of_rate, y):
    """(u at the heights y, flow rate per depth) from the 1D root solution."""
    gamma = lambda xi: rate_of_stress(stress_of_rate, G * xi)                              # noqa: E731
    u = []
    for yy in np.atleast_1d(y):
        xi = abs(yy - HALF)
        u.append(quad(gamma, xi, HALF, epsabs=1e-15, epsrel=1e-13, limit=400)[0])
    flow = 2 * quad(lambda xi: xi * gamma(xi), 0.0, HALF, epsabs=1e-15, epsrel=1e-13, limit=400)[0]
    return np.array(u), flow


def clipped_power_reference(y, mu_r, gamma_r, n, mu_min, mu_max):
    """Closed form of the clipped power law: Newtonian (mu_max or mu_min) where the law hits a limit."""
    K = mu_r * gamma_r ** (1 - n)
    def switch(mu):                      # the stress where K gamma^(n-1) = mu
        gamma = (mu / K) ** (1 / (n - 1))
        return mu * gamma
    if n < 1:
        segments = [(0.0, switch(mu_max), mu_max), (switch(mu_max), switch(mu_min), None), (switch(mu_min), np.inf, mu_min)]
    else:
        segments = [(0.0, switch(mu_min), mu_min), (switch(mu_min), switch(mu_max), None), (switch(mu_max), np.inf, mu_max)]

    def integrals(xi1, xi2):
        """(int gamma dxi, int xi gamma dxi) over [xi1, xi2] in the branches."""
        a = b = 0.0
        for t1, t2, mu in segments:
            lo, hi = max(xi1, t1 / G), min(xi2, t2 / G)
            if hi <= lo:
                continue
            if mu is None:
                c = (G / K) ** (1 / n)
                p, q = 1 + 1 / n, 2 + 1 / n
                a += c * (hi ** p - lo ** p) / p
                b += c * (hi ** q - lo ** q) / q
            else:
                a += G * (hi ** 2 - lo ** 2) / (2 * mu)
                b += G * (hi ** 3 - lo ** 3) / (3 * mu)
        return a, b
    u = np.array([integrals(abs(yy - HALF), HALF)[0] for yy in np.atleast_1d(y)])
    return u, 2 * integrals(0.0, HALF)[1]


def herschel_bulkley_exact(y, K, n, tau_y):
    """The exact (unregularized) Herschel–Bulkley channel, n = 1 and K = mu_p for Bingham: plug for xi < tau_y / G."""
    xi0 = tau_y / G
    c = (G / K) ** (1 / n)
    p = 1 + 1 / n
    def u_at(xi):
        xi = max(xi, xi0)
        return c * ((HALF - xi0) ** p - (xi - xi0) ** p) / p
    u = np.array([u_at(abs(yy - HALF)) for yy in np.atleast_1d(y)])
    # Q = 2 int_0^h u dxi = 2 [xi0 u(xi0) + int_xi0^h u dxi]
    s = HALF - xi0
    flow = 2 * (xi0 * c * s ** p / p + c * (s ** p * s - s ** (p + 1) / (p + 1)) / p)
    return u, flow
