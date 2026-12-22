# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The terms of Menter's k-omega SST model (1994, form "SSTm") at points, for a 2D incompressible RANS solver.

Model terms only: this module has no solver yet and nothing here is a validated flow prediction.

Reference: F. R. Menter, AIAA Journal 32(8), 1994, as stated by the NASA Turbulence Modeling Resource. In the form
SSTm the production is P = nu_t S^2 with S^2 = 2 S_ij S_ij, and 2k/3 is left out of the momentum equation, so the
pressure of a flow computed with it is p + (2/3) rho k. nu_t uses the vorticity magnitude Omega; the limiter
min(P, 20 beta* k omega) acts in the k equation only.

The second unknown is g = omega^(-1/2) (s^(1/2)), which is zero at a no-slip wall and linear next to it:
omega -> 6 nu/(beta_1 y^2) is g -> sqrt(beta_1/(6 nu)) y. With D = nu + sigma_omega nu_t the omega equation becomes

    u.grad g = div(D grad g) - 3 D |grad g|^2/g + beta/(2 g) - gamma g^3 S^2/2
               + 2 (1 - F1) sigma_omega2 g^2 grad k.grad g.
"""
from types import MappingProxyType
from typing import NamedTuple

import numpy as np

BETA_STAR, KAPPA, A1 = 0.09, 0.41, 0.31
SIGMA_K1, SIGMA_K2 = 0.85, 1.0
SIGMA_W1, SIGMA_W2 = 0.5, 0.856
BETA_1, BETA_2 = 0.075, 0.0828
GAMMA_1 = BETA_1 / BETA_STAR - SIGMA_W1 * KAPPA ** 2 / np.sqrt(BETA_STAR)
GAMMA_2 = BETA_2 / BETA_STAR - SIGMA_W2 * KAPPA ** 2 / np.sqrt(BETA_STAR)
PRODUCTION_LIMIT = 20.0
CONSTANTS = MappingProxyType({
    "beta_star": BETA_STAR, "kappa": KAPPA, "a_1": A1, "sigma_k1": SIGMA_K1, "sigma_k2": SIGMA_K2,
    "sigma_omega1": SIGMA_W1, "sigma_omega2": SIGMA_W2, "beta_1": BETA_1, "beta_2": BETA_2,
    "gamma_1": float(GAMMA_1), "gamma_2": float(GAMMA_2), "production_limit": PRODUCTION_LIMIT})

_G_FLOOR = 1e-3                 # the floor of g where the model divides by it, relative to the element's largest |g|
_ARGUMENT_CAP = 10.0            # tanh(x^2) and tanh(x^4) are 1 to rounding beyond it


class SstTerms(NamedTuple):
    """Point values: eddy_viscosity nu_t (m^2/s), k_production (limited) and k_destruction (m^2/s^3), the blended
    sigma_k, sigma_omega, beta and gamma, the blending functions f1 and f2, g_source (s^(-1/2); every term of the g
    equation without a second derivative, on its right-hand side), and floor_active, true where g was below its
    floor (a negative k is not flagged)."""
    eddy_viscosity: np.ndarray
    k_production: np.ndarray
    k_destruction: np.ndarray
    sigma_k: np.ndarray
    sigma_omega: np.ndarray
    beta: np.ndarray
    gamma: np.ndarray
    f1: np.ndarray
    f2: np.ndarray
    g_source: np.ndarray
    floor_active: np.ndarray


def _larger(a, b):
    return np.where(np.real(a) >= np.real(b), a, b)


def _smaller(a, b):
    return np.where(np.real(a) <= np.real(b), a, b)


def sst_terms(k, g, k_gradient, g_gradient, strain_rate, vorticity, distance, viscosity, g_scale):
    """The SSTm terms at points; real or complex (complex-step safe: branches are taken on real parts).

    k (m^2/s^2) and g (s^(1/2)) of any shape, their gradients with a trailing axis of 2, strain_rate
    S = sqrt(2 S_ij S_ij) and vorticity |Omega| (1/s, >= 0), distance to the wall (m, > 0), viscosity nu (m^2/s), and
    g_scale > 0 (s^(1/2)), the largest |g| of the element that holds the point. Returns :class:`SstTerms`.

    Where the model divides by g it uses max(g, 1e-3 g_scale); a converged flow must not touch that floor
    (``floor_active``). k enters nu_t, the blending and the production as max(k, 0); the destruction
    beta* k omega stays linear in k, which drives a negative k back to zero. The published floor 1e-20 of the cross
    diffusion CD_kw is a number with units; its limit 0 is used, so the terms do not depend on the units.
    """
    floor = _G_FLOOR * g_scale
    active = np.real(g) < np.real(floor)
    gp = np.where(active, floor, g)
    kp = np.where(np.real(k) > 0, k, 0.0)
    omega = 1.0 / gp ** 2
    root_k = np.sqrt(kp)
    turbulent = root_k / (BETA_STAR * omega * distance)
    viscous = 500.0 * viscosity / (distance ** 2 * omega)
    dot = np.sum(k_gradient * g_gradient, axis=-1)
    cross = -4.0 * SIGMA_W2 * dot / gp                                      # 2 sigma_w2 grad k.grad omega / omega
    positive = np.real(cross) > 0
    capped = np.where(positive, 4.0 * SIGMA_W2 * kp / (np.where(positive, cross, 1.0) * distance ** 2), np.inf)
    arg1 = _smaller(_smaller(_larger(turbulent, viscous), capped), _ARGUMENT_CAP)
    arg2 = _smaller(_larger(2.0 * turbulent, viscous), _ARGUMENT_CAP)
    f1, f2 = np.tanh(arg1 ** 4), np.tanh(arg2 ** 2)

    def blend(inner, outer):
        return f1 * inner + (1.0 - f1) * outer

    beta, gamma, sigma_omega = blend(BETA_1, BETA_2), blend(GAMMA_1, GAMMA_2), blend(SIGMA_W1, SIGMA_W2)
    nu_t = A1 * kp / _larger(A1 * omega, vorticity * f2)
    production = _smaller(nu_t * strain_rate ** 2, PRODUCTION_LIMIT * BETA_STAR * kp * omega)
    diffusivity = viscosity + sigma_omega * nu_t
    g_source = (0.5 * beta / gp - 3.0 * diffusivity * np.sum(g_gradient * g_gradient, axis=-1) / gp
                - 0.5 * gamma * gp ** 3 * strain_rate ** 2 + 2.0 * (1.0 - f1) * SIGMA_W2 * gp ** 2 * dot)
    return SstTerms(nu_t, production, BETA_STAR * k * omega, blend(SIGMA_K1, SIGMA_K2), sigma_omega, beta, gamma,
                    f1, f2, g_source, active)
