# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms of the solute gates of galerkin.richards_solute (no solver code, no OpenPhysics import).

first_type, third_type: van Genuchten and Alves (1982) A1 and A2 with retardation R (checked against
    their Table 6).
steady_decay: the steady third-type profile with first-order decay of the liquid phase (derived).
diffusion: c = erfc(x / (2 sqrt(D t))).
strip: Wexler (1992) eq. 91a restated (checked against his sample problem 7), by adaptive quadrature in
    tau = z^4 (Wexler's 91b substitution), with optional mirror images for no-flux sides at y = 0 and y = width.
"""
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import erfc, erfcx


def first_type(x, t, v, D, R=1.0):
    x = np.asarray(x, dtype=float)
    s = 2 * np.sqrt(D * R * t)
    a, b = (R * x - v * t) / s, (R * x + v * t) / s
    return 0.5 * erfc(a) + 0.5 * np.exp(v * x / D - b * b) * erfcx(b)


def third_type(x, t, v, D, R=1.0):
    x = np.asarray(x, dtype=float)
    s = 2 * np.sqrt(D * R * t)
    a, b = (R * x - v * t) / s, (R * x + v * t) / s
    return (0.5 * erfc(a) + np.sqrt(v * v * t / (np.pi * D * R)) * np.exp(-a * a)
            - 0.5 * (1 + v * x / D + v * v * t / (D * R)) * np.exp(v * x / D - b * b) * erfcx(b))


def steady_decay(x, v, D, mu):
    u = v * math.sqrt(1.0 + 4.0 * mu * D / v ** 2)
    return 2 * v / (v + u) * np.exp((v - u) * np.asarray(x) / (2 * D))


def diffusion(x, t, D):
    return erfc(np.asarray(x) / (2 * math.sqrt(D * t)))


def _strip_factor(y, tau, Dy, strips):
    s = 2 * math.sqrt(Dy * tau)
    return sum(erfc((y1 - y) / s) - erfc((y2 - y) / s) for y1, y2 in strips)


def strips_of(Y1, Y2, width=None, images=8):
    if width is None:
        return [(Y1, Y2)]
    out = []
    for k in range(-images, images + 1):
        out.append((Y1 + 2 * k * width, Y2 + 2 * k * width))
        out.append((-Y2 + 2 * k * width, -Y1 + 2 * k * width))
    return out


def strip(x, y, t, V, Dx, Dy, Y1, Y2, lam=0.0, width=None, epsabs=1e-13, epsrel=1e-11):
    """C/C0 at (x > 0, y) and time t (Wexler 91a), by quad over z with tau = z^4 (d tau = 4 z^3 dz)."""
    if x <= 0:
        return float(sum(0.5 * (erfc((y1 - y) * 1e30) - erfc((y2 - y) * 1e30)) for y1, y2 in strips_of(Y1, Y2, width)))
    st = strips_of(Y1, Y2, width)

    def f(z):
        tau = z ** 4
        if tau <= 0:
            return 0.0
        e = -lam * tau - (x - V * tau) ** 2 / (4 * Dx * tau)
        if e < -745:
            return 0.0
        return 4 * z ** 3 * tau ** -1.5 * math.exp(e) * _strip_factor(y, tau, Dy, st)

    zt = t ** 0.25
    # split at the advective arrival to help the adaptive rule
    za = min(zt, (x / V) ** 0.25)
    val = 0.0
    err = 0.0
    for a, b in ((0.0, za), (za, zt)):
        if b > a:
            v, e = quad(f, a, b, epsabs=epsabs, epsrel=epsrel, limit=400)
            val += v
            err += e
    return x / (4 * math.sqrt(math.pi * Dx)) * val, x / (4 * math.sqrt(math.pi * Dx)) * err
