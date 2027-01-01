# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The closed forms and beam theory behind the CAD natural frequency corpus (cad_modes_cases.json).

Contract version 17 section 8 registers the cases; this module computes their references from formulas and
from a one-dimensional solve of Timoshenko's beam equations. It uses numpy and scipy only and imports
nothing of the solvers it checks (not ``galerkin.structural_modes3d``, not simcase). Units are SI: lengths
in metres, frequencies in hertz.

- ``bar_axial_hz``: the axial frequencies of a uniform bar, f_n = (2n - 1) c / (4 L) with one end held and
  the other free, n c / (2 L) with both held, c = sqrt(E / rho). With Poisson's ratio 0 and the sides held
  by symmetry the three-dimensional bar has exactly these axial modes.
- ``bar_effective_mass_fraction``: the share of the mass that takes part in mode n of the held-free bar
  when the support moves along the bar, 8 / ((2n - 1)^2 pi^2); the shares sum to 1.
- ``series_bar_hz``: two bars bonded end to end, the first held at its far end and the second free:
  the roots of Z1 cos(k1 L1) cos(k2 L2) = Z2 sin(k1 L1) sin(k2 L2), Z = A sqrt(E rho), k = omega / c.
- ``timoshenko_cantilever_hz``: the bending frequencies of a clamped-free Timoshenko beam (shear and
  rotary inertia), from a quadratic finite element solve of its two equations refined until it no longer
  changes; ``cowper_kappa`` is the shear coefficient of a rectangle.
- ``euler_bernoulli_cantilever_hz``: the slender limit, the roots of 1 + cos(b) cosh(b) = 0.
- ``non_axial_floor_hz``: below this frequency a bar held by symmetry on its sides has only axial modes.
"""
import math

import numpy as np
from scipy import optimize, sparse
from scipy.sparse.linalg import eigsh


def wave_speed(young, density):
    return math.sqrt(young / density)


def bar_axial_hz(length, young, density, count, ends):
    """The lowest ``count`` axial frequencies of a uniform bar; ``ends`` "held-free" or "held-held"."""
    c = wave_speed(young, density)
    if ends == "held-free":
        return [(2 * n - 1) * c / (4 * length) for n in range(1, count + 1)]
    if ends == "held-held":
        return [n * c / (2 * length) for n in range(1, count + 1)]
    raise ValueError(ends)


def bar_effective_mass_fraction(n):
    """Mode n's effective mass along the held-free bar over the bar's mass."""
    return 8.0 / ((2 * n - 1) ** 2 * math.pi ** 2)


def non_axial_floor_hz(width, young, poisson, density):
    """The lowest frequency a mode other than an axial one can have in a bar of square side ``width`` whose
    four sides are held by symmetry: such a mode varies across the section, at least half a shear wave over
    the width, so f >= c_s / (2 width), c_s = sqrt(G / rho)."""
    shear = young / (2 * (1 + poisson))
    return math.sqrt(shear / density) / (2 * width)


def series_bar_hz(first, second, count, area=1.0):
    """The lowest ``count`` axial frequencies of two bars bonded end to end: ``first`` = (length, young,
    density) held at its far end, ``second`` likewise and free at its far end."""
    (l1, e1, r1), (l2, e2, r2) = first, second
    c1, c2 = wave_speed(e1, r1), wave_speed(e2, r2)
    z1, z2 = area * math.sqrt(e1 * r1), area * math.sqrt(e2 * r2)

    def g(omega):
        a, b = omega * l1 / c1, omega * l2 / c2
        return z1 * math.cos(a) * math.cos(b) - z2 * math.sin(a) * math.sin(b)

    # the roots are at least pi / (l1 / c1 + l2 / c2) / 4 apart; scan finer than that and bracket each sign change
    step = math.pi / (l1 / c1 + l2 / c2) / 64
    roots, w = [], step / 2
    while len(roots) < count:
        if g(w) * g(w + step) < 0:
            roots.append(optimize.brentq(g, w, w + step, xtol=1e-14, rtol=1e-15, maxiter=200))
        w += step
    return [r / (2 * math.pi) for r in roots]


def cowper_kappa(poisson):
    """Cowper's shear coefficient of a rectangular section, 10 (1 + nu) / (12 + 11 nu)."""
    return 10 * (1 + poisson) / (12 + 11 * poisson)


def euler_bernoulli_cantilever_hz(length, young, density, area, inertia, count):
    """Clamped-free Euler-Bernoulli frequencies: (b_n / L)^2 sqrt(E I / (rho A)) / (2 pi), 1 + cos b cosh b = 0."""
    roots = []
    for n in range(1, count + 1):
        guess = (2 * n - 1) * math.pi / 2
        roots.append(optimize.brentq(lambda b: 1 + math.cos(b) * math.cosh(b), guess - 1, guess + 1, xtol=1e-15))
    return [(b / length) ** 2 * math.sqrt(young * inertia / (density * area)) / (2 * math.pi) for b in roots]


def _timoshenko_fe(length, young, poisson, density, area, inertia, kappa, count, elements):
    shear = young / (2 * (1 + poisson))
    xg, wg = np.polynomial.legendre.leggauss(4)
    nn = 2 * elements + 1
    h = length / elements
    ke = np.zeros((6, 6))
    me = np.zeros((6, 6))
    for xi, w in zip(xg, wg):
        shape = np.array([xi * (xi - 1) / 2, 1 - xi * xi, xi * (xi + 1) / 2])
        slope = np.array([xi - 0.5, -2 * xi, xi + 0.5]) * 2 / h
        zero = np.zeros(3)
        w_slope, psi = np.concatenate([slope, zero]), np.concatenate([zero, shape])
        psi_slope, w_val = np.concatenate([zero, slope]), np.concatenate([shape, zero])
        gamma = w_slope - psi
        jw = w * h / 2
        ke += jw * (young * inertia * np.outer(psi_slope, psi_slope) + kappa * shear * area * np.outer(gamma, gamma))
        me += jw * (density * area * np.outer(w_val, w_val) + density * inertia * np.outer(psi, psi))
    rows, cols, kv, mv = [], [], [], []
    for e in range(elements):
        nodes = [2 * e, 2 * e + 1, 2 * e + 2]
        dofs = nodes + [nn + n for n in nodes]
        for a in range(6):
            for b in range(6):
                rows.append(dofs[a])
                cols.append(dofs[b])
                kv.append(ke[a, b])
                mv.append(me[a, b])
    size = 2 * nn
    k = sparse.csr_matrix((kv, (rows, cols)), shape=(size, size))
    m = sparse.csr_matrix((mv, (rows, cols)), shape=(size, size))
    free = np.setdiff1d(np.arange(size), [0, nn])          # w and psi held at x = 0
    k, m = k[free][:, free], m[free][:, free]
    start = np.linspace(1.0, 2.0, k.shape[0])     # a fixed start, so that the corpus is written the same every time
    values = eigsh(k, k=count, M=m, sigma=0, which="LM", v0=start)[0]
    return np.sort(np.sqrt(values)) / (2 * math.pi)


def timoshenko_cantilever_fe_hz(length, young, poisson, density, area, inertia, count, kappa=None, elements=800):
    """The lowest ``count`` bending frequencies of a clamped-free Timoshenko beam in one plane by a quadratic
    element solve of kappa G A (w'' - psi') + rho A omega^2 w = 0 and E I psi'' + kappa G A (w' - psi) +
    rho I omega^2 psi = 0, w = psi = 0 at the clamp, shear and moment zero at the free end: a check of the closed
    equation (``timoshenko_cantilever_hz``), not the corpus's reference. At 200, 400 and 800 elements it is within
    8.8e-8 of the closed equation on the corpus's beams; its shift-invert rounding differs between BLAS kernels and
    grows with the element count (3.1e-7 at 1600)."""
    kappa = cowper_kappa(poisson) if kappa is None else kappa
    return [float(f) for f in _timoshenko_fe(length, young, poisson, density, area, inertia, kappa, count, elements)]


def _timoshenko_parameters(length, young, poisson, density, area, inertia, kappa, hz):
    """b^2 = rho A omega^2 L^4 / (E I), r^2 = I / (A L^2), s^2 = E I / (kappa G A L^2) at ``hz``."""
    shear = young / (2 * (1 + poisson))
    omega = 2 * math.pi * hz
    b2 = density * area * omega ** 2 * length ** 4 / (young * inertia)
    return b2, inertia / (area * length ** 2), young * inertia / (kappa * shear * area * length ** 2)


def timoshenko_cantilever_hz(length, young, poisson, density, area, inertia, count, kappa=None):
    """The lowest ``count`` bending frequencies of a clamped-free Timoshenko beam in one plane, from the closed
    frequency equation (Huang 1961, J. Appl. Mech. 28, 579), divided by cosh(b alpha) so that it stays finite:
    2 / cosh(b alpha) + (b^2 (r^2 - s^2)^2 + 2) cos(b beta)
    - b (r^2 + s^2) / sqrt(1 - b^2 r^2 s^2) tanh(b alpha) sin(b beta) = 0,
    alpha, beta = sqrt((-+ (r^2 + s^2) + sqrt((r^2 - s^2)^2 + 4 / b^2)) / 2), with b, r and s of
    ``_timoshenko_parameters``; valid below the second spectrum (b^2 r^2 s^2 < 1). Each root is bracketed between
    0.85 and 1 times the Euler-Bernoulli frequency of the same mode (shear and rotary inertia lower every
    frequency) and found by Brent's method on scalar arithmetic alone, so that no BLAS kernel enters."""
    kappa = cowper_kappa(poisson) if kappa is None else kappa

    def equation(hz):
        b2, r2, s2 = _timoshenko_parameters(length, young, poisson, density, area, inertia, kappa, hz)
        if b2 * r2 * s2 >= 1:
            raise ValueError("the frequency is above the beam's second spectrum, where this equation does not hold")
        b = math.sqrt(b2)
        root = math.sqrt((r2 - s2) ** 2 + 4 / b2)
        alpha, beta = math.sqrt((root - (r2 + s2)) / 2), math.sqrt((root + (r2 + s2)) / 2)
        return (2 / math.cosh(b * alpha) + (b2 * (r2 - s2) ** 2 + 2) * math.cos(b * beta)
                - b * (r2 + s2) / math.sqrt(1 - b2 * r2 * s2) * math.tanh(b * alpha) * math.sin(b * beta))

    euler = euler_bernoulli_cantilever_hz(length, young, density, area, inertia, count)
    return [optimize.brentq(equation, 0.85 * f, f, xtol=1e-14 * f, rtol=4 * np.finfo(float).eps, maxiter=200)
            for f in euler]


def rectangle(width, depth):
    """Area and the second moments about the two axes of a ``width`` (y) x ``depth`` (z) rectangle:
    (A, I for bending in z (about y), I for bending in y (about z))."""
    return width * depth, width * depth ** 3 / 12, depth * width ** 3 / 12
