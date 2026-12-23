# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form Fickian moisture in one and two layers, and the bending of a layer that dries or wets.

The unknown is the relative humidity w = C / C_sat, continuous between materials; the flux is -D C_sat dw/dx.

two_layer_uptake    layers 0 <= x <= L1 and L1 <= x <= L1 + L2, w = 0 at t = 0 and w = 1 on both faces after:
                    w = 1 - sum c_n phi_n(x) exp(-m_n^2 t), phi_n = sin(a1 x) sin(a2 L2) in layer 1 and
                    sin(a2 (L - x)) sin(a1 L1) in layer 2, a_i = m / sqrt(D_i), with the roots m_n of
                    k1 a1 cos(a1 L1) sin(a2 L2) + k2 a2 cos(a2 L2) sin(a1 L1) = 0, k_i = D_i C_sat,i.
                    A root where both sines vanish has phi_n = 0 and would be lost: such layers (their
                    L_i / sqrt(D_i) in the ratio of two small integers) are refused.
two_layer_steady    w linear in each layer between two face values, flux q = (w0 - w1) / (L1/k1 + L2/k2).
one_sided_uptake    one layer, w = 1 on x = 0 from t = 0, sealed at x = L, w = 0 before:
                    w = 1 - sum 4/(p pi) sin(b x) exp(-D b^2 t), b = p pi/(2 L), p odd. ``curvature`` is that of the
                    free plate whose strain is ``strain`` w: (12/L^3) integral strain w (x - L/2) dx, positive
                    when the strain grows with x.

Source (title only, equation numbers not checked): J. Crank, The Mathematics of Diffusion, 2nd ed. (1975), plane
sheet and composite sheet. The series are checked here against a separate finite-volume solve.

SI units, keyword-only registry names after ``points`` ((N,) metres through the thickness).
"""
import numpy as np
from scipy.optimize import brentq

from ._checks import pair, refuse_text

__all__ = ["two_layer_uptake", "two_layer_steady", "one_sided_uptake"]


def _positive(value, name):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not (np.isfinite(a) and a > 0):
        raise ValueError(f"{name} must be a finite number > 0")
    return float(a)


def _layers(**values):
    refuse_text(**values)
    return [tuple(_positive(v, name) for v in pair(value, name)) for name, value in values.items()]


def _points(points, length):
    x = np.asarray(points, dtype=float)
    if x.ndim != 1 or np.any(x < -1e-12 * length) or np.any(x > length * (1 + 1e-12)):
        raise ValueError("points must be (N,) positions through the thickness")
    return x


def two_layer_uptake(points, *, thickness, diffusion_coefficient, saturated_moisture_concentration, time):
    """(N,) relative humidity at one ``time`` (s) > 0."""
    (l1, l2), (d1, d2), (s1, s2) = _layers(
        thickness=thickness, diffusion_coefficient=diffusion_coefficient,
        saturated_moisture_concentration=saturated_moisture_concentration)
    refuse_text(points=points, time=time)
    t = _positive(time, "time")
    x = _points(points, l1 + l2)
    p1, p2 = l1 / np.sqrt(d1), l2 / np.sqrt(d2)
    # modes up to exp(-m^2 t) = 1e-17, on a grid much finer than their spacing
    top = max(np.sqrt(40 / t), 3 * np.pi / (p1 + p2))
    grid = np.linspace(0, top, max(int(400 * top * (p1 + p2) / np.pi), 2000))[1:]
    weight1, weight2 = np.sqrt(d1) * s1, np.sqrt(d2) * s2
    jump = lambda m: weight1 * np.cos(m * p1) * np.sin(m * p2) + weight2 * np.cos(m * p2) * np.sin(m * p1)
    both = np.hypot(np.sin(grid * p1), np.sin(grid * p2))
    if both[grid > np.pi / (2 * (p1 + p2))].min() < 1e-2:
        raise ValueError("the two layers have commensurate diffusion times: a mode of the series vanishes")
    value = jump(grid)
    roots = np.array([brentq(jump, grid[i], grid[i + 1], xtol=1e-16 * top, rtol=1e-15)
                      for i in np.flatnonzero(value[:-1] * value[1:] < 0)])
    w = np.ones_like(x)
    for m in roots:
        a1, a2, n1, n2 = m / np.sqrt(d1), m / np.sqrt(d2), np.sin(m * p2), np.sin(m * p1)
        overlap = s1 * n1 * (1 - np.cos(a1 * l1)) / a1 + s2 * n2 * (1 - np.cos(a2 * l2)) / a2
        square = (s1 * n1**2 * (l1 / 2 - np.sin(2 * a1 * l1) / (4 * a1))
                  + s2 * n2**2 * (l2 / 2 - np.sin(2 * a2 * l2) / (4 * a2)))
        shape = np.where(x <= l1, n1 * np.sin(a1 * x), n2 * np.sin(a2 * (l1 + l2 - x)))
        w -= overlap / square * shape * np.exp(-m * m * t)
    return w


def two_layer_steady(points, *, thickness, diffusion_coefficient, saturated_moisture_concentration,
                     relative_humidity):
    """((N,) relative humidity, mass flux kg/(m^2 s) toward +x) between two face values."""
    (l1, l2), (d1, d2), (s1, s2) = _layers(
        thickness=thickness, diffusion_coefficient=diffusion_coefficient,
        saturated_moisture_concentration=saturated_moisture_concentration)
    refuse_text(relative_humidity=relative_humidity)
    w0, w1 = (float(v) for v in pair(relative_humidity, "relative_humidity"))
    x = _points(points, l1 + l2)
    flux = (w0 - w1) / (l1 / (d1 * s1) + l2 / (d2 * s2))
    return np.where(x <= l1, w0 - flux * x / (d1 * s1), w1 + flux * (l1 + l2 - x) / (d2 * s2)), flux


def one_sided_uptake(points, *, thickness, diffusion_coefficient, time, strain):
    """((N,) relative humidity, free-plate curvature 1/m for the saturated swelling ``strain``)."""
    refuse_text(thickness=thickness, diffusion_coefficient=diffusion_coefficient, time=time, strain=strain)
    length, d, t = (_positive(v, n) for v, n in ((thickness, "thickness"),
                                                 (diffusion_coefficient, "diffusion_coefficient"), (time, "time")))
    x = _points(points, length)
    odd = np.arange(1, 2 * int(np.sqrt(40 / (d * t)) * length / np.pi + 2) + 2, 2)
    b = odd * np.pi / (2 * length)
    c = 4 / (odd * np.pi) * np.exp(-d * b * b * t)
    w = 1 - np.sin(np.outer(x, b)) @ c
    moment = -np.sum(c * (np.sin(b * length) / b**2 - length / (2 * b)))
    return w, float(12 / length**3 * float(strain) * moment)
