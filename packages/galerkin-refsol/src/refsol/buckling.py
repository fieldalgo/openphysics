# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form elastic buckling: Euler columns, shear-deformable columns (Engesser and Haringx), simply supported
rectangular plates (Bryan).

Columns (length L, bending stiffness EI, end conditions ``kind``, x = 0 at the first named end):

    "pinned-pinned"    w = 0, M = 0 at both ends
    "clamped-free"     clamped at x = 0, free at x = L
    "clamped-clamped"  clamped at both ends
    "clamped-pinned"   clamped at x = 0, pinned at x = L

Shear-deformable column, shear stiffness G = kappa * shear_modulus * cross_section_area, rotation psi and deflection
w; the energy

    Pi = 1/2 int EI psi'^2 + 1/2 int Gt (w' - psi)^2 - 1/2 int P w'^2,

with Gt = G (``shear_model="engesser"``) or Gt = G + P (``"haringx"``). Euler-Lagrange: EI psi'' + Gt (w' - psi) = 0
and (Gt (w' - psi) - P w')' = 0, so Q = Gt (w' - psi) - P w' is a constant (the transverse end reaction). With
eps = P/Gt and mu^2 = P/(EI (1 - eps)): psi'' + mu^2 psi = -mu^2 Q/P and w' = (psi + Q/Gt)/(1 - eps). Writing z = mu L,
the characteristic equations are

    pinned-pinned  z = pi;  clamped-free  z = pi/2;  clamped-clamped  z = 2 pi (symmetric mode) or
    tan(z/2) = (z/2)(1 - eps) (antisymmetric);  clamped-pinned  tan z = z (1 - eps).

For a given z, P(z) is explicit: Engesser P = P_z/(1 + P_z/G), Haringx P (1 + P/G) = P_z, with P_z = EI z^2/L^2. The
first three cases are therefore the Engesser and Haringx formulas with the Euler load of the effective length; the
clamped-pinned root and the antisymmetric clamped-clamped root are found with brentq. For a fixed eps the
antisymmetric root exceeds 2 pi, so the symmetric clamped-clamped mode is always the lower one; ``mode_symmetry``
records it. Without shear (G -> infinity) every case reduces to Euler: z = pi, pi/2, 2 pi and z0 = 4.4934094579...,
the first positive root of tan z = z.

Cowper's shear correction factors: rectangle 10 (1 + nu)/(12 + 11 nu), solid circle 6 (1 + nu)/(7 + 6 nu).

Plate a x b (``length = (a, b)``), thickness t, simply supported on all edges, compressive N_x and N_y = beta N_x
(``load_ratio`` beta, negative for tension): w = sin(m pi x/a) sin(n pi y/b) and

    N_x,cr = pi^2 D min_(m, n >= 1) (m^2/a^2 + n^2/b^2)^2 / (m^2/a^2 + beta n^2/b^2),   D = E t^3/(12 (1 - nu^2)),

over the modes with a positive denominator. Since the denominator is at most max(1, beta)(m^2/a^2 + n^2/b^2), only
modes with m^2/a^2 + n^2/b^2 <= max(1, beta) f_best can win, so the search is finite and exact.
``plate_buckling_coefficient`` k = N_x,cr b^2/(pi^2 D); ties go to the smaller (m, n).

All quantities SI, keyword-only registry names; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from ._checks import pair, refuse_text

__all__ = ["ColumnBuckling", "PlateBuckling", "cowper_shear_correction", "euler_column", "shear_column",
           "euler_column_mode", "shear_column_mode", "plate_simply_supported", "plate_mode"]

KINDS = ("pinned-pinned", "clamped-free", "clamped-clamped", "clamped-pinned")
SHEAR_MODELS = ("engesser", "haringx")
_XTOL, _RTOL = 1e-15, 4.0 * np.finfo(float).eps


@dataclass
class ColumnBuckling:
    critical_force: float      # N, the lowest critical axial force
    mode_symmetry: str | None  # "symmetric" or "antisymmetric" for clamped-clamped, else None


@dataclass
class PlateBuckling:
    critical_force_per_length: float   # N/m, N_x at buckling
    plate_buckling_coefficient: float  # k = N_x,cr b^2/(pi^2 D)
    half_wave_count: tuple             # (m, n) half-waves along a and b


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _poisson(value):
    nu = _real(value, "poisson_ratio", positive=False)
    if not -1.0 < nu < 0.5:
        raise ValueError("poisson_ratio must be in (-1, 0.5)")
    return nu


def _choice(value, name, options):
    if not isinstance(value, str) or value not in options:
        raise ValueError(f"{name} must be one of {', '.join(options)}")
    return value


# ---- columns ----------------------------------------------------------------------------------------------------

def _root(fun, lo, hi):
    return brentq(fun, lo, hi, xtol=_XTOL, rtol=_RTOL, maxiter=200)


#: z0, the first positive root of tan z = z (Euler clamped-pinned): 4.493409457909064...
Z0 = _root(lambda z: math.sin(z) - z * math.cos(z), math.pi, 1.5 * math.pi)


class _Column:
    """P(z), eps(z) for one column; ``shear`` is None for Euler."""

    def __init__(self, ei, length, shear=None, model="engesser"):
        self.ei, self.length, self.shear, self.model = ei, length, shear, model

    def force(self, z):
        pz = self.ei * z * z / (self.length * self.length)
        if self.shear is None:
            return pz
        if self.model == "engesser":
            return pz / (1.0 + pz / self.shear)
        return 2.0 * pz / (1.0 + math.sqrt(1.0 + 4.0 * pz / self.shear))

    def eps(self, z):
        if self.shear is None:
            return 0.0
        p = self.force(z)
        return p / (self.shear if self.model == "engesser" else self.shear + p)

    def solve(self, kind):
        """(z, P, symmetry) of the lowest mode."""
        if kind == "pinned-pinned":
            z = math.pi
        elif kind == "clamped-free":
            z = 0.5 * math.pi
        elif kind == "clamped-pinned":
            z = _root(lambda z: math.sin(z) - z * (1.0 - self.eps(z)) * math.cos(z), math.pi, 1.5 * math.pi)
        else:
            y = _root(lambda y: math.sin(y) - y * (1.0 - self.eps(2.0 * y)) * math.cos(y), math.pi, 1.5 * math.pi)
            sym, anti = self.force(2.0 * math.pi), self.force(2.0 * y)
            if sym <= anti:
                return 2.0 * math.pi, sym, "symmetric"
            return 2.0 * y, anti, "antisymmetric"
        return z, self.force(z), None

    def mode(self, kind, x):
        """(w, psi) unnormalized at x, from the closed forms; psi is w' for Euler."""
        z, p, sym = self.solve(kind)
        L = self.length
        mu = z / L
        e = self.eps(z)
        s, c = np.sin(mu * x), np.cos(mu * x)
        if kind == "pinned-pinned":
            return s / (mu * (1.0 - e)), c
        if kind == "clamped-free" or sym == "symmetric":
            return (1.0 - c) / (mu * (1.0 - e)), s
        if kind == "clamped-pinned":
            a, b = math.tan(z), 1.0
        else:  # antisymmetric clamped-clamped
            a, b = (1.0 - math.cos(z)) / math.sin(z), 1.0
        # B = Q/P = b: psi = a s + b c - b, w = (a (1 - c)/mu + b s/mu)/(1 - eps) - b x
        return (a * (1.0 - c) / mu + b * s / mu) / (1.0 - e) - b * x, a * s + b * c - b

    def slope(self, kind, x):
        """w'(x) = (psi + Q/Gt)/(1 - eps) (Euler: psi)."""
        z, p, sym = self.solve(kind)
        mu, e = z / self.length, self.eps(z)
        w, psi = self.mode(kind, x)
        if kind in ("clamped-pinned",) or sym == "antisymmetric":
            q_over_gt = e        # Q = B P = P, Q/Gt = eps
        else:
            q_over_gt = 0.0
        return (psi + q_over_gt) / (1.0 - e)


def _column(youngs_modulus, second_moment_of_area, length):
    refuse_text(youngs_modulus=youngs_modulus, second_moment_of_area=second_moment_of_area, length=length)
    return (_real(youngs_modulus, "youngs_modulus") * _real(second_moment_of_area, "second_moment_of_area"),
            _real(length, "length"))


def _shear(shear_modulus, cross_section_area, shear_correction_factor):
    refuse_text(shear_modulus=shear_modulus, cross_section_area=cross_section_area,
                shear_correction_factor=shear_correction_factor)
    return (_real(shear_correction_factor, "shear_correction_factor") * _real(shear_modulus, "shear_modulus")
            * _real(cross_section_area, "cross_section_area"))


def cowper_shear_correction(*, poisson_ratio, kind) -> float:
    """Cowper's shear correction factor kappa for a rectangular or solid circular section."""
    refuse_text(poisson_ratio=poisson_ratio)
    nu = _poisson(poisson_ratio)
    kind = _choice(kind, "kind", ("rectangle", "circle"))
    if kind == "rectangle":
        return 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu)
    return 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu)


def euler_column(*, youngs_modulus, second_moment_of_area, length, kind) -> ColumnBuckling:
    """Euler critical force EI z^2/L^2 with z = pi, pi/2, 2 pi or z0 for the four ``kind`` of ends."""
    ei, L = _column(youngs_modulus, second_moment_of_area, length)
    kind = _choice(kind, "kind", KINDS)
    _, p, sym = _Column(ei, L).solve(kind)
    return ColumnBuckling(p, sym)


def shear_column(*, youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                 shear_correction_factor, length, kind, shear_model) -> ColumnBuckling:
    """Critical force of a shear-deformable column, Engesser or Haringx form (see the module docstring)."""
    ei, L = _column(youngs_modulus, second_moment_of_area, length)
    g = _shear(shear_modulus, cross_section_area, shear_correction_factor)
    kind = _choice(kind, "kind", KINDS)
    model = _choice(shear_model, "shear_model", SHEAR_MODELS)
    _, p, sym = _Column(ei, L, g, model).solve(kind)
    return ColumnBuckling(p, sym)


def _normalized_mode(col, kind, points):
    L = col.length
    x = np.asarray(points)
    if x.ndim != 1 or x.dtype.kind not in "iuf" or not np.all(np.isfinite(x)):
        raise ValueError("points must be a 1D array of finite positions x")
    if np.any(x < 0.0) or np.any(x > L):
        raise ValueError("points must lie in [0, length]")
    # the largest |w| on [0, L]: the end points and the interior roots of w' (refined with brentq)
    grid = np.linspace(0.0, L, 2001)
    d = col.slope(kind, grid)
    cand = [0.0, L]
    for i in np.flatnonzero(np.sign(d[:-1]) * np.sign(d[1:]) < 0):
        cand.append(brentq(lambda t: float(col.slope(kind, np.array([t]))[0]), grid[i], grid[i + 1],
                           xtol=1e-15 * L, rtol=_RTOL))
    cand.extend(grid[np.flatnonzero(d == 0.0)])
    wc, _ = col.mode(kind, np.array(cand))
    k = int(np.argmax(np.abs(wc)))
    scale = wc[k]
    w, psi = col.mode(kind, x.astype(float))
    return np.stack([w / scale, psi * L / scale], -1)


def euler_column_mode(points, *, length, kind) -> np.ndarray:
    """Euler mode at ``points`` (x): columns w (max |w| = 1, the largest deflection positive) and w' L."""
    refuse_text(points=points, length=length)
    L = _real(length, "length")
    kind = _choice(kind, "kind", KINDS)
    return _normalized_mode(_Column(1.0, L), kind, points)


def shear_column_mode(points, *, youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                      shear_correction_factor, length, kind, shear_model) -> np.ndarray:
    """Mode of ``shear_column`` at ``points`` (x): columns w (max |w| = 1, the largest deflection positive) and
    psi L (the rotation of the cross-section times L)."""
    refuse_text(points=points)
    ei, L = _column(youngs_modulus, second_moment_of_area, length)
    g = _shear(shear_modulus, cross_section_area, shear_correction_factor)
    kind = _choice(kind, "kind", KINDS)
    model = _choice(shear_model, "shear_model", SHEAR_MODELS)
    return _normalized_mode(_Column(ei, L, g, model), kind, points)


# ---- plates -----------------------------------------------------------------------------------------------------

def _plate_geometry(length):
    refuse_text(length=length)
    a, b = (_real(v, "length") for v in pair(length, "length"))
    return a, b


def plate_simply_supported(*, youngs_modulus, poisson_ratio, thickness, length, load_ratio=0.0) -> PlateBuckling:
    """Simply supported a x b plate (``length = (a, b)``) under N_x and N_y = load_ratio * N_x."""
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
                load_ratio=load_ratio)
    e = _real(youngs_modulus, "youngs_modulus")
    nu = _poisson(poisson_ratio)
    t = _real(thickness, "thickness")
    a, b = _plate_geometry(length)
    beta = _real(load_ratio, "load_ratio", positive=False)
    d = e * t ** 3 / (12.0 * (1.0 - nu * nu))
    p, q = 1.0 / (a * a), 1.0 / (b * b)

    def f(m, n):
        den = m * m * p + beta * n * n * q
        return (m * m * p + n * n * q) ** 2 / den if den > 0.0 else math.inf

    m0 = int(math.floor(a * math.sqrt(max(-beta, 0.0)) / b)) + 1
    while f(m0, 1) == math.inf:
        m0 += 1
    best, mn = f(m0, 1), (m0, 1)
    bound = max(1.0, beta) * best
    m = 1
    while m * m * p + q <= bound:
        n = 1
        while m * m * p + n * n * q <= bound:
            v = f(m, n)
            if v < best or (v == best and (m, n) < mn):
                best, mn = v, (m, n)
            n += 1
        m += 1
    n_cr = math.pi ** 2 * d * best
    return PlateBuckling(n_cr, best * b * b, mn)


def plate_mode(points, *, length, half_wave_count) -> np.ndarray:
    """w = sin(m pi x/a) sin(n pi y/b) at ``points`` (N, 2)."""
    refuse_text(points=points, half_wave_count=half_wave_count)
    a, b = _plate_geometry(length)
    m, n = pair(half_wave_count, "half_wave_count")
    for v in (m, n):
        if isinstance(v, (bool, np.bool_)) or not float(v).is_integer() or v < 1:
            raise ValueError("half_wave_count must be two integers >= 1")
    xy = np.asarray(points)
    if xy.ndim != 2 or xy.shape[1] != 2 or xy.dtype.kind not in "iuf" or not np.all(np.isfinite(xy)):
        raise ValueError("points must be an (N, 2) array of finite positions")
    return np.sin(int(m) * math.pi * xy[:, 0] / a) * np.sin(int(n) * math.pi * xy[:, 1] / b)
