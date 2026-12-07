# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form time-harmonic linear acoustics: rigid-box modes, a tube with an impedance end, a pulsating
sphere in free space and inside a truncated spherical shell, and the dispersion of P1 and P2 elements on a
uniform 1D mesh.

Convention: time factor exp(-i omega t), so that the linearised momentum balance reads grad p = i omega rho v
and, on a boundary, dp/dn = i omega rho v_n. k = omega/c, omega = 2 pi ``frequency``. Lossless fluid:
``speed_of_sound`` c and ``mass_density`` rho real and positive. ``acoustic_pressure`` and ``particle_velocity``
are complex amplitudes.

Sources. ``outward_normal_velocity`` is the normal velocity of the vibrating boundary, positive along the outward
normal of the fluid domain (the registry's sign: positive leaves the fluid). The formulas below use
v0 = -outward_normal_velocity, the velocity into the fluid: +x at the driven end x = 0 of the tube, +r on the
sphere r = a.

Impedance. ``specific_acoustic_impedance`` Z = p/v_n on the far boundary (n out of the fluid: +x at x = L, +r
at r = b), complex, Re Z >= 0 (passive). The returned ``specific_acoustic_impedance`` at the source follows the same
registry form, p/outward_normal_velocity = -p/v0; the usual input impedance of the tube and radiation impedance of
the sphere, p/v0 with real part >= 0, are its negative.

rigid_box_modes     box [0, Lx] x [0, Ly] x [0, Lz] (``length``) with rigid walls dp/dn = 0: every mode
                    p = cos(l pi x/Lx) cos(m pi y/Ly) cos(n pi z/Lz) with f = (c/2) sqrt((l/Lx)^2 + (m/Ly)^2 +
                    (n/Lz)^2) <= ``frequency_limit``, the constant mode (0, 0, 0) included, sorted by frequency
                    then by (l, m, n). Degenerate modes appear once per index triple. More than 100000 modes are
                    refused.
tube                0 <= x <= L (``length``): p = A e^{ikx} + B e^{-ikx}, v_x = (A e^{ikx} - B e^{-ikx})/(rho c).
                    Reflection coefficient R = B e^{-ikL}/(A e^{ikL}) = (Z - rho c)/(Z + rho c); A = rho c v0/(1 -
                    R e^{2ikL}). Input impedance p/v_x at x = 0: rho c (Z - i rho c tan kL)/(rho c - i Z tan kL).
                    A tube driven at one of its own resonances (|1 - R e^{2ikL}| < 1e-12) is refused.
pulsating_sphere    radius a in free space: p = A e^{ikr}/r, A = i omega rho a^2 v0 e^{-ika}/(ika - 1); radiation
                    impedance p/v_r at r = a: rho c ika/(ika - 1).
spherical_shell     a <= r <= b (``radius = (a, b)``), v0 on r = a and p/v_r = Z on r = b:
                    p = (A e^{ikr} + B e^{-ikr})/r with A, B from the 2 x 2 system of the two boundary conditions.
                    Z = rho c is the plane-wave truncation; it differs from the free field, and the difference from
                    ``pulsating_sphere`` is the truncation error. With Z the free-field impedance at r = b,
                    rho c ikb/(ikb - 1), B = 0 and the free field is recovered.
discrete_dispersion uniform 1D mesh of ``element_size`` h, consistent mass, Lagrange elements of
                    ``element_order`` p = 1 or 2 (exact polynomial integration). Bloch analysis of D = K - k^2 M
                    (the interior node of P2 condensed), x = kh:
                    P1  cos(k_h h) = (1 - x^2/3)/(1 + x^2/6);
                    P2  cos(k_h h) = (1200 - 520 x^2 + 15 x^4)/(1200 + 80 x^2 + 5 x^4).
                    First Bloch band only (x < 2 sqrt(3) for P1, x < sqrt(10) for P2); beyond it refused. The phase
                    error is evaluated without cancellation (an exact series of the defect for x < 1.5). Returns k, k_h, the relative
                    phase error (k_h - k)/k and the phase drift |k_h - k| L accumulated over ``length``.
leading_phase_error the leading term of the same: (k_h - k)/k = -C_p (kh)^{2p}, C_p = (1/2) [p!/(2p)!]^2/(2p + 1)
                    (C_1 = 1/24, C_2 = 1/1440; Ainsworth 2004), and the drift C_p kL (kh)^{2p}. The drift has the
                    form of the Ihlenburg-Babuska pollution term; it is an estimate, not a bound with constants.

Out of scope: viscous and thermal losses, mean flow, nonlinearity, PML, the direction dependence of the
dispersion on 3D tetrahedral meshes.

All quantities SI, keyword-only registry names; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["RigidBoxModes", "TubeFields", "SphereFields", "DiscreteDispersion", "rigid_box_modes", "tube",
           "pulsating_sphere", "spherical_shell", "discrete_dispersion", "leading_phase_error"]

MODE_LIMIT = 100000


@dataclass
class RigidBoxModes:
    resonant_frequency: np.ndarray                # (M,) Hz, ascending
    mode_index: np.ndarray                        # (M, 3) int (l, m, n)


@dataclass
class TubeFields:
    acoustic_pressure: np.ndarray                 # (N,) complex Pa
    particle_velocity: np.ndarray                 # (N,) complex m/s along +x
    reflection_coefficient: complex               # at x = L
    specific_acoustic_impedance: complex          # p/outward_normal_velocity at x = 0 (= -p/v_x), Pa s/m


@dataclass
class SphereFields:
    acoustic_pressure: np.ndarray                 # (N,) complex Pa
    particle_velocity: np.ndarray                 # (N, 3) complex m/s
    specific_acoustic_impedance: complex          # p/outward_normal_velocity at r = a (= -p/v_r), Pa s/m


@dataclass
class DiscreteDispersion:
    acoustic_wavenumber: float                    # k, rad/m
    discrete_wavenumber: float                    # k_h, rad/m (nan from leading_phase_error)
    relative_phase_error: float                   # (k_h - k)/k
    accumulated_phase_error: float                # |k_h - k| L, rad


# ---- checks -----------------------------------------------------------------------------------------------------

def _positive(value, name):
    a = np.asarray(value)
    if a.ndim != 0 or a.dtype.kind not in "fiu" or a.dtype == bool or isinstance(value, bool) \
            or not math.isfinite(float(a)):
        raise ValueError(f"{name} must be a finite real scalar")
    if float(a) <= 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _complex(value, name):
    a = np.asarray(value)
    if a.ndim != 0 or a.dtype.kind not in "fiuc" or a.dtype == bool or isinstance(value, bool) \
            or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real or complex scalar")
    return complex(a)


def _impedance(value):
    z = _complex(value, "specific_acoustic_impedance")
    if z.real < 0:
        raise ValueError("specific_acoustic_impedance must be passive (Re Z >= 0)")
    return z


def _fluid(speed_of_sound, mass_density, frequency):
    c = _positive(speed_of_sound, "speed_of_sound")
    rho = _positive(mass_density, "mass_density")
    f = _positive(frequency, "frequency")
    omega = 2 * math.pi * f
    return c, rho, omega, omega / c


def _points(points, dim):
    p = np.asarray(points)
    if p.dtype.kind not in "fiu" or p.dtype == bool:
        raise ValueError(f"points must be an (N, {dim}) array of finite coordinates" if dim > 1
                         else "points must be a 1D array of finite coordinates")
    p = p.astype(float)
    if dim == 1:
        p = np.atleast_1d(p)
        ok = p.ndim == 1
    else:
        p = np.atleast_2d(p)
        ok = p.ndim == 2 and p.shape[1] == dim
    if not ok or not np.all(np.isfinite(p)):
        raise ValueError(f"points must be an (N, {dim}) array of finite coordinates" if dim > 1
                         else "points must be a 1D array of finite coordinates")
    return p


# ---- rigid box --------------------------------------------------------------------------------------------------

def rigid_box_modes(*, length, speed_of_sound, frequency_limit) -> RigidBoxModes:
    refuse_text(length=length, speed_of_sound=speed_of_sound, frequency_limit=frequency_limit)
    if isinstance(length, (str, bytes)) or np.ndim(length) != 1 or len(length) != 3:
        raise ValueError("length must be three values (Lx, Ly, Lz)")
    L = [_positive(v, "length") for v in length]
    c = _positive(speed_of_sound, "speed_of_sound")
    fmax = _positive(frequency_limit, "frequency_limit")
    nmax = [int(math.floor(2 * fmax * Li / c)) for Li in L]
    if (nmax[0] + 1) * (nmax[1] + 1) * (nmax[2] + 1) > 50 * MODE_LIMIT:
        raise ValueError(f"more than {MODE_LIMIT} modes below frequency_limit")
    i, j, k = np.meshgrid(*(np.arange(n + 1) for n in nmax), indexing="ij")
    idx = np.column_stack([i.ravel(), j.ravel(), k.ravel()])
    f = 0.5 * c * np.sqrt(np.sum((idx / np.array(L)) ** 2, axis=1))
    keep = f <= fmax
    idx, f = idx[keep], f[keep]
    if len(f) > MODE_LIMIT:
        raise ValueError(f"more than {MODE_LIMIT} modes below frequency_limit")
    order = np.lexsort((idx[:, 2], idx[:, 1], idx[:, 0], f))
    return RigidBoxModes(f[order], idx[order])


# ---- tube -------------------------------------------------------------------------------------------------------

def tube(points, *, length, speed_of_sound, mass_density, frequency, outward_normal_velocity,
         specific_acoustic_impedance) -> TubeFields:
    refuse_text(points=points, length=length, speed_of_sound=speed_of_sound, mass_density=mass_density,
                frequency=frequency, outward_normal_velocity=outward_normal_velocity,
                specific_acoustic_impedance=specific_acoustic_impedance)
    L = _positive(length, "length")
    c, rho, omega, k = _fluid(speed_of_sound, mass_density, frequency)
    v0 = -_complex(outward_normal_velocity, "outward_normal_velocity")   # velocity into the fluid
    z = _impedance(specific_acoustic_impedance)
    x = _points(points, 1)
    if np.any(x < 0) or np.any(x > L):
        raise ValueError("points must lie in [0, length]")
    z0 = rho * c
    r = (z - z0) / (z + z0)
    e2 = np.exp(2j * k * L)
    den = 1 - r * e2
    if abs(den) < 1e-12:
        raise ValueError("the tube is driven at one of its resonances")
    a = z0 * v0 / den
    b = r * a * e2
    ep, em = np.exp(1j * k * x), np.exp(-1j * k * x)
    p = a * ep + b * em
    v = (a * ep - b * em) / z0
    z_in = z0 * (1 + r * e2) / den
    return TubeFields(p, v, complex(r), complex(-z_in))


# ---- spheres ----------------------------------------------------------------------------------------------------

def _radial(p3):
    r = np.sqrt(np.sum(p3 ** 2, axis=1))
    return r


def _sphere_fields(p3, r, a_coef, b_coef, k, omega, rho):
    ep, em = np.exp(1j * k * r), np.exp(-1j * k * r)
    p = (a_coef * ep + b_coef * em) / r
    dpdr = (a_coef * ep * (1j * k * r - 1) + b_coef * em * (-1j * k * r - 1)) / r ** 2
    v = (dpdr / (1j * omega * rho))[:, None] * (p3 / r[:, None])
    return p, v


def pulsating_sphere(points, *, radius, speed_of_sound, mass_density, frequency,
                     outward_normal_velocity) -> SphereFields:
    refuse_text(points=points, radius=radius, speed_of_sound=speed_of_sound, mass_density=mass_density,
                frequency=frequency, outward_normal_velocity=outward_normal_velocity)
    a = _positive(radius, "radius")
    c, rho, omega, k = _fluid(speed_of_sound, mass_density, frequency)
    v0 = -_complex(outward_normal_velocity, "outward_normal_velocity")   # velocity into the fluid
    p3 = _points(points, 3)
    r = _radial(p3)
    if np.any(r < a):
        raise ValueError("points must lie outside the sphere (r >= radius)")
    coef = 1j * omega * rho * a ** 2 * v0 * np.exp(-1j * k * a) / (1j * k * a - 1)
    p, v = _sphere_fields(p3, r, coef, 0.0, k, omega, rho)
    z_rad = rho * c * 1j * k * a / (1j * k * a - 1)
    return SphereFields(p, v, complex(-z_rad))


def spherical_shell(points, *, radius, speed_of_sound, mass_density, frequency, outward_normal_velocity,
                    specific_acoustic_impedance) -> SphereFields:
    refuse_text(points=points, radius=radius, speed_of_sound=speed_of_sound, mass_density=mass_density,
                frequency=frequency, outward_normal_velocity=outward_normal_velocity,
                specific_acoustic_impedance=specific_acoustic_impedance)
    a, b = (_positive(v, "radius") for v in pair(radius, "radius"))
    if a >= b:
        raise ValueError("radius must be (inner, outer) with inner < outer")
    c, rho, omega, k = _fluid(speed_of_sound, mass_density, frequency)
    v0 = -_complex(outward_normal_velocity, "outward_normal_velocity")   # velocity into the fluid
    z = _impedance(specific_acoustic_impedance)
    p3 = _points(points, 3)
    r = _radial(p3)
    if np.any(r < a) or np.any(r > b):
        raise ValueError("points must lie in the shell radius[0] <= r <= radius[1]")
    iwr = 1j * omega * rho

    def vel(rr):   # v_r per unit A and per unit B
        return (np.exp(1j * k * rr) * (1j * k * rr - 1) / (iwr * rr ** 2),
                np.exp(-1j * k * rr) * (-1j * k * rr - 1) / (iwr * rr ** 2))

    va, vb = vel(a)
    wa, wb = vel(b)
    pa, pb = np.exp(1j * k * b) / b, np.exp(-1j * k * b) / b
    m = np.array([[va, vb], [pa - z * wa, pb - z * wb]], complex)
    if abs(np.linalg.det(m)) <= 1e-12 * np.max(np.abs(m)) ** 2:
        raise ValueError("the shell is driven at one of its resonances")
    a_coef, b_coef = np.linalg.solve(m, np.array([v0, 0.0], complex))
    p, v = _sphere_fields(p3, r, a_coef, b_coef, k, omega, rho)
    p_a = (a_coef * np.exp(1j * k * a) + b_coef * np.exp(-1j * k * a)) / a
    return SphereFields(p, v, complex(-p_a / v0) if v0 != 0 else complex("nan"))


# ---- dispersion -------------------------------------------------------------------------------------------------

# 1 - cos(k_h h) = G(x) = num(x^2)/den(x^2), x = kh, from the Bloch analysis of the element matrices (the interior
# node of P2 condensed). Coefficients in powers of x^2, lowest first.
_G = {1: ((0, 3), (6, 1)),                       # 3 x^2/(6 + x^2)
      2: ((0, 600, -10), (1200, 80, 5))}         # 10 x^2 (60 - x^2)/(1200 + 80 x^2 + 5 x^4)
_BAND = {1: 2 * math.sqrt(3), 2: math.sqrt(10)}


def _poly(coefs, y):
    return sum(c * y ** n for n, c in enumerate(coefs))


def _g(p, x):
    num, den = _G[p]
    d = _poly(den, x * x)
    return _poly(num, x * x) / d, d


def _defect_series(p, terms=40):
    """Exact series coefficients (in x^2) of num(x^2) - (1 - cos x) den(x^2), the defect of G against 1 - cos x."""
    num, den = _G[p]
    one_minus_cos = [Fraction(0)] + [Fraction((-1) ** (n + 1), math.factorial(2 * n)) for n in range(1, terms)]
    out = [Fraction(0)] * terms
    for n, c in enumerate(num):
        out[n] += c
    for i, a in enumerate(one_minus_cos):
        for j, b in enumerate(den):
            if i + j < terms:
                out[i + j] -= a * b
    return [float(c) for c in out]


_DEFECT = {1: _defect_series(1), 2: _defect_series(2)}


def _relative_phase_error(p, x):
    """(theta - x)/x with cos theta = 1 - G(x), without cancellation: theta - x = 2 (asin s - asin s0),
    s^2 = G/2, s0 = sin(x/2), and s^2 - s0^2 = defect/(2 den) summed from its exact series for x < 1.5."""
    g, den = _g(p, x)
    if x >= 1.5:   # no cancellation to avoid; near the band edge use pi - theta = 2 asin(sqrt((2 - G)/2))
        if g <= 1:
            theta = 2 * math.asin(math.sqrt(g / 2))
        else:
            y = x * x
            two_minus_g = (12 - y) / (6 + y) if p == 1 else 20 * (10 - y) * (12 - y) / den
            theta = math.pi - 2 * math.asin(math.sqrt(two_minus_g / 2))
        return (theta - x) / x
    defect = _poly(_DEFECT[p], x * x) / den
    s, s0 = math.sqrt(g / 2), math.sin(x / 2)
    diff = (defect / 2) / (s * math.sqrt(1 - s0 * s0) + s0 * math.sqrt(1 - s * s))
    return 2 * math.asin(diff) / x


def _order(element_order):
    if isinstance(element_order, bool) or element_order not in (1, 2):
        raise ValueError("element_order must be 1 or 2")
    return int(element_order)


def _dispersion_inputs(element_order, element_size, frequency, speed_of_sound, length):
    refuse_text(element_order=element_order, element_size=element_size, frequency=frequency,
                speed_of_sound=speed_of_sound, length=length)
    p = _order(element_order)
    h = _positive(element_size, "element_size")
    c = _positive(speed_of_sound, "speed_of_sound")
    f = _positive(frequency, "frequency")
    L = _positive(length, "length")
    return p, h, 2 * math.pi * f / c, L


def discrete_dispersion(*, element_order, element_size, frequency, speed_of_sound, length) -> DiscreteDispersion:
    p, h, k, L = _dispersion_inputs(element_order, element_size, frequency, speed_of_sound, length)
    x = k * h
    if x >= _BAND[p]:
        raise ValueError(f"kh beyond the first Bloch band of P{p} (kh < {'2 sqrt(3)' if p == 1 else 'sqrt(10)'})")
    rel = _relative_phase_error(p, x)
    return DiscreteDispersion(k, k * (1 + rel), rel, abs(rel) * k * L)


def leading_phase_error(*, element_order, element_size, frequency, speed_of_sound, length) -> DiscreteDispersion:
    p, h, k, L = _dispersion_inputs(element_order, element_size, frequency, speed_of_sound, length)
    cp = 0.5 * (math.factorial(p) / math.factorial(2 * p)) ** 2 / (2 * p + 1)
    rel = -cp * (k * h) ** (2 * p)
    return DiscreteDispersion(k, float("nan"), rel, cp * k * L * (k * h) ** (2 * p))
