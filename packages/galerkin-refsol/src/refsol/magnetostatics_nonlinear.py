# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 2D magnetostatics with a nonlinear Froehlich B-H curve where Ampere fixes H.

Froehlich (isotropic, single-valued, odd):

    B = mu0 H + H / (alpha + beta |H|),   alpha = 1 / (mu0 (mu_i - 1)),   beta = 1 / B_s

so dB/dH = mu0 mu_i at H = 0 and -> mu0 as |H| -> infinity, and B - mu0 H -> B_s. With x = beta |H| / alpha:

    H(B):  mu0 beta H^2 + (mu0 alpha + 1 - beta B) H - alpha B = 0, H >= 0 for B >= 0 (stable root)
    coenergy density  w'(H) = int_0^H B dH = mu0 H^2/2 + (alpha/beta^2) (x - ln(1 + x))
    energy density    w(B)  = int_0^B H dB = B H - w'(H)
    int_0^H w' dH = mu0 H^3/6 + (alpha^2/beta^3) (x^2/2 - (1+x) ln(1+x) + x)
    int_0^H H B dH = mu0 H^3/3 + (alpha^2/beta^3) (x^2/2 - x + ln(1+x))

Small x uses the series of these brackets, so the linear limits (mu_i -> 1, B_s -> infinity) are exact.

Cases (``initial_relative_permeability`` mu_i > 1 and ``saturation_flux_density`` B_s > 0 for the
nonlinear region; linear regions take ``relative_permeability``):

slab       planar, layers p0 < p1 < p2 along x: linear p0..p1, Froehlich p1..p2, uniform J_z in both,
           A = 0 at p0, natural elsewhere; H_y = -J (p2 - x), B_y = -F(J (p2 - x)) (N1)
coax       planar, inner conductor r < a (linear) with uniform J, Froehlich ring a < r < b, A = 0 at r = b;
           H_phi = I/(2 pi r) in the ring (N2)
solenoid   axisymmetric long thick-wound solenoid (X2 geometry) with a Froehlich core: H_core = J (b - a) (N3)

The ``*_integrals`` functions return the energy W, coenergy W' (W + W' = integral B.H) and the flux
linkage Lambda = (1/I) integral J A (planar: per metre of depth, Lambda = the conductor-average A_z;
axisymmetric: one turn, I = J (b - a) height). dW'/dI = Lambda. All quantities SI, keyword-only
registry names after ``points``; a str for a quantity raises TypeError.
Derivations: docs/packages/galerkin-refsol/magnetostatics_nonlinear.md.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0

from ._checks import pair, refuse_text
from .magnetostatics import MagnetostaticFields

__all__ = ["FroehlichPoint", "PlanarIntegrals", "AxisymmetricIntegrals",
           "froehlich_curve", "slab_fields", "slab_integrals", "coax_fields", "coax_integrals",
           "solenoid_fields", "solenoid_integrals"]


@dataclass
class FroehlichPoint:
    magnetic_field: np.ndarray                  # H (A/m), same sign as B
    energy_density: np.ndarray                  # w(B) J/m^3
    coenergy_density: np.ndarray                # w'(H) J/m^3
    relative_permeability: np.ndarray           # secant B / (mu0 H)
    differential_relative_permeability: np.ndarray   # dB/dH / mu0


@dataclass
class PlanarIntegrals:
    magnetic_energy_per_depth: float            # J/m
    magnetic_coenergy_per_depth: float          # J/m
    flux_linkage_per_depth: float               # Wb/m
    current: float                              # A (per metre of depth: the conductor's current)


@dataclass
class AxisymmetricIntegrals:
    magnetic_energy: float                      # J
    magnetic_coenergy: float                    # J
    flux_linkage: float                         # Wb, one turn
    current: float                              # A


# ---- the Froehlich curve ----------------------------------------------------------------------------------------

_SMALL = 0.1
_N = np.arange(2, 40)


def _series(x, coef, power):
    x = np.asarray(x, float)
    flat = x.reshape(-1)
    return np.sum(coef[:, None] * flat[None, :] ** power[:, None], axis=0).reshape(x.shape)


def _r2(x):
    """x - ln(1 + x)."""
    x = np.asarray(x, float)
    small = x < _SMALL
    out = np.where(small, 0.0, x - np.log1p(np.where(small, 0.0, x)))
    s = _series(np.where(small, x, 0.0), (-1.0) ** _N / _N, _N)
    return np.where(small, s, out)


def _r2_over_x2(x):
    """(x - ln(1 + x)) / x^2, finite at 0 (1/2)."""
    x = np.asarray(x, float)
    small = x < _SMALL
    safe = np.where(small, 1.0, x)
    s = _series(np.where(small, x, 0.0), (-1.0) ** _N / _N, _N - 2)
    return np.where(small, s, (safe - np.log1p(safe)) / safe ** 2)


def _r3(x):
    """x^2/2 - (1 + x) ln(1 + x) + x  (= integral_0^x (s - ln(1 + s)) ds)."""
    x = np.asarray(x, float)
    small = x < _SMALL
    safe = np.where(small, 1.0, x)
    s = _series(np.where(small, x, 0.0), (-1.0) ** _N / (_N * (_N + 1)), _N + 1)
    return np.where(small, s, safe ** 2 / 2 - (1 + safe) * np.log1p(safe) + safe)


def _q(x):
    """x^2/2 - x + ln(1 + x)  (= integral_0^x s^2/(1 + s) ds)."""
    x = np.asarray(x, float)
    small = x < _SMALL
    safe = np.where(small, 1.0, x)
    n = _N + 1
    s = _series(np.where(small, x, 0.0), (-1.0) ** (n + 1) / n, n)
    return np.where(small, s, safe ** 2 / 2 - safe + np.log1p(safe))


class _Froehlich:
    def __init__(self, mu_i, b_s):
        self.alpha = 1 / (mu_0 * (mu_i - 1))
        self.beta = 1 / b_s

    def x(self, h):
        return self.beta * h / self.alpha

    def b(self, h):                       # h >= 0
        return mu_0 * h + h / (self.alpha + self.beta * h)

    def h(self, b):                       # b >= 0, stable root
        al, be = self.alpha, self.beta
        p = mu_0 * al + 1 - be * b
        disc = np.sqrt(p * p + 4 * mu_0 * be * al * b)
        return np.where(p >= 0, 2 * al * b / (p + disc), (disc - p) / (2 * mu_0 * be))

    def coenergy(self, h):
        return mu_0 * h ** 2 / 2 + self.alpha / self.beta ** 2 * _r2(self.x(h))

    def coenergy_integral(self, h):       # int_0^h w'
        return mu_0 * h ** 3 / 6 + self.alpha ** 2 / self.beta ** 3 * _r3(self.x(h))

    def bh_integral(self, h):             # int_0^h t B(t) dt
        return mu_0 * h ** 3 / 3 + self.alpha ** 2 / self.beta ** 3 * _q(self.x(h))


def _model(initial_relative_permeability, saturation_flux_density):
    for name, value in (("initial_relative_permeability", initial_relative_permeability),
                        ("saturation_flux_density", saturation_flux_density)):
        a = np.asarray(value)
        if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
            raise ValueError(f"{name} must be a finite real scalar")
    if not initial_relative_permeability > 1:
        raise ValueError("initial_relative_permeability must be > 1 (use a linear region for mu_i = 1)")
    if not saturation_flux_density > 0:
        raise ValueError("saturation_flux_density must be > 0")
    return _Froehlich(float(initial_relative_permeability), float(saturation_flux_density))


def _real(value, name, positive=False):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _mu_r(value):
    if np.asarray(value).dtype.kind == "c":
        raise ValueError("relative_permeability must be real")
    return _real(value, "relative_permeability", positive=True)


def froehlich_curve(*, magnetic_flux_density, initial_relative_permeability, saturation_flux_density):
    """H, w(B), w'(H) and the secant and differential relative permeabilities at B (T, any shape, any sign)."""
    refuse_text(magnetic_flux_density=magnetic_flux_density,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    m = _model(initial_relative_permeability, saturation_flux_density)
    b = np.asarray(magnetic_flux_density)
    if b.dtype.kind not in "iuf" or not np.all(np.isfinite(b)):
        raise ValueError("magnetic_flux_density must be finite real values")
    b = b.astype(float)
    mag = np.abs(b)
    h = m.h(mag)
    wp = m.coenergy(h)
    with np.errstate(invalid="ignore", divide="ignore"):
        secant = np.where(h > 0, mag / (mu_0 * np.where(h > 0, h, 1.0)), 1 + 1 / (mu_0 * m.alpha))
    diff = 1 + m.alpha / (mu_0 * (m.alpha + m.beta * h) ** 2)
    return FroehlichPoint(np.sign(b) * h, mag * h - wp, wp, secant, diff)


# ---- N1: layered slab -----------------------------------------------------------------------------------------------

def _slab(position, current_density, relative_permeability, initial_relative_permeability, saturation_flux_density):
    p = np.asarray(position)
    if p.shape != (3,) or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)) or not np.all(np.diff(p) > 0):
        raise ValueError("position must be (p0, p1, p2), increasing: linear layer p0..p1, nonlinear p1..p2")
    j = _real(current_density, "current_density")
    if j == 0:
        raise ValueError("current_density must be nonzero")
    return (tuple(p.astype(float)), j, mu_0 * _mu_r(relative_permeability),
            _model(initial_relative_permeability, saturation_flux_density))


def slab_fields(points, *, position, current_density, initial_relative_permeability, saturation_flux_density,
                relative_permeability=1.0):
    """N1 fields at (x, y): H_y = -J (p2 - x), B_y = -sign(J) F(|J| (p2 - x)), A from A(p0) = 0.

    A(x) = sign(J) [w'(U) - w'(u(x))] / |J| layer by layer (u = |J| (p2 - x), U the layer's value at its
    left face), since A' = -B_y = sign(J) F(u) and du = -|J| dx.
    """
    refuse_text(position=position, current_density=current_density, relative_permeability=relative_permeability,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    (p0, p1, p2), j, mu, m = _slab(position, current_density, relative_permeability, initial_relative_permeability,
                                   saturation_flux_density)
    q = np.asarray(points)
    if q.ndim != 2 or q.shape[1] != 2 or q.dtype.kind not in "iuf" or not np.all(np.isfinite(q)):
        raise ValueError("points must be finite real (Q,2) metre coordinates")
    x = q[:, 0].astype(float)
    span = p2 - p0
    if np.any(x < p0 - 1e-12 * span) or np.any(x > p2 + 1e-12 * span):
        raise ValueError("points lie outside the slab")
    x = np.clip(x, p0, p2)
    s, aj = np.sign(j), abs(j)
    u = aj * (p2 - x)
    u0, u1 = aj * (p2 - p0), aj * (p2 - p1)
    lin = x < p1
    a_p1 = mu * (u0 ** 2 - u1 ** 2) / 2 / aj
    pot = np.where(lin, mu * (u0 ** 2 - u ** 2) / 2 / aj, a_p1 + (m.coenergy(u1) - m.coenergy(u)) / aj)
    bmag = np.where(lin, mu * u, m.b(u))
    with np.errstate(invalid="ignore", divide="ignore"):
        mur = np.where(lin, mu / mu_0, np.where(u > 0, bmag / (mu_0 * np.where(u > 0, u, 1.0)), 1 + 1 / (mu_0 * m.alpha)))
    zero = np.zeros(len(x))
    return MagnetostaticFields(s * pot, np.column_stack([zero, -s * bmag]), np.column_stack([zero, -s * u]),
                               np.full(len(x), j), mur)


def slab_integrals(*, position, current_density, length, initial_relative_permeability, saturation_flux_density,
                   relative_permeability=1.0):
    """N1 W, W' (J/m) and Lambda (Wb/m) of the slab of height ``length`` (m) along y; I = J (p2 - p0) length."""
    refuse_text(position=position, current_density=current_density, length=length,
                relative_permeability=relative_permeability,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    (p0, p1, p2), j, mu, m = _slab(position, current_density, relative_permeability, initial_relative_permeability,
                                   saturation_flux_density)
    height = _real(length, "length", positive=True)
    aj = abs(j)
    u0, u1 = aj * (p2 - p0), aj * (p2 - p1)
    g_lin = lambda u: mu * u ** 3 / 6
    k_lin = lambda u: mu * u ** 3 / 3
    coenergy = height / aj * (g_lin(u0) - g_lin(u1) + m.coenergy_integral(u1))
    bh = height / aj * (k_lin(u0) - k_lin(u1) + m.bh_integral(u1))
    a_p1 = mu * (u0 ** 2 - u1 ** 2) / 2 / aj
    int_lin = (p1 - p0) * mu * u0 ** 2 / 2 / aj - (g_lin(u0) - g_lin(u1)) / aj ** 2
    int_non = (p2 - p1) * (a_p1 + m.coenergy(u1) / aj) - m.coenergy_integral(u1) / aj ** 2
    lam = np.sign(j) * (int_lin + int_non) / (p2 - p0)
    return PlanarIntegrals(float(bh - coenergy), float(coenergy), float(lam), j * (p2 - p0) * height)


# ---- N2: coax with a nonlinear ring --------------------------------------------------------------------------------

def _coax(position, current, relative_permeability, initial_relative_permeability, saturation_flux_density):
    r = np.asarray(position)
    if r.shape != (2,) or r.dtype.kind not in "iuf" or not np.all(np.isfinite(r)) or not 0 < r[0] < r[1]:
        raise ValueError("position must be the radii (a, b) with 0 < a < b")
    i = _real(current, "current")
    if i == 0:
        raise ValueError("current must be nonzero")
    return (float(r[0]), float(r[1])), i, mu_0 * _mu_r(relative_permeability), \
        _model(initial_relative_permeability, saturation_flux_density)


def _ring_potential(r, a, b, ai, m):
    """|A|(r) on a <= r <= b: (I/2 pi) [(mu0 + 1/alpha) ln(b/r) - (1/alpha)(ln(1 + x_r) - ln(1 + x_b))]."""
    u = lambda s: ai / (2 * np.pi * s)
    return ai / (2 * np.pi) * ((mu_0 + 1 / m.alpha) * np.log(b / r)
                               - (np.log1p(m.x(u(r))) - np.log1p(m.x(u(b)))) / m.alpha)


def coax_fields(points, *, position, current, initial_relative_permeability, saturation_flux_density,
                relative_permeability=1.0):
    """N2 fields: core r < a linear (``relative_permeability``) with uniform J = I/(pi a^2); Froehlich ring.

    Ring: H_phi = I/(2 pi r), B_phi = sign(I) F(|I|/(2 pi r)), A from A(b) = 0 by integrating F(u)/u^2
    with u = |I|/(2 pi r). Core: A = A(a) + mu_c I/(4 pi) (1 - r^2/a^2).
    """
    refuse_text(position=position, current=current, relative_permeability=relative_permeability,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    (a, b), i, mu_c, m = _coax(position, current, relative_permeability, initial_relative_permeability,
                               saturation_flux_density)
    q = np.asarray(points)
    if q.ndim != 2 or q.shape[1] != 2 or q.dtype.kind not in "iuf" or not np.all(np.isfinite(q)):
        raise ValueError("points must be finite real (Q,2) metre coordinates")
    q = q.astype(float)
    r = np.hypot(q[:, 0], q[:, 1])
    if np.any(r > b * (1 + 1e-12)):
        raise ValueError("points lie outside the coax (r > b)")
    s, ai = np.sign(i), abs(i)
    core = r < a
    rr = np.clip(r, a, b)
    a_a = _ring_potential(np.array(a), a, b, ai, m)
    pot = np.where(core, a_a + mu_c * ai / (4 * np.pi) * (1 - r ** 2 / a ** 2), _ring_potential(rr, a, b, ai, m))
    h = np.where(core, ai * r / (2 * np.pi * a ** 2), ai / (2 * np.pi * rr))
    bm = np.where(core, mu_c * h, m.b(h))
    with np.errstate(invalid="ignore", divide="ignore"):
        ephi = np.where(r[:, None] > 0, np.column_stack([-q[:, 1], q[:, 0]]) / r[:, None], 0.0)
        mur = np.where(core, mu_c / mu_0, bm / (mu_0 * np.where(h > 0, h, 1.0)))
    return MagnetostaticFields(s * pot, (s * bm)[:, None] * ephi, (s * h)[:, None] * ephi,
                               np.where(core, i / (np.pi * a ** 2), 0.0), mur)


def coax_integrals(*, position, current, initial_relative_permeability, saturation_flux_density,
                   relative_permeability=1.0):
    """N2 W, W' (J/m) and Lambda = the core-average A (Wb/m).

    Ring, with u = |I|/(2 pi r) and x = beta u/alpha:
    integral B.H dS = (I^2/2 pi) integral F(u)/u^2 du = |I| A(a);
    W' = (I^2/2 pi) [((mu0 + 1/alpha)/2) ln(b/a) + (1/alpha)(g(x_b) - g(x_a) - (ln(1+x_a) - ln(1+x_b))/2)],
    g(x) = (x - ln(1+x))/(2 x^2). Core: W = W' = mu_c I^2/(16 pi). Lambda = A(a) + mu_c I/(8 pi).
    """
    refuse_text(position=position, current=current, relative_permeability=relative_permeability,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    (a, b), i, mu_c, m = _coax(position, current, relative_permeability, initial_relative_permeability,
                               saturation_flux_density)
    ai = abs(i)
    xa, xb = m.x(ai / (2 * np.pi * a)), m.x(ai / (2 * np.pi * b))
    a_a = float(_ring_potential(np.array(a), a, b, ai, m))
    ring_bh = ai * a_a
    g = lambda x: _r2_over_x2(x) / 2
    ring_co = ai ** 2 / (2 * np.pi) * ((mu_0 + 1 / m.alpha) / 2 * np.log(b / a)
                                       + (g(xb) - g(xa) - (np.log1p(xa) - np.log1p(xb)) / 2) / m.alpha)
    core = mu_c * ai ** 2 / (16 * np.pi)
    co = float(ring_co + core)
    return PlanarIntegrals(float(ring_bh + 2 * core - co), co,
                           float(np.sign(i) * (a_a + mu_c * ai / (8 * np.pi))), i)


# ---- N3: solenoid with a nonlinear core ---------------------------------------------------------------------------

def _solenoid(position, current_density, initial_relative_permeability, saturation_flux_density):
    r = np.asarray(position)
    if r.shape != (2,) or r.dtype.kind not in "iuf" or not np.all(np.isfinite(r)) or not 0 < r[0] < r[1]:
        raise ValueError("position must be the winding radii (a, b) with 0 < a < b")
    j = _real(current_density, "current_density")
    if j == 0:
        raise ValueError("current_density must be nonzero")
    m = _model(initial_relative_permeability, saturation_flux_density)
    a, b = float(r[0]), float(r[1])
    h = abs(j) * (b - a)
    return a, b, j, m, h, np.sign(j) * m.b(h)


def solenoid_fields(points, *, position, current_density, initial_relative_permeability, saturation_flux_density):
    """N3 fields at (r, z): core B_z = sign(J) F(|J| (b - a)), winding mu0 J (b - r), outside 0; A_phi = Phi(r)/(2 pi r)."""
    refuse_text(position=position, current_density=current_density,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    a, b, j, m, h_core, b_core = _solenoid(position, current_density, initial_relative_permeability,
                                           saturation_flux_density)
    q = np.asarray(points)
    if q.ndim != 2 or q.shape[1] != 2 or q.dtype.kind not in "iuf" or not np.all(np.isfinite(q)) or np.any(q[:, 0] < 0):
        raise ValueError("points must be finite real (Q,2) (r, z) coordinates with r >= 0")
    r = q[:, 0].astype(float)
    core, wind = r < a, (r >= a) & (r <= b)
    rw = np.clip(r, a, b)
    flux = b_core * a ** 2 / 2 + mu_0 * j * (b * (rw ** 2 - a ** 2) / 2 - (rw ** 3 - a ** 3) / 3)
    with np.errstate(invalid="ignore", divide="ignore"):
        pot = np.where(core, b_core * r / 2, flux / np.where(core, 1.0, r))
    bz = np.select([core, wind], [b_core, mu_0 * j * (b - rw)], 0.0)
    hz = np.select([core, wind], [np.sign(j) * h_core, j * (b - rw)], 0.0)
    mur = np.where(core, abs(b_core) / (mu_0 * h_core), 1.0)
    zero = np.zeros(len(r))
    return MagnetostaticFields(pot, np.column_stack([zero, bz]), np.column_stack([zero, hz]),
                               np.where(wind, j, 0.0), mur)


def solenoid_integrals(*, position, current_density, length, initial_relative_permeability, saturation_flux_density):
    """N3 W, W' (J) and one-turn Lambda (Wb) of a section of height ``length``; I = J (b - a) length.

    Core: W = pi a^2 h w(B_core), W' = pi a^2 h w'(H_core); winding (linear, mu0): pi mu0 J^2 (b d^3/3 - d^4/4) h
    for both. Lambda = (2 pi / d) integral_a^b r A dr = Phi_core + (2 pi mu0 J / d) M,
    M = b ((b^3 - a^3)/3 - a^2 d)/2 - ((b^4 - a^4)/4 - a^3 d)/3, d = b - a.
    """
    refuse_text(position=position, current_density=current_density, length=length,
                initial_relative_permeability=initial_relative_permeability,
                saturation_flux_density=saturation_flux_density)
    a, b, j, m, h_core, b_core = _solenoid(position, current_density, initial_relative_permeability,
                                           saturation_flux_density)
    height = _real(length, "length", positive=True)
    d = b - a
    co_core = m.coenergy(h_core)
    e_core = abs(b_core) * h_core - co_core
    wind = np.pi * mu_0 * j ** 2 * (b * d ** 3 / 3 - d ** 4 / 4)
    area = np.pi * a ** 2
    mm = b * ((b ** 3 - a ** 3) / 3 - a ** 2 * d) / 2 - ((b ** 4 - a ** 4) / 4 - a ** 3 * d) / 3
    lam = b_core * area + 2 * np.pi * mu_0 * j * mm / d
    return AxisymmetricIntegrals(float(height * (area * e_core + wind)), float(height * (area * co_core + wind)),
                                 float(lam), j * d * height)
