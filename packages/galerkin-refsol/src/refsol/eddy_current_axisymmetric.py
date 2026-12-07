# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric eddy-current coil impedances: a coil wound on a long conducting cylinder and a coil above a
layered plate (Dodd and Deeds).

Public complex values follow exp(-i omega t), written directly: an inductive impedance is -i omega L, so
Z = R - i omega L; ``resistance`` and ``inductance`` are also returned as real numbers. Quasi-static,
k^2 = i omega mu sigma in a conductor. Every impedance is for ONE turn (the coil's current I spread over
its cross-section); for N turns multiply Z, R and L by N^2.

coil_on_cylinder   a cylinder of radius a (sigma, mu_r) in a long solenoid: vacuum a..b, a winding of
                   uniform current between radii b and c carrying one turn per ``length`` h of height,
                   no field outside c. H_z = H0 = I/h for r < b (H0 J0(kr)/J0(ka) inside the cylinder),
                   H0 (c - r)/(c - b) in the winding. The flux inside radius r is
                   Phi(r) = Phi_cyl + pi mu0 H0 (r^2 - a^2) (+ the winding part), with
                   Phi_cyl = 2 pi a mu H0 J1(ka)/(k J0(ka)); the turn's flux linkage is the mean of Phi
                   across the winding and Z = -i omega Lambda / I.
                   Skin limit (derived before the results; J1(z)/J0(z) = i + 1/(2z) + O(z^-2) as Im z -> inf):
                   Z_cyl = (omega pi a mu delta/h)(1 - i)[1 - (1 + i) delta/(4a) + O((delta/a)^2)].
coil_above_plate   a coil of rectangular cross-section r1..r2, l1..l2 (l1 > 0 the lift-off) above a plate
                   whose top is z = 0, layers of ``thickness`` downward and a bottom half-space, each with
                   its sigma and mu_r. A source ring at (r', z') has A_phi = (mu0 I r'/2) int J1(a r) J1(a r')
                   e^{-a|z - z'|} da in vacuum; the plate reflects each a with Gamma(a), the image at -z'.
                   Integrating over both cross-sections (n = 1/((r2 - r1)(l2 - l1)) turns per area):
                   Delta Z = -i omega pi mu0 n^2 int P(a)^2/a^6 (e^{-a l1} - e^{-a l2})^2 Gamma(a) da,
                   L_air = 2 pi mu0 n^2 int P(a)^2/a^5 [(l2 - l1) + (e^{-a(l2 - l1)} - 1)/a] da,
                   P(a) = int_{a r1}^{a r2} x J1(x) dx (closed form in Struve functions).
                   Gamma from my own layer recursion: in each layer A ~ e^{+-a_j z}, a_j = sqrt(a^2 - i omega
                   mu_j sigma_j) (Re > 0); A and (1/mu) dA/dz are continuous, so the ratio
                   Y = (1/mu) A'/A at the top of a layer of thickness t over Y_below is
                   (a_j/mu_j)(y + tanh(a_j t))/(1 + y tanh(a_j t)), y = Y_below mu_j/a_j, starting from
                   a_N/mu_N in the bottom half-space; Gamma = (a/mu0 - Y_top)/(a/mu0 + Y_top).

Source of the Dodd-Deeds form: C. V. Dodd and W. E. Deeds, J. Appl. Phys. 39, 2829 (1968) / ORNL-TM-1987
(not read). Grade: SECONDARY TRANSCRIPTION, LLNL-TR-830542 (Lehman et al., 2021, OSTI 1838597), Eqs. (1),
(6) and (8), read 2026-12-07 at https://www.osti.gov/servlets/purl/1838597 (e^{j omega t}, one mu for all
layers). The tests implement that transcription separately and compare it with the recursion above.

All quantities SI, keyword-only registry names after ``points``; a str for a quantity raises TypeError.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0
from scipy.special import j0, j1, jve, struve

from ._checks import pair, refuse_text

__all__ = ["CoilImpedance", "PlateImpedance", "CoilFields",
           "coil_on_cylinder_impedance", "coil_on_cylinder_fields", "coil_above_plate_impedance"]


@dataclass
class CoilImpedance:
    impedance: complex            # Ohm, one turn, exp(-i omega t): R - i omega L
    resistance: float             # Ohm
    inductance: float             # H
    skin_depth: float             # m


@dataclass
class PlateImpedance:
    impedance_change: complex     # Ohm, one turn: Z(plate) - Z(air) = Delta R - i omega Delta L
    resistance: float             # Ohm, Delta R (the plate's loss)
    inductance_change: float      # H, Delta L
    air_inductance: float         # H, the coil alone


@dataclass
class CoilFields:
    """Complex phasors at Q (r, z) points: A_phi (Q,), B and H as (r, z) components, J_phi (Q,)."""

    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    magnetic_field: np.ndarray
    current_density: np.ndarray


def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _omega(frequency):
    return 2 * np.pi * _real(frequency, "frequency")


# ---- coil on a cylinder -------------------------------------------------------------------------------------------

def _cylinder(position, length, electrical_conductivity, frequency, relative_permeability):
    r = np.asarray(position)
    if r.shape != (3,) or r.dtype.kind not in "iuf" or not np.all(np.isfinite(r)) or not (0 < r[0] < r[1] < r[2]):
        raise ValueError("position must be the radii (a, b, c) with 0 < a < b < c")
    if np.asarray(relative_permeability).dtype.kind == "c":
        raise ValueError("relative_permeability must be real")
    a, b, c = (float(v) for v in r)
    h = _real(length, "length")
    sigma = _real(electrical_conductivity, "electrical_conductivity")
    omega = _omega(frequency)
    mu = mu_0 * _real(relative_permeability, "relative_permeability")
    k = np.sqrt(1j * omega * mu * sigma)
    return a, b, c, h, sigma, omega, mu, k, float(np.sqrt(2 / (omega * mu * sigma)))


def _winding_moment(b, c):
    """integral_b^c [c (r^2 - b^2)/2 - (r^3 - b^3)/3] dr."""
    return c * ((c ** 3 - b ** 3) / 3 - b ** 2 * (c - b)) / 2 - ((c ** 4 - b ** 4) / 4 - b ** 3 * (c - b)) / 3


def coil_on_cylinder_impedance(*, position, length, electrical_conductivity, frequency, relative_permeability=1.0):
    """One-turn impedance (Ohm) of the winding b..c around the cylinder a, height ``length`` h per turn.

    Lambda/I = [Phi_cyl/H0 + pi mu0 (b^2 - a^2) + 2 pi mu0 M/(c - b)^2] / h with
    Phi_cyl/H0 = 2 pi a mu J1(ka)/(k J0(ka)) and M = int_b^c [c (r^2 - b^2)/2 - (r^3 - b^3)/3] dr;
    Z = -i omega Lambda / I. DC: Phi_cyl/H0 -> pi a^2 mu.
    """
    refuse_text(position=position, length=length, electrical_conductivity=electrical_conductivity,
                frequency=frequency, relative_permeability=relative_permeability)
    a, b, c, h, sigma, omega, mu, k, delta = _cylinder(position, length, electrical_conductivity, frequency,
                                                       relative_permeability)
    ratio = jve(1, k * a) / jve(0, k * a)
    lam = (2 * np.pi * a * mu * ratio / k + np.pi * mu_0 * (b ** 2 - a ** 2)
           + 2 * np.pi * mu_0 * _winding_moment(b, c) / (c - b) ** 2) / h
    z = -1j * omega * lam
    return CoilImpedance(complex(z), float(z.real), float(lam.real), delta)            # L = Re(Lambda/I)


def coil_on_cylinder_fields(points, *, position, length, electrical_conductivity, frequency, current,
                            relative_permeability=1.0):
    """Fields at (r, z) points for the coil current ``current`` (A, public phasor): H_z, B_z, A_phi = Phi(r)/(2 pi r), J_phi."""
    refuse_text(position=position, length=length, electrical_conductivity=electrical_conductivity,
                frequency=frequency, current=current, relative_permeability=relative_permeability)
    a, b, c, h, sigma, omega, mu, k, delta = _cylinder(position, length, electrical_conductivity, frequency,
                                                       relative_permeability)
    cur = np.asarray(current)
    if cur.shape != () or cur.dtype.kind not in "iufc" or not np.isfinite(cur):
        raise ValueError("current must be a finite real or complex scalar")
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)) or np.any(p[:, 0] < 0):
        raise ValueError("points must be finite real (Q,2) (r, z) coordinates with r >= 0")
    r = p[:, 0].astype(float)
    h0 = complex(cur) / h
    inside = r <= a
    ri = np.minimum(r, a)
    damp = np.exp(np.abs((k * ri).imag) - np.abs((k * a).imag))
    j0r = jve(0, k * ri) * damp / jve(0, k * a)
    j1r = jve(1, k * ri) * damp / jve(0, k * a)
    phi_a = 2 * np.pi * a * mu * h0 * jve(1, k * a) / (k * jve(0, k * a))
    rw = np.clip(r, b, c)
    phi = np.select([inside, r <= b, r <= c],
                    [2 * np.pi * ri * mu * h0 * j1r / k,
                     phi_a + np.pi * mu_0 * h0 * (np.clip(r, a, b) ** 2 - a ** 2),
                     phi_a + np.pi * mu_0 * h0 * (b ** 2 - a ** 2)
                     + 2 * np.pi * mu_0 * h0 / (c - b) * (c * (rw ** 2 - b ** 2) / 2 - (rw ** 3 - b ** 3) / 3)],
                    phi_a + np.pi * mu_0 * h0 * (b ** 2 - a ** 2) + 2 * np.pi * mu_0 * h0 / (c - b)
                    * (c * (c ** 2 - b ** 2) / 2 - (c ** 3 - b ** 3) / 3))
    hz = np.select([inside, r <= b, r <= c], [h0 * j0r, h0 + 0 * r, h0 * (c - rw) / (c - b)], 0.0)
    bz = np.where(inside, mu * hz, mu_0 * hz)
    with np.errstate(invalid="ignore", divide="ignore"):
        pot = np.where(r > 0, phi / (2 * np.pi * np.where(r > 0, r, 1.0)), 0.0)
    jphi = np.where(inside, h0 * k * j1r, np.where((r > b) & (r <= c), h0 / (c - b), 0.0))
    zero = np.zeros(len(r), complex)
    return CoilFields(pot, np.column_stack([zero, bz]), np.column_stack([zero, hz]), jphi)


# ---- coil above a layered plate (Dodd-Deeds) ----------------------------------------------------------------------

def _layers(thickness, electrical_conductivity, relative_permeability):
    t = np.atleast_1d(np.asarray(thickness, dtype=float)) if np.size(thickness) else np.zeros(0)
    s = np.atleast_1d(np.asarray(electrical_conductivity))
    m = np.atleast_1d(np.asarray(relative_permeability))
    n = len(t) + 1
    if m.size == 1:
        m = np.full(n, float(m[0])) if m.dtype.kind in "iuf" else m
    if s.dtype.kind not in "iuf" or s.shape != (n,) or not np.all(np.isfinite(s)) or np.any(s < 0):
        raise ValueError("electrical_conductivity must give one value >= 0 per layer and one for the bottom half-space")
    if m.dtype.kind not in "iuf" or m.shape != (n,) or not np.all(np.isfinite(m)) or np.any(m <= 0):
        raise ValueError("relative_permeability must be one real value > 0, or one per layer and the half-space")
    if not np.all(np.isfinite(t)) or np.any(t <= 0):
        raise ValueError("thickness must give one value > 0 per layer (empty for a half-space)")
    return t, s.astype(float), m.astype(float)


def _gamma(alpha, omega, t, s, m):
    """Reflection Gamma(alpha) of the layered plate (public convention) by the admittance recursion."""
    alpha = np.asarray(alpha, float)
    aj = [np.sqrt(alpha ** 2 - 1j * omega * mu_0 * mj * sj + 0j) for sj, mj in zip(s, m)]
    y = aj[-1] / (mu_0 * m[-1])
    for j in range(len(t) - 1, -1, -1):
        g = aj[j] / (mu_0 * m[j])
        th = np.tanh(aj[j] * t[j])
        u = y / g
        y = g * (u + th) / (1 + u * th)
    a0 = alpha / mu_0
    return (a0 - y) / (a0 + y)


def _p(alpha, r1, r2):
    """P(alpha) = int_{alpha r1}^{alpha r2} x J1(x) dx = (pi x/2)(J1 H0 - J0 H1) between the limits."""
    def f(x):
        return np.pi * x / 2 * (j1(x) * struve(0, x) - j0(x) * struve(1, x))
    return f(alpha * r2) - f(alpha * r1)


def _panels(r2, upper, width, order):
    """Gauss-Legendre nodes and weights on [0, upper] in panels of ``width``."""
    g, w = np.polynomial.legendre.leggauss(order)
    edges = np.arange(0.0, upper + width, width)
    lo, hi = edges[:-1], edges[1:]
    x = ((hi - lo)[:, None] * (g[None, :] + 1) / 2 + lo[:, None]).ravel()
    wt = ((hi - lo)[:, None] * w[None, :] / 2).ravel()
    return x, wt


def _plate_integrals(r1, r2, l1, l2, omega, t, s, m, width_factor=1.0, order=32, upper_factor=5000.0, gamma=None):
    """Delta Z and L_air by Gauss-Legendre panels; ``gamma`` replaces the plate's Gamma(alpha) when given."""
    rbar = (r1 + r2) / 2
    width = width_factor * np.pi / r2
    upper_air = upper_factor / rbar
    x, w = _panels(r2, upper_air, width, order)
    p2 = _p(x, r1, r2) ** 2
    dl = l2 - l1
    n2 = 1 / ((r2 - r1) * dl) ** 2
    # air: expm1 keeps (e^{-a dl} - 1)/a + dl accurate at small a
    air = 2 * np.pi * mu_0 * n2 * np.sum(w * p2 / x ** 5 * (dl + np.expm1(-x * dl) / x))
    upper_ref = min(upper_air, 80.0 / l1)
    sel = x <= upper_ref
    xr, wr = x[sel], w[sel]
    geo = (np.exp(-xr * l1) - np.exp(-xr * l2)) ** 2
    refl = _gamma(xr, omega, t, s, m) if gamma is None else gamma(xr)
    dz = -1j * omega * np.pi * mu_0 * n2 * np.sum(wr * p2[sel] / xr ** 6 * geo * refl)
    return complex(dz), float(air)


def coil_above_plate_impedance(*, position, length, thickness, electrical_conductivity, frequency,
                               relative_permeability=1.0):
    """One-turn impedance change (Ohm) of a coil r1..r2 (``position``), z in l1..l2 (``length``) above a plate.

    thickness: the layers below z = 0, top first (empty for a half-space); electrical_conductivity and
    relative_permeability: one per layer plus one for the bottom half-space (sigma = 0 for air below a plate;
    relative_permeability may be one value for all).
    """
    refuse_text(position=position, length=length, thickness=thickness, electrical_conductivity=electrical_conductivity,
                frequency=frequency, relative_permeability=relative_permeability)
    r1, r2 = pair(position, "position")
    l1, l2 = pair(length, "length")
    r1, r2, l1, l2 = (_real(v, n) for v, n in ((r1, "position[0]"), (r2, "position[1]"), (l1, "length[0]"),
                                               (l2, "length[1]")))
    if not (r1 < r2 and l1 < l2):
        raise ValueError("position must be (r1, r2) with r1 < r2 and length (l1, l2) with 0 < l1 < l2")
    t, s, m = _layers(thickness, electrical_conductivity, relative_permeability)
    omega = _omega(frequency)
    dz, air = _plate_integrals(r1, r2, l1, l2, omega, t, s, m)
    return PlateImpedance(dz, float(dz.real), float((dz / (-1j * omega)).real), air)   # dZ = -i omega dL
