# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 3D quasi-static eddy currents: a conducting sphere and an infinite cylinder in a uniform
time-harmonic field, and the DC inductance of a circular loop.

Public complex values follow exp(-i omega t), written directly (nothing converted), as
``refsol.eddy_current``: E = -dA/dt = i omega A (Coulomb gauge, no scalar potential in these cases),
curl curl A = mu sigma E inside a conductor, so Laplacian A + k^2 A = 0 with k^2 = i omega mu sigma,
k = (1 + i)/delta, delta = sqrt(2 / (omega mu sigma)). Displacement current is neglected. The applied
field is the uniform ``magnetic_flux_density`` B0 = mu0 H0 along z (a real or complex public phasor).
A passive body absorbs P = (omega/2) Im(m . B0*) >= 0, m its induced magnetic dipole moment.

Sphere (radius a, sigma, mu_r, centred at the origin), A = A_phi(r, theta) e_phi:
    inside   A_phi = C j1(k r) sin(theta)
    outside  A_phi = (B0 r / 2 + mu0 m / (4 pi r^2)) sin(theta)     (uniform field + dipole m z)
B_r = (2 f / r) cos(theta), B_theta = -(1/r) d(r f)/dr sin(theta) for A_phi = f(r) sin(theta), and
d(x j1(x))/dx = x j0(x) - j1(x). Continuity of B_r (f) and H_theta ((1/mu) d(r f)/dr) at r = a gives,
with x = k a, g = mu_r j1(x) / (x j0(x) - j1(x)) and M = mu0 m / (4 pi a^3):
    M = B0 (2g - 1) / (2 (1 + g)),   m = 2 pi a^3 H0 (2g - 1)/(1 + g),   f(a) = a (B0/2 + M).
For mu_r = 1, (2g - 1)/(1 + g) = -[1 - 3/x^2 + (3/x) cot x]: Landau & Lifshitz, Electrodynamics of
Continuous Media, section 59, problem 1, which gives in Gaussian units m_G = V alpha H with
V = 4 pi a^3/3 and alpha = -(3/(8 pi)) [1 - 3/(a^2 k^2) + (3/(a k)) cot(a k)] (also exp(-i omega t),
k = (1 + i)/delta). The dimensionless ratio of the dipole field to the applied field is
m_G/(r^3 H) in Gaussian and m_SI/(4 pi r^3 H0) in SI units, so m_SI = 4 pi V alpha H0 =
-2 pi a^3 [1 - 3/x^2 + (3/x) cot x] H0. Low frequency: m -> 4 pi a^3 H0 (mu_r - 1)/(mu_r + 2);
high frequency: m -> -2 pi a^3 H0 (a perfect diamagnet).

Cylinder (radius a, axis z, axial applied field): H_z = H0 J0(k r)/J0(k a) inside, H0 outside;
E_phi = -H_z'/sigma = H0 k J1(k r)/(sigma J0(k a)) = i omega A_phi; absorbed power per metre
P' = -pi a |H0|^2 Re(k J1(ka) / (sigma J0(ka))); effective relative permeability
mu_r 2 J1(ka)/(ka J0(ka)) (mean B inside over mu0 H0).

Loop (DC): the mutual inductance of two coaxial circular filaments of radii r1, r2 at axial distance d,
M = mu0 sqrt(r1 r2) [(2/k - k) K(k^2) - (2/k) E(k^2)], k^2 = 4 r1 r2 / ((r1 + r2)^2 + d^2) (Maxwell;
Grover, Inductance Calculations, 1946), and the self-inductance of a loop of radius R made of round wire
of radius rho with uniform current, L = (1/S^2) integral_S integral_S M dS dS' over the wire cross-section,
by quadrature in polar coordinates around each point (the logarithmic singularity becomes s ln s).

All quantities SI, keyword-only registry names after the leading positional ``points`` ((Q, 3) Cartesian
metres); a str for a quantity raises TypeError. Bessel functions are evaluated in exponent-scaled forms,
so a/delta up to 1e4 and beyond stays finite.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0
from scipy.special import ellipe, ellipkm1, jve, spherical_jn

from ._checks import pair, refuse_text

__all__ = ["EddyFields3D", "SphereResponse", "CylinderResponse",
           "sphere_fields", "sphere_response", "cylinder_fields", "cylinder_response",
           "coaxial_loop_mutual_inductance", "loop_inductance"]


@dataclass
class EddyFields3D:
    """Complex phasors (exp(-i omega t)) at Q points, Cartesian (x, y, z) components."""

    magnetic_vector_potential: np.ndarray   # (Q, 3) Wb/m
    magnetic_flux_density: np.ndarray       # (Q, 3) T
    magnetic_field: np.ndarray              # (Q, 3) A/m
    electric_field: np.ndarray              # (Q, 3) V/m
    current_density: np.ndarray             # (Q, 3) A/m^2


@dataclass
class SphereResponse:
    magnetic_dipole_moment: complex         # A m^2, along z
    absorbed_power: float                   # W
    skin_depth: float                       # m


@dataclass
class CylinderResponse:
    absorbed_power_per_length: float        # W/m
    effective_relative_permeability: complex
    surface_impedance: complex              # Ohm: E_phi(a) / H_z(a)
    skin_depth: float                       # m


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _phasor(value):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iufc" or not np.isfinite(a):
        raise ValueError("magnetic_flux_density must be a finite real or complex scalar (the applied B0)")
    return complex(a)


def _material(radius, electrical_conductivity, frequency, relative_permeability):
    if np.asarray(relative_permeability).dtype.kind == "c":
        raise ValueError("relative_permeability must be real")
    a = _real(radius, "radius")
    sigma = _real(electrical_conductivity, "electrical_conductivity")
    omega = 2 * np.pi * _real(frequency, "frequency")
    mu_r = _real(relative_permeability, "relative_permeability")
    k = np.sqrt(1j * omega * mu_0 * mu_r * sigma)
    return a, sigma, omega, mu_r, k, float(np.sqrt(2 / (omega * mu_0 * mu_r * sigma)))


def _points3(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 3 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be finite real (Q,3) Cartesian metre coordinates")
    return p.astype(float)


# ---- sphere -------------------------------------------------------------------------------------------------------

_BIG = 20.0


def _p_s(z):
    """P(z) = e^{iz} j1(z) and S(z) = e^{iz} (z j0(z) - j1(z)), stable for large Im z."""
    z = np.asarray(z, complex)
    small = np.abs(z) < _BIG
    zs = np.where(small, z, 1.0)
    e = np.exp(1j * zs)
    j0s, j1s = spherical_jn(0, zs), spherical_jn(1, zs)
    p_small, s_small = e * j1s, e * (zs * j0s - j1s)
    zl = np.where(small, 1.0, z)
    w = np.exp(2j * zl)
    sin_e, cos_e = (w - 1) / 2j, (w + 1) / 2              # e^{iz} sin z, e^{iz} cos z
    p_large = (sin_e - zl * cos_e) / zl ** 2
    s_large = sin_e * (1 - 1 / zl ** 2) + cos_e / zl
    return np.where(small, p_small, p_large), np.where(small, s_small, s_large)


def _p_s_over_z(z):
    """P(z)/z and S(z)/z with their limits 1/3 and 2/3 at z = 0."""
    z = np.asarray(z, complex)
    zero = np.abs(z) < 1e-8
    p, s = _p_s(np.where(zero, 1.0, z))
    zz = np.where(zero, 1.0, z)
    return np.where(zero, 1 / 3 + 0j, p / zz), np.where(zero, 2 / 3 + 0j, s / zz)


def _sphere(radius, electrical_conductivity, frequency, magnetic_flux_density, relative_permeability):
    a, sigma, omega, mu_r, k, delta = _material(radius, electrical_conductivity, frequency, relative_permeability)
    b0 = _phasor(magnetic_flux_density)
    pa, sa = _p_s(k * a)
    g = mu_r * pa / sa
    big_m = b0 * (2 * g - 1) / (2 * (1 + g))
    m = complex(4 * np.pi * a ** 3 * big_m / mu_0)
    return a, sigma, omega, mu_r, k, delta, b0, m, complex(a * (b0 / 2 + big_m)), complex(pa)


def sphere_response(*, radius, electrical_conductivity, frequency, magnetic_flux_density, relative_permeability=1.0):
    """Induced dipole moment m (A m^2, along z), absorbed power (omega/2) Im(m B0*) (W) and skin depth."""
    refuse_text(radius=radius, electrical_conductivity=electrical_conductivity, frequency=frequency,
                magnetic_flux_density=magnetic_flux_density, relative_permeability=relative_permeability)
    a, sigma, omega, mu_r, k, delta, b0, m, fa, pa = _sphere(radius, electrical_conductivity, frequency,
                                                            magnetic_flux_density, relative_permeability)
    b0 = complex(b0)
    # Im(m B0*) written out: Im(m) Re(B0) - Re(m) Im(B0)
    return SphereResponse(m, float(omega / 2 * (m.imag * b0.real - m.real * b0.imag)), delta)


def sphere_fields(points, *, radius, electrical_conductivity, frequency, magnetic_flux_density,
                  relative_permeability=1.0):
    """A, B, H, E and J at (Q, 3) Cartesian points (the sphere centred at the origin, B0 along z).

    A = A_phi e_phi = (f(r)/r)(-y, x, 0) with f the radial profile above (Coulomb gauge, origin-centred
    uniform-field part B0 x r / 2 outside); E = i omega A; J = sigma E inside, 0 outside.
    """
    refuse_text(radius=radius, electrical_conductivity=electrical_conductivity, frequency=frequency,
                magnetic_flux_density=magnetic_flux_density, relative_permeability=relative_permeability)
    p = _points3(points)
    a, sigma, omega, mu_r, k, delta, b0, m, fa, pa = _sphere(radius, electrical_conductivity, frequency,
                                                            magnetic_flux_density, relative_permeability)
    x, y, z = p.T
    r = np.sqrt(x * x + y * y + z * z)
    rho2 = x * x + y * y
    inside = r <= a
    ri = np.where(inside, r, a)
    # inside: f/r and (r f)'/r from P, S scaled to the surface (j1(kr)/j1(ka) = P(kr) e^{ik(a - r)} / P(ka))
    pz, sz = _p_s_over_z(k * ri)
    scale = fa * k * np.exp(1j * k * (a - ri)) / pa
    a1_in, a2_in = scale * pz, scale * sz
    ro = np.where(inside, a, r)
    dip = mu_0 * m / (4 * np.pi * ro ** 3)
    a1_out, a2_out = b0 / 2 + dip, b0 - dip
    a1 = np.where(inside, a1_in, a1_out)               # f(r)/r
    a2 = np.where(inside, a2_in, a2_out)               # (r f)'/r
    pot = a1[:, None] * np.column_stack([-y, x, np.zeros_like(x)])
    r2 = np.where(r > 0, r * r, 1.0)
    bvec = (2 * a1[:, None] * z[:, None] * np.column_stack([x, y, z])
            - a2[:, None] * np.column_stack([x * z, y * z, -rho2])) / r2[:, None]
    bvec = np.where((r > 0)[:, None], bvec, np.column_stack([0 * a1, 0 * a1, 2 * a1]))
    mu = np.where(inside, mu_0 * mu_r, mu_0)
    e = 1j * omega * pot
    return EddyFields3D(pot, bvec, bvec / mu[:, None], e, np.where(inside[:, None], sigma * e, 0.0))


# ---- cylinder -----------------------------------------------------------------------------------------------------

def _cylinder(radius, electrical_conductivity, frequency, magnetic_flux_density, relative_permeability):
    a, sigma, omega, mu_r, k, delta = _material(radius, electrical_conductivity, frequency, relative_permeability)
    b0 = _phasor(magnetic_flux_density)
    ratio = jve(1, k * a) / jve(0, k * a)                 # J1(ka)/J0(ka)
    return a, sigma, omega, mu_r, k, delta, b0, b0 / mu_0, ratio


def cylinder_response(*, radius, electrical_conductivity, frequency, magnetic_flux_density, relative_permeability=1.0):
    """Absorbed power per metre (W/m), effective relative permeability, surface impedance and skin depth."""
    refuse_text(radius=radius, electrical_conductivity=electrical_conductivity, frequency=frequency,
                magnetic_flux_density=magnetic_flux_density, relative_permeability=relative_permeability)
    a, sigma, omega, mu_r, k, delta, b0, h0, ratio = _cylinder(radius, electrical_conductivity, frequency,
                                                               magnetic_flux_density, relative_permeability)
    zs = k * ratio / sigma
    return CylinderResponse(float(-np.pi * a * abs(h0) ** 2 * zs.real), complex(mu_r * 2 * ratio / (k * a)),
                            complex(zs), delta)


def cylinder_fields(points, *, radius, electrical_conductivity, frequency, magnetic_flux_density,
                    relative_permeability=1.0):
    """A, B, H, E and J of the cylinder (axis z) at (Q, 3) Cartesian points.

    Inside H_z = H0 J0(kr)/J0(ka), A_phi = mu H0 J1(kr)/(k J0(ka)); outside H_z = H0 and
    A_phi = [Phi_in/(2 pi) + B0 (r^2 - a^2)/2] / r with Phi_in = 2 pi a A_phi(a). E = i omega A.
    """
    refuse_text(radius=radius, electrical_conductivity=electrical_conductivity, frequency=frequency,
                magnetic_flux_density=magnetic_flux_density, relative_permeability=relative_permeability)
    p = _points3(points)
    a, sigma, omega, mu_r, k, delta, b0, h0, ratio = _cylinder(radius, electrical_conductivity, frequency,
                                                               magnetic_flux_density, relative_permeability)
    x, y, _ = p.T
    r = np.hypot(x, y)
    inside = r <= a
    ri = np.where(inside, r, a)
    damp = np.exp(np.abs((k * ri).imag) - np.abs((k * a).imag))
    j0r = jve(0, k * ri) * damp / jve(0, k * a)           # J0(kr)/J0(ka)
    j1r = jve(1, k * ri) * damp / jve(0, k * a)           # J1(kr)/J0(ka)
    mu = mu_0 * mu_r
    a_surface = mu * h0 * ratio / k
    ro = np.where(inside, a, r)
    a_phi = np.where(inside, mu * h0 * j1r / k, (a * a_surface + b0 * (ro ** 2 - a ** 2) / 2) / ro)
    hz = np.where(inside, h0 * j0r, h0)
    bz = np.where(inside, mu * hz, b0 + 0 * hz)
    with np.errstate(invalid="ignore", divide="ignore"):
        ephi = np.where(r[:, None] > 0, np.column_stack([-y, x]) / np.where(r > 0, r, 1.0)[:, None], 0.0)
    pot = np.column_stack([a_phi[:, None] * ephi, np.zeros(len(r))])
    zero = np.zeros(len(r), complex)
    bvec = np.column_stack([zero, zero, bz])
    hvec = np.column_stack([zero, zero, hz])
    e = 1j * omega * pot
    return EddyFields3D(pot, bvec, hvec, e, np.where(inside[:, None], sigma * e, 0.0))


# ---- loop (DC) ----------------------------------------------------------------------------------------------------

def _mutual(r1, z1, r2, z2):
    """mu0 sqrt(r1 r2) [(2/k - k) K - (2/k) E] with K from ellipkm1 (accurate as k -> 1)."""
    den = (r1 + r2) ** 2 + (z1 - z2) ** 2
    one_minus = ((r1 - r2) ** 2 + (z1 - z2) ** 2) / den
    m = 1 - one_minus                         # = 4 r1 r2 / den, never above 1 by rounding
    k = np.sqrt(m)
    return mu_0 * np.sqrt(r1 * r2) * ((2 / k - k) * ellipkm1(one_minus) - (2 / k) * ellipe(m))


def coaxial_loop_mutual_inductance(*, position, length):
    """Mutual inductance (H) of coaxial circular filaments of radii ``position`` = (r1, r2) at axial distance ``length``."""
    refuse_text(position=position, length=length)
    r1, r2 = pair(position, "position")
    r1, r2 = _real(r1, "position[0]"), _real(r2, "position[1]")
    d = _real(length, "length", positive=False)
    if d == 0 and r1 == r2:
        raise ValueError("coincident filaments have no finite mutual inductance")
    return float(_mutual(r1, 0.0, r2, d))


def _loop_quadrature(big_r, rho, n_u, n_psi, n_s, n_theta, substitute):
    """(1/S^2) integral integral M over the disc of radius rho centred at (big_r, 0) in (r, z).

    Outer: Gauss-Legendre in the polar radius u (weight u), trapezoid in the angle psi.
    Inner around each outer point: substitute=True uses s = smax t^2 with Gauss-Legendre in t and a
    trapezoid in theta; substitute=False uses Gauss-Legendre in s and Gauss-Legendre in theta.
    """
    gu, wu = np.polynomial.legendre.leggauss(n_u)
    u = (gu + 1) / 2 * rho
    wu = wu / 2 * rho * u
    psi = 2 * np.pi * np.arange(n_psi) / n_psi
    uu, pp = np.meshgrid(u, psi, indexing="ij")
    w_out = (wu[:, None] * np.full(n_psi, 2 * np.pi / n_psi)[None, :]).ravel()
    px = (big_r + uu * np.cos(pp)).ravel()
    pz = (uu * np.sin(pp)).ravel()
    d0 = uu.ravel()
    phi0 = pp.ravel()
    gs, ws = np.polynomial.legendre.leggauss(n_s)
    t = (gs + 1) / 2
    wt = ws / 2
    if substitute:
        theta = 2 * np.pi * np.arange(n_theta) / n_theta
        wth = np.full(n_theta, 2 * np.pi / n_theta)
    else:
        gth, wg = np.polynomial.legendre.leggauss(n_theta)
        theta = (gth + 1) * np.pi
        wth = wg * np.pi
    total = 0.0
    for i in range(len(px)):
        ang = theta - phi0[i]
        smax = -d0[i] * np.cos(ang) + np.sqrt(rho ** 2 - (d0[i] * np.sin(ang)) ** 2)
        if substitute:
            s = smax[:, None] * t[None, :] ** 2
            w = (2 * smax[:, None] ** 2 * t[None, :] ** 3) * wt[None, :]       # s ds = 2 smax^2 t^3 dt
        else:
            s = smax[:, None] * t[None, :]
            w = smax[:, None] ** 2 * t[None, :] * wt[None, :]                  # s ds = smax^2 t dt
        qr = px[i] + s * np.cos(theta)[:, None]
        qz = pz[i] + s * np.sin(theta)[:, None]
        total += w_out[i] * np.sum(wth[:, None] * w * _mutual(px[i], pz[i], qr, qz))
    return total / (np.pi * rho ** 2) ** 2


def loop_inductance(*, position):
    """DC self-inductance (H) of a circular loop of radius R of round wire with radius rho, uniform current.

    position: (R, rho), 0 < rho < R. L = (1/S^2) integral_S integral_S M dS dS' by quadrature (relative
    accuracy about 1e-10 for rho/R <= 0.2); compare mu0 R [ln(8R/rho) - 7/4] for rho << R.
    """
    refuse_text(position=position)
    big_r, rho = pair(position, "position")
    big_r, rho = _real(big_r, "position[0]"), _real(rho, "position[1]")
    if not rho < big_r:
        raise ValueError("the wire radius rho must be smaller than the loop radius R")
    return float(_loop_quadrature(big_r, rho, 24, 48, 40, 64, True))
