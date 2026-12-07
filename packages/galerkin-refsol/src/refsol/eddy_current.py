# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 2D time-harmonic eddy currents: series impedance per metre of depth (Ohm/m).

Planar A_z(x, y), each conductor driven by a uniform applied field E_k (its voltage per metre) so
that its total current is prescribed:

    -div((1/mu) grad A_z) + i_k omega sigma A_z = sigma E_k   (in a conductor, kernel exp(+i_k omega t))
    J_z = sigma (E_k - i_k omega A_z),  B = (dA/dy, -dA/dx),  Z = (E_k,1 - E_k,2) / I

Inside a conductor J satisfies Laplacian J = q^2 J with q^2 = i_k omega mu sigma, q = (1 + i_k)/delta,
skin depth delta = sqrt(2 / (omega mu sigma)). The cases:

wire       round wire of radius a, internal impedance Z_int = q I0(qa) / (2 pi a sigma I1(qa))
           (the textbook k J0(ka) / (2 pi a sigma J1(ka)) with k^2 = -q^2); gauge A(a) = 0
coax       inner conductor r < a (+I), vacuum gap a < r < b, outer conductor b < r < c (-I), both
           skin-affected: Z = Z_inner + i_k omega mu0/(2 pi) ln(b/a) + Z_outer, Z_outer from
           I0/K0 with H_phi(b) = I/(2 pi b), H_phi(c) = 0; gauge A(c) = 0
wire_return  the wire inside an ideal return A = 0 on r = b: Z = Z_int + i_k omega mu0 ln(b/a)/(2 pi)
slot_bar   conductor 0 <= x <= t of width w (along y) behind a vacuum gap -g <= x <= 0 (g >= 0), A = 0 at
           x = -g and a natural boundary elsewhere: J = C cosh(q (t - x)),
           Z = q coth(q t) / (sigma w) + i_k omega mu0 g / w

Public complex values follow exp(-i omega t), as the rest of refsol: the closed forms are written
in exp(+i omega t) and converted once through ``refsol._conventions``. A public impedance is
therefore Z = R - i omega L; ``SeriesImpedance`` also gives R (Ohm/m) and L (H/m) as real numbers,
which do not depend on the convention. A complex ``current`` is a public phasor; the fields scale
with it. Phasors are peak values: the loss per metre is Re(Z) |I|^2 / 2.

On a circle r = c around a net-zero-current coax, a natural boundary and A = 0 give the same
fields up to the constant in A (H_phi(c) = 0 either way), hence the same Z; ``coax_fields`` uses
A(c) = 0.

All quantities are SI (m, Hz, S/m, A, Ohm/m, H/m, T, A/m, A/m^2, Wb/m), keyword-only registry
names after the leading positional ``points``; a str for a quantity raises TypeError. The
derivations are summarised in docs/packages/galerkin-refsol/eddy_current.md.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0
from scipy.special import ive, kve

from ._checks import pair, refuse_text
from ._conventions import to_kernel, to_public

__all__ = ["SeriesImpedance", "EddyCurrentFields",
           "wire_impedance", "wire_fields", "wire_return_impedance", "wire_return_fields",
           "coax_impedance", "coax_fields",
           "slot_bar_impedance", "slot_bar_fields"]


@dataclass
class SeriesImpedance:
    """Series impedance per metre of depth; ``impedance_per_length`` = R - i omega L in exp(-i omega t)."""

    impedance_per_length: complex      # Ohm/m, public exp(-i omega t)
    resistance_per_length: float       # Ohm/m
    inductance_per_length: float       # H/m
    skin_depth: float                  # m, in the (first) conductor


@dataclass
class EddyCurrentFields:
    """Complex phasors (exp(-i omega t)) at Q points; vectors as (x, y)."""

    magnetic_vector_potential: np.ndarray   # (Q,) Wb/m
    magnetic_flux_density: np.ndarray       # (Q, 2) T
    magnetic_field: np.ndarray              # (Q, 2) A/m
    current_density: np.ndarray             # (Q,) A/m^2


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _current(value):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iufc" or not np.isfinite(a):
        raise ValueError("current must be a finite real or complex scalar")
    return complex(a)


def _material(electrical_conductivity, relative_permeability, frequency):
    if np.asarray(relative_permeability).dtype.kind == "c":
        raise ValueError("relative_permeability must be real: complex permeability is outside this module")
    sigma = _real(electrical_conductivity, "electrical_conductivity")
    mu = mu_0 * _real(relative_permeability, "relative_permeability")
    omega = 2 * np.pi * _real(frequency, "frequency")
    q = np.sqrt(1j * omega * mu * sigma)          # kernel exp(+i omega t): q = (1 + i)/delta
    return sigma, mu, omega, q, float(np.sqrt(2 / (omega * mu * sigma)))


def _points(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be finite real (Q,2) metre coordinates")
    return p.astype(float)


def _radii(position, count):
    r = np.asarray(position)
    if r.shape != (count,) or r.dtype.kind not in "iuf" or not np.all(np.isfinite(r)):
        raise ValueError(f"position must be {count} finite real radii")
    r = r.astype(float)
    if not (r[0] > 0 and np.all(np.diff(r) > 0)):
        raise ValueError(f"position must be {count} increasing radii > 0")
    return tuple(r)


def _series(z_kernel, omega, delta):
    return SeriesImpedance(to_public(complex(z_kernel)), float(z_kernel.real), float(z_kernel.imag / omega), delta)


def _radial_fields(p, r, a_k, h_k, j_k, mu_q, current_public):
    """Public fields from kernel radial profiles per unit kernel current, times the public current."""
    scale = to_kernel(current_public)
    with np.errstate(invalid="ignore", divide="ignore"):
        ephi = np.where(r[:, None] > 0, np.column_stack([-p[:, 1], p[:, 0]]) / r[:, None], 0.0)
    h = (scale * h_k)[:, None] * ephi
    return EddyCurrentFields(to_public(scale * a_k), to_public(mu_q[:, None] * h), to_public(h),
                             to_public(scale * j_k))


# ---- round wire -------------------------------------------------------------------------------------------------

def _wire_profile(r, a, sigma, q):
    """J, H_phi per unit current for r <= a (exponent-scaled modified Bessel functions)."""
    ia1 = ive(1, q * a)
    damp = np.exp(q.real * (r - a))
    j = q / (2 * np.pi * a) * ive(0, q * r) * damp / ia1
    h = ive(1, q * r) * damp / (2 * np.pi * a * ia1)
    return j, h


def wire_impedance(*, radius, electrical_conductivity, frequency, relative_permeability=1.0):
    """Internal impedance per metre (Ohm/m) of a round wire: Z_int = q I0(qa) / (2 pi a sigma I1(qa)).

    The voltage is the applied field at the surface, so L is the internal inductance only:
    R -> 1/(sigma pi a^2), L -> mu/(8 pi) as omega -> 0; R -> 1/(2 pi a sigma delta) for delta << a.
    """
    refuse_text(radius=radius, electrical_conductivity=electrical_conductivity, frequency=frequency,
                relative_permeability=relative_permeability)
    a = _real(radius, "radius")
    sigma, mu, omega, q, delta = _material(electrical_conductivity, relative_permeability, frequency)
    z = q * ive(0, q * a) / (2 * np.pi * a * sigma * ive(1, q * a))
    return _series(z, omega, delta)


def wire_fields(points, *, radius, electrical_conductivity, frequency, current, relative_permeability=1.0):
    """Fields of a round wire carrying ``current`` (A, public phasor), vacuum outside, gauge A(a) = 0.

    Inside: J = I q I0(qr) / (2 pi a I1(qa)), H_phi = I I1(qr) / (2 pi a I1(qa)),
    A = (J(a) - J(r)) / (i_k omega sigma); outside: H_phi = I / (2 pi r), A = -mu0 I/(2 pi) ln(r/a).
    """
    refuse_text(radius=radius, electrical_conductivity=electrical_conductivity, frequency=frequency,
                current=current, relative_permeability=relative_permeability)
    p = _points(points)
    a = _real(radius, "radius")
    sigma, mu, omega, q, _ = _material(electrical_conductivity, relative_permeability, frequency)
    cur = _current(current)
    r = np.hypot(p[:, 0], p[:, 1])
    inside = r <= a
    ri = np.minimum(r, a)
    j_in, h_in = _wire_profile(ri, a, sigma, q)
    j_a, _ = _wire_profile(np.array([a]), a, sigma, q)
    ro = np.maximum(r, a)
    a_k = np.where(inside, (j_a[0] - j_in) / (1j * omega * sigma), -mu_0 / (2 * np.pi) * np.log(ro / a))
    h_k = np.where(inside, h_in, 1 / (2 * np.pi * ro))
    j_k = np.where(inside, j_in, 0.0)
    return _radial_fields(p, r, a_k, h_k, j_k, np.where(inside, mu, mu_0), cur)


def wire_return_impedance(*, position, electrical_conductivity, frequency, relative_permeability=1.0):
    """Impedance per metre (Ohm/m) of a round wire of radius a inside an ideal return A = 0 on r = b (vacuum gap).

    position: (a, b), 0 < a < b. Z = Z_int + i_k omega mu0 ln(b/a) / (2 pi), Z_int as ``wire_impedance``.
    """
    refuse_text(position=position, electrical_conductivity=electrical_conductivity, frequency=frequency,
                relative_permeability=relative_permeability)
    a, b = _radii(position, 2)
    sigma, mu, omega, q, delta = _material(electrical_conductivity, relative_permeability, frequency)
    z = q * ive(0, q * a) / (2 * np.pi * a * sigma * ive(1, q * a)) + 1j * omega * mu_0 * np.log(b / a) / (2 * np.pi)
    return _series(z, omega, delta)


def wire_return_fields(points, *, position, electrical_conductivity, frequency, current, relative_permeability=1.0):
    """Fields of ``wire_return_impedance`` at r <= b: those of ``wire_fields`` with the gauge A(b) = 0."""
    refuse_text(position=position, electrical_conductivity=electrical_conductivity, frequency=frequency,
                current=current, relative_permeability=relative_permeability)
    a, b = _radii(position, 2)
    p = _points(points)
    if np.any(np.hypot(p[:, 0], p[:, 1]) > b * (1 + 1e-12)):
        raise ValueError("points lie outside the return (r > b)")
    f = wire_fields(p, radius=a, electrical_conductivity=electrical_conductivity, frequency=frequency,
                    current=current, relative_permeability=relative_permeability)
    shift = mu_0 / (2 * np.pi) * np.log(b / a) * _current(current)    # real factor: the same in both conventions
    return EddyCurrentFields(f.magnetic_vector_potential + shift, f.magnetic_flux_density, f.magnetic_field,
                             f.current_density)


# ---- coax -------------------------------------------------------------------------------------------------------

def _outer_profile(r, b, c, q):
    """J, H_phi per unit inner current in the outer conductor b <= r <= c (H(b) = 1/(2 pi b), H(c) = 0).

    J = a1 ive(0, qr) e^{Re q (r - c)} + a2 kve(0, qr) e^{-q (r - b)}  (I0, K0 with factored exponents),
    H = J' / q^2 = [a1 ive(1, qr) e^{Re q (r - c)} - a2 kve(1, qr) e^{-q (r - b)}] / q.
    """
    eb_i, ec_k = np.exp(q.real * (b - c)), np.exp(-q * (c - b))
    m = np.array([[ive(1, q * b) * eb_i, -kve(1, q * b)],
                  [ive(1, q * c), -kve(1, q * c) * ec_k]]) / q
    a1, a2 = np.linalg.solve(m, np.array([1 / (2 * np.pi * b), 0.0], complex))
    ei, ek = np.exp(q.real * (r - c)), np.exp(-q * (r - b))
    j = a1 * ive(0, q * r) * ei + a2 * kve(0, q * r) * ek
    h = (a1 * ive(1, q * r) * ei - a2 * kve(1, q * r) * ek) / q
    return j, h


def _coax(position, electrical_conductivity, relative_permeability, frequency):
    a, b, c = _radii(position, 3)
    sigma, mu, omega, q, delta = _material(electrical_conductivity, relative_permeability, frequency)
    j_ia, _ = _wire_profile(np.array([a]), a, sigma, q)
    j_ob, _ = _outer_profile(np.array([b]), b, c, q)
    z_in, z_out = j_ia[0] / sigma, -j_ob[0] / sigma
    z = z_in + 1j * omega * mu_0 / (2 * np.pi) * np.log(b / a) + z_out
    return a, b, c, sigma, mu, omega, q, delta, z


def coax_impedance(*, position, electrical_conductivity, frequency, relative_permeability=1.0):
    """Series impedance per metre (Ohm/m) of a coax with skin-affected inner and outer conductors.

    position: radii (a, b, c); both conductors share ``electrical_conductivity`` and
    ``relative_permeability``, the gap a < r < b is vacuum. As omega -> 0, R -> 1/(sigma pi a^2) +
    1/(sigma pi (c^2 - b^2)) and L -> the magnetostatic thick-outer-conductor L'.
    """
    refuse_text(position=position, electrical_conductivity=electrical_conductivity, frequency=frequency,
                relative_permeability=relative_permeability)
    *_, omega, q, delta, z = _coax(position, electrical_conductivity, relative_permeability, frequency)
    return _series(z, omega, delta)


def coax_fields(points, *, position, electrical_conductivity, frequency, current, relative_permeability=1.0):
    """Fields of the coax with +``current`` in r < a and -``current`` in b < r < c; A(c) = 0, zero beyond c.

    In a conductor A = (E_k - J/sigma) / (i_k omega), with E_k fixed by the gauge in the outer
    conductor (E_k,2 = J(c)/sigma) and by continuity of A through the gap (A(a) - A(b) = mu0 I/(2 pi) ln(b/a)).
    """
    refuse_text(position=position, electrical_conductivity=electrical_conductivity, frequency=frequency,
                current=current, relative_permeability=relative_permeability)
    p = _points(points)
    a, b, c, sigma, mu, omega, q, delta, _ = _coax(position, electrical_conductivity, relative_permeability,
                                                   frequency)
    cur = _current(current)
    r = np.hypot(p[:, 0], p[:, 1])
    if np.any(r > c * (1 + 1e-12)):
        raise ValueError("points lie outside the coax (r > c)")
    jw = 1j * omega
    ri, rg, ro = np.minimum(r, a), np.clip(r, a, b), np.clip(r, b, c)
    j_in, h_in = _wire_profile(ri, a, sigma, q)
    j_out, h_out = _outer_profile(ro, b, c, q)
    (j_c,), _ = _outer_profile(np.array([c]), b, c, q)
    (j_b,), _ = _outer_profile(np.array([b]), b, c, q)
    (j_a,), _ = _wire_profile(np.array([a]), a, sigma, q)
    a_b = (j_c - j_b) / (jw * sigma)
    a_a = a_b + mu_0 / (2 * np.pi) * np.log(b / a)
    zone = [r < a, r <= b]
    a_k = np.select(zone, [a_a + (j_a - j_in) / (jw * sigma), a_b + mu_0 / (2 * np.pi) * np.log(b / rg)],
                    (j_c - j_out) / (jw * sigma))
    h_k = np.select(zone, [h_in, 1 / (2 * np.pi * rg)], h_out)
    j_k = np.select(zone, [j_in, 0.0], j_out)
    mu_q = np.select(zone, [mu, mu_0], mu)
    return _radial_fields(p, r, a_k, h_k, j_k, mu_q, cur)


# ---- slot bar ---------------------------------------------------------------------------------------------------

def _one_minus(qd):
    """1 - exp(-2 qd) without cancellation at small |qd|: 2 exp(-qd) sinh(qd)."""
    return 2 * np.exp(-qd) * np.sinh(qd) if abs(qd) < 1 else 1 - np.exp(-2 * qd)


def _slot(thickness, length, electrical_conductivity, relative_permeability, frequency):
    if np.ndim(thickness) == 0:
        t, g = _real(thickness, "thickness"), 0.0
    else:
        t, g = pair(thickness, "thickness")
        t, g = _real(t, "thickness[0]"), _real(g, "thickness[1]", positive=False)
        if g < 0:
            raise ValueError("thickness[1] (the gap) must be >= 0")
    w = _real(length, "length")
    sigma, mu, omega, q, delta = _material(electrical_conductivity, relative_permeability, frequency)
    coth = (1 + np.exp(-2 * q * t)) / _one_minus(q * t)
    return t, g, w, sigma, mu, omega, q, delta, q * coth / (sigma * w) + 1j * omega * mu_0 * g / w


def slot_bar_impedance(*, thickness, length, electrical_conductivity, frequency, relative_permeability=1.0):
    """Impedance per metre (Ohm/m) of a bar 0 <= x <= t of width ``length`` w (along y) behind a gap.

    thickness: t, or the pair (t, g) with a vacuum gap -g <= x <= 0 (g >= 0). A = 0 on x = -g, natural
    boundary elsewhere (the free face x = t has H_y = 0, the y faces H_x = 0):
    Z = q coth(q t) / (sigma w) + i_k omega mu0 g / w; R -> 1/(sigma w t), L -> mu t/(3 w) + mu0 g / w
    as omega -> 0.
    """
    refuse_text(thickness=thickness, length=length, electrical_conductivity=electrical_conductivity,
                frequency=frequency, relative_permeability=relative_permeability)
    *_, omega, q, delta, z = _slot(thickness, length, electrical_conductivity, relative_permeability, frequency)
    return _series(z, omega, delta)


def slot_bar_fields(points, *, thickness, length, electrical_conductivity, frequency, current,
                    relative_permeability=1.0):
    """Fields of the slot bar at (x, y), -g <= x <= t.

    Conductor: J = I q cosh(q (t - x)) / (w sinh(q t)), H_y = -I sinh(q (t - x)) / (w sinh(q t));
    gap: J = 0, H_y = -I / w, A = mu0 I (x + g) / w; in the conductor A = A(0) + (J(0) - J(x)) / (i_k omega sigma).
    B = (0, mu H_y).
    """
    refuse_text(thickness=thickness, length=length, electrical_conductivity=electrical_conductivity,
                frequency=frequency, current=current, relative_permeability=relative_permeability)
    p = _points(points)
    t, g, w, sigma, mu, omega, q, _, _ = _slot(thickness, length, electrical_conductivity, relative_permeability,
                                               frequency)
    cur = _current(current)
    x = p[:, 0]
    span = t + g
    if np.any(x < -g - 1e-12 * span) or np.any(x > t + 1e-12 * span):
        raise ValueError("points lie outside the bar and its gap (-gap <= x <= thickness)")
    gap = x < 0
    s = t - np.clip(x, 0, t)                                   # distance from the free face
    den = _one_minus(q * t)
    ch = (np.exp(q * (s - t)) + np.exp(-q * (s + t))) / den     # cosh(q s)/sinh(q t), overflow-free
    sh = (np.exp(q * (s - t)) - np.exp(-q * (s + t))) / den
    j0 = q * (1 + np.exp(-2 * q * t)) / den / w
    a0 = mu_0 * g / w
    xg = np.clip(x, -g, 0)
    j_k = np.where(gap, 0.0, q * ch / w)
    h_k = np.where(gap, -1 / w, -sh / w)
    a_k = np.where(gap, mu_0 * (xg + g) / w, a0 + (j0 - q * ch / w) / (1j * omega * sigma))
    scale = to_kernel(cur)
    hy = scale * h_k
    h = np.column_stack([np.zeros(len(x), complex), hy])
    mu_q = np.where(gap, mu_0, mu)
    return EddyCurrentFields(to_public(scale * a_k), to_public(mu_q[:, None] * h), to_public(h),
                             to_public(scale * j_k))
