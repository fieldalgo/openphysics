# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form Timoshenko beams: end-loaded cantilever, uniformly loaded simple span, natural frequencies.

A Timoshenko beam (bending stiffness EI = youngs_modulus * second_moment_of_area, shear stiffness
kGA = shear_correction_factor * shear_modulus * cross_section_area, mass per length rho A and rotary inertia rho I,
rho = mass_density) has deflection v and section rotation theta:

    kGA (v'' - theta') + rho A omega^2 v = 0,     EI theta'' + kGA (v' - theta) + rho I omega^2 theta = 0.

- ``cantilever_tip``: clamped at x = 0, force P at x = L: v(L) = P L^3/(3 EI) + P L/kGA, theta(L) = P L^2/(2 EI).
- ``simply_supported_midspan``: uniform line force q on a simple span: v(L/2) = 5 q L^4/(384 EI) + q L^2/(8 kGA).
- ``frequencies``: the lowest natural frequencies (Hz) of a ``"pinned-pinned"`` (simply supported) or
  ``"clamped-free"`` beam. Pinned-pinned: v = V sin(k x), theta = T cos(k x), k = n pi/L, and

      (rho A w - kGA k^2)(rho I w - EI k^2 - kGA) - (kGA k)^2 = 0,   w = omega^2,

  whose lower root is the bending frequency of mode n. Clamped-free (Huang, J. Appl. Mech. 28 (1961) 579): for a
  trial omega the general solution is built from the two roots s^2 of
  (kGA s^2 + rho A w)(EI s^2 - kGA + rho I w) + (kGA s)^2 = 0 (cosh/sinh for s^2 > 0, cos/sin for s^2 < 0); the
  boundary conditions v = theta = 0 at x = 0 and EI theta' = kGA (v' - theta) = 0 at x = L give a 4 x 4 real
  determinant, whose roots are bracketed on a fine grid and refined by brentq. The same routine run with the
  pinned-pinned conditions reproduces the closed form (refsol's tests).

SI units; keyword-only registry names; scalars only.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from ._checks import refuse_text

__all__ = ["KINDS", "cantilever_tip", "simply_supported_midspan", "frequencies"]

KINDS = ("pinned-pinned", "clamped-free")
_XTOL, _RTOL = 1e-15, 4.0 * np.finfo(float).eps


def _real(value, name):
    refuse_text(**{name: value})
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a) or not a > 0:
        raise ValueError(f"{name} must be a finite real scalar > 0")
    return float(a)


def _section(youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area, shear_correction_factor):
    ei = _real(youngs_modulus, "youngs_modulus") * _real(second_moment_of_area, "second_moment_of_area")
    kga = (_real(shear_correction_factor, "shear_correction_factor") * _real(shear_modulus, "shear_modulus")
           * _real(cross_section_area, "cross_section_area"))
    return ei, kga


def cantilever_tip(*, youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                   shear_correction_factor, length, force) -> tuple:
    """(tip deflection m, tip rotation rad) of a cantilever under an end force (N) along the deflection."""
    ei, kga = _section(youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                       shear_correction_factor)
    L = _real(length, "length")
    refuse_text(force=force)
    p = float(force)
    return p * L ** 3 / (3.0 * ei) + p * L / kga, p * L ** 2 / (2.0 * ei)


def simply_supported_midspan(*, youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                             shear_correction_factor, length, line_force_density) -> float:
    """Midspan deflection (m) of a simple span under a uniform line force (N/m) along the deflection."""
    ei, kga = _section(youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                       shear_correction_factor)
    L = _real(length, "length")
    refuse_text(line_force_density=line_force_density)
    q = float(line_force_density)
    return 5.0 * q * L ** 4 / (384.0 * ei) + q * L ** 2 / (8.0 * kga)


def _pinned_closed(ei, kga, rho_a, rho_i, L, n):
    k = n * math.pi / L
    # (rho_a w - kga k^2)(rho_i w - ei k^2 - kga) - (kga k)^2 = a w^2 + b w + c
    a = rho_a * rho_i
    b = -(rho_a * (ei * k * k + kga) + rho_i * kga * k * k)
    c = kga * k * k * (ei * k * k + kga) - (kga * k) ** 2
    disc = b * b - 4.0 * a * c
    w = 2.0 * c / (-b + math.sqrt(disc))                         # the lower root, without cancellation
    return math.sqrt(w)


def _determinant(omega, ei, kga, rho_a, rho_i, L, kind):
    w = omega * omega
    # s^2 roots of ei kga t^2 + (kga (rho_i w - kga) + kga rho_a w + kga^2 ... ) : expand the 2 x 2 determinant
    # (kga t + rho_a w)(ei t - kga + rho_i w) + kga^2 t = 0, t = s^2
    qa = kga * ei
    qb = kga * (rho_i * w - kga) + rho_a * w * ei + kga * kga
    qc = rho_a * w * (rho_i * w - kga)
    disc = qb * qb - 4.0 * qa * qc
    if disc < 0:
        return float("nan")
    root = math.sqrt(disc)
    ts = ((-qb + root) / (2.0 * qa), (-qb - root) / (2.0 * qa))
    cols = []
    for t in ts:
        if t > 0:
            s = math.sqrt(t)
            c = (kga * t + rho_a * w) / (kga * s)            # theta/v amplitude ratio
            # v = cosh(s x), theta = c sinh(s x); v = sinh(s x), theta = c cosh(s x)
            cols.append((lambda x, s=s: math.cosh(s * x), lambda x, s=s, c=c: c * math.sinh(s * x),
                         lambda x, s=s: s * math.sinh(s * x), lambda x, s=s, c=c: c * s * math.cosh(s * x)))
            cols.append((lambda x, s=s: math.sinh(s * x), lambda x, s=s, c=c: c * math.cosh(s * x),
                         lambda x, s=s: s * math.cosh(s * x), lambda x, s=s, c=c: c * s * math.sinh(s * x)))
        elif t < 0:
            b = math.sqrt(-t)
            d = (rho_a * w - kga * b * b) / (kga * b)
            # v = cos(b x), theta = d sin(b x); v = sin(b x), theta = -d cos(b x)
            cols.append((lambda x, b=b: math.cos(b * x), lambda x, b=b, d=d: d * math.sin(b * x),
                         lambda x, b=b: -b * math.sin(b * x), lambda x, b=b, d=d: d * b * math.cos(b * x)))
            cols.append((lambda x, b=b: math.sin(b * x), lambda x, b=b, d=d: -d * math.cos(b * x),
                         lambda x, b=b: b * math.cos(b * x), lambda x, b=b, d=d: d * b * math.sin(b * x)))
        else:
            return float("nan")
    # each column: (v, theta, v', theta') as functions of x
    def row(x, what):
        out = []
        for v, th, dv, dth in cols:
            if what == "v":
                out.append(v(x))
            elif what == "theta":
                out.append(th(x))
            elif what == "moment":
                out.append(ei * dth(x))
            else:                                                  # shear
                out.append(kga * (dv(x) - th(x)))
        return out
    if kind == "clamped-free":
        mat = [row(0.0, "v"), row(0.0, "theta"), row(L, "moment"), row(L, "shear")]
    else:
        mat = [row(0.0, "v"), row(0.0, "moment"), row(L, "v"), row(L, "moment")]
    m = np.array(mat)
    m /= np.max(np.abs(m), axis=1, keepdims=True)
    return float(np.linalg.det(m))


def _scan(ei, kga, rho_a, rho_i, L, kind, count):
    w_ref = math.sqrt(ei / (rho_a * L ** 4))
    cutoff = math.sqrt(kga / rho_i)
    roots = []
    lo = 1e-3 * w_ref
    f_lo = _determinant(lo, ei, kga, rho_a, rho_i, L, kind)
    step = 0.02 * w_ref
    x = lo
    while len(roots) < count:
        x_new = x + step
        if x_new >= cutoff:
            raise ValueError("the requested modes reach the second (shear) spectrum, which this reference does not "
                             "cover; ask for fewer modes")
        f_new = _determinant(x_new, ei, kga, rho_a, rho_i, L, kind)
        if math.isfinite(f_lo) and math.isfinite(f_new) and f_lo * f_new < 0:
            roots.append(brentq(_determinant, x, x_new, args=(ei, kga, rho_a, rho_i, L, kind), xtol=_XTOL * w_ref,
                                rtol=_RTOL, maxiter=400))
        x, f_lo = x_new, f_new
        step = 0.02 * w_ref * max(1.0, (x / w_ref) ** 0.5)
    return roots


def frequencies(*, youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area, shear_correction_factor,
                mass_density, length, kind, mode_count, method="closed") -> np.ndarray:
    """The lowest ``mode_count`` bending frequencies (Hz) of a Timoshenko beam; kind "pinned-pinned" or
    "clamped-free". method "closed" (pinned-pinned only: the quadratic) or "determinant" (both kinds)."""
    ei, kga = _section(youngs_modulus, shear_modulus, second_moment_of_area, cross_section_area,
                       shear_correction_factor)
    rho = _real(mass_density, "mass_density")
    L = _real(length, "length")
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    refuse_text(mode_count=mode_count)
    if not (isinstance(mode_count, int) and not isinstance(mode_count, bool) and mode_count >= 1):
        raise ValueError("mode_count must be an integer >= 1")
    if method not in ("closed", "determinant"):
        raise ValueError("method must be 'closed' or 'determinant'")
    rho_a = rho * _real(cross_section_area, "cross_section_area")
    rho_i = rho * _real(second_moment_of_area, "second_moment_of_area")
    if method == "closed":
        if kind != "pinned-pinned":
            raise ValueError("the closed form covers pinned-pinned only; use method='determinant'")
        omegas = [_pinned_closed(ei, kga, rho_a, rho_i, L, n) for n in range(1, mode_count + 1)]
    else:
        omegas = _scan(ei, kga, rho_a, rho_i, L, kind, mode_count)
    return np.array(omegas) / (2.0 * math.pi)
