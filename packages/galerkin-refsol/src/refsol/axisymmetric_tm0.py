# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form axisymmetric TM0 references (H_phi, E_r, E_z; no phi dependence) in the frequency domain.

Public complex values follow exp(-i omega t), written directly in that convention (nothing is
converted): curl E = i omega mu H, curl H = -i omega eps E, a forward wave is exp(i gamma z) with
gamma = omega sqrt(mu eps) and Im gamma >= 0 for a passive medium (Im eps_r >= 0, Im mu_r >= 0;
a loss tangent enters as eps_r (1 + i tan d)). An inductor's impedance is -i omega L and a
capacitor's admittance -i omega C.

coax_cascade       TEM sections of one coax (radii a, b) in series: Z0 = sqrt(mu/eps) ln(b/a)/(2 pi),
                   ABCD [[cos t, -i Z0 sin t], [-i sin t / Z0, cos t]], t = gamma L; S on pseudo-waves
                   referenced to each end section's Z0 (or a given reference_impedance). One matched
                   section: S11 = 0, S21 = exp(i gamma L).
tm0_cutoff_wavenumbers  TM0n cutoffs of a coax: roots of J0(x a) Y0(x b) - Y0(x a) J0(x b).
coax_step          a step of the outer radius b1 -> b2 at fixed a, by TM0n mode matching (E_r and H_phi
                   on the aperture, E_r = 0 on the step face); S of the TEM modes at the step plane.
coax_step_capacitance  the static shunt capacitance of that step, by a separate Laplace (potential)
                   mode matching; the low-frequency limit of coax_step.
radial_line        parallel plates of separation d, r1 <= r <= R: the outgoing radial TEM wave
                   E_z ~ H0^(1)(k r) has E_z / H_phi = i eta H0^(1)(kr) / H1^(1)(kr) (the exact DtN);
                   input impedance at r1 of a matched (kind="matched") or PEC-shorted (kind="short") line.
radial_outgoing_fields  E and H of that outgoing wave at (r, z) points.
tm_multipole_fields  TM_l0 spherical multipole H_phi = h_l^(1)(k rho) P_l^1(cos theta) at (r, z)
                   cylindrical points (rho the spherical radius); odd l has E_tangential = 0 on z = 0.
tm_multipole_radiated_power, tm_multipole_wave_impedance  its radiated power (full or half space)
                   and the spherical DtN E_theta / H_phi at a radius.

All quantities are SI, keyword-only registry names after the leading positional ``points``; a str
for a quantity raises TypeError. Derivations: docs/packages/galerkin-refsol/axisymmetric_tm0.md.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import epsilon_0, mu_0
from scipy.optimize import brentq
from scipy.special import hankel1, j0, j1, jv, lpmv, spherical_jn, spherical_yn, y0, y1, yv

from ._checks import pair, refuse_text

__all__ = ["CoaxCascade", "CoaxStep", "RadialLine", "TM0Fields",
           "coax_cascade", "tm0_cutoff_wavenumbers", "coax_step", "coax_step_capacitance",
           "radial_line", "radial_outgoing_fields",
           "tm_multipole_fields", "tm_multipole_radiated_power", "tm_multipole_wave_impedance"]


@dataclass
class CoaxCascade:
    scattering_parameter: np.ndarray        # (2, 2)
    characteristic_impedance: np.ndarray    # (n,) Ohm, per section
    propagation_constant: np.ndarray        # (n,) 1/m, per section (Im >= 0)
    reference_impedance: np.ndarray         # (2,) Ohm, ports 1 and 2


@dataclass
class CoaxStep:
    scattering_parameter: np.ndarray        # (2, 2), TEM modes, power waves on each side's Z0
    characteristic_impedance: np.ndarray    # (2,) Ohm
    cutoff_wavenumber: tuple                # (TM0n cutoffs of side 1, of side 2), rad/m


@dataclass
class RadialLine:
    input_impedance: complex                # Ohm, at r1 (V = -E_z d, I = 2 pi r1 H_phi outward)
    wave_impedance: complex                 # Ohm, the outgoing mode's V/I at r1 (the port mode impedance)
    scattering_parameter: complex           # S11 on the reference impedance


@dataclass
class TM0Fields:
    magnetic_field: np.ndarray              # (Q,) H_phi, A/m
    electric_field: np.ndarray              # (Q, 2) (E_r, E_z) cylindrical, V/m


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _medium(value, name):
    a = np.atleast_1d(np.asarray(value))
    if a.dtype.kind not in "iufc" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite numbers")
    a = a.astype(complex)
    if np.any(a.real <= 0) or np.any(a.imag < 0):
        raise ValueError(f"{name} must have Re > 0 and Im >= 0 (a passive medium in exp(-i omega t))")
    return a


def _lossless(value, name):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a) or not a > 0:
        raise ValueError(f"{name} must be a real scalar > 0 here (lossless)")
    return float(a)


def _radii(position, count):
    r = np.asarray(position)
    if r.shape != (count,) or r.dtype.kind not in "iuf" or not np.all(np.isfinite(r)):
        raise ValueError(f"position must be {count} finite real radii")
    r = r.astype(float)
    if not r[0] > 0:
        raise ValueError("position must start at a radius > 0")
    return tuple(r)


def _wavenumber(frequency, eps_r, mu_r):
    omega = 2 * np.pi * _real(frequency, "frequency")
    eps, mu = epsilon_0 * eps_r, mu_0 * mu_r
    return omega, omega * np.sqrt(mu * eps), np.sqrt(mu / eps)


# ---- T1, T2: TEM cascade ----------------------------------------------------------------------------------------

def _s_from_abcd(m, z1, z2):
    """Pseudo-wave S of a two-port from its ABCD matrix, references z1, z2 (equal complex or real)."""
    a, b, c, d = m[0, 0], m[0, 1], m[1, 0], m[1, 1]
    den = a * z2 + b + c * z1 * z2 + d * z1
    root = np.sqrt(z1 * z2)
    return np.array([[(a * z2 + b - c * z1 * z2 - d * z1) / den, 2 * (a * d - b * c) * root / den],
                     [2 * root / den, (-a * z2 + b - c * z1 * z2 + d * z1) / den]])


def coax_cascade(*, position, length, frequency, relative_permittivity=1.0, relative_permeability=1.0,
                 reference_impedance=None):
    """S of TEM coax sections (radii a, b) in series, references at both ends.

    length: one value per section (m); relative_permittivity, relative_permeability: one value or
    one per section, complex allowed (Im >= 0). reference_impedance: None for each end section's
    Z0 (a matched line then has S11 = 0, S21 = exp(i gamma L)), or one real value or a real pair.
    """
    refuse_text(position=position, length=length, frequency=frequency, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability, reference_impedance=reference_impedance)
    a, b = _radii(position, 2)
    if not b > a:
        raise ValueError("position must be (a, b) with 0 < a < b")
    lengths = np.atleast_1d(np.asarray(length))
    if lengths.ndim != 1 or lengths.dtype.kind not in "iuf" or not np.all(np.isfinite(lengths)) or np.any(lengths <= 0):
        raise ValueError("length must be one finite value > 0 per section")
    n = len(lengths)
    eps = np.broadcast_to(_medium(relative_permittivity, "relative_permittivity"), (n,)) \
        if np.size(relative_permittivity) == 1 else _medium(relative_permittivity, "relative_permittivity")
    mu = np.broadcast_to(_medium(relative_permeability, "relative_permeability"), (n,)) \
        if np.size(relative_permeability) == 1 else _medium(relative_permeability, "relative_permeability")
    if eps.shape != (n,) or mu.shape != (n,):
        raise ValueError("relative_permittivity and relative_permeability need one value or one per section")
    omega, k, eta = _wavenumber(frequency, eps, mu)
    z0 = eta * np.log(b / a) / (2 * np.pi)
    m = np.eye(2, dtype=complex)
    for zi, ti in zip(z0, k * lengths):
        m = m @ np.array([[np.cos(ti), -1j * zi * np.sin(ti)], [-1j * np.sin(ti) / zi, np.cos(ti)]])
    if reference_impedance is None:
        refs = np.array([z0[0], z0[-1]])
        if refs[0] != refs[1] and np.any(np.iscomplex(refs)):
            raise ValueError("lossy end sections of different Z0 need a real reference_impedance")
    else:
        r = np.atleast_1d(np.asarray(reference_impedance))
        if r.dtype.kind not in "iuf" or r.shape not in ((1,), (2,)) or not np.all(np.isfinite(r)) or np.any(r <= 0):
            raise ValueError("reference_impedance must be one real value > 0 or a pair")
        refs = np.broadcast_to(r.astype(float), (2,)).astype(complex)
    return CoaxCascade(_s_from_abcd(m, refs[0], refs[1]), z0, k, refs)


# ---- T3: TM0n modes and the step ------------------------------------------------------------------------------

def _cross0(x, a, b):
    return j0(x * a) * y0(x * b) - y0(x * a) * j0(x * b)


def _cutoffs(a, b, count):
    """The first ``count`` roots x of J0(xa)Y0(xb) - Y0(xa)J0(xb), bracketed by a fine scan."""
    if count == 0:
        return np.zeros(0)
    step = np.pi / (b - a) / 16
    roots, x = [], step / 4
    f0 = _cross0(x, a, b)
    while len(roots) < count:
        xn = x + step
        f1 = _cross0(xn, a, b)
        if np.sign(f1) != np.sign(f0):
            roots.append(brentq(_cross0, x, xn, args=(a, b), xtol=1e-15 * xn, rtol=1e-15))
        x, f0 = xn, f1
    return np.array(roots)


def tm0_cutoff_wavenumbers(*, position, terms):
    """The first ``terms`` TM0n cutoff wavenumbers (rad/m) of a coax with radii (a, b), ascending."""
    refuse_text(position=position)
    a, b = _radii(position, 2)
    if not b > a:
        raise ValueError("position must be (a, b) with 0 < a < b")
    if not isinstance(terms, (int, np.integer)) or terms < 1:
        raise ValueError("terms must be an integer >= 1")
    return _cutoffs(a, b, int(terms))


def _c(order, x, kc, a):
    """C_order(x) = J_order(x) Y0(kc a) - Y_order(x) J0(kc a): the radial functions of a TM0n mode."""
    return jv(order, x) * y0(kc * a) - yv(order, x) * j0(kc * a)


def _overlap(a, b1, kc1, kc2):
    """P[m, n] = integral_a^b1 e2_m e1_n r dr of the E_r profiles (TEM 1/r first, then C1(kc r))."""
    n1, n2 = len(kc1) + 1, len(kc2) + 1
    p = np.zeros((n2, n1))
    p[0, 0] = np.log(b1 / a)
    # TEM of side 1 (1/r) against TM of side 2: integral_a^b1 C1(beta r) dr = -C0(beta b1)/beta
    p[1:, 0] = -_c(0, kc2 * b1, kc2, a) / kc2
    # TM of side 1 against TEM of side 2: -C0(alpha b1)/alpha = 0 (side 1's wall)
    # TM-TM (Lommel): b1 [beta C1(alpha b1) C0(beta b1) - alpha C0(alpha b1) C1(beta b1)] / (alpha^2 - beta^2)
    al, be = kc1[None, :], kc2[:, None]
    p[1:, 1:] = b1 * be * _c(1, al * b1, al, a) * _c(0, be * b1, be, a) / (al ** 2 - be ** 2)
    return p


def _norms(a, b, kc):
    """integral_a^b e_n^2 r dr: ln(b/a) for TEM, (b^2 C1(kc b)^2 - a^2 C1(kc a)^2)/2 for TM0n."""
    tm = (b ** 2 * _c(1, kc * b, kc, a) ** 2 - a ** 2 * _c(1, kc * a, kc, a) ** 2) / 2
    return np.concatenate([[np.log(b / a)], tm])


def _counts(a, b1, b2, terms):
    if not isinstance(terms, (int, np.integer)) or terms < 1:
        raise ValueError("terms must be an integer >= 1")
    return int(terms), int(np.ceil(terms * (b2 - a) / (b1 - a)))


def coax_step(*, position, frequency, terms, length=None, relative_permittivity=1.0, relative_permeability=1.0):
    """S (2 x 2) of the TEM modes at a step of the outer radius, by TM0n mode matching.

    position: (a, b1, b2), the inner radius and the outer radii of port 1 and port 2 (b1 != b2, both
    > a); the step face between b1 and b2 is PEC. terms: TM0n modes kept on the narrower side; the
    wider side keeps ceil(terms (b_wide - a)/(b_narrow - a)) (the edge-condition ratio). Lossless
    real material; both lines must be below their first TM0n cutoff. Power waves on each side's Z0.
    length: None for reference planes at the step, or (L1, L2), the distances (m) from the step to
    the port-1 and port-2 planes: S11 e^{2ikL1}, S22 e^{2ikL2}, S21 = S12 e^{ik(L1+L2)} (evanescent
    modes ignored there, so the planes should be a few gaps away from the step).
    """
    refuse_text(position=position, frequency=frequency, length=length, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability)
    a, b1, b2 = _radii(position, 3)
    if not (b1 > a and b2 > a and b1 != b2):
        raise ValueError("position must be (a, b1, b2) with b1, b2 > a and b1 != b2")
    eps_r = _lossless(relative_permittivity, "relative_permittivity")
    mu_r = _lossless(relative_permeability, "relative_permeability")
    omega, k, eta = _wavenumber(frequency, eps_r, mu_r)
    k = float(k.real)
    flip = b1 > b2
    bn, bw = (b2, b1) if flip else (b1, b2)
    n1, n2 = _counts(a, bn, bw, terms)
    kc1, kc2 = _cutoffs(a, bn, n1), _cutoffs(a, bw, n2)
    if k >= min(kc1[0], kc2[0]):
        raise ValueError("the frequency is at or above the first TM0n cutoff of a port")
    eps = epsilon_0 * eps_r

    def admittance(kc):
        beta = np.concatenate([[k], 1j * np.sqrt(kc ** 2 - k ** 2)])   # evanescent: exp(i beta z) decays
        return omega * eps / beta

    y1, y2 = admittance(kc1), admittance(kc2)
    p = _overlap(a, bn, kc1, kc2)
    nn1, nn2 = _norms(a, bn, kc1), _norms(a, bw, kc2)
    m = p.T @ ((y2 / nn2)[:, None] * p)
    d = np.diag(nn1 * y1)
    lhs = d + m
    e0 = np.zeros(len(nn1))
    e0[0] = 1.0
    # incidence from the narrow side: (D + M) r = (D - M) e0, transmitted c = N2^-1 P (e0 + r)
    r = np.linalg.solve(lhs, (d - m) @ e0)
    c = (p @ (e0 + r)) / nn2
    # incidence from the wide side (unit TEM d0): (D + M) t = 2 P^T Y2 d0, reflected = N2^-1 P t - d0
    d0 = np.zeros(len(nn2))
    d0[0] = 1.0
    t = np.linalg.solve(lhs, 2 * p.T @ (y2 * d0))
    back = (p @ t) / nn2 - d0
    w1, w2 = np.sqrt(y1[0].real * nn1[0]), np.sqrt(y2[0].real * nn2[0])
    s = np.array([[r[0], t[0] * w1 / w2], [c[0] * w2 / w1, back[0]]])
    z0 = eta.real * np.log(np.array([bn, bw]) / a) / (2 * np.pi)
    cuts = (kc1, kc2)
    if flip:
        s, z0, cuts = s[::-1, ::-1], z0[::-1], cuts[::-1]
    if length is not None:
        l1, l2 = pair(length, "length")
        l1, l2 = _real(l1, "length[0]", positive=False), _real(l2, "length[1]", positive=False)
        if l1 < 0 or l2 < 0:
            raise ValueError("length must be two distances >= 0")
        ph = np.exp(1j * k * np.array([l1, l2]))
        s = s * np.outer(ph, ph)
    return CoaxStep(s, z0, cuts)


def coax_step_capacitance(*, position, terms, relative_permittivity=1.0):
    """Static shunt capacitance (F) of the step (a, b1, b2) at the step plane, from Laplace's equation.

    The inner conductor is at 1 V, the outer conductor and the step face at 0; each side's potential
    is its TEM potential plus sum c_n R_n(r) exp(-kc_n |z|) with R_n = J0(kc r)Y0(kc a) - Y0(kc r)J0(kc a).
    Matching the potential (projected on the wide side's R_m over a..b_wide) and its z-derivative (on
    the narrow side's R_n over the aperture) gives the c_n; C is the excess charge on the inner conductor.
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    a, b1, b2 = _radii(position, 3)
    if not (b1 > a and b2 > a and b1 != b2):
        raise ValueError("position must be (a, b1, b2) with b1, b2 > a and b1 != b2")
    eps = epsilon_0 * _lossless(relative_permittivity, "relative_permittivity")
    bn, bw = sorted((b1, b2))
    n1, n2 = _counts(a, bn, bw, terms)
    k1, k2 = _cutoffs(a, bn, n1), _cutoffs(a, bw, n2)
    r0 = lambda x, kc: _c(0, x, kc, a)                       # R_n(r) = r0(kc r, kc)
    dr = lambda r, kc: -kc * _c(1, kc * r, kc, a)            # R_n'(r)
    n_w = (bw ** 2 * _c(1, k2 * bw, k2, a) ** 2 - a ** 2 * _c(1, k2 * a, k2, a) ** 2) / 2
    n_n = (bn ** 2 * _c(1, k1 * bn, k1, a) ** 2 - a ** 2 * _c(1, k1 * a, k1, a) ** 2) / 2
    al, be = k1[:, None], k2[None, :]
    # Q[n, m] = integral_a^bn R1_n R2_m r dr = bn alpha C1(alpha bn) R2_m(bn) / (alpha^2 - beta^2)
    q = bn * al * _c(1, al * bn, al, a) * r0(be * bn, be) / (al ** 2 - be ** 2)
    # integral_a^c ln(c'/r) R r dr = -(1/kc^2) [ln(c'/r) r R' |_a^c + R(c) - R(a)]
    tem_n = -(1 / k2 ** 2) * (-np.log(bn / a) * a * dr(a, k2) + r0(k2 * bn, k2)) / np.log(bn / a)
    tem_w = -(1 / k2 ** 2) * (-np.log(bw / a) * a * dr(a, k2)) / np.log(bw / a)
    # potential: n_w c2 = tem_n - tem_w + Q^T c1 ; slope: k1 n_n c1 = -Q (k2 c2)
    # => c1 = -(1/(k1 n_n)) Q diag(k2/n_w) (tem_n - tem_w + Q^T c1)
    g = q @ ((k2 / n_w)[:, None] * q.T)
    lhs = np.diag(k1 * n_n) + g
    c1 = np.linalg.solve(lhs, -q @ (k2 / n_w * (tem_n - tem_w)))
    c2 = (tem_n - tem_w + q.T @ c1) / n_w
    charge = -2 * np.pi * a * eps * (np.sum(c1 * dr(a, k1) / k1) + np.sum(c2 * dr(a, k2) / k2))
    return float(charge)


# ---- T4: radial line ----------------------------------------------------------------------------------------------

def radial_line(*, position, thickness, frequency, kind="matched", relative_permittivity=1.0,
                relative_permeability=1.0, reference_impedance=None):
    """Input impedance (Ohm) at r1 of a radial parallel-plate line, plates ``thickness`` d apart.

    position: (r1, R). kind "matched": outgoing wave only (Z_in = the mode impedance, S11 = 0);
    kind "short": PEC at r = R. V = -E_z d and I = 2 pi r1 H_phi (outward), so for the outgoing wave
    Z = -i eta d H0^(1)(k r1) / (2 pi r1 H1^(1)(k r1)) and for the short
    Z = -i eta d [J0(kr1)Y0(kR) - Y0(kr1)J0(kR)] / (2 pi r1 [J1(kr1)Y0(kR) - Y1(kr1)J0(kR)]).
    S11 is referenced to the mode impedance, or to a real ``reference_impedance``. kd must be < pi.
    """
    refuse_text(position=position, thickness=thickness, frequency=frequency, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability, reference_impedance=reference_impedance)
    r1, big_r = _radii(position, 2)
    if not big_r > r1:
        raise ValueError("position must be (r1, R) with 0 < r1 < R")
    d = _real(thickness, "thickness")
    eps_r = _medium(relative_permittivity, "relative_permittivity")[0]
    mu_r = _medium(relative_permeability, "relative_permeability")[0]
    omega, k, eta = _wavenumber(frequency, eps_r, mu_r)
    if abs(k) * d >= np.pi:
        raise ValueError("k d >= pi: a higher parallel-plate mode propagates")
    scale = -1j * eta * d / (2 * np.pi * r1)
    mode = scale * hankel1(0, k * r1) / hankel1(1, k * r1)
    if kind == "matched":
        z_in = mode
    elif kind == "short":
        num = jv(0, k * r1) * yv(0, k * big_r) - yv(0, k * r1) * jv(0, k * big_r)
        den = jv(1, k * r1) * yv(0, k * big_r) - yv(1, k * r1) * jv(0, k * big_r)
        z_in = scale * num / den
    else:
        raise ValueError('kind must be "matched" or "short"')
    if reference_impedance is None:
        z_ref = mode
    else:
        z_ref = _real(reference_impedance, "reference_impedance")
    return RadialLine(complex(z_in), complex(mode), complex((z_in - z_ref) / (z_in + z_ref)))


def _cyl_points(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be finite real (Q,2) (r, z) coordinates in metres")
    p = p.astype(float)
    if np.any(p[:, 0] < 0):
        raise ValueError("points are (r, z) with r >= 0")
    return p


def radial_outgoing_fields(points, *, frequency, relative_permittivity=1.0, relative_permeability=1.0):
    """The outgoing radial TEM wave: E_z = H0^(1)(k r) V/m, H_phi = -(i/eta) H1^(1)(k r), E_r = 0 (r > 0)."""
    refuse_text(frequency=frequency, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability)
    p = _cyl_points(points)
    if np.any(p[:, 0] == 0):
        raise ValueError("the radial wave is singular on the axis (r > 0 needed)")
    eps_r = _medium(relative_permittivity, "relative_permittivity")[0]
    mu_r = _medium(relative_permeability, "relative_permeability")[0]
    omega, k, eta = _wavenumber(frequency, eps_r, mu_r)
    kr = k * p[:, 0]
    e = np.column_stack([np.zeros(len(p), complex), hankel1(0, kr)])
    return TM0Fields(-1j / eta * hankel1(1, kr), e)


# ---- T6: spherical TM_l0 multipoles -----------------------------------------------------------------------------

def _degree(l):
    if not isinstance(l, (int, np.integer)) or l < 1:
        raise ValueError("l must be an integer >= 1")
    return int(l)


def _h(l, x, derivative=False):
    return spherical_jn(l, x, derivative) + 1j * spherical_yn(l, x, derivative)


def tm_multipole_fields(points, *, l, frequency, relative_permittivity=1.0, relative_permeability=1.0):
    """TM_l0 multipole at (r, z) cylindrical points: H_phi = h_l^(1)(k rho) P_l^1(cos theta) A/m.

    rho = sqrt(r^2 + z^2), cos theta = z / rho, P_l^1 with the Condon-Shortley phase (scipy lpmv).
    E = (i/(omega eps)) curl H: E_rho = -(i/(omega eps)) l(l+1) P_l(cos theta) h_l / rho,
    E_theta = -(i/(omega eps rho)) [h_l + k rho h_l'] P_l^1; returned as cylindrical (E_r, E_z).
    Real material only (k real). Odd l gives E_rho = 0 on z = 0 (a PEC plane).
    """
    refuse_text(frequency=frequency, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability)
    p = _cyl_points(points)
    n = _degree(l)
    eps_r = _lossless(relative_permittivity, "relative_permittivity")
    mu_r = _lossless(relative_permeability, "relative_permeability")
    omega, k, _ = _wavenumber(frequency, eps_r, mu_r)
    k = float(k.real)
    rho = np.hypot(p[:, 0], p[:, 1])
    if np.any(rho == 0):
        raise ValueError("the multipole is singular at the origin")
    ct, st = p[:, 1] / rho, p[:, 0] / rho
    x = k * rho
    h, dh = _h(n, x), _h(n, x, True)
    pl1 = lpmv(1, n, ct)
    pl = lpmv(0, n, ct)
    coef = 1j / (omega * epsilon_0 * eps_r)
    e_rho = -coef * n * (n + 1) * pl * h / rho
    e_th = -coef * (h + x * dh) * pl1 / rho
    e = np.column_stack([e_rho * st + e_th * ct, e_rho * ct - e_th * st])
    return TM0Fields(h * pl1, e)


def tm_multipole_radiated_power(*, l, frequency, kind="full", relative_permittivity=1.0, relative_permeability=1.0):
    """Time-averaged power (W) radiated by the unit TM_l0 multipole of ``tm_multipole_fields``.

    P = (1/2) eta integral |H|^2 r^2 dOmega at infinity = pi eta / k^2 * 2 l (l+1) / (2l+1) in full space;
    kind="half" gives half of it (z > 0, the PEC-plane half space).
    """
    refuse_text(frequency=frequency, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability)
    n = _degree(l)
    eps_r = _lossless(relative_permittivity, "relative_permittivity")
    mu_r = _lossless(relative_permeability, "relative_permeability")
    omega, k, eta = _wavenumber(frequency, eps_r, mu_r)
    full = np.pi * eta.real / k.real ** 2 * 2 * n * (n + 1) / (2 * n + 1)
    if kind == "full":
        return float(full)
    if kind == "half":
        return float(full / 2)
    raise ValueError('kind must be "full" or "half"')


def tm_multipole_wave_impedance(*, l, radius, frequency, relative_permittivity=1.0, relative_permeability=1.0):
    """The spherical DtN E_theta / H_phi (Ohm) of the outgoing TM_l0 wave on the sphere of ``radius``.

    Z_l = -(i/(omega eps radius)) [1 + k radius h_l'(k radius) / h_l(k radius)].
    """
    refuse_text(radius=radius, frequency=frequency, relative_permittivity=relative_permittivity,
                relative_permeability=relative_permeability)
    n = _degree(l)
    rad = _real(radius, "radius")
    eps_r = _lossless(relative_permittivity, "relative_permittivity")
    mu_r = _lossless(relative_permeability, "relative_permeability")
    omega, k, _ = _wavenumber(frequency, eps_r, mu_r)
    x = float(k.real) * rad
    return complex(-1j / (omega * epsilon_0 * eps_r * rad) * (1 + x * _h(n, x, True) / _h(n, x)))
