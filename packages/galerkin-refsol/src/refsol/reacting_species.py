# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form references for diluted species with reactions; no FEM/solver imports.

All inputs are keyword-only SI numbers under registry names (concentrations in mol/m^3, lengths in m,
diffusion coefficients in m^2/s, velocities in m/s, times in s). ``first_order_rate_constant`` is the rate constant of a
first-order reaction, in 1/s. A str for a quantity raises TypeError.

- ``danckwerts_reactor``: steady axial-dispersion reactor with a first-order reaction and Danckwerts'
  closed-closed conditions, ``u c_in = u c(0) - D c'(0)`` and ``c'(L) = 0`` (Danckwerts 1953; Levenspiel,
  Chemical Reaction Engineering, 3rd ed., ch. 13).
- ``thiele_slab``, ``thiele_cylinder``: first-order reaction in a slab or an infinite cylinder held at a
  surface concentration; effectiveness factors ``tanh(phi)/phi`` and ``2 I1(phi) / (phi I0(phi))``
  (Thiele 1939; Aris 1975).
- ``linear_network_slab``: a slab ``0 <= x <= L`` with every species' concentration given at ``x = 0``
  and zero flux at ``x = L``, under first-order reactions between the species (any linear network, such
  as A -> B -> C or A <=> B), each species with its own diffusion coefficient. The solution is a sum of
  ``cosh`` modes, one per positive eigenvalue of ``diag(1/D) K``, plus a constant for a zero eigenvalue.
- ``fisher_kpp_front_speed``, ``fisher_kpp_front_position``: the speed and position of a pulled front of
  ``c_t = D c_xx + k c (1 - c/c_ref)`` from a step, to three terms,
  ``v = sqrt(D k) [2 - 3/(2 kt) + 3 sqrt(pi) / (2 (kt)^{3/2})]`` (Fisher 1937; Kolmogorov, Petrovsky and
  Piskunov 1937; Bramson 1983 for the second term; Ebert and van Saarloos 2000 for the third). Asymptotic
  in time, valid for ``k t >> 1``.
- ``taylor_aris_dispersion``: the effective axial dispersion of plane Poiseuille flow between two plates
  ``gap`` apart, ``D (1 + Pe^2/210)`` with ``Pe = U_mean gap / D`` (Taylor 1953; Aris 1956; Wooding 1960),
  valid after times ``>> gap^2 / D``.
- ``rotating_gaussian``: a Gaussian rotating rigidly about the origin while it diffuses; exact for
  ``c_t + u.grad c = D lap c`` with ``u = omega (-y, x)``.
- ``outflow_layer``: steady ``u c' = D c''`` on ``[0, L]`` with both end values prescribed; exact.
"""
from dataclasses import dataclass

import numpy as np
from scipy.special import i0e, i1e

from ._checks import pair, refuse_text

__all__ = ["DanckwertsReactor", "danckwerts_reactor", "ThieleSlab", "thiele_slab", "ThieleCylinder",
           "thiele_cylinder", "LinearNetworkSlab", "linear_network_slab", "fisher_kpp_front_speed",
           "fisher_kpp_front_position",
           "taylor_aris_dispersion", "RotatingGaussian", "rotating_gaussian", "outflow_layer"]


def _scalar(name, value, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and a <= 0:
        raise ValueError(f"{name} must be positive")
    return float(a)


def _along_x(advection_velocity):
    """The x component of a 2-vector velocity whose y component is zero."""
    u = np.asarray(advection_velocity, dtype=float)
    if u.shape != (2,) or not np.all(np.isfinite(u)) or u[1] != 0.0 or u[0] <= 0:
        raise ValueError("advection_velocity must be (u, 0) with u > 0: these references are one-dimensional "
                         "along x")
    return float(u[0])


def _x(points):
    return np.asarray(points, dtype=float)[..., 0]


@dataclass(frozen=True)
class DanckwertsReactor:
    """``c(x) = a e^{m1 (x - L)} + b e^{m2 x}`` (``m1 > 0 > m2``, so neither term overflows);
    ``exit_ratio`` is ``c(L) / c_in``."""
    length: float
    peclet_number: float
    damkohler_number: float
    exponents: tuple
    amplitudes: tuple

    def concentration(self, points):
        x = _x(points)
        (m1, m2), (a, b) = self.exponents, self.amplitudes
        return a * np.exp(m1 * (x - self.length)) + b * np.exp(m2 * x)

    @property
    def exit_ratio(self):
        """Levenspiel's closed form ``4q e^{Pe/2} / ((1+q)^2 e^{qPe/2} - (1-q)^2 e^{-qPe/2})``, evaluated with the
        growing exponential factored out, ``4q e^{(1-q)Pe/2} / ((1+q)^2 - (1-q)^2 e^{-q Pe})``, so a large Pe
        does not overflow."""
        pe, da = self.peclet_number, self.damkohler_number
        q = np.sqrt(1 + 4 * da / pe)
        return float(4 * q * np.exp((1 - q) * pe / 2) / ((1 + q) ** 2 - (1 - q) ** 2 * np.exp(-q * pe)))


def danckwerts_reactor(*, length, advection_velocity, diffusion_coefficient, first_order_rate_constant,
                       reference_concentration):
    """The reactor with inlet concentration ``reference_concentration`` at ``x = 0``.

    ``Pe = u L / D`` and ``Da = k L / u``; ``m1, m2 = u (1 +- q) / (2 D)`` with ``q = sqrt(1 + 4 Da / Pe)``.
    """
    refuse_text(length=length, advection_velocity=advection_velocity, diffusion_coefficient=diffusion_coefficient,
                first_order_rate_constant=first_order_rate_constant, reference_concentration=reference_concentration)
    L = _scalar("length", length)
    u = _along_x(advection_velocity)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    k = _scalar("first_order_rate_constant", first_order_rate_constant)
    c_in = _scalar("reference_concentration", reference_concentration, positive=False)
    pe, da = u * L / D, k * L / u
    q = np.sqrt(1 + 4 * da / pe)
    m1, m2 = u * (1 + q) / (2 * D), u * (1 - q) / (2 * D)
    # c = a e^{m1 (x - L)} + b e^{m2 x}: c'(L) = 0 and u c_in = u c(0) - D c'(0)
    matrix = np.array([[m1, m2 * np.exp(m2 * L)], [(u - D * m1) * np.exp(-m1 * L), u - D * m2]])
    a, b = np.linalg.solve(matrix, [0.0, u * c_in])
    return DanckwertsReactor(L, float(pe), float(da), (float(m1), float(m2)), (float(a), float(b)))


@dataclass(frozen=True)
class ThieleSlab:
    """Slab ``0 <= x <= thickness``, zero flux at ``x = 0``, the surface concentration at ``x = thickness``."""
    thickness: float
    thiele_modulus: float
    surface_concentration: float

    def concentration(self, points):
        s = _x(points) / self.thickness
        phi = self.thiele_modulus
        # cosh(phi s) / cosh(phi) with the growing exponential factored out (no overflow at large phi)
        return self.surface_concentration * np.exp(phi * (s - 1)) * (1 + np.exp(-2 * phi * s)) / (1 + np.exp(-2 * phi))

    @property
    def effectiveness_factor(self):
        phi = self.thiele_modulus
        return float(np.tanh(phi) / phi)


def thiele_slab(*, thickness, diffusion_coefficient, first_order_rate_constant, prescribed_concentration):
    """Thiele modulus ``phi = thickness sqrt(k / D)``; effectiveness factor ``tanh(phi) / phi``."""
    refuse_text(thickness=thickness, diffusion_coefficient=diffusion_coefficient, first_order_rate_constant=first_order_rate_constant,
                prescribed_concentration=prescribed_concentration)
    L = _scalar("thickness", thickness)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    k = _scalar("first_order_rate_constant", first_order_rate_constant)
    c = _scalar("prescribed_concentration", prescribed_concentration, positive=False)
    return ThieleSlab(L, float(L * np.sqrt(k / D)), c)


@dataclass(frozen=True)
class ThieleCylinder:
    """Infinite cylinder of ``radius`` with the surface concentration on its rim (a disk cross-section)."""
    radius: float
    thiele_modulus: float
    surface_concentration: float

    def concentration(self, points):
        p = np.asarray(points, dtype=float)
        rho = np.hypot(p[..., 0], p[..., 1]) / self.radius
        phi = self.thiele_modulus
        # I0(phi rho) / I0(phi) by the exponentially scaled i0e (no overflow at large phi)
        return self.surface_concentration * i0e(phi * rho) / i0e(phi) * np.exp(phi * (rho - 1))

    @property
    def effectiveness_factor(self):
        phi = self.thiele_modulus
        return float(2 * i1e(phi) / (phi * i0e(phi)))


def thiele_cylinder(*, radius, diffusion_coefficient, first_order_rate_constant, prescribed_concentration):
    """Thiele modulus ``phi = radius sqrt(k / D)``; effectiveness factor ``2 I1(phi) / (phi I0(phi))``."""
    refuse_text(radius=radius, diffusion_coefficient=diffusion_coefficient, first_order_rate_constant=first_order_rate_constant,
                prescribed_concentration=prescribed_concentration)
    R = _scalar("radius", radius)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    k = _scalar("first_order_rate_constant", first_order_rate_constant)
    c = _scalar("prescribed_concentration", prescribed_concentration, positive=False)
    return ThieleCylinder(R, float(R * np.sqrt(k / D)), c)


@dataclass(frozen=True)
class LinearNetworkSlab:
    """``c(x) = sum_m V[:, m] a_m f_m(x)``, ``f_m = cosh(sqrt(lambda_m) (L - x)) / cosh(sqrt(lambda_m) L)`` (1 at
    x = 0; evaluated with the growing exponential factored out) or 1 for ``lambda_m = 0``."""
    length: float
    eigenvalues: tuple
    modes: tuple
    amplitudes: tuple

    def concentration(self, points):
        """``(S, ...)``: one row per species, at the x coordinate of each point."""
        x = _x(points)
        out = np.zeros((len(self.modes),) + x.shape)
        for lam, vector, amplitude in zip(self.eigenvalues, np.asarray(self.modes).T, self.amplitudes):
            r = np.sqrt(lam)
            shape = (np.exp(-r * x) * (1 + np.exp(-2 * r * (self.length - x))) / (1 + np.exp(-2 * r * self.length))
                     if lam > 0 else np.ones_like(x))
            out += np.multiply.outer(np.asarray(vector) * amplitude, shape)
        return out


def linear_network_slab(*, length, diffusion_coefficient, first_order_rate_constant, prescribed_concentration):
    """Species ``i`` with ``diffusion_coefficient[i]``; ``first_order_rate_constant[i][j]`` (1/s) the first-order rate
    of the conversion of species ``i`` into species ``j`` (``i != j``; diagonal ignored);
    ``prescribed_concentration[i]`` at ``x = 0``; zero flux at ``x = length``.

    Each ``D_i c_i'' = sum_j (K_ij c_i - K_ji c_j)``. The closed form needs ``diag(1/D) K`` to have real
    eigenvalues ``lambda >= 0`` and independent eigenvectors. Not every network has them: a network that
    satisfies detailed balance is similar to a symmetric matrix and does, but a cycle such as A -> B -> C -> A
    with equal rates has complex eigenvalues, and A -> B -> C with ``k1/D_A = k2/D_B`` is defective (one
    repeated eigenvalue, one eigenvector). Those, and eigenvectors so close to dependent that the closed form
    would lose more than about 8 digits (condition number above 1e8), raise ``ValueError``.
    """
    refuse_text(length=length, diffusion_coefficient=diffusion_coefficient, first_order_rate_constant=first_order_rate_constant,
                prescribed_concentration=prescribed_concentration)
    L = _scalar("length", length)
    D = np.asarray(diffusion_coefficient, dtype=float)
    k = np.array(first_order_rate_constant, dtype=float)
    c0 = np.asarray(prescribed_concentration, dtype=float)
    n = D.size
    if D.ndim != 1 or n < 1 or k.shape != (n, n) or c0.shape != (n,):
        raise ValueError("diffusion_coefficient (S,), first_order_rate_constant (S, S) and prescribed_concentration (S,) "
                         "must agree")
    if np.any(D <= 0) or not np.all(np.isfinite(k)) or np.any(k - np.diag(np.diag(k)) < 0):
        raise ValueError("diffusion coefficients must be positive and rate constants nonnegative")
    k = k - np.diag(np.diag(k))
    K = np.diag(k.sum(axis=1)) - k.T
    w, V = np.linalg.eig(np.diag(1 / D) @ K)
    scale = max(1.0, float(np.max(np.abs(w.real))))
    if np.max(np.abs(w.imag)) > 1e-12 * scale or np.min(w.real) < -1e-12 * scale:
        raise ValueError("diag(1/D) K has complex or negative eigenvalues (a cycle without detailed balance?); "
                         "not a closed form here")
    if np.linalg.cond(V.real) > 1e8:
        raise ValueError("diag(1/D) K is defective or nearly so (eigenvector condition number "
                         f"{np.linalg.cond(V.real):.1e}); not a closed form here")
    w = np.where(np.abs(w.real) <= 1e-14 * np.max(np.abs(w.real)), 0.0, w.real)
    a = np.linalg.solve(V.real, c0)                                       # every mode is 1 at x = 0
    return LinearNetworkSlab(L, tuple(float(v) for v in w), tuple(map(tuple, V.real)), tuple(float(v) for v in a))


def fisher_kpp_front_speed(*, diffusion_coefficient, first_order_rate_constant, time):
    """``v(t) = sqrt(D k) [2 - 3/(2 kt) + 3 sqrt(pi) / (2 (kt)^{3/2})]`` in m/s: the pulled front's speed to
    three terms (Ebert and van Saarloos 2000), asymptotic for ``k t >> 1``."""
    refuse_text(diffusion_coefficient=diffusion_coefficient, first_order_rate_constant=first_order_rate_constant,
                time=time)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    k = _scalar("first_order_rate_constant", first_order_rate_constant)
    s = k * _scalar("time", time)
    return float(np.sqrt(D * k) * (2 - 1.5 / s + 1.5 * np.sqrt(np.pi) / s ** 1.5))


def fisher_kpp_front_position(*, diffusion_coefficient, first_order_rate_constant, time):
    """``X(t) = sqrt(D/k) [2 kt - (3/2) ln(kt) - 3 sqrt(pi) (kt)^{-1/2}]`` in m, up to a constant: the time
    integral of ``fisher_kpp_front_speed``. ``time`` may be an array; a least-squares slope of X over the
    measured output times is the reference for a measured front speed."""
    refuse_text(diffusion_coefficient=diffusion_coefficient, first_order_rate_constant=first_order_rate_constant,
                time=time)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    k = _scalar("first_order_rate_constant", first_order_rate_constant)
    t = np.asarray(time, dtype=float)
    if t.dtype.kind != "f" or not np.all(np.isfinite(t)) or np.any(t <= 0):
        raise ValueError("time must hold finite positive values")
    s = k * t
    return np.sqrt(D / k) * (2 * s - 1.5 * np.log(s) - 3 * np.sqrt(np.pi) / np.sqrt(s))


def taylor_aris_dispersion(*, gap, diffusion_coefficient, advection_velocity):
    """``D (1 + Pe^2 / 210)`` in m^2/s, ``Pe = U_mean gap / D``; ``advection_velocity = (U_mean, 0)``."""
    refuse_text(gap=gap, diffusion_coefficient=diffusion_coefficient, advection_velocity=advection_velocity)
    h = _scalar("gap", gap)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    U = _along_x(advection_velocity)
    return float(D * (1 + (U * h / D) ** 2 / 210))


@dataclass(frozen=True)
class RotatingGaussian:
    """``c = c0 s0^2 / (s0^2 + 2 D t) exp(-|x - X(t)|^2 / (2 (s0^2 + 2 D t)))``, ``X(t)`` rotated by ``omega t``."""
    angular_velocity: float
    diffusion_coefficient: float
    length: float
    position: tuple
    reference_concentration: float

    def centre(self, *, time):
        th = self.angular_velocity * time
        x0, y0 = self.position
        return np.array([np.cos(th) * x0 - np.sin(th) * y0, np.sin(th) * x0 + np.cos(th) * y0])

    def concentration(self, points, *, time):
        p = np.asarray(points, dtype=float)
        xc, yc = self.centre(time=time)
        s2 = self.length ** 2 + 2 * self.diffusion_coefficient * time
        return self.reference_concentration * self.length ** 2 / s2 * np.exp(
            -((p[..., 0] - xc) ** 2 + (p[..., 1] - yc) ** 2) / (2 * s2))


def rotating_gaussian(*, angular_velocity, diffusion_coefficient, length, position, reference_concentration):
    """``length`` is the initial standard deviation ``s0``, ``position`` the initial centre, and
    ``reference_concentration`` the initial peak; the velocity is ``angular_velocity (-y, x)``."""
    refuse_text(angular_velocity=angular_velocity, diffusion_coefficient=diffusion_coefficient, length=length,
                position=position, reference_concentration=reference_concentration)
    om = _scalar("angular_velocity", angular_velocity, positive=False)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    s0 = _scalar("length", length)
    x0 = pair(position, "position")
    c0 = _scalar("reference_concentration", reference_concentration)
    return RotatingGaussian(om, D, s0, (float(x0[0]), float(x0[1])), c0)


def outflow_layer(*, points, length, advection_velocity, diffusion_coefficient, prescribed_concentration):
    """``c(x) = c_0 + (c_L - c_0) (e^{Pe x/L} - 1) / (e^{Pe} - 1)``, ``Pe = u L / D``; evaluated without
    overflow as ``(e^{Pe (x/L - 1)} - e^{-Pe}) / (1 - e^{-Pe})``."""
    refuse_text(points=points, length=length, advection_velocity=advection_velocity,
                diffusion_coefficient=diffusion_coefficient, prescribed_concentration=prescribed_concentration)
    L = _scalar("length", length)
    u = _along_x(advection_velocity)
    D = _scalar("diffusion_coefficient", diffusion_coefficient)
    c0, cL = (float(v) for v in pair(prescribed_concentration, "prescribed_concentration"))
    pe = u * L / D
    s = _x(points) / L
    shape = (np.exp(pe * (s - 1)) - np.exp(-pe)) / (1 - np.exp(-pe))
    return c0 + (cL - c0) * shape
