# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A plug flow over a thin wall after an inlet temperature step: the Laplace-transform solution.

The model. A fluid layer 0 <= y <= H_f moves along x with a uniform (plug) velocity U, over a solid wall of
thickness H_s, with an insulated back and an insulated fluid top. Conduction across the fluid layer is resolved,
axial conduction is neglected in both, and the wall is lumped across its thickness (one temperature per x). At
t = 0 everything is at 0 and the inlet x = 0 is stepped to 1:

    fluid:  dT/dt + U dT/dx = alpha_f d2T/dy2,   dT/dy = 0 at y = H_f,   T(0, y, t > 0) = 1,
    wall:   rho_c_s H_s dT_w/dt = k_f dT/dy at y = 0,   T(x, 0, t) = T_w(x, t),

with alpha_f = k_f / rho_c_f. In the variables y* = y / H_f, x* = x / (H_f Pe) with Pe = U H_f / alpha_f, and
t* = t alpha_f / H_f^2, the fluid equation reads dT/dt* + dT/dx* = d2T/dy*2. The wall equation reads
beta dT_w/dt* = dT/dy* at y* = 0, with the heat capacity ratio beta = rho_c_s H_s / (rho_c_f H_f). The solution
depends on beta alone.

Derivation (step by step).
1. Laplace transform in t* (variable s) and in x* (variable p). The initial state is 0, and the inlet transforms
   to 1/s:
       d2T/dy2 - (s + p) T = -1/s,   dT/dy(1) = 0,   beta s T(0) = dT/dy(0).
   s and p enter the fluid equation only as q = s + p.
2. With m = sqrt(q), T = 1/(s q) + A cosh(m (1 - y)). The wall condition gives
   A = -(beta / q) / (beta s cosh m + m sinh m). The bulk (the mean over y; the flow is plug flow) is
       G(s, q) = 1/(s q) - (beta / q) sinh m / (m (beta s cosh m + m sinh m)).
3. Delay form. With q = s + p, exp(s t* + p x*) = exp(s (t* - x*)) exp(q x*). The double inversion is therefore an
   inversion in s at the delay time t' = t* - x* (0 before the front arrives) and an inversion in q at "time" x*.
4. For fixed q, G is a rational function of s with simple poles at s = 0 and s = -m tanh(m) / beta. Inverting in
   s exactly:
       K(q, t') = (1/q) [1 - (tanh m / m) exp(-(m tanh m / beta) t')].
   tanh(m)/m and m tanh(m) are even in m, so K is single-valued in q. As q -> 0, K -> 1/3 + t'/beta, so q = 0 is
   regular. The other singularities lie where cosh m = 0, at q_n = -((n + 1/2) pi)^2 on the negative real axis.
5. The bulk temperature at the station x* after the delay t' = t* - x* is the one remaining numerical inversion:
       T_b(x*, t*) = L_q^{-1}[K(., t*-x*)](x*)  for t* > x*,   0 for t* < x*.
   Two methods are offered:
   - the fixed Talbot contour (Abate and Valko 2004), whose contour encloses the negative real axis;
   - de Hoog, Knight and Stokes (1982), a Fourier series on a Bromwich line Re q = gamma > 0 accelerated by a
     continued fraction (quotient-difference algorithm).
   Both are written here from their published descriptions.

Checks of this formula in the tests:
- beta -> 0 gives the unit step at t* = x*;
- t' -> infinity gives 1;
- the two inversions agree to 1e-8;
- an independent finite-volume run of the same model agrees to 1e-4 and converges at its order. It works in the
  characteristic variables (x*, t'), with Crank-Nicolson across the fluid and along x* and a lumped wall.

The jump at the front: the first fluid to arrive has met only cold wall, so T_b jumps at t* = x* from 0 to
T_b(x*, x*+), which is L_q^{-1}[(1 - tanh m / m) / q](x*).

The form is the plug-flow conjugate problem of Sucec (1975) and of the Anzelius-Schumann regenerator, with
resolved conduction across the fluid; those sources are cited as forms to compare with and were not used to
derive or check this code.

SI: m, m/s, W/(m K), J/(m^3 K), s, K; keyword-only registry names; a str for a quantity raises TypeError.
"""
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["PlugFlowWall", "PlugFlowWallValidity"]


def _fixed_talbot(transform, time, terms=24):
    """f(time) from its Laplace transform by the fixed Talbot contour (Abate and Valko 2004), time > 0.

    ``transform`` takes a complex array of points and returns F there."""
    time = float(time)
    if not time > 0:
        raise ValueError("time must be > 0")
    M = int(terms)
    r = 2.0 * M / (5.0 * time)
    theta = np.arange(1, M) * np.pi / M
    cot = 1.0 / np.tan(theta)
    s = r * theta * (cot + 1j)
    sigma = theta + (theta * cot - 1.0) * cot
    with np.errstate(over="ignore", invalid="ignore"):
        values = transform(np.concatenate([[r + 0j], s]))
    if not np.all(np.isfinite(values)):
        raise ValueError("the transform is not finite on the Talbot contour; use de_hoog")
    total = 0.5 * values[0].real * np.exp(r * time)
    total += np.sum((np.exp(time * s) * values[1:] * (1.0 + 1j * sigma)).real)
    return float(r / M * total)


def _de_hoog(transform, time, terms=20, tolerance=1e-13, period_factor=2.0):
    """f(time) by de Hoog, Knight and Stokes (1982): the Bromwich line Re s = gamma, period 2 T with
    T = period_factor * time, 2 M + 1 terms of the Fourier series, accelerated by the continued fraction of the
    quotient-difference algorithm, with their improved remainder. Singularities of F must lie at Re s <= 0."""
    time = float(time)
    if not time > 0:
        raise ValueError("time must be > 0")
    M = int(terms)
    T = period_factor * time
    gamma = -np.log(tolerance) / (2.0 * T)
    k = np.arange(2 * M + 1)
    with np.errstate(over="ignore", invalid="ignore"):
        a = np.asarray(transform(gamma + 1j * k * np.pi / T), dtype=complex)
    if not np.all(np.isfinite(a)):
        raise ValueError("the transform is not finite on the Bromwich line")
    a[0] = 0.5 * a[0]
    # quotient-difference table
    e = np.zeros((M + 1, 2 * M + 1), dtype=complex)
    q = np.zeros((M + 1, 2 * M + 1), dtype=complex)
    q[1, :2 * M] = a[1:2 * M + 1] / a[:2 * M]
    for r in range(1, M + 1):
        n = 2 * (M - r) + 1
        e[r, :n] = q[r, 1:n + 1] - q[r, :n] + e[r - 1, 1:n + 1]
        if r < M:
            n2 = n - 1
            q[r + 1, :n2] = q[r, 1:n2 + 1] * e[r, 1:n2 + 1] / e[r, :n2]
    d = np.zeros(2 * M + 1, dtype=complex)
    d[0] = a[0]
    for r in range(1, M + 1):
        d[2 * r - 1] = -q[r, 0]
        d[2 * r] = -e[r, 0]
    z = np.exp(1j * np.pi * time / T)
    A_prev, A = 0.0 + 0j, d[0]
    B_prev, B = 1.0 + 0j, 1.0 + 0j
    for n in range(1, 2 * M):
        A_prev, A = A, A + d[n] * z * A_prev
        B_prev, B = B, B + d[n] * z * B_prev
    # the last step with the improved remainder
    h = 0.5 * (1.0 + (d[2 * M - 1] - d[2 * M]) * z)
    R = -h * (1.0 - np.sqrt(1.0 + d[2 * M] * z / h ** 2))
    A = A + R * A_prev
    B = B + R * B_prev
    return float(np.exp(gamma * time) / T * (A / B).real)


@dataclass(frozen=True)
class PlugFlowWallValidity:
    """The model's validity numbers: peclet_number Pe = U H_f / alpha_f, wall_biot_number
    (k_f / H_f) / (k_s / H_s), wall_axial_peclet_number U H_f / alpha_s, axial_wall_conduction
    (k_s H_s H_f) / (k_f x^2) at the station, heat_capacity_ratio beta, and the outlet distance that the model
    needs, 10 H_f sqrt(Pe) downstream of the station (m)."""
    peclet_number: float
    wall_biot_number: float
    wall_axial_peclet_number: float
    axial_wall_conduction: float
    heat_capacity_ratio: float
    outlet_distance: float


@dataclass(frozen=True, kw_only=True)
class PlugFlowWall:
    """The plug-flow wall problem: thickness (H_f, H_s) m of the fluid layer and the wall, the plug velocity U
    m/s, thermal_conductivity (k_f, k_s) W/(m K) and volumetric_heat_capacity (rho_c_f, rho_c_s) J/(m^3 K)."""
    thickness: tuple
    velocity: float
    thermal_conductivity: tuple
    volumetric_heat_capacity: tuple

    def __post_init__(self):
        for name in ("thickness", "thermal_conductivity", "volumetric_heat_capacity"):
            refuse_text(**{name: getattr(self, name)})
            values = pair(getattr(self, name), name)
            if not all(v > 0 for v in values):
                raise ValueError(f"{name} must be a pair of values > 0")
            object.__setattr__(self, name, tuple(float(v) for v in values))
        refuse_text(velocity=self.velocity)
        u = np.asarray(self.velocity)
        if u.shape != () or u.dtype.kind not in "iuf" or not np.isfinite(u) or not u > 0:
            raise ValueError("velocity must be a finite real scalar > 0")
        object.__setattr__(self, "velocity", float(u))

    # -- scales
    @property
    def _alpha(self):
        return self.thermal_conductivity[0] / self.volumetric_heat_capacity[0]

    @property
    def heat_capacity_ratio(self):
        (h_f, h_s), (c_f, c_s) = self.thickness, self.volumetric_heat_capacity
        return c_s * h_s / (c_f * h_f)

    def validity(self, *, position):
        """The model's validity numbers at the station ``position`` (m from the inlet)."""
        refuse_text(position=position)
        x = float(position)
        (h_f, h_s), (k_f, k_s), (c_f, c_s) = self.thickness, self.thermal_conductivity, self.volumetric_heat_capacity
        pe = self.velocity * h_f / self._alpha
        return PlugFlowWallValidity(
            peclet_number=pe, wall_biot_number=(k_f / h_f) / (k_s / h_s),
            wall_axial_peclet_number=self.velocity * h_f * c_s / k_s,
            axial_wall_conduction=k_s * h_s * h_f / (k_f * x ** 2), heat_capacity_ratio=self.heat_capacity_ratio,
            outlet_distance=10.0 * h_f * np.sqrt(pe))

    def _kernel(self, delay):
        beta = self.heat_capacity_ratio

        def K(q):
            q = np.asarray(q, dtype=complex)
            m = np.sqrt(q)
            th = np.tanh(m)
            small = np.abs(q) < 1e-6
            ratio = np.where(small, 1.0 - q / 3.0, th / np.where(small, 1.0, m))
            rate = np.where(small, q * (1.0 - q / 3.0), m * th)
            # (1 - ratio e^{-rate t'/beta}) / q, with its q -> 0 limit 1/3 + t'/beta
            out = (1.0 - ratio * np.exp(-rate * delay / beta)) / np.where(small, 1.0, q)
            return np.where(small, 1.0 / 3.0 + delay / beta, out)
        return K

    def _bulk(self, station, delay, method="talbot", terms=None):
        """T_b at x* = ``station`` (> 0) after the delay t' = t* - x* (>= 0), in the variables of the docstring."""
        if delay < 0:
            return 0.0
        K = self._kernel(float(delay))
        if method == "talbot":
            return _fixed_talbot(K, station, terms or 24)
        if method == "de_hoog":
            return _de_hoog(K, station, terms or 20)
        raise ValueError('method must be "talbot" or "de_hoog"')

    def bulk_temperature(self, *, position, time, temperature_difference, method="talbot"):
        """The bulk (mean) fluid temperature rise at ``position`` (m, > 0) at the times ``time`` (s), for an inlet
        step of ``temperature_difference`` (K) at t = 0; 0 before the front arrives at t = position / U."""
        for name, value in (("position", position), ("time", time),
                            ("temperature_difference", temperature_difference)):
            refuse_text(**{name: value})
        x = float(position)
        if not x > 0:
            raise ValueError("position must be > 0")
        times = np.atleast_1d(np.asarray(time, dtype=float))
        h_f = self.thickness[0]
        pe = self.velocity * h_f / self._alpha
        station = x / (h_f * pe)
        out = np.array([self._bulk(station, t * self._alpha / h_f ** 2 - station, method)
                        if t * self.velocity > x else 0.0 for t in times])
        out = float(temperature_difference) * out
        return out if np.ndim(time) else float(out[0])
