# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form steady incompressible Stokes flows: channel (Couette-Poiseuille), pipe (Hagen-Poiseuille),
between rotating cylinders (Taylor-Couette), and Kovasznay's flow.

Equations: -mu Laplacian u + grad p = f, div u = 0 (no inertia), mu the ``dynamic_viscosity``.

Pressure constant: the pressure has zero mean over each case's stated domain (area mean; for the pipe and the
annulus weighted by the circumference, 2 pi r).

Wall shear stress: the tangential force per area the fluid exerts on a wall (the drag on the wall), along the
flow direction stated per case.

channel_flow    walls y = 0 (at rest) and y = h (``wall_velocity`` U along x), length L along x, dp/dx = -G
                (``pressure_gradient`` G):
                u = U y/h + G y (h - y)/(2 mu), v = 0, p = -G (x - L/2);
                flow per depth q = U h/2 + G h^3/(12 mu); along x on the walls
                tau(y = 0) = mu U/h + G h/2, tau(y = h) = -(mu U/h - G h/2).
pipe_flow       radius R, length L along z (points are (r, z)), dp/dz = -G:
                u_z = G (R^2 - r^2)/(4 mu), u_r = 0, p = -G (z - L/2); Q = pi G R^4/(8 mu); tau = G R/2 along z.
taylor_couette  cylinders r = a and r = b turning at Omega_1 and Omega_2 (counterclockwise positive):
                u_theta = A r + B/r, A = (Omega_2 b^2 - Omega_1 a^2)/(b^2 - a^2),
                B = (Omega_1 - Omega_2) a^2 b^2/(b^2 - a^2); the shear stress tau_r_theta = -2 mu B/r^2.
                The fluid's moment per metre on the inner cylinder is 4 pi mu a^2 b^2 (Omega_2 - Omega_1)/(b^2 - a^2)
                and on the outer one its negative. Stokes pressure: p = 0. With ``mass_density`` rho the Navier-Stokes
                pressure of the same flow is returned instead (report only): dp/dr = rho u_theta^2/r,
                p = rho (A^2 r^2/2 + 2 A B ln r - B^2/(2 r^2)) + const, zero mean over the annulus. The velocity is
                the same; only Navier-Stokes needs this centrifugal pressure.
kovasznay       length scale l, velocity scale U, Re = rho U l/mu, lambda = Re/2 - sqrt(Re^2/4 + 4 pi^2):
                u = U (1 - e^(lambda x/l) cos(2 pi y/l)), v = U (lambda/(2 pi)) e^(lambda x/l) sin(2 pi y/l),
                p = -(rho U^2/2) e^(2 lambda x/l) + const (zero mean over the box). It solves Navier-Stokes
                rho (u.grad) u = -grad p + mu Laplacian u; the returned ``body_force_density`` f = -rho (u.grad) u
                makes the same (u, p) an exact Stokes solution:
                f_x = -rho U^2 (lambda/l)(E^2 - E cos(2 pi y/l)), f_y = -rho U^2 (lambda/l)(lambda/(2 pi)) E sin(2 pi y/l),
                E = e^(lambda x/l).

All quantities SI, keyword-only registry names after ``points``; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["ChannelFlow", "PipeFlow", "TaylorCouetteFlow", "KovasznayFlow", "channel_flow", "pipe_flow",
           "taylor_couette", "kovasznay"]


@dataclass
class ChannelFlow:
    velocity: np.ndarray                    # (N, 2) m/s, (u, v)
    pressure: np.ndarray                    # (N,) Pa, zero mean over [0, L] x [0, h]
    volumetric_flow_rate_per_depth: float   # m^2/s along x
    wall_shear_stress: np.ndarray           # (2,) Pa along x on the walls y = 0 and y = h


@dataclass
class PipeFlow:
    velocity: np.ndarray                    # (N, 2) m/s, (u_r, u_z)
    pressure: np.ndarray                    # (N,) Pa, zero mean over the pipe
    volumetric_flow_rate: float             # m^3/s along z
    wall_shear_stress: float                # Pa along z


@dataclass
class TaylorCouetteFlow:
    velocity: np.ndarray                    # (N, 2) m/s, Cartesian (u_x, u_y)
    pressure: np.ndarray                    # (N,) Pa: 0 (Stokes) or the Navier-Stokes pressure if rho was given
    moment_per_depth: np.ndarray            # (2,) N m/m about z on the inner and on the outer cylinder


@dataclass
class KovasznayFlow:
    velocity: np.ndarray                    # (N, 2) m/s
    pressure: np.ndarray                    # (N,) Pa, zero mean over the box
    body_force_density: np.ndarray          # (N, 2) N/m^3, f = -rho (u.grad) u (Stokes form)


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _points(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be an (N, 2) array of finite coordinates")
    return p.astype(float)


def _inside(ok, what):
    if not np.all(ok):
        raise ValueError(f"points must lie in {what}")


# ---- flows ------------------------------------------------------------------------------------------------------

def channel_flow(points, *, dynamic_viscosity, pressure_gradient, wall_velocity, length) -> ChannelFlow:
    """Couette-Poiseuille flow between y = 0 (at rest) and y = h (moving at ``wall_velocity`` along x);
    ``length = (L, h)``; points (x, y) in [0, L] x [0, h]."""
    refuse_text(points=points, dynamic_viscosity=dynamic_viscosity, pressure_gradient=pressure_gradient,
                wall_velocity=wall_velocity, length=length)
    mu = _real(dynamic_viscosity, "dynamic_viscosity")
    g = _real(pressure_gradient, "pressure_gradient", positive=False)
    u0 = _real(wall_velocity, "wall_velocity", positive=False)
    L, h = (_real(v, "length") for v in pair(length, "length"))
    p = _points(points)
    x, y = p[:, 0], p[:, 1]
    _inside((x >= 0) & (x <= L) & (y >= 0) & (y <= h), "[0, L] x [0, h]")
    u = u0 * y / h + g * y * (h - y) / (2.0 * mu)
    vel = np.stack([u, np.zeros_like(u)], -1)
    pres = -g * (x - 0.5 * L)
    q = u0 * h / 2.0 + g * h ** 3 / (12.0 * mu)
    tau = np.array([mu * u0 / h + g * h / 2.0, -(mu * u0 / h - g * h / 2.0)])
    return ChannelFlow(vel, pres, q, tau)


def pipe_flow(points, *, dynamic_viscosity, pressure_gradient, radius, length) -> PipeFlow:
    """Hagen-Poiseuille flow in a pipe of ``radius`` R and ``length`` L along z; points (r, z) in [0, R] x [0, L]."""
    refuse_text(points=points, dynamic_viscosity=dynamic_viscosity, pressure_gradient=pressure_gradient,
                radius=radius, length=length)
    mu = _real(dynamic_viscosity, "dynamic_viscosity")
    g = _real(pressure_gradient, "pressure_gradient", positive=False)
    R = _real(radius, "radius")
    L = _real(length, "length")
    p = _points(points)
    r, z = p[:, 0], p[:, 1]
    _inside((r >= 0) & (r <= R) & (z >= 0) & (z <= L), "[0, R] x [0, L]")
    uz = g * (R * R - r * r) / (4.0 * mu)
    return PipeFlow(np.stack([np.zeros_like(uz), uz], -1), -g * (z - 0.5 * L), math.pi * g * R ** 4 / (8.0 * mu),
                    g * R / 2.0)


def taylor_couette(points, *, dynamic_viscosity, radius, angular_velocity, mass_density=None) -> TaylorCouetteFlow:
    """Flow between concentric cylinders ``radius = (a, b)`` turning at ``angular_velocity = (Omega_1, Omega_2)``;
    points (x, y) with a <= r <= b. With ``mass_density`` the pressure is the Navier-Stokes centrifugal pressure
    (report only); without it, the Stokes pressure 0."""
    refuse_text(points=points, dynamic_viscosity=dynamic_viscosity, radius=radius,
                angular_velocity=angular_velocity, mass_density=mass_density)
    mu = _real(dynamic_viscosity, "dynamic_viscosity")
    a, b = (_real(v, "radius") for v in pair(radius, "radius"))
    if not a < b:
        raise ValueError("radius must be (inner, outer) with inner < outer")
    w1, w2 = (_real(v, "angular_velocity", positive=False) for v in pair(angular_velocity, "angular_velocity"))
    rho = None if mass_density is None else _real(mass_density, "mass_density")
    p = _points(points)
    r = np.hypot(p[:, 0], p[:, 1])
    tol = 1e-12 * b
    _inside((r >= a - tol) & (r <= b + tol), "the annulus a <= r <= b")
    d = b * b - a * a
    A = (w2 * b * b - w1 * a * a) / d
    B = (w1 - w2) * a * a * b * b / d
    ut_over_r = A + B / (r * r)
    vel = np.stack([-ut_over_r * p[:, 1], ut_over_r * p[:, 0]], -1)
    m_in = 4.0 * math.pi * mu * a * a * b * b * (w2 - w1) / d
    if rho is None:
        pres = np.zeros_like(r)
    else:
        def f(s):
            return A * A * s * s / 2.0 + 2.0 * A * B * np.log(s) - B * B / (2.0 * s * s)
        # mean over the annulus with weight r: integral_a^b f r dr / ((b^2 - a^2)/2)
        integral = (A * A * (b ** 4 - a ** 4) / 8.0
                    + 2.0 * A * B * ((b * b * math.log(b) - a * a * math.log(a)) / 2.0 - d / 4.0)
                    - B * B / 2.0 * math.log(b / a))
        pres = rho * (f(r) - integral / (d / 2.0))
    return TaylorCouetteFlow(vel, pres, np.array([m_in, -m_in]))


def kovasznay(points, *, dynamic_viscosity, mass_density, characteristic_velocity, length, lower_corner_position,
              upper_corner_position) -> KovasznayFlow:
    """Kovasznay's flow with length scale ``length`` l and velocity scale ``characteristic_velocity`` U in the box
    [lower, upper] (points inside); the usual box is [-l/2, l] x [-l/2, 3l/2]."""
    refuse_text(points=points, dynamic_viscosity=dynamic_viscosity, mass_density=mass_density,
                characteristic_velocity=characteristic_velocity, length=length,
                lower_corner_position=lower_corner_position, upper_corner_position=upper_corner_position)
    mu = _real(dynamic_viscosity, "dynamic_viscosity")
    rho = _real(mass_density, "mass_density")
    U = _real(characteristic_velocity, "characteristic_velocity")
    ell = _real(length, "length")
    lo = [_real(v, "lower_corner_position", positive=False) for v in pair(lower_corner_position,
                                                                           "lower_corner_position")]
    hi = [_real(v, "upper_corner_position", positive=False) for v in pair(upper_corner_position,
                                                                           "upper_corner_position")]
    if not (lo[0] < hi[0] and lo[1] < hi[1]):
        raise ValueError("lower_corner_position must be below and left of upper_corner_position")
    p = _points(points)
    x, y = p[:, 0], p[:, 1]
    _inside((x >= lo[0]) & (x <= hi[0]) & (y >= lo[1]) & (y <= hi[1]), "the box")
    re = rho * U * ell / mu
    # the negative root of lambda^2 - Re lambda - 4 pi^2 = 0, written without cancellation at large Re
    lam = -4.0 * math.pi ** 2 / (re / 2.0 + math.sqrt(re * re / 4.0 + 4.0 * math.pi ** 2))
    k = 2.0 * math.pi / ell
    lm = lam / ell
    e = np.exp(lm * x)
    c, s = np.cos(k * y), np.sin(k * y)
    u = U * (1.0 - e * c)
    v = U * lam / (2.0 * math.pi) * e * s
    # zero mean over the box: e^(2 lm x) - mean = e^(2 lm x0) [expm1(2 lm (x - x0)) - g(2 lm (x1 - x0))],
    # g(z) = expm1(z)/z - 1, written without cancellation (lambda -> 0 at large Re)
    z = 2.0 * lm * (hi[0] - lo[0])
    if abs(z) < 1e-2:
        g = z / 2.0 * (1.0 + z / 3.0 * (1.0 + z / 4.0 * (1.0 + z / 5.0 * (1.0 + z / 6.0 * (1.0 + z / 7.0)))))
    else:
        g = math.expm1(z) / z - 1.0
    pres = -0.5 * rho * U * U * math.exp(2.0 * lm * lo[0]) * (np.expm1(2.0 * lm * (x - lo[0])) - g)
    fx = -rho * U * U * lm * (e * e - e * c)
    fy = -rho * U * U * lm * lam / (2.0 * math.pi) * e * s
    return KovasznayFlow(np.stack([u, v], -1), pres, np.stack([fx, fy], -1))
