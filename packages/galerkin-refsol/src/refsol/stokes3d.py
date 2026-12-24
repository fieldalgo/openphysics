# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form steady 3D Stokes flows: rectangular-duct and elliptic-pipe Poiseuille flow, and the Ethier-Steinman
Beltrami field used as a manufactured steady Stokes solution.

Equations: -mu Laplacian u + grad p = f, div u = 0; mu is the ``dynamic_viscosity``. Duct and pipe flows run along x
with the uniform ``pressure_gradient`` G = -dp/dx and no body force; their cross-section is centred at the origin.

rectangular_duct   section -Ly/2 <= y <= Ly/2, -Lz/2 <= z <= Lz/2 (``length = (Ly, Lz)``, full side lengths), no slip;
                   half-widths a = Ly/2, b = Lz/2. Series (Fourier in y), s_i = i pi/(2a), i odd:
                       u = (G/(2 mu)) (a^2 - y^2) - (16 a^2 G/(mu pi^3)) sum (-1)^((i-1)/2) cosh(s_i z)/cosh(s_i b)
                           cos(s_i y)/i^3
                   (the parabola is the closed-form sum of its own Fourier series, so every truncated sum satisfies
                   Laplacian u = -G/mu exactly), or the same with y and z exchanged; each point uses the expansion
                   whose terms decay faster, exp(-s_i (b - |z|)) against exp(-t_j (a - |y|)), t_j = j pi/(2b). Terms are
                   added until the tail bound min(2 e^{-s delta}/(1 - e^{-pi delta/a}), 1/(4 N^2)) x 16 a^2 G/(mu pi^3)
                   falls below 1e-15 G min(a, b)^2/mu (at most 2e6 terms; the bound reached is returned per point).
                   On the walls the velocity is exactly 0 (the series vanish term by term).
                   Flow rate Q = (4 b a^3 G/(3 mu)) [1 - (192 a/(pi^5 b)) sum tanh(s_i b)/i^5], the sum taken as
                   (31/32) zeta(5) - sum (1 - tanh(s_i b))/i^5 (exponential tail; bound returned), with a the smaller
                   half-width (Q is symmetric in a and b; the other way the bracket cancels).
rectangular_duct_wall_shear  drag per area of the fluid on the walls, along x. On z = +-b:
                       tau = G b - (8 b G/pi^2) sum_{j odd} cosh(t_j y)/cosh(t_j a)/j^2
                   (sum 1/j^2 = pi^2/8, so tau = 0 at the corners), on y = +-a the same with y and z exchanged; tail
                   bound min(2 e^{-t delta}/((N+2)^2 (1 - e^{-pi delta/b})), 1/(2N)) x 8 b G/pi^2. Corners are refused.
elliptic_pipe      section x^2/A^2 + y^2/B^2 <= 1 (``length = (2A, 2B)``, full axes):
                       u = (G/(2 mu)) A^2 B^2/(A^2 + B^2) (1 - x^2/A^2 - y^2/B^2),  Q = pi G A^3 B^3/(4 mu (A^2 + B^2)).
elliptic_pipe_wall_shear   tau = mu |grad u| = G A^2 B^2/(A^2 + B^2) sqrt(x^2/A^4 + y^2/B^4) on the wall.
beltrami_flow      the Ethier-Steinman field at t = 0 with a = pi/4, d = pi/2 in the coordinates x/l (``length`` l),
                   velocity scale U (``characteristic_velocity``):
                       u_x/U = -a [e^{a x} sin(a y + d z) + e^{a z} cos(a x + d y)], u_y, u_z cyclic (x -> y -> z),
                       p/(rho U^2) = -(a^2/2) [e^{2ax} + e^{2ay} + e^{2az} + 2 sin(ax + dy) cos(az + dx) e^{a(y+z)}
                                     + 2 sin(ay + dz) cos(ax + dy) e^{a(z+x)} + 2 sin(az + dx) cos(ay + dz) e^{a(x+y)}].
                   Originally an unsteady Navier-Stokes solution (decay e^{-nu d^2 t}): its convective term balances
                   the pressure, (u . grad) u = -grad p/rho. Used here as a steady Stokes solution with the body force
                   f = -mu Laplacian u + grad p = mu (d^2/l^2) u + grad p (a Beltrami field: Laplacian u = -(d/l)^2 u).

Sources (equation numbers not yet checked against the originals, so sections only): F. M. White, Viscous Fluid Flow,
3rd ed., McGraw-Hill (2006), section 3-3 (fully developed duct flow; rectangular and elliptical sections);
C. R. Ethier and D. A. Steinman, "Exact fully 3D Navier-Stokes solutions for benchmarking", Int. J. Numer. Methods
Fluids 19 (1994) 369-375. The series and closed forms were derived here directly (Fourier series in the section).
Verification note: the duct-series sentence of an earlier 3D Stokes cross-check definition had been seen before this
module was written; no solver code or test was read.

All quantities SI, keyword-only registry names after ``points``; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.special import zeta

from ._checks import pair, refuse_text

__all__ = ["RectangularDuctFlow", "WallShear", "EllipticPipeFlow", "BeltramiFlow", "rectangular_duct",
           "rectangular_duct_wall_shear", "elliptic_pipe", "elliptic_pipe_wall_shear", "beltrami_flow"]

TERM_LIMIT = 2_000_001
TARGET = 1e-15
A_ES, D_ES = math.pi / 4, math.pi / 2
ZETA5 = float(zeta(5.0))                     # Riemann zeta(5); the odd terms sum to 31/32 of it


@dataclass
class RectangularDuctFlow:
    velocity: np.ndarray                    # (N,) m/s along x
    volumetric_flow_rate: float             # m^3/s
    term_count: np.ndarray                  # (N,) largest odd index used per point
    truncation_bound: np.ndarray            # (N,) m/s, bound on the omitted terms
    flow_rate_truncation_bound: float       # m^3/s
    flow_rate_term_count: int


@dataclass
class WallShear:
    wall_shear_stress: np.ndarray           # (N,) Pa, drag of the fluid on the wall along x
    term_count: np.ndarray
    truncation_bound: np.ndarray            # (N,) Pa


@dataclass
class EllipticPipeFlow:
    velocity: np.ndarray                    # (N,) m/s along z of the section plane (flow direction)
    volumetric_flow_rate: float


@dataclass
class BeltramiFlow:
    velocity: np.ndarray                    # (N, 3) m/s
    pressure: np.ndarray                    # (N,) Pa
    body_force_density: np.ndarray          # (N, 3) N/m^3, f = -mu Laplacian u + grad p (Stokes form)


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if isinstance(value, bool) or a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _points(points, dim):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != dim or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError(f"points must be an (N, {dim}) array of finite coordinates")
    return p.astype(float)


def _common(length, pressure_gradient, dynamic_viscosity):
    mu = _real(dynamic_viscosity, "dynamic_viscosity")
    g = _real(pressure_gradient, "pressure_gradient", positive=False)
    la, lb = (_real(v, "length") for v in pair(length, "length"))
    return la / 2, lb / 2, g, mu


# ---- rectangular duct -------------------------------------------------------------------------------------------

def _cosh_ratio(k, x, half):
    """cosh(k x)/cosh(k half) for |x| <= half without overflow (k > 0)."""
    ax = abs(x)
    return np.exp(k * (ax - half)) * (1 + np.exp(-2 * k * ax)) / (1 + np.exp(-2 * k * half))


def _series_point(y, z, a, b, g, mu, scale):
    """Velocity at one point by the y-expansion (half-widths a in y, b in z); returns (u, N, bound)."""
    c = 16 * a * a * g / (mu * math.pi ** 3)
    delta = b - abs(z)
    step = math.pi / a                                # s_{i+2} - s_i
    target = TARGET * scale
    # smallest odd N with the tail bound below target
    n = 1
    while True:
        s_next = (n + 2) * math.pi / (2 * a)
        alg = abs(c) / (4 * n * n)
        expo = abs(c) * 2 * math.exp(-s_next * delta) / ((n + 2) ** 3 * (1 - math.exp(-step * delta))) \
            if delta > 0 else math.inf
        bound = min(alg, expo)
        if bound <= target or n >= TERM_LIMIT:
            break
        n = min(TERM_LIMIT, max(n + 2, 2 * n + 1))
    i = np.arange(1, n + 1, 2, dtype=float)
    s = i * math.pi / (2 * a)
    sign = np.where(((i - 1) / 2) % 2 == 0, 1.0, -1.0)
    terms = sign * _cosh_ratio(s, z, b) * np.cos(s * y) / i ** 3
    u = g / (2 * mu) * (a * a - y * y) - c * math.fsum(terms)
    return u, n, bound


def rectangular_duct(points, *, length, pressure_gradient, dynamic_viscosity) -> RectangularDuctFlow:
    """Poiseuille flow along x in the duct -Ly/2 <= y <= Ly/2, -Lz/2 <= z <= Lz/2 (``length = (Ly, Lz)``, full
    sides); points (y, z) of the section."""
    refuse_text(points=points, length=length, pressure_gradient=pressure_gradient,
                dynamic_viscosity=dynamic_viscosity)
    a, b, g, mu = _common(length, pressure_gradient, dynamic_viscosity)
    p = _points(points, 2)
    if np.any(np.abs(p[:, 0]) > a) or np.any(np.abs(p[:, 1]) > b):
        raise ValueError("points must lie in the section [-Ly/2, Ly/2] x [-Lz/2, Lz/2]")
    scale = abs(g) * min(a, b) ** 2 / mu
    u, ns, bounds = [], [], []
    for y, z in p:
        if abs(y) == a or abs(z) == b:                # no slip: the series vanish term by term on the walls
            u.append(0.0)
            ns.append(0)
            bounds.append(0.0)
            continue
        rate_y = (b - abs(z)) / a                     # decay rate of the y-expansion (times pi/2)
        rate_z = (a - abs(y)) / b
        if rate_y >= rate_z:
            val, n, bd = _series_point(y, z, a, b, g, mu, scale)
        else:
            val, n, bd = _series_point(z, y, b, a, g, mu, scale)
        u.append(val)
        ns.append(n)
        bounds.append(bd)
    # flow rate
    # sum tanh(x_i)/i^5 = (31/32) zeta(5) - sum (1 - tanh x_i)/i^5, 1 - tanh x = 2/(e^{2x} + 1): exponential tail.
    # Q is symmetric in the two half-widths; the series is taken with a the smaller one, where the bracket
    # 1 - (192 a/(pi^5 b)) sum ... does not cancel (it tends to b^2/a^2 when a is the larger).
    a, b = min(a, b), max(a, b)
    cq = 4 * b * a ** 3 * g / (3 * mu)
    k = math.pi * b / (2 * a)
    n = 1
    while True:
        q_bound_rel = 2 * math.exp(-2 * k * (n + 2)) / ((n + 2) ** 5 * (1 - math.exp(-4 * k)))
        if q_bound_rel <= 1e-18 or n >= TERM_LIMIT:
            break
        n += 2
    i = np.arange(1, n + 1, 2, dtype=float)
    ssum = 31 / 32 * ZETA5 - math.fsum(2 / (np.exp(2 * k * i) + 1) / i ** 5)
    q = cq * (1 - 192 * a / (math.pi ** 5 * b) * ssum)
    q_bound = abs(cq) * 192 * a / (math.pi ** 5 * b) * q_bound_rel
    return RectangularDuctFlow(np.array(u), q, np.array(ns), np.array(bounds), q_bound, n)


def _shear_series(along, half_along, half_normal, g):
    """tau on the wall at distance half_normal from the axis, as a function of the coordinate ``along`` the wall
    (|along| < half_along): tau = G h - (8 h G/pi^2) sum cosh(t along)/cosh(t half_along)/j^2, t = j pi/(2 h)."""
    h = half_normal
    c = 8 * h * g / math.pi ** 2
    delta = half_along - abs(along)
    step = math.pi / h
    target = TARGET * abs(g) * h
    n = 1
    while True:
        t_next = (n + 2) * math.pi / (2 * h)
        alg = abs(c) / (2 * n)
        expo = abs(c) * 2 * math.exp(-t_next * delta) / ((n + 2) ** 2 * (1 - math.exp(-step * delta)))
        bound = min(alg, expo)
        if bound <= target or n >= TERM_LIMIT:
            break
        n = min(TERM_LIMIT, max(n + 2, 2 * n + 1))
    j = np.arange(1, n + 1, 2, dtype=float)
    t = j * math.pi / (2 * h)
    return g * h - c * math.fsum(_cosh_ratio(t, along, half_along) / j ** 2), n, bound


def rectangular_duct_wall_shear(points, *, length, pressure_gradient, dynamic_viscosity) -> WallShear:
    """Drag per area of the fluid on the duct walls, along x; points (y, z) on the walls, corners refused."""
    refuse_text(points=points, length=length, pressure_gradient=pressure_gradient,
                dynamic_viscosity=dynamic_viscosity)
    a, b, g, mu = _common(length, pressure_gradient, dynamic_viscosity)
    p = _points(points, 2)
    out, ns, bounds = [], [], []
    known = {}                                         # the shear is even along a wall: points often come in such pairs
    for y, z in p:
        on_z = abs(z) == b and abs(y) < a
        on_y = abs(y) == a and abs(z) < b
        if not (on_z or on_y):
            raise ValueError("wall points must lie on exactly one wall (|y| = Ly/2 or |z| = Lz/2; corners refused)")
        key = on_z, abs(y if on_z else z)
        if key not in known:
            known[key] = _shear_series(y, a, b, g) if on_z else _shear_series(z, b, a, g)
        val, n, bd = known[key]
        out.append(val)
        ns.append(n)
        bounds.append(bd)
    return WallShear(np.array(out), np.array(ns), np.array(bounds))


# ---- elliptic pipe ----------------------------------------------------------------------------------------------

def _ellipse(points, length, pressure_gradient, dynamic_viscosity):
    refuse_text(points=points, length=length, pressure_gradient=pressure_gradient,
                dynamic_viscosity=dynamic_viscosity)
    A, B, g, mu = _common(length, pressure_gradient, dynamic_viscosity)
    p = _points(points, 2)
    r = (p[:, 0] / A) ** 2 + (p[:, 1] / B) ** 2
    return A, B, g, mu, p, r


def elliptic_pipe(points, *, length, pressure_gradient, dynamic_viscosity) -> EllipticPipeFlow:
    """Poiseuille flow in the elliptic pipe x^2/A^2 + y^2/B^2 <= 1 (``length = (2A, 2B)``, full axes); points (x, y)
    of the section; velocity along the pipe axis."""
    A, B, g, mu, p, r = _ellipse(points, length, pressure_gradient, dynamic_viscosity)
    if np.any(r > 1 + 1e-12):
        raise ValueError("points must lie in the elliptic section")
    k = A * A * B * B / (A * A + B * B)
    u = g / (2 * mu) * k * (1 - r)
    q = math.pi * g * A ** 3 * B ** 3 / (4 * mu * (A * A + B * B))
    return EllipticPipeFlow(u, q)


def elliptic_pipe_wall_shear(points, *, length, pressure_gradient, dynamic_viscosity) -> WallShear:
    """Drag per area of the fluid on the elliptic wall along the axis; points on the wall (|r - 1| <= 1e-12)."""
    A, B, g, mu, p, r = _ellipse(points, length, pressure_gradient, dynamic_viscosity)
    if np.any(np.abs(r - 1) > 1e-12):
        raise ValueError("wall points must lie on the ellipse")
    k = A * A * B * B / (A * A + B * B)
    tau = g * k * np.sqrt(p[:, 0] ** 2 / A ** 4 + p[:, 1] ** 2 / B ** 4)
    n = len(p)
    return WallShear(tau, np.zeros(n, int), np.zeros(n))


# ---- Ethier-Steinman Beltrami field -----------------------------------------------------------------------------

def _es_velocity_and_jacobian(x, y, z):
    """Dimensionless velocity (3, N) and Jacobian J[i, j] = d u_i/d x_j (3, 3, N) at t = 0."""
    a, d = A_ES, D_ES

    def comp(x1, x2, x3):
        # u1 = -a [e^{a x1} sin(a x2 + d x3) + e^{a x3} cos(a x1 + d x2)]
        e1, e3 = np.exp(a * x1), np.exp(a * x3)
        s, c2 = np.sin(a * x2 + d * x3), np.cos(a * x2 + d * x3)
        c, s1 = np.cos(a * x1 + d * x2), np.sin(a * x1 + d * x2)
        u = -a * (e1 * s + e3 * c)
        g1 = -a * (a * e1 * s - a * e3 * s1)
        g2 = -a * (a * e1 * c2 - d * e3 * s1)
        g3 = -a * (d * e1 * c2 + a * e3 * c)
        return u, (g1, g2, g3)

    ux, gx = comp(x, y, z)                            # gradient w.r.t. (x, y, z)
    uy, gy = comp(y, z, x)                            # w.r.t. (y, z, x)
    uz, gz = comp(z, x, y)                            # w.r.t. (z, x, y)
    J = np.array([[gx[0], gx[1], gx[2]],
                  [gy[2], gy[0], gy[1]],
                  [gz[1], gz[2], gz[0]]])
    return np.array([ux, uy, uz]), J


def _es_pressure(x, y, z):
    a, d = A_ES, D_ES
    return -(a * a / 2) * (np.exp(2 * a * x) + np.exp(2 * a * y) + np.exp(2 * a * z)
                           + 2 * np.sin(a * x + d * y) * np.cos(a * z + d * x) * np.exp(a * (y + z))
                           + 2 * np.sin(a * y + d * z) * np.cos(a * x + d * y) * np.exp(a * (z + x))
                           + 2 * np.sin(a * z + d * x) * np.cos(a * y + d * z) * np.exp(a * (x + y)))


def beltrami_flow(points, *, length, characteristic_velocity, dynamic_viscosity, mass_density) -> BeltramiFlow:
    """Ethier-Steinman Beltrami field (t = 0, a = pi/4, d = pi/2 in x/l) with its steady Stokes body force;
    points (N, 3) anywhere."""
    refuse_text(points=points, length=length, characteristic_velocity=characteristic_velocity,
                dynamic_viscosity=dynamic_viscosity, mass_density=mass_density)
    ell = _real(length, "length")
    U = _real(characteristic_velocity, "characteristic_velocity")
    mu = _real(dynamic_viscosity, "dynamic_viscosity")
    rho = _real(mass_density, "mass_density")
    p = _points(points, 3) / ell
    x, y, z = p.T
    u_hat, J = _es_velocity_and_jacobian(x, y, z)
    conv = np.einsum("ijn,jn->in", J, u_hat)          # (u . grad) u, dimensionless
    velocity = U * u_hat.T
    pressure = rho * U * U * _es_pressure(x, y, z)
    grad_p = -rho * U * U / ell * conv                # Navier-Stokes balance of the field
    force = mu * (D_ES / ell) ** 2 * velocity + grad_p.T
    return BeltramiFlow(velocity, pressure, force)
