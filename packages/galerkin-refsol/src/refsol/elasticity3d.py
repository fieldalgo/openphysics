# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 3D linear isotropic elasticity: Lame thick spherical shell, thick cylinder in generalised plane strain,
Kelvin's point force in an infinite body and Boussinesq's normal point load on a half-space.

Isotropic Hooke's law with mu = E/(2 (1 + nu)), lambda = E nu/((1 + nu)(1 - 2 nu)), K = E/(3 (1 - 2 nu));
sigma = lambda tr(eps) I + 2 mu eps, tension positive. No body force. ``gauge_pressure`` (p_inner, p_outer) pushes
into the body (sigma n = -p n on each face).

spherical_shell     a <= r <= b (``radius = (a, b)``), centre at the origin: u = (A + B/r^3) x,
                    A = (p_i a^3 - p_o b^3)/(3 K (b^3 - a^3)), B = (p_i - p_o) a^3 b^3/(4 mu (b^3 - a^3));
                    sigma_rr = 3 K A - 4 mu B/r^3, sigma_tt = sigma_pp = 3 K A + 2 mu B/r^3.
thick_cylinder      a <= rho <= b about the z axis, C1 = (p_i a^2 - p_o b^2)/(b^2 - a^2),
                    C2 = (p_i - p_o) a^2 b^2/(b^2 - a^2), sigma_rr = C1 - C2/rho^2, sigma_tt = C1 + C2/rho^2;
                    ``ends``:
                    "plane strain"  eps_zz = 0, sigma_zz = 2 nu C1, u_r = ((1 + nu)/E) [(1 - 2 nu) C1 rho + C2/rho];
                    "open"          sigma_zz = 0, eps_zz = -2 nu C1/E, u_r = (1/E) [(1 - nu) C1 rho + (1 + nu) C2/rho];
                    "closed"        sigma_zz = C1 (the wall carries pi a^2 p_i - pi b^2 p_o), eps_zz = (1 - 2 nu) C1/E,
                                    u_r = (1/E) [(1 - 2 nu) C1 rho + (1 + nu) C2/rho];
                    u_z = eps_zz z (the plane z = 0 does not move axially).
kelvin_point_force  force F at x0 (``position``) in an infinite body, r = x - x0:
                    u_i = [(3 - 4 nu) delta_ij + r_i r_j/r^2] F_j/(16 pi mu (1 - nu) |r|). On a domain that does not
                    contain x0 it is an exact smooth solution (Dirichlet data from the formula).
boussinesq_point_load  body z >= 0 (z into the body), normal load P > 0 (``force``) at the origin pressing along +z;
                    rho = sqrt(x^2 + y^2), R = sqrt(rho^2 + z^2):
                    u_x = (P/(4 pi mu)) [x z/R^3 - (1 - 2 nu) x/(R (R + z))], u_y likewise,
                    u_z = (P/(4 pi mu)) [z^2/R^3 + 2 (1 - nu)/R];
                    classical sigma_zz = -3 P z^3/(2 pi R^5), sigma_rz = -3 P rho z^2/(2 pi R^5); surface deflection
                    u_z(z = 0) = (1 - nu^2) P/(pi E rho).

Every function returns the displacement, its gradient (d u_i/d x_j), the strain and the stress from the analytic
gradient. Sources (equation numbers not checked against the originals, so book, edition and section title only):
S. P. Timoshenko and J. N. Goodier, Theory of Elasticity, 3rd ed., McGraw-Hill (1970), hollow sphere and
thick-walled cylinder; M. H. Sadd, Elasticity, 3rd ed. (2014); A. E. H. Love, A Treatise on the Mathematical Theory of
Elasticity, 4th ed. (1927), Kelvin's problem; J. R. Barber, Elasticity, 3rd ed. (2010); K. L. Johnson, Contact
Mechanics (1985), ch. 3. The fields are checked here by the Navier equation, boundary tractions and resultants.

All quantities SI, keyword-only registry names after ``points`` ((N, 3) metre coordinates); a str raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["ElasticField3D", "CylinderField3D", "spherical_shell", "thick_cylinder", "kelvin_point_force",
           "boussinesq_point_load"]

ENDS = ("plane strain", "open", "closed")


@dataclass
class ElasticField3D:
    displacement: np.ndarray              # (N, 3) m
    displacement_gradient: np.ndarray     # (N, 3, 3), [i, j] = d u_i/d x_j
    strain: np.ndarray                    # (N, 3, 3)
    stress: np.ndarray                    # (N, 3, 3) Pa


@dataclass
class CylinderField3D(ElasticField3D):
    axial_strain: float                   # eps_zz


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if isinstance(value, bool) or a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _material(youngs_modulus, poisson_ratio):
    e = _real(youngs_modulus, "youngs_modulus")
    nu = _real(poisson_ratio, "poisson_ratio", positive=False)
    if not -1.0 < nu < 0.5:
        raise ValueError("poisson_ratio must lie in (-1, 1/2)")
    mu = e / (2 * (1 + nu))
    lam = e * nu / ((1 + nu) * (1 - 2 * nu))
    return e, nu, mu, lam


def _points(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 3 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be an (N, 3) array of finite coordinates")
    return p.astype(float)


def _vector(value, name):
    a = np.asarray(value)
    if a.shape != (3,) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be three finite real components")
    return a.astype(float)


def _fields(u, grad, mu, lam, cls=ElasticField3D, **extra):
    eps = 0.5 * (grad + np.swapaxes(grad, 1, 2))
    tr = np.trace(eps, axis1=1, axis2=2)
    sigma = 2 * mu * eps + lam * tr[:, None, None] * np.eye(3)
    return cls(u, grad, eps, sigma, **extra)


# ---- Lame shell and cylinder ------------------------------------------------------------------------------------

def _radii(radius):
    a, b = (_real(v, "radius") for v in pair(radius, "radius"))
    if not a < b:
        raise ValueError("radius must be (inner, outer) with inner < outer")
    return a, b


def spherical_shell(points, *, radius, youngs_modulus, poisson_ratio, gauge_pressure) -> ElasticField3D:
    """Lame thick spherical shell a <= r <= b under ``gauge_pressure = (p_inner, p_outer)``."""
    refuse_text(points=points, radius=radius, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                gauge_pressure=gauge_pressure)
    e, nu, mu, lam = _material(youngs_modulus, poisson_ratio)
    a, b = _radii(radius)
    pi_, po = (_real(v, "gauge_pressure", positive=False) for v in pair(gauge_pressure, "gauge_pressure"))
    p = _points(points)
    r = np.linalg.norm(p, axis=1)
    if np.any(r < a * (1 - 1e-12)) or np.any(r > b * (1 + 1e-12)):
        raise ValueError("points must lie in the shell radius[0] <= r <= radius[1]")
    k = e / (3 * (1 - 2 * nu))
    A = (pi_ * a ** 3 - po * b ** 3) / (3 * k * (b ** 3 - a ** 3))
    B = (pi_ - po) * a ** 3 * b ** 3 / (4 * mu * (b ** 3 - a ** 3))
    f = A + B / r ** 3
    u = f[:, None] * p
    grad = f[:, None, None] * np.eye(3) - 3 * B * np.einsum("ni,nj->nij", p, p) / r[:, None, None] ** 5
    return _fields(u, grad, mu, lam)


def thick_cylinder(points, *, radius, youngs_modulus, poisson_ratio, gauge_pressure, ends) -> CylinderField3D:
    """Thick cylinder a <= rho <= b about the z axis under ``gauge_pressure``; ``ends`` "plane strain", "open"
    (zero axial force) or "closed" (the wall carries the end-cap force)."""
    refuse_text(points=points, radius=radius, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                gauge_pressure=gauge_pressure)
    if ends not in ENDS:
        raise ValueError('ends must be "plane strain", "open" or "closed"')
    e, nu, mu, lam = _material(youngs_modulus, poisson_ratio)
    a, b = _radii(radius)
    pi_, po = (_real(v, "gauge_pressure", positive=False) for v in pair(gauge_pressure, "gauge_pressure"))
    p = _points(points)
    rho = np.hypot(p[:, 0], p[:, 1])
    if np.any(rho < a * (1 - 1e-12)) or np.any(rho > b * (1 + 1e-12)):
        raise ValueError("points must lie in the wall radius[0] <= sqrt(x^2 + y^2) <= radius[1]")
    c1 = (pi_ * a * a - po * b * b) / (b * b - a * a)
    c2 = (pi_ - po) * a * a * b * b / (b * b - a * a)
    beta = (1 + nu) * c2 / e
    if ends == "plane strain":
        alpha, ezz = (1 + nu) * (1 - 2 * nu) * c1 / e, 0.0
    elif ends == "open":
        alpha, ezz = (1 - nu) * c1 / e, -2 * nu * c1 / e
    else:
        alpha, ezz = (1 - 2 * nu) * c1 / e, (1 - 2 * nu) * c1 / e
    f = alpha + beta / rho ** 2                                  # u_x = f x, u_y = f y
    u = np.column_stack([f * p[:, 0], f * p[:, 1], ezz * p[:, 2]])
    grad = np.zeros((len(p), 3, 3))
    xy = p[:, :2]
    grad[:, :2, :2] = f[:, None, None] * np.eye(2) - 2 * beta * np.einsum("ni,nj->nij", xy, xy) / rho[:, None, None] ** 4
    grad[:, 2, 2] = ezz
    return _fields(u, grad, mu, lam, cls=CylinderField3D, axial_strain=ezz)


# ---- point loads ------------------------------------------------------------------------------------------------

def kelvin_point_force(points, *, youngs_modulus, poisson_ratio, force, position) -> ElasticField3D:
    """Kelvin's solution for the point ``force`` F at ``position`` x0 in an infinite body."""
    refuse_text(points=points, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, force=force,
                position=position)
    e, nu, mu, lam = _material(youngs_modulus, poisson_ratio)
    F = _vector(force, "force")
    x0 = _vector(position, "position")
    p = _points(points)
    r = p - x0
    d = np.linalg.norm(r, axis=1)
    spread = max(float(np.max(d)), 1e-300)
    if np.any(d <= 1e-9 * spread):
        raise ValueError("points must not coincide with the load position")
    c = 16 * math.pi * mu * (1 - nu)
    k = 3 - 4 * nu
    rf = r @ F
    u = (k * F[None, :] / d[:, None] + r * (rf / d ** 3)[:, None]) / c
    eye = np.eye(3)
    grad = (-k * np.einsum("i,nk->nik", F, r) / d[:, None, None] ** 3
            + eye[None] * (rf / d ** 3)[:, None, None]
            + np.einsum("ni,k->nik", r, F) / d[:, None, None] ** 3
            - 3 * np.einsum("ni,nk->nik", r, r) * (rf / d ** 5)[:, None, None]) / c
    return _fields(u, grad, mu, lam)


def boussinesq_point_load(points, *, youngs_modulus, poisson_ratio, force) -> ElasticField3D:
    """Boussinesq's solution: half-space z >= 0, normal load P = ``force`` > 0 at the origin pressing along +z."""
    refuse_text(points=points, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, force=force)
    e, nu, mu, lam = _material(youngs_modulus, poisson_ratio)
    P = _real(force, "force")
    p = _points(points)
    x, y, z = p.T
    R = np.linalg.norm(p, axis=1)
    if np.any(z < 0):
        raise ValueError("points must lie in the half-space z >= 0")
    spread = max(float(np.max(R)), 1e-300)
    if np.any(R <= 1e-9 * spread):
        raise ValueError("points must not coincide with the load point")
    K = P / (4 * math.pi * mu)
    q = 1 - 2 * nu
    h = 1 / (R * (R + z))                                         # 1/(R (R + z))
    hx = -x * (2 * R + z) / (R ** 3 * (R + z) ** 2)
    hy = -y * (2 * R + z) / (R ** 3 * (R + z) ** 2)
    hz = -1 / R ** 3
    R3, R5 = R ** 3, R ** 5
    ux = K * (x * z / R3 - q * x * h)
    uy = K * (y * z / R3 - q * y * h)
    uz = K * (z * z / R3 + 2 * (1 - nu) / R)
    g = np.zeros((len(p), 3, 3))
    for i, (s, hs) in enumerate(((x, hx), (y, hy))):
        # d/dx_j of s z/R^3 - q s h
        g[:, i, 0] = K * ((z / R3 if i == 0 else 0) - 3 * s * x * z / R5 - q * ((h if i == 0 else 0) + s * hx))
        g[:, i, 1] = K * ((z / R3 if i == 1 else 0) - 3 * s * y * z / R5 - q * ((h if i == 1 else 0) + s * hy))
        g[:, i, 2] = K * (s / R3 - 3 * s * z * z / R5 - q * s * hz)
    g[:, 2, 0] = K * (-3 * x * z * z / R5 - 2 * (1 - nu) * x / R3)
    g[:, 2, 1] = K * (-3 * y * z * z / R5 - 2 * (1 - nu) * y / R3)
    g[:, 2, 2] = K * (2 * z / R3 - 3 * z ** 3 / R5 - 2 * (1 - nu) * z / R3)
    return _fields(np.column_stack([ux, uy, uz]), g, mu, lam)
