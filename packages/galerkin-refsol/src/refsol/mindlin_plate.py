# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bending of thin and moderately thick isotropic plates: exact Reissner-Mindlin and Kirchhoff fields.

No engine imports. A plate of thickness t lies in the (x, y) plane; ``deflection`` w is the
transverse displacement along +z and ``rotation`` beta = (beta_x, beta_y) is defined by the in-plane
displacement u_a = -z beta_a, so that beta -> grad w in the Kirchhoff limit. The transverse load
comes from ``gauge_pressure`` p on the top face (outward normal +z): positive p pushes the plate
towards -z, so the load per area along +z is q = -p.

Plate stiffness D = E t^3 / (12 (1 - nu^2)), shear stiffness k G t with G = E / (2 (1 + nu)) and
k = ``shear_correction_factor``. Outputs per point:

- curvature [k_xx, k_yy, k_xy] = sym grad beta (tensor components, 1/m);
- moment_per_width [M_xx, M_yy, M_xy] = -D [(1 - nu) kappa + nu tr(kappa) I] (N m/m), so that
  M_xx = -D (w_xx + nu w_yy) in the Kirchhoff limit;
- shear_force_per_width [Q_x, Q_y] = k G t (grad w - beta) (N/m).

Exact Mindlin solutions (uniform load q):

**Hard simply supported polygonal plates** (w = 0, beta . tau = 0, M_nn = 0 on every edge). With the
Kirchhoff solution w_K and the Marcus moment M_K = -D lap w_K (lap M_K = -q, M_K = 0 on the edges),

    w = w_K + M_K / (k G t),  beta = grad w_K,  M = M_K-moments,  Q = grad M_K.

Substitution proves it: the bending equation D grad lap w_K + k G t (grad w - beta) = -grad M_K +
grad M_K = 0, the shear equation k G t (lap w - div beta) = lap M_K = -q, and on each edge w_K = M_K = 0,
beta . tau = d w_K / d tau = 0, M_nn = 0. The relation holds for any load whose Kirchhoff solution
exists; for a point load M_K is P times the Green function of the Laplacian and w is log-singular
at the load point. On the rectangle [0, a] x [0, b], M_K = q phi and w_K = (q / D) psi with
lap phi = -1, lap psi = -phi, both zero on the boundary, summed as Levy single series (m odd,
alpha = m pi / a, c = 4 / (m pi alpha^2), y measured from the mid-line, C = cosh(alpha b / 2)):

    phi = sum c sin(alpha x) (1 - cosh(alpha y) / C),
    psi = sum sin(alpha x) [c / alpha^2 + c / (2 alpha C) y sinh(alpha y) + B cosh(alpha y)],
    B = -(c / alpha^2 + c b tanh(alpha b / 2) / (4 alpha)) / C.

Each point uses the expansion along the side farther from it (x, or the same series with x and y
exchanged), so the hyperbolic factors decay at least like exp(-alpha d) with d the distance to the
nearer pair of edges; terms are added until that factor is below 1e-18 (at most ``MAX_TERMS``).

**Circular plates** of radius R under uniform load: clamped w_K = q (R^2 - r^2)^2 / (64 D), simply
supported w_K = q (R^2 - r^2) / (64 D) ((5 + nu) / (1 + nu) R^2 - r^2); in both cases
w = w_K + q (R^2 - r^2) / (4 k G t) and beta = grad w_K (the same substitution; clamped has
w_K'(R) = 0). The axisymmetric field has beta . tau = 0 and M_r theta = 0, so hard and soft simple
support give the same solution.

**Kirchhoff Navier double series** for the simply supported rectangle, as cross-checks: uniform load
and a point force P at (x0, y0),
w = (4 P / (a b D pi^4)) sum_{m, n >= 1} sin(m pi x0/a) sin(n pi y0/b) sin(m pi x/a) sin(n pi y/b)
/ (m^2/a^2 + n^2/b^2)^2; the centre of a square under a central force gives w D / (P a^2) = 0.0116.
(S. Timoshenko and S. Woinowsky-Krieger, Theory of Plates and Shells, 2nd ed., McGraw-Hill 1959,
chapter 5; C. M. Wang, J. N. Reddy and K. H. Lee, Shear Deformable Beams and Plates, Elsevier 2000,
chapter 7, for the Mindlin-Kirchhoff relation.)

SI units: m, Pa, N. A str for a quantity raises TypeError.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._checks import refuse_text

__all__ = ["PlateFields", "simply_supported_rectangle", "circular_plate", "navier_point_force",
           "navier_uniform", "MAX_TERMS"]

#: largest number of odd Levy terms per point (reached only within ~1e-5 a of a corner)
MAX_TERMS = 20001


@dataclass(frozen=True)
class PlateFields:
    deflection: np.ndarray               # (n,) m, along +z
    rotation: np.ndarray                 # (n, 2) beta
    curvature: np.ndarray                # (n, 3) [k_xx, k_yy, k_xy], 1/m
    moment_per_width: np.ndarray         # (n, 3) [M_xx, M_yy, M_xy], N m/m
    shear_force_per_width: np.ndarray    # (n, 2) [Q_x, Q_y], N/m


def _real(value, name, positive=True):
    v = float(value)
    if not np.isfinite(v) or (positive and v <= 0):
        raise ValueError(f"{name} must be a finite number{' above zero' if positive else ''}")
    return v


def _material(youngs_modulus, poisson_ratio, thickness, shear_correction_factor):
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
                shear_correction_factor=shear_correction_factor)
    e = _real(youngs_modulus, "youngs_modulus")
    nu = _real(poisson_ratio, "poisson_ratio", positive=False)
    if not -1.0 < nu < 0.5:
        raise ValueError("poisson_ratio must lie in (-1, 0.5)")
    t = _real(thickness, "thickness")
    k = _real(shear_correction_factor, "shear_correction_factor")
    d = e * t**3 / (12.0 * (1.0 - nu**2))
    return d, nu, k * e / (2.0 * (1.0 + nu)) * t


def _points(points):
    p = np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or not np.all(np.isfinite(p)):
        raise ValueError("points must be a finite (n, 2) array")
    return p


def _fields(w_k, grad_w_k, hess_w_k, marcus, grad_marcus, d, nu, shear_stiffness):
    """Assemble PlateFields from the Kirchhoff solution and the Marcus moment (load already in)."""
    kxx, kyy, kxy = hess_w_k[:, 0], hess_w_k[:, 1], hess_w_k[:, 2]
    trace = kxx + kyy
    moment = -d * np.stack([(1 - nu) * kxx + nu * trace, (1 - nu) * kyy + nu * trace, (1 - nu) * kxy], axis=1)
    return PlateFields(w_k + marcus / shear_stiffness, grad_w_k, np.stack([kxx, kyy, kxy], axis=1), moment,
                       grad_marcus)


def _levy(x, y, a, b):
    """phi, psi and their derivatives for the expansion in sin(alpha x) on [0, a] x [0, b].

    Returns (phi, phi_x, phi_y, psi, psi_x, psi_y, psi_xx, psi_yy, psi_xy), each (n,).
    """
    y = y - 0.5 * b
    dist = np.minimum(0.5 * b - np.abs(y), np.inf)
    out = np.zeros((9, x.size))
    # terms needed so that exp(-alpha_M dist) < 1e-18
    need = np.minimum(np.ceil(41.5 * a / (np.pi * np.maximum(dist, 1e-300))), MAX_TERMS).astype(int)
    order = np.argsort(need)
    chunk = 4096
    for start in range(0, x.size, chunk):
        idx = order[start:start + chunk]
        m_max = int(need[idx].max())
        m = np.arange(1, m_max + 1, 2, dtype=float)[None, :]
        al = m * np.pi / a
        c = 4.0 / (m * np.pi * al**2)
        xx, yy = x[idx, None], y[idx, None]
        ay = np.abs(yy)
        sgn = np.where(yy < 0, -1.0, 1.0)
        den = 1.0 + np.exp(-al * b)
        e1 = np.exp(al * (ay - 0.5 * b))
        e2 = np.exp(-al * (ay + 0.5 * b))
        chc = (e1 + e2) / den                    # cosh(alpha y) / C
        shc = sgn * (e1 - e2) / den              # sinh(alpha y) / C
        th = (1.0 - np.exp(-al * b)) / den       # tanh(alpha b / 2)
        sx, cx = np.sin(al * xx), np.cos(al * xx)
        mask = (np.arange(m.shape[1])[None, :] * 2 + 1) <= need[idx, None]
        # the y-independent parts (the "1" of f and the c/alpha^2 of g) are summed in closed form below
        f, fy = -chc, -al * shc
        aa = c / (2.0 * al)                      # A C
        bb = -(c / al**2 + c * b * th / (4.0 * al))   # B C
        g = aa * yy * shc + bb * chc
        gy = aa * (shc + al * yy * chc) + bb * al * shc
        gyy = aa * (2.0 * al * chc + al**2 * yy * shc) + bb * al**2 * chc
        terms = (c * sx * f, c * al * cx * f, c * sx * fy, sx * g, al * cx * g, sx * gy,
                 -al**2 * sx * g, sx * gyy, al * cx * gy)
        for k, term in enumerate(terms):
            out[k, idx] = np.sum(np.where(mask, term, 0.0), axis=1)
    # sum c sin(alpha x) = x (a - x) / 2 and sum c / alpha^2 sin(alpha x) = (x^4 - 2 a x^3 + a^3 x) / 24
    out[0] += x * (a - x) / 2
    out[1] += (a - 2 * x) / 2
    out[3] += (x**4 - 2 * a * x**3 + a**3 * x) / 24
    out[4] += (4 * x**3 - 6 * a * x**2 + a**3) / 24
    out[6] += -x * (a - x) / 2
    return out


def simply_supported_rectangle(points, *, length, youngs_modulus, poisson_ratio, thickness,
                               shear_correction_factor, gauge_pressure) -> PlateFields:
    """Exact Mindlin fields of the hard simply supported rectangle [0, a] x [0, b] under uniform p.

    ``length`` = (a, b). Kirchhoff limit: the same with ``shear_correction_factor`` -> infinity, i.e.
    drop the M_K / (k G t) term (the fields other than deflection do not depend on it).
    """
    refuse_text(length=length, gauge_pressure=gauge_pressure)
    a, b = (_real(v, "length") for v in np.asarray(length, dtype=float).reshape(2))
    d, nu, s = _material(youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    q = -_real(gauge_pressure, "gauge_pressure", positive=False)
    p = _points(points)
    x, y = p[:, 0], p[:, 1]
    dx = np.minimum(x, a - x)
    dy = np.minimum(y, b - y)
    along_x = dy >= dx                     # farther from the y-edges: expand in sin(alpha x)
    vals = np.zeros((9, len(p)))
    if np.any(along_x):
        vals[:, along_x] = _levy(x[along_x], y[along_x], a, b)
    if np.any(~along_x):
        sw = _levy(y[~along_x], x[~along_x], b, a)
        # exchange x and y: (phi, phi_y, phi_x, psi, psi_y, psi_x, psi_yy, psi_xx, psi_xy)
        vals[:, ~along_x] = sw[[0, 2, 1, 3, 5, 4, 7, 6, 8]]
    phi, phx, phy, psi, psx, psy, psxx, psyy, psxy = vals
    w_k = q / d * psi
    grad = q / d * np.stack([psx, psy], axis=1)
    hess = q / d * np.stack([psxx, psyy, psxy], axis=1)
    return _fields(w_k, grad, hess, q * phi, q * np.stack([phx, phy], axis=1), d, nu, s)


def circular_plate(points, *, radius, youngs_modulus, poisson_ratio, thickness, shear_correction_factor,
                   gauge_pressure, kind) -> PlateFields:
    """Exact Mindlin fields of a circular plate centred at the origin; ``kind`` 'clamped' or 'simply_supported'."""
    refuse_text(radius=radius, gauge_pressure=gauge_pressure)
    if kind not in ("clamped", "simply_supported"):
        raise ValueError("kind must be 'clamped' or 'simply_supported'")
    r0 = _real(radius, "radius")
    d, nu, s = _material(youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    q = -_real(gauge_pressure, "gauge_pressure", positive=False)
    p = _points(points)
    x, y = p[:, 0], p[:, 1]
    r2 = x * x + y * y
    if kind == "clamped":
        # w_K = q (R^2 - r^2)^2 / (64 D): w_K' / r = -q (R^2 - r^2) / (16 D), (w_K'/r)' / r = q / (8 D)
        w_k = q * (r0**2 - r2)**2 / (64 * d)
        g = -q * (r0**2 - r2) / (16 * d)
        h = q / (8 * d)
    else:
        # w_K = q (R^2 - r^2) (c R^2 - r^2) / (64 D), c = (5 + nu) / (1 + nu)
        c = (5 + nu) / (1 + nu)
        w_k = q * (r0**2 - r2) * (c * r0**2 - r2) / (64 * d)
        g = q * (-2 * (c + 1) * r0**2 + 4 * r2) / (64 * d)
        h = q * 8 / (64 * d)
    # grad w_K = g (x, y); Hessian = g I + h (x, y)(x, y)^T with h = (dg/dr) / r
    grad = g[:, None] * p
    hess = np.stack([g + h * x * x, g + h * y * y, h * x * y], axis=1)
    marcus = q * (r0**2 - r2) / 4.0
    return _fields(w_k, grad, hess, marcus, -q * p / 2.0, d, nu, s)


def _navier(points, a, b, coeff, terms):
    p = _points(points)
    m = np.arange(1, terms + 1, dtype=float)
    out = np.empty(len(p))
    mm, nn = np.meshgrid(m, m, indexing="ij")
    den = (mm**2 / a**2 + nn**2 / b**2)**2
    cmat = coeff(mm, nn) / den
    for i, (x, y) in enumerate(p):
        out[i] = np.sin(m * np.pi * x / a) @ cmat @ np.sin(m * np.pi * y / b)
    return out


def navier_point_force(points, *, length, position, youngs_modulus, poisson_ratio, thickness, force,
                       terms=2000) -> np.ndarray:
    """Kirchhoff deflection (m) of a simply supported rectangle under a point force (+z) at ``position``."""
    refuse_text(length=length, position=position, force=force)
    a, b = (_real(v, "length") for v in np.asarray(length, dtype=float).reshape(2))
    x0, y0 = np.asarray(position, dtype=float).reshape(2)
    d, _, _ = _material(youngs_modulus, poisson_ratio, thickness, 1.0)
    f = _real(force, "force", positive=False)
    return 4 * f / (a * b * d * np.pi**4) * _navier(
        points, a, b, lambda m, n: np.sin(m * np.pi * x0 / a) * np.sin(n * np.pi * y0 / b), int(terms))


def navier_uniform(points, *, length, youngs_modulus, poisson_ratio, thickness, gauge_pressure,
                   terms=2000) -> np.ndarray:
    """Kirchhoff deflection (m) of a simply supported rectangle under uniform gauge pressure (top face)."""
    refuse_text(length=length, gauge_pressure=gauge_pressure)
    a, b = (_real(v, "length") for v in np.asarray(length, dtype=float).reshape(2))
    d, _, _ = _material(youngs_modulus, poisson_ratio, thickness, 1.0)
    q = -_real(gauge_pressure, "gauge_pressure", positive=False)
    odd = lambda m: (m % 2 == 1).astype(float)
    return 16 * q / (np.pi**6 * d) * _navier(points, a, b, lambda m, n: odd(m) * odd(n) / (m * n), int(terms))
