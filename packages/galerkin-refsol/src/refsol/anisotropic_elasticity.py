# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 3D linear elasticity of anisotropic solids: tensors, tension, bending, a Stroh field, a tube.

Six components xx, yy, zz, yz, xz, xy with engineering shear strain; stress = C strain, S = C^-1. The columns
of ``orientation`` are the material axes 1, 2, 3 in global coordinates. Everything goes through the fourth-order
tensor c_ijkl, contracted index by index.

elasticity_tensor     the orthotropic C from its compliance: S_11 = 1/E1, S_12 = -nu12/E1, S_44 = 1/G23,
                      S_55 = 1/G13, S_66 = 1/G12, inverted numerically and rotated,
                      C_abcd = R_ai R_bj R_ck R_dl C_ijkl.
uniaxial_tension      sigma = s n n^T everywhere: strain S sigma, the apparent modulus 1/(n n S n n), and
                      u = strain . x (no rotation).
pure_bending          sigma_zz = (s_x x + s_y y)/length alone, ``stress`` = (s_x, s_y): no body force, a strain
                      e linear in x, hence compatible for every S, and a quadratic displacement
                      u_i = 1/2 (e_ij,k + e_ik,j - e_jk,i) x_j x_k (u and its rotation zero at the origin).
stroh_exponential     u = Re sum_m A_m exp((x + p_m y)/length) over the three roots with Im p > 0 of
                      [Q + p (R + R^T) + p^2 T] A = 0, Q_ik = c_i1k1, R_ik = c_i1k2, T_ik = c_i2k2:
                      no body force, all three displacement components for a general C, independent of z.
orthotropic_tube      a <= r <= b about z, material axes 1, 2, 3 = r, theta, z, plane strain, gauge_pressure
                      (p_inner, p_outer): u_r = A r^k + B r^-k with k = sqrt(C_22/C_11),
                      sigma_rr = C_11 u' + C_12 u/r, sigma_tt = C_12 u' + C_22 u/r, sigma_zz = C_13 u' + C_23 u/r.

Sources (titles only, equation numbers not checked against the originals): S. G. Lekhnitskii, Theory of
Elasticity of an Anisotropic Body (1981), rotation of the constants and the cylindrically orthotropic tube;
T. C. T. Ting, Anisotropic Elasticity: Theory and Applications (1996), Stroh's formalism. The fields are checked
here by equilibrium, compatibility, boundary tractions and the isotropic limit.

All quantities SI, keyword-only registry names after ``points`` ((N, 3) metre coordinates); a str raises
TypeError.
"""
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["AnisotropicField3D", "elasticity_tensor", "uniaxial_tension", "pure_bending", "stroh_exponential",
           "orthotropic_tube"]

_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


@dataclass
class AnisotropicField3D:
    displacement: np.ndarray              # (N, 3) m
    displacement_gradient: np.ndarray     # (N, 3, 3), [i, j] = d u_i/d x_j
    strain: np.ndarray                    # (N, 3, 3) tensor components
    stress: np.ndarray                    # (N, 3, 3) Pa


def _array(value, name, shape):
    a = np.asarray(value)
    if a.shape != shape or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite with shape {shape}")
    return a.astype(float)


def _points(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 3 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be an (N, 3) array of finite coordinates")
    return p.astype(float)


def _fourth_order(c6):
    c = np.zeros((3, 3, 3, 3))
    for I, (i, j) in enumerate(_PAIRS):
        for J, (k, l) in enumerate(_PAIRS):
            c[i, j, k, l] = c[j, i, k, l] = c[i, j, l, k] = c[j, i, l, k] = c6[I, J]
    return c


def _spd(value, name):
    c = _array(value, name, (6, 6))
    if np.max(np.abs(c - c.T)) > 1e-10 * np.max(np.abs(c)) or np.linalg.eigvalsh(c)[0] <= 0:
        raise ValueError(f"{name} must be symmetric positive definite")
    return c


def _strain_of(c6, stress):
    """(..., 3, 3) tensor strain of (..., 3, 3) stresses."""
    six = np.stack([stress[..., i, j] for i, j in _PAIRS], axis=-1) @ np.linalg.inv(c6).T
    strain = np.empty(stress.shape)
    for I, (i, j) in enumerate(_PAIRS):
        strain[..., i, j] = strain[..., j, i] = six[..., I] / (1 if i == j else 2)
    return strain


def _field(c6, u, gradient):
    strain = (gradient + np.swapaxes(gradient, 1, 2)) / 2
    return AnisotropicField3D(u, gradient, strain, np.einsum("ijkl,nkl->nij", _fourth_order(c6), strain))


def elasticity_tensor(*, youngs_modulus, poisson_ratio, shear_modulus, orientation=None) -> np.ndarray:
    """(6, 6) Pa from (E1, E2, E3), (nu12, nu13, nu23), (G12, G13, G23) and an optional rotation matrix ``orientation``."""
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, shear_modulus=shear_modulus,
                orientation=orientation)
    e1, e2, e3 = _array(youngs_modulus, "youngs_modulus", (3,))
    n12, n13, n23 = _array(poisson_ratio, "poisson_ratio", (3,))
    g12, g13, g23 = _array(shear_modulus, "shear_modulus", (3,))
    s = np.diag([1 / e1, 1 / e2, 1 / e3, 1 / g23, 1 / g13, 1 / g12])
    s[0, 1] = s[1, 0] = -n12 / e1
    s[0, 2] = s[2, 0] = -n13 / e1
    s[1, 2] = s[2, 1] = -n23 / e2
    if not np.linalg.eigvalsh(s)[0] > 0:
        raise ValueError("the constants do not give a positive definite compliance")
    c = np.linalg.inv(s)
    if orientation is None:
        return (c + c.T) / 2
    r = _array(orientation, "orientation", (3, 3))
    turned = np.einsum("ai,bj,ck,dl,ijkl->abcd", r, r, r, r, _fourth_order(c), optimize=True)
    c = np.array([[turned[i, j, k, l] for k, l in _PAIRS] for i, j in _PAIRS])
    return (c + c.T) / 2


def _direction(value):
    n = _array(value, "direction", (3,))
    if abs(np.linalg.norm(n) - 1) > 1e-12:
        raise ValueError("direction must be a unit vector")
    return n


def uniaxial_tension(points, *, elasticity_tensor, direction, stress):
    """``(field, apparent Young's modulus)`` of the uniform uniaxial ``stress`` (Pa) along ``direction``."""
    refuse_text(points=points, elasticity_tensor=elasticity_tensor, direction=direction, stress=stress)
    c, n, s = _spd(elasticity_tensor, "elasticity_tensor"), _direction(direction), float(stress)
    strain = _strain_of(c, s * np.outer(n, n))
    p = _points(points)
    unit = _strain_of(c, np.outer(n, n))
    return _field(c, p @ strain, np.broadcast_to(strain, (len(p), 3, 3)).copy()), 1 / float(n @ unit @ n)


def pure_bending(points, *, elasticity_tensor, stress, length) -> AnisotropicField3D:
    """sigma_zz = (s_x x + s_y y)/``length``, the only stress, with ``stress`` = (s_x, s_y) in Pa."""
    refuse_text(points=points, elasticity_tensor=elasticity_tensor, stress=stress, length=length)
    c = _spd(elasticity_tensor, "elasticity_tensor")
    g = np.append(_array(stress, "stress", (2,)), 0.0) / float(length)
    p = _points(points)
    unit = _strain_of(c, np.diag([0.0, 0.0, 1.0]))
    slope = np.einsum("ij,k->ijk", unit, g)                       # d strain_ij / d x_k
    second = slope + slope.transpose(0, 2, 1) - slope.transpose(2, 0, 1)      # d2 u_i / dx_j dx_k
    gradient = np.einsum("ijk,nk->nij", second, p)
    return _field(c, np.einsum("nij,nj->ni", gradient, p) / 2, gradient)


def stroh_exponential(points, *, elasticity_tensor, length, displacement) -> AnisotropicField3D:
    """The exponential Stroh field with every mode scaled to the largest component ``displacement`` (m)."""
    refuse_text(points=points, elasticity_tensor=elasticity_tensor, length=length, displacement=displacement)
    c6 = _spd(elasticity_tensor, "elasticity_tensor")
    size = np.max(np.abs(c6))
    c = _fourth_order(c6 / size)
    q, r, t = c[:, 0, :, 0], c[:, 0, :, 1], c[:, 1, :, 1]
    # companion form of the quadratic eigenproblem
    ti = np.linalg.inv(t)
    companion = np.block([[np.zeros((3, 3)), np.eye(3)], [-ti @ q, -ti @ (r + r.T)]])
    roots, vectors = np.linalg.eig(companion)
    upper = np.flatnonzero(roots.imag > 0)
    upper = upper[np.argsort(roots[upper].real)]
    if len(upper) != 3:
        raise ValueError("Stroh's eigenproblem has no three complex pairs")
    x = _points(points)
    u, gradient = np.zeros((len(x), 3)), np.zeros((len(x), 3, 3))
    for m in upper:
        p, a = roots[m], vectors[:3, m]
        a = a / a[np.argmax(np.abs(a))]                            # fixes the free scale and phase
        wave = displacement * np.exp((x[:, 0] + p * x[:, 1]) / length)
        u += np.real(wave[:, None] * a)
        gradient[:, :, 0] += np.real(wave[:, None] * a) / length
        gradient[:, :, 1] += np.real(wave[:, None] * a * p) / length
    return _field(c6, u, gradient)


def orthotropic_tube(points, *, elasticity_tensor, radius, gauge_pressure) -> AnisotropicField3D:
    """Plane-strain tube; ``elasticity_tensor`` on (r, theta, z), ``radius`` (a, b), pressures (inner, outer)."""
    refuse_text(points=points, elasticity_tensor=elasticity_tensor, radius=radius, gauge_pressure=gauge_pressure)
    c = _spd(elasticity_tensor, "elasticity_tensor")
    if np.max(np.abs(c[:3, 3:])) + np.max(np.abs(c[3:, 3:] - np.diag(np.diag(c)[3:]))) > 1e-12 * np.max(np.abs(c)):
        raise ValueError("elasticity_tensor must be orthotropic on (r, theta, z)")
    a, b = (float(v) for v in pair(radius, "radius"))
    p_in, p_out = (float(v) for v in pair(gauge_pressure, "gauge_pressure"))
    if not 0 < a < b:
        raise ValueError("radius must be (inner, outer) with 0 < inner < outer")
    k = np.sqrt(c[1, 1] / c[0, 0])
    rows = [[(c[0, 0] * s * k + c[0, 1]) * r ** (s * k - 1) for s in (1, -1)] for r in (a, b)]
    big, small = np.linalg.solve(np.array(rows), [-p_in, -p_out])
    x = _points(points)
    r = np.hypot(x[:, 0], x[:, 1])
    er = np.column_stack([x[:, 0] / r, x[:, 1] / r, 0 * r])
    et = np.column_stack([-er[:, 1], er[:, 0], 0 * r])
    ez = np.broadcast_to([0.0, 0.0, 1.0], er.shape)
    u = big * r ** k + small * r ** -k
    slope = k * (big * r ** (k - 1) - small * r ** (-k - 1))
    dyads = [np.einsum("ni,nj->nij", v, v) for v in (er, et, ez)]
    gradient = slope[:, None, None] * dyads[0] + (u / r)[:, None, None] * dyads[1]
    stress = sum((c[i, 0] * slope + c[i, 1] * u / r)[:, None, None] * dyads[i] for i in range(3))
    return AnisotropicField3D(u[:, None] * er, gradient, gradient.copy(), stress)
