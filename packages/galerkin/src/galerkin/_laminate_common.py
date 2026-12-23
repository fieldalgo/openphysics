# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Package-private laminate section arithmetic shared by galerkin.laminated_plate and galerkin.shell.

A ply is read through its public fields: an isotropic ply has no ``shear_modulus``. The callers check the
ply types; this module only sums the layers.
"""
from __future__ import annotations

import numpy as np


def constants(ply):
    """(E1, E2, nu12, G12, G13, G23, alpha1, alpha2, theta) of a ply."""
    if not hasattr(ply, "shear_modulus"):
        e, nu = float(ply.youngs_modulus), float(ply.poisson_ratio)
        g = e / (2.0 * (1.0 + nu))
        a = 0.0 if ply.linear_expansion_coefficient is None else float(ply.linear_expansion_coefficient)
        return e, e, nu, g, g, g, a, a, 0.0
    e1, e2 = (float(v) for v in ply.youngs_modulus)
    g12, g13, g23 = (float(v) for v in ply.shear_modulus)
    a1, a2 = (0.0, 0.0) if ply.linear_expansion_coefficient is None else \
        (float(v) for v in ply.linear_expansion_coefficient)
    theta = 0.0 if ply.rotation is None else float(ply.rotation)
    return e1, e2, float(ply.poisson_ratio), g12, g13, g23, a1, a2, theta


def require_expansion(layers, *temperatures):
    """ValueError when a temperature acts and a ply has no expansion coefficient; it would count as 0 without a word."""
    def acts(value):
        if value is None or callable(value):
            return value is not None
        try:
            value = np.asarray(value, dtype=float)
        except (TypeError, ValueError):
            return False                                              # the caller refuses it by name
        return bool(np.all(np.isfinite(value)) and np.any(value))

    if not any(acts(v) for v in temperatures):
        return
    bare = [i for i, ply in enumerate(layers) if ply.linear_expansion_coefficient is None]
    if bare:
        raise ValueError(f"a temperature needs the linear_expansion_coefficient of every ply; ply {', '.join(map(str, bare))} "
                         "has none. Give 0 for a ply that does not expand")


def ply_matrices(ply):
    """Qbar (3 x 3, engineering shear), Qbar_s (2 x 2, (xz, yz)) and alpha (3,) in plate axes."""
    e1, e2, nu12, g12, g13, g23, a1, a2, theta = constants(ply)
    den = 1.0 - nu12 * nu12 * e2 / e1
    q11, q22, q12, q66 = e1 / den, e2 / den, nu12 * e2 / den, g12
    c, s = np.cos(theta), np.sin(theta)
    c2, s2 = c * c, s * s
    qb = np.empty((3, 3))
    qb[0, 0] = q11 * c2 * c2 + 2 * (q12 + 2 * q66) * s2 * c2 + q22 * s2 * s2
    qb[1, 1] = q11 * s2 * s2 + 2 * (q12 + 2 * q66) * s2 * c2 + q22 * c2 * c2
    qb[0, 1] = qb[1, 0] = (q11 + q22 - 4 * q66) * s2 * c2 + q12 * (s2 * s2 + c2 * c2)
    qb[0, 2] = qb[2, 0] = (q11 - q12 - 2 * q66) * c2 * c * s + (q12 - q22 + 2 * q66) * c * s2 * s
    qb[1, 2] = qb[2, 1] = (q11 - q12 - 2 * q66) * c * s2 * s + (q12 - q22 + 2 * q66) * c2 * c * s
    qb[2, 2] = (q11 + q22 - 2 * q12 - 2 * q66) * s2 * c2 + q66 * (s2 * s2 + c2 * c2)
    qs = np.array([[g13 * c2 + g23 * s2, (g13 - g23) * c * s], [(g13 - g23) * c * s, g13 * s2 + g23 * c2]])
    alpha = np.array([a1 * c2 + a2 * s2, a1 * s2 + a2 * c2, 2 * (a1 - a2) * c * s])
    return qb, qs, alpha


def section(layers, k):
    """A, B, D, k A_s, the total thickness and the thermal resultants per unit temperature
    (N_T and M_T per kelvin of mean change, N_T and M_T per K/m of gradient), in the axes of the plies'
    rotations."""
    t = np.array([float(p.thickness) for p in layers])
    h = float(t.sum())
    z = -0.5 * h + np.concatenate([[0.0], np.cumsum(t)])
    a, b, d, s = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((2, 2))
    n0, m0, ng, mg = np.zeros(3), np.zeros(3), np.zeros(3), np.zeros(3)
    for ply, p1, c in zip(layers, t, 0.5 * (z[:-1] + z[1:])):
        qb, qs, alpha = ply_matrices(ply)
        # the integrals of 1, z, z^2 over the ply from its thickness and middle: differences of its faces' heights would lose
        # the digits of a thin ply, and a stiff thin ply on a soft thick one multiplies that by D / (D - B A^-1 B)
        p2, p3 = p1 * c, p1 * (c * c + p1 * p1 / 12.0)
        a += p1 * qb
        b += p2 * qb
        d += p3 * qb
        s += p1 * qs
        qa = qb @ alpha
        n0 += p1 * qa
        m0 += p2 * qa
        ng += p2 * qa
        mg += p3 * qa
    return a, b, d, k * s, h, (n0, m0, ng, mg)


def material_rotation(frame, material_axis):
    """Per facet (T,) cosine and sine of the angle from e1 to the material axis projected on the facet."""
    if isinstance(material_axis, (str, bytes)):
        raise TypeError("material_axis: a (3,) direction in global axes")
    a = np.asarray(material_axis, dtype=float)
    if a.shape != (3,) or not np.all(np.isfinite(a)) or not np.linalg.norm(a) > 0.0:
        raise ValueError("material_axis must be a finite, nonzero (3,) direction in global axes")
    n = frame[:, 2]
    m = a - (n @ a)[:, None] * n
    size = np.linalg.norm(m, axis=1)
    if np.any(size < 1e-3 * np.linalg.norm(a)):
        raise ValueError("material_axis is (nearly) normal to a facet, so the fibre direction is undefined there")
    m = m / size[:, None]
    return np.einsum("tc,tc->t", m, frame[:, 0]), np.einsum("tc,tc->t", m, frame[:, 1])
