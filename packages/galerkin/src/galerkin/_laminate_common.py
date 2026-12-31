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
    """A, B, D, the shear stiffness (k times the sum of G t, or with k None that of ``shear_flexibility``), the total thickness and the
    thermal resultants per unit temperature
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
    if k is None:
        shear = 5.0 / 6.0 * s if uniform(layers) else np.linalg.inv(shear_flexibility(layers))
    else:
        shear = k * s
    return a, b, d, shear, h, (n0, m0, ng, mg)


def shear_flexibility(layers):
    """H (2, 2), m/N: the transverse shear strain (xz, yz) per shear force that the equilibrium of the plies gives, in the
    axes of the plies' rotations. ``layer_shear`` has the derivation."""
    return layer_shear(layers)[0]


def layer_shear(layers, profile=None):
    """``(H, K)``: the shear flexibility (2, 2), m/N, and the stiffness (4, 4), N m, of what it leaves out, in the axes of the
    plies' rotations.

    The in-plane stress of a moment is P(z) M, with no in-plane force. With dM_xx/dx = Q_x, dM_yy/dy = Q_y and the other
    derivatives of the moment taken as zero, equilibrium gives the shear stress F(z) Q, and H is the integral of
    F^T G^-1 F: the shear energy of these stresses (Whitney 1973, Rohwer 1988). A uniform section gives 1 / (5/6 G h).

    The shear strain G^-1 F Q moves the plies in their plane by its integral over z. First-order theory has the part of that
    which is linear in z. The rest strains the plies where Q varies: with Q varying along the unit vector n over the length
    l, x.K x / l^2 is twice that energy per area, x the products Q_a n_b in the order xx, xy, yx, yy.

    ``profile``: a list that takes (ply, thickness weight, G^-1 F) of every integration point."""
    a, b, d, _, h, _ = section(layers, 1.0)
    flat = np.linalg.solve(a, b)
    inverse = np.linalg.inv(d - b @ flat)
    eye, out, below, z = np.eye(3), np.zeros((2, 2)), np.zeros((2, 2)), -0.5 * h
    moved, square, linear = np.zeros((2, 2)), np.zeros((4, 4)), np.zeros((6, 4))
    points, weights = np.polynomial.legendre.leggauss(4)              # the integrands are of the sixth degree at most
    points, weights = 0.5 * (1.0 + points), 0.5 * weights
    for number, ply in enumerate(layers):
        t = float(ply.thickness)
        qb, qs, _ = ply_matrices(ply)

        def stress(s, z=z, qb=qb, below=below):
            """The shear stress at z + s in the ply, per shear force: what the ply below z + s takes up, added."""
            p = qb @ (s * (z + 0.5 * s) * eye - s * flat) @ inverse
            return below + np.array([[p[0, 0], p[2, 1]], [p[2, 0], p[1, 1]]])

        def shift(s, stress=stress, qs=qs, moved=moved):
            return moved + np.linalg.solve(qs, sum(w * s * stress(s * x) for x, w in zip(points, weights)))

        for x, w in zip(points, weights):
            tau, u = stress(t * x), shift(t * x)
            out += t * w * tau.T @ np.linalg.solve(qs, tau)
            if profile is not None:
                profile.append((number, t * w, np.linalg.solve(qs, tau)))
            strain = np.array([[u[0, 0], 0.0, u[0, 1], 0.0], [0.0, u[1, 0], 0.0, u[1, 1]],
                               [u[1, 0], u[0, 0], u[1, 1], u[0, 1]]])
            square += t * w * strain.T @ qb @ strain
            linear += t * w * np.vstack([qb @ strain, (z + t * x) * qb @ strain])
        below, moved, z = stress(t), shift(t), z + t
    whole = np.block([[a, b], [b, d]])
    rest = square - linear.T @ np.linalg.solve(whole, linear)
    return 0.5 * (out + out.T), 0.5 * (rest + rest.T)


def damaged_shear(intact):
    """``shear(g)``: the shear stiffness (..., 2, 2) of the ``intact`` stack once failed plies have the transverse shear stiffnesses
    ``g`` (..., plies, 2, 2), in the axes of the plies' rotations.

    The shear strain over the thickness is held as the equilibrium of the intact plies gives it, S(z) = G^-1 F H^-1 per unit of the
    plate's own, so that the stiffness is the integral of S^T g S: H^-1 for the intact plies, and every ply counts by the
    shear energy it had.
    Cracks in the skins of a sandwich hardly matter then, and a lost core takes nearly all. The equilibrium of the damaged plies would
    leave the plate none as soon as one ply is gone, although the others still carry the shear past its cracks."""
    profile = []
    back = np.linalg.inv(layer_shear(intact, profile)[0])
    share = np.zeros((len(intact), 2, 2, 2, 2))
    for ply, weight, strain in profile:
        s = strain @ back
        share[ply] += weight * np.einsum("ia,jb->ijab", s, s)
    return lambda g: np.einsum("...pij,pijab->...ab", g, share)


def uniform(layers) -> bool:
    """Whether every ply has the same stiffness, so that the stack is one homogeneous plate."""
    first = ply_matrices(layers[0])
    return all(np.array_equal(one, other) for ply in layers[1:] for one, other in zip(first[:2], ply_matrices(ply)[:2]))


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
