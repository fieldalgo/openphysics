# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Solves and closed forms of the 3D crack tests on the meshes of ``crack_meshes``.

Sources: N. = Nishioka, Zhou and Fujimoto, J. Comput. Sci. Technol. 2(1), 2008, 34-45, equations (46), (54), (55), (60)
and (68), a circular crack in an infinite body; NR = Newman and Raju, NASA TM-83200 (1981), equations (2a), (10), (11)
and (16)-(21); TP-1578 = Newman and Raju, NASA TP-1578 (1979), table I.
"""
import numpy as np

from galerkin.elasticity3d import solve_elasticity_3d

CRACK = ("upper", "lower")


def _nodes(mesh, tag):
    return np.unique(mesh.tagged_faces[tag])


def straight_displacement(points, theta, k, shear, nu):
    """Near-tip displacement of K = (K_I, K_II, K_III) about a straight front on the z axis."""
    r = np.hypot(points[:, 0], points[:, 1])
    s, c, kappa = np.sin(theta / 2), np.cos(theta / 2), 3 - 4 * nu
    f = np.sqrt(r / (2 * np.pi)) / (2 * shear)
    return np.column_stack([
        f * (k[0] * c * (kappa - 1 + 2 * s * s) + k[1] * s * (kappa + 1 + 2 * c * c)),
        f * (k[0] * s * (kappa + 1 - 2 * c * c) - k[1] * c * (kappa - 1 - 2 * s * s)),
        4 * f * k[2] * s])


def solve_straight(mesh, k, *, youngs_modulus, poisson_ratio, free_ends=False):
    """The exact displacement of K on the outer surface of ``cylinder``; the end planes are symmetry planes of modes I
    and II (u_z = 0), of mode III (u_x = u_y = 0), or free."""
    theta = np.arctan2(mesh.nodes[:, 1], mesh.nodes[:, 0])
    low = _nodes(mesh, "lower")
    theta[low[mesh.nodes[low, 0] < 0]] = -np.pi
    u = straight_displacement(mesh.nodes, theta, k, youngs_modulus / (2 * (1 + poisson_ratio)), poisson_ratio)
    fixed = {(int(n), axis): u[n, axis] for n in _nodes(mesh, "outer") for axis in range(3)}
    if not free_ends:
        if k[2] and (k[0] or k[1]):
            raise ValueError("modes I, II and mode III have different end planes: add their results")
        for tag in ("z0", "z1"):
            fixed.update({(int(n), axis): 0.0 for n in _nodes(mesh, tag) for axis in ((0, 1) if k[2] else (2,))})
    return solve_elasticity_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                               prescribed_displacement=fixed)


#: load: (components held on x = 0, on y = 0, single components held at the corners (width, depth, z / height))
_SUPPORTS = {"tension": ((0,), (1,), (((0,), 2),)),
             "stretch": ((0,), (1,), ()),
             "shear": ((0,), (0, 2), ()),
             "bending": ((1, 2), (1,), ()),
             "torsion": ((1, 2), (0, 2), (((0,), 1),)),
             "surface": ((0,), (), ())}


def solve_quarter(mesh, load, *, stress=1.0, youngs_modulus=1.0, poisson_ratio=0.3, crack_radius=1.0):
    """A body of ``quarter_ellipse`` under a load that is uniform tension sigma_zz, uniform shear sigma_yz, bending
    sigma_zz = stress x / a or torsion (sigma_xz, sigma_yz) = stress (-y, x) / a far from the crack.

    Shear, bending and "stretch" (tension) are applied as the displacement of the uncracked body on the outer faces.
    Under tractions one or two corner points would carry the rigid motion, and the conjugate gradients then reach their
    cap on some of the finest meshes. "tension" and torsion are applied as tractions."""
    x_axes, y_axes, points = _SUPPORTS[load]
    top = mesh.nodes.max(axis=0)
    fixed = {(int(n), axis): 0.0 for tag, axes in (("x0", x_axes), ("y0", y_axes))
             for n in _nodes(mesh, tag) for axis in axes}

    def corner(x, y, z):
        gap = np.abs(mesh.nodes - np.array([x, y, z])).max(axis=1)
        assert gap.min() < 1e-9 * top.max()
        return int(np.argmin(gap))

    for (z,), axis in points:
        fixed[(corner(top[0], top[1], z * top[2]), axis)] = 0.0
    if load == "surface":            # a free front face: held only against rigid motion, on the plane of the crack
        fixed.update({(corner(top[0], 0.0, 0.0), 1): 0.0, (corner(top[0], 0.0, 0.0), 2): 0.0,
                      (corner(top[0], top[1], 0.0), 2): 0.0})
    s = stress / crack_radius
    zero = lambda p: np.zeros(len(p))
    traction = None
    if load in ("tension", "surface"):
        traction = {"z1": (0.0, 0.0, stress), "z0": (0.0, 0.0, -stress)}
    elif load != "torsion":
        x, y, z = mesh.nodes.T
        unit = stress / youngs_modulus
        whole = {"stretch": unit * np.column_stack([-poisson_ratio * x, -poisson_ratio * y, z]),
                 "shear": 2 * (1 + poisson_ratio) * unit * np.column_stack([0 * z, z, 0 * z]),
                 "bending": unit / crack_radius * np.column_stack([
                     -(z * z + poisson_ratio * (x * x - y * y)) / 2, -poisson_ratio * x * y, x * z])}[load]
        fixed.update({(int(n), axis): whole[n, axis] for tag in ("x1", "y1", "z0", "z1")
                      for n in _nodes(mesh, tag) for axis in range(3)})
    else:
        traction = {"z1": lambda p, n: s * np.column_stack([-p[:, 1], p[:, 0], zero(p)]),
                    "z0": lambda p, n: s * np.column_stack([p[:, 1], -p[:, 0], zero(p)]),
                    "x1": lambda p, n: s * np.column_stack([zero(p), zero(p), -p[:, 1]]),
                    "y1": lambda p, n: s * np.column_stack([zero(p), zero(p), p[:, 0]])}
    return solve_elasticity_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                               prescribed_displacement=fixed, traction=traction,
                               # factoring the finest circular meshes takes over 7 GB; the plates are held at three
                               # points and need the factorization
                               direct_fallback=load == "surface" or mesh.num_nodes < 20_000)


def circular_crack(load, angle, nu, *, stress=1.0, radius=1.0):
    """(3, P) K_I, K_II, K_III of a circular crack at angles from x (N.). e3 = e1 x z points toward falling angle, so
    the tearing component changes sign against the source, whose K_III is positive along the rising angle."""
    unit, zero = stress * np.sqrt(radius / np.pi), np.zeros_like(angle)
    if load == "tension":
        return np.array([2 * unit + zero, zero, zero])                                       # (46)
    if load == "shear":
        return 4 * unit / (2 - nu) * np.array([zero, np.sin(angle), -(1 - nu) * np.cos(angle)])   # (54), (55)
    if load == "bending":
        return np.array([4 * unit / 3 * np.cos(angle), zero, zero])                          # (60), sigma = stress / a
    return np.array([zero, zero, -4 * unit / 3 + zero])                                      # (68)


def shape_factor(a, c):
    """Q for a <= c, the square of the complete elliptic integral of the second kind."""
    from scipy.special import ellipe
    return ellipe(1 - (a / c) ** 2) ** 2


def embedded_ellipse(a, c, phi, stress=1.0):
    """K_I of an elliptical crack in an infinite body at the parametric angle phi from the long axis (NR (3), (10))."""
    angle = ((a / c) ** 2 * np.cos(phi) ** 2 + np.sin(phi) ** 2) ** 0.25
    return stress * np.sqrt(np.pi * a / shape_factor(a, c)) * angle


def newman_raju(a, c, t, b, phi, stress=1.0):
    """K_I of a semi-elliptical surface crack in a plate under tension, a <= c (NR (2a), (10), (11), (16)-(21))."""
    r, d = a / c, a / t
    m1 = 1.13 - 0.09 * r
    m2 = -0.54 + 0.89 / (0.2 + r)
    m3 = 0.5 - 1 / (0.65 + r) + 14 * (1 - r) ** 24
    g = 1 + (0.1 + 0.35 * d ** 2) * (1 - np.sin(phi)) ** 2
    angle = (r ** 2 * np.cos(phi) ** 2 + np.sin(phi) ** 2) ** 0.25
    width = np.sqrt(1 / np.cos(np.pi * c / (2 * b) * np.sqrt(d)))
    return (m1 + m2 * d ** 2 + m3 * d ** 4) * g * angle * width * stress * np.sqrt(np.pi * a / (1 + 1.464 * r ** 1.65))


#: TP-1578 table I, tension: {(a/c, a/t): F at 2 phi / pi = 0, 0.125, ..., 1}, K = F stress sqrt(pi a / Q)
TP1578 = {(1.0, 0.2): (1.174, 1.145, 1.105, 1.082, 1.067, 1.058, 1.053, 1.050, 1.049),
          (0.6, 0.4): (1.015, 1.004, 1.009, 1.033, 1.062, 1.093, 1.121, 1.139, 1.145),
          (0.4, 0.6): (1.080, 1.075, 1.113, 1.179, 1.247, 1.302, 1.341, 1.363, 1.370)}


def factors(front, row=0, vertex=False):
    """(3, P) K_I, K_II, K_III of one row of a CrackFrontResult: the averages, or the values of single vertices."""
    return np.array([getattr(front, ("vertex_" if vertex else "") + name + "_stress_intensity_factor")[row]
                     for name in ("opening", "sliding", "tearing")])
