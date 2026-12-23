# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The acceptance cases of galerkin.prestressed_modes3d (unshipped test support).

Steel square bars b = 10 mm, pinned at both ends (the lateral components of the end faces held), loaded
axially by end tractions. The reference is a pinned Timoshenko beam under an axial force P (tension
positive): with q = n pi / L the determinant of

    [[kGA q^2 + P q^2 - rho A w^2,  -kGA q], [-kGA q,  kGA + E I (1 + P/(E A)) q^2 - rho I w^2]]

vanishes; at w = 0 it gives Engesser's buckling load.
"""
import numpy as np

import buckling3d_cases as C
from galerkin.mesh3d import box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU, B, RHO = C.E, C.NU, C.B, 7850.0
AREA, INERTIA = B * B, B ** 4 / 12
STEEL = dict(youngs_modulus=E, poisson_ratio=NU, mass_density=RHO)


def beam_omega2(slender, half_waves, force):
    """The lower root w^2 (rad/s)^2 of the reference determinant."""
    q = half_waves * np.pi / (B * slender)
    shear = C.KAPPA * C.G * AREA
    a = shear * q * q + force * q * q
    d = shear + E * INERTIA * (1 + force / (E * AREA)) * q * q
    ra, ri = RHO * AREA, RHO * INERTIA
    # ra ri w^4 - (a ri + d ra) w^2 + a d - (shear q)^2 = 0; the smaller root without cancellation
    p, c = a * ri + d * ra, a * d - (shear * q) ** 2
    return 2 * c / (p + np.sqrt(p * p - 4 * ra * ri * c))


def bar_supports(nodes, length):
    """(vibration supports, prestress supports) of a pinned bar along z."""
    z0, z1 = C.on_plane(nodes, 2, 0.0, length), C.on_plane(nodes, 2, length, length)
    pinned = {(int(i), c): 0.0 for i in np.concatenate([z0, z1]) for c in (0, 1)}
    o = C.at(nodes, 0, 0, 0, length)
    # Axially the bar is held at the centre of its middle section, where a bending mode has no axial motion.
    # Held at a corner instead, the bar bounces axially on that point and one mode of each bending pair couples to it.
    pinned[(C.at(nodes, B / 2, B / 2, length / 2, length), 2)] = 0.0
    top, x, y = C.at(nodes, 0, 0, length, length), C.at(nodes, B, 0, 0, length), C.at(nodes, 0, B, 0, length)
    free = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (top, 0): 0.0, (top, 1): 0.0, (x, 1): 0.0, (y, 0): 0.0}
    return pinned, free


def bar(slender, n, force, count=4, **material):
    """(mesh, result) of the pinned bar with n x n cells across under an axial force (N)."""
    length = B * slender
    mesh = QuadraticMesh3D.from_mesh(box_mesh(B, B, length, n, n, slender * n))
    pinned, free = bar_supports(mesh.nodes, length)
    s = force / AREA
    loads = {} if force == 0 else dict(traction={"z1": (0, 0, s), "z0": (0, 0, -s)}, prestress_displacement=free)
    return mesh, solve_prestressed_modes_3d(mesh, prescribed_displacement=pinned, mode_count=count,
                                            **{**STEEL, **material}, **loads)


def omega2(result):
    return (2 * np.pi * result.frequency) ** 2
