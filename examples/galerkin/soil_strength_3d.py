# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Strength of a soil block from the three Drucker-Prager cones against Mohr-Coulomb (SI units)."""
import numpy as np

from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.mesh3d import box_mesh

FRICTION, DILATION, COHESION = np.deg2rad(25), np.deg2rad(10), 1e6  # rad, rad, Pa


def strength(cone, axial_strain):
    """Axial stress (Pa) at ``axial_strain`` with free side faces."""
    block = box_mesh(1., 1., 1., 1, 1, 1)
    supports = {(node, axis): 0. for axis, face in enumerate(("x0", "y0", "z0")) for node in block.boundary[face]}
    supports |= {(node, 0): axial_strain for node in block.boundary["x1"]}
    result = solve_drucker_prager_3d(block, youngs_modulus=1e9, poisson_ratio=.3, friction_angle=FRICTION,
                                     dilation_angle=DILATION, cohesion=COHESION, cone=cone,
                                     prescribed_displacement=supports, load_factors=np.linspace(0, 1, 6)[1:])
    return result.stress[0, 0, 0]


if __name__ == "__main__":
    exact = [sign * 2 * COHESION * np.cos(FRICTION) / (1 + sign * np.sin(FRICTION)) for sign in (-1, 1)]
    print("cone          compression (MPa)  tension (MPa)")
    for cone in ("compression", "tension", "plane_strain"):
        print(f"{cone:12s}  {strength(cone, -.01) / 1e6:17.4f}  {strength(cone, .01) / 1e6:13.4f}")
    print(f"Mohr-Coulomb  {exact[0] / 1e6:17.4f}  {exact[1] / 1e6:13.4f}")
