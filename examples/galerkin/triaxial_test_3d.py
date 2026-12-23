# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Triaxial test of a soil block: a constant confining pressure, then a rising axial strain (SI units)."""
import numpy as np

from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.mesh3d import box_mesh

E, NU = 1e9, .3
FRICTION, DILATION, COHESION = np.deg2rad(25), np.deg2rad(10), 1e6  # rad, rad, Pa


def triaxial(confinement, axial_strain, steps=5):
    """Axial stress (Pa) after each step; the first step is the confining pressure alone."""
    block = box_mesh(1., 1., 1., 1, 1, 1)
    supports = {(node, axis): 0. for axis, face in enumerate(("x0", "y0", "z0")) for node in block.boundary[face]}
    top = [(node, 0) for node in block.boundary["x1"]]
    # The moving face is held in every step, so the first case also gives it the strain of the confining pressure.
    squeezed = -confinement * (1 - 2 * NU) / E
    result = solve_drucker_prager_3d(
        block, youngs_modulus=E, poisson_ratio=NU, friction_angle=FRICTION, dilation_angle=DILATION,
        cohesion=COHESION, prescribed_displacement=supports,
        load_cases={"confinement": {"traction": {"y1": (0., -confinement, 0.), "z1": (0., 0., -confinement)},
                                    "prescribed_displacement": dict.fromkeys(top, squeezed)},
                    "axial": {"prescribed_displacement": dict.fromkeys(top, axial_strain)}},
        load_factors={"confinement": [1.] * (steps + 1), "axial": np.linspace(0, 1, steps + 1)})
    # The axial stress is the support force on the unit face x = 1.
    return result.reaction_force_history[:, block.boundary["x1"], 0].sum(axis=1)


if __name__ == "__main__":
    print("confinement (MPa)  axial stress after each step (MPa)                       Mohr-Coulomb (MPa)")
    for pressure in (0., 1e6, 3e6):
        limit = -pressure - 2 * (COHESION * np.cos(FRICTION) + pressure * np.sin(FRICTION)) / (1 - np.sin(FRICTION))
        path = "  ".join(f"{stress / 1e6:8.4f}" for stress in triaxial(pressure, -.02))
        print(f"{pressure / 1e6:17.1f}  {path}  {limit / 1e6:18.4f}")
