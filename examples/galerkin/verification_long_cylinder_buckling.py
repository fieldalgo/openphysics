# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A long cylinder pressed along its axis.

A steel cylinder (E = 207 GPa, nu = 0.3), 20.32 m long with a radius of 2.54 m and walls of 6.35 mm, buckles at a stress of 0.281 GPa with four waves around and
one half-wave along. Published: Timoshenko and Gere (1961), as tabulated by the Abaqus Benchmarks Guide 2016, 1.2.3; the next value for this sector
is 0.305 GPa. This is the load of the perfect cylinder. A real one can fail far below it.

A quarter of the circumference and half of the length are solved, both ends of each with symmetry.

    python examples/galerkin/verification_long_cylinder_buckling.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import parametric_shell_mesh
from galerkin.plate_shell_buckling import solve_shell_buckling
from verification_common import run

TITLE = "Buckling of a long cylinder under axial compression"
REFERENCE = {"critical stress": (0.281, "GPa"), "waves around": (4, ""), "half-waves along": (1, "")}
LADDER = (16, 32, 64)                       # cells around the quarter
CI_LADDER = LADDER[:2]
LENGTH, RADIUS, THICK = 20.32, 2.54, 6.35e-3


def solve(n):
    along = int(round(n*LENGTH/2/(RADIUS*np.pi/2)))
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], RADIUS*np.cos(p[:, 1]), RADIUS*np.sin(p[:, 1])], 1),
                                 u_range=(0.0, LENGTH/2), v_range=(0.0, np.pi/2), nx=along, ny=n)
    result = solve_shell_buckling(mesh, youngs_modulus=207e9, poisson_ratio=0.3, thickness=THICK,
                                  membrane_force_per_width=np.diag([-1.0, 0.0, 0.0]), mode_count=1,
                                  held={"left": ("uy", "uz", "rx"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")})
    x = mesh.nodes
    angle = np.arctan2(x[:, 2], x[:, 1])
    outward = (result.buckling_displacement[0, :len(x)]*np.column_stack([0*angle, np.cos(angle), np.sin(angle)])).sum(axis=1)
    order = np.lexsort((np.round(angle, 9), np.round(x[:, 0], 9)))
    shape = outward[order].reshape(along + 1, n + 1)
    weight = np.ones(n + 1)
    weight[[0, -1]] = 0.5
    station, turn = np.linspace(0.0, 1.0, along + 1), np.linspace(0.0, np.pi/2, n + 1)
    edge = np.ones(along + 1)
    edge[[0, -1]] = 0.5
    # the coefficient of each pair sin(m pi x / LENGTH) cos(k angle)
    size = {(k, m): abs((edge*np.sin(m*np.pi/2*station)) @ shape @ (weight*np.cos(k*turn)))/(2 if k == 0 else 1)
            for k in range(0, 21, 2) for m in range(1, 22, 2)}
    around, half_waves = max(size, key=size.get)
    return {"critical stress": float(result.load_factor[0]/THICK/1e9), "waves around": around, "half-waves along": half_waves}


if __name__ == '__main__':
    run(globals())
