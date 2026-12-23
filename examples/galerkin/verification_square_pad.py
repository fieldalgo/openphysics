# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Settlement of a large block under a square pad.

A square of side 2a on the flat top of an elastic block carries a uniform pressure p. Published: Steinbrenner's factors for a half-space as tabulated by J. E. Bowles, Foundation
Analysis and Design, table 5-2. With s = p (1 - nu^2)/E times the side of the loaded rectangle and I = I1 + I2 (1 - 2 nu)/(1 - nu), a corner settles s I more than the point at the
depth of I1 and I2 below it. The centre is the corner of four squares of side a. The adaptive solver meets the edge of the pad, where the shear is singular.

The block (32a) is not a half-space. Only differences of settlement are compared, which hardly feel its distant base.

    python examples/galerkin/verification_square_pad.py [--quick | --smoke]
"""
import numpy as np

from galerkin.adaptive_elasticity3d import solve_elasticity_adaptive_3d
from galerkin.coupling.transfer3d import interpolate_points
from galerkin.mesh3d import box_mesh
from verification_common import run

TITLE = "Square pad on a large block"
NU, SIZE = 0.3, 32.0                        # a = 1, p = 1, E = 1
FACTOR = (1 - 2*NU)/(1 - NU)
REFERENCE = {"centre minus a below": (4*(0.142 + 0.083*FACTOR), "a p (1 - nu^2)/E"), "centre minus 2a below": (4*(0.285 + 0.064*FACTOR), "a p (1 - nu^2)/E"),
             "centre minus corner": (4*0.560 - 2*0.560, "a p (1 - nu^2)/E")}
LADDER = (5000, 15000, 45000)               # nodes at which the refinement stops
CI_LADDER = LADDER[:1]


def solve(limit):
    result = solve_elasticity_adaptive_3d(
        box_mesh(SIZE, SIZE, SIZE, 8, 8, 8), youngs_modulus=1.0, poisson_ratio=NU, relative_tolerance=1e-6, node_count_limit=limit,
        prescribed_displacement={("z0", 0): 0.0, ("z0", 1): 0.0, ("z0", 2): 0.0, ("x0", 0): 0.0, ("y0", 1): 0.0},
        traction={"z1": lambda points, normals: np.outer((points[:, 0] < 1) & (points[:, 1] < 1), [0.0, 0.0, -1.0])})
    points = np.array([[0, 0, SIZE], [0, 0, SIZE - 1], [0, 0, SIZE - 2], [1, 1, SIZE]], dtype=float)
    centre, one, two, corner = -interpolate_points(result.mesh, result.displacement[:, 2], points).values/(1 - NU**2)
    return {"centre minus a below": float(centre - one), "centre minus 2a below": float(centre - two), "centre minus corner": float(centre - corner),
            "nodes": int(result.mesh.num_nodes), "solves": len(result.history)}


if __name__ == '__main__':
    run(globals())
