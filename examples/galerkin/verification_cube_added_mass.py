# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Added mass of a rigid cube that oscillates in an unbounded fluid.

At low frequency the fluid around a small oscillating body acts as extra mass. For the cube, a potential-flow integral
equation gives the polarizability -1.638415712936517 of a cube of zero permittivity (J. Helsing and K.-M. Perfekt, arXiv:1203.5997, Table 1).
The same boundary value problem describes the flow: the added mass is 0.638416 times the mass of the displaced fluid (0.5 for a sphere).

The surface alone is meshed. The cube has a side of 1 m and k a = 0.02.

    python examples/galerkin/verification_cube_added_mass.py [--quick | --smoke]
"""
import numpy as np

from galerkin.acoustics3d_boundary import ClosedSurface3D, solve_acoustic_exterior_3d
from verification_common import run

TITLE = "Added mass of an oscillating cube"
REFERENCE = {"added mass": (0.638415712936517, "of the displaced mass")}
LADDER = (4, 8, 16, 24)                     # cells along an edge
CI_LADDER = LADDER[:2]
DENSITY, SOUND, WAVENUMBER = 1.2, 340.0, 0.02


def cube(n):
    """Six faces of n x n squares, two triangles each, wound so that the normals point out of the cube."""
    line = np.linspace(-0.5, 0.5, n + 1)
    points, triangles = [], []
    for axis in range(3):
        for side in (-0.5, 0.5):
            u, v = np.meshgrid(line, line, indexing='ij')
            face = np.empty((u.size, 3))
            face[:, axis], face[:, (axis + 1) % 3], face[:, (axis + 2) % 3] = side, u.ravel(), v.ravel()
            ids = np.arange(u.size).reshape(n + 1, n + 1)
            a, b, c, d = (w.ravel() for w in (ids[:-1, :-1], ids[1:, :-1], ids[1:, 1:], ids[:-1, 1:]))
            both = np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
            triangles.append((both if side > 0 else both[:, ::-1]) + sum(map(len, points)))
            points.append(face)
    points = np.vstack(points)
    _, first, inverse = np.unique(np.rint(points*n*2).astype(int), axis=0, return_index=True, return_inverse=True)
    return ClosedSurface3D(points[first], inverse.ravel()[np.vstack(triangles)])


def solve(n):
    surface = cube(n)
    corner = surface.nodes[surface.triangles]
    area = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])/2      # vectors, into the fluid
    normal = area/np.linalg.norm(area, axis=1)[:, None]
    omega = WAVENUMBER*SOUND
    result = solve_acoustic_exterior_3d(surface, frequency=omega/(2*np.pi), mass_density=DENSITY, speed_of_sound=SOUND,
                                        outward_normal_velocity=-normal[:, 0].astype(complex))     # 1 m/s along x
    # the force of the fluid on the body is -(added mass) dU/dt, with dU/dt = -i omega U
    force = -np.sum(result.acoustic_pressure[surface.triangles].mean(axis=1)*area[:, 0])
    return {"added mass": float((force/(1j*omega)).real/DENSITY)}


if __name__ == '__main__':
    run(globals())
