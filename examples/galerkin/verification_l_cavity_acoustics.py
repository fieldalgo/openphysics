# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acoustic modes of an L-shaped cavity with pressure-release sides.

The cross-section is the square (-1, 1)^2 without its quarter [0, 1]^2, with p = 0 on its sides. The two ends are rigid,
so the lowest modes do not vary along the depth and k^2 = (2 pi f/c)^2 are the eigenvalues of the Laplacian of the L.
Published values: 9.63972384, 15.19725193 and 2 pi^2 = 19.73920880 (as listed in arXiv:2512.15314, section 6.2).

The first mode is singular at the inner corner, so its value converges more slowly than the third, which is smooth.

    python examples/galerkin/verification_l_cavity_acoustics.py [--quick | --smoke]
"""
import numpy as np

from galerkin.acoustics3d import solve_acoustic_modes_3d
from galerkin.mesh3d import Mesh3D, tag_faces_by_node_sets
from verification_common import carved_box, run

TITLE = "L-shaped cavity with pressure-release sides: acoustic modes"
REFERENCE = {"k^2 of mode 1": (9.63972384, "1/m^2"), "k^2 of mode 2": (15.19725193, "1/m^2"),
             "k^2 of mode 3": (19.73920880, "1/m^2")}
LADDER = (8, 16, 32)                        # elements per metre
CI_LADDER = LADDER[:2]
SPEED = 343.0


def solve(n):
    x = np.linspace(-1.0, 1.0, 2*n + 1)
    mesh = carved_box(x, x, (0.0, 1.0/n), lambda c: ~((c[:, 0] > 0) & (c[:, 1] > 0)))
    px, py = mesh.nodes[:, 0], mesh.nodes[:, 1]
    sides = {'x-': px == -1, 'x+': px == 1, 'y-': py == -1, 'y+': py == 1, 'inner x': (px == 0) & (py >= 0),
             'inner y': (py == 0) & (px >= 0)}
    ends = {'z-': mesh.nodes[:, 2] == 0, 'z+': mesh.nodes[:, 2] > 0}
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tag_faces_by_node_sets(
        mesh, {name: np.flatnonzero(on) for name, on in (sides | ends).items()}))
    modes = solve_acoustic_modes_3d(mesh, mass_density=1.2, speed_of_sound=SPEED, mode_count=3,
                                    prescribed_acoustic_pressure={name: 0.0 for name in sides})
    return {f"k^2 of mode {i + 1}": float((2*np.pi*f/SPEED)**2) for i, f in enumerate(modes.frequency)}


if __name__ == '__main__':
    run(globals())
