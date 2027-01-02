# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Modes of a free steel block with two identical aluminium arms; the arm is reduced once (SI units).

The table shows how the modes settle with the number of kept modes, on one coarse mesh. The arms are two linear
elements thick and too stiff in bending: on finer meshes the first elastic mode falls from 2462 Hz to about 1945 Hz.
"""
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.substructuring3d import reduce_substructure_3d, solve_assembled_modes_3d

QUARTER_TURN = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])  # 90 degrees about z


def frame_modes(kept):
    base = box_mesh(.06, .06, .02, 6, 6, 2, diagonals="alternating")
    arm = box_mesh(.09, .02, .02, 9, 2, 2, diagonals="alternating")
    placements = [None, (np.eye(3), [.06, .02, 0.]), (QUARTER_TURN, [.04, .06, 0.])]

    # The block's nodes under each placed arm root.
    root = arm.boundary["x0"]
    under = {}
    for name, (rotation, translation) in zip(("east", "north"), placements[1:]):
        points = arm.nodes[root] @ rotation.T + translation
        under[name] = np.array([np.argmin(np.linalg.norm(base.nodes - p, axis=1)) for p in points])

    block = reduce_substructure_3d(base, youngs_modulus=200e9, poisson_ratio=.29, mass_density=7850.,
                                   interface_nodes=under, mode_count=kept)
    bar = reduce_substructure_3d(arm, youngs_modulus=70e9, poisson_ratio=.33, mass_density=2700.,
                                 interface_nodes={"root": root}, mode_count=kept)
    return solve_assembled_modes_3d([block, bar, bar], placements=placements, mode_count=4,
                                    connections=[((0, "east"), (1, "root")), ((0, "north"), (2, "root"))])


if __name__ == "__main__":
    print("kept modes  retained limit (Hz)  rigid  first four elastic modes (Hz)")
    for kept in (0, 5, 10, 20, 40):
        modes = frame_modes(kept)
        elastic = modes.frequency[modes.rigid_mode_count:]
        print(f"{kept:10d}  {modes.retained_frequency_limit:19.0f}  {modes.rigid_mode_count:5d}  "
              + "  ".join(f"{f:8.2f}" for f in elastic))
