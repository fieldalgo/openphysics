# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Vibration of a deep beam assembled from reduced parts (NAFEMS test 5 with Craig-Bampton substructures).

The beam of NAFEMS test 5, 10 m long with a 2 x 2 m section and simply supported (E = 200 GPa, nu = 0.3, density 8000 kg/m^3), is cut into
five bodies of 2 m. Each is reduced once to its cut faces and 20 modes: a left end, a right end, and one middle part that is used
three times. Published first bending frequency (NAFEMS R0016, 1993, as quoted by the Abaqus Benchmarks Guide 2016, 4.5.1): 42.650 Hz.

As in verification_deep_beam_vibration.py a quarter of the section is solved: bending is antisymmetric about the neutral plane and
symmetric about mid-width.

    python examples/galerkin/verification_assembled_beam.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.substructuring3d import reduce_substructure_3d, solve_assembled_modes_3d
from verification_common import held_on, run

TITLE = "NAFEMS test 5 assembled from reduced parts"
REFERENCE = {"assembled": (42.650, "Hz"), "whole": (42.650, "Hz")}
LADDER = (2, 4, 8)                          # cells per metre
CI_LADDER = LADDER[:2]
PIECE, PIECES, HALF, MODES = 2.0, 5, 1.0, 20
STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=8000.0)
SYMMETRY = [(1, 0.0, (0, 2)), (2, 0.0, (2,))]


def solve(n, with_whole=True):
    mesh = box_mesh(PIECE, HALF, HALF, 2*n, n, n)
    part = {}
    for name, faces, support in (("left", ('x1',), [(0, 0.0, (1, 2))]), ("middle", ('x0', 'x1'), []),
                                 ("right", ('x0',), [(0, PIECE, (1, 2))])):
        part[name] = reduce_substructure_3d(mesh, interface_nodes={face: mesh.boundary[face] for face in faces}, mode_count=MODES,
                                            prescribed_displacement=held_on(mesh, SYMMETRY + support), **STEEL)
    order = ["left"] + ["middle"]*(PIECES - 2) + ["right"]
    assembled = solve_assembled_modes_3d(
        [part[name] for name in order], connections=[((i, 'x1'), (i + 1, 'x0')) for i in range(PIECES - 1)], mode_count=1,
        placements=[(np.eye(3), np.array([PIECE*i, 0.0, 0.0])) for i in range(PIECES)])
    values = {"assembled": float(assembled.frequency[assembled.rigid_mode_count])}
    if with_whole:
        beam = box_mesh(PIECE*PIECES, HALF, HALF, 2*n*PIECES, n, n)
        held = held_on(beam, SYMMETRY + [(0, 0.0, (1, 2)), (0, PIECE*PIECES, (1, 2))])
        values["whole"] = float(solve_structural_modes_3d(beam, prescribed_displacement=held, mode_count=1, **STEEL).frequency[0])
    return values


if __name__ == '__main__':
    run(globals())
