# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Vibration of a blade on a spinning wheel.

A steel plate, 328 mm long, 28 mm wide and 3 mm thick, stands on the rim of a rigid wheel of radius 150 mm (E = 217 GPa, nu = 0.3, density 7850
kg/m^3). In case A it bends along the wheel's axis, in case B in the wheel's plane, where the centrifugal force also softens it. Published
first frequencies are a Rayleigh quotient (Lindberg, 1986, as quoted by the Abaqus Benchmarks Guide 2016, 1.4.7).

    python examples/galerkin/verification_rotating_blade.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import solve_rotating_modes_3d
from verification_common import run

TITLE = "Blade on a spinning wheel"
#: case: (rotation axis, {revolutions per second: published Hz}); the blade stands along y and its thickness lies along z
CASES = {"A": ((0.0, 0.0, 1.0), {25: 41.74, 50: 72.10, 75: 104.27}), "B": ((1.0, 0.0, 0.0), {25: 33.42, 50: 51.95, 75: 72.44})}
REFERENCE = {"at rest": (23.68, "Hz")} | {f"case {case}, {speed} rev/s": (value, "Hz")
                                          for case, (_, row) in CASES.items() for speed, value in row.items()}
LADDER = ((10, 1), (20, 2), (40, 2))        # cells along and across
CI_LADDER = LADDER[:1]
LENGTH, WIDTH, THICK, RIM = 0.328, 0.028, 0.003, 0.150


def solve(level):
    box = box_mesh(WIDTH, LENGTH, THICK, level[1], level[0], 1)
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(box.nodes + (-WIDTH/2, RIM, -THICK/2), box.tets, tagged_faces=box.tagged_faces))
    clamp = {(int(n), axis): 0.0 for n in np.flatnonzero(np.abs(mesh.nodes[:, 1] - RIM) < 1e-9) for axis in range(3)}

    def first(axis, speed):
        return float(solve_rotating_modes_3d(
            mesh, youngs_modulus=217e9, poisson_ratio=0.3, mass_density=7850.0, prescribed_displacement=clamp,
            rotation_axis=axis, position=(0.0, 0.0, 0.0), angular_velocity=2*np.pi*speed, mode_count=1).frequency[0])
    return {"at rest": first((0.0, 0.0, 1.0), 0.0)} | {f"case {case}, {speed} rev/s": first(axis, speed)
                                                      for case, (axis, row) in CASES.items() for speed in row}


if __name__ == '__main__':
    run(globals())
