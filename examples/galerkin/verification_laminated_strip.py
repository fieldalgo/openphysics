# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A laminated strip under three-point bending, every ply a solid (NAFEMS R0031, test 1).

The strip is 50 x 10 x 1 mm with plies 0/90/0/90/0/90/0 of 0.1, 0.1, 0.1, 0.4, 0.1, 0.1 and 0.1 mm, on supports at x = 10 and 40 mm, with 10 N/mm
across its top at x = 25 mm. Along the fibre E = 100 GPa, across it 5 GPa. Values of the NAFEMS report R0031 (1995) as quoted
by the Abaqus Benchmarks Guide 2016, 4.9.1, for the middle of the lower face: bending stress 684 MPa, deflection -1.06 mm. They come from
laminate theory, so a solid model need not reach them exactly.

A quarter is solved. The line load is spread over 0.5 mm on each side of the middle.

    python examples/galerkin/verification_laminated_strip.py [--quick | --smoke]
"""
import numpy as np

from galerkin.anisotropic_material import orthotropic_elasticity_tensor, rotate_elasticity_tensor
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from verification_common import carved_box, run

TITLE = "NAFEMS R0031 test 1: laminated strip in three-point bending"
REFERENCE = {"bending stress": (684.0, "MPa"), "deflection": (-1.06, "mm")}
LADDER = (1, 2, 4)                          # the in-plane cell is 2.5 mm divided by the level
CI_LADDER = (1,)
MM = 1e-3
PLY = orthotropic_elasticity_tensor(youngs_modulus=(100e9, 5e9, 5e9), poisson_ratio=(0.4, 0.3, 0.3), shear_modulus=(3e9, 2e9, 2e9))
ACROSS = rotate_elasticity_tensor(elasticity_tensor=PLY, orientation=np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]]))
LEVELS = np.array([0.0, 0.1, 0.2, 0.3, 0.7, 0.8, 0.9, 1.0])*MM
ANGLES = (0, 90, 0, 90, 0, 90, 0)
MIDDLE, SUPPORT, LOADED = 25*MM, 10*MM, 0.5*MM


def quarter(level):
    """x from the free end to the middle, y from mid-width to the edge, z from the lower face."""
    cells = lambda a, b, size: np.linspace(a, b, max(1, int(np.ceil((b - a)/size - 1e-9))) + 1)
    size = 2.5*MM/level
    x = np.concatenate([cells(0.0, SUPPORT, size), cells(SUPPORT, MIDDLE - LOADED, size)[1:], cells(MIDDLE - LOADED, MIDDLE, size)[1:]])
    z = cells(0.0, 1.0*MM, 0.1*MM/max(1, level//2))
    mesh = carved_box(x, cells(0.0, 5.0*MM, size), z, lambda p: np.ones(len(p), bool))
    faces = mesh.outward_boundary_faces()
    centre = mesh.nodes[faces].mean(axis=1)
    top = (np.abs(centre[:, 2] - 1.0*MM) < 1e-9) & (centre[:, 0] > MIDDLE - LOADED)
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces={'load': faces[top], 'rest': faces[~top]})


def solve(level):
    linear = quarter(level)
    mesh = QuadraticMesh3D.from_mesh(linear)
    ply = np.searchsorted(LEVELS, linear.nodes[linear.tets].mean(axis=1)[:, 2]) - 1
    stiffness = np.array([PLY if angle == 0 else ACROSS for angle in ANGLES])[ply]
    on = lambda axis, value: np.flatnonzero(np.abs(mesh.nodes[:, axis] - value) < 1e-9)
    held = {(int(i), 0): 0.0 for i in on(0, MIDDLE)} | {(int(i), 1): 0.0 for i in on(1, 0.0)}
    held |= {(int(i), 2): 0.0 for i in np.intersect1d(on(0, SUPPORT), on(2, 0.0))}
    result = solve_elasticity_3d(mesh, elasticity_tensor=stiffness, prescribed_displacement=held,
                                 traction={'load': (0.0, 0.0, -10.0/MM/(2*LOADED))})
    centre = linear.nodes[linear.tets].mean(axis=1)
    size = 2.5*MM/level
    near = np.flatnonzero((ply == 0) & (centre[:, 0] > MIDDLE - LOADED - size) & (centre[:, 1] < 2.5*MM))
    # the element stresses of the lowest ply next to the middle, carried to the point E by a plane fit
    fit = np.column_stack([np.ones(len(near)), MIDDLE - centre[near, 0], centre[near, 1], centre[near, 2]])
    stress = np.linalg.lstsq(fit/np.abs(fit).max(axis=0), result.stress[near, 0, 0], rcond=None)[0][0]
    point = np.argmin(np.linalg.norm(mesh.nodes - (MIDDLE, 0.0, 0.0), axis=1))
    return {"bending stress": float(stress/1e6), "deflection": float(result.displacement[point, 2]/MM)}


if __name__ == '__main__':
    run(globals())
