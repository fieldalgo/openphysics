# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 3D double cantilever beam that peels open along a cohesive interface.

Two arms (20 mm long, 6 mm wide, 1.95 mm thick, E = 100 MPa, nu = 0) are bonded except for the first 5 mm (strength 3 MPa, fracture energy 1.8 N/mm) and pulled
apart at their ends. The reference values are another program's solutions, not measurements: Code_Aster, validation manual V6.04.199 (SSNV199), models E
and F with quadratic elements. The force on an arm is compared at the openings of each arm that the manual lists. Its input gives the half model that it
solves 0.9 N/mm, so the whole interface has twice that.

    python examples/galerkin/verification_cohesive_beam.py [--quick | --smoke]
"""
import numpy as np

from galerkin.cohesive_zone3d import CohesiveLaw3D, solve_cohesive_zone_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from verification_common import run

TITLE = "Peeling of a 3D double cantilever beam"
REFERENCE_KIND = "Code_Aster"
#: opening of an arm in mm: force on the arm in N
MODELS = {"E": {5.00829: 6.78854, 6.97298: 5.75772, 9.12554: 4.93281}, "F": {4.85116: 6.89090, 6.74636: 5.83393, 8.92820: 5.06475}}
REFERENCE = {f"model {model}, {opening:.3f} mm": (force, "N") for model, row in MODELS.items() for opening, force in row.items()}
LADDER = (1.0, 0.5)                         # element length along the beam, mm
CI_LADDER = LADDER[:1]
MM, LENGTH, WIDTH, ARM, CRACK = 1e-3, 20.0, 6.0, 1.95, 5.0
# the reference's law is rigid until it softens; this one starts to soften at a thousandth of the final opening
LAW = CohesiveLaw3D(cohesive_stiffness=2.5e12, cohesive_normal_strength=3e6, cohesive_shear_strength=3e6, mode_i_fracture_energy=1800.0,
                    mode_ii_fracture_energy=1800.0)


def beam(size):
    """Two arms with their own nodes on the plane z = 0; the tags are the two faces of that plane."""
    cells = int(round(LENGTH/size)), 2, max(1, int(round(1/size)))
    upper = box_mesh(LENGTH*MM, WIDTH*MM, ARM*MM, *cells)
    count = len(upper.nodes)
    mirrored = upper.nodes*(1.0, 1.0, -1.0)
    tets = np.vstack([upper.tets, upper.tets[:, [0, 2, 1, 3]] + count])
    bottom = upper.tagged_faces['z0']
    solid = Mesh3D(np.vstack([upper.nodes, mirrored]), tets)
    faces = solid.outward_boundary_faces()
    # the pairs of triangles in one order: each face of the upper arm and its mirror image
    key = {tuple(sorted(face)): face for face in faces.tolist()}
    above = np.array([key[tuple(sorted(face))] for face in bottom.tolist()])
    below = np.array([key[tuple(sorted(node + count for node in face))] for face in bottom.tolist()])
    bonded = {tuple(sorted(face)) for face in np.vstack([above, below]).tolist()}
    free = np.array([face for name, face in key.items() if name not in bonded])
    return Mesh3D(solid.nodes, solid.tets, tagged_faces={'lower': below, 'upper': above, 'free': free})


def solve(size):
    mesh = QuadraticMesh3D.from_mesh(beam(size))
    x, y, z = mesh.nodes.T/MM
    near = lambda value, target: np.abs(value - target) < 1e-7
    top = np.zeros(mesh.num_nodes, bool)
    top[np.unique(mesh.tets[mesh.nodes[mesh.tets][:, :, 2].mean(axis=1) > 0])] = True
    ends = {sign: np.flatnonzero(near(x, 0) & near(z, 0) & (top if sign > 0 else ~top)) for sign in (1, -1)}
    pattern = {}
    for sign, nodes in ends.items():                    # a line load: Simpson's weights on each edge of the line
        nodes = nodes[np.argsort(y[nodes])]
        weight = np.where(np.arange(len(nodes)) % 2 == 1, 4.0, 2.0)
        weight[[0, -1]] = 1.0
        pattern |= {(int(node), 2): sign*w for node, w in zip(nodes, weight/weight.sum())}
    # the two loads balance: these supports only stop the rigid motions
    held = {(int(i), 2): 0.0 for i in np.flatnonzero(near(z, -ARM) & (near(x, LENGTH) | near(x, LENGTH/2)))}
    held |= {(int(i), 0): 0.0 for i in ends[-1]} | {(int(i), 1): 0.0 for i in np.flatnonzero(near(y, 0))}
    broken = (mesh.nodes[mesh.tagged_faces['lower'][:, :3], 0].mean(axis=1) < CRACK*MM).astype(float)
    listed = sorted(opening for row in MODELS.values() for opening in row)
    openings = np.unique(np.concatenate([np.arange(0.02, 0.4, 0.06), np.arange(0.4, listed[-1], 0.2), listed]))
    result = solve_cohesive_zone_3d(mesh, youngs_modulus=100e6, poisson_ratio=0.0, cohesive_interface=('lower', 'upper'), cohesive_law=LAW,
                                    prescribed_displacement=held, load_pattern=pattern, control_pattern=pattern,
                                    control_displacement=2*openings*MM, initial_damage=broken)
    at = dict(zip(openings.tolist(), result.force.tolist()))
    return {f"model {model}, {opening:.3f} mm": at[opening] for model, row in MODELS.items() for opening in row}


if __name__ == '__main__':
    run(globals())
