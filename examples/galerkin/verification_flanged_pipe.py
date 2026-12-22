# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""End correction of a pipe that opens in a wide flange.

A sound wave leaves a pipe of radius a through its open end into the half space in front of a rigid wall. The air in front of the
opening moves along, as if the pipe were longer by l. At low frequency l/a = 0.8216 (A. N. Norris and I. C. Sheng, J. Sound Vib.
135, 85-93, 1989, as quoted in arXiv:2612.01816). Here ka = 0.05.

A quarter is solved. The mesh follows oblate spheroidal coordinates: its layers open from the flat mouth to a sphere of radius
10 a and crowd at the sharp rim. On that sphere the impedance of an outgoing spherical wave ends the model.

    python examples/galerkin/verification_flanged_pipe.py [--quick | --smoke]
"""
import numpy as np

from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, OUTWARD_FACES
from verification_common import run

TITLE = "End correction of a flanged pipe"
REFERENCE = {"l/a": (0.8216, "")}
LADDER = (4, 8, 16)                         # elements along the radius
CI_LADDER = LADDER[:2]
RADIUS, PIPE, SPHERE, KA = 1.0, 4.0, 10.0, 0.05            # lengths in units of a
DENSITY, SPEED = 1.2, 343.0


def pipe_and_half_space(n):
    # the quarter disc: ring k has k segments; the rings crowd at the rim
    i, j = (v.ravel() for v in np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij'))
    keep = i + j <= n
    rim_first = np.argsort(-(i + j)[keep], kind='stable')      # so that no tetrahedron is flat where the shells meet
    i, j = i[keep][rim_first], j[keep][rim_first]
    index = -np.ones((n + 2, n + 2), dtype=int)
    index[i, j] = np.arange(len(i))
    rise = np.pi/2*(i + j)/n                # 0 on the axis, 90 degrees at the rim
    angle = np.pi/2*j/np.maximum(i + j, 1)
    across, along = np.where(i + j == n, 1.0, np.sin(rise)), np.where(i + j == n, 0.0, np.cos(rise))
    side_x, side_y = np.where(i == 0, 0.0, np.cos(angle)), np.where(j == 0, 0.0, np.sin(angle))
    up, down = i + j < n, i + j < n - 1
    disc = np.vstack([np.column_stack([index[i[up], j[up]], index[i[up] + 1, j[up]], index[i[up], j[up] + 1]]),
                      np.column_stack([index[i[down] + 1, j[down]], index[i[down] + 1, j[down] + 1], index[i[down], j[down] + 1]])])
    disc = np.sort(disc, axis=1)
    # layers: down the pipe, finer at the mouth, then outwards in spheroidal shells
    depth = np.arcsinh(PIPE*n/2)
    inside = [-2.0/n*np.sinh(depth*(1 - s)) for s in np.linspace(0.0, 1.0, int(np.ceil(1.5*depth)) + n)]
    layers = [np.column_stack([across*side_x, across*side_y, np.full(len(i), z)]) for z in inside]
    last = np.arccosh(SPHERE)
    for mu in np.linspace(0.0, last, int(np.ceil(last*n/np.pi*2)) + 1)[1:]:
        flat = np.sinh(mu)*(1.0 + (SPHERE/np.sinh(last) - 1.0)*mu/last)
        layers.append(np.column_stack([np.cosh(mu)*across*side_x, np.cosh(mu)*across*side_y, flat*along]))
    size = len(i)
    a = np.concatenate([disc + size*k for k in range(len(layers) - 1)])
    b = a + size                            # each prism in three tetrahedra; sorted corners make neighbours agree
    tets = np.vstack([np.column_stack([a[:, 0], a[:, 1], a[:, 2], b[:, 2]]), np.column_stack([a[:, 0], a[:, 1], b[:, 1], b[:, 2]]),
                      np.column_stack([a[:, 0], b[:, 0], b[:, 1], b[:, 2]])])
    nodes = np.vstack(layers)
    turned = np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]]) < 0
    tets[turned] = tets[turned][:, [0, 2, 1, 3]]
    # the faces that belong to one tetrahedron only, wound outwards
    faces = tets[:, OUTWARD_FACES].reshape(-1, 3)
    _, where, count = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
    faces = faces[count[where.reshape(-1)] == 1]
    piston, sphere = (faces < size).all(axis=1), (faces >= size*(len(layers) - 1)).all(axis=1)
    return Mesh3D(nodes, tets, tagged_faces={'piston': faces[piston], 'sphere': faces[sphere],
                                             'rigid': faces[~piston & ~sphere]}), disc


def solve(n):
    mesh, disc = pipe_and_half_space(n)
    k = KA/RADIUS
    spherical = DENSITY*SPEED*1j*k*SPHERE/(1j*k*SPHERE - 1)
    result = solve_acoustic_pressure_3d(mesh, frequency=k*SPEED/(2*np.pi), mass_density=DENSITY, speed_of_sound=SPEED,
                                        outward_normal_velocity={'piston': -1.0}, specific_acoustic_impedance={'sphere': spherical})
    pressure = np.asarray(result.acoustic_pressure).reshape(-1)
    p = mesh.nodes[disc]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)/2
    drive = np.sum(area*pressure[disc].mean(axis=1))/area.sum()/(DENSITY*SPEED)       # p/(rho c v) at the piston
    turn = np.tan(k*PIPE)
    mouth = (drive + 1j*turn)/(1 + 1j*drive*turn)                                     # the same at the open end
    return {"l/a": float(-mouth.imag/KA), "resistance over (ka)^2/2": float(mouth.real/(KA**2/2))}


if __name__ == '__main__':
    run(globals())
