# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The force of a solved 3D flow on the walls it touches, as nodal forces for linear tetrahedra on the other side.

Package-private (``galerkin.kernels`` re-exports it). The force is read from the flow's own discrete momentum equations, as
``galerkin.fsi3d_transient`` reads it, not from stresses at the wall: pressure and friction together balance the momentum the
solved flow carries, and the value converges faster than the wall stress does.
"""
from dataclasses import dataclass

import numpy as np

from . import _fsi3d_common as _shared
from . import _navier_stokes3d_common as ns_common
from . import _stokes3d_common as common
from ._elasticity3d import outward_normals


@dataclass(frozen=True)
class WallForce:
    """``vertices`` (n,) of the flow's mesh on the wall, in increasing order; ``force`` (n, 3) in N, the force of the fluid on
    what lies behind the wall, int t phi_a dS with the linear shape functions phi_a; ``pressure_force`` (n, 3), the part of the
    pressure alone, int p n phi_a dS with n out of the fluid. Friction is the difference.

    The same force with the quadratic shape functions, for ten-node tetrahedra: ``corner_force`` (n, 3) at ``vertices`` and
    ``midpoint_force`` (m, 3) at the midpoints of the wall's edges, whose end vertices are ``ends`` (m, 2)."""

    vertices: np.ndarray
    force: np.ndarray
    pressure_force: np.ndarray
    corner_force: np.ndarray
    ends: np.ndarray
    midpoint_force: np.ndarray


def wall_force_3d(flow, tag, *, dynamic_viscosity, prescribed_velocity, traction=None, body_force_density=None, mass_density=None):
    """``WallForce`` of ``flow`` (a ``Stokes3DResult`` or ``NavierStokes3DResult``) on its face tag ``tag``, which the solve held
    at a prescribed velocity. The other arguments are those the flow was solved with (``mass_density`` None: Stokes).

    The momentum equations' residual at a held node is the force of the boundary on the fluid. Where a wall node also lies on
    another face with a prescribed velocity, that face's own stress is taken off. An edge midpoint hands half its force to each
    end, as the linear shape functions do, so the sum and the moment of the forces are those of the flow."""
    mesh = flow.mesh
    problem = common.Problem(mesh, common.viscosity(mesh, dynamic_viscosity))
    u, pressure = np.asarray(flow.velocity, dtype=float), np.asarray(flow.pressure, dtype=float)
    residual = problem.A @ u.ravel() + problem.B.T @ pressure
    residual -= problem.body_load(body_force_density) + problem.traction_load(traction)
    if mass_density is not None:
        residual += _convection(problem, ns_common.density(mesh, mass_density), u.ravel())
    faces = np.asarray(mesh.tagged_faces[tag], dtype=np.int64)
    wall = np.unique(faces)
    others, held = _faces_beside(mesh, wall, {t: v for t, v in prescribed_velocity.items() if t != tag})
    share = np.zeros((mesh.num_nodes, 3))
    if len(others):
        owner = _shared.owning_tets(mesh, others)[0]
        share = _shared.wall_share(mesh, u, pressure, problem.viscosity[owner][:, None, None, None], others, held)
    on_fluid = np.zeros((mesh.num_nodes, 3))
    on_fluid[wall] = residual.reshape(-1, 3)[wall] - share[wall]
    vertices = np.unique(faces[:, :3])
    midpoints = np.unique(faces[:, 3:])
    return WallForce(vertices, -_to_vertices(mesh, on_fluid)[vertices], _pressure_force(mesh.linear_mesh, faces[:, :3], pressure)[vertices],
                     -on_fluid[vertices], np.asarray(mesh.edges, dtype=np.int64)[midpoints - problem.nv], -on_fluid[midpoints])


def _to_vertices(mesh, nodal):
    """Forces at the P2 nodes as forces at the vertices: half of a midpoint's to each end of its edge."""
    n = mesh.linear_mesh.num_nodes
    out = nodal[:n].copy()
    for end in np.asarray(mesh.edges, dtype=np.int64).T:
        np.add.at(out, end, 0.5 * nodal[n:])
    return out


def _convection(problem, density, u):
    """The entries int rho N_a (u . grad) u of the momentum equations."""
    class _Solved:                                                       # what ``System`` reads of a ``common.Setup``
        pass
    setup = _Solved()
    setup.problem = problem
    return ns_common.System(setup, density).oseen(u) @ u


def _faces_beside(mesh, wall, prescribed):
    """(faces (F, 6), held (F, 3)): the faces of the tags ``prescribed`` that touch a node of ``wall``, and the velocity
    components each holds."""
    on_wall = np.zeros(mesh.num_nodes, dtype=bool)
    on_wall[wall] = True
    faces, held = [np.zeros((0, 6), dtype=np.int64)], [np.zeros((0, 3), dtype=bool)]
    for tag, value in prescribed.items():
        f = np.asarray(mesh.tagged_faces[tag], dtype=np.int64)
        f = f[on_wall[f].any(axis=1)]
        mask = np.isin(np.arange(3), _shared.held_components(value))
        faces.append(f)
        held.append(np.broadcast_to(mask, (len(f), 3)))
    return np.concatenate(faces), np.concatenate(held)


def _pressure_force(linear, faces, pressure):
    """int p n phi_a dS at every vertex, exact for the linear pressure."""
    p = np.asarray(linear.nodes, dtype=float)[faces]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
    vector = area[:, None] * outward_normals(np.asarray(linear.nodes, dtype=float), np.asarray(linear.tets), faces)
    at = pressure[faces]
    out = np.zeros((linear.num_nodes, 3))
    np.add.at(out, faces, (at.sum(axis=1, keepdims=True) + at)[:, :, None] / 12 * vector[:, None])
    return out
