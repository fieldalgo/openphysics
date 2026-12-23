# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Materials, meshes and checks shared by the anisotropic 3D elasticity tests."""
import numpy as np

from galerkin import QuadraticMesh3D, box_mesh
from galerkin.mesh3d import Mesh3D
from refsol import anisotropic_elasticity as ref

ORTHOTROPIC = dict(youngs_modulus=(140e9, 20e9, 10e9), poisson_ratio=(.3, .25, .4), shear_modulus=(6e9, 5e9, 3.5e9))
CARBON = dict(youngs_modulus=(140e9, 10e9, 10e9), poisson_ratio=(.3, .3, .45), shear_modulus=(5e9, 5e9, 3.4e9))
SIX = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def turn(axis, angle):
    """Rotation matrix about ``axis`` by ``angle`` (rad), right-handed."""
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    cross = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


ROTATION = turn([1, 2, 3], .7)
TRICLINIC = ref.elasticity_tensor(**ORTHOTROPIC, orientation=ROTATION)     # all 36 entries are nonzero
ALPHA = ROTATION @ np.diag([1e-6, 20e-6, 30e-6]) @ ROTATION.T           # tensor components, 1/K


def six(strain):
    """Engineering components of a symmetric (3, 3) strain."""
    return np.array([strain[i, j] * (1 if i == j else 2) for i, j in SIX])


def jittered(n, amount=.18, seed=3):
    """The unit cube, n cells a side, with interior nodes moved by up to ``amount`` of a cell."""
    mesh = box_mesh(1., 1., 1., n, n, n)
    x = np.array(mesh.nodes)
    inside = np.all((x > 1e-9) & (x < 1 - 1e-9), axis=1)
    x[inside] += np.random.default_rng(seed).uniform(-amount / n, amount / n, (inside.sum(), 3))
    return Mesh3D(x, mesh.tets, tagged_faces=mesh.tagged_faces)


def ordered(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)


def halves(mesh):
    """``mesh`` with regions "a" (lower z half) and "b"."""
    upper = mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > np.ptp(mesh.nodes[:, 2]) / 2
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=upper.astype(int),
                  region_names=["a", "b"])


def on_faces(mesh, *tags):
    return np.unique(np.concatenate([np.asarray(mesh.tagged_faces[t]).ravel() for t in tags]))


def prescribe(nodes, values):
    return {(int(i), k): float(values[i, k]) for i in nodes for k in range(3)}


def three_point_supports(mesh):
    """Six zero components that remove the rigid motions of a unit cube and no strain."""
    at = lambda *x: int(np.argmin(np.linalg.norm(mesh.nodes - x, axis=1)))
    o, a, b = at(0, 0, 0), at(1, 0, 0), at(0, 1, 0)
    return {(o, 0): 0., (o, 1): 0., (o, 2): 0., (a, 1): 0., (a, 2): 0., (b, 2): 0.}


def assert_balanced(mesh, result, supports, limit=1e-10):
    """Applied loads and reactions have no resultant force or moment, and the free nodes no residual."""
    force = result.applied_force + result.reaction_force
    size = np.abs(result.applied_force).sum() + np.abs(result.reaction_force).sum()
    size = max(size, np.abs(result.stress).max() * 1e-3)
    assert np.abs(force.sum(axis=0)).max() <= limit * size
    assert np.abs(np.cross(mesh.nodes, force).sum(axis=0)).max() <= limit * size * np.abs(mesh.nodes).max()
    free = np.ones(mesh.num_nodes * 3, bool)
    free[[3 * i + k for i, k in supports]] = False
    assert np.abs(result.residual_force.ravel()[free]).max(initial=0) <= limit * size
