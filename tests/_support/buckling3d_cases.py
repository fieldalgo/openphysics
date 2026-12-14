# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The acceptance cases of galerkin.buckling3d (unshipped test support).

Steel (E = 200 GPa, nu = 0.3, alpha = 12e-6 1/K) square columns b = 10 mm of slenderness L/b = 20 and 40,
square plates a = b = 0.1 m of thickness ratio t/b = 0.02 and 0.05, and the two meshes compared with an
independent scikit-fem solution. The prestress supports remove the rigid motions only, so the exact
uniform field satisfies them; the buckling supports are the stated end or edge conditions. A column is
loaded by -1/A (one newton of compression), a plate by 1/t on its x faces (one newton per metre).
"""
import hashlib
import math

import numpy as np

from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from refsol import buckling as R

E, NU, ALPHA = 200e9, 0.3, 12e-6
G = E / (2 * (1 + NU))
KAPPA = R.cowper_shear_correction(poisson_ratio=NU, kind="rectangle")
B = 0.01
PLATE = 0.1


def on_plane(nodes, axis, value, size):
    return np.flatnonzero(np.abs(nodes[:, axis] - value) <= 1e-12 * size)


def at(nodes, x, y, z, size):
    d = np.linalg.norm(nodes - np.array([x, y, z]), axis=1)
    i = int(np.argmin(d))
    assert d[i] <= 1e-12 * size, (x, y, z)
    return i


def mesh_hash(mesh):
    d = hashlib.sha256()
    d.update(np.ascontiguousarray(mesh.nodes, dtype="<f8").tobytes())
    d.update(np.ascontiguousarray(mesh.tets, dtype="<i8").tobytes())
    return d.hexdigest()


def renumbered(mesh, seed):
    """The same mesh with its nodes in a random order."""
    p = np.random.default_rng(seed).permutation(mesh.num_nodes)
    inverse = np.empty_like(p)
    inverse[p] = np.arange(len(p))
    return Mesh3D(mesh.nodes[p], inverse[mesh.tets],
                  tagged_faces={k: inverse[v] for k, v in mesh.tagged_faces.items()})


def column_case(slender, n, kind, quadratic=True, count=3, thermal=False, temperature=None, mesh=None):
    """(mesh, result) of a column with n x n cells across and (L/b) n along, P2 unless told otherwise."""
    L = B * slender
    base = mesh if mesh is not None else box_mesh(B, B, L, n, n, slender * n)
    m = QuadraticMesh3D.from_mesh(base) if quadratic else base
    nodes = m.nodes
    z0, z1 = on_plane(nodes, 2, 0.0, L), on_plane(nodes, 2, L, L)
    if kind == "pinned-pinned":
        buck = {(int(i), c): 0.0 for i in np.concatenate([z0, z1]) for c in (0, 1)}
        buck[(at(nodes, 0, 0, 0, L), 2)] = 0.0
    else:
        buck = {(int(i), c): 0.0 for i in z0 for c in (0, 1, 2)}
    o = at(nodes, 0, 0, 0, L)
    if thermal:
        pre = {(int(i), 2): 0.0 for i in np.concatenate([z0, z1])}
        pre.update({(o, 0): 0.0, (o, 1): 0.0, (at(nodes, B, 0, 0, L), 1): 0.0, (at(nodes, 0, B, 0, L), 0): 0.0})
        temp = (300.0 + 1.0) * np.ones(m.num_nodes) if temperature is None else temperature(nodes)
        r = solve_linear_buckling_3d(m, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=buck,
                                     prestress_displacement=pre, temperature=temp, stress_free_temperature=300.0,
                                     linear_expansion_coefficient=ALPHA, mode_count=count)
    else:
        pre = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (at(nodes, 0, 0, L, L), 0): 0.0,
               (at(nodes, 0, 0, L, L), 1): 0.0, (at(nodes, B, 0, 0, L), 1): 0.0, (at(nodes, 0, B, 0, L), 0): 0.0}
        a = B * B
        r = solve_linear_buckling_3d(m, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=buck,
                                     prestress_displacement=pre, traction={"z1": (0, 0, -1 / a), "z0": (0, 0, 1 / a)},
                                     mode_count=count)
    return m, r


def plate_case(t, cells, count=3, mesh=None):
    """(mesh, result) of a plate simply supported by w = 0 on its four edge faces, cells x cells x 2, P2."""
    a = PLATE
    base = mesh if mesh is not None else box_mesh(a, a, t, cells, cells, 2)
    m = QuadraticMesh3D.from_mesh(base)
    nodes = m.nodes
    edges = np.unique(np.concatenate([on_plane(nodes, 0, 0.0, a), on_plane(nodes, 0, a, a),
                                      on_plane(nodes, 1, 0.0, a), on_plane(nodes, 1, a, a)]))
    buck = {(int(i), 2): 0.0 for i in edges}
    o, ax = at(nodes, 0, 0, 0, a), at(nodes, a, 0, 0, a)
    buck.update({(o, 0): 0.0, (o, 1): 0.0, (ax, 1): 0.0})
    pre = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (ax, 1): 0.0, (ax, 2): 0.0, (at(nodes, 0, a, 0, a), 2): 0.0}
    r = solve_linear_buckling_3d(m, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=buck,
                                 prestress_displacement=pre, traction={"x0": (1 / t, 0, 0), "x1": (-1 / t, 0, 0)},
                                 mode_count=count)
    return m, r


def engesser(slender, kind):
    L = B * slender
    return R.shear_column(youngs_modulus=E, shear_modulus=G, second_moment_of_area=B ** 4 / 12,
                          cross_section_area=B * B, shear_correction_factor=KAPPA, length=L, kind=kind,
                          shear_model="engesser").critical_force


def centre_mode(m, mode, slender, kind):
    """Largest difference between the centre line's lateral mode and the Engesser mode, both max 1."""
    L = B * slender
    nodes = m.nodes
    line = np.flatnonzero((np.abs(nodes[:, 0] - B / 2) <= 1e-12 * L) & (np.abs(nodes[:, 1] - B / 2) <= 1e-12 * L))
    line = line[np.argsort(nodes[line, 2])]
    lateral = mode[line][:, :2]
    k = int(np.argmax(np.linalg.norm(lateral, axis=1)))
    w = lateral @ (lateral[k] / np.linalg.norm(lateral[k]))
    w = w / w[np.argmax(np.abs(w))]
    ref = R.shear_column_mode(nodes[line, 2], youngs_modulus=E, shear_modulus=G, second_moment_of_area=B ** 4 / 12,
                              cross_section_area=B * B, shear_correction_factor=KAPPA, length=L, kind=kind,
                              shear_model="engesser")[:, 0]
    return float(np.max(np.abs(w - ref)))


def order_and_tail(values):
    """Observed order log2(d1/d2) of three meshes halving h, and the Richardson tail d2/15/|last|."""
    d1, d2 = abs(values[0] - values[1]), abs(values[1] - values[2])
    return (math.log2(d1 / d2) if d2 > 0 and d1 > 0 else float("inf")), d2 / 15 / abs(values[2])
