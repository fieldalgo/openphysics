# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and helpers of the 3D phase-field fracture tests (not a test module)."""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh

E, NU, GC = 210e9, 0.3, 2.7e3
C_W = {"AT1": 8.0 / 3.0, "AT2": 2.0}


def extrude(mesh2d, thickness):
    """One layer of thickness `thickness` over a planar galerkin Mesh: node i of the planar mesh is node i (z = 0)
    and N + i (z = thickness); each prism is split into three tetrahedra by the sorted global node numbers (so
    neighbouring prisms share their face diagonals). The planar boundary tags hold both layers' nodes; z0 and z1
    the nodes of the two faces (no tagged faces)."""
    p = np.asarray(mesh2d.nodes, dtype=float)
    n = len(p)
    nodes = np.vstack([np.column_stack([p, np.zeros(n)]), np.column_stack([p, np.full(n, thickness)])])
    tri = np.sort(np.asarray(mesh2d.triangles), axis=1)
    a, b, c = tri.T
    tets = np.concatenate([np.column_stack([a, b, c, a + n]), np.column_stack([b, c, a + n, b + n]),
                           np.column_stack([c, a + n, b + n, c + n])])
    q = nodes[tets]
    vol = np.einsum("ti,ti->t", np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), q[:, 3] - q[:, 0])
    tets[vol < 0] = tets[vol < 0][:, [1, 0, 2, 3]]
    boundary = {tag: np.concatenate([np.asarray(v, dtype=int), np.asarray(v, dtype=int) + n])
                for tag, v in mesh2d.boundary.items()}
    boundary["z0"] = np.arange(n)
    boundary["z1"] = np.arange(n, 2 * n)
    return Mesh3D(nodes, tets, boundary)


def bar(length, width, cells_long, cells_wide):
    """Kuhn box [0, length] x [0, width]^2 (box_mesh tags x0 ... z1)."""
    return box_mesh(length, width, width, cells_long, cells_wide, cells_wide)


def rollers(mesh, pull=None):
    """x0, y0, z0 held normal to themselves (a body free to stretch along x), x1 pulled along x by `pull`."""
    out = {("x0", 0): 0.0, ("y0", 1): 0.0, ("z0", 2): 0.0}
    if pull is not None:
        out[("x1", 0)] = pull
    return out
