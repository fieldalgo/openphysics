# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Structured meshes and helpers of the phase-field fracture tests (not a test module)."""
import numpy as np

from galerkin.mesh import Mesh

E, NU, GC = 210e9, 0.3, 2.7e3
C_W = {"AT1": 8.0 / 3.0, "AT2": 2.0}


def graded(lo, hi, fine_lo, fine_hi, fine, coarse):
    """Node coordinates on [lo, hi]: spacing `fine` on [fine_lo, fine_hi] (both on the fine grid), at most
    `coarse` outside, the outer cells growing geometrically (ratio <= 1.5) from fine to coarse."""
    inner = np.arange(fine_lo, fine_hi + fine / 2, fine)

    def side(start, end, sign):
        pts, h, x = [], fine, start
        while sign * (end - x) > 1e-12 * abs(hi - lo):
            h = min(h * 1.5, coarse)
            if sign * (end - (x + sign * h)) < 0.5 * h:
                x = end
            else:
                x = x + sign * h
            pts.append(x)
        return pts

    left = side(fine_lo, lo, -1)[::-1] if fine_lo > lo else []
    right = side(fine_hi, hi, 1) if fine_hi < hi else []
    return np.array(left + list(inner) + right)


def tensor_mesh(xs, ys):
    """Right triangles on the grid xs x ys, diagonals as galerkin.mesh.rectangle_mesh; tags left, right,
    bottom, top."""
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])

    def nid(i, j):
        return j * (nx + 1) + i

    tris = []
    for j in range(ny):
        for i in range(nx):
            tris.append([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1)])
            tris.append([nid(i, j), nid(i + 1, j + 1), nid(i, j + 1)])
    boundary = {"left": np.array([nid(0, j) for j in range(ny + 1)]),
                "right": np.array([nid(nx, j) for j in range(ny + 1)]),
                "bottom": np.array([nid(i, 0) for i in range(nx + 1)]),
                "top": np.array([nid(i, ny) for i in range(nx + 1)])}
    edges = {"left": np.array([[nid(0, j), nid(0, j + 1)] for j in range(ny)]),
             "right": np.array([[nid(nx, j), nid(nx, j + 1)] for j in range(ny)]),
             "bottom": np.array([[nid(i, 0), nid(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[nid(i, ny), nid(i + 1, ny)] for i in range(nx)])}
    return Mesh(nodes, np.array(tris), boundary, edges)


def nodes_on(mesh, axis, value, *, lo=-np.inf, hi=np.inf, scale=1.0):
    """Nodes whose coordinate `axis` equals value (to 1e-9 scale) with the other coordinate in [lo, hi]."""
    p = mesh.nodes
    other = p[:, 1 - axis]
    return np.flatnonzero(np.isclose(p[:, axis], value, atol=1e-9 * scale, rtol=0)
                          & (other >= lo - 1e-9 * scale) & (other <= hi + 1e-9 * scale))


def affine(mesh, strain):
    """Prescribed displacement of every node for the engineering strain [exx, eyy, gamma_xy]."""
    exx, eyy, gxy = strain
    u = np.column_stack([exx * mesh.nodes[:, 0] + gxy / 2 * mesh.nodes[:, 1],
                         gxy / 2 * mesh.nodes[:, 0] + eyy * mesh.nodes[:, 1]])
    return {(int(n), c): float(u[n, c]) for n in range(len(mesh.nodes)) for c in (0, 1)}


def crack_tip_x(mesh, damage, rows_y, *, threshold=0.95, scale=1.0):
    """Largest x of a node with damage >= threshold on the node lines y in rows_y."""
    on = np.zeros(len(mesh.nodes), dtype=bool)
    for y in rows_y:
        on |= np.isclose(mesh.nodes[:, 1], y, atol=1e-9 * scale, rtol=0)
    hit = on & (damage >= threshold)
    return float(mesh.nodes[hit, 0].max()) if hit.any() else -np.inf
