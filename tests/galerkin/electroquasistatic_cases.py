# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared cases of the electroquasistatic tests: small meshes with floating metal, and a 60-digit solve of them.

``solve_60_digits`` takes only mesh arrays and cell coefficients. It forms the off-diagonal element entries in
mpmath, sets every diagonal to minus its row's sum (so no rounding of a large entry hides a small one) and
eliminates in 60 digits: the reference for what a double-precision solve should return on the same mesh.
"""
import mpmath as mp
import numpy as np
from scipy.constants import epsilon_0

from galerkin import box_mesh
from galerkin.mesh import rectangle_mesh


def simplices(mesh):
    """(cells, gradients, volumes) from the coordinates alone, 2D or 3D."""
    cells = mesh.triangles if hasattr(mesh, "triangles") else mesh.tets
    p = mesh.nodes[cells]
    E = p[:, 1:] - p[:, :1]
    inverse = np.linalg.inv(E)
    gradients = np.concatenate([-inverse.sum(axis=2)[:, None, :], np.transpose(inverse, (0, 2, 1))], axis=1)
    return cells, gradients, np.abs(np.linalg.det(E)) / (2.0 if p.shape[2] == 2 else 6.0)


def solve_60_digits(mesh, coefficient, held, load=None):
    """V at every node (mpmath) for ``K V = load`` on the free nodes; ``held`` {node: volts}."""
    with mp.workdps(60):
        cells, gradients, volumes = simplices(mesh)
        n = len(mesh.nodes)
        rows = [dict() for _ in range(n)]
        for cell, g, v, k in zip(cells.tolist(), gradients.tolist(), volumes.tolist(), coefficient.tolist()):
            k = mp.mpmathify(k) * mp.mpf(v)
            for i, p in enumerate(cell):
                for j, q in enumerate(cell):
                    if i != j:
                        entry = k * mp.fsum(mp.mpf(a) * mp.mpf(b) for a, b in zip(g[i], g[j]))
                        rows[p][q] = rows[p].get(q, 0) + entry
                        rows[p][p] = rows[p].get(p, 0) - entry
        free = [i for i in range(n) if i not in held]
        b = {i: (mp.mpf(0) if load is None else load[i])
             - mp.fsum(rows[i][j] * mp.mpmathify(held[j]) for j in rows[i] if j in held) for i in free}
        work = {i: {j: e for j, e in rows[i].items() if j not in held} for i in free}
        for i in free:                                       # sparse elimination in node order
            pivot = work[i]
            for r in [r for r in pivot if r > i]:
                factor = work[r].pop(i) / pivot[i]
                for c, e in pivot.items():
                    if c > i:
                        work[r][c] = work[r].get(c, 0) - factor * e
                b[r] -= factor * b[i]
        x = dict(held)
        for i in reversed(free):
            x[i] = (b[i] - mp.fsum(e * x[c] for c, e in work[i].items() if c > i)) / work[i][i]
        V = [mp.mpmathify(x[i]) for i in range(n)]
        return V, [mp.fsum(e * V[j] for j, e in row.items()) for row in rows]


def floating_block(dimension, n=5, shaken=False):
    """A unit square or cube between electrodes at the ends of the last axis with a block touching neither.

    ``shaken`` moves the interior nodes by up to 0.15 cells (fixed seed): on the regular grid the gradients of a
    cell add up to exactly zero, which would hide what a solver must not leave to cancellation.

    Returns (mesh, names of the cells' materials as masks, bottom nodes, top nodes)."""
    mesh = rectangle_mesh(1.0, 1.0, n, n) if dimension == 2 else box_mesh(1.0, 1.0, 1.0, n, n, n)
    cells = mesh.triangles if dimension == 2 else mesh.tets
    centre = mesh.nodes[cells].mean(axis=1)
    h = 1.0 / n
    block = np.all((centre > h) & (centre < 1 - h), axis=1) & (centre[:, -1] < 0.5 + h)
    last = mesh.nodes[:, -1].copy()
    if shaken:
        inside = np.all((mesh.nodes > 0.5 * h) & (mesh.nodes < 1 - 0.5 * h), axis=1)
        mesh.nodes[inside] += np.random.default_rng(3).uniform(-0.15 * h, 0.15 * h, (inside.sum(), dimension))
    return mesh, block, np.flatnonzero(last == 0), np.flatnonzero(np.isclose(last, 1.0))


def chain(dimension, floating):
    """Five materials side by side, each 500 times less conducting than the last, in an insulator."""
    n = 7 if floating else 6
    if dimension == 2:
        mesh = rectangle_mesh(float(n), 3.0, n, 3)
        cells = mesh.triangles
    else:
        mesh = box_mesh(float(n), 3.0, 1.0, n, 3, 1)
        cells = mesh.tets
    centre = mesh.nodes[cells].mean(axis=1)
    column = np.floor(centre[:, 0]).astype(int) - (1 if floating else 0)
    inside = (column >= 0) & (column < 5) & (centre[:, 1] > 1.0) & (centre[:, 1] < 2.0)
    sigma = np.where(inside, 1e7 / 500.0 ** np.clip(column, 0, 4), 0.0)
    x = mesh.nodes[:, 0]
    return mesh, sigma, np.where(inside, 1.0, 3.0), np.flatnonzero(x == 0), np.flatnonzero(x == n)


def kappa(sigma, eps_r, frequency):
    return sigma - 2j * np.pi * frequency * epsilon_0 * np.asarray(eps_r)
