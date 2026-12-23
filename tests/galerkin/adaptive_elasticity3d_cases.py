# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The re-entrant edge problem, its true energy error and runs for galerkin.adaptive_elasticity3d.

The L-prism ((-1,1)^2 minus [0,1]x[-1,0]) x (0,1) carries the plane-strain mode-I corner field of
adaptive_elasticity_exact.py, constant along z: exact displacement on the four outer sides, u_z = 0 on them and
on both ends, traction free on the two sides at the edge. ``python adaptive_elasticity3d_cases.py
[adaptive|uniform] NODES [diagonal|amg]`` prints one JSON line per solve.
"""
import json
import sys
import time

import numpy as np

import adaptive_elasticity_exact as exact
from adaptive3d_cases import fit_slope, red_pieces, stroud_rule, window  # noqa: F401  (used by the tests)

E, NU = 1.0, 0.3
FIELD = exact.CornerModeI(E, NU, "strain")


def edge_mesh(cell=0.5):
    from galerkin.adaptive3d import kuhn_mesh
    n = round(1/cell)
    cells = [(i, j, k) for i in range(2*n) for j in range(2*n) for k in range(n) if not (i >= n and j < n)]
    mesh = kuhn_mesh(np.array(cells), element_size=cell, position=(-1.0, -1.0, 0.0))
    faces = np.vstack(list(mesh.tagged_faces.values()))
    x, y, z = mesh.nodes[faces].mean(axis=1).T
    ends = (z == 0) | (z == 1)
    notch = ~ends & (((y == 0) & (x > 0)) | ((x == 0) & (y < 0)))
    mesh.tagged_faces = {"ends": faces[ends], "notch": faces[notch], "outer": faces[~ends & ~notch]}
    mesh.boundary = {name: np.unique(tri) for name, tri in mesh.tagged_faces.items()}
    return mesh


def data():
    return dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement={
        ("outer", 0): lambda p: FIELD.u(p[:, :2])[:, 0], ("outer", 1): lambda p: FIELD.u(p[:, :2])[:, 1],
        ("outer", 2): 0.0, ("ends", 2): 0.0})


def exact_stress(points):
    """(Q, 3, 3): the plane stress components and sigma_zz = nu (sigma_xx + sigma_yy)."""
    s = FIELD.stress(points[:, :2])
    out = np.zeros((len(points), 3, 3))
    out[:, 0, 0], out[:, 1, 1], out[:, 0, 1], out[:, 1, 0] = s[:, 0], s[:, 1], s[:, 2], s[:, 2]
    out[:, 2, 2] = NU*(s[:, 0] + s[:, 1])
    return out


def _density(d):
    """d : C^-1 d."""
    return (1 + NU)/E*np.sum(d**2, axis=(-2, -1)) - NU/E*np.trace(d, axis1=-2, axis2=-1)**2


def volumes(result):
    p = result.mesh.nodes[result.mesh.tets]
    return np.abs(np.linalg.det(p[:, 1:] - p[:, :1]))/6


def energy_error(result):
    """sqrt(integral (sigma - sigma_h) : C^-1 (sigma - sigma_h)); tetrahedra on the edge are split first."""
    nodes, tets, volume = result.mesh.nodes, result.mesh.tets, volumes(result)
    bary, w = stroud_rule(4)
    on = (nodes[:, 0] == 0) & (nodes[:, 1] == 0)
    special, total = on[tets].sum(axis=1) >= 2, 0.0
    pieces = red_pieces(2)
    split = np.einsum("qa,pab->pqb", bary, pieces).reshape(-1, 4), np.tile(w, len(pieces))/len(pieces)
    for rows, (points, weights), chunk in ((np.flatnonzero(~special), (bary, w), 20_000),
                                           (np.flatnonzero(special), split, 300)):
        for start in range(0, len(rows), chunk):
            part = rows[start:start + chunk]
            x = np.einsum("qa,tad->tqd", points, nodes[tets[part]])
            d = exact_stress(x.reshape(-1, 3)).reshape(x.shape[:2] + (3, 3)) - result.stress[part][:, None]
            total += float(np.sum((_density(d) @ weights)*volume[part]))
    return np.sqrt(total)


def energy_norm(result):
    return float(np.sqrt(np.sum(np.sum(result.strain*result.stress, axis=(1, 2))*volumes(result))))


def run(node_count_limit, uniform=False, preconditioner="diagonal", keep=None):
    from galerkin.adaptive_elasticity3d import solve_elasticity_adaptive_3d
    rows, start = [], time.perf_counter()

    def on_iteration(result):
        error = energy_error(result)
        rows.append({"N": len(result.mesh.nodes), "error": error,
                     "index": result.relative_error_estimate*energy_norm(result)/error,
                     "seconds": time.perf_counter() - start})
        if keep is not None:
            keep.append(result)

    options = dict(preconditioner=preconditioner, **data())
    if uniform:
        cell = 0.5
        while not rows or rows[-1]["N"] < node_count_limit:
            on_iteration(solve_elasticity_adaptive_3d(edge_mesh(cell), iteration_limit=1, **options))
            cell /= 2
    else:
        solve_elasticity_adaptive_3d(edge_mesh(), relative_tolerance=1e-6, node_count_limit=node_count_limit,
                                     iteration_limit=60, on_iteration=on_iteration, **options)
    return rows


if __name__ == "__main__":
    for line in run(int(sys.argv[2]), sys.argv[1] == "uniform", (sys.argv[3:] or ["diagonal"])[0]):
        print(json.dumps(line), flush=True)
