# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post-hoc diagnosis of the order-2 E L2 / curl orders near 1 (report only; engine and verdicts unchanged).

Run from the repository root with the galerkin sources and tests/galerkin on the path:
    python diag/p2_error_diagnosis.py OUTPUT.json

For cases (a) (empty guide) and (b) (lossy block, eps_r 2.0 + 0.1i), 10 GHz, at m = 2 and m = 4, it reports:
1. The relative E L2 and curl errors of the engine's solution with the error helper as run (basis at
   barycentric points in sorted-vertex order, physical points in the original vertex order) and with the
   points also in sorted-vertex order, each with the Grundmann-Moeller rule of degree 5 (as registered)
   and degree 9 (hypothesis (i): quadrature too low).
2. The interpolation error alone: the L2 projection of the closed-form field onto the order-2 space,
   measured the same four ways (best approximation, no solve).
3. Geometry (hypothesis (ii)): the largest distance of any boundary vertex from its box face plane, and
   the number of tetrahedra that straddle a material plane z = 0.01 or z = 0.03.
"""
import json
import sys

import numpy as np
import scipy.sparse.linalg as sla

import test_maxwell3d as t1
from galerkin import maxwell3d as mx
from galerkin._nedelec2_3d import TET_EDGES, TET_FACES, Nedelec2Space3D, _functions
from galerkin.core.tets import tet_gradients

RULES = {5: t1._grundmann_moeller(2), 9: t1._grundmann_moeller(4)}


def tables(mesh, degree):
    points, weights = RULES[degree]
    grads, volume = tet_gradients(mesh)
    g = np.take_along_axis(grads, np.argsort(mesh.tets, axis=1)[:, :, None], axis=1)
    vals, curls = _functions(points[None], g[:, None], TET_EDGES, TET_FACES)
    x_sorted = np.einsum("qa,tad->tqd", points, mesh.nodes[np.sort(mesh.tets, axis=1)])
    x_as_run = np.einsum("qa,tad->tqd", points, mesh.nodes[mesh.tets])
    return vals, curls, volume[:, None] * weights[None, :], x_sorted, x_as_run


def exact(field, x):
    g, dg = field(x[..., 2])
    sx, cx = np.sin(np.pi * x[..., 0] / t1.A), np.cos(np.pi * x[..., 0] / t1.A)
    e = np.zeros(x.shape, dtype=complex)
    e[..., 1] = sx * g
    c = np.zeros(x.shape, dtype=complex)
    c[..., 0] = -sx * dg
    c[..., 2] = (np.pi / t1.A) * cx * g
    return e, c


def errors(space, coef, field, tabs):
    vals, curls, wv, x_sorted, x_as_run = tabs
    co = coef[space.tet_dofs]
    eh = np.einsum("ta,tqad->tqd", co, vals)
    ch = np.einsum("ta,tqad->tqd", co, curls)
    out = {}
    for name, x in (("as_run_points", x_as_run), ("sorted_points", x_sorted)):
        e, c = exact(field, x)
        n = lambda v: float(np.sum(wv * np.sum(np.abs(v) ** 2, axis=-1)))
        out[name] = {"E_L2": np.sqrt(n(eh - e) / n(e)), "curl": np.sqrt(n(ch - c) / n(c))}
    return out


def projection(space, field, tabs):
    vals, _, wv, x_sorted, _ = tabs
    e, _ = exact(field, x_sorted)
    load = np.zeros(space.num_dofs, dtype=complex)
    np.add.at(load, space.tet_dofs.ravel(), np.einsum("tq,tqad,tqd->ta", wv, vals, e).ravel())
    return sla.spsolve(space.mass(np.ones(space.mesh.num_tets)).tocsc(), load)


def geometry(mesh):
    p = mesh.nodes
    box = np.array([t1.A, t1.B, t1.L])
    dist = 0.0
    for tag, faces in mesh.tagged_faces.items():
        axis, side = "xyz".index(tag[0]), int(tag[1])
        dist = max(dist, float(np.max(np.abs(p[np.unique(faces)][:, axis] - side * box[axis]))))
    z = p[mesh.tets][:, :, 2]
    straddle = int(sum(np.sum((z.min(axis=1) < plane - 1e-15) & (z.max(axis=1) > plane + 1e-15))
                       for plane in t1.SLAB))
    return {"max_boundary_vertex_off_plane_m": dist, "tets_straddling_material_planes": straddle}


def main(out_path):
    report = {"frequency_hz": t1.F10, "cases": {}}
    for label, eps in (("a", None), ("b_lossy", 2.0 + 0.1j)):
        field = t1.closed_form(t1.F10, eps, "port")[2]
        rows = []
        for m in (2, 4):
            mesh = t1.guide(m, slab=eps is not None)
            perm = 1.0 if eps is None else {"vacuum": 1.0, "slab": eps}
            _, space, _, geometry_, betas, modes, free, lu = mx._setup(mesh, t1.F10, perm, ["z0", "z1"], None, 2)
            coef, _ = mx._solve_port(space.num_dofs, geometry_, betas, modes, free, lu, 0)
            row = {"m": m, "dofs": space.num_dofs, "geometry": geometry(mesh)}
            for degree in (5, 9):
                tabs = tables(mesh, degree)
                row[f"solution_degree_{degree}"] = errors(space, coef, field, tabs)
                row[f"projection_degree_{degree}"] = errors(space, projection(space, field, tabs), field, tabs)
            rows.append(row)
        orders = {}
        for key in ("solution_degree_5", "solution_degree_9", "projection_degree_5", "projection_degree_9"):
            for pts in ("as_run_points", "sorted_points"):
                for q in ("E_L2", "curl"):
                    orders[f"{key}/{pts}/{q}"] = float(np.log2(rows[0][key][pts][q] / rows[1][key][pts][q]))
        report["cases"][label] = {"levels": rows, "orders_2_to_4": orders}
    with open(out_path, "w") as f:
        json.dump(report, f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
