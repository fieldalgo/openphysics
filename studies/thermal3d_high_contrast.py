# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two solids of very different conductivity in steady 3D heat: errors and where digits are lost.

A 1 m cube, k = 1 for x < 0.5 and k = r for x > 0.5, 300 K on x0 and 340 K on x1, no source;
Q = 40 / (0.5 + 0.5 / r) W and T* = 300 + Q x (left), 340 - Q (1 - x) / r (right) are exact in P1.

    python studies/thermal3d_high_contrast.py              # the series table of the current solver
    python studies/thermal3d_high_contrast.py --gateless   # the same with the balance and residual gates off
    python studies/thermal3d_high_contrast.py --locate     # the digit-loss table (independent of the solver's choice)

--gateless sets thermal3d's two tolerances to inf, so a solver that refuses a case still returns the
numbers it would have returned (that is how the "before" table was taken on main f57cc009). --locate feeds the exact temperature through the solver's arithmetic: A the error of the
right-region edge differences stored as T* - 300; B the hot-face reaction from that increment and from
regional references (300 K left, 340 K right with the interface) with the cross term; C the free
residual normalized as the solver does, its absolute value and the balance of T*; D the solved
increment's edge differences. Recorded results: docs/packages/galerkin/thermal3d.md and the commit
that added this study. Asserts nothing.
"""

import sys

import numpy as np
import scipy.sparse as sp

import galerkin.thermal3d as thermal3d
from galerkin import box_mesh
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.kernels import dirichlet_from_faces
from galerkin.solver import solve_dirichlet

RATIOS = (1.0, 1e4, 1e6, 1e8)
SIZES = (4, 8)
# Criteria fixed before the change (tests/galerkin/test_thermal3d_high_contrast.py).
T_TOL = 1e-10 * 40.0          # K, nodal temperature
R_TOL = 1e-10                 # relative to Q, each face reaction
SUM_TOL = 1e-10               # relative to 2Q (the balance gate's scale), the reaction sum
FLUX_TOL = 1e-8               # relative to Q, per-element x flux


def two_material(n, low, high, *, flip=False):
    mesh = box_mesh(1., 1., 1., n, n, n)
    mesh.region_names = ["left", "right"]
    mesh.regions = (mesh.nodes[mesh.tets, 0].mean(axis=1) > 0.5).astype(int)
    k = {"left": high, "right": low} if flip else {"left": low, "right": high}
    return mesh, k


def reference(mesh, r, *, flip=False, cold=300.0, hot=340.0):
    """Q (W) and nodal T* (K) of the series solution; flip mirrors materials and temperatures."""
    x = mesh.nodes[:, 0]
    dT = hot - cold
    Q = dT / (0.5 + 0.5 / r)
    if not flip:
        T = np.where(x <= 0.5, cold + Q * x, hot - Q * (1 - x) / r)
    else:                                   # left k=r at hot, right k=1 at cold: heat flows -x
        T = np.where(x <= 0.5, hot - Q * x / r, cold + Q * (1 - x))
    return Q, T


def measure(mesh, heat, Q, T, *, flip=False):
    reaction = heat.reaction_heat_rate
    r0, r1 = reaction[mesh.boundary["x0"]].sum(), reaction[mesh.boundary["x1"]].sum()
    # Into the domain at the hot face, out at the cold face.
    hot_face, cold_face = (r1, r0) if not flip else (r0, r1)
    t_err = float(np.max(np.abs(heat.temperature - T)))
    qx = heat.heat_flux[:, 0]
    q_expected = -Q if not flip else Q        # q = -k dT/dx: base heats from x1, so q_x < 0
    flux_err = float(np.max(np.abs(qx - q_expected))) / Q if Q else float(np.max(np.abs(qx)))
    return dict(t_err=t_err, hot=hot_face, cold=cold_face,
                hot_err=abs(hot_face - Q) / Q if Q else abs(hot_face),
                cold_err=abs(cold_face + Q) / Q if Q else abs(cold_face),
                sum_err=abs(r0 + r1) / (2 * Q) if Q else abs(r0 + r1),
                sign_ok=(hot_face > 0 > cold_face) if Q else True,
                flux_err=flux_err, balance=heat.relative_conservation_residual)


def passes(m, Q):
    if Q == 0:
        return m["t_err"] <= 1e-12 and m["hot_err"] <= 1e-12 and m["cold_err"] <= 1e-12 and m["flux_err"] <= 1e-12
    return (m["t_err"] <= T_TOL and m["hot_err"] <= R_TOL and m["cold_err"] <= R_TOL and m["sum_err"] <= SUM_TOL
            and m["sign_ok"] and m["flux_err"] <= FLUX_TOL)


def solve(mesh, k, fixed):
    return thermal3d.solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=fixed)


def row(tag, n, r, mesh, k, fixed, Q, T, flip=False):
    try:
        heat = solve(mesh, k, fixed)
    except ValueError as exc:
        print(f"| {tag} | {n} | {r:.0e} | refused: {exc} |")
        return False
    m = measure(mesh, heat, Q, T, flip=flip)
    ok = passes(m, Q)
    print(f"| {tag} | {n} | {r:.0e} | {m['t_err']:.1e} | {m['hot']:+.12g} | {m['cold']:+.12g} | {m['hot_err']:.1e} | "
          f"{m['cold_err']:.1e} | {m['sum_err']:.1e} | {m['flux_err']:.1e} | {m['balance']:.1e} | "
          f"{'pass' if ok else 'FAIL'} |")
    return ok


def table():
    if "--gateless" in sys.argv:
        thermal3d._BALANCE_TOLERANCE = np.inf
        thermal3d._RESIDUAL_TOLERANCE = np.inf
    print("| case | n | r | max|T-T*| K | hot face W | cold face W | hot rel | cold rel | sum/2Q | flux rel | "
          "balance | verdict |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    results = []
    for n in SIZES:
        for r in RATIOS:
            mesh, k = two_material(n, 1.0, r)
            fixed = dirichlet_from_faces(mesh, {"x0": 300., "x1": 340.})
            Q, T = reference(mesh, r)
            results.append(row("base", n, r, mesh, k, fixed, Q, T))
            mesh, k = two_material(n, 1.0, r, flip=True)
            fixed = dirichlet_from_faces(mesh, {"x0": 340., "x1": 300.})
            Q, T = reference(mesh, r, flip=True)
            results.append(row("flipped", n, r, mesh, k, fixed, Q, T, flip=True))
            mesh, k = two_material(n, 1.0, r)
            fixed = dirichlet_from_faces(mesh, {"x0": 320., "x1": 320.})
            results.append(row("equal T", n, r, mesh, k, fixed, 0.0, np.full(mesh.num_nodes, 320.)))
    print("all pass" if all(results) else f"{results.count(False)} of {len(results)} rows fail")


def locate():
    print("| n | r | A: rel err of right ΔT from u=T*-300 | B: hot-face rel err, ref 300 | "
          "B: hot-face rel err, regional ref | C: free res/scale | C: max abs free res W | C: balance of T* | "
          "D: solved u, rel err right ΔT |")
    print("|---|---|---|---|---|---|---|---|---|")
    for n in (4, 8):
        for r in (1.0, 1e4, 1e6, 1e8):
            mesh = box_mesh(1., 1., 1., n, n, n)
            x = mesh.nodes[:, 0]
            k = np.where(mesh.nodes[mesh.tets, 0].mean(axis=1) > 0.5, r, 1.0)
            K = assemble_stiffness_3d(mesh, k).tocsr()
            fixed = dirichlet_from_faces(mesh, {"x0": 300., "x1": 340.})
            fixed_nodes = np.array(sorted(fixed))
            free = np.setdiff1d(np.arange(mesh.num_nodes), fixed_nodes)
            hot = mesh.boundary["x1"]
            Q = 40 / (0.5 + 0.5 / r)
            right = x >= 0.5                       # interface nodes join the stiff side
            u_left = Q * x                          # exact increment over 300 K on the left
            u_right = -Q * (1 - x) / r              # exact increment over 340 K on the right
            T = np.where(right, 340.0 + u_right, 300.0 + u_left)
            u = T - 300.0                           # what the solver stores (component reference)
            # A: right-region edge differences
            coo = sp.triu(K, 1).tocoo()
            rr = right[coo.row] & right[coo.col] & (x[coo.row] != x[coo.col])
            exact_d = u_right[coo.col[rr]] - u_right[coo.row[rr]]
            stored_d = u[coo.col[rr]] - u[coo.row[rr]]
            a = np.max(np.abs(stored_d - exact_d) / np.abs(exact_d))
            # B: reaction from u (ref 300) and from regional increments
            b300 = (K @ u)[hot].sum()
            T0 = np.where(right, 340.0, 300.0)
            u_reg = np.where(right, u_right, u_left)
            Kc = K.tocoo()
            off = Kc.row != Kc.col
            shift = np.zeros(mesh.num_nodes)
            np.add.at(shift, Kc.row[off], Kc.data[off] * (T0[Kc.col[off]] - T0[Kc.row[off]]))
            breg = (K @ u_reg + shift)[hot].sum()
            # C: the solver's residual measures on the exact field
            res = K @ u
            scale = np.max(abs(K) @ np.abs(u))
            c_rel = np.max(np.abs(res[free])) / scale
            c_abs = np.max(np.abs(res[free]))
            reaction = res[fixed_nodes]
            c_bal = abs(reaction.sum()) / np.abs(reaction).sum()
            # D: the solver's own increment
            us = solve_dirichlet(K, np.zeros(mesh.num_nodes), {(i,): fixed[i] - 300.0 for i in fixed})
            solved_d = us[coo.col[rr]] - us[coo.row[rr]]
            d = np.max(np.abs(solved_d - exact_d) / np.abs(exact_d))
            print(f"| {n} | {r:.0e} | {a:.1e} | {abs(b300 - Q) / Q:.1e} | {abs(breg - Q) / Q:.1e} | {c_rel:.1e} | "
                  f"{c_abs:.1e} | {c_bal:.1e} | {d:.1e} |")


if __name__ == "__main__":
    locate() if "--locate" in sys.argv else table()
