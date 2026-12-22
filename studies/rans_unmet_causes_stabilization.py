# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Groups A and B : first-stage SUPG forms inside the current code, by overriding galerkin.rans._Problem.tau
and galerkin.rans._CIP_GAMMA in this process only (no product change).

    python studies/rans_unmet_causes_stabilization.py a VARIANT    # VARIANT: registered, iso_reaction, amended_noreaction, amended  (V1a, n = 8, 16, 32)
    python studies/rans_unmet_causes_stabilization.py b VARIANT    # VARIANT: stage1_g0, stage1_g1, metric_g0, metric_g1  (plate M1 -> M2)

Diagnostic only: it asserts nothing and required CI never runs it. Run from the repository root with one BLAS
thread (OPENBLAS_NUM_THREADS=1); it writes its JSON next to the working directory. The plan and the
measurements are summarized in the pages named below.
Page: docs/packages/galerkin/rans.md.
"""
import json, os, sys, time
from pathlib import Path
ROOT = Path(os.environ.get("OPENPHYSICS", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "tests" / "galerkin")); sys.path.insert(0, str(ROOT / "tests" / "_support"))
import numpy as np
import galerkin.rans as rans
import rans_cases as rc
from galerkin.rans import RansConvergenceError, solve_rans_spalart_allmaras_2d


def stage1_tau(iso, use_reaction):
    """First-stage tau: [(2|u|/h_u)^2 + (4 nu_eff/h^2)^2 (+ reaction^2)]^(-1/2); h = h_min (amended) or
    sqrt(2 area) (registered, iso)."""
    def tau(self, w, nu_eff, reaction=None):
        proj = np.einsum("tqc,tac->tqa", w, self.lam_grad)
        size = np.where(np.real(proj) >= 0, proj, -proj).sum(axis=2)
        hv = np.sqrt(2 * self.area) if iso else self.h_min
        total = size ** 2 + (4 * nu_eff / hv[:, None] ** 2) ** 2
        if reaction is not None and use_reaction:
            total = total + reaction ** 2
        return total ** -0.5
    return tau


def configure(tau=None, gamma=None):
    if tau is not None:
        rans._Problem.tau = tau
    if gamma is not None:
        rans._CIP_GAMMA = gamma


A = {"registered": (True, False), "iso_reaction": (True, True), "amended_noreaction": (False, False), "amended": (False, True)}
B = {"stage1_g0": ("stage1", 0.0), "stage1_g1": ("stage1", 1.0), "metric_g0": ("metric", 0.0), "metric_g1": ("metric", 1.0)}


def near_wall(result, mesh):
    """u_min on the first off-wall row of P2 nodes for 0.1 <= x <= 2, wall midpoints with c_f < 0, and the alternation
    count S along that row for 0.5 <= x <= 1."""
    from galerkin import _electrostatics_p2 as p2
    space = p2.space(mesh)
    pts = np.asarray(space.points) if hasattr(space, "points") else None
    if pts is None:
        nodes = np.asarray(mesh.nodes)
        edges = np.asarray(space.edges)
        pts = np.concatenate([nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])
    y = pts[:, 1]
    ys = np.unique(np.round(y[(pts[:, 0] > 0.1)], 15))
    first = ys[ys > 0][0]
    row = (np.abs(y - first) <= 1e-15 * max(1.0, first) + 1e-18) & (pts[:, 0] >= 0.1) & (pts[:, 0] <= 2.0)
    u = np.asarray(result.velocity)[:, 0]
    umin = float(u[row].min())
    sel = row & (pts[:, 0] >= 0.5) & (pts[:, 0] <= 1.0)
    order = np.argsort(pts[sel, 0])
    du = np.diff(u[sel][order])
    S = int(np.sum(np.sign(du[1:]) * np.sign(du[:-1]) < 0))
    cf = np.asarray(result.skin_friction_coefficient["plate"])
    xw = np.asarray(result.wall_points["plate"])[:, 0]
    return dict(first_row_y=float(first), row_points=int(row.sum()), u_min=umin, S=S, S_points=int(sel.sum()),
                cf_negative=int(np.sum(cf[(xw >= 0.1)] < 0)))


def main():
    group, variant = sys.argv[1], sys.argv[2]
    out = dict(group=group, variant=variant)
    t0 = time.perf_counter()
    if group == "a":
        iso, react = A[variant]
        configure(stage1_tau(iso, react), 0.0)
        errors, orders = rc.orders("a")
        out.update(orders={k: float(v) for k, v in orders.items()}, errors=[{k: float(v) for k, v in e.items()} for e in errors])
    else:
        form, gamma = B[variant]
        configure(stage1_tau(False, True) if form == "stage1" else None, gamma)
        prev, rows = None, []
        for level in (1, 2):
            kw = rc.plate_conditions(2e-7)
            if prev is not None:
                p = prev
                kw["initial_velocity"] = lambda x, y, p=p: p.evaluate(np.column_stack([x.ravel(), y.ravel()]))["velocity"].reshape(x.shape + (2,))
                kw["initial_spalart_allmaras_working_variable"] = lambda x, y, p=p: p.evaluate(np.column_stack([x.ravel(), y.ravel()]))["spalart_allmaras_working_variable"].reshape(x.shape)
            mesh = rc.plate_mesh(level)
            s0 = time.perf_counter()
            try:
                r = solve_rans_spalart_allmaras_2d(mesh, **kw)
                row = dict(level=level, converged=True, steps=r.iteration_count, last=float(r.residual_history[-1]),
                           cf097=float(rc.wall_value(r, "plate", 0.97)[0]), **near_wall(r, mesh))
                prev = r
            except RansConvergenceError as e:
                row = dict(level=level, converged=False, steps=len(e.history), last=float(e.history[-1]))
                rows.append(dict(row, seconds=time.perf_counter() - s0)); break
            rows.append(dict(row, seconds=time.perf_counter() - s0))
            print(rows[-1], flush=True)
        out["levels"] = rows
    out["seconds"] = time.perf_counter() - t0
    Path(f"group_{group}_{variant}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
