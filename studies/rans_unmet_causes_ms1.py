# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Group C : MS1 E1 (n = 16 from nt = 0, 3000 steps) and E2 (mesh sequencing 8 -> 16 -> 32).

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
import rans_cases as rc
from galerkin.rans import RansConvergenceError, solve_rans_spalart_allmaras_2d

EX = rc.ms1()


def solve(n, start=None, max_steps=400):
    mesh = rc.ms1_mesh(n)
    sides = ("top", "left", "right")
    kw = dict(mass_density=1.0, dynamic_viscosity=EX["viscosity"], wall_tags=("bottom",),
              prescribed_velocity={k: EX["velocity"] for k in sides},
              prescribed_spalart_allmaras_working_variable={k: EX["nt"] for k in sides},
              body_force_density=EX["force"], spalart_allmaras_source=EX["source"], characteristic_velocity=1.0,
              max_steps=max_steps)
    if start is None:
        kw["initial_spalart_allmaras_working_variable"] = 0.0
    else:
        p = start
        kw["initial_velocity"] = lambda x, y: p.evaluate(np.column_stack([x.ravel(), y.ravel()]))["velocity"].reshape(x.shape + (2,))
        kw["initial_spalart_allmaras_working_variable"] = lambda x, y: p.evaluate(np.column_stack([x.ravel(), y.ravel()]))["spalart_allmaras_working_variable"].reshape(x.shape)
    t0 = time.perf_counter()
    try:
        r = solve_rans_spalart_allmaras_2d(mesh, **kw)
        return r, list(r.residual_history), time.perf_counter() - t0, mesh
    except RansConvergenceError as e:
        return None, list(e.history), time.perf_counter() - t0, mesh


def summary(r, mesh):
    if r is None:
        return {}
    err = rc.l2_errors(r, EX, mesh)
    nt = np.asarray(r.spalart_allmaras_working_variable)
    return dict(l2=err, drag=rc.wall_drag(r), drag_rel=rc.wall_drag(r) / EX["drag"] - 1, max_nt_over_nu=float(nt.max() / 1e-6))


def limit_cycle(hist):
    x = np.log10(np.asarray(hist[-200:], dtype=float))
    x = x - x.mean()
    ac = [float(np.dot(x[:-k], x[k:]) / np.dot(x, x)) for k in range(2, 101)]
    k = int(np.argmax(ac))
    return dict(peak=ac[k], lag=k + 2)


out = {}
which = sys.argv[1]
if which in ("e1", "all"):
    r, hist, sec, mesh = solve(16, None, 3000)
    # the residual history holds step 0 too, so the step count is one less than its length
    out["E1"] = dict(converged=r is not None, steps=len(hist) - 1, last=hist[-1], every100=hist[::100], last200=hist[-200:],
                     seconds=sec, limit_cycle=limit_cycle(hist), **summary(r, mesh))
    print("E1", {k: v for k, v in out["E1"].items() if k not in ("last200", "every100")}, flush=True)
    Path("group_c_e1.json").write_text(json.dumps(out["E1"], indent=1, default=float))
if which in ("e2", "all"):
    prev, rows = None, []
    for n in (8, 16, 32):
        r, hist, sec, mesh = solve(n, prev)
        rows.append(dict(n=n, converged=r is not None, steps=len(hist) - 1, last=hist[-1], seconds=sec, **summary(r, mesh)))
        print("E2", rows[-1], flush=True)
        if r is None:
            break
        prev = r
    out["E2"] = rows
    Path("group_c_e2.json").write_text(json.dumps(rows, indent=1, default=float))
