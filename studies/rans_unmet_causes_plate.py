# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Group D: plate M1 -> M2 -> M3, then M3 refined only in y (M3y) and only in x (M3x), each from M3.

    python studies/rans_unmet_causes_plate.py M3x       # about 45 minutes in all, 5.7 GB
    python studies/rans_unmet_causes_plate.py M3y       # did not converge within 3 hours (stopped at step 51)

Diagnostic only: it asserts nothing and required CI never runs it. Run from the repository root with one BLAS
thread (OPENBLAS_NUM_THREADS=1); it writes its JSON in the working directory.
Page: docs/packages/galerkin/rans.md.

T2 with theta to the layer edge: central difference over +-0.05 (registered) and a least-squares slope over x +-0.2
(9 stations); T1 reported only."""
import json, os, sys, time, resource
from pathlib import Path
ROOT = Path(os.environ.get("OPENPHYSICS", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "tests" / "galerkin")); sys.path.insert(0, str(ROOT / "tests" / "_support"))
import numpy as np
import rans_cases as rc
from galerkin.mesh import Mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d

NU = 2e-7
ONLY = sys.argv[1:] or ["M3y", "M3x"]
OUT = "group_d_" + "_".join(ONLY) + ".json"


def mesh_from(xs, ys):
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    n00 = (i * (ny + 1) + j).ravel()
    n10, n01, n11 = n00 + ny + 1, n00 + 1, n00 + ny + 2
    flip = ((i + j) % 2).ravel().astype(bool)
    t1 = np.where(flip[:, None], np.stack([n00, n10, n01], 1), np.stack([n00, n10, n11], 1))
    t2 = np.where(flip[:, None], np.stack([n10, n11, n01], 1), np.stack([n00, n11, n01], 1))
    node = lambda a, b: a * (ny + 1) + b                                        # noqa: E731
    lead = int(np.argmin(np.abs(xs)))
    edges = {"inflow": np.array([[node(0, b), node(0, b + 1)] for b in range(ny)]),
             "outflow": np.array([[node(nx, b), node(nx, b + 1)] for b in range(ny)]),
             "top": np.array([[node(a, ny), node(a + 1, ny)] for a in range(nx)]),
             "symmetry": np.array([[node(a, 0), node(a + 1, 0)] for a in range(lead)]),
             "plate": np.array([[node(a, 0), node(a + 1, 0)] for a in range(lead, nx)])}
    return Mesh(nodes, np.concatenate([t1, t2]), {k: np.unique(v) for k, v in edges.items()}, edges)


def doubled(lines):
    return np.sort(np.concatenate([lines, 0.5 * (lines[:-1] + lines[1:])]))


def start_from(prev):
    kw = rc.plate_conditions(NU)
    if prev is not None:
        p = prev
        kw["initial_velocity"] = lambda x, y: p.evaluate(np.column_stack([x.ravel(), y.ravel()]))["velocity"].reshape(x.shape + (2,))
        kw["initial_spalart_allmaras_working_variable"] = lambda x, y: p.evaluate(np.column_stack([x.ravel(), y.ravel()]))["spalart_allmaras_working_variable"].reshape(x.shape)
    return kw


def measures(r):
    out = {"cf": {}, "t1_edge": {}, "t2_cd": {}, "t2_lsq": {}}
    theta = lambda x: rc.boundary_layer_to_edge(r, x, 3, NU)                    # noqa: E731
    for x in (0.5, 0.97, 1.5, 1.9):
        cf = rc.wall_value(r, "plate", x)[0]
        ue, th, _ = theta(x)
        out["cf"][x] = cf
        out["t1_edge"][x] = cf / float(rc.coles_fernholz(ue * th / NU)) - 1
    for x in (0.5, 0.97, 1.5):
        cf = rc.wall_value(r, "plate", x)[0]
        cd = (theta(x + 0.05)[1] - theta(x - 0.05)[1]) / 0.1
        xs = x + np.linspace(-0.2, 0.2, 9)
        slope = float(np.polyfit(xs, [theta(v)[1] for v in xs], 1)[0])
        out["t2_cd"][x] = cd / (cf / 2) - 1
        out["t2_lsq"][x] = slope / (cf / 2) - 1
    return out


rows, prev, sol = {}, None, {}
for level in (1, 2, 3):
    t0 = time.perf_counter()
    prev = sol[level] = solve_rans_spalart_allmaras_2d(rc.plate_mesh(level), **start_from(prev))
    rows[f"M{level}"] = dict(steps=prev.iteration_count, seconds=time.perf_counter() - t0,
                             peak_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
                             cf097=rc.wall_value(prev, "plate", 0.97)[0])
    print(rows[f"M{level}"], flush=True)
rows["M3"].update(measures(sol[3]))
xs, ys = rc.plate_lines(3)
for name, (mx, my) in {k: v for k, v in {"M3y": (xs, doubled(ys)), "M3x": (doubled(xs), ys)}.items() if k in ONLY}.items():
    t0 = time.perf_counter()
    r = solve_rans_spalart_allmaras_2d(mesh_from(mx, my), **start_from(sol[3]))
    rows[name] = dict(steps=r.iteration_count, seconds=time.perf_counter() - t0,
                      peak_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, **measures(r))
    print(name, rows[name], flush=True)
    Path(OUT).write_text(json.dumps(rows, indent=1, default=float))
Path(OUT).write_text(json.dumps(rows, indent=1, default=float))
