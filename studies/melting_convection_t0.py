# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""T0 of the melting-with-convection registration: the time per Newton iteration and the peak memory of five E1 steps
(Case #3 at C* = 1e8, b = 1e-6, delta = 0.01, SUPG, dtau = 2.5e-5) on one mesh, and the projection of the heavy tier
from them. Five steps reach tau = 1.25e-4, far before t1; nothing here is a judged E1 run.

    OPENBLAS_NUM_THREADS=1 python studies/melting_convection_t0.py run 32          # uniform 1/32, one JSON line
    OPENBLAS_NUM_THREADS=1 python studies/melting_convection_t0.py run 64g         # graded 1/64g
    python studies/melting_convection_t0.py project t0.jsonl                       # the projection table

Run each mesh in its own process (the peak memory is the process's). Record:
docs/packages/galerkin/melting_convection.md#cost-t0.
"""
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "galerkin"))

STEPS = 5


def run(label):
    import melting_convection_cases as cases
    from galerkin import melting_convection as mc

    n, graded = int(label.rstrip("g")), label.endswith("g")
    mesh, kw = cases.e1(n, STEPS, graded=graded)
    lu_seconds = []
    splu = mc.splu

    def timed(matrix, **options):
        start = time.perf_counter()
        factor = splu(matrix, **options)
        lu_seconds.append(time.perf_counter() - start)
        return factor
    mc.splu = timed
    diagnostics = []
    start = time.perf_counter()
    result = mc._solve(mesh, diagnostics=diagnostics, **kw)
    wall = time.perf_counter() - start
    iterations = int(result.iteration_count.sum())
    unknowns = 2 * len(cases.velocity_points(result)) + 2 * mesh.num_nodes
    return dict(mesh=label, nodes=int(mesh.num_nodes), triangles=int(len(mesh.triangles)), unknowns=int(unknowns),
                steps=STEPS, iterations_per_step=result.iteration_count.tolist(), iterations=iterations,
                factorizations=len(lu_seconds), wall_s=wall, per_iteration_s=wall / iterations,
                lu_s=float(np.sum(lu_seconds)), peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                melted_area=float(result.melted_area[-1]))


#: the heavy tier of amendment 1, section A4 (with amendment 2's E1b at g = 0): (process, run, mesh, steps)
HEAVY = (
    ("P1", "E1 at C* 1e8", "64g", 400), ("P1", "E1b, g = 0", "64g", 80), ("P1", "E1 at C* 1e8", "32g", 400),
    ("P1", "injection (b)", "32g", 400), ("P1", "injection (c)", "32g", 400),
    ("P2", "F: dtau 5e-5", "64g", 200), ("P2", "F: dtau 1.25e-5", "64g", 800), ("P2", "E1 on 1/16g", "16g", 400),
    ("P3", "D: 10 runs", "32g", 4000),
    ("P4", "E3 (octadecane)", "64", 787), ("P4", "E4 (tin, dtau 1e-5)", "64", 400),
    ("P5", "E1 on uniform 1/128 (reported)", "128", 400),
)


def project(path):
    rows = {r["mesh"]: r for r in (json.loads(line) for line in Path(path).read_text().splitlines() if line.strip())}
    a, b = rows["32"], rows["64"]
    fitted = float(np.log(b["per_iteration_s"] / a["per_iteration_s"]) / np.log(b["unknowns"] / a["unknowns"]))
    unknowns_128 = 2 * (2 * 128 + 1) ** 2 + 2 * (128 + 1) ** 2 + 4            # the corner splits add two nodes
    per_iteration = {k: r["per_iteration_s"] for k, r in rows.items()}
    iterations = {k: r["iterations"] / r["steps"] for k, r in rows.items()}
    projections = {}
    for exponent, name in ((fitted, "fitted"), (1.5, "1.5")):
        projections[name] = b["per_iteration_s"] * (unknowns_128 / b["unknowns"]) ** exponent
    memory_exponent = float(np.log(b["peak_rss_mb"] / a["peak_rss_mb"]) / np.log(b["unknowns"] / a["unknowns"]))
    memory_128 = b["peak_rss_mb"] * (unknowns_128 / b["unknowns"]) ** max(memory_exponent, 1.0)
    print(json.dumps(dict(fitted_exponent=fitted, per_iteration_128_s=projections, memory_exponent=memory_exponent,
                          peak_rss_128_mb=memory_128), indent=1))
    # the 1/16g and 1/32g per-iteration times: 1/32g has 1/32's unknowns, so 1/32's time; 1/16g from 1/32 by the
    # fitted exponent; iterations per step: those of the same unknown count measured, 1/64 uniform's for 1/128
    per_iteration.setdefault("32g", per_iteration["32"])
    per_iteration.setdefault("16g", per_iteration["32"] * (2756 / a["unknowns"]) ** fitted)
    per_iteration["128"] = max(projections.values())
    for key, source in (("32g", "32"), ("16g", "32"), ("128", "64")):
        iterations.setdefault(key, iterations[source])
    totals = {}
    print(f"{'process':8} {'run':34} {'mesh':5} {'steps':>6} {'it/step':>7} {'s/it':>7} {'hours':>7}")
    for process, name, mesh, steps in HEAVY:
        hours = steps * iterations[mesh] * per_iteration[mesh] / 3600
        totals[process] = totals.get(process, 0.0) + hours
        print(f"{process:8} {name:34} {mesh:5} {steps:6d} {iterations[mesh]:7.2f} {per_iteration[mesh]:7.2f} "
              f"{hours:7.2f}")
    print(json.dumps({"hours_by_process": totals}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        print(json.dumps(run(sys.argv[2])), flush=True)
    else:
        project(sys.argv[2])
