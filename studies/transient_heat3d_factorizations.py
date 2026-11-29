# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Measure the 3D transient heat factorization cache: peak memory, wall time, factorizations and solves.

Each case runs ``solve_transient_heat_3d`` once in a fresh process and prints peak RSS
(``ru_maxrss``, POSIX only), the solve's wall time, the number of sparse factorizations and the
number of triangular solves. Every case also prints the path and sha256 of the
``galerkin/_thermal3d.py`` it imported, so a row names the code it measured. Variants:

- "current": this checkout;
- "exact_path": this checkout with every step on the exact-key path (eight held, no grouping);
- "parent": the code before this change, imported from ``--parent-tree`` (a checkout of the
  parent commit, for example a ``git worktree``); left out without that option.

Memory and wall time are reported, side by side, and never asserted (they stay out of required
CI; they are machine-specific, and only the counts and the direction carry over). The study
judges only:

- (e) a grid cycling through three step sizes factors <= 3 times in <= 1.1 x the time of the
  reference variant (parent if given, else exact_path);
- the factorization counts (current <= reference on every row).

(c'), a memory guard registered after an earlier result, failed as registered (919.50 against
885.30 MiB on 2026-11-29); its formula counted two factorisations where one is alive, and no memory
bound replaces it. The script prints that line as a record and computes no memory bound.

``--long`` adds long near-uniform grids, linspace(0, 7, steps + 1) on 12^3 with 4000 steps and on
20^3 with 3000 steps: there a grouped step pays a second (refinement) solve on almost every step,
which the counts of solves show. Outputs JSON on stdout.

    python studies/transient_heat3d_factorizations.py [--mesh 24] [--steps 200] [--parent-tree DIR] [--long]
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def sources(tree):
    return [str(p / "src") for p in sorted((Path(tree) / "packages").iterdir()) if (p / "src").is_dir()]


PROBE = """
import hashlib, json, resource, sys, time
import numpy as np
import galerkin._thermal3d as thermal
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.transient_heat3d import solve_transient_heat_3d
grid, variant, n, steps = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
if variant == "exact_path":
    thermal._GROUPING_CAP = -1.0        # every step on the exact-key path
count = {"factorizations": 0, "solves": 0}
inner = thermal.splu
class Counted:
    def __init__(self, lu):
        self.lu = lu
    def solve(self, rhs):
        count["solves"] += 1
        return self.lu.solve(rhs)
def splu(*args, **kwargs):
    count["factorizations"] += 1
    return Counted(inner(*args, **kwargs))
thermal.splu = splu
cycle = np.tile([0.02, 0.035, 0.05], steps // 3 + 1)[:steps]
times = {"binary": np.arange(steps + 1) / 32.0, "linspace": np.linspace(0, 7, steps + 1),
         "geometric": np.concatenate([[0.0], np.geomspace(1e-3, 7, steps)]),
         "cyclic3": np.concatenate([[0.0], np.cumsum(cycle)])}[grid]
mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
start = time.perf_counter()
solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                        initial_temperature=np.full(mesh.num_nodes, 300.0),
                        prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                        heat_source_density=1e3)
seconds = time.perf_counter() - start
print(json.dumps({"rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, "seconds": seconds,
                  **count, "module": thermal.__file__,
                  "module_sha256": hashlib.sha256(open(thermal.__file__, "rb").read()).hexdigest()}))
"""


def probe(grid, variant, *, mesh, steps, parent=None):
    tree = parent if variant == "parent" else ROOT
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
           "PYTHONPATH": os.pathsep.join(sources(tree))}
    out = subprocess.run([sys.executable, "-I", "-c", "import sys; sys.path[:0] = sys.argv.pop(1).split(sys.argv.pop(1))\n"
                          + PROBE, env["PYTHONPATH"], os.pathsep, grid, variant, str(mesh), str(steps)],
                         check=True, capture_output=True, text=True, env=env, cwd=tree)
    return json.loads(out.stdout.strip().splitlines()[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mesh", type=int, default=24)
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--parent-tree", default=None, help="a checkout of the code before this change")
    parser.add_argument("--long", action="store_true", help="add the long near-uniform linspace rows")
    args = parser.parse_args()
    variants = ["current", "exact_path"] + (["parent"] if args.parent_tree else [])
    reference = "parent" if args.parent_tree else "exact_path"
    cases = {grid: (grid, args.mesh, args.steps) for grid in ("binary", "linspace", "geometric", "cyclic3")}
    if args.long:
        cases.update({"linspace 12^3 x 4000": ("linspace", 12, 4000), "linspace 20^3 x 3000": ("linspace", 20, 3000)})
    rows = {name: {v: probe(grid, v, mesh=n, steps=steps, parent=args.parent_tree) for v in variants}
            for name, (grid, n, steps) in cases.items()}
    cycle = rows["cyclic3"]
    report = {
        "date_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "machine": {"platform": platform.platform(), "processor": platform.processor() or platform.machine(),
                    "python": platform.python_version(), "cpus": os.cpu_count()},
        "case": {"box_mesh": [args.mesh] * 3, "nodes": (args.mesh + 1) ** 3, "steps": args.steps, "blas_threads": 1},
        "reference": reference,
        "rows": rows,
        "judged": {
            "e_cycle_factorizations": cycle["current"]["factorizations"],
            "e_cycle_time_over_reference": cycle["current"]["seconds"] / cycle[reference]["seconds"],
            "e_met": (cycle["current"]["factorizations"] <= 3
                      and cycle["current"]["seconds"] <= 1.1 * cycle[reference]["seconds"]),
            "factorizations_not_above_reference": all(r["current"]["factorizations"] <= r[reference]["factorizations"]
                                                      for r in rows.values()),
        },
        "registered guard (c')": ("not met: 919.50 against 885.30 MiB on 2026-11-29; its formula counted two "
                                  "factorisations where one is alive, and no memory bound replaces it"),
    }
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
