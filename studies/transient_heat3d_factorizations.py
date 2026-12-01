# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Measure the 3D transient heat factorization cache: peak memory, wall time and factorizations.

Each case runs ``solve_transient_heat_3d`` once in a fresh process that imports this checkout's
packages (not an installed galerkin) and prints peak RSS (``ru_maxrss``, POSIX only), the solve's
wall time and the number of sparse factorizations. "previous" is the same code with every step
on the exact-key path (eight held, no grouping), which is what the cache did before this change.

Memory and wall time are reported, previous beside current, and never asserted (they stay out of
required CI; they are machine-specific, and only the counts and the direction carry over). The
study judges only:

- (e) a grid cycling through three step sizes factors <= 3 times in <= 1.1 x the previous time;
- the factorization counts.

(c'), a memory guard registered after an earlier result, failed as registered (919.50 against
885.30 MiB on 2026-11-29); its formula counted two factorisations where one is alive, and no memory
bound replaces it. The script prints that line as a record and computes no memory bound.

Outputs JSON on stdout.

    python studies/transient_heat3d_factorizations.py [--mesh 24] [--steps 200]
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
SOURCES = [str(p / "src") for p in sorted((ROOT / "packages").iterdir()) if (p / "src").is_dir()]

PROBE = """
import json, resource, sys, time
import numpy as np
import galerkin._thermal3d as thermal
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.transient_heat3d import solve_transient_heat_3d
grid, previous, n, steps = sys.argv[1], sys.argv[2] == "previous", int(sys.argv[3]), int(sys.argv[4])
if previous:
    thermal._GROUPING_CAP = -1.0        # every step on the exact-key path: the previous cache
count = [0]
inner = thermal.splu
def splu(*args, **kwargs):
    count[0] += 1
    return inner(*args, **kwargs)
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
print(json.dumps({"rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                  "seconds": time.perf_counter() - start, "factorizations": count[0]}))
"""


def probe(grid, *, previous=False, mesh=24, steps=200):
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
           "PYTHONPATH": os.pathsep.join(SOURCES + [os.environ.get("PYTHONPATH", "")])}
    out = subprocess.run([sys.executable, "-c", PROBE, grid, "previous" if previous else "current",
                          str(mesh), str(steps)], check=True, capture_output=True, text=True, env=env, cwd=ROOT)
    return json.loads(out.stdout.strip().splitlines()[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mesh", type=int, default=24)
    parser.add_argument("--steps", type=int, default=200)
    args = parser.parse_args()
    size = dict(mesh=args.mesh, steps=args.steps)
    rows = {}
    for grid in ("binary", "linspace", "geometric", "cyclic3"):
        rows[grid] = {"current": probe(grid, **size), "previous": probe(grid, previous=True, **size)}
    cycle = rows["cyclic3"]
    report = {
        "date_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "machine": {"platform": platform.platform(), "processor": platform.processor() or platform.machine(),
                    "python": platform.python_version(), "cpus": os.cpu_count()},
        "case": {"box_mesh": [args.mesh] * 3, "nodes": (args.mesh + 1) ** 3, "steps": args.steps, "blas_threads": 1},
        "rows": rows,
        "judged": {
            "e_cycle_factorizations": cycle["current"]["factorizations"],
            "e_cycle_time_over_previous": cycle["current"]["seconds"] / cycle["previous"]["seconds"],
            "e_met": (cycle["current"]["factorizations"] <= 3
                      and cycle["current"]["seconds"] <= 1.1 * cycle["previous"]["seconds"]),
            "factorizations_not_above_previous": all(r["current"]["factorizations"] <= r["previous"]["factorizations"]
                                                     for r in rows.values()),
        },
        "registered guard (c')": ("not met: 919.50 against 885.30 MiB on 2026-11-29; its formula counted two "
                                  "factorisations where one is alive, and no memory bound replaces it"),
    }
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
