# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Measure the 3D transient heat factorization cache: peak memory, wall time and factorizations.

Each case runs ``solve_transient_heat_3d`` once in a fresh process that imports this checkout's
packages (not an installed galerkin) and prints peak RSS (``ru_maxrss``, POSIX only), the solve's
wall time and the number of sparse factorizations. "previous" is the same code with exact step
keys and eight held, the behaviour of main before the cache change.

The guards of #488 are reported, never asserted (memory and wall-clock stay out of required CI):

- (c') a geometric grid's peak RSS <= binary RSS + 4 x the per-factorization share measured
  with two held, x 1.1;
- (e) a grid cycling through three step sizes factors <= 3 times in <= 1.1 x the previous time.

The original guard test ran on a 16^3 box; there the allocator noise was comparable to one
factorization and one run failed, so it moved to 20^3 before it was ever a gate. Both 20^3 and
the pre-registered 24^3 case are here. Outputs JSON on stdout.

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
grid, previous, held, n, steps = sys.argv[1], sys.argv[2] == "previous", int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
if previous:
    thermal._STEP_GROUPING = 0.0
    if hasattr(thermal, "_TIME_ROUNDING"):
        thermal._TIME_ROUNDING = 0.0
thermal._FACTORIZATIONS = held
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


def probe(grid, *, previous=False, held=4, mesh=24, steps=200):
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
           "PYTHONPATH": os.pathsep.join(SOURCES + [os.environ.get("PYTHONPATH", "")])}
    out = subprocess.run([sys.executable, "-c", PROBE, grid, "previous" if previous else "current", str(held),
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
        rows[grid] = {"current": probe(grid, **size), "previous": probe(grid, previous=True, held=8, **size)}
    rows["geometric"]["current_two_held"] = probe("geometric", held=2, **size)
    binary = rows["binary"]["current"]["rss_mib"]
    share = (rows["geometric"]["current_two_held"]["rss_mib"] - binary) / 2
    report = {
        "date_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "machine": {"platform": platform.platform(), "processor": platform.processor() or platform.machine(),
                    "python": platform.python_version(), "cpus": os.cpu_count()},
        "case": {"box_mesh": [args.mesh] * 3, "nodes": (args.mesh + 1) ** 3, "steps": args.steps, "blas_threads": 1},
        "rows": rows,
        "guards_reported_not_asserted": {
            "c_prime_geometric_rss_mib": rows["geometric"]["current"]["rss_mib"],
            "c_prime_bound_mib": binary + 4 * share * 1.1,
            "linspace_rss_over_binary": rows["linspace"]["current"]["rss_mib"] / binary,
            "e_cycle_factorizations": rows["cyclic3"]["current"]["factorizations"],
            "e_cycle_time_over_previous": rows["cyclic3"]["current"]["seconds"] / rows["cyclic3"]["previous"]["seconds"],
        },
    }
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
