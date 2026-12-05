# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Time meshine's ``Domain.build`` and the vertex registration inside it.

Two inputs, each sized by one number:

- ``grid k``: k x k unit squares, each its own region, so every inner vertex is
  given four times and every inner edge twice (V = (k + 1)^2 points after merging);
- ``gon n``: one region, a regular n-gon (V = n, no vertex repeats).

Each sample runs in a fresh process with one BLAS thread and reports the best of
``--repeats`` builds: the whole ``build`` and the time spent in ``Domain._register``
(measured by wrapping it, so the wrapper's own call cost is included in both).
The report records the checkout commit, Python, numpy and the platform. This is a
benchmark: CI does not run it.

    python benchmarks/benchmark_domain_register.py --output ../register.json
"""

import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
DEFAULT_CASES = ["grid:8", "grid:16", "grid:32", "grid:64", "gon:256", "gon:1024", "gon:4096", "gon:16384"]


def worker(case: str, size: int, repeats: int) -> dict:
    sys.path[:0] = [str(ROOT / "packages/meshine/src")]
    import numpy as np
    from meshine import Domain, geometry, rectangle

    spent = [0.0]
    register = geometry.Domain._register

    def timed(self, p):
        t = time.perf_counter()
        i = register(self, p)
        spent[0] += time.perf_counter() - t
        return i

    geometry.Domain._register = timed

    def make() -> Domain:
        d = Domain(size=1.0)
        if case == "grid":
            for i in range(size):
                for j in range(size):
                    d.add_region(f"c{i}_{j}", rectangle(i, j, i + 1, j + 1))
        else:
            th = np.linspace(0.0, 2.0 * np.pi, size, endpoint=False)
            d.add_region("gon", np.column_stack([np.cos(th), np.sin(th)]))
        return d

    best_build = best_register = float("inf")
    for _ in range(repeats):
        d = make()
        spent[0] = 0.0
        t0 = time.perf_counter()
        pts, segs, _regions = d.build()
        t1 = time.perf_counter()
        best_build = min(best_build, t1 - t0)
        best_register = min(best_register, spent[0])
    return dict(case=case, size=size, points=len(pts), segments=len(segs),
                build_seconds=best_build, register_seconds=best_register)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="*", default=DEFAULT_CASES, help="case:size, case in grid, gon")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--output", type=Path, help="JSON report (outside the checkout)")
    ap.add_argument("--worker", nargs=3, metavar=("CASE", "SIZE", "REPEATS"), help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.worker:
        case, size, repeats = args.worker
        print(json.dumps(worker(case, int(size), int(repeats))))
        return

    import numpy as np
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    env = dict(os.environ, **{k: "1" for k in THREADS})
    rows = []
    for spec in args.cases:
        case, size = spec.split(":")
        if case not in ("grid", "gon"):
            raise SystemExit(f"unknown case {case!r}")
        out = subprocess.run([sys.executable, __file__, "--worker", case, size, str(args.repeats)],
                             env=env, capture_output=True, text=True, check=True).stdout
        row = json.loads(out.strip().splitlines()[-1])
        rows.append(row)
        print(f"{case:4s} {int(size):6d}  V {row['points']:6d}  build {row['build_seconds']:9.4f} s"
              f"  register {row['register_seconds']:9.4f} s", flush=True)
    report = dict(commit=commit, python=platform.python_version(), numpy=np.__version__,
                  platform=platform.platform(), machine=platform.machine(), repeats=args.repeats, rows=rows)
    if args.output:
        args.output.write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main()
