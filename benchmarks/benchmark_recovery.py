# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Segment recovery counters of meshloom's boundary recovery (V15 of the 3D plan).

Cases of the plan (docs/packages/meshine/validation3d.md):
- C3, the chip package: substrate 10 x 10 x [0, 1], die 4 x 4 x 0.5 centred on top,
  mold 10 x 10 x [1, 2.5] around the die; three regions, the interfaces as facets.
- C1 at h = 0.1: until the curved primitives (M7) exist, a frequency-11 geodesic
  subdivision of the icosahedron on the unit sphere (edges about 0.1), every vertex
  projected to the sphere and rounded: nearly cospherical points.

Each repetition runs in a fresh process: the PLC check, then segment recovery on the
elementary segments. Reported per case: Steiner points per segment, exact-stage calls
per inserted vertex (input-point exact predicates plus mixed-point big-integer calls),
walk steps per vertex, insertions per output vertex and the time. V15: a counter may
not exceed twice the value measured in the pull request that introduces it. This is
a benchmark: CI does not run it.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS")


def _cases():
    """tests/meshloom/recovery_cases.py, loaded by path (the cases and counters live with the tests)."""
    spec = importlib.util.spec_from_file_location("recovery_cases", ROOT / "tests" / "meshloom" / "recovery_cases.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CASES = ("C3", "C1-geodesic-h0.1")


def worker(case: str) -> dict:
    sys.path[:0] = [str(ROOT / "packages/meshloom/src")]
    return _cases().counters(case)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--worker", default=None, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.worker:
        print(json.dumps(worker(a.worker)))
        return
    env = dict(os.environ, **{k: "1" for k in THREADS})
    results = {}
    for case in CASES:
        runs = []
        for _ in range(a.repeats):
            out = subprocess.run([sys.executable, __file__, "--worker", case, "--output", os.devnull],
                                 env=env, capture_output=True, text=True, encoding="utf-8", check=True)
            runs.append(json.loads(out.stdout.strip().splitlines()[-1]))
        counters = {k: runs[0][k] for k in ("points", "facets", "segments", "steiner_points", "steiner_per_segment",
                                            "exact_calls_per_vertex", "walk_steps_per_vertex",
                                            "insertions_per_output_vertex", "tetrahedra")}
        # the counters are deterministic; only the times vary
        assert all(all(r[k] == counters[k] for k in counters) for r in runs)
        results[case] = dict(counters=counters,
                             median_seconds=dict(check=statistics.median(r["check_seconds"] for r in runs),
                                                 recovery=statistics.median(r["recovery_seconds"] for r in runs)),
                             runs=runs)
    rev = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True,
                         encoding="utf-8").stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain"], capture_output=True,
                                text=True, encoding="utf-8").stdout.strip())
    record = dict(benchmark="meshloom segment recovery V15 counters", created=datetime.now(timezone.utc).isoformat(),
                  revision=rev, checkout_dirty=dirty,
                  benchmark_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  python=sys.version, platform=platform.platform(), processor=platform.processor(),
                  cpu_count=os.cpu_count(), cases=results)
    a.output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    for case, r in results.items():
        print(case, json.dumps(r["counters"]), json.dumps(r["median_seconds"]))


if __name__ == "__main__":
    main()
