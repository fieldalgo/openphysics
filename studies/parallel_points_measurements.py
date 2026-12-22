# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The figures the parallel-points docs quote, measured on the machine it runs on.

- ``threads``: the slab's uncertainty report (Latin hypercube N = 64, R = 4) from a serial run at this
  process's default BLAS threads, against 4 workers (one thread each): byte identity, and the largest
  relative difference of any statistic and any sample output. Run it without OMP_NUM_THREADS or
  OPENBLAS_NUM_THREADS set.
- ``speed``: wall time of the slab's report at N = 256, R = 4 (1,024 runs) in this process and with
  1, 2 and 4 workers.
- ``memory``: the peak RSS of a worker that imported simcase and ran nothing, after the slab, and after
  one run of the slab meshed to about 50,000 nodes.

    python studies/parallel_points_measurements.py threads|speed|memory
"""
from __future__ import annotations

import copy
import json
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tests" / "simcase"), str(ROOT / "tests" / "_support"), str(ROOT / "tests" / "galerkin")]


def _report(spec, workers):
    from simcase import uncertainty
    from test_uncertainty_documents import model
    with tempfile.TemporaryDirectory() as d:
        uncertainty(spec, model=model(), out=d, workers=workers)
        return (Path(d) / "uncertainty.json").read_bytes()


def _numbers(a, b, worst):
    if isinstance(a, dict):
        for k in a:
            _numbers(a[k], b[k], worst)
    elif isinstance(a, list):
        for x, z in zip(a, b):
            _numbers(x, z, worst)
    elif isinstance(a, float) and a != b:
        worst.append(abs(a - b) / max(abs(b), 1e-300))


def threads() -> dict:
    import points_runners
    from test_uncertainty_documents import slab_spec
    spec = slab_spec(samples=64, replicates=4, seed=61, exceedance={"T_max": "322 K"})
    serial, parallel = _report(spec, None), _report(spec, 4)
    a, b = json.loads(serial), json.loads(parallel)
    stats, samples = [], []
    _numbers({k: a[k] for k in ("statistics",)}, {k: b[k] for k in ("statistics",)}, stats)
    _numbers([s.get("outputs") for s in a["samples"]], [s.get("outputs") for s in b["samples"]], samples)
    return {"serial_blas_threads": points_runners.blas_threads(), "identical": serial == parallel,
            "largest_statistic_difference": max(stats, default=0.0),
            "largest_sample_difference": max(samples, default=0.0)}


def speed() -> dict:
    from test_uncertainty_documents import slab_spec
    spec = slab_spec(samples=256, replicates=4, seed=31)
    out = {}
    for w in (None, 1, 2, 4):
        t = time.perf_counter()
        _report(spec, w)
        out[str(w)] = round(time.perf_counter() - t, 2)
    out["speed_up_4"] = round(out["None"] / out["4"], 2)
    return out


def memory() -> dict:
    from simcase import run_points, sweep_point
    from test_optimize import SLAB
    fine = sweep_point(copy.deepcopy(SLAB), "geometry.parameters.L.value", "50 mm")
    fine["mesh"] = {"element_size": "0.1 mm"}
    one = lambda point, runner: run_points([point], workers=1, _runner=f"points_runners:{runner}")[0]  # noqa: E731
    idle = one(SLAB, "process_only")["summary"]["_process"]["peak_rss"]
    slab = one(SLAB, "with_process")["summary"]["_process"]["peak_rss"]
    big = one(fine, "with_process")
    if big["status"] != "ok":
        return {"error": big["error"]}
    nodes = big["summary"].get("mesh", {}).get("nodes")
    mib = 2 ** 20
    return {"import_only_MiB": round(idle / mib, 1), "slab_MiB": round(slab / mib, 1),
            "fine_nodes": nodes, "fine_MiB": round(big["summary"]["_process"]["peak_rss"] / mib, 1)}


if __name__ == "__main__":
    print(json.dumps({"threads": threads, "speed": speed, "memory": memory}[sys.argv[1]](), indent=1))
