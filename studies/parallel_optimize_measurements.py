# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The figures the parallel-optimize docs quote, measured on the machine it runs on.

A heavier point than the tests' slab: the flat slab meshed 200 x 100 (about 20,000 nodes), with SLSQP
on a 3-variable target (k, T0, q) and a 4-variable one (with the left temperature replaced by two
variables on two sides). Wall time in this process and with 2 and 4 workers, the runs recorded and the
ones the pool made unasked, and a 4-start multi-start at workers None and 4.

    python studies/parallel_optimize_measurements.py
"""
from __future__ import annotations

import copy
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tests" / "simcase"), str(ROOT / "tests" / "_support"), str(ROOT / "tests" / "galerkin")]

H = "physics.heat1."
VARIABLES = [
    {"name": "k", "path": H + "thermal_conductivity", "lower": "20 W/(m K)", "upper": "80 W/(m K)",
     "start": "50 W/(m K)"},
    {"name": "T0", "path": H + "prescribed_temperature.left", "lower": "290 K", "upper": "310 K", "start": "300 K"},
    {"name": "q", "path": H + "inward_heat_flux.right", "lower": "5e4 W/m^2", "upper": "1.5e5 W/m^2",
     "start": "1e5 W/m^2"},
    {"name": "qt", "path": H + "inward_heat_flux.top", "lower": "0 W/m^2", "upper": "2e4 W/m^2",
     "start": "1e4 W/m^2"},
]


def spec(d: int) -> dict:
    return {"variables": copy.deepcopy(VARIABLES[:d]),
            "objective": {"result": "maximum_temperature", "target": "330 K"},
            "method": "SLSQP", "max_evaluations": 40}


def model() -> dict:
    from test_optimize import FLAT_SLAB
    m = copy.deepcopy(FLAT_SLAB)
    m["mesh"] = {"subdivision_count": [200, 100]}
    m["physics"]["heat1"]["inward_heat_flux"]["top"] = "1e4 W/m^2"
    return m


def timed(s, workers):
    from simcase import optimize
    t = time.perf_counter()
    r = optimize(copy.deepcopy(s), model=model(), workers=workers)
    return round(time.perf_counter() - t, 2), r


def main() -> dict:
    out = {}
    for d in (3, 4):
        row, reference = {}, None
        for w in (None, 2, 4):
            seconds, r = timed(spec(d), w)
            text = json.dumps(r.as_dict())
            reference = reference or text
            row[str(w)] = {"seconds": seconds, "evaluations": r.evaluations, "status": r.status,
                           "unrecorded_runs": r.unrecorded_runs, "identical": text == reference}
        out[f"{d}_variables"] = row
    multi = {**spec(3), "starts": {"count": 4, "seed": 1}}
    row, reference = {}, None
    for w in (None, 4):
        seconds, r = timed(multi, w)
        text = json.dumps(r.as_dict())
        reference = reference or text
        row[str(w)] = {"seconds": seconds, "evaluations": r.evaluations, "identical": text == reference}
    out["4_starts"] = row
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
