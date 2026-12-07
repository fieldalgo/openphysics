# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Absolute caps on a Studio thermal stress run under the engine's unknowns bound ("(c)").

Studio has no stress limit of its own (S1, decision (d)). The engine factors an elastic system of at
most 100,000 displacement unknowns (``MAXIMUM_FACTORED_UNKNOWNS``; until 2026-12-08 also the size
bound), a bound set on 2026-11-29 where a compact cube's direct factorisation crossed 4,096 MiB with
its elastic solve within 1,800 s. These checks ask what a run just under that bound costs through Studio's route (the server process, its mesh child and the
record).

Pre-registered 2026-12-06 before any time or memory was read; never loosened. Unknown counts may be
read first, without a solve.

- Cases, each through ``POST /api/model3d/run`` with a document as Studio writes it:
  - AC1: Studio's card 1 (``model3d-layer-stack-3d.json``, ``stress_card()`` of the S1 tests) at the
    smallest of 10, 9.5, 9 and 8.5 um whose displacement unknowns are at most 100,000.
  - AC2: the bound's compact cube (10 mm, steel 200 GPa, 0.3, 12 ppm/K, z0 fixed at 350 K, stress
    free at 300 K) on the meshloom route (a box) at 0.32 mm.
  - AC3: the same cube on the extrude route (one layer) at 0.37 mm.
  - Each in two modes: ``default`` (as Studio runs it) and ``direct`` (``ITERATIVE_ABOVE`` raised
    above the unknowns, so the factorisation runs: the path a refused iteration falls back to).
- Measured in one fresh Python process per case and mode, one BLAS/OpenMP thread, a TestClient in
  that process. Peak memory: max(the process's VmHWM, its children's ru_maxrss). Run time: wall clock
  from the POST to status ``done``.
- Gates, each case and mode: peak memory <= 4,096 MiB and run time <= 1,800 s, the two lines that set
  the engine's bound.
- Decided on the main-only job ``studio-stress3d-caps`` (GitHub's Ubuntu runner, 4 vCPU, 16 GiB) with
  ``OPENPHYSICS_STUDIO_STRESS_CAPS=1``; the registered cases are checked on every tier.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

FULL = os.environ.get("OPENPHYSICS_STUDIO_STRESS_CAPS") == "1"
MEMORY_MIB = 4096.0
RUN_SECONDS = 1800.0
CARD_SIZES = ("10 um", "9.5 um", "9 um", "8.5 um")
CASES = {"AC1": "card 1", "AC2": "cube, meshloom 0.32 mm", "AC3": "cube, extrude 0.37 mm"}
MODES = ("default", "direct")
THREADS = {k: "1" for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")}
STEEL = {"steel": {"thermal_conductivity": "50 W/(m K)", "youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
                   "linear_expansion_coefficient": "12 ppm/K"}}


def cube(route: str) -> dict:
    """The compact cube of the engine's bound ladder as a Studio document (physics at ``physics.heat``)."""
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    if route == "meshloom":
        features = [{"name": "block", "type": "box", **dict.fromkeys(keys[0::2], 0.0),
                     **dict.fromkeys(keys[1::2], 10.0), "material": "steel"}]
        size = "0.32 mm"
    else:
        features = [{"name": "stack", "type": "layers", "z0": 0,
                     "layers": [{"name": "a", "thickness": 10, "material": "steel"}]}]
        size = "0.37 mm"
    comp = {"dimension": "3d", "length_unit": "mm", "domain": {k: 0.0 if k.endswith("min") else 10.0 for k in keys},
            "background": {"material": None}, "features": features}
    return {"openphysics": "0.3", "name": f"bound cube ({route})",
            "geometry": {"version": 1, "components": {"c": comp}}, "materials": STEEL,
            "physics": {"heat": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                 "prescribed_temperature": {"z0": "350 K"}, "supports": {"z0": "fixed"}}},
            "mesh": {"element_size": size}}


def unknowns(doc: dict) -> int:
    from simcase import build_thermal3d_mesh
    built = build_thermal3d_mesh(json.loads(json.dumps(doc)))
    return 3 * int(getattr(built, "mesh", built).num_nodes)     # the meshloom route's result holds its mesh


#: E, nu, alpha of Studio's card 1 materials, as ``stress_card()`` of test_studio_stress3d.py writes them
ELASTIC = {"Si": ("130 GPa", 0.28, "2.6 ppm/K"), "Si (top)": ("130 GPa", 0.28, "2.6 ppm/K"),
           "SiO2": ("70 GPa", 0.17, "0.5 ppm/K"), "Cu": ("120 GPa", 0.34, "17 ppm/K")}


def card(size: str) -> dict:
    """Studio's card 1 with Solid mechanics as ``stress_card()`` writes it (z0 fixed, stress free at 300 K),
    at ``size``. Kept here, not imported, so that the main-only job runs this file alone."""
    from simcase.studio import heat3d_runs
    data = json.loads((Path(heat3d_runs.__file__).parent / "static" / "model3d-layer-stack-3d.json")
                      .read_text(encoding="utf-8"))
    for name, (e, nu, alpha) in ELASTIC.items():
        data["materials"][name].update({"youngs_modulus": e, "poisson_ratio": nu, "linear_expansion_coefficient": alpha})
    data["physics"]["heat"].update({"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                    "supports": {"z0": "fixed"}})
    data["mesh"]["element_size"] = size
    return data


def document(case: str) -> dict:
    """The case's document; AC1's size is chosen by unknown counts alone (no solve)."""
    if case == "AC1":
        from simcase.mechanics3d import MAXIMUM_FACTORED_UNKNOWNS      # the bound these caps were registered on
        admitted = [size for size in CARD_SIZES if unknowns(card(size)) <= MAXIMUM_FACTORED_UNKNOWNS]
        return card(admitted[-1])
    return cube("meshloom" if case == "AC2" else "extrude")


def _vmhwm_mib() -> float:
    with open("/proc/self/status", encoding="ascii") as status:
        for line in status:
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / 1024.0
    raise RuntimeError("no VmHWM in /proc/self/status")


def measure(case: str, mode: str) -> dict:
    """One case in this process (the child of ``test_the_cases_meet_the_caps``)."""
    import resource
    doc = document(case)
    n = unknowns(doc)
    if mode == "direct":
        from galerkin import _spd_solve
        _spd_solve.ITERATIVE_ABOVE = n + 1
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    t0 = time.monotonic()
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        if time.monotonic() - t0 > 2 * RUN_SECONDS:
            break
        time.sleep(0.2)
    seconds = time.monotonic() - t0
    record = client.get(f"/api/model3d/runs/{run_id}/record")
    out = {"case": case, "mode": mode, "element_size": doc["mesh"]["element_size"], "unknowns": n,
           "status": status["status"], "error": status.get("error"), "run_s": round(seconds, 2),
           "record_bytes": len(record.content) if record.status_code == 200 else None,
           "self_vmhwm_mib": round(_vmhwm_mib(), 1),
           "children_maxrss_mib": round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024.0, 1)}
    if record.status_code == 200:
        out["mesh"] = record.json()["values"].get("mesh")
    out["peak_mib"] = max(out["self_vmhwm_mib"], out["children_maxrss_mib"])
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    return out


def test_the_registered_cases_are_the_ones_listed():
    """Runs in every tier: the cases and lines the main-only job reports."""
    assert list(CASES) == ["AC1", "AC2", "AC3"] and MODES == ("default", "direct")
    assert (MEMORY_MIB, RUN_SECONDS) == (4096.0, 1800.0)
    assert CARD_SIZES == ("10 um", "9.5 um", "9 um", "8.5 um")


if FULL:
    @pytest.mark.parametrize("mode", MODES)
    @pytest.mark.parametrize("case", list(CASES))
    def test_the_cases_meet_the_caps(case, mode):
        env = {**os.environ, **THREADS}
        done = subprocess.run([sys.executable, __file__, case, mode], env=env, capture_output=True, text=True, check=False,
                              timeout=2 * RUN_SECONDS + 600, cwd=Path.cwd())
        assert done.returncode == 0, done.stderr[-4000:]
        row = json.loads(done.stdout.strip().splitlines()[-1])
        print("STUDIO-STRESS-CAPS", json.dumps(row, sort_keys=True))
        assert row["status"] == "done", row
        assert row["peak_mib"] <= MEMORY_MIB, row
        assert row["run_s"] <= RUN_SECONDS, row


if __name__ == "__main__":
    for key, value in THREADS.items():
        assert os.environ.get(key) == value, f"{key} must be 1 before numpy is imported"
    print(json.dumps(measure(sys.argv[1], sys.argv[2]), sort_keys=True))
