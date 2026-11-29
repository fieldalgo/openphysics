# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D meshing time bound, 2 s + 0.26 ms per estimated tetrahedron, against measured mesh jobs.

``mesh3d_estimate`` gives the meshloom and builder routes the time bound

    seconds = START_SECONDS + SECONDS_PER_TETRAHEDRON * T_est = 2 s + 0.26 ms * T_est

where T_est is the estimated tetrahedra (the count estimate itself is not part of this study). This
study meshes a fixed set of documents through Studio's own mesh job (``Mesh3DJobs.start``: one child
process per job, as Studio runs it; the kept mesh is cleared before each repeat, so every repeat
meshes) and records the estimate, the tetrahedra built and the job's wall time (``elapsed_s``: from
the start of the child to the result read). The bound is measured, not guaranteed: it holds on the
machine class of the recorded run, and a slower machine or a heavily loaded one can take longer.

Pre-registered with the coordinator (2026-11-29), before the constants were written:

- T1 (recorded here, not a CI gate): the bound and its words rounded up are at least the slowest
  measured repeat in every case. The constants stand only if T1 has no violation on main with the
  estimate of the graded-layer terms (ddaf0df9); otherwise the change stops, with no refit.
- T2 (targets chosen from this data after measuring, not evidence): bound / slowest repeat at most
  3.0 in every case, median at most 2.5.

Cases: Studio card 1 (``model3d-layer-stack-3d.json``) with t_ox 10 um and 5 um, and card 2
(``model3d-via-slab-3d.json``), each at the element sizes whose estimate is near 8k, 20k, 60k, 150k,
300k and 580k tetrahedra (skipped where the estimate's floor is above the target); and the G-3 and
G-4 documents of ``tests/simcase/test_mesh3d_estimate_transition.py`` (card 1 with SiO2 and via at 3.4
and 2.4 um; a 20 um Cu box at 2 um in a Si block at 40 um; card 1's via alone at 2 um). Three repeats.
``element_count_limit`` is raised in the documents only, so the 580k cases are meshed.

Recorded run (``mesh3d_time_bound_results.json``): main ddaf0df9, meshloom kernel built from it,
2026-11-29, a cloud container with an Intel Xeon @ 2.30 GHz, 4 vCPU, one thread per core, Linux,
Python 3.12, no OMP/RAYON/MKL/OPENBLAS variables set, one job at a time. T1: no violation; bound /
slowest repeat 1.34-2.66, median 2.34 (T2's targets met). The previous constant, 0.6 ms per estimated
tetrahedron with no fixed part, was 2.51-6.07 times the slowest repeat (median 5.22).

Run from the repository root (about 45 minutes on that machine):
``python studies/mesh3d_time_bound_study.py [repeats]``. One JSON line per run, then the summary.
"""
from __future__ import annotations

import json
import math
import statistics
import sys
import time
from pathlib import Path

TARGETS = (8_000, 20_000, 60_000, 150_000, 300_000, 580_000)


def _sized(base, h, unit):
    d = json.loads(json.dumps(base))
    d["mesh"] = {**d["mesh"], "element_size": f"{h:.4g} {unit}", "element_count_limit": 3_000_000}
    return d


def _controlled(base, controls):
    d = json.loads(json.dumps(base))
    d["mesh"] = {**d["mesh"], "controls": controls, "element_count_limit": 3_000_000}
    return d


def cases():
    """(label, document) of the study, in order."""
    import simcase
    from simcase.studio import mesh3d_jobs
    static = Path(simcase.__file__).parent / "studio" / "static"
    card1 = json.loads((static / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    card2 = json.loads((static / "model3d-via-slab-3d.json").read_text(encoding="utf-8"))
    thin = json.loads(json.dumps(card1))
    thin["geometry"]["parameters"]["t_ox"]["value"] = "5 um"

    def size_for(base, unit, hmax, target):
        h = hmax
        for _ in range(10):
            n = mesh3d_jobs.estimate(_sized(base, h, unit), None)["tetrahedra"]
            if abs(n / target - 1) < 0.04:
                return h
            h = min(hmax, h * (n / target) ** (1 / 3))
            if h == hmax and n > target:
                return None                         # the estimate's floor is above the target
        return h

    out = []
    for label, base, unit, hmax in (("card1 t_ox 10", card1, "um", 40.0), ("card1 t_ox 5", thin, "um", 40.0),
                                    ("card2", card2, "m", 0.1)):
        for target in TARGETS:
            h = size_for(base, unit, hmax, target)
            if h is not None:
                out.append((f"{label} ~{target // 1000}k", _sized(base, h, unit)))
    oxide = lambda h: [{"select": "SiO2", "element_size": f"{h} um"}, {"select": "via", "element_size": f"{h} um"}]
    out.append(("G-3 SiO2+via 3.4 um", _controlled(card1, oxide(3.4))))
    out.append(("G-3 SiO2+via 2.4 um", _controlled(card1, oxide(2.4))))
    out.append(("G-4 Cu box 2 um", {
        "openphysics": "0.3", "name": "G-4 Cu box in Si block",
        "geometry": {"version": 1, "components": {"c": {
            "dimension": "3d", "length_unit": "um",
            "domain": {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 200, "zmin": 0, "zmax": 200},
            "background": {"material": "Si"},
            "features": [{"name": "cu", "type": "box", "xmin": 90, "xmax": 110, "ymin": 90, "ymax": 110,
                          "zmin": 90, "zmax": 110, "material": "Cu"}]}}},
        "materials": {"Si": {"thermal_conductivity": "130 W/(m K)"}, "Cu": {"thermal_conductivity": "400 W/(m K)"}},
        "mesh": {"element_size": "40 um", "element_count_limit": 3_000_000,
                 "controls": [{"select": "cu", "element_size": "2 um"}]}}))
    out.append(("G-4 via 2 um", _controlled(card1, [{"select": "via", "element_size": "2 um"}])))
    return out


def words_up(seconds):
    """The bound in Studio's words, rounded up (meshTimeText)."""
    return math.ceil(seconds) if seconds < 60 else 60 * math.ceil(seconds / 60)


def main(repeats=3):
    from simcase.mesh3d_estimate import SECONDS_PER_TETRAHEDRON, START_SECONDS
    from simcase.studio import mesh3d_jobs
    jobs = mesh3d_jobs.Mesh3DJobs()
    summary = []
    try:
        for label, doc in cases():
            est = mesh3d_jobs.estimate(doc, None)
            walls, built = [], None
            for r in range(repeats):
                jobs.kept.clear()
                job = jobs.start(doc, None)["job"]
                while (status := jobs.status(job))["status"] == "running":
                    time.sleep(0.05)
                if status["status"] != "done":
                    raise SystemExit(f"{label}: the mesh job ended {status['status']}: {status['error']}")
                built = int(len(next(iter(jobs.kept.values())).tetrahedra))
                walls.append(status["elapsed_s"])
                print(json.dumps({"case": label, "size": doc["mesh"]["element_size"], "repeat": r + 1,
                                  "estimated_tetrahedra": est["tetrahedra"], "seconds": round(est["seconds"], 2),
                                  "tetrahedra": built, "wall_s": status["elapsed_s"]}), flush=True)
            bound = START_SECONDS + SECONDS_PER_TETRAHEDRON * est["tetrahedra"]
            summary.append((label, bound, max(walls), words_up(bound) >= max(walls)))
    finally:
        jobs.shutdown()
    ratios = [b / w for _, b, w, _ in summary]
    violations = [label for label, b, w, words in summary if b < w or not words]
    print(json.dumps({"T1_violations": violations, "bound_over_wall_min": round(min(ratios), 2),
                      "bound_over_wall_max": round(max(ratios), 2), "bound_over_wall_median": round(statistics.median(ratios), 2),
                      "T2_targets_met": max(ratios) <= 3.0 and statistics.median(ratios) <= 2.5}))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
