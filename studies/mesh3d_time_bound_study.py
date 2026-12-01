# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D meshing time estimate, 2 s + 0.26 ms per estimated tetrahedron, against measured mesh jobs.

``mesh3d_estimate`` gives the meshloom and builder routes the time estimate

    seconds = START_SECONDS + SECONDS_PER_TETRAHEDRON * T_est = 2 s + 0.26 ms * T_est

where T_est is the estimated tetrahedra (the count estimate itself is not part of this study). This
study meshes a fixed set of documents through Studio's own mesh job (``Mesh3DJobs.start``: one child
process per job, as Studio runs it; the kept mesh is cleared before each repeat, so every repeat
meshes) and records the estimate, the tetrahedra built and the job's wall time (``elapsed_s``: from
the start of the child to the result read). The estimate is measured, not guaranteed: no run exceeded it on the
machine class of the recorded run, and a slower machine or a heavily loaded one can take longer.

Pre-registered (2026-11-29), before the constants were written:

- T1 (recorded here, not a CI gate): the estimate and its words rounded up are at least the slowest
  measured repeat in every case. The constants stand only if T1 has no violation on main with the
  estimate of the graded-layer terms (ddaf0df9); otherwise the change stops, with no refit.
- T2 (targets chosen from this data after measuring, not evidence): estimate / slowest repeat at most
  3.0 in every case, median at most 2.5.

Cases: Studio card 1 (``model3d-layer-stack-3d.json``) with t_ox 10 um and 5 um, and card 2
(``model3d-via-slab-3d.json``), each at the element sizes whose estimate is near 8k, 20k, 60k, 150k,
300k and 580k tetrahedra (skipped where the estimate's floor is above the target); and the G-3 and
G-4 documents of ``tests/simcase/test_mesh3d_estimate_transition.py`` (card 1 with SiO2 and via at 3.4
and 2.4 um; a 20 um Cu box at 2 um in a Si block at 40 um; card 1's via alone at 2 um). Three repeats.
``element_count_limit`` is raised in the documents only, so the 580k cases are meshed.

Recorded run (``mesh3d_time_bound_results.json``): main ddaf0df9, meshloom kernel built from it,
2026-11-29, a cloud container with an Intel Xeon @ 2.30 GHz, 4 vCPU, one thread per core, Linux,
Python 3.12, no OMP/RAYON/MKL/OPENBLAS variables set, one job at a time. T1: no violation; estimate /
slowest repeat 1.34-2.66, median 2.34 (T2's targets met). The previous constant, 0.6 ms per estimated
tetrahedron with no fixed part, was 2.51-6.07 times the slowest repeat (median 5.22).

Run from the repository root (about 45 minutes on that machine):
``python studies/mesh3d_time_bound_study.py [repeats] [--out FILE]``. One JSON line per run (the keys of
the results file's ``runs``), then the summary line; ``--out`` writes the recorded-run file in the format
of ``mesh3d_time_bound_results.json`` (its header, ``summary``, ``skipped`` and ``runs``).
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


def cases(skipped=None):
    """(label, document) of the study, in order; a target whose estimate's floor at the largest size is
    above it is left out and, when ``skipped`` is a list, recorded there."""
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
            elif skipped is not None:
                skipped.append({"case": f"{label} ~{target // 1000}k",
                                "reason": "the estimate's floor at the largest size is above the target",
                                "floor_estimated_tetrahedra": mesh3d_jobs.estimate(_sized(base, hmax, unit), None)["tetrahedra"]})
    oxide = lambda h: [{"select": "SiO2", "element_size": f"{h} um"}, {"select": "via", "element_size": f"{h} um"}]
    out.append(("G-3 SiO2+via 3.4 um", _controlled(card1, oxide(3.4))))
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
    out.append(("G-3 SiO2+via 2.4 um", _controlled(card1, oxide(2.4))))   # last, as in the recorded run
    return out


def words_up(seconds):
    """The estimate in Studio's words, rounded up (meshTimeText)."""
    return math.ceil(seconds) if seconds < 60 else 60 * math.ceil(seconds / 60)


def _header():
    """The recorded run's fields: what was measured, where and with what."""
    import hashlib
    import os
    import platform
    import subprocess
    import meshloom
    kernel = Path(meshloom.__file__).parent / "_kernel.abi3.so"
    try:
        main_sha = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        main_sha = "unknown"
    try:
        cpu = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                   if line.startswith("model name"))
    except (OSError, StopIteration):
        cpu = platform.processor() or "unknown"
    threads = {k: os.environ[k] for k in ("OMP_NUM_THREADS", "RAYON_NUM_THREADS", "MKL_NUM_THREADS",
                                          "OPENBLAS_NUM_THREADS") if k in os.environ}
    return {"study": "studies/mesh3d_time_bound_study.py", "date": time.strftime("%Y-%m-%d", time.gmtime()),
            "main": main_sha,
            "kernel": (f"meshloom _kernel.abi3.so sha256 {hashlib.sha256(kernel.read_bytes()).hexdigest()}"
                       if kernel.exists() else "meshloom kernel not found"),
            "machine": f"{cpu}, {os.cpu_count()} CPUs, {platform.system()} {platform.release()}",
            "python": platform.python_version(),
            "threads": (", ".join(f"{k}={v}" for k, v in threads.items()) or "no OMP/RAYON/MKL/OPENBLAS variables set")
                       + "; one mesh job at a time"}


def main(repeats=3, out=None):
    """Measure every case; print one JSON line per run, then the summary line; with ``out``, write the
    recorded-run file in the format of ``mesh3d_time_bound_results.json``."""
    from simcase.mesh3d_estimate import SECONDS_PER_TETRAHEDRON, START_SECONDS
    from simcase.studio import mesh3d_jobs
    skipped = []
    studied = cases(skipped)
    jobs = mesh3d_jobs.Mesh3DJobs()
    runs, summary = [], []
    try:
        for label, doc in studied:
            est = mesh3d_jobs.estimate(doc, None)
            walls, built = [], None
            for r in range(repeats):
                jobs.kept.clear()
                job = jobs.start(doc, None)["job"]
                while (status := jobs.status(job))["status"] == "running":
                    time.sleep(0.05)
                if status["status"] != "done":
                    raise SystemExit(f"{label}: the mesh job ended {status['status']}: {status['error']}")
                kept = next(iter(jobs.kept.values()))
                built = int(len(kept.tetrahedra))
                walls.append(status["elapsed_s"])
                row = {"case": label, "size": doc["mesh"]["element_size"], "repeat": r + 1, "route": kept.route,
                       "estimated_tetrahedra": est["tetrahedra"], "tetrahedra": built, "wall_s": status["elapsed_s"]}
                runs.append(row)
                print(json.dumps(row), flush=True)
            estimate_s = START_SECONDS + SECONDS_PER_TETRAHEDRON * est["tetrahedra"]
            old = 6e-4 * est["tetrahedra"]
            summary.append({"case": label, "estimated_tetrahedra": est["tetrahedra"], "tetrahedra": built,
                            "wall_s_max": max(walls), "bound_s": round(estimate_s, 2), "words_s": words_up(estimate_s),
                            "bound_over_wall": round(estimate_s / max(walls), 2), "old_bound_s": round(old, 2),
                            "old_bound_over_wall": round(old / max(walls), 2)})
    finally:
        jobs.shutdown()
    ratios = [row["bound_s"] / row["wall_s_max"] for row in summary]
    violations = [row["case"] for row in summary if row["bound_s"] < row["wall_s_max"] or row["words_s"] < row["wall_s_max"]]
    totals = {"T1_violations": violations,
              "bound_over_wall": {"min": round(min(ratios), 2), "max": round(max(ratios), 2),
                                  "median": round(statistics.median(ratios), 2)}}
    print(json.dumps({**totals, "T2_targets_met": max(ratios) <= 3.0 and statistics.median(ratios) <= 2.5}), flush=True)
    if out:
        record = {**_header(), "bound": "2 s + 0.26 ms x estimated tetrahedra (meshloom and builder routes)", **totals,
                  "T2_targets": "bound / wall <= 3.0 in every case, median <= 2.5; chosen from this data after measuring, "
                                "not evidence",
                  "summary": summary, "skipped": skipped, "runs": runs}
        Path(out).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("repeats", nargs="?", type=int, default=3)
    parser.add_argument("--out", help="write the recorded-run file (the format of mesh3d_time_bound_results.json)")
    args = parser.parse_args()
    main(args.repeats, args.out)
