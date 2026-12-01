# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D meshing time estimate on documents outside its study, measured once through Studio's mesh job.

``mesh3d_time_bound_study.py`` measures the estimate (2 s plus 0.26 ms per estimated tetrahedron) on
Studio's cards and the G-3 and G-4 documents. This script runs, once each, documents it does not cover:
the repository's thin-gap and slow-patch test documents (``tests/simcase/test_studio_mesh3d_process.py``),
the G-2 box sets of seeds 0-9 at 0.25 mm (``tests/simcase/test_geometry_engine3d.py``), a sphere in a box on
the builder route, and Studio card 2 as shipped. Each goes through ``Mesh3DJobs`` (one child per job, as
Studio runs it), one job at a time; a job still running after 1200 s is cancelled. One JSON line per
document: the estimate, the outcome, the wall time and the tetrahedra built; ``exceeds_estimate`` when the
wall time is over the estimate.

Recorded run (``mesh3d_time_outside_results.jsonl``): main f3af49fd with the mesh-time rework, meshloom
kernel sha256 e5e240fe..., 2026-11-29, the cloud container of the study (Intel Xeon @ 2.30 GHz, 4 vCPU),
otherwise idle. Run from the repository root: ``python studies/mesh3d_time_outside.py [thin_gap g2 sphere
card2 slow_patch]``.
"""
import json, sys, time
from pathlib import Path


def main():
    sys.path.insert(0, "tests/simcase")
    import simcase
    from simcase.studio import mesh3d_jobs
    import test_studio_mesh3d_process as P
    from test_geometry_engine3d import g1_doc
    static = Path(simcase.__file__).parent / "studio" / "static"
    card2 = json.loads((static / "model3d-via-slab-3d.json").read_text())
    sphere = {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "m", "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), (-1, 1, -1, 1, -1, 1))),
        "background": {"material": "air"}, "features": [{"name": "ball", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 0.5, "material": "Cu"}]}}},
        "mesh": {"element_size": "0.1 m"}}
    which = sys.argv[1:] or ["thin_gap", "g2", "sphere", "card2", "slow_patch"]
    cases = []
    for w in which:
        if w == "thin_gap": cases.append(("thin_gap", P.thin_gap()))
        if w == "slow_patch": cases.append(("slow_patch", P.slow_patch()))
        if w == "g2": cases += [(f"G-2 seed {s}", g1_doc(s)[0]) for s in range(10)]
        if w == "sphere": cases.append(("sphere_in_box r 0.5 in 2 m at 0.1 m", sphere))
        if w == "card2": cases.append(("card 2 as shipped", card2))
    jobs = mesh3d_jobs.Mesh3DJobs()
    try:
        for label, doc in cases:
            est = mesh3d_jobs.estimate(doc, None)
            jobs.kept.clear()
            t0 = time.monotonic()
            job = jobs.start(doc, None)["job"]
            while (s := jobs.status(job))["status"] == "running":
                if time.monotonic() - t0 > 1200:
                    jobs.cancel(job); s = {"status": "cancelled at 1200 s", "elapsed_s": round(time.monotonic() - t0, 1)}; break
                time.sleep(0.05)
            built = int(len(next(iter(jobs.kept.values())).tetrahedra)) if s["status"] == "done" and jobs.kept else None
            row = {"case": label, "route": est.get("route"), "estimated_tetrahedra": est["tetrahedra"], "estimate_s": round(est["seconds"], 2),
                   "status": s["status"], "wall_s": s.get("elapsed_s"), "tetrahedra": built,
                   "error": (s.get("error") or {}).get("message", "")[:160] if isinstance(s.get("error"), dict) else s.get("error")}
            row["exceeds_estimate"] = bool(row["wall_s"] and row["wall_s"] > est["seconds"])
            print(json.dumps(row), flush=True)
    finally:
        jobs.shutdown()


if __name__ == "__main__":
    main()
