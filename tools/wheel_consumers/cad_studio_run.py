# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""From a STEP file to a heat and a structural result through an installed Studio's HTTP routes.

Run with the Python of a venv that has the product installed from wheels (tools/check_cad_wheel_install.py copies
this file out of the checkout and runs it with ``python -I``): it starts that venv's ``openphysics`` command on a free
port without a browser, and asks it what the page asks:

1. ``GET /api/model3d/cad/worker``: a worker is found, from the installed ``openphysics-cad-worker`` wheel, at the
   wheel's version;
2. ``POST /api/model3d/cad/step-list``: box_mm.step (a 20 x 10 x 5 mm box, from the repository's tests) lists one
   closed solid of 1,000 mm3;
3. ``POST /api/model3d/cad/replay`` of a document importing it: one body of six faces, 1,000 mm3;
4. ``POST /api/model3d/cad/mesh`` at h = 2 mm: tetrahedra whose volume is 1,000 mm3;
5. ``POST /api/model3d/cad/heat``: its faces z = 0 and z = 5 mm held at 300 and 320 K, k = 10 W/(m K): 8 W through
   each (the plate cases A7 and K1, relative 1e-8) and the energy balance (relative 1e-9);
6. ``POST /api/model3d/cad/runs`` and ``GET /api/model3d/cad/runs/{id}``: a structural study held normal on x = 0,
   y = 0 and z = 0 and pulled by 10 kN on x = 20 mm (the plate case EL1): every node's displacement the bar's field
   within 1e-9 of the largest, the loaded face's mean x displacement F L / (E A) = 0.02 mm (1e-9), von Mises 200 MPa
   (1e-9), the reaction on x = 0 -10 kN and the load 10 kN (1e-5 N), load work 0.2 J (1e-9);
7. the same routes with curved faces: truck_quarter_tube.step (a quarter tube, radii 10 and 15 mm, 8 mm long, its
   walls written as surfaces of revolution by another kernel) lists one closed solid, replays, meshes at h = 0.5 mm,
   and under 100 MPa on its bore with three symmetry planes meets Lame: the bore's mean radial displacement within
   0.301 % of 0.0145 mm and every node within 0.623 % of it of the closed form.

The values and tolerances are the corpus cases' (tests/simcase/cad_analysis_cases.json and
cad_structure_cases.json) and, for the tube, those of tests/simcase/test_studio_cad_imported_solve.py. Every step either passes or fails: nothing is skipped. The report (``--report``) lists
each step with what it got.
"""

import argparse
import base64
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.request

H_MM = 2.0
K = 10.0
E, NU, F = 200e9, 0.3, 10000.0
LENGTH, AREA = 0.02, 5e-5                      # x = 0 to 20 mm; the 10 x 5 mm section
WORKER_EXECUTABLE = "openphysics-cad-worker"
TUBE_H_MM = 0.5
TUBE_A, TUBE_B, TUBE_P = 0.010, 0.015, 100e6   # bore and outer radius (m), bore pressure (Pa)
STEPS = 16                                     # every step below; fewer is a failure, not a pass


class Failed(Exception):
    pass


def free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class Studio:
    def __init__(self, command, port, log):
        self.base = f"http://127.0.0.1:{port}"
        self.log = open(log, "wb")
        env = {k: v for k, v in os.environ.items() if k != "OPENPHYSICS_CAD_WORKER"}
        self.process = subprocess.Popen([command, "--port", str(port), "--no-browser"], stdout=self.log,
                                        stderr=subprocess.STDOUT, env=env, cwd=Path(log).parent)

    def wait(self, seconds=180):
        end = time.monotonic() + seconds
        while time.monotonic() < end:
            if self.process.poll() is not None:
                raise Failed(f"Studio exited with {self.process.returncode} before answering")
            try:
                with urllib.request.urlopen(self.base + "/api/model3d/cad/worker", timeout=5) as r:
                    return json.loads(r.read())
            except (urllib.error.URLError, ConnectionError, TimeoutError):
                time.sleep(0.5)
        raise Failed(f"Studio did not answer within {seconds} s")

    def get(self, path):
        with urllib.request.urlopen(self.base + path, timeout=900) as r:
            return json.loads(r.read())

    def post(self, path, body):
        request = urllib.request.Request(self.base + path, data=json.dumps(body).encode(),
                                         headers={"Content-Type": "application/json"}, method="POST")
        try:
            with urllib.request.urlopen(request, timeout=900) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as error:
            raise Failed(f"POST {path}: HTTP {error.code} {error.read()[:500]!r}") from None

    def stop(self):
        if self.process.poll() is None:
            self.process.terminate()
            try:
                self.process.wait(30)
            except subprocess.TimeoutExpired:
                self.process.kill()
                self.process.wait()
        self.log.close()


def close(got, want, rel=None, abs_=None):
    bound = abs_ if abs_ is not None else rel * abs(want)
    return abs(got - want) <= bound, bound


def arr(text, dtype, width=None):
    import numpy as np
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def document(step_name, step_text, sha256, listed):
    solid = listed["solids"][0]
    return {"format": "openphysics-cad", "version": 16, "name": "Installed check", "unit": "mm", "next_id": 4,
            "files": [{"id": "file1", "name": step_name, "sha256": sha256, "bytes": len(step_text.encode("utf-8")),
                       "text": step_text}],
            "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                            "item": solid["item"], "occurrence": solid["occurrence"]}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def run_until_done(studio, doc, study, h_mm, step, label):
    started = studio.post("/api/model3d/cad/runs", dict(doc=doc, study=study, h_mm=h_mm))
    if label == "structural":
        step("structural run started", started.get("ok") and started.get("run"), started=started)
    elif not (started.get("ok") and started.get("run")):
        step(f"{label} run done", False, started=started)
    end = time.monotonic() + 900
    while True:
        status = studio.get(f"/api/model3d/cad/runs/{started['run']}")
        if status.get("status") != "running" or time.monotonic() > end:
            break
        time.sleep(0.5)
    record = status.get("record") or {}
    step(f"{label} run done", status.get("status") == "done" and record, status=status.get("status"),
         code=status.get("code"), params=status.get("params"))
    return record


def faces_by_side(body):
    """The box's face references by side: x0, x20, y0, y10, z0, z5 (from each face's centroid)."""
    sides = {}
    for row in body["face_table"]:
        c = row["centroid_mm"]
        for axis, (lo, hi) in zip("xyz", ((0, 20), (0, 10), (0, 5))):
            for value in (lo, hi):
                if abs(c["xyz".index(axis)] - value) < 1e-9 and all(
                        abs(c[i] - (lo2 + hi2) / 2) < 1e-6 for i, (lo2, hi2) in enumerate(((0, 20), (0, 10), (0, 5)))
                        if i != "xyz".index(axis)):
                    sides[f"{axis}{value}"] = row["reference"]
    return sides


def run(args):
    import hashlib
    import numpy as np
    report = dict(steps=[], python=sys.version, executable=sys.executable)
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)

    def step(name, ok, **got):
        report["steps"].append(dict(step=name, ok=bool(ok), **got))
        print(("PASS " if ok else "FAIL ") + name + " " + json.dumps(got, default=str)[:400], flush=True)
        if not ok:
            raise Failed(name)

    command = shutil.which("openphysics", path=str(Path(sys.executable).parent))
    step("the venv's openphysics command", command is not None, command=command)
    others = [p for p in (shutil.which(WORKER_EXECUTABLE),) if p and Path(p).parent != Path(sys.executable).parent]
    step("no other CAD worker on PATH and OPENPHYSICS_CAD_WORKER unset",
         not others and "OPENPHYSICS_CAD_WORKER" not in os.environ, others=others)

    from importlib.metadata import version
    studio = Studio(command, free_port(), work / "studio.log")
    try:
        info = studio.wait()
        step("worker found from the wheel at its version",
             info.get("found") is True and info.get("source") == "wheel"
             and info.get("wheel_version") == version("openphysics-cad-worker"),
             worker=info, wheel=version("openphysics-cad-worker"))

        text = Path(args.step).read_text(encoding="utf-8")
        name = Path(args.step).name
        listed = studio.post("/api/model3d/cad/step-list", dict(name=name, text=text))
        solids = listed.get("solids") or []
        volume = solids[0]["measure"]["volume"] if solids else None
        step("STEP listing: one closed solid of 1000 mm3",
             listed.get("ok") and len(solids) == 1 and solids[0]["closed"] and close(volume, 1000.0, rel=1e-9)[0],
             solids=len(solids), volume_mm3=volume)

        doc = document(name, text, hashlib.sha256(text.encode("utf-8")).hexdigest(), listed)
        replay = studio.post("/api/model3d/cad/replay", dict(doc=doc))
        bodies = replay.get("bodies") or []
        volume = bodies[0]["measure"]["volume"] if bodies else None
        step("import and replay: one body of six faces, 1000 mm3",
             replay.get("ok") and len(bodies) == 1 and len(bodies[0]["face_table"]) == 6
             and close(volume, 1000.0, rel=1e-9)[0], volume_mm3=volume, code=replay.get("code"))
        sides = faces_by_side(bodies[0])
        step("the six sides have references", len(sides) == 6 and all(sides.values()), sides=sides)

        mesh = studio.post("/api/model3d/cad/mesh", dict(doc=doc, h_mm=H_MM))
        stats = mesh.get("stats") or {}
        step("mesh at h = 2 mm: tetrahedra of 1000 mm3",
             mesh.get("ok") and stats.get("tetrahedra", 0) > 0 and close(stats.get("volume_mm3", 0), 1000.0, rel=1e-9)[0],
             tetrahedra=stats.get("tetrahedra"), volume_mm3=stats.get("volume_mm3"), code=mesh.get("code"))

        heat_doc = dict(doc, materials=[dict(id="mat91", name="Material", thermal_conductivity=K)],
                        bodies=[dict(body="body3", material="mat91")],
                        conditions=[dict(id="bc92", kind="fixed_temperature", kelvin=300.0, faces=[sides["z0"]], unresolved=[]),
                                    dict(id="bc93", kind="fixed_temperature", kelvin=320.0, faces=[sides["z5"]], unresolved=[])])
        heat = studio.post("/api/model3d/cad/heat", dict(doc=heat_doc, h_mm=H_MM))
        values = (heat.get("record") or {}).get("values") or {}
        outward = values.get("outward_w") or {}
        q_in, q_out = outward.get(sides["z0"]), outward.get(sides["z5"])
        want = K * 2e-4 * 20 / 0.005                  # slab_rate: k A dT / L = 8 W
        ok_rates = q_in is not None and close(q_in, want, rel=1e-8)[0] and close(-q_out, want, rel=1e-8)[0]
        rates = list(outward.values())
        generated = sum(b["generated_w"] for b in (values.get("bodies") or {}).values())
        bound = max(1e-9 * max([abs(r) for r in rates] + [abs(generated)]), 1e-11) if rates else 0
        residual = sum(rates) - generated
        step("steady heat: 8 W through the 300 K and 320 K faces, balanced",
             heat.get("ok", True) and ok_rates and abs(residual) <= bound
             and abs(values.get("balance_w", 1e30) - residual) <= bound,
             outward_w={"z0": q_in, "z5": q_out}, want_w=want, balance_w=values.get("balance_w"), code=heat.get("code"))

        steel = dict(thermal_conductivity=10.0, density=2000.0, specific_heat=500.0, young_modulus=E,
                     poisson_ratio=NU, thermal_expansion=1.2e-05)
        structure_doc = dict(doc, materials=[dict(id="mat91", name="Material", **steel)],
                             bodies=[dict(body="body3", material="mat91")],
                             conditions=[dict(id="bc92", kind="symmetry", faces=[sides["x0"]], unresolved=[]),
                                         dict(id="bc93", kind="symmetry", faces=[sides["y0"]], unresolved=[]),
                                         dict(id="bc94", kind="symmetry", faces=[sides["z0"]], unresolved=[]),
                                         dict(id="bc95", kind="force", fx=F, fy=0.0, fz=0.0, faces=[sides["x20"]], unresolved=[])],
                             studies=[dict(id="study99", name="Study", kind="structural")])
        record = run_until_done(studio, structure_doc, "study99", H_MM, step, "structural")
        field = record["field"]
        nodes = arr(field["nodes_m"], "<f8", 3)
        u = arr(field["displacement_m"], "<f8", 3)
        vm = arr(field["von_mises_pa"], "<f8")
        tris = arr(field["boundary_faces"][sides["x20"]], "<u4", 3).astype(np.int64)
        s = record["values"]
        bar = np.column_stack([nodes[:, 0], -NU * nodes[:, 1], -NU * nodes[:, 2]]) * F / (E * AREA)
        nodal = float(np.max(np.abs(u - bar)))
        scale = float(np.max(np.abs(u)))
        p = nodes[tris]
        a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        mean_x_mm = float((u[tris].mean(axis=1)[:, 0] * a).sum() / a.sum() * 1e3)
        extension = F * LENGTH / (E * AREA) * 1e3   # bar_extension: 0.02 mm
        checks = dict(
            nodal=nodal <= 1e-9 * scale,
            mean=close(mean_x_mm, extension, rel=1e-9)[0],
            von_mises=bool(np.all(np.abs(vm - F / AREA) <= 1e-9 * F / AREA)),
            reaction=bool(np.max(np.abs(np.array(s["reactions_n"]["bc92"]) - [-F, 0, 0])) <= 1e-5),
            load=bool(np.max(np.abs(np.array(s["loads_n"]["bc95"]) - [F, 0, 0])) <= 1e-5),
            work=close(s["load_work_j"], 0.2, rel=1e-9)[0])
        step("structure: the bar's field, F L / (E A) = 0.02 mm, 200 MPa, -10 kN, 0.2 J", all(checks.values()),
             checks=checks, nodal_error_m=nodal, largest_m=scale, mean_x_mm=mean_x_mm, want_mm=extension,
             reaction_n=s["reactions_n"]["bc92"], load_n=s["loads_n"]["bc95"], load_work_j=s["load_work_j"])

        tube(studio, Path(args.tube), step)
    finally:
        studio.stop()
        report["ok"] = all(item["ok"] for item in report["steps"]) and len(report["steps"]) == STEPS
        if args.report:
            Path(args.report).write_text(json.dumps(report, indent=1, default=str) + "\n")
    return report


def tube(studio, path, step):
    """The quarter tube under bore pressure against Lame (test_an_imported_tube_under_pressure_meets_lame)."""
    import hashlib
    import numpy as np
    text = path.read_text(encoding="utf-8")
    listed = studio.post("/api/model3d/cad/step-list", dict(name=path.name, text=text))
    solids = listed.get("solids") or []
    step("curved STEP listing: the quarter tube is one closed solid",
         listed.get("ok") and len(solids) == 1 and solids[0]["closed"], solids=len(solids),
         volume_mm3=solids[0]["measure"]["volume"] if solids else None, code=listed.get("code"))
    doc = document(path.name, text, hashlib.sha256(text.encode("utf-8")).hexdigest(), listed)
    replay = studio.post("/api/model3d/cad/replay", dict(doc=doc))
    bodies = replay.get("bodies") or []
    table = bodies[0]["face_table"] if bodies else []
    planes = {axis: [f["reference"] for f in table
                     if f["surface"] == "plane" and abs(f["centroid_mm"][axis]) < 1e-9] for axis in range(3)}
    bore = [f["reference"] for f in table if f["surface"] != "plane" and np.hypot(*f["centroid_mm"][:2]) < 11]
    step("curved import and replay: three symmetry planes and a curved bore",
         replay.get("ok") and len(bodies) == 1 and all(planes.values()) and bore,
         faces=len(table), surfaces=sorted({f["surface"] for f in table}), bore=bore, code=replay.get("code"))
    mesh = studio.post("/api/model3d/cad/mesh", dict(doc=doc, h_mm=TUBE_H_MM))
    stats = mesh.get("stats") or {}
    step("curved mesh at h = 0.5 mm", mesh.get("ok") and stats.get("tetrahedra", 0) > 0,
         tetrahedra=stats.get("tetrahedra"), volume_mm3=stats.get("volume_mm3"), code=mesh.get("code"))
    young, nu = 200e9, 0.3
    tube_doc = dict(doc, materials=[dict(id="mat91", name="Material", thermal_conductivity=10.0, density=2000.0,
                                         specific_heat=900.0, young_modulus=young, poisson_ratio=nu)],
                    bodies=[dict(body="body3", material="mat91")],
                    conditions=[*(dict(id=f"bc{92 + axis}", kind="symmetry", faces=planes[axis], unresolved=[])
                                  for axis in range(3)),
                                dict(id="bc95", kind="pressure", pa=TUBE_P, faces=bore, unresolved=[])],
                    studies=[dict(id="study99", name="Study", kind="structural")])
    record = run_until_done(studio, tube_doc, "study99", TUBE_H_MM, step, "curved structural")
    field = record["field"]
    nodes = arr(field["nodes_m"], "<f8", 3)
    u = arr(field["displacement_m"], "<f8", 3)
    on_bore = np.unique(np.concatenate([arr(field["boundary_faces"][ref], "<u4", 3).ravel() for ref in bore]))
    r = np.hypot(nodes[:, 0], nodes[:, 1])
    ur = (u[:, 0] * nodes[:, 0] + u[:, 1] * nodes[:, 1]) / r
    c = TUBE_P * TUBE_A ** 2 / (TUBE_B ** 2 - TUBE_A ** 2)
    exact = ((1 - nu) * c * r + (1 + nu) * c * TUBE_B ** 2 / r) / young
    at_bore = 0.0145e-3
    mean_error = float(abs(ur[on_bore].mean() - at_bore))
    largest_error = float(np.abs(ur - exact).max())
    step("curved structure: Lame, bore mean within 0.301 % and every node within 0.623 % of 0.0145 mm",
         mean_error <= 0.00301 * at_bore and largest_error <= 0.00623 * at_bore,
         bore_mean_m=float(ur[on_bore].mean()), want_m=at_bore, mean_error_m=mean_error,
         largest_error_m=largest_error, nodes=len(nodes))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--step", required=True, help="tests/simcase/data/cad_step/box_mm.step (a copy)")
    ap.add_argument("--tube", required=True, help="tests/simcase/data/cad_step/truck_quarter_tube.step (a copy)")
    ap.add_argument("--work", required=True, help="a directory for Studio's log and working files")
    ap.add_argument("--report", help="write the steps as JSON here")
    args = ap.parse_args(argv)
    try:
        report = run(args)
    except Failed as error:
        print(f"FAILED: {error}", file=sys.stderr)
        return 1
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
