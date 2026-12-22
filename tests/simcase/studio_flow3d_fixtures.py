# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record fixture of Studio's 3D flow run (P7): the route's record of (d), the shipped Stokes duct.

The duct is meshed on the extrude route (meshine.extrude, deterministic arithmetic), so the fixture is the route's own
record with no stored mesh. Run ids, the document digest's run and ``result_sha256`` (engine bits) are not compared.

    python tests/simcase/studio_flow3d_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
"""
from __future__ import annotations

import base64
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURES = HERE / "studio_session_fixtures"
RECORD = FIXTURES / "model3d-flow-stokes3d-run-record.json"
F64_TOL, F32_TOL = 1e-9, 1e-6
MAX_BYTES = 2_000_000
FIELDS = ("speed", "velocity_x", "velocity_y", "velocity_z", "pressure")


def document() -> dict:
    return json.loads((ROOT / "examples" / "simcase" / "flow_duct_stokes3d.json").read_text(encoding="utf-8"))


def fresh_record() -> dict:
    from fastapi.testclient import TestClient
    from simcase.studio import app
    with TestClient(app) as client:
        run_id = client.post("/api/model3d/run", json={"doc": copy.deepcopy(document())}).json()["run"]
        while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
            time.sleep(0.05)
        assert status["status"] == "done", status
        return client.get(f"/api/model3d/runs/{run_id}/record").json()


def _f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4").astype(np.float64)


def _strip(record):
    """The record without its run ids and engine digests (compared elsewhere: F1)."""
    out = copy.deepcopy(record)
    for part in (out, out["values"], out["surface"]):
        part.pop("run", None)
    out["values"].pop("result_sha256", None)
    return out


def compare(got, want):
    """``(problems, worst float64, worst float32)``. Exact: the document, the mesh and surface geometry, the labels,
    units, names and counts. Solve results: each surface field (float32) within 1e-6 of its largest entry; float64
    numbers within 1e-9 of their scale (a force component or the force balance's sum: the largest force; a flow rate
    or the mass balance's sum: the largest inflow; a pressure: the largest |pressure|; any other its own size)."""
    got, want = _strip(got), _strip(want)
    problems, w64, w32 = [], 0.0, 0.0
    gs, ws = got.pop("surface"), want.pop("surface")
    for name in FIELDS:
        a, b = _f32(gs.pop(name)), _f32(ws.pop(name))
        if a.shape != b.shape:
            problems.append(f"surface.{name}")
            continue
        w32 = max(w32, float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300)))
    for key in ("values",):
        gs.pop(key, None), ws.pop(key, None)        # the shown field's copy of a field above
    numeric = [k for k in ws if isinstance(ws[k], dict) and set(ws[k]) == {"value", "unit"}]
    for k in numeric:
        g, w = gs.pop(k), ws.pop(k)
        if g["unit"] != w["unit"]:
            problems.append(f"surface.{k}.unit")
        else:
            w32 = max(w32, abs(g["value"] - w["value"]) / max(abs(w["value"]), 1e-300))
    if gs != ws:
        problems.append("surface (geometry)")
    gv, wv = got.pop("values"), want.pop("values")
    forces = [c for b in wv["boundaries"] for c in b["force"]["value"]]
    largest_force = max(abs(c) for c in forces)
    inflow = wv["balance"]["largest_inflow"]["value"]
    largest_p = max(abs(wv["minimum_pressure"]["value"]), abs(wv["maximum_pressure"]["value"]))

    def close(a, b, scale):
        nonlocal w64
        w64 = max(w64, abs(a - b) / max(scale, abs(b), 1e-300))

    if [b["name"] for b in gv["boundaries"]] != [b["name"] for b in wv["boundaries"]]:
        problems.append("values.boundaries")
    else:
        for g, w in zip(gv.pop("boundaries"), wv.pop("boundaries")):
            close(g["flow_rate"]["value"], w["flow_rate"]["value"], inflow)
            for a, b in zip(g["force"]["value"], w["force"]["value"]):
                close(a, b, largest_force)
    for k, scale in (("minimum_pressure", largest_p), ("maximum_pressure", largest_p), ("viscous_dissipation", 0.0)):
        close(gv.pop(k)["value"], wv.pop(k)["value"], scale)
    gb, wb = gv.pop("balance"), wv.pop("balance")
    for k in ("sum", "largest_inflow"):
        close(gb[k]["value"], wb[k]["value"], inflow)
    ge, we = gv.pop("equilibrium"), wv.pop("equilibrium")
    for a, b in zip(ge["sum"], we["sum"]):
        close(a, b, largest_force)
    close(ge["ratio"], we["ratio"], 0.0)
    gn, wn = gv.pop("force_note"), wv.pop("force_note")
    if gn.split(":")[0] != wn.split(":")[0]:
        problems.append("values.force_note")
    if gv != wv:
        problems.append("values (other)")
    if got != want:
        problems.append("record (other)")
    return problems, w64, w32


def write() -> None:
    record = fresh_record()
    text = json.dumps(record, separators=(",", ":"), ensure_ascii=False) + "\n"
    RECORD.write_text(text, encoding="utf-8")
    print(RECORD.name, len(text.encode("utf-8")))


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        write()
    else:
        raise SystemExit(__doc__)
