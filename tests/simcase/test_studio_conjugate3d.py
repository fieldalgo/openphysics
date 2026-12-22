# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of thermal.conjugate3d.

Checks (fixed before the Studio route was written; never loosened):
- the route's arrays have the SHA-256 of simcase.run and of ``simcase.solve_conjugate_heat3d`` on the route's kept
  mesh read back;
- the route's record equals the record written from the direct result (run ids excluded), and its values are the
  summary's (region temperatures, pressure drop, mixing-cup temperatures, the heat each solid gives the fluid, the
  energy balance, the largest cell Peclet number and the warnings). Format: thermal-conjugate3d-run-v1;
- the temperature and the flow speed at the surface equal numpy on the result arrays within float32 rounding
  (rel <= 1e-6), the temperature being the default field;
- the probe answers both fields; a menu entry is refused.
Document: examples/simcase/conjugate_block_duct3d.json with its element size doubled to 0.8 mm (a quicker mesh; the
example's own size is run in the browser and by the example table).
"""

from __future__ import annotations

import base64
import copy
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, mesh3d_from_arrays, run  # noqa: E402
from simcase.studio import app, heat3d_runs, model3d_api  # noqa: E402

EXAMPLE = Path(__file__).parents[2] / "examples" / "simcase" / "conjugate_block_duct3d.json"
WAIT = 600.0
RECORD = "thermal-conjugate3d-run-v1"


@pytest.fixture
def client():
    model3d_api.jobs.kept.clear()                # order-independent: no kept mesh or run of another test file
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def document():
    doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    doc["mesh"]["element_size"] = "0.8 mm"
    return doc


def done(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    assert status["status"] == "done", status.get("error")
    return run_id


def answer(client, run_id, what, **params):
    reply = client.get(f"/api/model3d/runs/{run_id}/{what}", params=params)
    assert reply.status_code == 200, reply.text
    return reply.json()


def decoded(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)


def shas(arrays):
    def one(a):
        a = np.ascontiguousarray(np.asarray(a))
        return hashlib.sha256(str(a.dtype).encode() + str(a.shape).encode() + a.tobytes()).hexdigest()
    return {k: one(v) for k, v in arrays.items()}


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def direct_record(runs, route, result, doc):
    direct = heat3d_runs.Run("h3d-000000000000", route.key, route.component, copy.deepcopy(doc), route.expected,
                             status="done", step="done", reused=route.reused, route=route.route, kept=route.kept,
                             unit=route.unit, pm_per_unit=route.pm_per_unit)
    direct.result = result
    direct.values = runs._values(direct, result, route.kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    return runs.record(direct.id)


@pytest.fixture
def solved(client):
    doc = document()
    run_id = done(client, copy.deepcopy(doc))
    return client, doc, run_id, model3d_api.runs.get(run_id)


def test_the_route_is_simcase_and_its_record_the_direct_one(solved):
    client, doc, run_id, route = solved
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    on_mesh = simcase.solve_conjugate_heat3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    a, b, c = shas(route.result.arrays()), shas(on_mesh.arrays()), shas(whole.arrays())
    print(f"route: {len(a)} arrays, SHA-256 equal to the solve on the kept mesh {a == b} and to simcase.run {a == c}")
    assert a == b == c
    reply = client.get(f"/api/model3d/runs/{run_id}/record")
    record = reply.json()
    assert record["result"] == RECORD and record["document"] == doc
    assert canonical(record) == canonical(direct_record(model3d_api.runs, route, on_mesh, doc))
    s, v = whole.summary(), record["values"]
    for key in ("temperature_by_region", "pressure_drop", "mixing_cup_temperature", "solid_to_fluid_heat_rate",
                "maximum_cell_peclet_number", "flow_model", "element_order", "warnings"):
        assert v[key] == json.loads(json.dumps(s[key])), key
    assert v["relative_energy_balance"] == s["energy_balance"]["relative_energy_balance"]
    print(f"record {len(reply.content)} bytes")
    assert len(reply.content) <= 4 * 2 ** 20


def test_the_fields_at_the_surface_are_numpy_s(solved):
    client, _, run_id, route = solved
    res, nodes = route.result, np.asarray(route.kept.surface["surface_nodes"], dtype=np.int64)
    speed = np.zeros(len(res.mesh.nodes))
    speed[res.flow_node_map()] = np.linalg.norm(
        np.asarray(res.flow.velocity, dtype=np.float64)[:len(res.prepared.fluid_mesh.nodes)], axis=1)
    want = {"temperature": np.asarray(res.heat.temperature, dtype=np.float64)[nodes], "velocity_magnitude": speed[nodes]}
    surfaces = {"temperature": answer(client, run_id, "surface"),
                "velocity_magnitude": answer(client, run_id, "surface", field="velocity_magnitude")}
    got = {"temperature": decoded(surfaces["temperature"]["temperature"]),
           "velocity_magnitude": decoded(surfaces["velocity_magnitude"]["values"])}
    for field, ref in want.items():
        err = float(np.abs(got[field] - ref).max() / max(np.abs(ref).max(), np.finfo(float).tiny))
        print(f"{field}: rel {err:.3g}")
        assert err <= 1e-6
    assert float(want["velocity_magnitude"].max()) > 0.0


def test_the_probe_answers_both_fields_and_a_menu_entry_is_refused(solved):
    client, _, run_id, _ = solved
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": 2})
    assert reply.status_code == 400
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [4.0, 1.0, 0.3]})
    assert probe.status_code == 200, probe.text
    found = probe.json()
    assert found["temperature"]["unit"] == "K" and found["velocity_magnitude"]["unit"] == "m/s"
    assert 299.0 < found["temperature"]["value"] < 400.0
