# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of the round-twelve engines (R12): narrow ducts in acoustics.pressure3d and mechanics.topology3d.

Pre-registered (fixed before implementation, 2026-12-21; never loosened):
- N1, T1 (the route's part): the Studio route's arrays have the SHA-256 of simcase.run and of the kind's solve on
  the route's kept mesh read back.
- S2: the route's record equals the record written from the direct result (run ids excluded); its values equal
  simcase.run's summary (the narrow regions' effective fluids; the compliance at the start and end, the updates and
  why the run stopped). New format: mechanics-topology3d-run-v1.
- S3: |u| and the densities at the surface equal numpy on the result arrays within float32 rounding (rel <= 1e-6).
- P: the (t1) route run <= 60 s with one thread, (n1) <= 10 s; each record <= 4 MB.
Documents (n1) and (t1): studio_session_fixtures/model3d-round12-documents.json (the examples
acoustic_narrow_slit_duct and topology_cantilever3d; the screen's setters write them, node S1).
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

DOCUMENTS = json.loads((Path(__file__).parent / "studio_session_fixtures" / "model3d-round12-documents.json")
                       .read_text(encoding="utf-8"))
WAIT = 600.0
SOLVERS = {"narrow": simcase.solve_acoustics3d, "topology": simcase.solve_topology3d}
RECORDS = {"narrow": "acoustics-pressure3d-run-v1", "topology": "mechanics-topology3d-run-v1"}
BUDGET = {"narrow": 10.0, "topology": 60.0}


@pytest.fixture
def client():
    model3d_api.jobs.kept.clear()                # order-independent: no kept mesh or run of another test file
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def document(name):
    return copy.deepcopy(DOCUMENTS[name])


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


def held(run_id):
    return model3d_api.runs.get(run_id)


_TOPOLOGY: list = []


def topology_run(client):
    """The id of the topology document's finished run, solved once for the two tests that ask for its fields; the
    client fixture empties the store between them, so the run is put back."""
    if not _TOPOLOGY:
        _TOPOLOGY.append(held(done(client, document("topology"))))
    with model3d_api.runs.lock:
        model3d_api.runs.runs[_TOPOLOGY[0].id] = _TOPOLOGY[0]
    return _TOPOLOGY[0].id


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


@pytest.mark.parametrize("name", list(DOCUMENTS))
def test_n1_t1_s2_p_the_route_is_simcase_and_its_record_the_direct_one(client, name):
    doc = document(name)
    run_id = done(client, copy.deepcopy(doc))
    route = held(run_id)
    if name == "topology" and not _TOPOLOGY:
        _TOPOLOGY.append(route)                    # the tests of its fields read this run
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    on_mesh = SOLVERS[name](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    a, b, c = shas(route.result.arrays()), shas(on_mesh.arrays()), shas(whole.arrays())
    print(f"route {name}: {len(a)} arrays, SHA-256 equal to the solve on the kept mesh {a == b} and to simcase.run "
          f"{a == c}")
    assert a == b == c
    reply = client.get(f"/api/model3d/runs/{run_id}/record")
    record = reply.json()
    assert record["result"] == RECORDS[name] and record["document"] == doc
    assert canonical(record) == canonical(direct_record(model3d_api.runs, route, on_mesh, doc))
    summary = whole.summary()
    v = record["values"]
    if name == "narrow":
        assert v["narrow_ducts"] == summary["narrow_ducts"]
    else:
        assert (v["initial_compliance"]["value"], v["compliance"]["value"], v["iterations"], v["reason"],
                v["final_volume_fraction"]) == (summary["initial_compliance"]["value"], summary["compliance"]["value"],
                                                summary["iteration_count"], summary["reason"],
                                                summary["final_volume_fraction"])
        assert v["compliance_history"]["values"] == np.asarray(whole.compliance).tolist()
    t0 = time.monotonic()
    done(client, copy.deepcopy(doc))
    reused = time.monotonic() - t0
    print(f"P {name}: mesh reused {reused:.2f} s, record {len(reply.content)} bytes")
    assert reused <= BUDGET[name] and len(reply.content) <= 4 * 2 ** 20


def test_n3_a_pressure_record_without_narrow_ducts_has_no_narrow_values(client):
    doc = json.loads((Path(__file__).parents[2] / "examples" / "simcase" / "acoustic_duct.json").read_text("utf-8"))
    run_id = done(client, doc)
    assert "narrow_ducts" not in answer(client, run_id, "values")


def test_s3_the_topology_fields_at_the_surface_are_numpy_s(client):
    run_id = topology_run(client)
    res = held(run_id).result
    kept = held(run_id).kept
    tri_tets = np.asarray(model3d_api.runs._tri_tets(held(run_id)))
    nodes = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    want = {"filtered_density": np.asarray(res.filtered_density)[tri_tets],
            "design_density": np.asarray(res.design_density)[tri_tets],
            "displacement_magnitude": np.linalg.norm(np.asarray(res.displacement, dtype=np.float64), axis=1)[nodes]}
    for field, ref in want.items():
        got = decoded(answer(client, run_id, "surface", field=field)["values"])
        err = float(np.abs(got - ref).max() / max(np.abs(ref).max(), np.finfo(float).tiny))
        print(f"S3 {field}: rel {err:.3g}")
        assert err <= 1e-6
    assert answer(client, run_id, "surface")["field"] == "filtered_density"       # the default


def test_topology_refuses_a_menu_entry_and_answers_the_probe(client):
    run_id = topology_run(client)
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": 2})
    assert reply.status_code == 400
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [1.5, 0.5, 0.25]})
    assert probe.status_code == 200, probe.text
    assert {"filtered_density", "design_density", "displacement_magnitude"} <= set(probe.json())
