# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of em.moving_conductor3d (the document shown and run as its file writes it).

Checks (fixed before the Studio route was written; never loosened):
- S1: the route's arrays have the SHA-256 of ``simcase.solve_moving_conductor3d`` on the route's kept mesh read back
  and of ``simcase.run``;
- S2: (also for two translating plates, each with its own speed) the values are the summary's, unchanged after the JSON round trip (the per-body motion block, the engine's
  motion block, the conductor loss, the sources, the flux walls and the regions) and the warnings are its codes in its
  order, each with the engine's text and physmat's English and Korean sentence;
- S3: each field at the surface equals numpy on the result arrays within float32 rounding (rel <= 1e-6), |B| first;
- S4: the route's record equals the record written from the direct result, run ids excluded, its document the input;
- S5: a kept mesh above 170,000 edges is refused before the solve child starts (E-MESH-COUNT at mesh.element_size),
  in words that give the count; the examples are not refused and carry their estimate;
- S6: Cancel during the solve ends the child within 5 s, removes its directory and keeps the mesh;
- S7: the kind's refusals reach the page in the kind's words, code and path; those before the mesh start nothing;
- S8: the warnings are the kind's one for one, with code, path, text, both sentences and the acknowledgement; the sphere at
  40 mm has exactly its acknowledged W-MOVING-RESOLUTION; at 400 m/s with accept_peclet the plate's list is the
  summary's and holds W-MOVING-PECLET and W-MOVING-SKIN-CELLS (amendment 2 of the registration).
Documents: moving_sphere_40mm.json (the shipped rotating sphere at 40 mm throughout) and
moving_conductor3d_plate_under_coil.json at 8 mm (refusals and warnings), 3.54 mm (Cancel) and the sphere at 20 mm
(171,022 edges: the bound).
"""

from __future__ import annotations

import base64
import copy
import hashlib
import json
import os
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
from physmat.units import DIAGNOSTIC_CODES  # noqa: E402
from simcase import Document, DocumentError, mesh3d_from_arrays, run  # noqa: E402
from simcase.studio import app, heat3d_runs, model3d_api, moving_conductor3d_runs, run_kinds  # noqa: E402

EXAMPLES = Path(__file__).parents[2] / "examples" / "simcase"
SPHERE = Path(__file__).with_name("moving_sphere_40mm.json")          # the shipped sphere at 40 mm throughout: the registered mesh
PLATE = EXAMPLES / "moving_conductor3d_plate_under_coil.json"
WAIT = 900.0
RECORD = "em-moving-conductor3d-run-v1"
FIELDS = ("magnetic_flux_density_magnitude", "current_density_magnitude", "joule_power_density", "speed",
          "magnetic_peclet_number")


def sphere_doc(size=None):
    doc = json.loads(SPHERE.read_text(encoding="utf-8"))
    if size:
        doc["mesh"]["element_size"] = size
    return doc


def plate_doc(size="8 mm"):
    doc = json.loads(PLATE.read_text(encoding="utf-8"))
    doc["mesh"]["element_size"] = size
    return doc


def _clear():
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.fixture(scope="module")
def client():
    _clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    _clear()


def wait(client, run_id):
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return status


def started(client, doc, **more):
    reply = client.post("/api/model3d/run", json={"doc": doc, **more})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"]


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


def direct_record(runs, route, held, doc):
    direct = heat3d_runs.Run("h3d-000000000000", route.key, route.component, copy.deepcopy(doc), route.expected,
                             status="done", step="done", reused=route.reused, route=route.route, kept=route.kept,
                             unit=route.unit, pm_per_unit=route.pm_per_unit)
    direct.result = held
    direct.values = runs._values(direct, held, route.kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    return runs.record(direct.id)


@pytest.fixture(scope="module")
def sphere(client):
    doc = sphere_doc()
    run_id = started(client, copy.deepcopy(doc))
    status = wait(client, run_id)
    assert status["status"] == "done", status.get("error")
    return doc, run_id, model3d_api.runs.get(run_id), status


def test_the_row_is_a_child_solve_with_the_kind_s_public_mesher_and_solver():
    row = run_kinds.RUN_KINDS["em.moving_conductor3d"]
    assert (row.record, row.child_solve, row.answers) == (RECORD, True, moving_conductor3d_runs)
    assert row.mesher is simcase.build_moving_conductor3d_mesh and row.solver is simcase.solve_moving_conductor3d


def test_s1_s2_s4_the_route_is_simcase_its_values_the_summary_and_its_record_the_direct_one(client, sphere):
    doc, run_id, route, status = sphere
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    on_mesh = simcase.solve_moving_conductor3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    a, b, c = shas(route.result.arrays()), shas(on_mesh.arrays()), shas(whole.arrays())
    print(f"route: {len(a)} arrays, SHA-256 equal to the solve on the kept mesh {a == b} and to simcase.run {a == c}")
    assert a == b == c and len(a) == 11
    s, v = json.loads(json.dumps(whole.summary())), answer(client, run_id, "values")
    for key in moving_conductor3d_runs.SUMMARY_KEYS:
        assert v[key] == s[key], key
    # amendment 2; W-MOVING-THIN since the potential's estimate (acknowledged in the example)
    assert [w["code"] for w in v["warnings"]] == s["warnings"] == ["W-MOVING-RESOLUTION", "W-MOVING-THIN"]
    reason = doc["physics"]["spin"]["accept"]["W-MOVING-RESOLUTION"]
    assert [(w["acknowledged"], w["message"]) for w in v["warnings"]] == [(d.acknowledged, d.message)
                                                                          for d in whole.warnings]
    assert v["warnings"][0]["acknowledged"] == reason
    assert v["mesh"]["edges"] == s["mesh"]["edges"] == moving_conductor3d_runs.edge_count(mesh.mesh.tets)
    est = status["solve_estimate"]
    assert est["edges"] == s["mesh"]["edges"] and not est["confirm"] and est["seconds_low"] < est["seconds_high"]
    record = answer(client, run_id, "record")
    assert record["result"] == RECORD and record["document"] == doc
    direct = direct_record(model3d_api.runs, route, moving_conductor3d_runs.held_of(on_mesh), doc)
    assert canonical(record) == canonical(direct)


def test_s3_the_fields_at_the_surface_are_numpy_s_and_the_probe_gives_all_five(client, sphere):
    _, run_id, route, _ = sphere
    arrays = route.result.arrays()
    tri = model3d_api.runs._tri_tets(route)
    want = {"magnetic_flux_density_magnitude": np.linalg.norm(arrays["magnetic_flux_density"], axis=1),
            "current_density_magnitude": np.linalg.norm(arrays["current_density"], axis=1),
            "joule_power_density": arrays["joule_power_density"],
            "speed": np.linalg.norm(arrays["velocity"], axis=1),
            "magnetic_peclet_number": arrays["magnetic_peclet_number"]}
    assert answer(client, run_id, "surface")["field"] == FIELDS[0]
    for name in FIELDS:
        got = decoded(answer(client, run_id, "surface", field=name)["values"])
        ref = np.asarray(want[name], dtype=np.float64)[tri]
        err = float(np.abs(got - ref).max() / max(np.abs(ref).max(), np.finfo(float).tiny))
        print(f"{name}: rel {err:.3g}")
        assert err <= 1e-6 and float(ref.max()) > 0.0
    found = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [10.0, 20.0, 5.0]}).json()
    units = {name: moving_conductor3d_runs.FIELDS[name][1] for name in FIELDS}
    assert {name: found[name]["unit"] for name in FIELDS} == units and found["region"] == "ball"
    # the force per volume on the conductor at the point: J x B from the run's own J and B there
    assert found["lorentz_force_density"]["unit"] == "N/m^3" and len(found["lorentz_force_density"]["value"]) == 3
    assert found["lorentz_force_density_magnitude"]["value"] == pytest.approx(
        float(np.linalg.norm(found["lorentz_force_density"]["value"])), rel=1e-12)
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"field": "temperature"})
    assert reply.status_code == 400


def test_s8_the_warnings_are_the_summary_s_with_the_engine_s_text_and_both_sentences(client):
    doc = plate_doc()
    entry = doc["physics"]["brake"]
    entry["motion"]["plate"]["translation"]["velocity"] = ["400 m/s", "0 m/s", "0 m/s"]
    entry["accept_peclet"] = True
    run_id = started(client, copy.deepcopy(doc))
    assert wait(client, run_id)["status"] == "done"
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    got = answer(client, run_id, "values")["warnings"]
    assert [w["code"] for w in got] == whole.summary()["warnings"]
    assert {"W-MOVING-PECLET", "W-MOVING-SKIN-CELLS"} <= set(whole.summary()["warnings"])   # amendment 2
    assert len(got) == len(whole.warnings)
    for w, d in zip(got, whole.warnings):
        assert (w["code"], w["path"], w["message"], w["acknowledged"]) == (d.code, d.path, d.message, d.acknowledged)
        assert (w["en"], w["ko"]) == (DIAGNOSTIC_CODES[d.code]["en"], DIAGNOSTIC_CODES[d.code]["ko"])


def two_plates():
    """The plate example with a second aluminium plate 5 mm below it (air between), each translating at its own speed:
    the document of the registration's X2."""
    doc = plate_doc()
    layers = doc["geometry"]["components"]["stack"]["features"][0]["layers"]
    layers[0:1] = [{"name": "below", "thickness": 5, "material": "air"},
                   {"name": "lower", "thickness": 5, "material": "aluminium"},
                   {"name": "between", "thickness": 5, "material": "air"}]
    doc["physics"]["brake"]["motion"]["plate"]["region"] = "plate"            # the layer, not the material
    doc["physics"]["brake"]["motion"]["lower"] = {"region": "lower",
                                                  "translation": {"velocity": ["2 m/s", "0 m/s", "0 m/s"]}}
    return doc


@pytest.mark.slow                      # 15 s; slow to keep the default selection's addition under 60 s
def test_s2_two_bodies_each_keep_their_own_force_torque_and_loss(client):
    doc = two_plates()
    run_id = started(client, copy.deepcopy(doc))
    status = wait(client, run_id)
    assert status["status"] == "done", status.get("error")
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    s, v = json.loads(json.dumps(whole.summary())), answer(client, run_id, "values")
    assert list(v["motions"]) == list(s["motions"]) == ["plate", "lower"]
    for name in ("plate", "lower"):
        assert v["motions"][name] == s["motions"][name], name
    a, b = (v["motions"][n]["lorentz_force"]["values"][0] for n in ("plate", "lower"))
    print(f"drag: plate {a:.6g} N, lower {b:.6g} N")
    assert a != b
    assert shas(model3d_api.runs.get(run_id).result.arrays()) == shas(whole.arrays())


def _change(doc, case):
    entry = doc["physics"]["brake"]
    if case == "a translation across its faces":
        entry["motion"]["plate"]["translation"]["velocity"] = ["0 m/s", "0 m/s", "1 m/s"]
    elif case == "a sliding contact":
        doc["geometry"]["components"]["stack"]["features"][0]["layers"][0]["material"] = "copper"
        doc["materials"]["copper"] = {"electrical_conductivity": "5.8e7 S/m"}
    elif case == "a Peclet number above 1":
        doc["materials"]["aluminium"]["electrical_conductivity"] = "5.8e7 S/m"
    elif case == "an unknown key":
        entry["frequency"] = "50 Hz"
    elif case == "coils and an applied field":
        entry["applied_flux_density"] = ["1 mT", "0 mT", "0 mT"]
    elif case == "a region without a material":
        doc["geometry"]["components"]["stack"]["features"][0]["layers"][0]["material"] = "steel"
    return doc


#: the kind's refusal, and whether it comes before the mesh step (Run refuses at once) or at the solve (in the child)
REFUSALS = {"a translation across its faces": "solve", "a sliding contact": "solve", "a Peclet number above 1": "solve",
            "an unknown key": "read", "coils and an applied field": "read", "a region without a material": "read"}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_s7_the_kind_s_refusals_in_its_words_code_and_path(client, case):
    doc = _change(plate_doc(), case)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    want = (errors[0].message, errors[0].code, errors[0].path) if len(errors) == 1 else \
        (str(err.value), err.value.code, err.value.path)
    before = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": doc})
    if REFUSALS[case] == "read":
        assert reply.status_code == 400, reply.text
        body = reply.json()
        print(f"{case}: {body.get('code')} at {body.get('path')}")
        assert (body["detail"], body.get("code"), body.get("path")) == want
        assert model3d_api.runs.solve_processes_started == before
        return
    status = wait(client, reply.json()["run"])
    assert status["status"] == "error"
    error = status["error"]
    print(f"{case}: {error['code']} at {error.get('path')}")
    assert (error["message"], error["code"], error.get("path")) == want


@pytest.mark.slow
def test_s5_a_mesh_above_the_bound_is_refused_before_the_solve_child_starts(client):
    doc = sphere_doc("20 mm")
    before = model3d_api.runs.solve_processes_started
    status = wait(client, started(client, copy.deepcopy(doc)))
    assert status["status"] == "error"
    error = status["error"]
    print(error["message"])
    assert (error["code"], error["path"]) == ("E-MESH-COUNT", "mesh.element_size")
    assert "171,022 edges" in error["message"] and "at most 170,000" in error["message"]
    assert "simcase.run" in error["message"]
    assert model3d_api.runs.solve_processes_started == before and not model3d_api.jobs.child_running()


def test_s6_cancel_ends_the_solve_child_and_keeps_the_mesh(client):
    doc = plate_doc("3.54 mm")
    status = wait(client, started(client, copy.deepcopy(doc)))
    assert status["status"] == "confirm" and status["error"]["code"] == "W-CONFIRM"   # an estimate above 2 minutes
    assert status["solve_estimate"]["confirm"] and status["solve_estimate"]["edges"] == 157_717
    run_id = started(client, copy.deepcopy(doc), confirmed=True)
    r = model3d_api.runs.get(run_id)
    t0 = time.monotonic()
    while r.solve_process is None or not r.solve_process.is_alive():
        assert time.monotonic() - t0 < 300
        time.sleep(0.05)
    time.sleep(1.0)                                    # inside the solve
    process, workdir = r.solve_process, r.solve_dir
    t0 = time.monotonic()
    reply = client.post(f"/api/model3d/runs/{run_id}/cancel").json()
    while process.is_alive():
        assert time.monotonic() - t0 < 5.0
        time.sleep(0.02)
    ended = time.monotonic() - t0
    print(f"Cancel ended the solve child in {ended:.2f} s")
    assert reply["cancelled"] and ended <= 5.0 and not os.path.exists(workdir)
    assert client.get(f"/api/model3d/runs/{run_id}").json()["status"] == "cancelled"
    comp = next(iter(doc["geometry"]["components"]))
    assert model3d_api.jobs.kept_for(doc, comp) is not None
