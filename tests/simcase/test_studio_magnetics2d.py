# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's transient magnetics (2D): the route (magnetics2d_runs.py) and its records.

Pre-registered (fixed before implementation, 2026-12-21; never loosened; amendments A3, A4):
- S2: the route's arrays have the SHA-256 of simcase.run and of solve_<kind> on the route's mesh; the route's record
  equals the record written from the direct result; its values equal the summary.
- S3: the kept instants are every m-th instant from 0 plus the last, m the smallest for which the record fits 8 MB
  with at most 401 kept (A3.1); instant k answers time[k] (angle[k]) and the arrays at index k.
- S4: |B|, B_x, B_y, A and J at every kept instant against numpy on the result arrays: rel <= 1e-6 (float32); a
  machine's J the windings' turns I / area (A3.2), computed here.
- P: route runs (e1), (e2), (m1') <= 10 s, (m3') <= 20 s with one thread; each record <= 8 MB; more than 401 static
  angles or 50,000 nodes refused in Studio's words before solving.
Documents: studio_session_fixtures/magnetics2d-documents.json (the four examples as the screen's setters write
them, S1).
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
from fastapi.testclient import TestClient

import simcase
from simcase import Document
from simcase.studio import app, magnetics2d_runs as m

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOCUMENTS = json.loads((HERE / "studio_session_fixtures" / "magnetics2d-documents.json").read_text(encoding="utf-8"))
BUDGET = {"e1": 10.0, "e2": 10.0, "m1": 10.0, "m3": 20.0}


@pytest.fixture
def client():
    m.runs.runs.clear()                      # order-independent: no run of another test file
    with TestClient(app) as c:
        yield c
    m.runs.runs.clear()


def done(client, doc):
    reply = client.post("/api/magnetics2d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    while (status := client.get(f"/api/magnetics2d/runs/{run_id}").json())["status"] == "running":
        time.sleep(0.05)
    assert status["status"] == "done", status
    return run_id, status


def f64(b):
    return np.frombuffer(base64.b64decode(b), dtype="<f8")


def f32(b):
    return np.frombuffer(base64.b64decode(b), dtype="<f4")


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def direct(doc, kind, meshed):
    d = Document.from_dict(copy.deepcopy(doc))
    on_mesh = (simcase.solve_transient_eddy2d(d, meshed) if kind == m.EDDY
               else simcase.solve_rotating_machine2d(d, meshed))
    return on_mesh, simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def canonical(tree):
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=str)


@pytest.mark.parametrize("name", ["e1", "e2", "m1", "m3"])
def test_s2_s3_p_the_route_is_simcase_and_its_record_the_direct_one(client, name):
    doc = DOCUMENTS[name]
    t0 = time.perf_counter()
    run_id, status = done(client, doc)
    seconds = time.perf_counter() - t0
    reply = client.get(f"/api/magnetics2d/runs/{run_id}/record")
    record = reply.json()
    run = m.runs.get(run_id)
    kind = m.kind_of(doc)
    on_mesh, ran = direct(doc, kind, run.meshed)
    mine, a, b = run.result.arrays(), on_mesh.arrays(), ran.arrays()
    same = [k for k in mine if sha(mine[k]) == sha(a[k]) == sha(b[k])]
    print(f"S2 {name}: {len(same)} of {len(mine)} arrays equal to the solve on the route's mesh and to simcase.run; "
          f"P: {seconds:.2f} s, record {len(reply.content)} bytes; kept {len(record['kept'])} of "
          f"{record['instant_count']}")
    assert same == list(mine)
    assert canonical(record) == canonical(json.loads(canonical(m.record_of(run_id, doc, on_mesh, kind))))
    summary = on_mesh.summary()
    assert all(canonical(record["values"][k]) == canonical(summary[k]) for k in record["values"] if k != "mesh")
    assert record["values"]["mesh"] == summary["mesh"]
    assert seconds <= BUDGET[name] and len(reply.content) <= 8_000_000
    # S3: the kept instants
    count, kept = record["instant_count"], record["kept"]
    if kind == m.STATIC:
        assert kept == list(range(count))
    else:
        step = kept[1] - kept[0] if len(kept) > 1 else 1
        assert kept == sorted(set(list(range(0, count, step)) + [count - 1])) and len(kept) <= m.MAX_KEPT
        if step > 1:                                       # the next smaller step does not fit
            nodes, tris = record["mesh"]["node_count"], record["mesh"]["triangle_count"]
            per = m._b64_size(nodes, 4) + 4 * m._b64_size(tris, 4)
            smaller = sorted(set(list(range(0, count, step - 1)) + [count - 1]))
            fixed = len(reply.content) - per * len(kept)
            assert fixed + per * len(smaller) > m.RECORD_BYTES or len(smaller) > m.MAX_KEPT
    instants = f64(record["instants"])
    want = mine["rotor_angle"] if kind == m.STATIC else mine["time"]
    assert sha(instants) == sha(want)


def with_current():
    """Post hoc: (m1') with 10 A in its winding, so a machine's J (turns I / area) is not zero everywhere; the
    registered machine documents carry no winding current (open circuit, a cogging sweep)."""
    d = copy.deepcopy(DOCUMENTS["m1"])
    d["physics"]["machine"]["windings"]["a"]["current"] = "10 A"
    return d


@pytest.mark.parametrize("name", ["e1", "m1", "m3", "m1_current"])
def test_s4_the_fields_at_the_kept_instants_are_numpy_s(client, name):
    doc = with_current() if name == "m1_current" else DOCUMENTS[name]
    run_id, _ = done(client, doc)
    record = client.get(f"/api/magnetics2d/runs/{run_id}/record").json()
    result = m.runs.get(run_id).result
    a = result.arrays()
    b = a["magnetic_flux_density"]
    if m.kind_of(doc) == m.EDDY:
        j = a["current_density"]
    else:                                                  # turns I / area of each side, computed here
        nodes, tris, regions = a["node_coordinates"], a["triangles"], a["triangle_regions"]
        p = nodes[tris]
        area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                            - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
        j = np.zeros((len(a["rotor_angle"]), len(tris)))
        names = result.region_names
        for w, spec in (doc["physics"]["machine"].get("windings") or {}).items():
            col = result.windings.index(w)
            current = a["current"][:, col] if "current" in a else np.zeros(len(a["rotor_angle"]))
            for region, side in spec["sides"].items():
                turns = float(side["turn_count"]) * (1 if side["direction"] == "+z" else -1)
                here = regions == names.index(region)
                j[:, here] = (turns * current / area[here].sum())[:, None]
    want = {"magnetic_flux_density_magnitude": np.hypot(b[..., 0], b[..., 1]), "magnetic_flux_density_x": b[..., 0],
            "magnetic_flux_density_y": b[..., 1], "magnetic_vector_potential": a["magnetic_vector_potential"],
            "current_density": j}
    worst = {}
    for field, values in want.items():
        for i, k in enumerate(record["kept"]):
            got = f32(record["frames"][field][i])
            scale = max(np.abs(values[k]).max(), 1e-300)
            worst[field] = max(worst.get(field, 0.0), float(np.abs(got - values[k]).max() / scale))
    print(f"S4 {name}: " + ", ".join(f"{k} {v:.3g}" for k, v in worst.items()))
    assert all(v <= 1e-6 for v in worst.values())


def from_zero(doc):
    """(e1) starts at the peak of its sines, which ``W-CURRENT-STEP`` names since 2026-12-24; these tests need a run without it."""
    for bar in doc["physics"]["field"]["conductors"].values():
        bar["current"]["phase"] = "0 deg"


@pytest.mark.parametrize("name, material", [("e1", "copper"), ("m3", "iron")])
def test_the_record_holds_the_warnings_of_the_run(client, name, material):
    """Until 2026-12-23 the page ran such a document and said nothing. A record without a warning keeps its keys."""
    doc = copy.deepcopy(DOCUMENTS[name])
    if name == "e1":                                            # a short run
        doc["study"]["time"]["values"] = doc["study"]["time"]["values"][:5]
        doc["mesh"]["element_size"] = "1.4 mm"                   # below the skin depth of the bars, 1.48 mm
        from_zero(doc)
    else:
        doc["physics"]["machine"]["rotor_angles"]["values"] = doc["physics"]["machine"]["rotor_angles"]["values"][1:3]   # W-TORQUE-MESH: at 0 to 1.875 degrees

    def record(sigma):
        doc["materials"][material]["electrical_conductivity"] = sigma
        run_id, _ = done(client, doc)
        return client.get(f"/api/magnetics2d/runs/{run_id}/record").json()

    def magnitude(sigma):                                        # bars of 1e12 S/m are too coarse for their skin depth as well
        return [w for w in record(sigma)["warnings"] if w["code"] != "W-SKIN-DEPTH"]
    assert "warnings" not in record("5.8e7 S/m")
    path = f"materials.{material}.electrical_conductivity"
    (found,) = magnitude("1e12 S/m")
    said = [d for d in Document.from_dict(copy.deepcopy(doc)).diagnostics if d.severity == "warning"]
    assert found == {"code": "W-MAGNITUDE", "path": path, "message": said[0].message, "acknowledged": None}
    (found,) = magnitude({"value": "1e12 S/m", "accept": {"W-MAGNITUDE": "a test"}})
    assert found["acknowledged"] == "a test"


def test_the_record_holds_a_warning_the_solve_raises(client, monkeypatch):
    from physmat.units import Diagnostic
    solve = m.solve

    def late(doc, meshed):
        result = solve(doc, meshed)
        result.doc.diagnostics.append(Diagnostic("W-MAGNITUDE", "study.time", "found after the solve"))
        return result
    monkeypatch.setattr(m, "solve", late)
    doc = copy.deepcopy(DOCUMENTS["e1"])
    doc["study"]["time"]["values"] = doc["study"]["time"]["values"][:5]
    doc["mesh"]["element_size"] = "1.4 mm"
    from_zero(doc)
    run_id, _ = done(client, doc)
    found = client.get(f"/api/magnetics2d/runs/{run_id}/record").json()["warnings"]
    assert [w["message"] for w in found] == ["found after the solve"]


def test_p_the_route_refuses_in_its_own_words_before_solving(client):
    d = copy.deepcopy(DOCUMENTS["m3"])
    d["physics"]["machine"]["rotor_angles"] = {"unit": "deg", "values": [1.875 * k for k in range(402)]}
    reply = client.post("/api/magnetics2d/run", json={"doc": d})
    assert reply.status_code == 400 and "Studio keeps at most 401 rotor angles" in reply.json()["detail"]
    d = copy.deepcopy(DOCUMENTS["m1"])
    d["geometry"]["machine"]["angular_divisions"] = 960
    for side in ("rotor", "stator"):
        for layer in d["geometry"]["machine"][side]["layers"]:
            layer["radial_divisions"] *= 10
    d["physics"]["machine"]["rotor_speed"] = "900 deg/s"
    run_id = client.post("/api/magnetics2d/run", json={"doc": d}).json()["run"]
    while (status := client.get(f"/api/magnetics2d/runs/{run_id}").json())["status"] == "running":
        time.sleep(0.05)
    print(f"P: {status}")
    assert status["status"] == "failed" and status["error"]["code"] == "E-MESH-COUNT"
    assert "Studio solves at most 50000" in status["error"]["detail"]
    other = json.loads((ROOT / "examples" / "simcase" / "topology_cantilever3d.json").read_text(encoding="utf-8"))
    reply = client.post("/api/magnetics2d/run", json={"doc": other})
    assert reply.status_code == 400 and reply.json()["detail"].startswith("2D magnetics runs ")
    circuit = json.loads((ROOT / "examples" / "simcase" / "transient_eddy_capacitor_discharge.json")
                         .read_text(encoding="utf-8"))
    turning = copy.deepcopy(DOCUMENTS["m1"])
    winding = turning["physics"]["machine"]["windings"]["a"]
    turning["physics"]["machine"]["windings"]["a"] = {"sides": winding["sides"], "nodes": ["x", "0"]}
    turning["physics"]["machine"]["circuit"] = {"elements": {
        "r": {"element": "resistor", "nodes": ["x", "0"], "resistance": "1 Ohm"}}}
    for doc in (circuit, turning):
        reply = client.post("/api/magnetics2d/run", json={"doc": doc})
        assert reply.status_code == 400 and "a document with a circuit" in reply.json()["detail"]
    bad = copy.deepcopy(DOCUMENTS["m1"])
    bad["physics"]["machine"]["rotor_speed"] = "9001 deg/s"
    reply = client.post("/api/magnetics2d/check", json={"doc": bad}).json()
    assert reply["ok"] is False and reply["path"] == "physics.machine.rotor_speed"


def test_the_shipped_examples_are_the_example_files():
    import simcase.studio
    shipped = json.loads((Path(simcase.studio.__file__).parent / "static" / "magnetics2d-examples.json")
                         .read_text(encoding="utf-8"))
    assert [x["file"] for x in shipped] == [f"examples/simcase/{n}.json" for n in (
        "transient_eddy_busbar_pair", "transient_eddy_coil_over_plate", "machine_slotless_4pole",
        "machine_cogging_12s8p", "eddy_current_busbar_pair", "eddy_current_core_loss", "induction_rod_axisymmetric")]
    for x in shipped:
        assert x["document"] == json.loads((ROOT / x["file"]).read_text(encoding="utf-8")), x["file"]


def test_an_axisymmetric_run_names_the_components_of_its_plane():
    from types import SimpleNamespace

    from simcase.studio.magnetics2d_runs import EDDY, field_table
    titles = [[field_table(SimpleNamespace(axisymmetric=flag), EDDY)[f"magnetic_flux_density_{c}"][2] for c in "xy"] for flag in (True, False)]
    assert titles == [["B_r", "B_z"], ["B_x", "B_y"]]
