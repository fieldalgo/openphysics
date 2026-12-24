# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's large-displacement frames (mechanics.frame_large_displacement3d) on the 3D frames page: the route
(frame_runs.py, frame_large.py), its record and the page's answers (workspace-frame-path.mjs).

Registered before the implementation (rev. 2 with the review's changes; thresholds as registered):
- B: the bound and the estimate. Load control is refused before solving when t·S > 60 s; arc length only when 10
  states alone exceed 60 s, and otherwise the child stops the path after 60 s with the states so far. The cost law was
  fitted post hoc through the route; the held-out runs (H-L, H-A, H-3D) are judged in the docs, not here.
- C: stability at every state from the negative-eigenvalue count (-1 never "stable"); Lee's changes exactly between
  states 31 and 32 and between 77 and 78; its end state is stable.
- W: every warning code physmat's registry assigns to the kind has its words (English and Korean) and a place.
- K1-K4: the kept states (first, last, both bracket ends, warned states, the largest |σ| and λ), all of them present on
  a thinned long path (Lee at a 2 cm arc length, over 400 states); the displacement of every state; the critical
  points' displacement (on a node other than the default); the slider's own state numbers.
- S: stopped paths are results: Lee by 0.5, 1, 1.5, 1.8, 2 keeps five states and stops at 1.8; a path stopped before
  its first step keeps state 0; the time stop.
- Inputs, headless lists and critical_points false.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
import re
import subprocess

import numpy as np
import pytest

import simcase
from simcase import Document
from simcase.studio import frame_large as fl, frame_runs as fr

import studio_frame_cases as c
import studio_frame_large_cases as cases

LARGE = fl.LARGE
PATH_RUNNER = c.HERE / "studio_frame_path_runner.mjs"
LEE_STOP = {"control": "load", "load_factors": [0.5, 1.0, 1.5, 1.8, 2.0]}
LONG = {"control": "arc_length", "arc_length": {"initial": "2 cm", "maximum": "2 cm", "max_steps": 1000,
                                                "stop_displacement": {"node": "load", "component": "uy",
                                                                      "value": "-900 mm"}}}


class Conn:
    """The child's end of the pipe, in this process."""

    def __init__(self):
        self.messages = []

    def send(self, message):
        self.messages.append(message)

    def close(self):
        pass


def child(doc):
    """The child's messages and its last one (kind, body) for a document, run in this process."""
    conn = Conn()
    fr.child(doc, conn)
    return conn.messages, conn.messages[-1]


def record(doc, kind_body=None):
    kind, body = kind_body or child(doc)[1]
    assert kind in fr.FINISHED, body
    return fr.record_of("test", doc, body["body"], body["seconds"], status=kind)


def b64(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=np.dtype(dtype).newbyteorder("<"))


def path_page(rec, **request) -> dict:
    done = subprocess.run([c.node_exe(), str(PATH_RUNNER), c.STATIC.as_uri() + "/"],
                          input=json.dumps({"record": rec, **request}), capture_output=True, text=True,
                          encoding="utf-8")
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout)


@pytest.fixture(scope="module")
def lee():
    doc = cases.lee_parts(1)
    messages, last = child(doc)
    result = simcase.run(Document.from_dict(doc), verbose=False)
    return {"doc": doc, "messages": messages, "record": record(doc, last), "result": result}


# ----------------------------------------------------------------------------- the route is simcase.run

def test_the_record_holds_simcase_run_s_path_bit_for_bit(lee):
    rec, result = lee["record"], lee["result"]
    a = result.arrays()
    p = rec["path"]
    assert p["state_count"] == len(a["load_factor"])
    assert np.array_equal(b64(p["load_factor"], "f8"), a["load_factor"])
    assert np.array_equal(b64(p["displacement"], "f8").reshape(a["displacement"].shape), a["displacement"])   # K2
    assert np.array_equal(b64(p["maximum_normal_stress"], "f8"), a["maximum_normal_stress"])
    assert np.array_equal(b64(p["critical_point_displacement"], "f8").reshape(a["critical_point_displacement"].shape),
                          a["critical_point_displacement"])                                                     # K3
    kept = rec["states"]["kept"]
    for key in fl.STATE_NODAL + fl.STATE_MEMBER:
        assert np.array_equal(b64(rec["states"][key], "f8").reshape((len(kept),) + a[key].shape[1:]), a[key][kept]), key
    assert rec["values"]["end_state"] == result.summary()["end_state"]


def test_the_child_sends_every_state_as_progress(lee):
    progress = [b for k, b in lee["messages"] if k == "progress"]
    lam = lee["result"].arrays()["load_factor"]
    assert [p["state"] for p in progress] == list(range(1, len(lam)))
    assert [p["load_factor"] for p in progress] == [float(v) for v in lam[1:]]


def test_a_route_run_is_done_with_the_record(lee):
    from fastapi.testclient import TestClient
    from simcase.studio import app
    fr.runs.runs.clear()
    with TestClient(app) as client:
        run_id, status = c.done(client, lee["doc"])
        assert status["status"] == "done" and status["progress"]["state"] == lee["record"]["path"]["state_count"] - 1
        got = client.get(f"/api/frame/runs/{run_id}/record").json()
    fr.runs.runs.clear()
    assert got["path"]["displacement"] == lee["record"]["path"]["displacement"]
    assert got["document"] == lee["doc"] and "status" not in got


# ----------------------------------------------------------------------------- C: stability at every state

def test_c_lee_changes_stability_between_31_32_and_77_78_and_ends_stable(lee):
    count = b64(lee["record"]["path"]["negative_eigenvalue_count"], "i4")
    unstable = np.flatnonzero(count > 0)
    assert unstable[0] == 32 and unstable[-1] == 77 and np.all(np.diff(unstable) == 1)
    assert count[31] == 0 and count[78] == 0 and count[-1] == 0
    page = path_page(lee["record"], states=[31, 32, 77, 78, len(count) - 1])
    assert page["stretches"] == [[32, 77]]
    words = {k: next(r["text"] for r in v["rows"] if r["key"] == "stability") for k, v in page["states"].items()}
    assert words["31"] == "stable" and words["78"] == "stable" and words[str(len(count) - 1)] == "stable"
    assert words["32"].startswith("unstable (1 ") and words["77"].startswith("unstable (1 ")
    assert page["svg"].count("data-unstable") == 77 - 32


def test_c_a_count_not_determined_never_reads_stable(lee):
    rec = copy.deepcopy(lee["record"])
    count = b64(rec["path"]["negative_eigenvalue_count"], "i4").copy()
    count[5] = -1
    rec["path"]["negative_eigenvalue_count"] = base64.b64encode(count.astype("<i4").tobytes()).decode()
    page = path_page(rec, states=[5])
    assert next(r["text"] for r in page["states"]["5"]["rows"] if r["key"] == "stability") == "not determined"


def test_c_critical_points_false_reads_not_searched_and_not_determined():
    doc = cases.lee_parts(1, {"control": "load", "load_factors": [0.5, 1.0]})
    doc["physics"]["frame"]["critical_points"] = False
    rec = record(doc)
    page = path_page(rec, states=[0, 1, 2])
    assert page["critical"]["search"] == "not searched" and page["critical"]["none"] is None
    for k in ("0", "1", "2"):
        assert next(r["text"] for r in page["states"][k]["rows"] if r["key"] == "stability") == "not determined"
    assert rec["values"]["end_state"]["stability"] == "not determined"


# ----------------------------------------------------------------------------- W: every warning code of the kind

def test_w_every_code_of_the_kind_has_words_and_a_place():
    from physmat.units import DIAGNOSTIC_CODES
    from simcase.studio import run_warnings
    mine = {k for k, v in DIAGNOSTIC_CODES.items() if "simcase.mechanics_frame_large" in v.get("raised_by", ())}
    assert {"W-YIELD-EXCEEDED", "W-BIFURCATION-BELOW-LOAD", "W-FRAME-ENGINE", "E-PATH-STOPPED"} <= mine
    korean = run_warnings.WORDS.read_text(encoding="utf-8")
    for code in sorted(mine):
        entry = DIAGNOSTIC_CODES[code]
        assert entry["en"] and entry["ko"], code
        if entry["severity"] == "warning":
            assert f'"{code}":' in korean, code              # the warning list's Korean sentence
    # the place: a warning shows above the values (run_warnings) and on every state its words or path name
    found = fl.warned_states([{"code": "W-X", "path": "physics.frame.path.load_factors[2]", "message": "a"},
                              {"code": "W-Y", "path": "physics.frame.path", "message": "the point after state 4 x"},
                              {"code": "W-Z", "path": "materials.m.yield_stress", "message": "first at state 7 ("}], 10)
    assert found == {3: ["W-X"], 4: ["W-Y"], 5: ["W-Y"], 7: ["W-Z"]}


def test_w_a_yield_warning_names_its_state_and_the_record_keeps_it():
    doc = cases.lee_parts(1, {"control": "load", "load_factors": [0.5, 1.0, 1.5]})
    doc["materials"]["lee"]["yield_stress"] = "50 MPa"
    rec = record(doc)
    codes = {w["code"] for w in rec.get("warnings", [])}
    assert "W-YIELD-EXCEEDED" in codes
    state = int(re.search(r"first at state (\d+)", next(w["message"] for w in rec["warnings"]
                                                        if w["code"] == "W-YIELD-EXCEEDED")).group(1))
    assert "W-YIELD-EXCEEDED" in rec["states"]["always"][str(state)] and state in rec["states"]["kept"]


# ----------------------------------------------------------------------------- K: the kept states

@pytest.fixture(scope="module")
def long_path():
    doc = cases.lee_parts(1, LONG)
    return doc, simcase.run(Document.from_dict(doc), verbose=False)


def test_k1_a_thinned_long_path_keeps_every_always_kept_state(long_path, monkeypatch):
    doc, result = long_path
    count = len(result.solved.load_factor)
    assert count > 400
    room = 40
    per = fl.state_bytes(len(result.model.nodes), len(result.model.members))
    found = fr.run_warnings.of(result)
    body = fl.record_body(result, fr.b64, fr.drawn_model, fr.drawn_loads, found, fr.RECORD_BYTES,
                          fixed_bytes=fr.RECORD_BYTES - room * per)
    kept, always = body["states"]["kept"], {int(k): v for k, v in body["states"]["always"].items()}
    assert len(kept) == room and set(always) <= set(kept)
    points = result.critical_points()
    assert len(points) == 2
    for p in points:
        assert {p.after_step, p.after_step + 1} <= set(kept)
    assert {0, count - 1, int(np.argmax(result.solved.load_factor)),
            int(np.argmax(np.abs(result.fibre_stress()[0])))} <= set(kept)
    assert np.array_equal(b64(body["path"]["displacement"], "f8").reshape(result.arrays()["displacement"].shape),
                          result.arrays()["displacement"])                       # K2: every state's displacement


def test_k1_a_path_whose_always_kept_states_do_not_fit_is_refused_in_size_words(long_path):
    doc, result = long_path
    per = fl.state_bytes(len(result.model.nodes), len(result.model.members))
    with pytest.raises(fr.Refused) as err:
        fl.record_body(result, fr.b64, fr.drawn_model, fr.drawn_loads, [], fr.RECORD_BYTES,
                       fixed_bytes=fr.RECORD_BYTES - 3 * per)
    assert "states kept in full" in err.value.message and err.value.code == "E-DOMAIN"


def test_k3_critical_points_are_marked_at_their_own_displacement_on_another_node(lee):
    rec = lee["record"]
    page = path_page(rec)
    other = next(a for a in range(rec["model"]["node_count"]) if a != page["defaultCurve"]["node"]
                 and rec["model"]["node_names_all"][a] == "b3")
    got = path_page(rec, curve={"node": other, "component": "ux"})["curve"]["points"]
    disp = lee["result"].arrays()["critical_point_displacement"]
    assert [p["u"] for p in got] == [float(disp[j, other, 0]) for j in range(len(disp))]
    assert [p["lam"] for p in got] == [c.load_factor for c in lee["result"].critical_points()]


def test_k4_the_slider_shows_the_state_s_own_number(lee):
    page = path_page(lee["record"], states=[0, 17, 104])
    for k in (0, 17, 104):
        rows = page["states"][str(k)]["rows"]
        assert rows[0]["text"] == f"{k} / 104" and rows[0]["value"] == k
        lam = lee["result"].arrays()["load_factor"][k]
        assert rows[1]["value"] == float(lam) and rows[1]["text"] == c.js_precision(float(lam), 4)


# ----------------------------------------------------------------------------- S: stopped paths are results

def test_s_lee_past_its_limit_keeps_five_states_and_stops_at_1_8():
    doc = cases.lee_parts(1, LEE_STOP)
    kind, body = child(doc)[1]
    assert kind == "stopped"
    rec = record(doc, (kind, body))
    assert rec["status"] == "stopped" and rec["path"]["state_count"] == 5
    assert b64(rec["path"]["load_factor"], "f8").tolist() == [0.0, 0.5, 1.0, 1.5, 1.8]
    page = path_page(rec)
    assert page["status"].startswith("The path stopped at λ = 1.800 (state 4) on its way to λ = 2.000: ")
    assert "complete" in page["status"] and "it is not complete" in page["status"]


def test_s_a_path_stopped_before_its_first_step_keeps_state_0():
    doc = cases.lee_parts(1, {"control": "load", "load_factors": [3.0]})
    kind, body = child(doc)[1]
    assert kind == "stopped", body
    rec = record(doc, (kind, body))
    assert rec["path"]["state_count"] == 1
    assert path_page(rec)["status"].startswith("The path stopped before its first step: only the undeformed state")


def test_s_studio_stops_a_path_after_its_time_with_the_states_so_far(monkeypatch):
    original = fl.time_stop
    monkeypatch.setattr(fl, "time_stop", lambda send, start: original(send, start, seconds=0.0))
    kind, body = child(cases.lee_parts(1))[1]
    assert kind == "stopped"
    values = body["body"]["values"]
    assert values["complete"] is False and values["stopped"]["reason"] == "stopped by Studio after 0 s at state 1, λ = " \
        + f"{b64(body['body']['path']['load_factor'], 'f8')[1]:.6g}"
    assert body["body"]["path"]["state_count"] == 2 and body["body"]["path"]["stop_reason"] == "caller"


# ----------------------------------------------------------------------------- B: the bound and the estimate

def test_b_load_control_over_the_time_is_refused_before_solving():
    doc = cases.space_grid(45, factors=[0.1 * (k + 1) for k in range(10)])
    answer = fr.check(doc)
    assert answer["runnable"] is False and answer["run_refusal"]["path"] == "physics.frame.path.load_factors"
    assert "this path solves 11 states of 1800 galerkin members, about" in answer["run_refusal"]["detail"]
    assert "on the machine the estimate was measured on" in answer["run_refusal"]["detail"]
    messages, (kind, body) = child(doc)
    assert kind == "refused" and [m[0] for m in messages] == ["refused"]


def test_b_arc_length_is_refused_only_when_ten_states_exceed_the_time(monkeypatch):
    doc = cases.lee_parts(1)
    assert fr.check(doc)["runnable"] is True
    e = fr.check(doc)["path_estimate"]
    assert e["control"] == "arc_length" and e["states"] is None and e["seconds"] == pytest.approx(
        fl.COST["c"] + fl.ARC_STATES * e["per_state"])
    monkeypatch.setattr(fl, "COST", {**fl.COST, "a": 1e4})
    answer = fr.check(doc)
    assert answer["runnable"] is False and answer["run_refusal"]["path"] == "physics.frame.path.arc_length"
    assert answer["run_refusal"]["detail"].startswith("10 states of this path (40 galerkin members) take about ")


def test_b_the_page_says_about_with_the_range(lee):
    e = fr.check(lee["doc"])["path_estimate"]
    page = path_page(lee["record"], estimate=e, members=40)
    per = c.js_precision(e["per_state"], 4)
    assert page["estimate"].startswith(f"About {per} s a state with 40 galerkin members (from ")
    assert "Studio stops the path after 60.00 s" in page["estimate"]
    load = fr.check(cases.lee_parts(1, {"control": "load", "load_factors": [0.5, 1.0]}))["path_estimate"]
    text = path_page(lee["record"], estimate=load, members=40)["estimate"]
    assert text.startswith(f"3 states of 40 galerkin members: about {c.js_precision(load['seconds'], 4)} s (from ")


# ----------------------------------------------------------------------------- display

def test_end_values_are_per_galerkin_part_in_its_own_axes(lee):
    rec, result = lee["record"], lee["result"]
    last = rec["path"]["state_count"] - 1
    page = path_page(rec, states=[last])
    rows = page["states"][str(last)]["parts"]["rows"]
    a = result.arrays()
    assert len(rows) == 2 * len(result.model.members)
    for r in rows[:6]:
        i, end = r["element"], 0 if r["end"] == "start" else 1
        assert r["force"] == a["end_force"][last, i, end].tolist() and r["moment"] == a["end_moment"][last, i, end].tolist()
        x = ", ".join(c.js_precision(float(v), 4) for v in a["frame_transform"][last, i, 0])
        assert f"x̂ [{x}]" in r["axes"]


def test_sigma_is_the_signed_value_at_the_place_of_the_largest_magnitude(lee):
    result = lee["result"]
    sigma, where, _ = result.fibre_stress()
    k = int(np.argmax(np.abs(sigma)))
    page = path_page(lee["record"], states=[k])
    row = next(r for r in page["states"][str(k)]["rows"] if r["key"] == "sigma")
    assert row["value"] == float(sigma[k]) and row["text"].startswith(c.js_precision(float(sigma[k]), 4) + " Pa at ")
    assert f"section point {where[k][2]}" in row["text"]


def test_sigma_reads_not_available_without_section_points():
    import frame_large_cases
    doc = frame_large_cases.two_bar_truss({"control": "load", "load_factors": [1e-4, 2e-4]})
    doc["materials"]["unit"]["youngs_modulus"] = {"value": "1 Pa", "accept": {"W-MAGNITUDE": "the unit truss"}}
    rec = record(doc)
    assert rec["path"]["maximum_normal_stress"] is None
    page = path_page(rec, states=[0, 2])
    for k in ("0", "2"):
        assert next(r for r in page["states"][k]["rows"] if r["key"] == "sigma")["text"] == "not available"


def test_the_deformed_state_is_drawn_straight_from_the_displacement(lee):
    rec, result = lee["record"], lee["result"]
    page = path_page(rec, states=[50], scale=1)
    x = result.model.nodes + result.arrays()["displacement"][50]
    assert np.array_equal(np.array(page["states"]["50"]["deformed"]).reshape(-1, 3), x)


# ----------------------------------------------------------------------------- inputs and headless lists

@pytest.mark.parametrize("factors", [[0.5, 1.0], {"values": [0.5, 1.0]}])
def test_an_unedited_document_saves_byte_for_byte(factors):
    doc = cases.lee_parts(1, {"control": "load", "load_factors": factors})
    doc["physics"]["frame"]["nodal_loads"][0]["force"] = {"unit": "kN", "values": [0, -1, 0]}
    text = json.dumps(doc, indent=1) + "\n"
    assert c.page({"action": "saved", "doc": json.loads(text), "source": text})["text"] == text
    text = (c.EXAMPLES / "frame_lee_large_displacement.json").read_text(encoding="utf-8")
    assert c.page({"action": "saved", "doc": json.loads(text), "source": text})["text"] == text


def test_switching_a_static_frame_to_large_displacement_keeps_its_loads_and_shows_the_refusal_at_the_field():
    doc = c.example("frame_portal_lateral_load")
    name = next(iter(doc["physics"]))
    switched = copy.deepcopy(doc)
    switched["physics"][name]["type"] = LARGE
    switched["physics"][name]["path"] = {"control": "load", "load_factors": [1.0]}
    kept = {k: v for k, v in doc["physics"][name].items() if k != "type"}
    assert {k: v for k, v in switched["physics"][name].items() if k not in ("type", "path")} == kept
    answer = fr.check(switched)
    if "member_loads" in kept or "springs" in kept or "gravitational_acceleration" in kept:
        assert answer.get("ok") is False and answer["path"].startswith(f"physics.{name}.")


def test_the_type_is_no_longer_headless():
    from simcase.studio import server
    import inspect
    assert LARGE not in inspect.getsource(server._headless_thermal_type)
    assert LARGE in fr.TYPES


def test_h3d_the_pyramid_on_columns_is_simcase_run_s_path_state_for_state():
    doc = cases.pyramid()
    rec = record(doc)
    result = simcase.run(Document.from_dict(doc), verbose=False)
    a = result.arrays()
    lam = b64(rec["path"]["load_factor"], "f8")
    assert len(lam) == len(a["load_factor"]) > 5
    assert np.max(np.abs(lam - a["load_factor"])) <= 1e-12 * np.max(np.abs(a["load_factor"]))
    assert np.array_equal(b64(rec["path"]["displacement"], "f8").reshape(a["displacement"].shape), a["displacement"])
    apex = result.model.node_index["apex"]
    assert a["displacement"][-1, apex, 2] == pytest.approx(-0.4, abs=1e-9)          # the stop displacement
    # the side load bends the columns in both planes along the way (the end is the mirrored shape at λ ≈ 0)
    side = np.abs(a["displacement"][:, apex, :2]).max(axis=0)
    assert side[0] > 1e-6 and side[1] > 1e-6
