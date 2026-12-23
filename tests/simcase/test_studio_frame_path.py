# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D frames page runs the load paths of mechanics.frame_large_displacement3d.

Pre-registered (fixed before implementation; never loosened; amendments 1 and 2), the gates tested here:
- P1: the record against the kind: result_sha256 equals simcase.run's arrays (and the stopped partial's); the decoded
  float64 path arrays equal the result's bitwise; critical_point_displacement equals the kind's array and
  critical_points()[k].displacement.
- P2: every plotted (u_c, λ) equals the record's SI value over length_unit.metres (numpy and physmat.units here), every
  document node and component on two documents, to 1e-12 relative; pixel positions against this test's own linear map
  to 0.05 px; axis and tick texts equal ECMAScript toPrecision(4) written here.
- P3: one marker per critical point at its own displacement and λ, its glyph and label; under load control none and
  the sentence; the λ = 1 line at λ = 1, or the edge tick; the first-yield ring at the warning's state.
- P4: the shape at every state of three documents, x + s u_k for s = 1 (the default) and two typed scales, to 1e-12 of
  the model's extent; its segments are the galerkin members.
- P5: each key moves the state as registered; aria-valuetext, the step row and the marker name the same state.
- P6: two stopped documents: status stopped, the partial's states kept, the chart and chooser over exactly those
  states, the banner's lines from the summary's stopped, the refusal at its field, a session keeps the record.
- P7: every warning of every document at its field or row, the tree counts; none for a run without warnings.
- P8: every unit of every menu on Lee and the truss (results within 1e-10, bit-identical for equal SI inputs); the
  shown texts the same in m, cm and mm.
- P11: the three linear kinds' records keep their layout (a fixture made before this piece).
- P12: every word in English and Korean.
- P14: S ≤ S_max on every path; a document over the bound refused at its field before solving.
- P15: W-CRITICAL-POINT-PASSED and W-CRITICAL-POINT-UNPLACED marked on the curve at the step they name; "not searched"
  in the kind's words with no marker.
- P16: the shallow arch: its limit markers at the record's values, λ = 1 not reached in W-LOAD-ABOVE-LIMIT's words.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
import re

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document, DocumentError
from simcase import mechanics_frame_large as fl
from simcase.studio import app, frame_runs as fr

import studio_frame_cases as c
import studio_frame_path_cases as pc
from studio_frame_fixtures import FIXTURES as FIXTURE_DIR

pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")
P = c.js_precision
#: the chart's registered layout (the 2D shell's history chart: x from left to width - right, y from top to
#: height - bottom), written here independently of the page
W, H, LEFT, RIGHT, TOP, BOTTOM = 360, 190, 44, 10, 12, 52
COMPONENTS = ("ux", "uy", "uz")


def direct(doc):
    try:
        return simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False), None
    except DocumentError as exc:
        if exc.code != "E-PATH-STOPPED":
            raise
        return exc.partial, exc


def in_process_record(name, doc):
    result, stop = direct(doc)
    body = fr.record_body(result)
    if stop is not None:
        body = {**body, "status": "stopped", "error": {"detail": str(stop), "code": stop.code, "path": stop.path}}
    return json.loads(fr.record_text(fr.record_of(f"test-{name}", doc, body))), result


@pytest.fixture(scope="module")
def client():
    fr.runs.runs.clear()
    with TestClient(app) as cl:
        yield cl
    fr.runs.runs.clear()


@pytest.fixture(scope="module")
def solved(client):
    """Every registered document: (record, status, direct result)."""
    docs = {name: build() for name, build in pc.DOCS.items()}
    out = {}
    for name, doc in docs.items():
        if name in pc.ROUTE:
            run_id, status = c.done(client, doc)
            assert status["status"] in ("done", "stopped"), (name, status)
            record = client.get(f"/api/frame/runs/{run_id}/record").json()
            result, _ = direct(doc)
        else:
            record, result = in_process_record(name, doc)
            status = {"status": record.get("status", "done")}
        out[name] = (record, status, result, doc)
        if name == "lee_short":                   # the yield document: half the peak stress of this path
            peak = float(np.max(np.abs(result.arrays()["maximum_normal_stress"])))
            yielded = pc.lee_yield(peak)
            y_record, y_result = in_process_record("lee_yield", yielded)
            out["lee_yield"] = (y_record, {"status": "done"}, y_result, yielded)
    original = pc.patched_engine(fl)
    try:
        record, result = in_process_record("iteration_limited", pc.iteration_limited())
    finally:
        fl._engine = original
    out["iteration_limited"] = (record, {"status": record.get("status")}, result, pc.iteration_limited())
    return out


@pytest.fixture(scope="module")
def page(solved):
    """The page's answers for every record (default view; Lee and the space frame every node and component)."""
    out = {}
    for name, (record, *_rest) in solved.items():
        views = None
        if name in ("lee", "space"):
            views = [{"node": n, "component": k} for n in record["model"]["node_names"] for k in COMPONENTS]
        request = {"action": "path", "record": record, "scales": [None, 2.5, 0.25] if name in ("lee", "arch", "space") else [None]}
        if views:
            request["views"] = views
        if name not in ("lee", "arch", "space", "lee_past", "iteration_limited"):
            request["states"] = [0]
        out[name] = c.page(request)
    return out


def arr(text, dtype="<f8"):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def path_arrays(record):
    p = record["path"]
    out = {"load_factor": arr(p["load_factor"]),
           "displacement": arr(p["displacement"]["values"]).reshape(p["displacement"]["shape"]),
           "critical_point_load_factor": arr(p["critical_point_load_factor"]),
           "critical_point_displacement": arr(p["critical_point_displacement"]["values"]).reshape(
               p["critical_point_displacement"]["shape"])}
    if "maximum_normal_stress" in p:
        out["maximum_normal_stress"] = arr(p["maximum_normal_stress"])
    return out


def metres(record):
    from physmat import units
    unit = record["document"]["geometry"]["frame"]["length_unit"]
    return units.convert(f"1 {unit}", "length").value


def svg_points(svg):
    found = re.search(r'data-frame-path-line[^>]*points="([^"]*)"', svg)
    return np.array([[float(v) for v in p.split(",")] for p in found.group(1).split()])


# ----------------------------------------------------------------------------- P1

@pytest.mark.parametrize("name", [*pc.DOCS, "lee_yield", "iteration_limited"])
def test_p1_the_record_holds_the_kind_s_arrays(solved, name):
    record, status, result, _doc = solved[name]
    a = result.arrays()
    assert record["result_sha256"] == {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()
                                       for k, v in a.items()}
    got = path_arrays(record)
    for key, value in got.items():
        assert value.dtype == np.float64 and value.tobytes() == np.ascontiguousarray(a[key], dtype="<f8").tobytes(), key
    assert "maximum_normal_stress" in got or "maximum_normal_stress" not in a
    assert record["path"]["critical_point_kind"] == [str(k) for k in a["critical_point_kind"]]
    for k, point in enumerate(result.critical_points()):
        assert got["critical_point_displacement"][k].tobytes() == np.asarray(point.displacement, "<f8").tobytes()
    assert record["length_unit"] == {"name": record["document"]["geometry"]["frame"]["length_unit"],
                                     "metres": metres(record)}
    assert (status["status"] == "stopped") is (not result.complete)


# ----------------------------------------------------------------------------- P2

def chart_map(record, a, comp):
    """This test's own chart numbers: (u in the document unit, λ, x0, x1, lo, hi)."""
    arrays = path_arrays(record)
    u = arrays["displacement"][:, a, comp] / metres(record)
    lam = arrays["load_factor"]
    cu = arrays["critical_point_displacement"][:, a, comp] / metres(record)
    cl = arrays["critical_point_load_factor"]
    xs, ys = np.concatenate([u, cu]), np.concatenate([lam, cl, [0.0]])
    return u, lam, cu, cl, xs.min(), xs.max(), ys.min(), ys.max()


def px(v, x0, x1):
    return LEFT + (W - LEFT - RIGHT) * ((v - x0) / (x1 - x0) if x1 > x0 else 0.5 + 0 * np.asarray(v))


def py(v, lo, hi):
    return TOP + (H - TOP - BOTTOM) * ((hi - v) / (hi - lo) if hi > lo else 0.5 + 0 * np.asarray(v))


@pytest.mark.parametrize("name", ["lee", "space"])
def test_p2_every_plotted_point_is_the_record_s_si_value_in_the_document_unit(solved, page, name):
    record = solved[name][0]
    names = record["model"]["node_names"]
    unit = record["document"]["geometry"]["frame"]["length_unit"]
    assert len(page[name]["views"]) == len(names) * 3 + 1             # the default view, then every node and component
    for one in page[name]["views"][1:]:
        a, comp = names.index(one["view"]["node"]), COMPONENTS.index(one["view"]["component"])
        u, lam, _cu, _cl, x0, x1, lo, hi = chart_map(record, a, comp)
        chart = one["chart"]
        got = np.array([[p["u"], p["lambda"]] for p in chart["points"]])
        assert np.all(np.abs(got[:, 0] - u) <= 1e-12 * max(np.abs(u).max(), 1e-300))
        assert got[:, 1].tobytes() == lam.tobytes()
        pts = svg_points(one["svg"])
        want = np.stack([px(u, x0, x1), py(lam, lo, hi)], axis=1)
        assert np.abs(pts - want).max() <= 0.05
        assert np.abs(np.array([[p["x"], p["y"]] for p in chart["points"]]) - want).max() <= 1e-9
        assert [t["text"] for t in chart["xTicks"]] == [P(x0), P(x1)]
        assert [t["text"] for t in chart["yTicks"]] == list(dict.fromkeys([P(hi), P(lo), P(0.0)]))
        assert chart["xTitle"] == f"u_{one['view']['component'][1]} at {one['view']['node']} ({unit})"
        for t in chart["xTicks"]:
            assert f">{t['text']}</text>" in one["svg"]


def test_p2_the_chart_opens_on_the_stop_displacement_or_the_largest_displacement(solved, page):
    assert page["lee"]["defaults"] == {"node": "load", "component": "uy"}          # stop_displacement
    record = solved["space"][0]
    d = path_arrays(record)["displacement"][-1, :record["model"]["doc_nodes"]]
    a = int(np.argmax(np.linalg.norm(d, axis=1)))
    assert page["space"]["defaults"] == {"node": record["model"]["node_names"][a],
                                         "component": COMPONENTS[int(np.argmax(np.abs(d[a])))]}
    assert page["lee"]["views"][0]["chart"]["xTitle"].endswith("(cm)")


# ----------------------------------------------------------------------------- P3 and P16

@pytest.mark.parametrize("name", ["lee", "lee_2kn", "truss", "column", "arch", "arch_long"])
def test_p3_each_critical_point_is_marked_at_its_own_displacement(solved, page, name):
    record = solved[name][0]
    one = page[name]["views"][0]
    v = one["view"]
    a, comp = record["model"]["node_names"].index(v["node"]), COMPONENTS.index(v["component"])
    _u, _lam, cu, cl, x0, x1, lo, hi = chart_map(record, a, comp)
    marks = one["chart"]["critical"]
    kinds = record["path"]["critical_point_kind"]
    assert len(marks) == len(cl) == len(kinds) == len(record["values"]["critical_points"])
    for k, m in enumerate(marks):
        assert abs(m["u"] - cu[k]) <= 1e-12 * max(abs(cu[k]), 1e-300) and m["lambda"] == cl[k]
        assert abs(m["x"] - px(cu[k], x0, x1)) <= 0.05 and abs(m["y"] - py(cl[k], lo, hi)) <= 0.05
        word = "bifurcation" if kinds[k] == "bifurcation" else "limit"
        assert m["label"] == f"{word} λ = {P(cl[k])}" and m["glyph"] == ("diamond" if word == "bifurcation" else "circle")
        tag = "path" if word == "bifurcation" else "circle"
        assert re.search(rf'<{tag} data-frame-critical="{k}" data-kind="{kinds[k]}"', one["svg"])
        assert f'data-frame-critical-label="{k}"' in one["svg"]
    assert one["svg"].count("data-frame-critical=") == len(cl)
    full = one["chart"]["full"]
    if lo <= 1 <= hi:
        assert full["inRange"] and abs(full["y"] - py(1.0, lo, hi)) <= 1e-9 and "data-frame-full-load " in one["svg"]
    else:
        assert not full["inRange"] and "data-frame-full-load-edge" in one["svg"] and "data-frame-full-load " not in one["svg"]
    above = [w for w in record["warnings"] if w["code"] == "W-LOAD-ABOVE-LIMIT"]
    assert full["message"] == (above[0]["message"] if above else None)


def test_p3_load_control_marks_no_critical_point_and_says_so(page):
    for name in ("truss_jump", "lee_past", "column_passed"):
        one = page[name]["views"][0]
        assert one["chart"]["critical"] == [] and "data-frame-critical=" not in one["svg"]
        assert one["chart"]["note"] == "critical points are placed under arc length only"
        assert "critical points are placed under arc length only" in one["svg"]


def test_p3_the_first_yield_is_ringed_at_the_warning_s_state(solved, page):
    record = solved["lee_yield"][0]
    warning, = [w for w in record["warnings"] if w["code"] == "W-YIELD-EXCEEDED"]
    state = int(re.search(r"first at state (\d+) ", warning["message"]).group(1))
    chart = page["lee_yield"]["views"][0]["chart"]
    assert chart["firstYield"]["state"] == state
    assert chart["firstYield"]["x"] == chart["points"][state]["x"] and chart["firstYield"]["y"] == chart["points"][state]["y"]
    assert "data-frame-first-yield" in page["lee_yield"]["views"][0]["svg"]
    for name in ("lee", "arch"):
        assert page[name]["views"][0]["chart"]["firstYield"] is None


def test_p16_the_arch_marks_its_limits_from_the_record_and_says_the_full_load_is_not_reached(solved, page):
    record = solved["arch"][0]
    chart = page["arch"]["views"][0]["chart"]
    placed = [p for p in record["values"]["critical_points"] if p["kind"] == "limit" and p["refined"]]
    assert placed and round(placed[0]["load_factor"]["value"], 6) == 0.893092
    lam = path_arrays(record)["critical_point_load_factor"]
    assert [m["lambda"] for m in chart["critical"]] == list(lam)                  # bitwise, every one in the record
    assert chart["critical"][0]["label"] == "limit λ = 0.8931"
    warning, = [w for w in record["warnings"] if w["code"] == "W-LOAD-ABOVE-LIMIT"]
    assert warning["message"].endswith("λ = 1 is not reached on the computed path")
    assert chart["full"]["message"] == warning["message"] and not chart["full"]["inRange"]
    svg = page["arch"]["views"][0]["svg"]
    assert "data-frame-full-load " not in svg and "data-frame-full-load-edge" in svg      # no line on the curve
    assert np.max(path_arrays(record)["load_factor"]) < 1


# ----------------------------------------------------------------------------- P4

@pytest.mark.parametrize("name", ["lee", "arch", "space"])
def test_p4_the_shape_is_x_plus_s_u_at_every_state(solved, page, name):
    record = solved[name][0]
    x = arr(record["model"]["nodes"]).reshape(-1, 3)
    u = path_arrays(record)["displacement"]
    conn = arr(record["model"]["connectivity"], "<i4").reshape(-1, 2)
    extent = float(np.linalg.norm(x.max(axis=0) - x.min(axis=0)))
    shapes = page[name]["shapes"]
    assert len(shapes) == 3 * len(u)
    for s in shapes:
        if s["asked"] is None:
            assert s["scale"] == 1                                   # the default: the true displacement
        want = x + s["scale"] * u[s["state"]]
        got = np.asarray(s["shape"]).reshape(-1, 3)
        assert np.abs(got - want).max() <= 1e-12 * extent
        seg = np.asarray(s["segments"]).reshape(-1, 2, 3)
        assert np.array_equal(seg[:, 0], got[conn[:, 0]]) and np.array_equal(seg[:, 1], got[conn[:, 1]])
        assert s["words"] == ("true displacement (× 1)" if s["scale"] == 1 else f"displacement × {P(s['scale'])}")


# ----------------------------------------------------------------------------- P5

def test_p5_keys_move_the_state_as_registered(solved):
    record = solved["lee"][0]
    S = record["path"]["state_count"]
    keys = [[0, "ArrowRight"], [0, "ArrowLeft"], [5, "ArrowUp"], [5, "ArrowDown"], [5, "PageUp"], [5, "PageDown"],
            [S - 3, "PageUp"], [7, "Home"], [7, "End"], [S - 1, "ArrowRight"], [3, "a"]]
    want = [1, 0, 6, 4, 15, 0, S - 1, 0, S - 1, S - 1, None]
    got = c.page({"action": "path", "record": record, "states": [0], "keys": keys})["keys"]
    assert got == want


def test_p5_the_chooser_the_step_row_and_the_marker_name_the_same_state(solved, page):
    record = solved["lee"][0]
    arrays = path_arrays(record)
    one = next(v for v in page["lee"]["views"] if v["view"] == page["lee"]["defaults"])
    S = record["path"]["state_count"]
    a = record["model"]["node_names"].index("load")
    names = record["values"]["frame"]["node_names"]
    for k, f in enumerate(one["facts"]):
        lam, u = arrays["load_factor"][k], arrays["displacement"][k, a, 1] / 0.01
        size = np.linalg.norm(arrays["displacement"][k], axis=1)
        b = int(np.argmax(size))
        sigma = arrays["maximum_normal_stress"][k]
        assert f["valuetext"] == f"state {k} of {S - 1}: λ = {P(lam)}, u_y = {P(u)} cm"
        row = (f"State {k} of {S - 1}: λ = {P(lam)}; u_y at load = {P(u)} cm; largest |u| = {P(size[b] / 0.01)} cm at "
               f"node {names[b]}; σ max = {P(sigma)} Pa")
        after = [p for p in record["values"]["critical_points"] if p["after_step"] == k]
        row += "".join(f"; a critical point lies after this state: {p['kind']}, λ = {P(p['load_factor']['value'])}"
                       for p in after)
        assert f["row"] == row
        assert f["marker"]["state"] == k == f["state"] and f["marker"]["x"] == one["chart"]["points"][k]["x"]
    after = {p["after_step"] for p in record["values"]["critical_points"]}
    assert len(after) == 2                                    # the two limit points are named on their states' rows


def test_p5_a_click_picks_the_nearest_state(solved, page):
    record = solved["lee"][0]
    chart = next(v for v in page["lee"]["views"] if v["view"] == page["lee"]["defaults"])["chart"]
    pts = np.array([[p["x"], p["y"]] for p in chart["points"]])
    clicks = [[float(pts[k, 0]) + 0.3, float(pts[k, 1]) - 0.2] for k in (0, 17, 60, len(pts) - 1)] + [[200.0, 100.0]]
    got = c.page({"action": "path", "record": record, "states": [0], "clicks": clicks})["clicks"]
    want = [int(np.argmin(((pts - np.array(q)) ** 2).sum(axis=1))) for q in clicks]
    assert got == want


# ----------------------------------------------------------------------------- P6

@pytest.mark.parametrize("name", ["lee_past", "iteration_limited"])
def test_p6_a_stopped_path_keeps_and_shows_its_converged_states(solved, page, name):
    record, status, result, doc = solved[name]
    assert status["status"] == "stopped" and record["status"] == "stopped"
    S = len(result.solved.load_factor)
    assert record["path"]["state_count"] == S >= 1 and record["values"]["state_count"] == S
    if name == "iteration_limited":
        assert S == 3                                         # the kind's L5 case keeps three states
    error = record["error"]
    assert error["code"] == "E-PATH-STOPPED" and error["path"] == "physics.frame.path.load_factors"
    one = page[name]["views"][0]
    assert [p["k"] for p in one["chart"]["points"]] == list(range(S)) and len(one["facts"]) == S
    assert one["chart"]["stopped"]["state"] == S - 1 and "data-frame-stopped-mark" in one["svg"]
    st = record["values"]["stopped"]
    target = st["target"]
    assert target["condition"] == "load_factor"
    assert page[name]["stopped"] == [f"The path stopped at λ = {P(st['at_load_factor']['value'])} (state {S - 1}).",
                                     f"It was going to: λ = {P(target['value'])}", f"Reason: {st['reason']}"]
    assert st["at_load_factor"]["value"] == float(result.solved.load_factor[-1])
    at = c.page({"action": "refusal", "doc": doc, "path": error["path"]})
    assert at["field"] == "physics.frame.path.load_factors" and at["group"] == "path"
    back = c.page({"action": "session", "doc": doc, "records": [record]})["records"][0]
    assert back == record
    assert c.page({"action": "path", "record": back, "states": [0]})["stopped"] == page[name]["stopped"]


def test_p6_the_route_reports_a_stopped_run_and_serves_its_record(client, solved):
    doc = solved["lee_past"][3]
    run_id, status = c.done(client, doc)
    assert status["status"] == "stopped" and status["error"]["code"] == "E-PATH-STOPPED"
    assert status["error"]["path"] == "physics.frame.path.load_factors" and status["seconds"] > 0
    reply = client.get(f"/api/frame/runs/{run_id}/record")
    assert reply.status_code == 200 and reply.json()["error"] == status["error"]


def test_p6_a_stop_with_no_partial_stays_a_refusal(client):
    doc = pc.truss({"control": "load", "load_factors": [0.5]})
    doc["physics"]["frame"]["held"] = {"left": ["pinned"]}               # a mechanism before the path starts
    _run_id, status = c.done(client, doc)
    assert status["status"] == "failed" and status["error"]["code"] == "E-CONTRACT"


# ----------------------------------------------------------------------------- P7 and P15

#: where each warning is shown (registered): the field or heading, and the tree rows that count it
PLACES = {"W-LOAD-ABOVE-LIMIT": ("physics.frame.nodal_loads", ["loads"]),
          "W-PATH-JUMP": ("physics.frame.path.load_factors", ["path"]),
          "W-CRITICAL-POINT-PASSED": ("physics.frame.path.load_factors", ["path"]),
          "W-CRITICAL-POINT-UNPLACED": ("physics.frame.path", ["path"]),
          "W-MAGNITUDE": (None, ["document"]),
          "W-YIELD-EXCEEDED": (None, ["document", "members"])}


@pytest.mark.parametrize("name", [*pc.DOCS, "lee_yield", "iteration_limited"])
def test_p7_every_warning_is_shown_at_its_field_and_counted_on_its_row(solved, page, name):
    record, _status, result, _doc = solved[name]
    kind = [(d.code, d.path, d.message) for d in result.doc.diagnostics if d.code.startswith("W-")]
    assert [(w["code"], w["path"], w["message"]) for w in record["warnings"]] == kind
    places = page[name]["places"]
    assert len(places) == len(kind)
    counts = {}
    for p in places:
        if p["code"] == "W-COARSE-COMPRESSED-MEMBER":
            field, groups = p["path"], ["members"]
            assert re.fullmatch(r"geometry\.frame\.members\.\w+", p["path"])
        else:
            field, groups = PLACES[p["code"]]
        assert p["field"] == field and p["groups"] == groups, p
        if p["code"] == "W-YIELD-EXCEEDED":
            member = re.search(r" of member (\S+) at node ", p["message"]).group(1)
            assert p["member"] == f"geometry.frame.members.{member}"
        for g in groups:
            counts[g] = counts.get(g, 0) + 1
    assert page[name]["counts"] == counts


def test_p7_the_jump_keeps_its_load_factor_index(solved):
    record = solved["truss_jump"][0]
    assert [w["path"] for w in record["warnings"] if w["code"] == "W-PATH-JUMP"] == ["physics.frame.path.load_factors[1]"]


def test_p7_a_run_without_warnings_shows_none(solved, page):
    for name in ("lee", "column", "lee_past", "no_search"):
        assert solved[name][0]["warnings"] == [] and page[name]["places"] == [] and page[name]["counts"] == {}


@pytest.mark.parametrize("name,code", [("column_passed", "W-CRITICAL-POINT-PASSED"), ("arch_long", "W-CRITICAL-POINT-UNPLACED"),
                                       ("arch", "W-CRITICAL-POINT-UNPLACED")])
def test_p15_a_critical_point_warning_is_marked_at_its_step(solved, page, name, code):
    record = solved[name][0]
    warned = [w for w in record["warnings"] if w["code"] in ("W-CRITICAL-POINT-PASSED", "W-CRITICAL-POINT-UNPLACED")]
    assert warned and all(w["code"] == code for w in warned)
    one = page[name]["views"][0]
    steps = one["chart"]["steps"]
    assert len(steps) == len(warned)
    v = one["view"]
    a, comp = record["model"]["node_names"].index(v["node"]), COMPONENTS.index(v["component"])
    u, lam, _cu, _cl, x0, x1, lo, hi = chart_map(record, a, comp)
    for w, s in zip(warned, steps):
        if code == "W-CRITICAL-POINT-PASSED":
            k = int(re.search(r"\[(\d+)\]$", w["path"]).group(1))          # the step to load_factors[k]: state k to k + 1
        else:
            k = int(re.search(r" point after state (\d+) ", w["message"]).group(1))
        assert (s["from"], s["to"], s["code"], s["message"]) == (k, k + 1, w["code"], w["message"])
        assert abs(s["x0"] - px(u[k], x0, x1)) <= 0.05 and abs(s["y1"] - py(lam[k + 1], lo, hi)) <= 0.05
        assert f'data-frame-step-warning="{code}" data-from="{k}"' in one["svg"]
    assert one["svg"].count("data-frame-step-warning=") == len(warned)


def test_p15_not_searched_is_said_in_the_kind_s_words_with_no_marker(solved, page):
    record = solved["no_search"][0]
    assert record["values"]["critical_point_search"] == "not searched"
    one = page["no_search"]["views"][0]
    assert one["chart"]["note"] == "critical points: not searched" and one["chart"]["critical"] == []
    assert "data-frame-critical=" not in one["svg"] and "critical points: not searched" in one["svg"]


# ----------------------------------------------------------------------------- P8

def si_arrays(result):
    return {k: np.asarray(v) for k, v in result.arrays().items() if k != "critical_point_kind"}


@pytest.mark.parametrize("base", ["lee_short", "truss"])
def test_p8_every_unit_of_every_menu_gives_the_same_path(client, solved, base):
    doc, original = solved[base][3], solved[base][2]
    want = si_arrays(original)
    si = Document.from_dict(copy.deepcopy(doc)).si
    form = client.get(f"/api/form/{fr.LARGE}").json()
    groups = c.page({"action": "groups", "form": form, "doc": doc})["groups"]
    switched, solved_again = 0, 0
    for group in groups:
        for unit in group["menu"]:
            asked = c.page({"action": "units", "form": form, "doc": doc, "group": group["names"], "unit": unit})
            if not asked["items"]:
                continue
            answers = client.post("/api/form/convert", json=asked["request"]).json()["items"]
            text = c.page({"action": "apply", "doc": doc, "items": asked["items"], "answers": answers})["text"]
            converted = json.loads(text)
            switched += 1
            if json.dumps(Document.from_dict(copy.deepcopy(converted)).si, sort_keys=True) == json.dumps(si, sort_keys=True) \
                    and solved_again:
                continue                                   # equal SI inputs, bit for bit: the solve is the same one
            again, _ = direct(converted)
            solved_again += 1
            for k, v in si_arrays(again).items():
                scale = max(float(np.abs(want[k]).max()) if want[k].size else 0.0, 1e-300)
                assert v.shape == want[k].shape and (not v.size or float(np.abs(v - want[k]).max()) <= 1e-10 * scale), (unit, k)
    assert switched >= len(groups) and solved_again >= 1


def test_p8_the_shown_texts_are_the_same_in_m_cm_and_mm(solved, page):
    shown = {}
    for name in ("lee_short", "lee_short_m", "lee_short_mm"):
        record = solved[name][0]
        one = page[name]["views"][0]
        shown[name] = (record, one, metres(record))
    _r, base, m0 = shown["lee_short"]
    for name in ("lee_short_m", "lee_short_mm"):
        _record, one, m = shown[name]
        assert [p["lambda"] for p in one["chart"]["points"]] == [p["lambda"] for p in base["chart"]["points"]]
        a = np.array([p["u"] for p in one["chart"]["points"]]) * m
        b = np.array([p["u"] for p in base["chart"]["points"]]) * m0
        assert np.abs(a - b).max() <= 1e-10 * np.abs(b).max()
        texts = [P(p["u"] * m / m0) for p in one["chart"]["points"]]
        assert texts == [P(p["u"]) for p in base["chart"]["points"]]
        assert one["tables"]["path"][:4] == base["tables"]["path"][:4]
        assert [r["lambda"] for r in one["tables"]["critical"]] == [r["lambda"] for r in base["tables"]["critical"]]


# ----------------------------------------------------------------------------- P11

def test_p11_the_linear_kinds_records_keep_their_layout():
    want = json.loads((FIXTURE_DIR / "frame-linear-record-layout.json").read_text(encoding="utf-8"))
    for name in c.FIXTURES:
        doc = c.case(name)
        result = simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
        record = json.loads(fr.record_text(fr.record_of(f"fixture-{name}", doc, fr.record_body(result))))
        assert json.dumps(pc.skeleton(record), sort_keys=True) == json.dumps(want[name], sort_keys=True), name


# ----------------------------------------------------------------------------- P12

def test_p12_every_word_has_english_and_korean():
    words = c.page({"action": "words"})
    assert set(words["keys"]["en"]) == set(words["keys"]["ko"])
    path_keys = ["kind_path", "chart", "full_load", "limit_label", "bifurcation_label", "arc_only", "first_yield",
                 "state_text", "step_row", "true_scale", "stopped_line1", "stopped_line2", "stopped_line3",
                 "run_stopped", "warnings", "elapsed_estimate", "path_estimate", "no_live", "straight", "arc_norm"]
    for key in path_keys:
        assert words["strings"]["ko"][key] and words["strings"]["ko"][key] != words["strings"]["en"][key], key


def test_p12_the_workspace_page_describes_load_paths_in_both_languages():
    pages = {"en": c.ROOT / "docs/packages/simcase/workspace.md",
             "ko": c.ROOT / "docs/locales/ko/pages/packages/simcase/workspace.md"}
    marks = {"en": ["mechanics.frame_large_displacement3d", "E-PATH-STOPPED", "W-LOAD-ABOVE-LIMIT", "PageUp",
                    "member-states", "elapsed"],
             "ko": ["mechanics.frame_large_displacement3d", "E-PATH-STOPPED", "W-LOAD-ABOVE-LIMIT", "PageUp",
                    "부재-상태", "지난"]}
    for lang, page_path in pages.items():
        text = page_path.read_text(encoding="utf-8")
        for mark in marks[lang]:
            assert mark in text, (lang, mark)


# ----------------------------------------------------------------------------- P14 and the route

@pytest.mark.parametrize("name", [*pc.DOCS, "lee_yield", "iteration_limited"])
def test_p14_no_path_has_more_states_than_its_bound(solved, name):
    record, _s, _r, doc = solved[name]
    assert record["path"]["state_count"] <= fr.max_states(Document.from_dict(copy.deepcopy(doc)))


def test_p14_a_path_over_the_bound_is_refused_at_its_step_count_before_solving(client):
    doc = pc.cases.lee()
    doc["physics"]["frame"]["path"]["arc_length"]["max_steps"] = fr.PATH_BOUND // 40 + 1
    check = client.post("/api/frame/check", json={"doc": doc}).json()
    assert check["ok"] and not check["runnable"] and check["member_states"] > fr.PATH_BOUND
    assert check["run_refusal"]["path"] == "physics.frame.path.arc_length.max_steps"
    assert "simcase.run" in check["run_refusal"]["detail"] and "python -m simcase run" in check["run_refusal"]["detail"]
    _run_id, status = c.done(client, doc)
    assert status["status"] == "failed" and status["error"]["path"] == "physics.frame.path.arc_length.max_steps"
    assert "galerkin_members" not in status                       # refused before the solve was counted
    load = pc.cases.lee(path={"control": "load", "load_factors": [0.01 * (k + 1) for k in range(fr.PATH_BOUND // 40)]})
    check = client.post("/api/frame/check", json={"doc": load}).json()
    assert check["run_refusal"]["path"] == "physics.frame.path.load_factors"


def test_p14_a_path_estimated_over_a_minute_is_refused_before_solving(client):
    """Post hoc: the measured path over 60 s within the member-state bound (480 members, 26 states) is refused."""
    doc = pc.grid(3, 3, {"control": "arc_length", "arc_length": {"max_steps": 25}})
    check = client.post("/api/frame/check", json={"doc": doc}).json()
    assert check["galerkin_members"] == 480 and check["member_states"] == 12_480 <= fr.PATH_BOUND
    assert not check["runnable"] and check["estimated_seconds"] > fr.PATH_SECONDS == 60
    assert check["run_refusal"]["path"] == "physics.frame.path.arc_length.max_steps"
    for n, levels, steps in ((2, 2, 100), (2, 3, 50)):             # measured under 60 s: still run
        doc = pc.grid(n, levels, {"control": "arc_length", "arc_length": {"max_steps": steps}})
        assert client.post("/api/frame/check", json={"doc": doc}).json()["runnable"]


def test_p14_a_record_over_its_bytes_is_refused_at_its_step_count(client, monkeypatch):
    monkeypatch.setattr(fr, "PATH_BOUND", 10 ** 12)
    monkeypatch.setattr(fr, "PATH_SECONDS", 10.0 ** 12)
    doc = pc.cases.lee()
    doc["physics"]["frame"]["path"]["arc_length"]["max_steps"] = fr.RECORD_BYTES // (32 * 41) + 1
    check = client.post("/api/frame/check", json={"doc": doc}).json()
    assert check["record_bytes_estimate"] > fr.RECORD_BYTES and not check["runnable"]
    assert check["run_refusal"]["path"] == "physics.frame.path.arc_length.max_steps"
    assert "bytes" in check["run_refusal"]["detail"]


def test_the_check_states_the_bound_and_the_estimate(client):
    check = client.post("/api/frame/check", json={"doc": pc.cases.lee()}).json()
    assert check["kind"] == fr.LARGE and check["max_states"] == 401 and check["member_states"] == 40 * 401
    assert check["path_bound"] == fr.PATH_BOUND and check["runnable"]
    a, b, k = fr.PATH_ESTIMATE
    assert check["estimated_seconds"] == pytest.approx(a * (40 / 8330) ** b * 401 * k, rel=1e-12)


def test_studio_no_longer_refuses_the_kind_as_headless():
    from simcase.studio import server
    assert server._headless_thermal_type({"physics": {"frame": {"type": fr.LARGE}}}) is None
    assert fr.LARGE in fr.TYPES
