# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's Particles and rays page (``tracing_runs`` and ``workspace-tracing.mjs``) against ``simcase.run``.

Fixed before the page was written:

- T1: for the four shipped examples and a document of two releases, the record's times, statuses, counts and arrival
  table equal the run's exactly, and its coordinates are the run's converted to float32, bit for bit.
- T2: at an output time the page puts every particle at that row of the run; one that has ended stays at its end.
- T4: above 2,000 paths, or above the points a record holds, the drawn paths are the even choice, the page says how
  many of how many are drawn, and the tables still count all.
- T5: a boundary nobody reached reads "—"; every path is in one of the counts per status.
- T6: refusals carry the reader's code and path; each warning of the run is shown.
- T7: Cancel ends the process, keeps no record, and the next run works.
- T8 (the server's part): each example is ready within 10 s of the request.
- T12: exchanged axes, a shifted time, exchanged statuses, a dropped end point and a table counted from the drawn paths
  are each caught by the comparison used for T1, T2 and T4.
"""
from __future__ import annotations

import base64
import copy
import json
import shutil
import subprocess
import time
from multiprocessing import connection
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document, run, tracing3d
from simcase.studio import app, tracing_runs

try:
    from meshloom import kernel_available
except ImportError:
    def kernel_available():
        return False

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parents[1] / "examples" / "simcase"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
NAMES = ("tracing_electron_gap", "tracing_proton_cyclotron", "tracing_settling_duct", "tracing_glass_ball_rays")
#: the glass ball is meshed by meshloom
CASES = [*NAMES[:3], pytest.param(NAMES[3], marks=pytest.mark.skipif(
    not kernel_available(), reason="meshloom's compiled kernel is not built here")), "two_releases"]
NODE = shutil.which("node")


def shipped(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def two_releases():
    """The electron gap with a second release of two particles that leave through a side."""
    doc = shipped("tracing_electron_gap")
    first = doc["physics"]["beam"]["releases"]["cathode"]
    box = doc["geometry"]["components"]["gap"]["domain"]
    unit = doc["geometry"]["components"]["gap"]["length_unit"]
    at = [f"{(box[a + 'min'] + box[a + 'max']) / 2} {unit}" for a in "xyz"]
    second = {k: v for k, v in first.items() if k not in ("grid", "position")}
    second.update(position=[at, at], initial_velocity=["2e7 m/s", "0 m/s", "0 m/s"])
    doc["physics"]["beam"]["releases"]["middle"] = second
    return doc


def many(side, times=None):
    doc = shipped("tracing_electron_gap")
    doc["physics"]["beam"]["releases"]["cathode"]["grid"]["counts"] = [side, side]
    doc["physics"]["beam"]["steps_per_interval"] = 20
    if times:
        doc["study"]["time"]["values"] = times
    return doc


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=300.0):
    start = time.monotonic()
    reply = client.post("/api/tracing/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    url = f"/api/tracing/runs/{reply.json()['run']}"
    while (status := client.get(url).json())["status"] == "running":
        assert time.monotonic() - start < timeout, "the run did not finish"
        time.sleep(0.02)
    record = client.get(url + "/record").json() if status["status"] == "done" else None
    return status, record, time.monotonic() - start


def direct(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def array(text, kind, *shape):
    return np.frombuffer(base64.b64decode(text), dtype=kind).reshape(*(shape or (-1,)))


def page(record, language="en"):
    if NODE is None:
        pytest.skip("node is not installed")
    done = subprocess.run([NODE, str(HERE / "studio_tracing_runner.mjs"), STATIC.as_uri() + "/"], check=True,
                          input=json.dumps({"record": record, "language": language}), capture_output=True, text=True,
                          encoding="utf-8")
    return json.loads(done.stdout)


def differences(record, result) -> list:
    """What the record says otherwise than the result: the comparison of T1, T2 and T4."""
    out = []
    summary, traced, paths = result.summary(), result.traced, record["paths"]
    what = "rays" if result.physics_type == "em.rays3d" else "particles"

    def same(name, a, b):
        if not (np.array_equal(a, b) if isinstance(b, np.ndarray) else a == b):
            out.append(name)

    same("total", record["total"], summary[what])
    for key in ("count_by_status", "count_not_arrived", "arrivals", "release_names", "statuses", "boundary_names"):
        same(key, record[key], json.loads(json.dumps(summary[key])))
    keep = array(paths["id"], np.uint32).astype(np.int64)
    points = np.diff(traced.path_offsets) if what == "rays" else np.full(record["total"], len(traced.time))
    same("id", keep, tracing_runs.kept_paths(points, tracing_runs.MAX_POINTS,
                                                tracing_runs.groups_of(result)))
    same("release", array(paths["release"], np.uint32), result.release_index[keep].astype(np.uint32))
    same("status", array(paths["status"], np.uint32), result.final_status[keep].astype(np.uint32))
    same("boundary", array(paths["boundary"], np.int32), result.arrival_boundary[keep].astype(np.int32))
    if what == "rays":
        offsets = array(paths["offsets"], np.uint32)
        position = array(paths["position"], np.float32, -1, 3)
        rows = [traced.path_points[traced.path_offsets[k]:traced.path_offsets[k + 1]] for k in keep]
        same("offsets", np.diff(offsets.astype(np.int64)), np.array([len(r) for r in rows], dtype=np.int64))
        same("position", position, np.concatenate(rows).astype(np.float32))
        same("value", array(paths["value"], np.float64), traced.optical_path_length[keep])
    else:
        same("time", record["time"], np.asarray(traced.time).tolist())
        position = array(paths["position"], np.float32)
        same("position", position, traced.position[:, keep].astype(np.float32).ravel())
        same("value", array(paths["value"], np.float64), traced.end_time[keep])
        same("end_speed", array(paths["end_speed"], np.float64), np.linalg.norm(traced.velocity[-1, keep], axis=1))
        speed = np.linalg.norm(traced.velocity[:, keep], axis=2).ravel()
        shown = array(paths["speed"], np.uint16) / 65535 * paths["speed_scale"]
        same("speed", bool(np.all(np.abs(shown - speed) <= 0.51 / 65535 * paths["speed_scale"])), True)
    return out


_DONE = {}


def both(client, name):
    if name not in _DONE:
        doc = two_releases() if name == "two_releases" else shipped(name)
        _DONE[name] = (doc, *route(client, doc), direct(doc))
    return _DONE[name]


def test_the_page_runs_every_tracing_type():
    assert tracing_runs.TYPES == tuple(tracing3d.TYPES)


def test_the_page_offers_the_shipped_example_documents():
    offered = json.loads((STATIC / "tracing-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in offered] == list(NAMES)
    for x in offered:
        assert x["document"] == shipped(x["name"]) and x["title"] == x["document"]["name"]


@pytest.mark.parametrize("name", CASES)
def test_t1_the_record_holds_the_values_of_the_run(client, name):
    doc, status, record, seconds, result = both(client, name)
    assert status["status"] == "done", status
    assert record["document"] == doc and record["kind"] == result.physics_type
    assert differences(record, result) == []
    assert record["paths"]["count"] == record["total"]
    assert json.dumps(record["document"]) == json.dumps(doc)                    # the keys in their order too
    assert seconds <= 10.0                                                      # T8, the server's part
    if name == "two_releases":
        assert record["release_names"] == ["cathode", "middle"]
        assert set(result.release_index.tolist()) == {0, 1} and record["count_by_status"]["escaped"] == 2


@pytest.mark.parametrize("name", CASES)
def test_t2_t5_the_page_places_and_counts_every_path_as_the_run_does(client, name):
    _doc, _status, record, _seconds, result = both(client, name)
    shown, traced = page(record), result.traced
    position = np.array(shown["position"], dtype=np.float32).reshape(-1, 3)
    names = result.summary()["statuses"]
    status = [names[i] for i in result.final_status]
    n = record["total"]
    for k, by_shape in enumerate(shown["markers"]):
        at = {}
        for shape, rows in by_shape.items():
            for row in rows:
                path = row % n if record["what"] == "particles" else int(np.searchsorted(traced.path_offsets, row, "right")) - 1
                assert path not in at
                at[path] = (shape, position[row])
        assert sorted(at) == list(range(n))
        for path, (shape, where) in at.items():
            if record["what"] == "rays":
                expected, ended = traced.path_points[traced.path_offsets[path + 1] - 1], True
            else:
                expected = traced.position[k, path]
                ended = status[path] != "completed" and traced.end_time[path] <= traced.time[k]
                if ended:
                    assert np.array_equal(expected, traced.position[-1, path])
            assert np.array_equal(where, expected.astype(np.float32))
            assert shape == ((status[path] if status[path] in ("stopped", "escaped") else "ended") if ended else "moving")
    # the drawn segments join consecutive points of one path, up to and including its end
    pairs = np.array(shown["segments"]).reshape(-1, 2)
    if record["what"] == "rays":
        assert len(pairs) == int(traced.path_offsets[-1]) - n and np.all(np.diff(pairs, axis=1) == 1)
        assert not set(pairs[:, 1]) & set(traced.path_offsets.tolist())
    else:
        assert np.all(np.diff(pairs, axis=1) == n)
        last = np.zeros(n, dtype=int)
        np.maximum.at(last, pairs[:, 1] % n, pairs[:, 1] // n)
        expected = [len(traced.time) - 1 if s == "completed" else int(np.searchsorted(traced.time, t))
                    for s, t in zip(status, traced.end_time)]
        assert last.tolist() == expected
        assert shown["upTo"] == [2 * int(np.sum(pairs[:, 1] // n <= k)) for k in range(len(traced.time))]
    # the tables
    summary = result.summary()
    assert [int(count) for _label, count in shown["statuses"]] == [summary["count_by_status"][s] for s in names]
    assert sum(int(count) for _label, count in shown["statuses"]) == n
    assert len(shown["table"]["rows"]) == len(summary["boundary_names"])
    for row in shown["table"]["rows"]:
        arrived = summary["arrivals"][row["name"]]
        assert row["cells"][2:4] == [str(arrived["stopped"]), str(arrived["escaped"])]
        assert all((cell == "—") == (arrived["stopped"] + arrived["escaped"] == 0) for cell in row["cells"][4:])
    assert str(n) in shown["drawn"]


def test_the_page_names_a_path_by_its_release_and_its_number_there(client):
    texts = page(both(client, "two_releases")[2])["texts"]
    assert texts[0][0].startswith("Point 0 of release cathode:")
    assert texts[-2][0].startswith("Point 0 of release middle:") and texts[-1][0].startswith("Point 1 of release middle:")
    assert "left through a boundary at " in texts[-1][0]


def test_t4_above_the_limit_an_even_choice_is_drawn_and_all_are_counted():
    doc = many(60)
    result = direct(doc)
    record = json.loads(json.dumps({"result": tracing_runs.RECORD, "kind": result.physics_type, "document": doc,
                                    **tracing_runs.record_of(result)}))
    assert differences(record, result) == []
    keep = array(record["paths"]["id"], np.uint32)
    assert record["total"] == 3600 and keep.tolist() == [i * 3600 // 2000 for i in range(2000)]
    assert page(record)["drawn"] == "2000 of 3600 paths are drawn; the tables count all 3600."
    shown = page(record, "ko")
    assert shown["drawn"].startswith("전체 3600개 중 2000개를 그림")
    assert sum(int(count) for _label, count in shown["statuses"]) == 3600
    assert sum(int(row["cells"][2]) + int(row["cells"][3]) for row in shown["table"]["rows"]) == 3600 - record["count_not_arrived"]


def test_t4_a_rare_path_is_among_the_drawn_ones():
    """9,999 protons that turn in the field and one that runs to z1: the table counts one arrival there, and the
    drawing holds that path, which an even choice alone leaves out."""
    doc = shipped("tracing_proton_cyclotron")
    releases = doc["physics"]["orbit"]["releases"]
    one = releases["source"]
    many_ = {k: v for k, v in one.items() if k != "position"}
    many_["grid"] = {"origin": ["15 mm", "25 mm", "5 mm"], "first_edge": ["2 mm", "0 mm", "0 mm"],
                     "second_edge": ["0 mm", "2 mm", "0 mm"], "counts": [99, 101]}
    doc["physics"]["orbit"].update(releases={"many": many_, "one": {**one, "initial_velocity": ["0 m/s", "0 m/s", "1e5 m/s"]}},
                                   wall_actions={"z1": "stop"}, steps_per_interval=5)
    doc["study"]["time"]["values"] = [0.0, 0.1, 0.2]
    result = direct(doc)
    record = json.loads(json.dumps({"result": tracing_runs.RECORD, "kind": result.physics_type, "document": doc,
                                    **tracing_runs.record_of(result)}))
    total, at = 99 * 101 + 1, record["boundary_names"].index("z1")
    assert record["total"] == total and record["arrivals"]["z1"]["stopped"] == 1
    keep, boundary = array(record["paths"]["id"], np.uint32), array(record["paths"]["boundary"], np.int32)
    assert total - 1 not in np.arange(2000) * total // 2000
    assert len(keep) <= 2000 and keep[boundary == at].tolist() == [total - 1]
    assert set(array(record["paths"]["release"], np.uint32).tolist()) == {0, 1}
    assert differences(record, result) == []


def test_t4_every_label_keeps_a_path_within_both_limits():
    rng = np.random.default_rng(3)
    points = rng.integers(2, 400, 9000)
    where, release = np.full(9000, -1), np.zeros(9000, dtype=int)
    where[[17, 4001, 8999]] = 0, 1, 2
    release[[5, 6, 7777]] = 1, 2, 3
    for budget in (400_000, 20_000, 3_000):
        keep = tracing_runs.kept_paths(points, budget, (where, release))
        assert np.all(np.diff(keep) > 0) and len(keep) <= tracing_runs.MAX_PATHS and points[keep].sum() <= budget
        assert set(where[keep]) == {-1, 0, 1, 2} and set(release[keep]) == {0, 1, 2, 3}
    assert len(tracing_runs.kept_paths(np.full(9000, 2), 400_000, (np.arange(9000),))) == tracing_runs.MAX_PATHS


@pytest.mark.parametrize("points, budget", [([10] * 5000, 400_000), ([1000] * 5000, 400_000), ([3, 900, 5] * 700, 5000),
                                            ([7], 1), ([50] * 3, 60)])
def test_t4_the_choice_of_paths_keeps_to_both_limits(points, budget):
    points = np.array(points, dtype=np.int64)
    keep = tracing_runs.kept_paths(points, budget)
    count = len(keep)
    assert 1 <= count <= tracing_runs.MAX_PATHS and keep[0] == 0
    assert keep.tolist() == [i * len(points) // count for i in range(count)]
    assert count == 1 or points[keep].sum() <= budget


def _set(doc, value, *keys):
    for key in keys[:-1]:
        doc = doc[key]
    doc[keys[-1]] = value


@pytest.mark.parametrize("name, keys, value", [
    ("tracing_electron_gap", ("physics", "beam", "steps_per_interval"), 0),
    ("tracing_electron_gap", ("physics", "beam", "releases", "cathode", "particle_mass"), "0 kg"),
    ("tracing_electron_gap", ("mesh", "element_size"), "0 mm"),
    ("tracing_proton_cyclotron", ("study", "time", "values"), [0.0, 0.0]),
    ("tracing_glass_ball_rays", ("physics", "rays", "wall_actions"), {"nowhere": "stop"}),
])
def test_t6_a_refusal_carries_the_readers_code_and_path(client, name, keys, value):
    doc = shipped(name)
    _set(doc, value, *keys)
    with pytest.raises(simcase.DocumentError) as refused:
        Document.from_dict(copy.deepcopy(doc)).validate()
    checked = client.post("/api/tracing/check", json={"doc": doc}).json()
    assert checked == {"ok": False, "detail": str(refused.value), "code": refused.value.code, "path": refused.value.path}
    assert checked["code"] and checked["path"]
    reply = client.post("/api/tracing/run", json={"doc": doc})
    assert reply.status_code == 400
    assert reply.json() == {k: checked[k] for k in ("detail", "code", "path")}


def test_t6_another_document_type_is_refused_by_name(client):
    doc = shipped("flow_channel_post")
    answer = client.post("/api/tracing/check", json={"doc": doc}).json()
    assert answer["ok"] is False and "flow.stokes2d" in answer["detail"] and answer["path"] == "physics"
    assert client.get("/api/tracing/runs/t3d-none").status_code == 404


def test_t6_each_warning_of_the_run_is_shown_once(client):
    _doc, _status, record, _seconds, result = both(client, "tracing_settling_duct")
    expected = [d for d in result.doc.diagnostics if d.code.startswith("W-")]
    assert expected and all(d.acknowledged for d in expected)                    # the example accepts it: the page says why
    assert page(record)["warnings"] == [f"{d.code} at {d.path}: {d.message} (accepted in the document: {d.acknowledged})"
                                        for d in expected]
    korean = page(record, "ko")["warnings"]
    assert len(korean) == len(expected) and all(d.message in line for d, line in zip(expected, korean))
    bare = shipped("tracing_settling_duct")
    del bare["physics"]["beads"]["accept"]
    status, record, _seconds = route(client, bare)
    assert status["status"] == "done"
    assert page(record)["warnings"] == [f"{d.code} at {d.path}: {d.message}" for d in expected]
    assert "warnings" not in both(client, "tracing_electron_gap")[2]              # none: no key, as on the other pages


def test_t7_cancel_ends_the_process_and_the_next_run_works(client):
    doc = many(100, [round(5 * k / 199, 6) for k in range(200)])
    run_id = client.post("/api/tracing/run", json={"doc": doc}).json()["run"]
    assert client.post("/api/tracing/run", json={"doc": doc}).status_code == 429
    process = tracing_runs.runs.get(run_id).process
    time.sleep(1.0)
    start = time.monotonic()
    answer = client.post(f"/api/tracing/runs/{run_id}/cancel").json()
    assert answer["status"] == "cancelled" and answer["alive"] is False and time.monotonic() - start <= 5.0
    # the operating system's word: is_alive() may still say True while the run's own thread collects the process
    assert connection.wait([process.sentinel], 0) == [process.sentinel]
    assert client.get(f"/api/tracing/runs/{run_id}").json()["status"] == "cancelled"
    assert client.get(f"/api/tracing/runs/{run_id}/record").status_code == 409
    status, record, _seconds = route(client, shipped("tracing_electron_gap"))
    assert status["status"] == "done" and differences(record, both(client, "tracing_electron_gap")[4]) == []


def test_t12_the_comparison_catches_each_registered_fault(client):
    _doc, _status, good, _seconds, result = both(client, "tracing_settling_duct")
    text = tracing_runs.b64
    shape = (len(good["time"]), good["paths"]["count"], 3)

    def broken(change):
        record = copy.deepcopy(good)
        change(record, array(record["paths"]["position"], np.float32, *shape).copy())
        return differences(record, result)

    def axes(record, p):
        record["paths"]["position"] = text(p[..., [1, 0, 2]], np.float32)

    def shifted(record, p):
        record["paths"]["position"] = text(np.roll(p, 1, axis=0), np.float32)

    def statuses(record, _p):
        a, b = record["statuses"].index("stopped"), record["statuses"].index("escaped")
        record["statuses"][a], record["statuses"][b] = record["statuses"][b], record["statuses"][a]

    def end(record, p):
        last = np.searchsorted(result.traced.time, result.traced.end_time)
        for path, k in enumerate(last):
            p[k:, path] = p[k - 1, path]
        record["paths"]["position"] = text(p, np.float32)

    assert broken(lambda record, p: None) == []
    assert broken(axes) == ["position"] and broken(shifted) == ["position"] and broken(end) == ["position"]
    assert broken(statuses) == ["statuses"]
    # a table counted from the drawn paths only
    result = direct(many(60))
    record = json.loads(json.dumps(tracing_runs.record_of(result)))
    drawn = array(record["paths"]["status"], np.uint32)
    record["count_by_status"] = {s: int(np.sum(drawn == i)) for i, s in enumerate(record["statuses"])}
    assert differences(record, result) == ["count_by_status"]
