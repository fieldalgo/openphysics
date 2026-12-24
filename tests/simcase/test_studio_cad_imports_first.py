# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A document's imports are read and checked in a request of their own when the import cache does not hold them
(cad_document_v7.md section 4), so that a model whose imports and meshing together take longer than one request's limit is
not stopped at every try. NIST FTC-11 (tests/simcase/data/cad_step/nist) reads in a fraction of a second; a worker that
waits before it answers makes the time. The tests need the CAD worker; without it they are skipped, not passed."""
import copy
import json
import sys
import threading
import time
from pathlib import Path

import pytest
import cad_worker
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay

STEP = Path(__file__).parent / "data/cad_step/nist/nist_ftc_11_asme1_rb.stp"
ITEM = 189


@pytest.fixture(scope="module")
def worker():
    found = cad_worker.worker_path()
    if not found:
        pytest.skip("Pinned CAD worker required")
    return found


@pytest.fixture
def cache(monkeypatch, tmp_path):
    where = tmp_path / "cache"
    where.mkdir()
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(where))
    return where


@pytest.fixture
def sent(worker, monkeypatch):
    """The options of each worker the server starts, in order."""
    options, run = [], cad_replay.run_process
    monkeypatch.setattr(cad_replay, "run_process", lambda args, **k: options.append(args[1:2]) or run(args, **k))
    return options


def document(item=ITEM, more=True):
    """The file's solid, and with ``more`` a small block of its own far from it."""
    text = STEP.read_bytes().decode()
    sha, size = cad_replay.text_digest(text)
    square = [("a", 9000, 9000), ("b", 9010, 9000), ("c", 9010, 9010), ("d", 9000, 9010)]
    block = [{"op": "sketch", "id": "sketch4", "plane": "XY", "points": [{"id": p, "xy": [x, y]} for p, x, y in square],
              "lines": [{"id": f"l{k}", "start": square[k][0], "end": square[(k + 1) % 4][0]} for k in range(4)], "arcs": [],
              "circles": [], "constraints": [{"id": f"{p}{axis}", "kind": "coordinate", "point": p, "axis": axis, "value": v}
                                             for p, x, y in square for axis, v in (("x", x), ("y", y))]},
             {"op": "extrude", "id": "extrude5", "sketch": "sketch4", "body": "body6", "operation": "new", "depth": 10, "flip": False}]
    return {"format": "openphysics-cad", "version": 16, "name": "two", "unit": "mm", "next_id": 90, "workplanes": [],
            "files": [{"id": "file1", "name": STEP.name, "sha256": sha, "bytes": size, "text": text}],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": item, "occurrence": [0]},
                         *(block if more else [])],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def assembly():
    part = document()
    keys = ("workplanes", "commands", "files")
    return {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "A", "unit": "mm", "next_id": 300,
            "parts": [dict({k: part[k] for k in keys}, id="partdef201", name="P", next_id=90)],
            "instances": [{"id": "inst202", "part": "partdef201"}],
            "constraints": [{"id": "ac203", "kind": "fixed", "instance": "inst202"}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


FIRST = ["--imports-only"]


@pytest.mark.parametrize("make", [document, assembly])
def test_the_imports_go_first_once_and_the_replies_are_the_same(cache, sent, monkeypatch, make):
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    plain = [cad_replay.replay(make()), cad_replay.replay(make(), for_mesh=True, h_mm=60.0)]
    assert [r["ok"] for r in plain] == [True, True]
    assert sent == [[], ["--plc"]]                              # no cache: nothing to keep, nothing sent for it
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(cache))
    del sent[:]
    assert cad_replay.replay(make(), for_mesh=True, h_mm=60.0) == plain[1]
    assert sent == [FIRST, ["--plc"]]
    del sent[:]
    assert [cad_replay.replay(make()), cad_replay.replay(make(), for_mesh=True, h_mm=60.0)] == plain
    assert sent == [[], ["--plc"]]                              # kept: no worker more than before


def test_every_route_that_replays_sends_them(cache, sent):
    for ask in (lambda: cad_replay.replay(document()), lambda: cad_replay.replay(document(), for_mesh=True, h_mm=60.0),
                lambda: cad_replay.replay(document(), for_mesh=True, h_list=[60.0, 50.0])[0], lambda: cad_replay.step_export(document())):
        for kept in cache.iterdir():
            kept.unlink()
        del sent[:]
        assert ask()["ok"] is True
        assert sent[0] == FIRST and len(sent) == 2


def fractional():
    """A colour from the file and a repair's gap: numbers that are not whole in the commands the first request rests on."""
    doc = document()
    doc["commands"][0]["appearance"] = {"color": [0.5960632, 0.25, 0.0]}
    doc["commands"].insert(1, {"op": "repair", "id": "repair7", "body": "body3", "gap_mm": 0.0125, "short_edge_mm": 0, "sliver_mm": 0,
                               "patch_holes": False})
    return doc


def test_a_document_with_fractions_goes_through_the_http_routes(cache, sent):
    """The server reads a request's fractions as ``Decimal``, which ``json`` does not write: every import with a colour was
    refused here, although the same document given to ``cad_replay.replay`` was not. Each route answers, the imports are
    read once for all of them, and the keys of the marks, the kept models and the kept meshing inputs do not depend on the
    route or on how a number is written."""
    client = TestClient(app)
    text = json.dumps(fractional())
    other = text.replace("0.25,", "0.2500,").replace("0.0125", "1.25e-2")
    assert other != text and json.loads(other) == json.loads(text)

    def post(route, doc, **more):
        body = '{"doc":%s%s}' % (doc, "".join(f',"{k}":{v}' for k, v in more.items()))
        reply = client.post(f"/api/model3d/cad/{route}", content=body, headers={"content-type": "application/json"}).json()
        assert reply["ok"], (route, str(reply)[:300])
        return reply

    first = post("replay", text)
    assert sent == [FIRST, []]
    del sent[:]
    assert post("replay", text) == post("replay", other) == first
    assert json.loads(json.dumps(cad_replay.replay(fractional()))) == first
    counted = post("count", text, h_mm="60.0")
    assert post("count", other, h_mm="6.0e1") == counted
    assert post("mesh", text, h_mm="60.0")["volume_mesh"]
    assert post("step-export", other)["text"]
    assert FIRST not in sent
    held = [p.name for p in cache.iterdir()]
    for ending in (".imports.json", ".model.json", ".plc.json"):
        assert sum(name.endswith(ending) for name in held) == 1, (ending, held)


def test_nothing_goes_first_without_imports_or_with_nothing_else(cache, sent):
    alone = document(more=False)
    assert cad_replay.replay(copy.deepcopy(alone))["ok"] is True
    assert sent == [[]]
    assert cad_replay.replay(document())["ok"] is True          # the same import: that request kept it
    assert sent == [[], []]
    plain = document()
    plain["commands"], plain["files"] = plain["commands"][1:], []
    assert cad_replay.replay(plain, for_mesh=True, h_mm=5.0)["ok"] is True
    assert sent == [[], [], ["--plc"]]


def test_a_lost_entry_or_another_worker_asks_anew(cache, sent, worker, monkeypatch, tmp_path):
    assert cad_replay.replay(document())["ok"] is True
    mark, = [p for p in cache.iterdir() if p.name.endswith(".imports.json")]
    names = json.loads(mark.read_text())
    assert names and all((cache / n).is_file() for n in names)
    (cache / names[0]).unlink()
    del sent[:]
    assert cad_replay.replay(document())["ok"] is True
    assert sent == [FIRST, []]
    other = tmp_path / "worker"
    other.write_bytes(Path(worker).read_bytes())
    other.chmod(0o755)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", str(other))
    del sent[:]
    assert cad_replay.replay(document())["ok"] is True
    assert sent == [FIRST, []]


def test_a_refused_import_is_refused_in_its_own_words(cache, sent, monkeypatch):
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    plain = cad_replay.replay(document(item=7), for_mesh=True, h_mm=60.0)
    assert plain["ok"] is False and plain["path"] == "/commands/0" and plain["code"] != "CAD_WORKER"
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(cache))
    assert cad_replay.replay(document(item=7), for_mesh=True, h_mm=60.0) == plain


def slow(tmp_path, worker, monkeypatch, imports, rest):
    """A worker that waits ``imports`` s when the cache holds no kernel entry and ``rest`` s when it does more than import."""
    path = tmp_path / "slow_worker"
    path.write_text(f"""#!{sys.executable}
import os, re, sys, time
raw = sys.stdin.buffer.read()
where = os.environ["OPENPHYSICS_CAD_STEP_CACHE"]
kept = any(re.fullmatch("[0-9a-f]{{64}}", n) for n in os.listdir(where))
time.sleep((0 if kept else {imports}) + (0 if sys.argv[1:] == ["--imports-only"] else {rest}))
r, w = os.pipe()
if os.fork() == 0:
    os.close(r)
    with os.fdopen(w, "wb") as out:
        out.write(raw)
    os._exit(0)
os.close(w)
os.dup2(r, 0)
os.execv({worker!r}, [{worker!r}, *sys.argv[1:]])
""")
    path.chmod(0o755)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", str(path))


@pytest.mark.skipif(sys.platform == "win32", reason="the waiting worker is a script")
def test_imports_and_meshing_longer_than_one_limit_together_are_not_stopped(cache, sent, worker, monkeypatch, tmp_path):
    slow(tmp_path, worker, monkeypatch, imports=4, rest=4)
    for name in ("time_limit", "plc_time_limit"):
        monkeypatch.setattr(cad_replay, name, lambda doc: 7.0)
    # as before this rule: one request for both, stopped at every try, nothing kept
    monkeypatch.setattr(cad_replay, "_imports_first", lambda *a, **k: None)
    for _ in range(2):
        stopped = cad_replay.replay(document(), for_mesh=True, h_mm=60.0)
        assert (stopped["code"], stopped["params"]) == ("CAD_WORKER", {"reason": "timeout"})
        assert list(cache.iterdir()) == []
    monkeypatch.undo()
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(cache))
    slow(tmp_path, worker, monkeypatch, imports=4, rest=4)
    for name in ("time_limit", "plc_time_limit"):
        monkeypatch.setattr(cad_replay, name, lambda doc: 7.0)
    assert cad_replay.replay(document(), for_mesh=True, h_mm=60.0)["ok"] is True


@pytest.mark.skipif(sys.platform == "win32", reason="the waiting worker is a script")
def test_an_import_too_slow_alone_is_stopped_at_its_own_limit(cache, sent, worker, monkeypatch, tmp_path):
    slow(tmp_path, worker, monkeypatch, imports=30, rest=0)
    for name in ("time_limit", "plc_time_limit"):
        monkeypatch.setattr(cad_replay, name, lambda doc: 2.0)
    started = time.monotonic()
    stopped = cad_replay.replay(document(), for_mesh=True, h_mm=60.0)
    assert time.monotonic() - started < 10
    assert (stopped["code"], stopped["params"]) == ("CAD_WORKER", {"reason": "timeout"})
    assert sent == [FIRST] and list(cache.iterdir()) == []


@pytest.mark.skipif(sys.platform == "win32", reason="the waiting worker is a script")
def test_the_first_request_can_be_stopped_and_holds_the_one_slot(cache, sent, worker, monkeypatch, tmp_path):
    slow(tmp_path, worker, monkeypatch, imports=30, rest=0)
    replies = []
    ask = threading.Thread(target=lambda: replies.append(cad_replay.as_task("t1", cad_replay.replay, document(), for_mesh=True, h_mm=60.0)))
    ask.start()
    deadline = time.monotonic() + 20
    while not (stopped := cad_replay.cancel("t1"))["stopped"] and time.monotonic() < deadline:
        time.sleep(0.05)
    ask.join(20)
    assert stopped["stopped"] and sent == [FIRST]               # the request itself never starts
    assert replies == [cad_replay.cancelled()]
    # both of the server's slots are free again
    assert cad_replay._slots.acquire(blocking=False) and cad_replay._slots.acquire(blocking=False)
    cad_replay._slots.release()
    cad_replay._slots.release()


@pytest.mark.skipif(sys.platform == "win32", reason="the waiting worker is a script")
def test_two_requests_at_once_read_the_imports_once(cache, sent, worker, monkeypatch, tmp_path):
    slow(tmp_path, worker, monkeypatch, imports=2, rest=0)
    replies = {}

    def ask(task):
        replies[task] = cad_replay.as_task(task, cad_replay.replay, document(), for_mesh=True, h_mm=60.0)

    def both(cancel=None):
        for kept in cache.iterdir():
            kept.unlink()
        del sent[:]
        replies.clear()
        threads = [threading.Thread(target=ask, args=(task,)) for task in ("one", "two")]
        threads[0].start()
        deadline = time.monotonic() + 20
        while sent != [FIRST] and time.monotonic() < deadline:
            time.sleep(0.01)
        threads[1].start()
        while "two" not in cad_replay._waiting and time.monotonic() < deadline:
            time.sleep(0.01)
        if cancel:
            assert cad_replay.cancel(cancel)["stopped"]
        for thread in threads:
            thread.join(60)

    both()
    assert sent == [FIRST, ["--plc"], ["--plc"]]
    assert replies["one"]["ok"] is True and replies["one"] == replies["two"]
    both(cancel="two")                                          # the one that waits is stopped, the other goes on
    assert sent == [FIRST, ["--plc"]]
    assert replies["two"] == cad_replay.cancelled() and replies["one"]["ok"] is True
    both(cancel="one")                                          # the one that reads is stopped: the other reads
    assert sent == [FIRST, FIRST, ["--plc"]]
    assert replies["one"] == cad_replay.cancelled() and replies["two"]["ok"] is True
    assert not cad_replay._waiting and not cad_replay._reading and not cad_replay._cancelled_tasks
