# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The import cache never changes a result (cad_document_v7.md section 4: a missing cache only means
reading again).

Stage 8e found a public STEP file whose replay timed out with an empty cache but was refused as
``invalid`` once the cache held it: the worker wrote the kernel's import entries while it read, so a
replay that Studio stopped at its time limit had already filled the cache, and the next replay skipped
the slow read. The worker now keeps what a request read in memory and writes it into the cache only at
the end of the request, and only when the request ended within the budget Studio gives it, the shortest
time limit of any request on the same text (``cad_replay.time_limit``). These tests use NIST CTC-05
(tests/simcase/data/cad_step/nist), whose replay takes a few seconds: what each request leaves in the
cache, and that a replay gives the same reply with and without it. They need the pinned CAD worker;
without it they are skipped, not passed.
"""
import copy
import hashlib
import json
import os
import signal
import subprocess
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_replay

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
FIXTURE = json.loads((HERE / "cad_part_cases.json").read_text())["fixtures"]["nist_ctc_05"]
#: the closed solid of the file (MANIFOLD_SOLID_BREP #6534), as case X3 imports it
ITEM = 6534


@pytest.fixture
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
    # these tests are of the imports: a replay of the same document would draw its kept model and read none
    replay = cad_replay.replay
    monkeypatch.setattr(cad_replay, "replay", lambda *a, **k: (cad_worker.forget_models(where), replay(*a, **k))[1])
    return where


def document():
    doc = copy.deepcopy(FIXTURE)
    entry = doc["files"][0]
    entry["text"] = (ROOT / entry.pop("path")).read_bytes().decode()
    doc["commands"] = [{"op": "import", "id": "import2", "file": entry["id"], "body": "body3", "item": ITEM,
                        "occurrence": [0]}]
    doc["next_id"] = 4
    return doc


def small_document():
    """An import of NIST FTC-11, which reads in a fraction of a second, for the tests that replay it often."""
    text = (ROOT / "tests/simcase/data/cad_step/nist/nist_ftc_11_asme1_rb.stp").read_bytes().decode()
    doc = document()
    entry = doc["files"][0]
    entry["name"], entry["text"] = "nist_ftc_11_asme1_rb.stp", text
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(text)
    doc["commands"][0]["item"] = 189
    return doc


def held(cache):
    return sorted(p.name for p in cache.iterdir())


def run_worker(worker, doc, cache, budget):
    env = {k: v for k, v in os.environ.items() if k != cad_replay.CACHE_BUDGET_ENV}
    env["OPENPHYSICS_CAD_STEP_CACHE"] = str(cache)
    if budget is not None:
        env[cad_replay.CACHE_BUDGET_ENV] = str(budget)
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    cad_worker.forget_models(cache)
    reply = json.loads(subprocess.run([worker], input=raw, capture_output=True, check=True, env=env,
                                      timeout=120).stdout)
    assert reply["ok"] is True, reply
    return reply


def test_the_worker_writes_the_cache_only_at_the_end_of_a_request_within_its_budget(worker, cache):
    doc = document()
    # budget 0: the request reads the file (the kernel writes its entries meanwhile) but ends after
    # its budget, so nothing reaches the cache, not even what was read before the end
    run_worker(worker, doc, cache, budget=0)
    assert held(cache) == []
    # a budget it meets: the whole read and the slot index are kept
    run_worker(worker, doc, cache, budget=600)
    kept = held(cache)
    assert any(name.endswith(".slots.json") for name in kept) and len(kept) >= 2, kept
    assert not any(name.endswith(".tmp") for name in kept), kept


def test_a_request_only_a_longer_limit_let_finish_leaves_the_cache_as_it_was(worker, cache, monkeypatch):
    doc = document()
    # the replay's limit (and so every request's budget) below what this file takes; the --plc replay
    # keeps its own, longer limit and finishes
    monkeypatch.setattr(cad_replay, "time_limit", lambda d: 0.5)
    stopped = cad_replay.replay(copy.deepcopy(doc))
    assert stopped["ok"] is False and stopped["code"] == "CAD_WORKER" and stopped["params"]["reason"] == "timeout"
    assert held(cache) == []                       # stopped at its limit: nothing written
    meshed = cad_replay.replay(copy.deepcopy(doc), for_mesh=True, h_mm=40.0)
    assert meshed["ok"] is True, meshed
    assert held(cache) == []                       # finished, but after the budget: nothing written
    again = cad_replay.replay(copy.deepcopy(doc))  # so the replay reads as the first one did
    assert again == stopped


def test_a_replay_gives_the_same_reply_with_and_without_the_cache(worker, cache):
    doc = document()
    cold = cad_replay.replay(copy.deepcopy(doc))
    assert cold["ok"] is True, cold
    assert held(cache)                              # it ended within its limit: the read is kept
    warm = cad_replay.replay(copy.deepcopy(doc))
    assert warm == cold


def entries(cache):
    """The kernel's own entries in the cache: files named by a key of 64 hexadecimal digits."""
    return [name for name in held(cache) if len(name) == 64]


def test_a_second_replay_uses_the_whole_read_the_first_one_kept(worker, cache):
    doc = small_document()
    first = run_worker(worker, doc, cache, budget=600)
    kept = held(cache)
    assert len(entries(cache)) == 1 and any(name.endswith(".whole.json") for name in kept), kept
    # read from that entry: a second read of the text would have kept an entry of its own
    assert run_worker(worker, doc, cache, budget=600) == first
    assert held(cache) == kept


@pytest.mark.parametrize("imports", [1, 2])
def test_a_document_of_most_of_a_files_solids_reads_the_file_whole(worker, cache, imports):
    """With only the slot index left (the cache dropped the whole read), one solid of two is read alone; a document
    of both reads the file once instead of once for each."""
    text = (ROOT / "tests/simcase/data/cad_step/two_solids.step").read_bytes().decode()
    listed = cad_replay.step_list("two_solids.step", text)
    assert listed["ok"] is True and len(listed["solids"]) == 2, listed
    doc = small_document()
    entry = doc["files"][0]
    entry["name"], entry["text"] = "two_solids.step", text
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(text)
    doc["commands"] = [{"op": "import", "id": f"import{i}", "file": entry["id"], "body": f"body{i}", "item": s["item"],
                        "occurrence": s["occurrence"]} for i, s in enumerate(listed["solids"][:imports])]
    whole = run_worker(worker, doc, cache, budget=600)
    for path in cache.iterdir():
        if not path.name.endswith(".slots.json"):
            path.unlink()
    assert len(held(cache)) == 1
    assert run_worker(worker, doc, cache, budget=600) == whole
    assert len(entries(cache)) == 1
    assert any(name.endswith(".whole.json") for name in held(cache)) == (imports == 2)


def refused_document(reason):
    """An import the worker refuses: a box whose vertex lies 0.0011 mm off its edges, past the repair's gap, or a box
    without its top face."""
    name, item = {"invalid": ("box_vertex_off.step", 164), "open": ("box_missing_face.step", None)}[reason]
    text = (ROOT / "tests/simcase/data/cad_step" / name).read_bytes().decode()
    if reason == "invalid":
        assert "20.0005" in text
        text = text.replace("(20.0005,10.0,5.0)", "(20.0011,10.0,5.0)")
    solid = cad_replay.step_list(name, text)["solids"][0]
    assert item in (None, solid["item"])
    doc = small_document()
    entry = doc["files"][0]
    entry["name"], entry["text"] = name, text
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(text)
    doc["commands"][0].update(item=solid["item"], occurrence=solid["occurrence"])
    return doc


def refusals(cache):
    return [path for path in cache.iterdir() if path.name.endswith(".refusal.json")]


@pytest.mark.parametrize("reason", ["invalid", "open"])
def test_a_refused_solid_is_refused_from_the_cache_in_the_same_words(worker, cache, monkeypatch, reason):
    doc = refused_document(reason)
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    fresh = cad_replay.replay(copy.deepcopy(doc))
    assert (fresh["code"], fresh["params"]["reason"]) == ("CAD_IMPORT", reason), fresh
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(cache))
    assert [cad_replay.replay(copy.deepcopy(doc)) for _ in range(2)] == [fresh, fresh]
    [kept] = refusals(cache)
    # the second one came from the kept file: with other words in it, those are the answer
    message, params = json.loads(kept.read_text())
    kept.write_text(json.dumps(["kept " + message, params]))
    assert cad_replay.replay(copy.deepcopy(doc)) == dict(fresh, refused="kept " + message)
    # a file that cannot be read is not used, and is written again
    kept.write_text("[")
    assert cad_replay.replay(copy.deepcopy(doc)) == fresh
    assert json.loads(kept.read_text()) == [message, params]


def test_a_kept_refusal_answers_only_the_import_it_was_made_for(worker, cache):
    """Another text, or a repair that takes an open solid over, asks anew."""
    doc = refused_document("open")
    refused = cad_replay.replay(copy.deepcopy(doc))
    [kept] = refusals(cache)
    other = copy.deepcopy(doc)
    entry = other["files"][0]
    entry["text"] = entry["text"].replace("DATA;", "DATA;\n/* */", 1)
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(entry["text"])
    assert cad_replay.replay(other) == refused and len(refusals(cache)) == 2
    repaired = dict(copy.deepcopy(doc), version=16, studies=[])
    repaired["commands"].append({"op": "repair", "id": "repair4", "body": repaired["commands"][0]["body"], "gap_mm": 0.001,
                                 "short_edge_mm": 0.001, "sliver_mm": 0.001, "patch_holes": True})
    made = cad_replay.replay(repaired)
    assert made.get("path", "").startswith("/commands/1") or made["ok"], made
    assert len(refusals(cache)) == 2


def test_a_refusal_past_the_budget_is_not_kept(worker, cache):
    raw, _ = cad_replay._encoded(refused_document("invalid"))
    env = {**os.environ, "OPENPHYSICS_CAD_STEP_CACHE": str(cache), cad_replay.CACHE_BUDGET_ENV: "0"}
    for path in cache.iterdir():
        path.unlink()
    reply = json.loads(subprocess.run([worker], input=raw, capture_output=True, check=True, env=env, timeout=120).stdout)
    assert reply["params"]["reason"] == "invalid" and refusals(cache) == []


def listed_without_cache(name, text):
    """Studio's listing of ``text`` with no import cache, whatever the test's environment says."""
    was = os.environ.get("OPENPHYSICS_CAD_CACHE")
    os.environ["OPENPHYSICS_CAD_CACHE"] = ""
    try:
        return cad_replay.step_list(name, text)
    finally:
        if was is None:
            del os.environ["OPENPHYSICS_CAD_CACHE"]
        else:
            os.environ["OPENPHYSICS_CAD_CACHE"] = was


def acceptable_document():
    """An import of a box that fails only tests an import may accept (version 16 section 4.9): its 5 mm edge #39 is a
    cubic spline with a bend 1e-5 mm wide at its middle, whose radius of curvature the kernel's check finds too small
    (SmBSplineCurve #13 and #14)."""
    text = (ROOT / "tests/simcase/data/cad_step/box_mm.step").read_bytes().decode()
    edge = "#39=EDGE_CURVE('',#20,#22,#38,.T.);"
    assert edge in text
    step, bend = 1e-4, 1e-5
    points = [(0, 0), (0, 1.25), (0, 2.5 - 3 * step), (0, 2.5 - 2 * step), (bend, 2.5 - step), (-bend, 2.5), (bend, 2.5 + step),
              (0, 2.5 + 2 * step), (0, 2.5 + 3 * step), (0, 3.75), (0, 5)]
    knots = [0] + [0.5 + k * 8e-5 for k in range(-3, 4)] + [1]
    spline = "".join(f"#{9001 + i}=CARTESIAN_POINT('',({x!r},0.0,{float(z)!r}));\n" for i, (x, z) in enumerate(points))
    spline += (f"#9000=B_SPLINE_CURVE_WITH_KNOTS('',3,({','.join(f'#{9001 + i}' for i in range(len(points)))}),.UNSPECIFIED.,.F.,"
               f".F.,(4,1,1,1,1,1,1,1,4),({','.join(repr(float(k)) for k in knots)}),.UNSPECIFIED.);\n")
    text = text.replace(edge, edge.replace("#38", "#9000") + "\n" + spline)
    # listed without the cache: a listing keeps the accept verdict an import reads (test below), and the tests that
    # use this document count the verdicts the import itself keeps
    solid = listed_without_cache("bend.step", text)["solids"][0]
    assert [t["number"] for t in solid["acceptable"]["tests"]] == [13, 14], solid
    doc = small_document()
    entry = doc["files"][0]
    entry["name"], entry["text"] = "bend.step", text
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(text)
    doc["commands"][0].update(item=solid["item"], occurrence=solid["occurrence"])
    return doc


def accepting(doc, repair=None, **keys):
    """``doc`` with ``accept`` on its import (version 16 section 4.9), and ``repair`` on the body after it."""
    doc = dict(copy.deepcopy(doc), version=16, studies=[])
    doc["commands"][0].update(accept="kernel_check", **keys)
    if repair:
        doc["commands"].append({"op": "repair", "id": "repair4", "body": doc["commands"][0]["body"], "gap_mm": repair,
                                "short_edge_mm": 0, "sliver_mm": 0, "patch_holes": False})
    return doc


def verdicts(cache):
    return [path for path in cache.iterdir() if path.name.endswith(".accepted.json")]


#: what may follow the import: nothing, its surfaces read otherwise, a repair, the sampling for the mesh, the export
FOLLOWED = [({}, []), ({"surfaces": "analytic"}, []), ({"repair": 0.01}, []), ({}, ["--plc", "--h-mm=2"]),
            ({}, ["--plc", "--h-mm=2", "--curve-tolerance-mm=0.05", "--edge-points"]), ({}, ["--step-export"])]


@pytest.mark.parametrize("keys, args", FOLLOWED, ids=["replay", "analytic", "repair", "plc", "edge points", "export"])
def test_an_accepted_import_is_the_same_to_the_byte_from_the_cache(worker, cache, monkeypatch, keys, args):
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    raw = json.dumps(accepting(acceptable_document(), **keys)).encode()
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD_STEP")}

    def run(**more):
        return subprocess.run([worker, *args], input=raw, capture_output=True, check=True, env=dict(env, **more), timeout=120).stdout

    fresh = run()
    # the repair takes the accepted solid and refuses it itself, since the bend stays (section 4.9)
    assert json.loads(fresh).get("path") == ("/commands/1" if "repair" in keys else None), fresh[:300]
    first = run(OPENPHYSICS_CAD_STEP_CACHE=str(cache))
    assert len(verdicts(cache)) == 1
    for path in cache.glob("*.plc.json"):  # the whole reply of a --plc request, kept apart: the import is asked again
        path.unlink()
    assert run(OPENPHYSICS_CAD_STEP_CACHE=str(cache)) == first == fresh


def test_an_accepted_import_takes_its_tests_from_the_cache(worker, cache):
    doc = accepting(acceptable_document())
    fresh = cad_replay.replay(copy.deepcopy(doc))
    [kept] = verdicts(cache)
    tests = json.loads(kept.read_text())
    assert fresh["bodies"][0]["accepted"] == tests
    # the next one came from the kept file: with another count in it, that is the answer
    kept.write_text(json.dumps([dict(tests[0], count=99)]))
    assert cad_replay.replay(copy.deepcopy(doc))["bodies"][0]["accepted"] == [dict(tests[0], count=99)]
    # a file that cannot be read, or names no test, is not used and is written again
    for damaged in ("[", "[]", "{}"):
        kept.write_text(damaged)
        assert cad_replay.replay(copy.deepcopy(doc)) == fresh
        assert json.loads(kept.read_text()) == tests


def test_a_kept_accept_answers_only_an_import_that_accepts(worker, cache, monkeypatch):
    doc = acceptable_document()
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    refused = cad_replay.replay(copy.deepcopy(doc))
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(cache))
    assert cad_replay.replay(accepting(doc))["ok"] and len(verdicts(cache)) == 1
    assert cad_replay.replay(copy.deepcopy(doc)) == refused  # without the key
    other = copy.deepcopy(doc)
    entry = other["files"][0]
    entry["text"] = entry["text"].replace("DATA;", "DATA;\n/* */", 1)
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(entry["text"])
    assert cad_replay.replay(accepting(other))["ok"] and len(verdicts(cache)) == 2


def test_a_listing_keeps_the_accept_verdict_the_import_reads(worker, cache, monkeypatch):
    """A listing that judges a solid acceptable keeps its tests where an import under `accept` of that solid looks for
    them, with and without a following repair; the import then answers from them, to the byte as with no cache."""
    doc = acceptable_document()
    plain, repaired = accepting(doc), accepting(doc, repair=0.01)
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    fresh = [cad_replay.replay(copy.deepcopy(d)) for d in (plain, repaired)]
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(cache))
    entry = doc["files"][0]
    solid = cad_replay.step_list(entry["name"], entry["text"])["solids"][0]
    kept = verdicts(cache)
    assert len(kept) == 2  # one for an import alone, one for an import a repair follows
    assert all(json.loads(path.read_text()) == solid["acceptable"]["tests"] for path in kept)
    assert [cad_replay.replay(copy.deepcopy(d)) for d in (plain, repaired)] == fresh
    assert sorted(verdicts(cache)) == sorted(kept)  # the imports found them and kept nothing new
    # they were the answer: with another count in them, that is what the import gives
    for path in kept:
        path.write_text(json.dumps([dict(solid["acceptable"]["tests"][0], count=99)]))
    assert cad_replay.replay(copy.deepcopy(plain))["bodies"][0]["accepted"][0]["count"] == 99


def test_a_listing_s_accept_verdict_answers_only_its_own_text_and_an_import_that_accepts(worker, cache):
    """The verdict's name holds the text, the solid, how it is read and `accept` (with the kernel and the worker's
    sources): another text, or the import without the key, does not read it."""
    doc = acceptable_document()
    entry = doc["files"][0]
    cad_replay.step_list(entry["name"], entry["text"])
    kept = sorted(verdicts(cache))
    assert len(kept) == 2
    for path in kept:
        path.write_text(json.dumps([{"class": "SmBrep", "count": 99, "label": "marker", "number": 0}]))
    # the import without `accept` is refused as before
    assert cad_replay.replay(copy.deepcopy(doc))["params"]["reason"] == "invalid"
    # another text (a comment added) is judged afresh and keeps its own verdict
    other = accepting(doc)
    entry = other["files"][0]
    entry["text"] = entry["text"].replace("DATA;", "DATA;\n/* */", 1)
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(entry["text"])
    reply = cad_replay.replay(other)
    assert [t["number"] for t in reply["bodies"][0]["accepted"]] == [13, 14]
    assert len(verdicts(cache)) == 3


def test_an_accept_past_the_budget_is_not_kept(worker, cache):
    raw = json.dumps(accepting(acceptable_document())).encode()
    for path in cache.iterdir():
        path.unlink()
    env = {**os.environ, "OPENPHYSICS_CAD_STEP_CACHE": str(cache), cad_replay.CACHE_BUDGET_ENV: "0"}
    reply = json.loads(subprocess.run([worker], input=raw, capture_output=True, check=True, env=env, timeout=120).stdout)
    assert reply["bodies"][0]["accepted"] and verdicts(cache) == []


@pytest.mark.parametrize("damage", ["entry gone", "entry cut short", "marker of another entry", "marker not JSON",
                                    "marker naming a path"])
def test_a_damaged_whole_read_is_read_again_with_the_same_reply(worker, cache, damage):
    doc = small_document()
    first = run_worker(worker, doc, cache, budget=600)
    [entry] = [cache / name for name in entries(cache)]
    [marker] = cache.glob("*.whole.json")
    if damage == "entry gone":
        entry.unlink()
    elif damage == "entry cut short":
        entry.write_bytes(entry.read_bytes()[:1000])
    elif damage == "marker of another entry":
        (cache / ("0" * 64)).write_bytes(b"not an import")
        marker.write_text(json.dumps("0" * 64))
        entry.unlink()
    elif damage == "marker not JSON":
        marker.write_bytes(b"{")
    else:
        marker.write_text(json.dumps("../" + entry.name))
    assert run_worker(worker, doc, cache, budget=600) == first


def kernel_key(sha256, **changed):
    """The kernel's name of an import in the cache, as the pinned kernel makes it (step_in/store.rs): the
    SHA-256 of everything the read depends on. ``changed`` replaces some of it."""
    part = dict(format="SCSTEPI2", revision=cad_replay.REVISION, protocol=cad_replay.STEP_PROTOCOL, sha256=sha256,
                selection=None, heal=True, mode="none", rigor="Certified") | changed
    identity = f"openphysics-cad-worker {part['revision']} protocol {part['protocol']}"
    return hashlib.sha256(json.dumps([list(part["format"].encode()), identity, part["sha256"], part["selection"],
                                      part["heal"], part["mode"], part["rigor"]],
                                     separators=(",", ":")).encode()).hexdigest()


@pytest.mark.parametrize("changed", [dict(sha256="0" * 64), dict(revision="0" * 40), dict(protocol=7),
                                     dict(selection=0), dict(heal=False), dict(mode="off"), dict(rigor="Fast"),
                                     dict(format="SCSTEPI1")], ids=lambda c: next(iter(c)))
def test_a_read_made_under_anything_else_is_not_used(worker, cache, changed):
    """The entry's name covers the file's text, the kernel revision, the protocol, the selection, the heal
    preference, the check mode, the rigor and the entry's format. An entry of a read that differs in one of
    them, in the place such a read would leave it, is not used: the file is read again."""
    doc = small_document()
    sha256 = doc["files"][0]["sha256"]
    first = run_worker(worker, doc, cache, budget=600)
    assert entries(cache) == [kernel_key(sha256)]
    other = kernel_key(**(dict(sha256=sha256) | changed))
    assert other != kernel_key(sha256)
    (cache / entries(cache)[0]).rename(cache / other)
    for name in cache.glob("*.json"):              # and no marker or slot index to point the way
        name.unlink()
    assert run_worker(worker, doc, cache, budget=600) == first
    assert sorted(entries(cache)) == sorted([other, kernel_key(sha256)])   # read again, and kept under its own name


def test_a_changed_file_does_not_use_the_whole_read_of_the_old_one(worker, cache):
    doc = small_document()
    run_worker(worker, doc, cache, budget=600)
    before = entries(cache)
    changed = copy.deepcopy(doc)
    entry = changed["files"][0]
    # the same model with a comment more: another text, so another SHA-256
    entry["text"] = entry["text"].replace("DATA;", "DATA;\n/* changed */", 1)
    entry["sha256"], entry["bytes"] = cad_replay.text_digest(entry["text"])
    run_worker(worker, changed, cache, budget=600)
    assert len(entries(cache)) == len(before) + 1
    assert len(list(cache.glob("*.whole.json"))) == 2


def list_solids(worker, text, cache=None):
    env = {k: v for k, v in os.environ.items() if k not in ("OPENPHYSICS_CAD_STEP_CACHE", cad_replay.CACHE_BUDGET_ENV)}
    if cache is not None:
        env.update({"OPENPHYSICS_CAD_STEP_CACHE": str(cache), cad_replay.CACHE_BUDGET_ENV: "600"})
    return subprocess.run([worker, "--step-list"], input=json.dumps(dict(protocol=8, text=text)).encode(),
                          capture_output=True, check=True, env=env, timeout=120).stdout


@pytest.mark.parametrize("make", [small_document, document], ids=["ftc_11", "ctc_05"])
def test_the_first_replay_after_a_listing_uses_the_listings_read(worker, cache, make):
    """CTC-05 also holds a surface model beside its solid, so its listing has warnings and an open item."""
    doc = make()
    text = doc["files"][0]["text"]
    listed = list_solids(worker, text)
    assert json.loads(listed)["ok"] is True
    assert list_solids(worker, text, cache) == listed          # read from the text, and kept
    kept = held(cache)
    assert len(entries(cache)) == 1 and any(name.endswith(".whole.json") for name in kept), kept
    assert list_solids(worker, text, cache) == listed          # taken from the cache
    after = run_worker(worker, doc, cache, budget=600)
    cad_worker.forget_models(cache)
    assert held(cache) == kept                                 # the replay read nothing of its own
    empty = cache / "empty"
    empty.mkdir()
    assert run_worker(worker, doc, empty, budget=600) == after


def judged_text():
    """A box with a vertex 0.0015 mm off, which fails the kernel's check: a listing judges whether it hands it over
    to a `repair` (version 16 section 4.4), and does not."""
    text = (ROOT / "tests/simcase/data/cad_step/box_vertex_off.step").read_text(encoding="utf-8")
    return text.replace("(20.0005,10.0,5.0)", "(20.0015,10.0,5.0)")


def kept_files(cache, ending):
    return [cache / name for name in held(cache) if name.endswith(ending)]


def test_a_later_listing_takes_the_judgments_of_the_first(worker, cache):
    """Version 16 section 4.4: judging a solid for a hand-over repeats the import's repair and checks. A listing
    that finds the read in the cache finds the judgments there too, and gives the same bytes."""
    text = judged_text()
    listed = list_solids(worker, text)
    assert list_solids(worker, text, cache) == listed
    (judged,), kept = kept_files(cache, ".judged.json"), held(cache)
    assert json.loads(listed)["solids"][0]["acceptable"] is None
    assert json.loads(judged.read_text()) == [[None, None]]
    assert list_solids(worker, text, cache) == listed and held(cache) == kept
    # they are what the second listing gives: changed there, they change its answer
    accepted = {"tests": [], "volume_mm3": 1.5, "mesh_volume_mm3": 1.25, "bound_mm3": 0.5}
    judged.write_text(json.dumps([[[["SmBrep::Test #0 Bad Gap"], 0.25], accepted]]))
    solid = json.loads(list_solids(worker, text, cache))["solids"][0]
    assert (solid["hand_over"], solid["checks"], solid["hand_over_gap_mm"]) == ("tolerance", ["SmBrep::Test #0 Bad Gap"], 0.25)
    assert solid["acceptable"] == accepted
    judged.write_text("[[")                                    # damaged: judged again
    assert list_solids(worker, text, cache) == listed
    assert json.loads(judged.read_text()) == [[None, None]]


@pytest.mark.parametrize("first", ["listing", "replay"])
def test_a_listing_the_cache_makes_quick_counts_the_time_the_read_took(worker, cache, first):
    """A listing judges a solid only with three times the time taken left before the server's limit. The read of
    a large file takes seconds the first time and a moment from the cache: a later listing counts the first, else
    it judges what the first had no time for and runs into the limit (NIST CTC-04 and CTC-02 did)."""
    text = judged_text()
    listed = list_solids(worker, text)
    if first == "listing":
        assert list_solids(worker, text, cache) == listed
    else:                                                      # its import is refused, its read kept
        doc = small_document()
        entry = doc["files"][0]
        entry["name"], entry["text"] = "box.step", text
        entry["sha256"], entry["bytes"] = cad_replay.text_digest(text)
        doc["commands"][0]["item"] = json.loads(listed)["solids"][0]["item"]
        reply = cad_replay.replay(doc)
        assert (reply["code"], reply["params"]["reason"]) == ("CAD_IMPORT", "invalid")
    (took,) = kept_files(cache, ".took.json")
    assert 0 < json.loads(took.read_text()) < 60
    for judged in kept_files(cache, ".judged.json"):
        judged.unlink()
    took.write_text("1000.0")                                  # a read as slow as no limit allows: not judged
    late = json.loads(list_solids(worker, text, cache))["solids"][0]
    assert late["acceptable"] is None and not kept_files(cache, ".judged.json")
    took.write_text("0.01")
    assert list_solids(worker, text, cache) == listed and kept_files(cache, ".judged.json")


def test_two_workers_listing_one_file_at_once_leave_whole_entries(worker, cache):
    """Each worker writes an entry under a name of its own and then renames it, so whatever is seen under an
    entry's name, also while both run, is a whole entry: byte for byte the one a worker alone leaves."""
    text = small_document()["files"][0]["text"]
    alone = cache / "alone"
    alone.mkdir()
    listed = list_solids(worker, text, alone)
    whole = {name: (alone / name).read_bytes() for name in held(alone)}
    assert len(whole) == 3, sorted(whole)              # the read, its marker and the slot index
    raw = json.dumps(dict(protocol=8, text=text)).encode()
    seen = 0
    for turn in range(5):
        both = cache / f"both{turn}"
        both.mkdir()
        env = {**os.environ, "OPENPHYSICS_CAD_STEP_CACHE": str(both), cad_replay.CACHE_BUDGET_ENV: "600"}
        jobs = [subprocess.Popen([worker, "--step-list"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env)
                for _ in range(2)]
        for job in jobs:
            job.stdin.write(raw)
        for job in jobs:                               # both start reading only now
            job.stdin.close()
        replies = [None, None]
        while None in replies:
            for name in held(both):
                if name in whole:
                    assert (both / name).read_bytes() == whole[name], name
                    seen += 1
            for k, job in enumerate(jobs):
                if replies[k] is None and job.poll() is not None:
                    replies[k] = job.stdout.read()
        assert [job.returncode for job in jobs] == [0, 0] and replies == [listed, listed]
        assert {name: (both / name).read_bytes() for name in held(both)} == whole
    assert seen


def test_a_cache_directory_nobody_can_write_changes_only_the_time(worker, cache):
    """/proc is a directory in which no user, root included, can make a file."""
    if not Path("/proc/self").is_dir():
        pytest.skip("Needs a directory that root cannot write either (/proc)")
    doc = small_document()
    text = doc["files"][0]["text"]
    assert list_solids(worker, text, "/proc") == list_solids(worker, text)
    assert run_worker(worker, doc, "/proc", budget=600) == run_worker(worker, doc, cache, budget=600)


def test_a_full_disk_changes_only_the_time_and_leaves_nothing_behind(worker, cache):
    """A full disk is a write that fails part way: here at a file size limit of 4 KiB, less than the entry."""
    resource = pytest.importorskip("resource")
    doc = small_document()
    raw, _ = cad_replay._encoded(doc)
    env = {**os.environ, "OPENPHYSICS_CAD_STEP_CACHE": str(cache), cad_replay.CACHE_BUDGET_ENV: "600"}

    def full():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (4096, 4096))

    out = subprocess.run([worker], input=raw, capture_output=True, check=True, env=env, timeout=120, preexec_fn=full).stdout
    assert entries(cache) == [] and not any(name.endswith(".tmp") for name in held(cache)), held(cache)
    # what little was written (a marker without its entry) does not mislead the next request
    assert run_worker(worker, doc, cache, budget=600) == json.loads(out)
    assert len(entries(cache)) == 1


def test_an_iges_listing_keeps_its_read_only_within_its_budget(worker, cache):
    """--iges-list reads the file's translation as --step-list reads a STEP file: what it read reaches the
    cache only when the request ended within its budget (here 0, then a budget it meets)."""
    import cad_iges_cards
    text = cad_iges_cards.box()[0]

    def listed(budget):
        env = {k: v for k, v in os.environ.items() if k != cad_replay.CACHE_BUDGET_ENV}
        env.update(OPENPHYSICS_CAD_STEP_CACHE=str(cache), **{cad_replay.CACHE_BUDGET_ENV: str(budget)})
        done = subprocess.run([worker, "--iges-list"], input=json.dumps(dict(protocol=8, text=text)).encode(),
                              capture_output=True, check=True, env=env, timeout=120)
        reply = json.loads(done.stdout)
        assert reply["ok"] is True, reply
        return reply

    listed(0)
    assert held(cache) == []
    listed(600)
    kept = held(cache)
    assert any(name.endswith(".slots.json") for name in kept), kept
    assert not any(name.endswith(".tmp") for name in kept), kept
