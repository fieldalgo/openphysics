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
import json
import os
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
    return where


def document():
    doc = copy.deepcopy(FIXTURE)
    entry = doc["files"][0]
    entry["text"] = (ROOT / entry.pop("path")).read_bytes().decode()
    doc["commands"] = [{"op": "import", "id": "import2", "file": entry["id"], "body": "body3", "item": ITEM,
                        "occurrence": [0]}]
    doc["next_id"] = 4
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
    doc = document()
    first = run_worker(worker, doc, cache, budget=600)
    kept = held(cache)
    assert len(entries(cache)) == 1 and any(name.endswith(".whole.json") for name in kept), kept
    # read from that entry: a second read of the text would have kept an entry of its own
    assert run_worker(worker, doc, cache, budget=600) == first
    assert held(cache) == kept


@pytest.mark.parametrize("damage", ["entry gone", "entry cut short", "marker of another entry", "marker not JSON",
                                    "marker naming a path"])
def test_a_damaged_whole_read_is_read_again_with_the_same_reply(worker, cache, damage):
    doc = document()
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


def test_a_changed_file_does_not_use_the_whole_read_of_the_old_one(worker, cache):
    doc = document()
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
