# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The defeature's result cache (tools/studio_cad/defeature.rs, `cached` and `keep`).

A defeature's result is kept in the server's import cache under the key of the document up to it
(document.rs, `read_keyed`), and a later replay of a document that agrees up to that command takes the
result instead of searching and removing again. No reply depends on it: each reply here is the same with
no cache, with an empty one and with one that holds the result, including the commands after the
defeature, a document changed before it, and one with an import whose refusal is kept beside it (step.rs,
`refused_once`).

The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
import os
from pathlib import Path

import pytest
import cad_worker
from test_studio_cad_defeature import plate

from simcase.studio import cad_replay


@pytest.fixture(scope="module")
def built():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    return plate()


def defeatured(doc, n, *after, **keys):
    doc = copy.deepcopy(doc)
    doc["commands"].append({"op": "defeature", "id": f"defeature{n}", "body": "body3", **keys})
    doc["commands"] += list(after)
    doc["next_id"] = n + 40
    return doc


def replies(doc, cache, monkeypatch, **options):
    """The replay of `doc` with no cache, then twice with the cache directory `cache` (the result kept,
    then taken)."""
    out = []
    for where in ("", str(cache), str(cache)):
        monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", where)
        cad_worker.forget_models(cache)                                 # else the last replay would draw the kept model
        out.append(json.dumps(cad_replay.replay(doc, **options), sort_keys=True))
    return out


def entries(cache):
    return sorted(p.name for p in Path(cache).glob("defeature-*.bin"))


def test_a_kept_result_gives_the_same_reply(built, tmp_path, monkeypatch):
    doc, n = built
    first, kept, taken = replies(defeatured(doc, n, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5), tmp_path, monkeypatch)
    assert json.loads(first)["ok"], first
    assert len(entries(tmp_path)) == 1
    assert first == kept == taken


def test_the_commands_after_the_defeature_replay_on_the_kept_body(built, tmp_path, monkeypatch):
    doc, n = built
    enclosure = {"op": "enclosure", "id": f"enclosure{n + 30}", "body": f"body{n + 31}", "around": "all", "shape": "box", "margin": 5}
    doc = defeatured(doc, n, enclosure, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5)
    first, kept, taken = replies(doc, tmp_path, monkeypatch)
    assert len(json.loads(first)["bodies"]) == 2, first
    assert first == kept == taken
    plc = replies(doc, tmp_path, monkeypatch, for_mesh=True, h_mm=10.0)
    assert json.loads(plc[0])["ok"], plc[0]
    assert plc[0] == plc[1] == plc[2]


def test_a_document_changed_before_the_defeature_is_not_given_the_kept_result(built, tmp_path, monkeypatch):
    doc, n = built
    sizes = dict(holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5)
    replies(defeatured(doc, n, **sizes), tmp_path, monkeypatch)
    # the 3 mm hole made 3.5 mm: the same defeature finds another hole
    changed = copy.deepcopy(doc)
    hole = next(c for c in changed["commands"] if c["op"] == "hole" and c["diameter"] == 3)
    hole["diameter"] = 3.5
    first, kept, taken = replies(defeatured(changed, n, **sizes), tmp_path, monkeypatch)
    assert first == kept == taken
    assert len(entries(tmp_path)) == 2
    (done,) = json.loads(first)["bodies"][0]["defeatures"]
    holes = [g["size_mm"] for g in done["groups"] if g["kind"] == "hole"]
    assert any(abs(d - 3.5) < 1e-9 for d in holes) and not any(abs(d - 3) < 1e-9 for d in holes), holes


@pytest.mark.parametrize("order", [("defeature", "vertex"), ("vertex", "defeature"), ("defeature", "vertex", "open"),
                                   ("defeature", "open", "vertex"), ("defeature", "vertex", "too small")])
def test_a_refused_import_is_the_same_answer_beside_a_kept_defeature(built, tmp_path, monkeypatch, order):
    """The first command refused is the answer, whichever of the results before and after it are kept: a box with a
    vertex 0.0011 mm off its edges (`invalid`), one without its top face (`open`), and a defeature refused itself."""
    data = Path(__file__).parent / "data" / "cad_step"
    texts = {"vertex": (data / "box_vertex_off.step").read_bytes().decode().replace("(20.0005,10.0,5.0)", "(20.0011,10.0,5.0)"),
             "open": (data / "box_missing_face.step").read_bytes().decode()}
    doc, n = built
    doc = copy.deepcopy(doc)
    doc["next_id"] = n + 40
    for k, step in enumerate(order):
        if step in texts:
            solid = cad_replay.step_list(f"{step}.step", texts[step])["solids"][0]
            sha256, size = cad_replay.text_digest(texts[step])
            doc["files"].append({"id": f"file{n + k}", "name": f"{step}.step", "sha256": sha256, "bytes": size, "text": texts[step]})
            doc["commands"].append({"op": "import", "id": f"import{n + k + 10}", "file": f"file{n + k}", "body": f"body{n + k + 20}",
                                    "item": solid["item"], "occurrence": solid["occurrence"]})
        else:
            sizes = dict(holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5) if step == "defeature" else dict(holes_mm=1e-3)
            doc["commands"].append({"op": "defeature", "id": f"defeature{n + k + 30}", "body": "body3", **sizes})
    first, kept, taken = replies(doc, tmp_path, monkeypatch)
    reply = json.loads(first)
    refused = next(k for k, step in enumerate(order) if step in texts)
    assert (reply["code"], reply["path"]) == ("CAD_IMPORT", f"/commands/{len(doc['commands']) - len(order) + refused}"), reply
    assert reply["params"]["reason"] == {"vertex": "invalid", "open": "open"}[order[refused]]
    assert first == kept == taken
    assert len(list(tmp_path.glob("*.refusal.json"))) == 1
    assert len(entries(tmp_path)) == (order[0] == "defeature")


def test_a_kept_result_counts_in_the_cache_limit_and_goes_in_its_turn(built, tmp_path, monkeypatch):
    """The cache holds 1 GiB (step.rs, `CACHE_BYTES`): with an older kept defeature of that size in it (a sparse file,
    which takes no disk), the next request that writes to the cache removes that one and keeps its own."""
    doc, n = built
    old = tmp_path / f"defeature-{'0' * 64}.bin"
    with open(old, "wb") as f:
        f.truncate(1 << 30)
    os.utime(old, (1000, 1000))
    other = tmp_path / "defeature-notes.txt"
    other.write_text("not the cache's")
    os.utime(other, (1000, 1000))
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path))
    assert cad_replay.replay(defeatured(doc, n, holes_mm=4, fillets_mm=1.5, chamfers_mm=1.5))["ok"]
    assert not old.exists() and other.exists()
    assert len(entries(tmp_path)) == 1
