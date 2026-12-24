# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A region's contacts give the same bytes on every replay of the same document (cad_document_v16.md
section 6.3).

The contacts of an enclosure or a cavity with the bodies it was made from come from the construction
(tools/studio_cad/plc.rs, `construction`), and the kernel's answers depend on what it was asked before in
the same process. What a customer relies on is that the same document gives the same reply: from a fresh
worker each time, with the import cache on (cold and warm) or off, and after the worker has replayed other
documents into the same cache. The documents are an imported STEP box inside a box enclosure, an imported
box inside a sphere enclosure, and a cavity. The tests need the pinned CAD worker; without it they are
skipped, not passed.
"""
import hashlib
import json
import os
import subprocess
from pathlib import Path

import pytest
import cad_worker
import cad_enclosure_docs as E

from simcase.studio import cad_replay

HERE = Path(__file__).parent
BOX = (HERE / "data" / "cad_step" / "stage8" / "s8_box_closed.step").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def worker():
    found = cad_worker.worker_path()
    if not found:
        pytest.skip("Pinned CAD worker required")
    return found


def run(worker, doc, cache=None, args=()):
    """The worker's raw reply to `doc`, its import cache at `cache` (none when `None`)."""
    env = {k: v for k, v in os.environ.items() if k not in ("OPENPHYSICS_CAD_STEP_CACHE", cad_replay.CACHE_BUDGET_ENV)}
    if cache is not None:
        env["OPENPHYSICS_CAD_STEP_CACHE"] = str(cache)
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    job = subprocess.run([worker, *args], input=raw, capture_output=True, check=True, env=env, timeout=120)
    assert json.loads(job.stdout)["ok"] is True, job.stdout[:400]
    return job.stdout


def imported(worker, region):
    listed = cad_replay.step_list("box.step", BOX)
    assert listed["ok"], listed
    item = next(s["item"] for s in listed["solids"] if s["closed"])
    doc = {"format": "openphysics-cad", "version": 16, "name": "Region contacts", "unit": "mm", "next_id": 10,
           "files": [{"id": "file1", "name": "box.step", "sha256": hashlib.sha256(BOX.encode()).hexdigest(),
                      "bytes": len(BOX.encode()), "text": BOX}], "workplanes": [],
           "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": item,
                         "occurrence": [0]},
                        dict({"op": "enclosure", "id": "enclosure4", "body": "body5", "around": "all"}, **region)],
           "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    return doc


def cavity():
    """A 20 mm box less the centred 10 mm cube, by a boolean (the cube consumed): one body with a void."""
    hollow = E.doc([E.rect("s1", "XY", 0, 0, 20, 20, "A"), E.ext("e2", "s1", "body3", "new", 20),
                    E.rect("s4", "wp10", 5, 5, 15, 15, "B"), E.ext("e5", "s4", "body6", "new", 10),
                    {"op": "boolean", "id": "b9", "body": "body3", "operation": "cut", "tools": ["body6"]}], [E.wp(10, 5)])
    upgraded = cad_replay.upgrade(hollow)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    doc["commands"].append({"op": "cavity", "id": "cavity50", "body": "body51", "from": "body3"})
    doc["next_id"] = 60
    return doc


@pytest.mark.parametrize("which", ["box enclosure", "sphere enclosure", "cavity"])
def test_a_region_document_gives_the_same_bytes_every_time(worker, which, tmp_path):
    if which == "cavity":
        doc, other = cavity(), imported(worker, {"shape": "box", "margin": 2})
    else:
        region = {"shape": "box", "margin": 2} if which == "box enclosure" else {"shape": "sphere", "margin": 1}
        doc, other = imported(worker, region), cavity()
    cache = tmp_path / "cache"
    cache.mkdir()
    first = run(worker, doc)
    assert run(worker, doc) == first                     # a fresh worker again
    assert run(worker, doc, cache) == first              # the cache cold
    assert run(worker, doc, cache) == first              # its kept model
    cad_worker.forget_models(cache)
    assert run(worker, doc, cache) == first              # the cache warm, the model made again
    run(worker, other, cache)                            # other documents replayed into the same cache
    assert run(worker, doc, cache) == first
    assert run(worker, doc, cache, ["--plc", "--h-mm=2"]) == run(worker, doc, None, ["--plc", "--h-mm=2"])
