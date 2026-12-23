# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 16 section 4.9 (draft) through Studio: an import written with ``"accept": "kernel_check"`` by Studio's
own writer replays, runs and gives a server record. A record with ``accepted_bodies`` is read, worded, saved and
opened again unchanged, and its malformed variants are refused.

box_mm.step passes every kernel test, so the server writes no ``accepted_bodies`` for it ("on a solid that passes
every test the key is allowed and changes nothing"). The list is then appended by hand, as the last key, the way a
run of an accepted solid writes it. A record the server writes with the list itself waits for the worker that
accepts such solids. The tests need the CAD worker and the compiled mesher; without them they are skipped, not
passed.
"""
import copy
import json
import subprocess
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_heat, cad_replay

HERE = Path(__file__).parent
STATIC = Path(cad_replay.__file__).parent / "static"
GAP = {"class": "SmBrep", "number": 0, "label": "Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol", "count": 2}


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def node(script):
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


@pytest.fixture(scope="module")
def made():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    text = (HERE / "data" / "cad_step" / "box_mm.step").read_text()
    listed = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                       capture_output=True, timeout=600, check=True).stdout)
    solid = listed["solids"][0]
    # Studio's writer: a v16 document, then addImport with the solid accepted (workspace-cad-features.mjs)
    blank = node(f"""import {{blankCadDocument}} from {json.dumps((STATIC / 'workspace-cad-document.mjs').as_uri())};
      import {{addImport}} from {json.dumps((STATIC / 'workspace-cad-features.mjs').as_uri())};
      const doc = blankCadDocument('Accepted', 'mm');
      const made = addImport(doc, {{name: 'box.step', text: {json.dumps(text)},
        solids: [{{item: {solid['item']}, occurrence: {json.dumps(solid['occurrence'])}, name: 'Box', accept: 'kernel_check'}}]}});
      console.log(JSON.stringify(made));""")
    doc = blank["doc"]
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    refs = [f["reference"] for f in reply["bodies"][0]["face_table"] if f["reference"]][:2]
    body = blank["bodies"][0]
    doc = dict(doc, next_id=doc["next_id"] + 5,
               materials=[{"id": "mat90", "name": "Steel", "thermal_conductivity": 50}],
               bodies=[{"body": body, "material": "mat90"}],
               conditions=[{"id": "bc91", "kind": "fixed_temperature", "kelvin": 300, "faces": [refs[0]], "unresolved": []},
                           {"id": "bc92", "kind": "fixed_temperature", "kelvin": 400, "faces": [refs[1]], "unresolved": []}])
    record = cad_heat.run(doc, h_mm=3, jobs=Jobs())
    assert "record" in record, record
    return {"doc": doc, "body": body, "record": record["record"], "command": doc["commands"][0]}


def test_studio_writes_the_key_after_surfaces_and_before_name_and_the_run_keeps_it(made):
    assert list(made["command"]) == ["op", "id", "file", "body", "item", "occurrence", "surfaces", "accept", "name"]
    assert made["command"]["accept"] == "kernel_check"
    record = made["record"]
    assert record["document"]["commands"][0]["accept"] == "kernel_check"
    # a solid that passes every test: the key changes nothing, and the record has no list
    assert "accepted_bodies" not in record


def test_a_record_with_accepted_bodies_is_read_worded_saved_and_opened_unchanged(made, tmp_path):
    good = dict(made["record"], accepted_bodies=[{"body": made["body"], "tests": [GAP]}])
    broken = {}
    b = copy.deepcopy(good); b["accepted_bodies"][0]["tests"][0]["count"] = 0; broken["count 0"] = b
    b = copy.deepcopy(good); b["accepted_bodies"][0]["body"] = "body99"; broken["unknown body"] = b
    b = copy.deepcopy(good); del b["document"]["commands"][0]["accept"]; broken["import without the key"] = b
    b = copy.deepcopy(good); b["accepted_bodies"] = []; broken["empty"] = b
    # the list anywhere but last
    items = list(good.items()); items.insert(2, items.pop()); broken["not last"] = dict(items)
    source = tmp_path / "records.json"
    source.write_text(json.dumps({"good": good, "broken": broken}))
    got = node(f"""import * as R from {json.dumps((STATIC / 'workspace-cad-heat-record.mjs').as_uri())};
      import * as S from {json.dumps((STATIC / 'workspace-model3d-session.mjs').as_uri())};
      import * as A from {json.dumps((STATIC / 'workspace-cad-accept.mjs').as_uri())};
      import {{readFileSync}} from 'node:fs';
      const x = JSON.parse(readFileSync({json.dumps(str(source))}, 'utf8'));
      const text = S.writeModel3dSession(x.good.document, null, [x.good]);
      const back = S.readModel3dSession(JSON.parse(text));
      const again = S.writeModel3dSession(back.document, null, back.runs);
      console.log(JSON.stringify({{good: R.isCadHeatRecord(x.good),
        broken: Object.fromEntries(Object.entries(x.broken).map(([k, r]) => [k, R.isCadHeatRecord(r)])),
        same: JSON.stringify(back.runs[0]) === JSON.stringify(x.good), again: again === text,
        last: Object.keys(back.runs[0]).at(-1), warning: A.acceptedWarning(back.runs[0])}}));""")
    assert got["good"] is True
    assert got["broken"] == {k: False for k in broken}
    assert got["same"] and got["again"] and got["last"] == "accepted_bodies"
    assert got["warning"]["en"].startswith("Imported despite the kernel's strict check: this body was used as read. "
                                           f"{made['body']}: an edge does not quite reach its first corner (2 places).")
