# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An assembly made by Studio's addCadFile (cad_document_v16.md section 27) solves its steady heat like any assembly.

A part importing box_mm.step (20 x 10 x 5 mm) is made an assembly by makeCadAssembly, and the same file is added again:
its second instance is set beside the first along x by 1.1 times the width, 22 mm, so the two boxes stand 2 mm apart and
touch nowhere. The first box held at 400 K and 300 K on its two ends conducts k A dT / L = 10 x 50e-6 x 100 / 0.02 = 2.5 W
(a linear field, which the elements hold exactly); the second, held at 350 K on one end only, stays at 350 K.

Needs the CAD worker, the compiled mesher and Node.
"""
import copy
import json
import subprocess
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_heat, cad_replay, cad_sweep

STATIC = Path(cad_heat.__file__).parent / "static"
BOX = Path(__file__).parent / "data" / "cad_step" / "box_mm.step"

ADD = """
import fs from 'node:fs';
const [base, file] = process.argv.slice(-2);
const A = await import(base + 'workspace-cad-assembly.mjs'), F = await import(base + 'workspace-cad-assembly-files.mjs');
const {part, name, text, listing} = JSON.parse(fs.readFileSync(file, 'utf8'));
const whole = A.makeCadAssembly(part);
const out = F.addCadFile(whole, {name, text, listing: {...listing, tree: null}, solids: [{item: listing.solids[0].item, occurrence: listing.solids[0].occurrence}]});
console.log(JSON.stringify({doc: out.doc, notice: out.notice, instances: out.instances}));
"""


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture(scope="module")
def added(tmp_path_factory):
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    text = BOX.read_text(encoding="utf-8")
    listing = cad_replay.step_list(BOX.name, text)
    solid = listing["solids"][0]
    sha, size = cad_replay.text_digest(text)
    part = {"format": "openphysics-cad", "version": 16, "name": "Box", "unit": "mm", "next_id": 10,
            "files": [{"id": "file1", "name": BOX.name, "sha256": sha, "bytes": size, "text": text}], "workplanes": [],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
                          "occurrence": solid["occurrence"], "surfaces": "analytic"}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    source = tmp_path_factory.mktemp("add") / "in.json"
    source.write_text(json.dumps({"part": part, "name": BOX.name, "text": text, "listing": listing}))
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", ADD, STATIC.as_uri() + "/", str(source)],
                              capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.fail("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_the_added_box_stands_beside_and_both_solve(added):
    doc, notice = added["doc"], added["notice"]
    first, second = doc["instances"]
    assert second["part"] == first["part"], "the same part definition"
    assert second["placement"]["translation"] == pytest.approx([22.0, 0.0, 0.0])
    assert [b["distance"] for b in notice["beside"]] == pytest.approx([22.0])
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    table = {b["id"]: b["face_table"] for b in reply["bodies"]}
    ids = [f"{first['id']}:body3", f"{second['id']}:body3"]
    assert sorted(table) == sorted(ids)

    def end(body, x):
        (ref,) = [f["reference"] for f in table[body] if f["surface"] == "plane" and abs(f["centroid_mm"][0] - x) < 1e-6]
        return ref

    doc = copy.deepcopy(doc)
    doc["materials"] = [{"id": "mat90", "name": "Ten", "thermal_conductivity": 10.0}]
    doc["bodies"] = [{"body": doc["parts"][0]["id"] + ":body3", "material": "mat90"}]
    doc["conditions"] = [
        {"id": "bc91", "kind": "fixed_temperature", "kelvin": 400.0, "faces": [end(ids[0], 0.0)], "unresolved": []},
        {"id": "bc92", "kind": "fixed_temperature", "kelvin": 300.0, "faces": [end(ids[0], 20.0)], "unresolved": []},
        {"id": "bc93", "kind": "fixed_temperature", "kelvin": 350.0, "faces": [end(ids[1], 22.0)], "unresolved": []}]
    doc["next_id"] = max(doc["next_id"], 100)
    out = cad_heat.run(doc, 2.5, jobs=Jobs())
    assert out["ok"], out
    s = dict(cad_sweep.record_summary(out["record"]))
    assert s["conditions_w/bc91"] == pytest.approx(-2.5, rel=1e-6)
    assert s["conditions_w/bc92"] == pytest.approx(2.5, rel=1e-6)
    assert s["conditions_w/bc93"] == pytest.approx(0.0, abs=1e-9)
    assert s[f"bodies/{ids[1]}/minimum_k"] == pytest.approx(350.0, abs=1e-6)
    assert s[f"bodies/{ids[1]}/maximum_k"] == pytest.approx(350.0, abs=1e-6)
    assert out["record"]["field"]["region_names"] == ids
