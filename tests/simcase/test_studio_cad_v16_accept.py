# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The import key `accept` of CAD document version 16 (cad_document_v16.md section 4.9) and the listing's
`acceptable`, on hand-made files.

``box_mm.step`` (a 20 x 10 x 5 mm box) passes every test of the kernel's check, so the listing gives it
`"acceptable": null` and `accept` on its import changes nothing. ``box_vertex_off.step`` with its vertex #29 moved
0.2 mm off the three lines that end there fails tests no import may accept (SmBrep #61 and #82), so it is refused
`invalid` with the key as without it, and so is the box with its top plane lifted 0.003 mm (SmBrep #59 and #82)
when a `repair` follows the import. A solid that fails only the section's tests is not among these files: the
solids measured for the section are third-party files kept outside the repository. The record's
`accepted_bodies` is checked on a replay reply made by hand. The tests need the CAD worker; without it they are
skipped, not passed.
"""
import json
import re
import subprocess
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_assembly, cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"
BOX = (DATA / "box_mm.step").read_text()
VERTEX = "#29=CARTESIAN_POINT('',(20.0005,10.0,5.0));"


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def vertex_moved(x):
    base = (DATA / "box_vertex_off.step").read_text()
    text = base.replace(VERTEX, f"#29=CARTESIAN_POINT('',({x},10.0,5.0));")
    assert text != base
    return text


def listed(worker, text):
    raw = json.dumps({"protocol": 8, "text": text}).encode()
    done = subprocess.run([worker, "--step-list"], input=raw, capture_output=True, timeout=600, check=True)
    reply = json.loads(done.stdout)
    assert reply["ok"], reply
    return reply["solids"][0]


def document(worker, text, accept=None, repair=None):
    """A version 16 document importing the file's first solid as body3, with `accept` on the import when given, and
    `repair` on the body after it when given."""
    solid = listed(worker, text)
    sha256, size = cad_replay.text_digest(text)
    doc = {"format": "openphysics-cad", "version": 9, "name": "Accept", "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
           "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                           "item": solid["item"], "occurrence": solid["occurrence"]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    if accept is not None:
        doc["commands"][0]["accept"] = accept
    if repair is not None:
        doc["commands"].append(dict({"op": "repair", "id": "repair4", "body": "body3"}, **repair))
        doc["next_id"] = max(doc["next_id"], 5)
    return doc


def lifted_plane(text, d):
    """box_mm.step with its top face's plane lifted by `d` mm along z, its edges and vertices kept."""
    top = re.search(r"#(\d+)=ADVANCED_FACE\('z1',\([^)]*\),#(\d+),", text)
    plane = re.search(rf"#{top.group(2)}=PLANE\('[^']*',#(\d+)\);", text).group(1)
    point = re.search(rf"#{plane}=AXIS2_PLACEMENT_3D\('[^']*',#(\d+),", text).group(1)
    m = re.search(rf"#{point}=CARTESIAN_POINT\('([^']*)',\(([^)]*)\)\);", text)
    x, y, z = map(float, m.group(2).split(","))
    return text.replace(m.group(0), f"#{point}=CARTESIAN_POINT('{m.group(1)}',({x!r},{y!r},{z + d!r}));")


def test_a_solid_that_passes_the_kernel_check_is_not_listed_acceptable(worker):
    solid = listed(worker, BOX)
    assert (solid["closed"], solid["measure_reliable"]) == (True, True)
    assert "acceptable" in solid and solid["acceptable"] is None


def test_accept_on_a_valid_solid_changes_nothing(worker):
    plain = cad_replay.replay(document(worker, BOX))
    accepted = cad_replay.replay(document(worker, BOX, "kernel_check"))
    assert plain.get("ok", True) is not False and "bodies" in plain, plain
    (body,) = accepted["bodies"]
    assert "accepted" not in body
    assert body["measure"] == plain["bodies"][0]["measure"]
    assert body["face_table"] == plain["bodies"][0]["face_table"]


def test_any_other_accept_value_is_refused_by_the_schema(worker):
    reply = cad_replay.replay(document(worker, BOX, "anything"))
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_SCHEMA", "/commands/0/accept"), reply


def test_a_solid_failing_a_test_outside_the_list_is_refused_with_the_key_as_without(worker):
    text = vertex_moved("20.2")
    solid = listed(worker, text)
    assert (solid["closed"], solid["measure_reliable"], solid["acceptable"]) == (True, False, None)
    plain = cad_replay.replay(document(worker, text))
    accepted = cad_replay.replay(document(worker, text, "kernel_check"))
    assert (plain["ok"], plain["code"], plain["params"]["reason"]) == (False, "CAD_IMPORT", "invalid"), plain
    assert "SmBrep::Test #82" in plain["params"]["message"]
    assert accepted == plain


def test_a_solid_no_import_may_accept_is_refused_with_the_key_before_a_repair_as_without_it(worker):
    """The lifted box fails SmBrep's tolerance tests (#59, #82), which section 4.9 does not list: with a `repair`
    after the import, the key changes nothing, so the reply is the import's own refusal either way (section 4.4)."""
    text = lifted_plane(BOX, 0.003)
    assert listed(worker, text)["acceptable"] is None
    plain = cad_replay.replay(document(worker, text, repair={"gap_mm": 0.01}))
    accepted = cad_replay.replay(document(worker, text, "kernel_check", {"gap_mm": 0.01}))
    assert (plain["ok"], plain["code"], plain["path"], plain["params"]["reason"]) == (False, "CAD_IMPORT", "/commands/0", "invalid")
    assert accepted == plain


GAP = {"class": "SmBrep", "number": 0, "label": "Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol", "count": 2}


def test_a_record_names_each_accepted_body_last_and_a_record_without_one_is_unchanged():
    """Section 4.9 "Every result says so": the record's `accepted_bodies` lists each body the replay accepted, named
    as the reply names it (the qualified `<instance>:<body>` in an assembly), and is the record's last key; a run
    that accepted no body leaves the record as it was."""
    solid = {"bodies": [{"id": "left:body3", "accepted": [GAP]}, {"id": "right:body3", "accepted": [GAP]},
                        {"id": "left:body5", "measure": {}}]}
    accepted = cad_assembly.accepted_bodies(solid)
    assert accepted == [{"body": "left:body3", "tests": [GAP]}, {"body": "right:body3", "tests": [GAP]}]
    record = {"result": "cad-steady-heat-v4", "document": {}, "measured": {"elapsed_s": 1.0}}
    out = cad_assembly.with_accepted(record, accepted)
    assert list(out) == ["result", "document", "measured", "accepted_bodies"] and out["accepted_bodies"] == accepted
    assert cad_assembly.with_accepted(record, cad_assembly.accepted_bodies({"bodies": [{"id": "body3"}]})) is record
