# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker's half of the stage 10 STEP assembly cases (tests/simcase/cad_stage10_assembly_cases.json).

Each case runs listing -> document -> replay -> the case's expected values: the worker lists the file's `tree`
(cad_document_v16.md section 4.2.1), the test helper cad_stage10_assembly_doc builds the document of section 4.2.2
from it (Studio builds it in its own code), the worker replays it, and the placed boxes and the tree are compared
with the construction's own transforms, within section 12's tolerances (translations and boxes to 1e-9 of the model
size, the diagonal of the placed bounding box; rotation entries to 1e-12).

What the worker confirms here, by case:

- IA13, IA14, IA16: the tree (paths, products, usages, rotations, translations, determinants, column lengths) and
  every placed box; IA13's three part definitions, 16 instances, depth 4 and repeated names; IA14's three imports in
  one part definition; IA16's inch document, its boxes in mm.
- IA15: three part definitions (identical geometry stays two products, one product under two parents stays one)
  and four instances, replayed.
- IA3 (a and b) and IA4: the tree's determinant and column lengths with no placement, the unplaced import of the
  mirrored or scaled occurrence refused `CAD_IMPORT` `placement` with `{"occurrence", "determinant", "scale"}`
  (section 4.2.3), and the same solid imported placed into a part document as before.
- IA17: an instance's `source` of 32 entries accepted and of 33 refused by the worker's reader.
- IA18-IA20: the replacing file's listing gives the new placements, and a document holding the placements the
  rules keep (IA20's moved instance and its instance without a fixed constraint) replays to them.
- IA21: in an inch document, the old file's placements divided once by 25.4 are the case's old placements, and the
  replacing file's placements with block_1 kept replay to their boxes.
- Every fixture of cad_assembly_step_expected.json (the generated replacing file after its SHA-256): its tree is the
  construction's listing, within the tolerances above.

What stays Studio's, and is not exercised here: the refusal of IA3 and IA4 before the document is built
(section 4.2.2), which instances take a replacing file's placements and the notice's names (IA18-IA20,
section 4.3, IA21's unit change and which instance it finds moved), and the conversion of the listing's mm to the
document unit (IA16: the translation 76.19999999999999
mm divided by 25.4 gives 2.9999999999999996 in; it is not rounded, the coordinator's decision, so that it places the
solid where the worker does and compares alike on replacement). The tests need the pinned CAD worker; without it
they are skipped, not passed.
"""
import copy
import hashlib
import importlib.util
import json
import math
import os
import subprocess
from pathlib import Path

import pytest

import cad_stage10_assembly_doc as A

from simcase.studio import cad_replay

HERE = Path(__file__).parent
STEP = HERE / "data" / "cad_step"
CASES = {c["id"]: c for c in json.loads((HERE / "cad_stage10_assembly_cases.json").read_text(encoding="utf-8"))["cases"]}


@pytest.fixture(autouse=True)
def worker(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))


def listed(path, text=None):
    text = text if text is not None else (STEP / path).read_text(encoding="utf-8")
    listing = cad_replay.step_list(Path(path).name, text)
    assert listing["ok"], listing
    return text, listing


def model_size(occurrences):
    boxes = [b for o in occurrences for b in o["placed_bbox_mm"]]
    lo = [min(b[k] for b in boxes) for k in range(3)]
    hi = [max(b[k + 3] for b in boxes) for k in range(3)]
    return math.dist(lo, hi)


def assert_tree(tree, occurrences):
    size = model_size(occurrences)
    found = {tuple(o["occurrence"]): o for o in tree["occurrences"]}
    assert sorted(found) == sorted(tuple(e["path"]) for e in occurrences)
    for e in occurrences:
        o = found[tuple(e["path"])]
        assert (tree["products"][o["product"]]["name"], o["name"], o["root"]) == (e["product"], e["usage"], e["root"])
        assert o["determinant"] == pytest.approx(e["determinant"], abs=1e-12)
        assert o["scale"] == pytest.approx(e["column_lengths"], abs=1e-12)
        if e["determinant"] != pytest.approx(1.0, abs=1e-9) or e["column_lengths"] != pytest.approx([1.0] * 3, abs=1e-9):
            assert o["placement"] is None, o
            continue
        rotation = A.rotation_matrix(o["placement"])
        for row, want in zip(rotation, e["rotation_matrix"]):
            assert row == pytest.approx(want, abs=1e-12), e["path"]
        assert o["placement"].get("translation", [0.0, 0.0, 0.0]) == pytest.approx(e["translation_mm"], abs=1e-9 * size)


def replayed_boxes(doc):
    reply = cad_replay.replay(doc)
    assert reply["ok"], {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return [b["measure"]["bbox"]["min"] + b["measure"]["bbox"]["max"] for b in reply["bodies"]]


def assert_placed(doc, occurrences):
    """The replayed bodies, instance by instance in the document's order, against each occurrence's boxes."""
    by_path = {tuple(e["path"]): e for e in occurrences}
    want = [b for i in doc["instances"] for b in by_path[tuple(i["source"]["occurrence"])]["placed_bbox_mm"]]
    got = replayed_boxes(doc)
    assert len(got) == len(want)
    size = model_size(occurrences)
    for g, w in zip(got, want):
        assert g == pytest.approx(w, abs=1e-9 * size)


@pytest.mark.parametrize("case", ["IA13", "IA14"])
def test_the_tree_and_the_placed_boxes(case):
    c = CASES[case]
    text, listing = listed(c["file"])
    occurrences = c["expect"]["occurrences"]
    assert_tree(listing["tree"], occurrences)
    doc = A.build(Path(c["file"]).name, text, listing)
    assert [p["name"] for p in doc["parts"]] == c["expect"]["part_definitions"]
    assert len(doc["instances"]) == c["expect"]["instances"]
    assert_placed(doc, occurrences)
    if case == "IA13":
        names = [i["name"] for i in doc["instances"]]
        assert {k: names.count(k) for k in c["expect"]["instance_names_repeat"]} == c["expect"]["instance_names_repeat"]
        assert max(len(o["occurrence"]) for o in listing["tree"]["occurrences"]) == c["expect"]["depth"]
    if case == "IA14":
        assert len(doc["parts"][0]["commands"]) == c["expect"]["imports_in_trio"]


def test_ia15_product_identity():
    c = CASES["IA15"]
    text, listing = listed(c["file"])
    doc = A.build(Path(c["file"]).name, text, listing)
    assert [p["name"] for p in doc["parts"]] == c["expect"]["part_definitions"]
    assert len(doc["instances"]) == c["expect"]["instances"]
    assert len(replayed_boxes(doc)) == sum(len(doc["parts"][int(i["part"][7:]) - 1]["commands"]) for i in doc["instances"])


def test_ia16_an_inch_assembly():
    c = CASES["IA16"]
    text, listing = listed(c["file"])
    occurrences = c["expect"]["occurrences_in_mm"]
    assert_tree(listing["tree"], occurrences)
    doc = A.build(Path(c["file"]).name, text, listing, mm_per_unit=25.4)
    assert doc["unit"] == c["expect"]["document_unit"]
    moved = doc["instances"][1]["placement"]["translation"]
    assert moved == pytest.approx(c["expect"]["placement_translation_in_document_unit"], abs=1e-9 * model_size(occurrences))
    assert_placed(doc, occurrences)


NOT_RIGID = [("IA3", "stage10/ia3a_mirror.step", "ia3a"), ("IA3", "stage10/ia3b_operator_no_axis2.step", "ia3b"),
             ("IA4", "stage10/ia4_scale.step", None)]


@pytest.mark.parametrize("case, path, key", NOT_RIGID)
def test_a_mirror_or_a_scale_is_refused_unplaced_and_imports_placed(case, path, key):
    c = CASES[case]
    occurrences = c["expect"]["occurrences"][key] if key else c["expect"]["occurrences"]
    text, listing = listed(path)
    assert_tree(listing["tree"], occurrences)
    occurrence = c["expect"]["params"]["occurrence"]
    (item,) = {s["item"] for s in listing["solids"] if s["occurrence"] == occurrence}
    data = text.encode()
    part = {"format": "openphysics-cad", "version": 16, "name": "Part", "unit": "mm", "next_id": 4,
            "files": A.build(Path(path).name, text, listing)["files"], "workplanes": [],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": item,
                          "occurrence": occurrence}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    assert part["files"][0]["bytes"] == len(data)
    placed = replayed_boxes(part)
    (box,) = [o["placed_bbox_mm"] for o in occurrences if o["path"] == occurrence]
    assert placed == [pytest.approx(b, abs=1e-9 * model_size(occurrences)) for b in box]
    unplaced = copy.deepcopy(part)
    unplaced["commands"][0]["unplaced"] = True
    reply = cad_replay.replay(unplaced)
    assert (reply["ok"], reply["code"], reply.get("path")) == (False, c["expect"]["code"], "/commands/0")
    assert reply["params"] == dict(c["expect"]["params"], reason=c["expect"]["reason"])
    # the refusal and the listing give the same numbers, to the bit (both to 1e-12)
    (listed_occurrence,) = [o for o in listing["tree"]["occurrences"] if o["occurrence"] == occurrence]
    assert (reply["params"]["determinant"], reply["params"]["scale"]) == (listed_occurrence["determinant"], listed_occurrence["scale"])


def test_ia17_a_source_of_32_entries_is_read_and_of_33_refused():
    text, listing = listed(CASES["IA14"]["file"])
    doc = A.build("ia14.step", text, listing)
    for depth, ok in ((32, True), (33, False)):
        d = copy.deepcopy(doc)
        d["instances"][0]["source"]["occurrence"] = [0] * depth
        raw, refused = cad_replay._encoded(d)
        assert refused is None
        reply = json.loads(subprocess.run([os.environ["OPENPHYSICS_CAD_WORKER"]], input=raw, capture_output=True,
                                          check=True, timeout=120).stdout)
        if ok:
            assert reply["ok"], reply
        else:
            want = CASES["IA17"]["expect"]["33"]
            assert (reply["ok"], reply["code"], reply["path"]) == (False, want["code"], want["path"].replace("<i>", "0"))


#: IA1's product boxes as the fixture script writes them (studies/cad_assembly_step_fixtures.py ia1_replaced): pin
#: 4 x 6 x 12 mm and block 30 x 20 x 10 mm, each with a corner at its own origin, by product index in the listing
PRODUCT_BOX = {0: ((0.0, 0.0, 0.0), (4.0, 6.0, 12.0)), 1: ((0.0, 0.0, 0.0), (30.0, 20.0, 10.0))}


def placed_box(box, placement):
    """The bounding box of `box` (lo, size) moved by a case's {"rotation_matrix", "translation_mm"}."""
    (lo, size), r, t = box, placement["rotation_matrix"], placement["translation_mm"]
    corners = [[lo[k] + size[k] * ((n >> k) & 1) for k in range(3)] for n in range(8)]
    moved = [[sum(r[i][j] * c[j] for j in range(3)) + t[i] for i in range(3)] for c in corners]
    return [min(m[k] for m in moved) for k in range(3)] + [max(m[k] for m in moved) for k in range(3)]


def listing_size(key):
    """Section 12's model size of a fixture's expected listing (cad_assembly_step_expected.json): the diagonal of the
    bounding box of all its placed boxes, in mm."""
    return model_size([dict(o, placed_bbox_mm=o["placed_boxes_mm"]) for o in EXPECTED[key]["occurrences"]])


def boxes_size(boxes):
    """The diagonal of the bounding box of `boxes` ([lo..., hi...]), in mm: the model size of a document's placed bodies."""
    return model_size([{"placed_bbox_mm": list(boxes)}])


def replacing_file():
    """IA1 with pin-pair and block moved, written at test time by the fixture script (not stored)."""
    spec = importlib.util.spec_from_file_location("cad_assembly_step_fixtures",
                                                  HERE.parents[1] / "studies" / "cad_assembly_step_fixtures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    text, _ = module.ia1_replaced()
    return text


@pytest.mark.parametrize("case", ["IA18", "IA19", "IA20"])
def test_a_replacing_file_lists_the_new_placements_and_kept_placements_replay(case):
    c = CASES[case]
    text = replacing_file()
    assert hashlib.sha256(text.encode()).hexdigest() == c["replacing_sha256"]
    _, listing = listed("ia1_two_levels.step", text)
    found = {o["name"]: o for o in listing["tree"]["occurrences"]}
    new = CASES["IA18"]["expect"]["instances_take_new_placement"]
    for name, want in new.items():
        placement = found[name]["placement"]
        for row, w in zip(A.rotation_matrix(placement), want["rotation_matrix"]):
            assert row == pytest.approx(w, abs=1e-12)
        assert placement.get("translation", [0.0, 0.0, 0.0]) == pytest.approx(want["translation_mm"], abs=1e-9 * listing_size(GENERATED))
    # the placements the case's rules give, put into the document built from the replacing file, replay to them
    # IA18 and IA19: no instance keeps its placement; IA20: the moved block_1 and pin_b without its fixed constraint
    keep = {n: c["expect"][n] for n in ("block_1", "pin_b")} if case == "IA20" else {}
    doc = A.build("ia1_two_levels.step", text, listing)
    for instance in doc["instances"]:
        if instance["name"] in keep:
            instance["placement"] = {"translation": keep[instance["name"]]["translation_mm"],
                                     **({"rotation": instance["placement"]["rotation"]} if "rotation" in instance.get("placement", {}) else {})}
    boxes = dict(zip([i["name"] for i in doc["instances"]], replayed_boxes(doc)))
    # the expected boxes of this document, and its model size: the diagonal of their bounding box
    expected = {i["name"]: placed_box(PRODUCT_BOX[found[i["name"]]["product"]], keep.get(i["name"]) or new[i["name"]])
                for i in doc["instances"]}
    size = boxes_size(expected.values())
    for instance in doc["instances"]:
        name = instance["name"]
        want = keep.get(name) or new[name]
        rotation = A.rotation_matrix(instance.get("placement"))
        for row, w in zip(rotation, want["rotation_matrix"]):
            assert row == pytest.approx(w, abs=1e-12)
        assert boxes[name] == pytest.approx(expected[name], abs=1e-9 * size)


def test_ia21_a_unit_change_then_a_replacing_file():
    """The worker's part of IA21: in an inch document, the old file's placements divided once by 25.4 are the case's
    old placements, the replacing file's are the new ones, and a document holding them (block_1 kept where the user
    moved it) replays to their boxes. Which instance is found moved, and the notice, are Studio's (section 4.3)."""
    c = CASES["IA21"]
    want = c["expect"]
    _, old = listed(c["replaces"])
    by_name = {o["name"]: o for o in old["tree"]["occurrences"]}
    for name, translation in want["old_placements_in"].items():
        moved = [x / 25.4 for x in by_name[name]["placement"].get("translation", [0.0, 0.0, 0.0])]
        assert moved == pytest.approx(translation, abs=1e-9 * listing_size("ia1_two_levels.step") / 25.4)
    text = replacing_file()
    assert hashlib.sha256(text.encode()).hexdigest() == c["replacing_sha256"]
    _, listing = listed("ia1_two_levels.step", text)
    doc = A.build("ia1_two_levels.step", text, listing, mm_per_unit=25.4)
    doc["unit"] = "in"
    for instance in doc["instances"]:
        if instance["name"] == "block_1":
            instance["placement"] = {"translation": want["block_1"]["translation_in"]}
    found = {o["name"]: o for o in listing["tree"]["occurrences"]}
    boxes = dict(zip([i["name"] for i in doc["instances"]], replayed_boxes(doc)))
    in_mm = {name: {"rotation_matrix": want[name]["rotation_matrix"], "translation_mm": [x * 25.4 for x in want[name]["translation_in"]]}
             for name in ("pin_a", "pin_b", "block_1")}
    expected = {i["name"]: placed_box(PRODUCT_BOX[found[i["name"]]["product"]], in_mm[i["name"]]) for i in doc["instances"]}
    # the model size in the document's unit: the diagonal of the placed boxes' bounding box, mm divided by 25.4
    size_mm = boxes_size(expected.values())
    for instance in doc["instances"]:
        name = instance["name"]
        translation = instance.get("placement", {}).get("translation", [0.0, 0.0, 0.0])
        assert translation == pytest.approx(want[name]["translation_in"], abs=1e-9 * size_mm / 25.4)
        rotation = A.rotation_matrix(instance.get("placement"))
        for row, w in zip(rotation, want[name]["rotation_matrix"]):
            assert row == pytest.approx(w, abs=1e-12)
        assert boxes[name] == pytest.approx(expected[name], abs=1e-9 * size_mm)


EXPECTED = json.loads((STEP / "stage10" / "cad_assembly_step_expected.json").read_text(encoding="utf-8"))
GENERATED = "ia1_replaced (generated, not stored)"


def step_name(raw):
    """A STEP string's text: its \\X2\\...\\X0\\ runs (UTF-16 code units in hex) decoded, as the listing gives names."""
    out, rest = "", raw
    while "\\X2\\" in rest:
        before, after = rest.split("\\X2\\", 1)
        hexes, rest = after.split("\\X0\\", 1)
        out += before + bytes.fromhex(hexes).decode("utf-16-be")
    return out + rest


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_every_fixture_s_tree_is_its_expected_listing(name):
    """Section 4.2.1's tree of each stage 10 fixture, against the construction's listing in
    cad_assembly_step_expected.json, within section 12's tolerances; the generated replacing file is made by the
    fixture script and checked against its SHA-256 first."""
    want = EXPECTED[name]
    if name == GENERATED:
        text = replacing_file()
        assert hashlib.sha256(text.encode()).hexdigest() == want["sha256"]
        _, listing = listed("ia1_two_levels.step", text)
    else:
        _, listing = listed(f"stage10/{name}")
    tree = listing["tree"]
    assert [(p["name"], len(p["items"])) for p in tree["products"]] == [(step_name(p["name"]), p["boxes"]) for p in want["products"]]
    # section 4.2.1: an occurrence's name is its usage's where that is not empty, else its node's (the product's) name
    occurrences = [dict(o, placed_bbox_mm=o["placed_boxes_mm"], usage=step_name(o["usage"] or o["product"]),
                        product=step_name(o["product"])) for o in want["occurrences"]]
    assert_tree(tree, occurrences)
