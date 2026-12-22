# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The length unit a STEP file states (cad_document_v16.md section 4.6): read, or refused by name, never guessed.

The kernel reads a unit it cannot make out as millimetres, and an SI prefix it does not know as metres. The files are
the 20 x 10 x 5 mm box of the test data with its unit rewritten; the volumes are 1000 cubic units times the unit's
size in mm cubed.
"""
import re
from pathlib import Path

import cad_worker
import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient
from simcase.studio import app, cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"
BOX = (DATA / "box_mm.step").read_text(encoding="utf-8")
PAIR = (DATA / "assembly_pair.step").read_text(encoding="utf-8")
MM = "#3=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));"
END = "ENDSEC;\nEND-ISO-10303-21;"


def unit(record, extra=""):
    assert MM in BOX and BOX.count(END) == 1
    return BOX.replace(MM, f"#3={record};").replace(END, extra + END)


def converted(factor):
    return unit("(CONVERSION_BASED_UNIT('INCH',#9001)LENGTH_UNIT()NAMED_UNIT(#9002))",
                f"#9001=LENGTH_MEASURE_WITH_UNIT({factor},#9003);\n#9002=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n"
                "#9003=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n")


@pytest.fixture
def client(monkeypatch, tmp_path):
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))
    return TestClient(app)


def listed(client, text):
    return client.post("/api/model3d/cad/step-list", json={"name": "a.step", "text": text}).json()


def replayed(text, item, occurrence):
    sha256, size = cad_replay.text_digest(text)
    return cad_replay.replay({
        "format": "openphysics-cad", "version": 7, "name": "units", "unit": "mm", "next_id": 3,
        "files": [{"id": "file1", "name": "a.step", "sha256": sha256, "bytes": size, "text": text}],
        "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
        "commands": [{"op": "import", "id": "import1", "file": "file1", "body": "body2", "item": item,
                      "occurrence": occurrence}]})


ITEM = int(re.search(r"#(\d+)=MANIFOLD_SOLID_BREP", BOX)[1])


@pytest.mark.parametrize("text, name, mm", [
    (BOX, "mm", 1.0),
    (unit("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))"), "cm", 10.0),
    (unit("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.))"), "m", 1000.0),
    (converted("LENGTH_MEASURE(25.4)"), "in", 25.4),
    # the factor is the unit; one that no name stands for has none
    (converted("LENGTH_MEASURE(3.)"), None, 3.0),
], ids=["mm", "cm", "m", "inch", "three"])
def test_the_listing_names_the_unit_each_solid_was_read_in(client, text, name, mm):
    reply = listed(client, text)
    assert reply["ok"] is True, reply
    (solid,) = reply["solids"]
    assert solid["unit"] == name
    assert solid["measure"]["volume"] == pytest.approx(1000 * mm**3, rel=1e-9)
    assert reply["issues"] == []


@pytest.mark.parametrize("text", [
    unit("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILI.,.METRE.))"),
    unit("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METER.))"),
    unit("(LENGTH_UNIT()NAMED_UNIT(*))"),
    converted("LENGTH_MEASURE(0.)"), converted("LENGTH_MEASURE(-25.4)"), converted("$"),
    unit("(CONVERSION_BASED_UNIT('INCH',#9999)LENGTH_UNIT()NAMED_UNIT(*))"),
    BOX.replace("((#3,#4,#5))", "((#9999,#4,#5))"),
    BOX.replace("((#3,#4,#5))", "((#3,#9001,#4,#5))").replace(
        END, "#9001=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n" + END),
], ids=["prefix", "name", "no-size", "zero", "negative", "no-factor", "dangling-factor", "dangling-unit", "two-units"])
def test_a_unit_that_is_stated_and_cannot_be_read_is_refused(client, text):
    assert text != BOX
    reply = listed(client, text)
    assert (reply["ok"], reply["code"], reply["params"]["reason"]) == (False, "CAD_IMPORT", "units"), reply
    assert reply["params"]["format"] == "step" and reply["params"]["item"] == ITEM and reply["params"]["message"]
    made = replayed(text, ITEM, [])                                     # a document saved before the check
    if made["code"] == "CAD_IMPORT" and made["params"]["reason"] == "item":
        made = replayed(text, ITEM, [0])
    assert (made["ok"], made["code"], made["params"]["reason"]) == (False, "CAD_IMPORT", "units"), made


def test_a_file_without_a_length_unit_is_read_in_millimetres_and_says_so(client):
    reply = listed(client, BOX.replace("((#3,#4,#5))", "((#4,#5))"))
    assert reply["ok"] is True, reply
    (solid,) = reply["solids"]
    assert solid["unit"] is None and solid["measure"]["volume"] == pytest.approx(1000, rel=1e-9)
    (issue,) = reply["issues"]
    assert (issue["code"], issue["item"]) == ("unit_missing", solid["item"])
    assert issue["message"] in reply["warnings"]


def test_a_solid_cut_off_from_the_assembly_that_places_it_is_reported(client):
    """assembly_pair places one box twice. Without the representation that holds the box, the reader gives it once,
    unplaced and without a unit: the listing says both."""
    whole = listed(client, PAIR)
    assert len(whole["solids"]) == 2 and whole["issues"] == []
    cut = re.sub(r"#\d+=ADVANCED_BREP_SHAPE_REPRESENTATION\([^;]*;\n", "", PAIR)
    assert cut != PAIR
    reply = listed(client, cut)
    assert reply["ok"] is True, reply
    (solid,) = reply["solids"]
    assert solid["occurrence"] == [] and solid["unit"] is None
    assert [(i["code"], i["item"]) for i in reply["issues"]] == [
        ("file", None), ("unit_missing", solid["item"]), ("outside_products", solid["item"])]


TWO = (DATA / "two_solids.step").read_text(encoding="utf-8")


def test_a_solid_no_representation_reaches_is_reported(client):
    """Two boxes in one representation, whose second item now names the representation itself."""
    text = re.sub(r"(#(\d+)=ADVANCED_BREP_SHAPE_REPRESENTATION\('part',\(#\d+,#\d+,)#\d+", r"\1#\2", TWO)
    lost = re.search(r"#(\d+)=MANIFOLD_SOLID_BREP\('small'", TWO)[1]
    assert text != TWO and listed(client, TWO)["issues"] == []
    reply = listed(client, text)
    assert reply["ok"] is True and [s["name"] for s in reply["solids"]] == ["large"], reply
    (issue,) = reply["issues"]
    assert issue["code"] == "file" and f"1 solid of the file (#{lost})" in issue["message"]
    assert issue["message"] in reply["warnings"]


def test_a_file_that_refers_to_entities_it_lacks_is_reported(client):
    """The line that places the box a second time is gone: its other lines still point at it."""
    text = re.sub(r"#197=NEXT_ASSEMBLY_USAGE_OCCURRENCE[^;]*;\n", "", PAIR)
    assert text != PAIR
    reply = listed(client, text)
    assert reply["ok"] is True and len(reply["solids"]) == 1, reply
    assert ["file"] == [i["code"] for i in reply["issues"]]
    assert "refers to 1 entity that it does not hold (#197)" in reply["issues"][0]["message"]
