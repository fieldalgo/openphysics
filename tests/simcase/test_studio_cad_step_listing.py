# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The STEP listing's per-solid presentation keys and structured warnings (cad_document_v16.md sections 4.1
and 4.5), through Studio's list route with the pinned worker.

The expected colours and layers are read from the files' own entities (``COLOUR_RGB``,
``PRESENTATION_LAYER_ASSIGNMENT``), not from the worker; the issue codes are the kernel's issue kinds that
v16 section 4.5 tabulates. The listing keeps version 7's ``warnings`` strings beside the structured
``issues`` until Studio reads them: each issue's ``message`` is the warning at the same place. The tests need
the pinned CAD worker; without it they are skipped, not passed.
"""
import os
import re
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app

DATA = Path(__file__).parent / "data" / "cad_step"
#: cad_document_v16.md section 4.5: the codes and which of them carry ``faces``
CODES = {"not_imported", "refused", "imported_as_surfaces", "face_left_out", "open_body", "faces_not_shown",
         "needs_repair", "repaired", "file"}
WITH_FACES = {"face_left_out", "faces_not_shown"}
SOLID_KEYS = {"color", "layer", "hidden", "instance", "face_colors", "measure_reliable"}


@pytest.fixture
def client(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))
    return TestClient(app)


def listed(client, relative):
    text = (DATA / relative).read_bytes().decode("utf-8")
    reply = client.post("/api/model3d/cad/step-list", json={"name": Path(relative).name, "text": text}).json()
    assert reply["ok"] is True, reply
    return text, reply


def file_colours(text):
    return [[float(v) for v in m.groups()] for m in
            re.finditer(r"COLOUR_RGB\('[^']*',([-0-9.Ee+]+),([-0-9.Ee+]+),([-0-9.Ee+]+)\)", text)]


def check_issues(reply):
    issues = reply["issues"]
    assert [i["message"] for i in issues] == reply["warnings"]
    for i in issues:
        assert set(i) == {"code", "item", "part", "paths", "values", "message"}, i
        assert i["code"] in CODES, i
        assert isinstance(i["values"]["times"], int) and i["values"]["times"] >= 1
        assert ("faces" in i["values"]) == (i["code"] in WITH_FACES), i
        assert i["item"] is None or isinstance(i["item"], int)
        assert i["part"] is None or (isinstance(i["part"], str) and i["part"])
        assert all(isinstance(p, list) and all(isinstance(n, str) for n in p) for p in i["paths"])
        if i["code"] == "file":
            assert i["item"] is None and i["part"] is None
    return issues


@pytest.mark.parametrize("relative", ["nist/nist_ctc_01_asme1_rd.stp", "nist/nist_ftc_11_asme1_rb.stp"])
def test_a_solid_takes_its_colour_from_the_file(client, relative):
    text, reply = listed(client, relative)
    check_issues(reply)
    (solid,) = [s for s in reply["solids"] if s["closed"]]
    assert SOLID_KEYS <= set(solid)
    # the colour is one the file states, as an f32 read of it
    assert any(solid["color"] == pytest.approx(c, abs=1e-6) for c in file_colours(text)), solid["color"]
    assert solid["hidden"] is False and solid["instance"] is None and solid["measure_reliable"] is True


def test_a_solid_on_a_presentation_layer_names_it(client):
    text, reply = listed(client, "nist/nist_ctc_01_asme1_rd.stp")
    (solid,) = [s for s in reply["solids"] if s["closed"]]
    layers = set(re.findall(r"PRESENTATION_LAYER_ASSIGNMENT\('([^']*)'", text))
    assert solid["layer"] in layers and solid["layer"] == "1"


def test_the_placements_of_an_assembly_are_its_instances(client):
    _, reply = listed(client, "assembly_pair.step")
    assert check_issues(reply) == []
    assert [s["instance"] for s in reply["solids"]] == ["left", "right"]
    assert all(s["color"] is None and s["layer"] is None and s["face_colors"] == [] for s in reply["solids"])


def test_the_check_of_a_solid_comes_before_its_measure(client):
    """The kernel's measure changes the form it keeps of a body: a box with a vertex off its
    edges that is measured before the reader's check has ended no longer fails its bad edges (test #61)."""
    _, reply = listed(client, "box_vertex_off.step")
    [issue] = [i for i in reply["issues"] if i["code"] == "needs_repair"]
    assert "Test #61 Valid: Bad Edge" in issue["message"], issue


def test_a_solid_the_kernel_check_fails_is_not_measure_reliable(client):
    _, reply = listed(client, "box_vertex_off.step")
    issues = check_issues(reply)
    (solid,) = reply["solids"]
    assert [i["code"] for i in issues] == ["needs_repair"] and issues[0]["item"] == solid["item"]
    assert solid["closed"] is True and solid["measure_reliable"] is False
    _, good = listed(client, "box_mm.step")
    assert good["issues"] == [] and good["solids"][0]["measure_reliable"] is True


def test_open_bodies_and_whole_file_issues_are_structured(client):
    _, reply = listed(client, "box_missing_face.step")
    assert [i["code"] for i in check_issues(reply)] == ["imported_as_surfaces"]
    _, ctc05 = listed(client, "nist/nist_ctc_05_asme1_rd.stp")
    issues = check_issues(ctc05)
    assert {i["code"] for i in issues} == {"file", "open_body"}
    (opened,) = [i for i in issues if i["code"] == "open_body"]
    (open_solid,) = [s for s in ctc05["solids"] if not s["closed"]]
    assert opened["item"] == open_solid["item"] and opened["paths"] == [["NIST_CTC_05_ASME1_RD"]]


def test_the_iges_listing_gives_the_same_issues_under_the_solids_de_numbers(monkeypatch):
    """The IGES listing assembles its reply with the STEP listing's (step::list_reply): its structured issues
    follow its warnings, the translation's own first, and the kernel's issue for a solid names the solid's 186
    DE number, the item the solid is listed under (cad_document_v16.md section 4.6)."""
    import json
    import subprocess
    import cad_iges_cards
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER")
    if not worker:
        pytest.skip("Pinned CAD worker required")
    text = cad_iges_cards.box(vertex_shift=(7, (0.01, 0.0, 0.0)))[0]
    done = subprocess.run([worker, "--iges-list"], input=json.dumps(dict(protocol=8, text=text)).encode(),
                          capture_output=True, timeout=600, check=True)
    reply = json.loads(done.stdout)
    assert reply["ok"] is True, reply
    issues = check_issues(reply)
    (solid,) = reply["solids"]
    (repair,) = [i for i in issues if i["code"] == "needs_repair"]
    assert repair["item"] == solid["item"] and solid["naming"] == "de" and solid["measure_reliable"] is False
