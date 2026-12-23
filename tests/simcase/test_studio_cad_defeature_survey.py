# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The defeature survey (cad_document_v16.md section 5.2, "The sizes a body has"): the worker's option
`--defeature-survey=<body>` reports the holes, fillets and chamfers a body has, removing nothing.

The plate of test_studio_cad_defeature.py has holes of 2, 3, 4 (blind) and 6 mm, fillets of 1 and 2 mm and a
1 mm chamfer, so every group and size is known in advance. The rest of the reply is byte for byte the replay
without the option.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import json
import subprocess

import pytest
import cad_worker
from test_studio_cad_defeature import plate

from simcase.studio import cad_replay


@pytest.fixture(scope="module")
def built():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    return plate()


def ask(doc, *options):
    raw = json.dumps(doc, separators=(",", ":")).encode()
    out = subprocess.run([cad_worker.worker_path(), *options], input=raw, capture_output=True, timeout=600, check=True).stdout
    return out, json.loads(out, object_pairs_hook=dict)


def test_the_survey_names_every_hole_fillet_and_chamfer_and_removes_nothing(built):
    doc, _ = built
    plain_bytes, plain = ask(doc)
    raw, reply = ask(doc, "--defeature-survey=body3")
    assert reply["ok"], reply
    survey = reply.pop("defeature_survey")
    # the rest of the reply is the replay's, byte for byte (the worker writes compact JSON, keys in order)
    compact = lambda r: json.dumps(r, separators=(",", ":"), ensure_ascii=False).encode() + b"\n"
    assert compact(plain) == plain_bytes
    assert compact(reply) == plain_bytes
    # the worker writes every object's keys in sorted order, as in the rest of the reply
    assert list(survey) == ["body", "complete", "groups", "kinds", "params"]
    assert (survey["body"], survey["complete"]) == ("body3", True)
    assert [g["group"] for g in survey["groups"]] == list(range(len(survey["groups"])))
    assert all(list(g) == ["faces", "group", "kind", "size_mm"] for g in survey["groups"])
    sizes = sorted((g["kind"], round(g["size_mm"], 9)) for g in survey["groups"])
    assert sizes == [("chamfer", round(2 ** 0.5, 9)), ("fillet", 1.0), ("fillet", 2.0),
                     ("hole", 2.0), ("hole", 3.0), ("hole", 4.0), ("hole", 6.0)]
    assert list(survey["kinds"]) == ["chamfer", "fillet", "hole"]
    assert survey["kinds"]["hole"] == {"count": 4, "smallest_mm": pytest.approx(2.0), "largest_mm": pytest.approx(6.0)}
    assert survey["kinds"]["fillet"]["count"] == 2
    assert survey["params"] == {"tangent_deg": 0.5, "axis_point": 0.5}


def test_the_survey_with_plc_leaves_the_plc_as_it_was(built):
    doc, _ = built
    plain_bytes, _ = ask(doc, "--plc", "--h-mm=10.0")
    _, reply = ask(doc, "--plc", "--defeature-survey=body3", "--h-mm=10.0")
    assert reply.pop("defeature_survey")["groups"]
    assert json.dumps(reply, separators=(",", ":"), ensure_ascii=False).encode() + b"\n" == plain_bytes


def test_a_body_without_features_has_no_groups():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    doc, _ = plate(holes=[], fillets=[], chamfers=[])
    _, reply = ask(doc, "--defeature-survey=body3")
    survey = reply["defeature_survey"]
    assert (survey["groups"], survey["kinds"], survey["complete"]) == ([], {}, True)


@pytest.mark.parametrize("body", ["body99", "sketch1"])
def test_a_body_the_document_does_not_make_is_refused(built, body):
    doc, _ = built
    _, reply = ask(doc, f"--defeature-survey={body}")
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_ID_UNKNOWN", "/defeature_survey")


@pytest.mark.parametrize("body", ["", "a b", "x" * 65])
def test_an_option_that_names_no_body_is_refused(built, body):
    doc, _ = built
    _, reply = ask(doc, f"--defeature-survey={body}")
    assert (reply["ok"], reply["code"]) == (False, "CAD_WORKER")


def test_the_replays_refusals_come_first(built):
    doc, _ = built
    broken = json.loads(json.dumps(doc))
    broken["commands"][1]["sketch"] = "sketch404"
    _, plain = ask(broken)
    _, reply = ask(broken, "--defeature-survey=body3")
    assert not plain["ok"] and reply == plain


def test_an_assembly_has_no_body_a_survey_names():
    # an assembly's bodies have qualified IDs only (inst4:body3), which the option's form does not take
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    from pathlib import Path
    doc = cad_replay.upgrade(json.loads((Path(__file__).parent / "cad_v13_assembly.json").read_text()))["document"]
    _, plain = ask(doc)
    assert plain["ok"], plain
    _, reply = ask(doc, "--defeature-survey=body3")
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_ID_UNKNOWN", "/defeature_survey")
