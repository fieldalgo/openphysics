# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The server's defeature survey (cad_document_v16.md section 5.2, "The sizes a body has"): the replay request's
key ``"defeature_survey": "<body>"`` passes the worker's ``--defeature-survey`` on, and a value that is not of a body
ID's form is refused with ``CAD_SCHEMA`` at ``/defeature_survey`` before the worker runs.

The plate of test_studio_cad_defeature.py has holes of 2, 3, 4 (blind) and 6 mm, fillets of 1 and 2 mm and a 1 mm
chamfer. The tests that replay need the CAD worker; without it they are skipped, not passed.
"""
import pytest
import cad_worker
from test_studio_cad_defeature import plate


def client():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def replay(**body):
    return client().post("/api/model3d/cad/replay", json=body).json()


@pytest.fixture(scope="module")
def built():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    return plate()


def test_the_route_passes_the_survey_on_and_the_rest_of_the_reply_is_the_replay(built):
    doc, _ = built
    plain = replay(doc=doc)
    reply = replay(doc=doc, defeature_survey="body3")
    assert reply["ok"], reply
    survey = reply.pop("defeature_survey")
    assert "defeature_survey" not in plain
    assert reply == plain
    assert (survey["body"], survey["complete"]) == ("body3", True)
    assert sorted((g["kind"], round(g["size_mm"], 9)) for g in survey["groups"]) == [
        ("chamfer", round(2 ** 0.5, 9)), ("fillet", 1.0), ("fillet", 2.0),
        ("hole", 2.0), ("hole", 3.0), ("hole", 4.0), ("hole", 6.0)]
    # every group's faces are named in the display, so the view can light them
    names = {n for f in reply["display"]["faces"] for n in f["names"]}
    assert all(f in names for g in survey["groups"] for f in g["faces"])


def test_a_body_the_document_does_not_make_is_the_workers_refusal(built):
    doc, _ = built
    reply = replay(doc=doc, defeature_survey="body99")
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_ID_UNKNOWN", "/defeature_survey")


@pytest.mark.parametrize("value", ["inst4:body3", "", "b" * 65, "body 3", 3, None, ["body3"]])
def test_a_value_not_of_a_body_ids_form_is_refused_before_the_worker(monkeypatch, value):
    from simcase.studio import cad_replay
    # the worker is never asked: a missing worker would answer CAD_WORKER instead
    monkeypatch.setattr(cad_replay, "worker_path", lambda: None)
    doc = {"format": "openphysics-cad", "version": 16, "name": "empty", "unit": "mm", "next_id": 1, "files": [],
           "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    reply = replay(doc=doc, defeature_survey=value)
    if value is None:
        # JSON null is the key left out: a plain replay, which here has no worker
        assert reply["code"] == "CAD_WORKER"
    else:
        assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_SCHEMA", "/defeature_survey")
