# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The replay route passes a defeature survey to the worker (cad_document_v16.md section 5.2, "The sizes a body has").

The server's part only: the request key ``defeature_survey`` reaches the worker as ``--defeature-survey=<body>`` and
the worker's ``defeature_survey`` comes back in the reply; without the key nothing changes; a value that is not a
body's ID is refused before the worker runs. The worker is a stub here, since the worker's option is built
separately; the stub's reply is the contract's shape.
"""
import json
import subprocess
import sys

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay

URL = "/api/model3d/cad/replay"
DOC = {"format": "openphysics-cad", "version": 16, "name": "Survey", "unit": "mm", "next_id": 1, "files": [],
       "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
       "studies": []}
SURVEY = {"body": "body3", "groups": [{"group": 4, "kind": "hole", "size_mm": 3.0, "faces": ["body3/e2/face/4"]}],
          "kinds": {"hole": {"count": 1, "smallest_mm": 3.0, "largest_mm": 3.0}}, "complete": True,
          "params": {"tangent_deg": 0.5, "axis_point": 0.5}}


@pytest.fixture
def worker(monkeypatch):
    """A stub worker: records its arguments and answers an empty model, with a survey when asked for one."""
    calls = []

    def run(args, **keys):
        calls.append(args[1:])
        reply = {"ok": True, "protocol": cad_replay.PROTOCOL, "kernel_commit": cad_replay.REVISION, "stage": "empty"}
        if any(a.startswith("--defeature-survey=") for a in args[1:]):
            reply["defeature_survey"] = SURVEY
        return subprocess.CompletedProcess(args, 0, stdout=json.dumps(reply).encode(), stderr=b"")

    monkeypatch.setattr(cad_replay, "worker_path", lambda: sys.executable)
    monkeypatch.setattr(cad_replay, "run_process", run)
    return calls


def test_the_survey_reaches_the_worker_and_comes_back(worker):
    reply = TestClient(app).post(URL, json={"doc": DOC, "defeature_survey": "body3"}).json()
    assert worker == [["--defeature-survey=body3"]]
    assert reply["ok"] is True and reply["defeature_survey"] == SURVEY


def test_without_the_key_the_replay_is_as_before(worker):
    reply = TestClient(app).post(URL, json={"doc": DOC}).json()
    assert worker == [[]]
    assert reply["ok"] is True and "defeature_survey" not in reply


@pytest.mark.parametrize("value", [3, "", "body 3", "body3\n", "a" * 65, ["body3"], {"body": "body3"}])
def test_a_value_that_is_no_body_id_is_refused_before_the_worker(worker, value):
    reply = TestClient(app).post(URL, json={"doc": DOC, "defeature_survey": value}).json()
    assert reply == {"ok": False, "code": "CAD_SCHEMA", "path": "/defeature_survey",
                     "refused": "defeature_survey is a body's ID."}
    assert worker == []


def test_other_keys_stay_refused(worker):
    result = TestClient(app).post(URL, json={"doc": DOC, "survey": "body3"})
    assert result.status_code == 400 and worker == []
