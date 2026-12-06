# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Malformed CAD requests fail before launching a worker; the worker is optional."""
import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay

URL = "/api/model3d/cad/replay"


def test_missing_worker_explained(monkeypatch):
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER", raising=False)
    monkeypatch.setattr(cad_replay.shutil, "which", lambda command: None)
    result = TestClient(app).post(URL, json={"doc": {"format": "openphysics-cad"}})
    assert result.json()["code"] == "CAD_WORKER"
    assert result.json()["ok"] is False


@pytest.mark.parametrize("body", [b"[]", b'{"doc":null}', b"x" * (cad_replay.MAX_BYTES + 1)])
def test_invalid_request_never_runs_the_worker(monkeypatch, body):
    def unexpected(doc):
        pytest.fail("invalid envelope reached worker")
    monkeypatch.setattr(cad_replay, "replay", unexpected)
    assert TestClient(app).post(URL, content=body).status_code == 400
