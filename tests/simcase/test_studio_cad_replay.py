# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Malformed CAD requests fail before launching a worker; the worker is optional."""
import sys

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay, cad_worker_memory


@pytest.fixture(autouse=True)
def no_memory_limit(monkeypatch):
    """The stand-ins here replace ``subprocess.run``, which runs a request without a task and without a memory limit."""
    monkeypatch.setenv(cad_worker_memory.VARIABLE, cad_worker_memory.OFF)


URL = "/api/model3d/cad/replay"


def test_missing_worker_explained(monkeypatch):
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER", raising=False)
    monkeypatch.setattr(cad_replay.shutil, "which", lambda command: None)
    monkeypatch.setitem(sys.modules, "openphysics_cad_worker", None)  # hide an installed worker wheel too
    result = TestClient(app).post(URL, json={"doc": {"format": "openphysics-cad"}})
    assert result.json()["code"] == "CAD_WORKER"
    assert result.json()["ok"] is False



def test_the_tests_find_the_worker_as_studio_does(monkeypatch, tmp_path):
    """tests/_support/cad_worker.py repeats cad_replay.worker_path's lookup; the two must agree."""
    import cad_worker
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/named/worker")
    assert cad_worker.worker_path() == cad_replay.worker_path() == "/named/worker"
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER")
    assert cad_worker.worker_path() == cad_replay.worker_path()  # the wheel when installed, else PATH
    monkeypatch.setitem(sys.modules, "openphysics_cad_worker", None)
    on_path = tmp_path / "openphysics-cad-worker"
    monkeypatch.setattr(cad_replay.shutil, "which", lambda command: str(on_path))
    assert cad_worker.worker_path() == cad_replay.worker_path() == str(on_path)
    monkeypatch.setattr(cad_replay.shutil, "which", lambda command: None)
    assert cad_worker.worker_path() is None and cad_replay.worker_path() is None


def test_an_installed_wheel_comes_after_the_variable_and_before_path(monkeypatch, tmp_path):
    """The wheel step of the lookup, with a stand-in ``openphysics_cad_worker`` package (no wheel needed)."""
    import types
    import cad_worker
    bundled = tmp_path / "bundled-worker"
    bundled.write_text("")
    fake = types.ModuleType("openphysics_cad_worker")
    fake.executable = lambda: bundled
    monkeypatch.setitem(sys.modules, "openphysics_cad_worker", fake)
    monkeypatch.setattr(cad_replay.shutil, "which", lambda command: "/on/path/openphysics-cad-worker")
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER", raising=False)
    assert cad_replay.worker_path() == cad_worker.worker_path() == str(bundled)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/named/worker")
    assert cad_replay.worker_path() == cad_worker.worker_path() == "/named/worker"
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER")

    def missing():
        raise FileNotFoundError("the wheel's worker executable is missing")
    fake.executable = missing  # a wheel whose executable is gone: PATH is next
    assert cad_replay.worker_path() == cad_worker.worker_path() == "/on/path/openphysics-cad-worker"

@pytest.mark.parametrize("body", [b"[]", b'{"doc":null}', b"x" * (cad_replay.MAX_BYTES + 1)],
                         # short ids: PYTEST_CURRENT_TEST holds the id, and Windows caps a variable at 32,767
                         ids=["list", "null-doc", "over-max-bytes"])
def test_invalid_request_never_runs_the_worker(monkeypatch, body):
    def unexpected(doc):
        pytest.fail("invalid envelope reached worker")
    monkeypatch.setattr(cad_replay, "replay", unexpected)
    assert TestClient(app).post(URL, content=body).status_code == 400


def test_newer_document_version_refused_before_the_worker(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("a newer document reached the worker")
    monkeypatch.setattr(cad_replay.subprocess, "run", unexpected)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/nonexistent/worker")
    reply = TestClient(app).post(URL, json={"doc": {"format": "openphysics-cad", "version": 17}}).json()
    assert reply["ok"] is False and reply["code"] == "CAD_VERSION_NEWER" and reply["path"] == "/version"
    assert "version 17" in reply["refused"] and "(version 16)" in reply["refused"]


def test_conditions_of_every_document_version():
    face = "body1/extrude1/sketch1/"
    v2 = dict(version=2, fixed_temperatures=[dict(face=face + "start", kelvin=300)])
    v3 = dict(version=3, fixed_temperatures=[dict(face=face + "end", kelvin=320)],
              pending_temperatures=[dict(face=face + "side/a", kelvin=300, reason="split", candidates=[])])
    v4 = dict(version=4, conditions=[
        dict(id="bc1", kind="fixed_temperature", kelvin=300, faces=[face + "start", face + "end"], unresolved=[]),
        dict(id="bc2", kind="fixed_temperature", kelvin=310, faces=[],
             unresolved=[dict(face=face + "side/a", reason="deleted", candidates=[])])])
    assert cad_replay.conditions(v2) == ({face + "start": 300}, False)
    assert cad_replay.conditions(v3) == ({face + "end": 320}, True)
    assert cad_replay.conditions(v4) == ({face + "start": 300, face + "end": 300}, True)
    v4["conditions"].pop()
    assert cad_replay.conditions(v4) == ({face + "start": 300, face + "end": 300}, False)
    v5 = dict(v4, version=5)
    assert cad_replay.conditions(v5) == cad_replay.conditions(v4)
    # version 6: only fixed temperatures give faces; an unresolved item of any kind blocks
    v6 = dict(v5, version=6, conditions=v5["conditions"] + [
        dict(id="bc3", kind="convection", coefficient=10, ambient_kelvin=300, faces=[face + "side/b"], unresolved=[]),
        dict(id="bc4", kind="mesh_size", size=1, faces=[face + "start"], unresolved=[])])
    assert cad_replay.conditions(v6) == cad_replay.conditions(v4)
    v6["conditions"][-1]["unresolved"] = [dict(face=face + "side/c", reason="deleted", candidates=[])]
    assert cad_replay.conditions(v6) == (cad_replay.conditions(v4)[0], True)
