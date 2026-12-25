# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD request limits of cad_document_v7.md section 10, checked without a worker.

A CAD request body is at most 131 072 + 2 x 10 MiB bytes and is refused with HTTP 413 before it is
parsed; the document without its files' text is at most 131 072 bytes of JSON; Studio waits for the
worker 60 s plus 3 s per MiB of file text, and past that refuses with CAD_WORKER reason timeout.
"""
import json
import subprocess

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay, cad_worker_memory


@pytest.fixture(autouse=True)
def no_memory_limit(monkeypatch):
    """The stand-ins here replace ``subprocess.run``, which runs a request without a task and without a memory limit."""
    monkeypatch.setenv(cad_worker_memory.VARIABLE, cad_worker_memory.OFF)


ROUTES = ["/api/model3d/cad/replay", "/api/model3d/cad/mesh", "/api/model3d/cad/heat"]
MIB = 1024 * 1024


def document(text="", padding=0):
    """A document shape with one file; the worker is replaced in these tests, so only the parts the
    server measures matter."""
    return {"format": "openphysics-cad", "version": 6, "name": "x" * padding, "unit": "mm", "next_id": 2,
            "files": [{"id": "file1", "name": "a.step", "sha256": "0" * 64, "bytes": len(text.encode()),
                       "text": text}],
            "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": []}


def test_the_limits_are_the_contract_numbers():
    assert cad_replay.MAX_BYTES == 131_072
    assert cad_replay.FILE_BYTES == 10_485_760
    assert cad_replay.REQUEST_BYTES == 131_072 + 2 * 10_485_760


@pytest.mark.parametrize("url", ROUTES)
def test_a_body_over_the_request_limit_is_413_before_parsing(monkeypatch, url):
    def unexpected(*args, **kwargs):
        pytest.fail("an oversized body reached the worker")
    monkeypatch.setattr(cad_replay.subprocess, "run", unexpected)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/nonexistent/worker")
    body = b"x" * (cad_replay.REQUEST_BYTES + 1)            # not JSON: refused for its size, not its text
    reply = TestClient(app).post(url, content=body, headers={"content-type": "application/json"})
    assert reply.status_code == 413
    assert str(cad_replay.REQUEST_BYTES) in reply.json()["detail"]


def test_a_body_at_the_request_limit_is_read(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("not JSON: the envelope reader refuses it")
    monkeypatch.setattr(cad_replay.subprocess, "run", unexpected)
    body = b"x" * cad_replay.REQUEST_BYTES
    reply = TestClient(app).post(ROUTES[0], content=body, headers={"content-type": "application/json"})
    assert reply.status_code == 400                         # read and parsed, then refused as unreadable


def test_the_file_text_does_not_count_toward_the_document_limit(monkeypatch):
    """Files' text of 3 MiB with the rest of the document small: the worker is asked, with the time
    limit of section 10 (60 s + 3 s per MiB)."""
    seen = {}

    def worker(args, input, capture_output, timeout, check, env=None):
        seen.update(args=args, bytes=len(input), timeout=timeout)
        return subprocess.CompletedProcess(args, 0, stdout=json.dumps({"ok": False, "code": "CAD_SCHEMA",
                                                                       "refused": "stub"}).encode())
    monkeypatch.setattr(cad_replay.subprocess, "run", worker)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    text = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n" * (3 * MIB // 36 + 1)
    doc = document(text)
    reply = TestClient(app).post(ROUTES[0], json={"doc": doc}).json()
    assert reply["code"] == "CAD_SCHEMA"                     # the stub's own reply: the server passed it on
    assert seen["bytes"] > 3 * MIB
    assert seen["timeout"] == pytest.approx(60 + 3 * len(text.encode()) / MIB)


def test_a_document_over_128_kib_without_its_text_is_refused_before_the_worker(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("an oversized document reached the worker")
    monkeypatch.setattr(cad_replay.subprocess, "run", unexpected)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    small = document(padding=1000)
    base = len(json.dumps(cad_replay._without_text(small), separators=(",", ":")).encode())
    over = document(padding=1000 + cad_replay.MAX_BYTES - base + 1)
    assert len(json.dumps(cad_replay._without_text(over), separators=(",", ":")).encode()) == cad_replay.MAX_BYTES + 1
    reply = cad_replay.replay(over)
    assert reply["ok"] is False and reply["code"] == "CAD_SIZE"
    assert "without its files' text" in reply["refused"]


def test_the_document_limit_is_inclusive(monkeypatch):
    calls = []

    def worker(args, input, capture_output, timeout, check, env=None):
        calls.append(timeout)
        return subprocess.CompletedProcess(args, 0, stdout=b'{"ok":false,"code":"CAD_SCHEMA","refused":"stub"}')
    monkeypatch.setattr(cad_replay.subprocess, "run", worker)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    small = document(padding=1000)
    base = len(json.dumps(cad_replay._without_text(small), separators=(",", ":")).encode())
    at = document(padding=1000 + cad_replay.MAX_BYTES - base)
    assert cad_replay.replay(at)["code"] == "CAD_SCHEMA" and calls == [60]


@pytest.mark.parametrize("call", [lambda doc: cad_replay.replay(doc),
                                  lambda doc: cad_replay.replay(doc, for_mesh=True, h_mm=1.0),
                                  lambda doc: cad_replay.upgrade(doc)])
def test_a_worker_past_its_time_limit_is_cad_worker_timeout(monkeypatch, call):
    def slow(args, input, capture_output, timeout, check, env=None):
        raise subprocess.TimeoutExpired(args, timeout)
    monkeypatch.setattr(cad_replay.subprocess, "run", slow)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    reply = call(document("x" * 100))
    assert reply == {"ok": False, "code": "CAD_WORKER", "params": {"reason": "timeout"},
                     "refused": "The CAD worker exceeded its time limit."}


def test_a_document_without_files_keeps_the_60_s_limit():
    assert cad_replay.time_limit({"version": 6}) == 60
    assert cad_replay.time_limit({"files": []}) == 60
    assert cad_replay.time_limit(document("é" * MIB)) == pytest.approx(60 + 3 * 2)   # UTF-8 bytes, not characters



def test_the_replay_for_meshing_waits_60_s_as_every_other_request(monkeypatch):
    """Stage 8 (user's approval): the --plc replay, the plain replay and the upgrade all wait 60 s, plus 3 s
    per MiB of file text (before: 30 s for --plc, 20 s for the others)."""
    assert cad_replay.plc_time_limit({"version": 6}) == 60
    assert cad_replay.plc_time_limit(document("é" * MIB)) == pytest.approx(60 + 3 * 2)
    seen = []

    def slow(args, input, capture_output, timeout, check, env=None):
        seen.append(("--plc" in args, timeout))
        raise subprocess.TimeoutExpired(args, timeout)
    monkeypatch.setattr(cad_replay.subprocess, "run", slow)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    doc = document("x" * 100)
    for call in (lambda: cad_replay.replay(doc, for_mesh=True, h_mm=1.0), lambda: cad_replay.replay(doc),
                 lambda: cad_replay.upgrade(doc)):
        assert call()["params"] == {"reason": "timeout"}
    small = 3 * 100 / (1024 * 1024)
    assert seen == [(True, pytest.approx(60 + small)), (False, pytest.approx(60 + small)),
                    (False, pytest.approx(60 + small))]

@pytest.mark.parametrize("call", [lambda doc: cad_replay.replay(doc),
                                  lambda doc: cad_replay.replay(doc, for_mesh=True, h_mm=1.0),
                                  lambda doc: cad_replay.upgrade(doc)])
def test_every_worker_request_gets_the_import_cache(monkeypatch, tmp_path, call):
    seen = {}

    def worker(args, input, capture_output, timeout, check, env=None):
        seen.update(args=args, cache=(env or {}).get("OPENPHYSICS_CAD_STEP_CACHE"))
        return subprocess.CompletedProcess(args, 0, stdout=b'{"ok":false,"code":"CAD_SCHEMA","refused":"stub"}')
    monkeypatch.setattr(cad_replay.subprocess, "run", worker)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "c"))
    call(document())
    assert seen["cache"] == str(tmp_path / "c")
    assert not any(a.startswith("--cache") for a in seen["args"])


def test_the_refusals_built_from_limits_have_korean_words():
    """studio_model3d_korean.cjs reads the plain refusal strings; these three are built from the
    limits at run time, so their Korean keys must carry the same numbers."""
    from pathlib import Path
    words = (Path(cad_replay.__file__).parent / "static" / "workspace-cad-ko.mjs").read_text(encoding="utf-8")
    for english in (f"A STEP file is at most {cad_replay.FILE_BYTES} bytes.",
                    f"A CAD request body is at most {cad_replay.REQUEST_BYTES} bytes.",
                    "A version 7 document carries its own materials and heat sources."):
        assert f"'{english}':" in words, english
