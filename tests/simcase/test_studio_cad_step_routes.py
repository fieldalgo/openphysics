# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The STEP list and export routes of cad_document_v7.md section 10, with a stand-in worker.

The pinned worker's protocol (8 from cad_document_v9.md section 8) is built by another track; these tests pin what the server does around
it: the request it sends, the limits, the checks of the reply and the import cache directory.
"""
import hashlib
import json
import os
import stat
import subprocess
import sys

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay, cad_worker_memory


@pytest.fixture(autouse=True)
def no_memory_limit(monkeypatch):
    """The stand-ins here replace ``subprocess.run``, which runs a request without a task and without a memory limit."""
    monkeypatch.setenv(cad_worker_memory.VARIABLE, cad_worker_memory.OFF)


LIST, EXPORT = "/api/model3d/cad/step-list", "/api/model3d/cad/step-export"
TEXT = "ISO-10303-21;\r\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO-10303-21;\n"
# a version 16 listing: the structured issues, the product tree and each solid's keys of cad_document_v16.md section 10
LISTED = {"schema": "AP214", "system": "x", "warnings": [], "issues": [], "tree": None,
          "solids": [{"item": 187, "occurrence": [], "measure_reliable": True, "open_kind": None, "acceptable": None}]}


@pytest.fixture
def worker(tmp_path, monkeypatch):
    """A stand-in worker: it records its arguments and input and answers from reply.json."""
    script = tmp_path / "worker.py"
    script.write_text(
        "import json, pathlib, sys\n"
        f"here = pathlib.Path({str(tmp_path)!r})\n"
        "import os\n"
        "(here / 'args.json').write_text(json.dumps(sys.argv[1:]))\n"
        "(here / 'cache.json').write_text(json.dumps(os.environ.get('OPENPHYSICS_CAD_STEP_CACHE')))\n"
        "(here / 'input.bin').write_bytes(sys.stdin.buffer.read())\n"
        "sys.stdout.write((here / 'reply.json').read_text())\n")
    if os.name == "nt":  # a .bat runs through CreateProcess; %~dp0 is its own folder
        launcher = tmp_path / "worker.bat"
        launcher.write_bytes(f'@"{sys.executable}" "%~dp0{script.name}" %*\r\n'.encode("mbcs"))
    else:
        launcher = tmp_path / "worker"
        launcher.write_text(f"#!/bin/sh\nexec {sys.executable} {script} \"$@\"\n")
        launcher.chmod(0o755)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", str(launcher))
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))

    class Worker:
        def answer(self, reply):
            (tmp_path / "reply.json").write_text(json.dumps(reply))

        def args(self):
            return json.loads((tmp_path / "args.json").read_text())

        def cache(self):
            return json.loads((tmp_path / "cache.json").read_text())

        def input(self):
            return (tmp_path / "input.bin").read_bytes()

        def ran(self):
            return (tmp_path / "args.json").exists()
    return Worker()


def ok(**more):
    return {"ok": True, "protocol": 8, "kernel_commit": cad_replay.REVISION, **more}


def test_step_list_sends_the_text_and_adds_its_digest(worker, tmp_path):
    worker.answer(ok(**LISTED))
    reply = TestClient(app).post(LIST, json={"name": "bracket.step", "text": TEXT}).json()
    encoded = TEXT.encode()
    assert reply == {"ok": True, **LISTED, "sha256": hashlib.sha256(encoded).hexdigest(), "bytes": len(encoded)}
    assert worker.args() == ["--step-list"]                                # the worker takes no options
    assert worker.cache() == str(tmp_path / "cache")
    assert json.loads(worker.input()) == {"protocol": 8, "text": TEXT}     # the name stays with Studio
    assert "\r\n" in json.loads(worker.input())["text"]                    # carriage returns kept


def test_the_cache_directory_is_private_and_optional(worker, tmp_path, monkeypatch):
    """The owner and write check reads POSIX uid and mode bits; on Windows it is not made (documented in
    cad_document_v7.md section 10), so there a directory others can write is used."""
    posix = hasattr(os, "getuid")
    worker.answer(ok(**LISTED))
    TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT})
    assert worker.cache() == str(tmp_path / "cache")
    if posix:
        assert stat.S_IMODE(os.stat(tmp_path / "cache").st_mode) & 0o077 == 0
    else:
        assert (tmp_path / "cache").is_dir()
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    monkeypatch.setenv("OPENPHYSICS_CAD_STEP_CACHE", str(tmp_path))       # not the server's choice: removed
    TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT})
    assert worker.cache() is None
    shared = tmp_path / "shared"
    shared.mkdir()
    shared.chmod(0o777)
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(shared))
    TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT})
    if posix:
        assert worker.cache() is None                                      # others can write it: not used
    else:
        assert worker.cache() == str(shared)                               # unchecked on Windows: used


@pytest.mark.parametrize("body", [{"name": "a.step"}, {"text": TEXT}, {"name": "a.step", "text": TEXT, "x": 1},
                                  {"name": "", "text": TEXT}, {"name": "n" * 256, "text": TEXT},
                                  {"name": "a.step", "text": 3}, {"name": 3, "text": TEXT}, ["a.step", TEXT]])
def test_step_list_envelope_refusals_never_run_the_worker(worker, body):
    worker.answer(ok(**LISTED))
    assert TestClient(app).post(LIST, json=body).status_code == 400
    assert not worker.ran()


def test_a_name_of_255_code_points_is_accepted(worker):
    worker.answer(ok(**LISTED))
    assert TestClient(app).post(LIST, json={"name": "가" * 255, "text": TEXT}).json()["ok"] is True


@pytest.mark.parametrize("text", [TEXT + "\x00", TEXT + "\x1b", TEXT + "\x1f", TEXT + "\x0c", TEXT + "\x0b"])
def test_a_control_character_is_an_encoding_refusal(worker, text):
    worker.answer(ok(**LISTED))
    reply = TestClient(app).post(LIST, json={"name": "a.step", "text": text}).json()
    assert reply["code"] == "CAD_IMPORT" and reply["params"] == {"reason": "encoding"}
    assert not worker.ran()


@pytest.mark.parametrize("allowed", ["\t", "\x7f", "\x80", "\x9f"])
def test_tab_del_and_c1_are_not_control_refusals(worker, allowed):
    """Section 3 refuses the C0 controls only (U+0000 to U+001F except TAB, LF and CR)."""
    worker.answer(ok(**LISTED))
    assert TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT + allowed}).json()["ok"] is True


def test_a_file_over_10_mib_is_a_size_refusal(worker):
    worker.answer(ok(**LISTED))
    text = "x" * (cad_replay.FILE_BYTES + 1)
    reply = cad_replay.step_list("a.step", text)
    assert reply["code"] == "CAD_IMPORT"
    assert reply["params"] == {"reason": "size", "bytes": cad_replay.FILE_BYTES + 1, "limit": cad_replay.FILE_BYTES}
    assert not worker.ran()
    assert cad_replay.step_list("a.step", "x" * cad_replay.FILE_BYTES)["ok"] is True


def test_an_unpaired_surrogate_is_an_encoding_refusal(worker):
    reply = cad_replay.step_list("a.step", TEXT + "\ud800")
    assert reply["code"] == "CAD_IMPORT" and reply["params"] == {"reason": "encoding"}


def test_the_list_time_limit_grows_with_the_text(monkeypatch):
    seen = {}

    def run(args, input, capture_output, timeout, check, env=None):
        seen["timeout"] = timeout
        raise subprocess.TimeoutExpired(args, timeout)
    monkeypatch.setattr(cad_replay.subprocess, "run", run)
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/stub/worker")
    text = "x" * (2 * 1024 * 1024)
    reply = cad_replay.step_list("a.step", text)
    assert reply["code"] == "CAD_WORKER" and reply["params"] == {"reason": "timeout"}
    assert seen["timeout"] == pytest.approx(66)


def test_a_worker_refusal_is_passed_on(worker):
    refusal = {"ok": False, "code": "CAD_IMPORT", "params": {"reason": "read", "message": "line 3"}, "refused": "x"}
    worker.answer(refusal)
    assert TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT}).json() == refusal


@pytest.mark.parametrize("reply", [dict(ok(**LISTED), protocol=5), dict(ok(**LISTED), kernel_commit="0" * 40)])
def test_another_worker_version_is_refused(worker, reply):
    worker.answer(reply)
    assert TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT}).json()["code"] == "CAD_VERSION"


@pytest.mark.parametrize("reply", [ok(schema="AP214"), ok(**dict(LISTED, solids={})), [1], "x"])
def test_an_incomplete_list_reply_is_a_worker_refusal(worker, reply):
    worker.answer(reply)
    assert TestClient(app).post(LIST, json={"name": "a.step", "text": TEXT}).json()["code"] == "CAD_WORKER"


DOC = {"format": "openphysics-cad", "version": 6, "name": "Bracket", "unit": "mm", "next_id": 1,
       "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": []}


def test_step_export_returns_the_checked_file(worker, tmp_path):
    out = "ISO-10303-21;\nEND-ISO-10303-21;\n"
    digest = hashlib.sha256(out.encode()).hexdigest()
    worker.answer(ok(text=out, sha256=digest, bytes=len(out)))
    reply = TestClient(app).post(EXPORT, json={"doc": DOC}).json()
    assert reply == {"ok": True, "text": out, "sha256": digest, "bytes": len(out)}
    assert worker.args() == ["--step-export"] and worker.cache() == str(tmp_path / "cache")
    assert json.loads(worker.input()) == DOC


@pytest.mark.parametrize("change", [dict(sha256="0" * 64), dict(bytes=1), dict(text=None)])
def test_an_export_whose_digest_does_not_match_is_refused(worker, change):
    out = "ISO-10303-21;\nEND-ISO-10303-21;\n"
    worker.answer(ok(**dict(dict(text=out, sha256=hashlib.sha256(out.encode()).hexdigest(), bytes=len(out)), **change)))
    assert TestClient(app).post(EXPORT, json={"doc": DOC}).json()["code"] == "CAD_WORKER"


def test_an_export_refusal_is_passed_on(worker):
    refusal = {"ok": False, "code": "CAD_EXPORT", "params": {"body": "body3"}, "refused": "x"}
    worker.answer(refusal)
    assert TestClient(app).post(EXPORT, json={"doc": DOC}).json() == refusal


def test_a_newer_document_is_refused_before_export(worker):
    reply = TestClient(app).post(EXPORT, json={"doc": dict(DOC, version=99)}).json()
    assert reply["code"] == "CAD_VERSION_NEWER" and not worker.ran()


@pytest.mark.parametrize("url", [LIST, EXPORT])
def test_both_routes_refuse_an_oversized_body_with_413(worker, url):
    body = b"x" * (cad_replay.REQUEST_BYTES + 1)
    assert TestClient(app).post(url, content=body, headers={"content-type": "application/json"}).status_code == 413
    assert not worker.ran()


@pytest.mark.parametrize("url", [LIST, EXPORT])
def test_both_routes_take_the_origin_check(worker, url):
    reply = TestClient(app).post(url, json={"name": "a.step", "text": TEXT, "doc": DOC},
                                 headers={"origin": "http://evil.example"})
    assert reply.status_code == 403 and "Origin" in reply.json()["detail"]
    assert not worker.ran()
    same = TestClient(app).post(url, json={"name": "a.step", "text": TEXT, "doc": DOC},
                                headers={"origin": "http://testserver"})
    assert same.status_code == 400                       # the same request from Studio's page is read


def _iges_first_line(letter="S", fill=" "):
    """The first card of an IGES file: 72 columns of Start text, the section letter, sequence number 1
    right-aligned in seven columns and led by ``fill`` (blanks or zeros)."""
    return "A box written for a test".ljust(72) + letter + "1".rjust(7, fill)


@pytest.mark.parametrize("letter,fill", [("S", " "), ("C", " "), ("B", " "), ("S", "0")])
def test_an_iges_file_is_listed_by_the_iges_request(worker, letter, fill):
    """cad_document_v16.md section 3: the format is the first line's, whatever the file is called; the
    worker refuses the Compressed and Binary forms itself, so they go to it too. The sequence number may
    be led by zeros (S0000001), as many writers put it."""
    text = _iges_first_line(letter, fill) + "\r\n" + "1H,,1H;;".ljust(72) + "G      1\n"
    worker.answer(ok(**LISTED, format="iges"))
    reply = TestClient(app).post(LIST, json={"name": "box.step", "text": text}).json()
    assert worker.args() == ["--iges-list"]
    assert reply["format"] == "iges" and reply["solids"] == LISTED["solids"]
    assert json.loads(worker.input()) == {"protocol": 8, "text": text}


@pytest.mark.parametrize("first", [
    "ISO-10303-21;",
    "A box written for a test".ljust(72) + "S" + "2".rjust(7),        # not sequence number 1
    "A box written for a test".ljust(72) + "G" + "1".rjust(7),        # not the Start section
    "A box written for a test".ljust(72) + "S" + "1".rjust(6),        # 79 columns
    "A box written for a test".ljust(72) + "S" + "0000002",           # zero-led, not sequence number 1
    "A box written for a test".ljust(72) + "S" + "000001 ",           # the 1 not in column 80
])
def test_a_file_that_is_not_iges_by_its_first_line_goes_to_the_step_request(worker, first):
    worker.answer(ok(**LISTED))
    reply = TestClient(app).post(LIST, json={"name": "box.igs", "text": first + "\nrest\n"}).json()
    assert worker.args() == ["--step-list"]
    assert "format" not in reply


@pytest.mark.parametrize("request_", ["list", "export", "replay", "mesh", "upgrade"])
@pytest.mark.parametrize("code", [101, 3])
def test_a_worker_that_stops_without_an_answer_is_named(worker, tmp_path, caplog, request_, code):
    """A panic (exit 101) or a kill ends the worker with no reply: every request says so, with the exit code,
    rather than that the file or the model gave an invalid body."""
    script = tmp_path / "worker.py"
    script.write_text(f"import sys\nsys.stdin.buffer.read()\nsys.stdout.write('{{')\nsys.stderr.write('panicked at x')\nsys.exit({code})\n")
    doc = {"version": 7}
    reply = {"list": lambda: cad_replay.step_list("a.step", TEXT), "export": lambda: cad_replay.step_export(doc),
             "replay": lambda: cad_replay.replay(doc), "mesh": lambda: cad_replay.replay(doc, for_mesh=True),
             "upgrade": lambda: cad_replay.upgrade(doc)}[request_]()
    assert reply == dict(ok=False, code="CAD_WORKER", params=dict(reason="stopped", exit=code),
                         refused="The CAD worker stopped unexpectedly before it could answer.")
    assert f"exit code {code}: panicked at x" in caplog.text


@pytest.mark.parametrize("missing", ["issues", "tree", "measure_reliable", "open_kind", "acceptable"])
def test_a_listing_without_the_keys_of_version_16_names_the_worker(worker, missing):
    """cad_document_v16.md section 10: a worker of protocol 10 that lists without version 16's keys is refused by
    name (CAD_VERSION worker_feature, as a --plc reply without its keys), not read as reliable."""
    listed = json.loads(json.dumps(LISTED))
    if missing in listed:
        del listed[missing]
    else:
        del listed["solids"][0][missing]
    worker.answer(ok(**listed))
    reply = TestClient(app).post(LIST, json={"name": "bracket.step", "text": TEXT}).json()
    assert reply["ok"] is False and reply["code"] == "CAD_VERSION"
    assert reply["params"] == {"reason": "worker_feature", "feature": "listing"}
    assert reply["refused"].startswith("The installed CAD worker lists a file's solids without the keys of CAD document version 16.")
