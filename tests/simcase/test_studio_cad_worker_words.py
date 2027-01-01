# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the server says when it has no CAD worker, or one of another release: CAD_WORKER ``missing`` names what to install
(the openphysics-cad-worker wheel, or OPENPHYSICS_CAD_WORKER), and CAD_VERSION ``worker`` gives both sides' protocol and
kernel commit, so that neither reads as a fault of the document. A stand-in worker answers with another protocol; no real
worker is needed.
"""
import json
import os
import stat
import sys

import pytest

from simcase.studio import cad_replay

DOC = {"format": "openphysics-cad", "version": 16, "name": "empty", "unit": "mm", "next_id": 1, "files": [],
       "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def stand_in(folder, reply):
    """A worker that reads its input and prints ``reply``: a #! script, or on Windows, whose CreateProcess runs no #!
    script, the same Python behind a .bat launcher (as test_studio_cad_step_routes' worker)."""
    script = folder / "worker.py"
    script.write_text(f"import sys\nsys.stdin.read()\nprint({json.dumps(json.dumps(reply))})\n")
    if os.name == "nt":  # %~dp0 is the launcher's own folder
        launcher = folder / "worker.bat"
        launcher.write_bytes(f'@"{sys.executable}" "%~dp0{script.name}" %*\r\n'.encode("mbcs"))
        return launcher
    launcher = folder / "worker"
    launcher.write_text(f"#!{sys.executable}\n" + script.read_text())
    launcher.chmod(launcher.stat().st_mode | stat.S_IEXEC)
    return launcher


def test_no_worker_says_what_to_install(monkeypatch):
    monkeypatch.setattr(cad_replay, "worker_path", lambda: None)
    reply = cad_replay.replay(DOC)
    assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_WORKER", {"reason": "missing"})
    assert reply["refused"] == "The CAD worker is not installed on this Studio server. " + cad_replay.WORKER_INSTALL
    assert "openphysics-cad-worker" in reply["refused"] and "OPENPHYSICS_CAD_WORKER" in reply["refused"]


def test_a_worker_of_another_release_gives_both_sides(monkeypatch, tmp_path):
    reply = {"ok": True, "protocol": 3, "kernel_commit": "0123456789abcdef0123", "stage": "empty"}
    worker = stand_in(tmp_path, reply)
    monkeypatch.setattr(cad_replay, "worker_path", lambda: str(worker))
    got = cad_replay.replay(DOC)
    assert (got["ok"], got["code"]) == (False, "CAD_VERSION")
    assert got["params"] == {"reason": "worker", "protocol": 3, "kernel": "0123456789abcdef0123",
                             "expected_protocol": cad_replay.reply_protocol(DOC), "expected_kernel": cad_replay.REVISION}
    assert "it answers protocol 3 and kernel 0123456789ab" in got["refused"]
    assert f"this server needs protocol {cad_replay.reply_protocol(DOC)} and kernel {cad_replay.REVISION[:12]}" in got["refused"]
    assert got["refused"].endswith(cad_replay.WORKER_INSTALL)


@pytest.mark.parametrize("missing", ["protocol", "kernel_commit", "both"])
@pytest.mark.parametrize("route", ["replay", "upgrade", "step_list"])
def test_a_worker_reply_without_its_protocol_or_kernel_gives_null(monkeypatch, tmp_path, route, missing):
    """Section 10: CAD_VERSION ``worker`` gives the worker's protocol and kernel commit as its reply gives them, ``null``
    where it gives none, on every request that checks them (the replay, the upgrade and the STEP listing)."""
    protocol = {"replay": cad_replay.reply_protocol(DOC), "upgrade": cad_replay.PROTOCOL, "step_list": cad_replay.STEP_PROTOCOL}[route]
    reply = {"ok": True, "protocol": protocol, "kernel_commit": "0123456789abcdef0123", "stage": "empty",
             "document": DOC, "solids": []}
    for key in (["protocol", "kernel_commit"] if missing == "both" else [missing]):
        del reply[key]
    worker = stand_in(tmp_path, reply)
    monkeypatch.setattr(cad_replay, "worker_path", lambda: str(worker))
    got = {"replay": lambda: cad_replay.replay(DOC), "upgrade": lambda: cad_replay.upgrade(DOC),
           "step_list": lambda: cad_replay.step_list("part.step", "ISO-10303-21;\nEND-ISO-10303-21;\n")}[route]()
    assert (got["ok"], got["code"], got["params"]["reason"]) == (False, "CAD_VERSION", "worker")
    assert got["params"]["protocol"] == reply.get("protocol")
    assert got["params"]["kernel"] == reply.get("kernel_commit")
    assert got["params"]["expected_protocol"] == protocol and got["params"]["expected_kernel"] == cad_replay.REVISION
    assert "None" not in got["refused"]
    assert got["refused"].endswith(cad_replay.WORKER_INSTALL)
