# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio accepts only protocol 12 replies (11 before the surfaces of a pair in contact, 10 before the shared assembly display meshes, 8 before stage 7c) whose references follow their face sources."""
import copy
import json
import subprocess

import pytest

pytest.importorskip("fastapi")

from simcase.studio import cad_replay, cad_worker_memory  # noqa: E402


@pytest.fixture(autouse=True)
def no_memory_limit(monkeypatch):
    """The stand-ins here replace ``subprocess.run``, which runs a request without a task and without a memory limit."""
    monkeypatch.setenv(cad_worker_memory.VARIABLE, cad_worker_memory.OFF)


P = "body1/extrude1/sketch1/"


def _reply(**changes):
    table = [dict(index=0, reference=P + "start", sources=["extrude1/cap/start"]),
             dict(index=1, reference=P + "end", sources=["extrude1/cap/end"]),
             dict(index=2, reference=P + "side/bottom", sources=["sketch1/line/bottom"])]
    reply = dict(ok=True, protocol=cad_replay.PROTOCOL, kernel_commit=cad_replay.REVISION, stage=None,
                 bodies=[dict(id="body1", face_table=table)], unresolved_sources=[], plc=dict(version=2))
    reply.update(changes)
    return reply


@pytest.fixture
def worker(monkeypatch):
    replies = []

    def run(args, **kwargs):
        return subprocess.CompletedProcess(args, 0, json.dumps(replies.pop(0)).encode(), b"")
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/nonexistent/worker")
    monkeypatch.setattr(cad_replay.subprocess, "run", run)
    return replies


def test_protocol_5_reply_with_consistent_sources_is_accepted(worker):
    worker.append(_reply())
    assert cad_replay.replay({}, for_mesh=True)["ok"] is True


@pytest.mark.parametrize("protocol", [2, 3, 4])
def test_older_protocol_worker_is_refused_by_version(worker, protocol):
    worker.append(_reply(protocol=protocol))
    assert cad_replay.replay({}, for_mesh=True)["code"] == "CAD_VERSION"


@pytest.mark.parametrize("plc", [dict(version=1), dict(version=3), None])
def test_meshing_reply_without_plc_version_2_is_refused_by_version(worker, plc):
    worker.append(_reply(plc=plc) if plc else {k: v for k, v in _reply().items() if k != "plc"})
    assert cad_replay.replay({}, for_mesh=True)["code"] == "CAD_VERSION"


def _broken(change):
    reply = _reply()
    change(reply)
    return reply


@pytest.mark.parametrize("reply", [
    # A reference on a face with two sources (a merged face).
    _broken(lambda r: r["bodies"][0]["face_table"][2]["sources"].append("sketch1/line/right")),
    # Two faces carrying one source, the shared source not reported.
    _broken(lambda r: r["bodies"][0]["face_table"].append(dict(copy.deepcopy(r["bodies"][0]["face_table"][2]), index=3, reference=None))),
    # A reference whose source is reported unresolved.
    _broken(lambda r: r["unresolved_sources"].append("sketch1/line/bottom")),
    _broken(lambda r: r["bodies"][0]["face_table"][0].pop("sources")),
    _broken(lambda r: r["bodies"][0]["face_table"][0].update(sources="extrude1/cap/start")),
    _broken(lambda r: r.pop("unresolved_sources")),
])
def test_inconsistent_sources_are_refused(worker, reply):
    worker.append(reply)
    assert cad_replay.replay({}, for_mesh=True)["code"] == "CAD_WORKER"


def test_reported_shared_source_leaves_its_faces_unnamed(worker):
    reply = _reply()
    reply["bodies"][0]["face_table"].append(dict(index=3, reference=None, sources=["sketch1/line/right", "sketch1/line/top"]))
    reply["unresolved_sources"] = ["sketch1/line/right", "sketch1/line/top"]
    worker.append(reply)
    assert cad_replay.replay({}, for_mesh=True)["ok"] is True


def test_meshing_replay_sends_the_target_size_and_curve_tolerance(monkeypatch):
    sent = []

    def run(args, **kwargs):
        sent.append(args[1:])
        return subprocess.CompletedProcess(args, 0, json.dumps(_reply()).encode(), b"")
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/nonexistent/worker")
    monkeypatch.setattr(cad_replay.subprocess, "run", run)
    cad_replay.replay({}, for_mesh=True, h_mm=2.5, curve_tolerance_mm=0.1)
    cad_replay.replay({}, for_mesh=True, h_mm=4)
    cad_replay.replay({})
    assert sent == [["--plc", "--h-mm=2.5", "--curve-tolerance-mm=0.1"], ["--plc", "--h-mm=4.0"], []]


# ---- face groups (cad_document_v7.md section 5) -----------------------------------------------------

G = "body1/import2/face/102"


def _grouped(*faces):
    """The reply with extra faces (reference, sources) after the three planar ones."""
    reply = _reply()
    table = reply["bodies"][0]["face_table"]
    for reference, sources in faces:
        table.append(dict(index=len(table), reference=reference, sources=list(sources)))
    return reply


def test_a_face_group_is_accepted(worker):
    """Two bands of one STEP face: each carries the one resolved source and the same reference."""
    worker.append(_grouped((G, ["import2/face/102"]), (G, ["import2/face/102"])))
    assert cad_replay.replay({}, for_mesh=True)["ok"] is True


def test_a_group_of_three_beside_single_faces_is_accepted(worker):
    worker.append(_grouped(*[("body1/fillet4/round/e5", ["fillet4/round/e5"])] * 3,
                           ("body1/fillet4/round/e6", ["fillet4/round/e6"])))
    assert cad_replay.replay({}, for_mesh=True)["ok"] is True


@pytest.mark.parametrize("faces", [
    # one reference over two different sources
    [(G, ["import2/face/102"]), (G, ["import2/face/103"])],
    # a group face that also carries a second source
    [(G, ["import2/face/102"]), (None, ["import2/face/102", "import2/face/103"])],
    # one face of the shared source without the reference
    [(G, ["import2/face/102"]), (None, ["import2/face/102"])],
    # the shared source under two references
    [(G, ["import2/face/102"]), ("body1/import2/face/103", ["import2/face/102"])],
    # a single face whose reference another source's face also uses
    [(P + "start", ["import2/face/102"])],
])
def test_what_looks_like_a_group_but_breaks_the_rule_is_refused(worker, faces):
    worker.append(_grouped(*faces))
    assert cad_replay.replay({}, for_mesh=True)["code"] == "CAD_WORKER"


def test_an_unresolved_shared_source_still_leaves_its_faces_unnamed(worker):
    reply = _grouped((None, ["import2/face/102"]), (None, ["import2/face/102"]))
    reply["unresolved_sources"] = ["import2/face/102"]
    worker.append(reply)
    assert cad_replay.replay({}, for_mesh=True)["ok"] is True
