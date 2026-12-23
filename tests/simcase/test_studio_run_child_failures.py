# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a 2D physics or 3D frames run child answers when it fails (review A7).

- The mesher's own cap on points (meshine's ``MeshSizeLimitError``, at 300,000 points by default) is the mesh bound in
  the page's words, ``E-MESH-COUNT`` at ``mesh.element_size``, not "The run failed unexpectedly".
- Any other failure still answers the fixed sentence, which says to see the server log, and the server log then has
  the child's traceback (the reply does not carry it).

The children run in this process over a fake pipe; nothing is meshed or solved.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pytest
from meshine import MeshSizeLimitError

from simcase.studio import frame_runs, physics2d_flow, physics2d_runs

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


class Pipe:
    def __init__(self):
        self.sent = []

    def send(self, message):
        self.sent.append(message)

    def close(self):
        pass


def example(name):
    return json.loads((EXAMPLES / name).read_text(encoding="utf-8"))


def test_the_mesher_cap_is_the_mesh_bound(monkeypatch):
    def capped(document):
        raise MeshSizeLimitError("more than 300000 points; check sizes / min_angle")
    monkeypatch.setattr(physics2d_flow, "mesh", capped)
    pipe = Pipe()
    physics2d_runs.child("simcase.studio.physics2d_flow", example("flow_channel_post.json"), pipe)
    [(kind, body)] = pipe.sent
    assert kind == "refused"
    assert body["code"] == "E-MESH-COUNT" and body["path"] == "mesh.element_size"
    assert body["detail"] == ("meshing stopped at the mesher's limit (more than 300000 points; check sizes / min_angle); "
                              f"Studio's 2D page solves at most {physics2d_flow.MAX_TRIANGLES} triangles: a larger "
                              "mesh.element_size")


@pytest.mark.parametrize("which", ["physics2d", "frames"])
def test_an_unexpected_failure_is_in_the_server_log(monkeypatch, caplog, which):
    def broken(*args, **kwargs):
        raise ZeroDivisionError("the test's own failure")
    pipe = Pipe()
    if which == "physics2d":
        monkeypatch.setattr(physics2d_flow, "mesh", broken)
        physics2d_runs.child("simcase.studio.physics2d_flow", example("flow_channel_post.json"), pipe)
        module = physics2d_runs
    else:
        monkeypatch.setattr(frame_runs, "model_of", broken)
        frame_runs.child(example("frame_cantilever_tip_load.json"), pipe)
        module = frame_runs
    [(kind, body)] = pipe.sent
    assert kind == "failed" and body["detail"] == "The run failed unexpectedly; see the server log."
    with caplog.at_level(logging.ERROR, logger="simcase.studio"):
        shown = module.logged("run-test", body)
    assert "traceback" not in shown and shown["type"] == "ZeroDivisionError"
    [entry] = [r for r in caplog.records if r.name == "simcase.studio"]
    assert "run-test failed unexpectedly (ZeroDivisionError)" in entry.getMessage()
    assert "ZeroDivisionError: the test's own failure" in entry.getMessage() and "Traceback" in entry.getMessage()
