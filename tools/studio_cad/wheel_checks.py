# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The installed ``openphysics-cad-worker`` wheel (stage 8): simcase finds its executable when
OPENPHYSICS_CAD_WORKER is not set, the executable prints the notices the wheel carries, and Studio's routes
replay and mesh a CAD document with it.

Not a ``test_*`` file, so neither the default run nor the installed run (which has no wheel) collects it:
tools/check_cad_worker_wheels.py copies it into the test suite of a venv that has the wheel and runs it by
name, with no skip allowed. The lookup order itself is tested without a wheel in
tests/simcase/test_studio_cad_replay.py."""
import json
import os
import subprocess
from pathlib import Path

import pytest

worker = pytest.importorskip("openphysics_cad_worker")

from simcase.studio import cad_replay  # noqa: E402

PLATE = {"format": "openphysics-cad", "version": 15, "name": "Plate", "unit": "mm", "next_id": 4, "files": [],
         "workplanes": [],
         "commands": [{"op": "sketch", "id": "sketch1", "plane": "XY",
                       "points": [{"id": "a", "xy": [0.3, -0.2]}, {"id": "b", "xy": [19.6, 0.4]},
                                  {"id": "c", "xy": [20.2, 10.3]}, {"id": "d", "xy": [-0.4, 9.7]}],
                       "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
                                 {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
                       "arcs": [], "circles": [],
                       "constraints": [{"id": "o", "kind": "origin", "point": "a"},
                                       {"id": "h1", "kind": "horizontal", "line": "bottom"},
                                       {"id": "v1", "kind": "vertical", "line": "right"},
                                       {"id": "h2", "kind": "horizontal", "line": "top"},
                                       {"id": "v2", "kind": "vertical", "line": "left"},
                                       {"id": "w", "kind": "length", "line": "bottom", "value": 20},
                                       {"id": "hh", "kind": "length", "line": "right", "value": 10}]},
                      {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
                       "depth": 5, "flip": False}],
         "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def test_simcase_finds_the_wheels_executable(monkeypatch):
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER", raising=False)
    exe = worker.executable()
    assert exe.is_file() and os.access(exe, os.X_OK)
    assert Path(cad_replay.worker_path()) == exe
    # the variable still names another build
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/elsewhere/openphysics-cad-worker")
    assert cad_replay.worker_path() == "/elsewhere/openphysics-cad-worker"


def test_the_executable_prints_the_notices_the_wheel_carries():
    printed = subprocess.run([str(worker.executable()), "--notices"], capture_output=True, check=True).stdout
    carried = (Path(worker.__file__).with_name("THIRD_PARTY_NOTICES")).read_bytes()
    assert printed.replace(b"\r\n", b"\n") == carried.replace(b"\r\n", b"\n")


def test_studio_replays_and_meshes_with_the_wheels_worker(monkeypatch):
    pytest.importorskip("fastapi")
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER", raising=False)
    from fastapi.testclient import TestClient
    from simcase.studio import app
    c = TestClient(app)
    reply = c.post("/api/model3d/cad/replay", json={"doc": PLATE}).json()
    assert reply["ok"], reply
    assert reply["kernel_commit"] == worker.SOLIDCRAFT_REVISION
    (body,) = reply["bodies"]
    assert abs(body["measure"]["volume"] - 1000.0) <= 1e-9 * 1000 and len(body["face_table"]) == 6
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("meshloom's compiled kernel is needed to mesh")
    mesh = c.post("/api/model3d/cad/mesh", json={"doc": PLATE, "h_mm": 2}).json()
    assert mesh["ok"], {k: mesh.get(k) for k in ("code", "params", "refused")}
    assert json.dumps(mesh["volume_mesh"]["region_names"]) == '["body3"]'
