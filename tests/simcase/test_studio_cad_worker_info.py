# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What Studio says about the CAD worker it would run (stage 8): ``GET /api/model3d/cad/worker`` gives where the
worker is found, the installed worker wheel's and simcase's versions and the protocols and kernel revision a reply
must carry, without running the worker. Nothing is refused that was not before."""
import json
import os
import sys
import types

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import cad_replay  # noqa: E402
from simcase.studio.server import app  # noqa: E402

ROUTE = "/api/model3d/cad/worker"


@pytest.fixture
def nowhere(monkeypatch, tmp_path):
    """No worker anywhere: the variable unset, no wheel importable, an empty PATH."""
    monkeypatch.delenv("OPENPHYSICS_CAD_WORKER", raising=False)
    monkeypatch.setitem(sys.modules, "openphysics_cad_worker", None)
    monkeypatch.setenv("PATH", str(tmp_path))
    return tmp_path


def test_no_worker_is_said_so_and_the_versions_studio_accepts_are_given(nowhere):
    info = TestClient(app).get(ROUTE).json()
    assert info == cad_replay.worker_info()
    assert (info["ok"], info["found"], info["source"]) == (True, False, None)
    assert (info["protocol"], info["step_protocol"], info["kernel_commit"]) == (cad_replay.PROTOCOL, cad_replay.STEP_PROTOCOL,
                                                                                cad_replay.REVISION)
    assert info["simcase_version"] == cad_replay._installed_version("simcase")
    assert "path" not in json.dumps(list(info))


def test_each_place_a_worker_is_found_is_named(nowhere, monkeypatch):
    # on Windows PATH finds a name only with an extension of PATHEXT (the real worker is an .exe), in its case
    found = nowhere / ("openphysics-cad-worker.cmd" if os.name == "nt" else "openphysics-cad-worker")
    found.write_text("#!/bin/sh\n")
    found.chmod(0o755)
    info, path = cad_replay.worker_info(), cad_replay.worker_path()
    assert (info["source"], os.path.normcase(path)) == ("path", os.path.normcase(str(found)))
    # the wheel comes before PATH
    wheel = types.ModuleType("openphysics_cad_worker")
    wheel.executable = lambda: nowhere / "from-wheel"
    monkeypatch.setitem(sys.modules, "openphysics_cad_worker", wheel)
    assert (cad_replay.worker_info()["source"], cad_replay.worker_path()) == ("wheel", str(nowhere / "from-wheel"))
    # and the variable before both
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", "/elsewhere/worker")
    info = cad_replay.worker_info()
    assert (info["found"], info["source"], cad_replay.worker_path()) == (True, "variable", "/elsewhere/worker")


def test_the_wheel_version_is_the_installed_distributions(monkeypatch):
    versions = {"openphysics-cad-worker": "0.0.1", "simcase": "0.0.2"}
    monkeypatch.setattr(cad_replay, "_installed_version", versions.get)
    info = cad_replay.worker_info()
    assert (info["wheel_version"], info["simcase_version"]) == ("0.0.1", "0.0.2")
    monkeypatch.setattr(cad_replay, "_installed_version", lambda name: None)
    assert cad_replay.worker_info()["wheel_version"] is None
