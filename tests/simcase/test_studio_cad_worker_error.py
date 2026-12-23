# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A CAD solve child that ends with an exception (``cad_memory.worker_refusal``): the run's refusal gives the last
exception line of its stderr, without directories (so no user name), and names a galerkin that does not match this
simcase, as an installed galerkin older than the simcase gives (an attribute or module galerkin lacks)."""
import time

import pytest
import cad_worker

from simcase.studio import cad_memory, cad_study

GALERKIN_LACKS = "AttributeError: module 'galerkin.elasticity3d' has no attribute 'Elasticity3DResult'"


def test_the_last_exception_line_without_directories():
    stderr = (b"Traceback (most recent call last):\n"
              b'  File "/home/alice/venv/lib/python3.12/site-packages/simcase/studio/cad_study.py", line 9, in <module>\n'
              b"ValueError: could not read /home/alice/models/part.json (C:\\Users\\bob\\part.json)\n")
    out = cad_memory.worker_refusal(stderr)
    assert out["code"] == "CAD_HEAT" and out["params"] == dict(
        reason="worker_failed", error="ValueError: could not read part.json (part.json)")
    assert out["refused"] == "The study worker did not finish: ValueError: could not read part.json (part.json)."
    assert "alice" not in str(out) and "bob" not in str(out)
    assert cad_memory.worker_refusal(b"killed\n") == dict(ok=False, code="CAD_HEAT",
                                                         refused="The study worker did not finish.")


def test_a_name_galerkin_lacks_names_the_installed_galerkin(monkeypatch):
    monkeypatch.setattr(cad_memory, "galerkin_versions", lambda: dict(installed="0.0.1", required="galerkin==0.0.2"))
    out = cad_memory.worker_refusal(("Traceback (most recent call last):\n" + GALERKIN_LACKS + "\n").encode())
    assert out["params"]["galerkin"] == dict(installed="0.0.1", required="galerkin==0.0.2")
    assert ("the installed galerkin 0.0.1 does not match this simcase, which needs galerkin==0.0.2; reinstall them "
            "together") in out["refused"]
    monkeypatch.setattr(cad_memory, "galerkin_versions", lambda: dict(installed="0.0.2", required="galerkin==0.0.2"))
    same = cad_memory.worker_refusal(GALERKIN_LACKS.encode())
    assert "the installed galerkin 0.0.2 is an older build than this simcase needs" in same["refused"]
    other = cad_memory.worker_refusal(b"AttributeError: 'NoneType' object has no attribute 'shape'\n")
    assert "galerkin" not in other["params"]


def test_simcase_requires_the_same_galerkin_version():
    from importlib import metadata
    versions = cad_memory.galerkin_versions()
    assert versions["required"] == f"galerkin=={metadata.version('galerkin')}"


@pytest.fixture
def failing_child(tmp_path, monkeypatch):
    """The solve child's structural solve raises what an older galerkin raises (a ``sitecustomize`` on its path)."""
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    hook = tmp_path / "hook"
    hook.mkdir()
    (hook / "sitecustomize.py").write_text(
        "import os\n"
        "if os.environ.get('OPENPHYSICS_TEST_OLD_GALERKIN'):\n"
        "    from simcase.studio import cad_structure\n"
        "    def solve(*a, **k):\n"
        "        raise AttributeError(\"module 'galerkin.elasticity3d' has no attribute 'Elasticity3DResult'\")\n"
        "    cad_structure.solve = solve\n")
    monkeypatch.syspath_prepend(str(hook))
    monkeypatch.setenv("OPENPHYSICS_TEST_OLD_GALERKIN", "1")


def bimetal(order=1):
    from test_studio_cad_order2_limits import bimetal_cantilever
    return bimetal_cantilever(2.0, element_order=order)


def test_the_synchronous_run_says_why_its_worker_ended(failing_child):
    from test_studio_cad_order2_limits import Jobs
    out = cad_study.run(bimetal(), "study99", 2.0, None, jobs=Jobs())
    assert out["code"] == "CAD_HEAT" and out["params"]["reason"] == "worker_failed", out
    assert out["params"]["error"] == GALERKIN_LACKS and "galerkin" in out["params"]
    assert "reinstall them together" in out["refused"]


def test_the_job_route_says_why_its_worker_ended(failing_child):
    from simcase.studio import cad_runs
    from test_studio_cad_order2_limits import Jobs

    class Slots(Jobs):
        def child_running(self):
            return False
    runs = cad_runs.CadRuns(Slots())
    started = runs.start(bimetal(), "study99", 2.0)
    assert started["ok"], started
    end = time.monotonic() + 300
    while time.monotonic() < end:
        status = runs.status(started["run"])
        if status["status"] in ("done", "refused", "cancelled"):
            break
        time.sleep(0.1)
    assert status["status"] == "refused", status
    assert status["params"]["error"] == GALERKIN_LACKS and "reinstall them together" in status["refused"], status
