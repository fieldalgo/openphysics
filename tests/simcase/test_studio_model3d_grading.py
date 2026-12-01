# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D entry points answer a document with a distance grading.

``/api/model3d/mesh/estimate``, ``/api/model3d/check`` and the mesh job each run the engine on the
document. A grading can add a second diagnostic to the estimate (``I-MESH-GRADING-CAPPED``, when
``far - near`` is more than ``refinement_distance``).

- G1: card 1 graded from its via, capped (1 / 40 / 4 um) and not capped (2 / 40 / 200 um): the
  estimate and the check answer 200 with the estimate's own words (``I-MESH-ESTIMATE``) and the note
  passed on in ``notes`` (one message when capped, none otherwise); the mesh job ends done, with the
  note in its diagnostics when capped, and its tetrahedra are at least three times the ungraded
  card's.
"""
import json
import time
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)
pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
from simcase.studio import app, model3d_api  # noqa: E402

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
NOTE = "the grading asks the size to go from"


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def card(select=None, near=None, far=None, distance=None, **mesh):
    doc = json.loads(CARD.read_text(encoding="utf-8"))
    doc["mesh"].update(mesh)
    if select is not None:
        doc["mesh"]["controls"] = [{"select": select, "near": f"{near} um", "far": f"{far} um",
                                    "refinement_distance": f"{distance} um"}]
    return doc


def job(client, doc):
    started = client.post("/api/model3d/mesh", json={"doc": doc})
    assert started.status_code == 200, started.text
    name = started.json()["job"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/jobs/{name}").json())["status"] == "running":
        assert time.monotonic() - t0 < 300, status
        time.sleep(0.05)
    assert status["status"] == "done", status
    return client.get(f"/api/model3d/jobs/{name}/result").json()


@pytest.mark.parametrize("capped", [True, False], ids=["capped", "not capped"])
def test_g1_the_estimate_the_check_and_the_mesh_job_answer_a_graded_document(client, capped):
    doc = card({"feature": "via"}, 1, 40, 4) if capped else card({"feature": "via"}, 2, 40, 200)
    try:
        answer = client.post("/api/model3d/mesh/estimate", json={"doc": doc})
        assert answer.status_code == 200, answer.text
        estimate = answer.json()
        estimate = estimate.get("estimate", estimate)
        assert estimate["code"] == "I-MESH-ESTIMATE" and estimate["message"].startswith("about ")
        assert len(estimate["notes"]) == int(capped) and all(NOTE in note for note in estimate["notes"])
        check = client.post("/api/model3d/check", json={"doc": doc})
        assert check.status_code == 200, check.text
        mesh = check.json()["mesh"]
        assert mesh["ok"] and mesh["estimate"]["tetrahedra"] == estimate["tetrahedra"]
        assert mesh["estimate"]["notes"] == estimate["notes"]
        plain = job(client, card())["stats"]["tetrahedra"]
        view = job(client, doc)
        assert view["stats"]["tetrahedra"] >= 3 * plain, (view["stats"]["tetrahedra"], plain)
        assert sum(NOTE in message for message in view["diagnostics"]) == int(capped)
    finally:
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
