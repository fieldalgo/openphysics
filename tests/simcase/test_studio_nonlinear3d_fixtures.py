# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The screen checks' nonlinear run record fixtures are the run route's records (N1f).

studio_session_fixtures/model3d-contact-run-record.json, model3d-plasticity-run-record.json and
model3d-hyperelasticity-run-record.json are the /record of the three shipped examples as the screen writes
them (studio_nonlinear3d_fixtures.py), with the run id replaced. This test runs each document through the
route and compares the fixture with the fresh record by the rules of test_studio_structure3d_fixtures.py
(registered for N1f): exact apart from solve results; a solve-derived float64 within 1e-9 of its scale; a
solve-derived float32 array within 1e-6 of its largest entry. A fixture is never regenerated silently.

Post hoc (2026-12-19, after the batch CI's macOS arm64 job): the 3D mesher builds other tetrahedra there,
so a record from a fresh mesh differed in the mesh quality and every solve value. Each run now solves on its
fixture's stored mesh (``model3d-<kind>-mesh.npz``, the mesh job's own files made once on Linux), which the
test puts in the kept meshes through the job's reader; Run reuses it, so only the solve runs on each
platform. The comparison rules are unchanged. The fixtures were remade once from the stored meshes: their
solve values are those of before, and ``values.mesh.reused`` is now true.
"""
import json
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, model3d_api  # noqa: E402

import studio_nonlinear3d_fixtures as fx  # noqa: E402
import studio_structure3d_fixtures as sx  # noqa: E402
import test_studio_structure3d_fixtures as rules  # noqa: E402

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
CASES = {"model3d-contact-run-record.json": (fx.contact_card, "h3d-00000000c001"),
         "model3d-plasticity-run-record.json": (fx.plasticity_card, "h3d-00000000b001"),
         "model3d-hyperelasticity-run-record.json": (fx.hyperelasticity_card, "h3d-00000000d001")}


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def fresh_record(client, make, run_id, mesh=None):
    """The route's record of ``make()``; with ``mesh`` (a stored mesh's path), Run reuses that mesh."""
    doc = make()
    if mesh is not None:
        fx.keep_stored_mesh(model3d_api.jobs, doc, mesh)
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    assert mesh is None or reply.json()["reused"], "the stored mesh was not reused"
    rid = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{rid}").json())["status"] == "running":
        assert time.monotonic() - t0 < 600
        time.sleep(0.05)
    assert status["status"] == "done", status["error"]
    return sx.rename(json.loads(client.get(f"/api/model3d/runs/{rid}/record").text), run_id)


@pytest.mark.parametrize("name", list(CASES))
def test_the_fixture_is_the_route_s_record(client, name):
    make, run_id = CASES[name]
    fresh = fresh_record(client, make, run_id, fx.mesh_path(name))
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    problems, worst = [], {"f64": 0.0, "f32": 0.0}
    rules._compare(fresh, kept, "", kept, problems, worst)
    print(f"{name}: exact apart from solve rounding {not problems}; largest solve difference "
          f"{worst['f64']:.3g} (float64, of its scale), {worst['f32']:.3g} (float32 arrays, of their largest entry)")
    assert problems == [], problems[:10]
