# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The screen checks' run record fixtures are the run route's records (E1, M1; K5's fixtures).

studio_session_fixtures/model3d-elasticity-run-record.json and model3d-modes-run-record.json are the
/record of Studio's card 1 with Structure and with Natural frequencies (studio_structure3d_fixtures.py),
with the run id replaced. This test runs both documents through the route and asserts that each
fixture equals the fresh record, the run ids aside, so a fixture is never regenerated silently.
"""
import copy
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

import studio_structure3d_fixtures as fx  # noqa: E402

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
CASES = {"model3d-elasticity-run-record.json": (fx.structure_card, "h3d-00000000e001"),
         "model3d-modes-run-record.json": (fx.modes_card, "h3d-00000000a001")}


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.mark.parametrize("name", list(CASES))
def test_the_fixture_is_the_route_s_record(client, name):
    make, run_id = CASES[name]
    reply = client.post("/api/model3d/run", json={"doc": make()})
    assert reply.status_code == 200, reply.text
    rid = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{rid}").json())["status"] == "running":
        assert time.monotonic() - t0 < 600
        time.sleep(0.05)
    assert status["status"] == "done", status["error"]
    fresh = fx.rename(json.loads(client.get(f"/api/model3d/runs/{rid}/record").text), run_id)
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    canonical = lambda r: json.dumps(copy.deepcopy(r), sort_keys=True, separators=(",", ":"))  # noqa: E731
    print(f"{name}: {len(canonical(kept))} bytes, equal {canonical(fresh) == canonical(kept)}")
    assert canonical(fresh) == canonical(kept)
