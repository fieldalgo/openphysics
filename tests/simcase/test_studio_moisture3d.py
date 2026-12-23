# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D runs of the moisture types and of orthotropic materials through ``POST /api/model3d/run``.

Registered before the implementation (2026-12-23), D12 and D13: the values, fields and records of the route are
those of ``simcase.run``; a transient solve runs in a process of its own that Cancel ends, leaving no result; a
document over the engine's bounds ends in its refusal before any solve. The page itself is driven by
``studio_model3d_moisture.cjs`` (its functions) and ``tools/studio_browser/model3d_moisture_browser.mjs``
(Chromium, by hand)."""
import copy
import time
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, mesh3d_to_arrays, run  # noqa: E402
from simcase.studio import (app, heat3d_runs, heat3d_transient, model3d_api, moisture3d_runs,  # noqa: E402
                            run_warnings)
from test_anisotropic3d_documents import ELASTIC, THERMO, two_regions  # noqa: E402
from test_moisture3d_documents import DIFFUSION, STRESS, column, package, solve  # noqa: E402
from test_studio_em_acoustics3d import answer, decoded, started, surface_points  # noqa: E402


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def done(client, doc):
    run_id, status = started(client, doc)
    assert status["status"] == "done", status["error"]
    return run_id


def close(got, want):
    np.testing.assert_allclose(got, np.asarray(want, dtype=np.float32), rtol=1e-6)


def test_a_swelling_run_answers_what_simcase_solves(client):
    data = package(element_order=2)
    run_id, direct = done(client, data), solve(data)
    held = model3d_api.runs.get(run_id).result
    np.testing.assert_array_equal(held.arrays["relative_humidity"], direct.relative_humidity)
    np.testing.assert_array_equal(held.arrays["von_mises_stress"], direct.von_mises_stress)
    assert "isotropic" in held.summary["von_mises_note"]
    values, s = client.get(f"/api/model3d/runs/{run_id}/values").json(), direct.summary()
    assert [r["time"]["value"] for r in values["times"]] == [0, 2e4, 5e4]
    assert [r["maximum_von_mises_stress"]["value"] for r in values["times"]] == s["maximum_von_mises_stress"]["values"]
    assert [r["moisture_mass"]["value"] for r in values["times"]] == s["moisture_mass"]["values"]
    assert values["von_mises_note"] == s["von_mises_note"] and values["impermeable_regions"] == ["die"]
    assert values["reaction_force_by_support"]["z0"]["value"] == s["reaction_force_by_support"]["z0"]["values"][-1]

    kept = model3d_api.runs.get(run_id).kept.surface
    nodes = kept["surface_nodes"]
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert record["result"] == "mechanics-hygrothermal3d-run-v1"
    surface = record["surface"]
    assert surface["time_node_field_names"] == ["displacement_magnitude", "relative_humidity"]
    packed = decoded(surface["time_node_fields"]).reshape(3, 2, len(nodes))
    size = np.linalg.norm(direct.displacement[:, nodes], axis=2)
    close(packed[:, 0], size)
    for k in (0, 1, 2):
        shown = decoded(answer(client, run_id, "surface", field="relative_humidity", mode=k + 1)["values"])
        np.testing.assert_array_equal(shown, packed[k, 1])
    last, first = (answer(client, run_id, "surface", field="von_mises_stress", **m) for m in ({}, {"mode": 1}))
    close(last["maximum"]["value"], decoded(last["values"]).max())
    assert last["maximum"]["value"] != first["maximum"]["value"]              # the last stored time when none is named
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [1.4, 0.9, 1.2], "mode": 3}).json()
    assert probe["region"] == "die" and probe["relative_humidity"] is None and probe["moisture_concentration"]["value"] == 0
    assert probe["von_mises_stress"]["value"] == direct.von_mises_stress[2][probe["tetrahedron"]]
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [0.2, 0.2, 1.9], "mode": 2}).json()
    corners = direct.mesh.tets[probe["tetrahedron"]]
    want = np.dot(probe["barycentric"], direct.relative_humidity[1][corners])
    assert probe["relative_humidity"]["value"] == pytest.approx(want, rel=1e-12)
    assert probe["moisture_concentration"]["value"] == pytest.approx(4 * want, rel=1e-12)
    text = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv?field=moisture_concentration&mode=2").text
    assert "# time: 20000.0 s (stored time 1)" in text


def test_a_diffusion_run_offers_twelve_of_many_times(client):
    data = package(DIFFUSION)
    data["study"]["time"] = {"unit": "s", "values": [1000 * k for k in range(31)], "maximum_step": "1000 s"}
    run_id = done(client, data)
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    stored = [r["stored_index"] for r in values["times"]]
    assert len(stored) == 12 == moisture3d_runs.MAXIMUM_ENTRIES and (stored[0], stored[-1]) == (0, 30)
    assert values["stored_times"] == 31
    top, points = surface_points(client, run_id, mode=12)
    assert top["field"] == "relative_humidity"
    close(decoded(top["values"])[np.abs(points[:, 2] - 2e-3) < 1e-9], .85)
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": 13})
    assert reply.status_code == 400 and reply.json()["detail"] == "time: 1 to 12"


def test_nodes_of_the_die_alone_have_no_humidity(client):
    data = package(DIFFUSION)
    data["geometry"]["components"]["c"]["features"][2].update(xmin=0, xmax=1, ymin=0, ymax=1, zmin=0, zmax=2)
    run_id = done(client, data)
    shown, points = surface_points(client, run_id, field="relative_humidity")
    corner = (points[:, :2] < 1e-9).all(axis=1)
    assert np.isnan(decoded(shown["values"])[corner]).all() and shown["minimum"]["value"] > 0


@pytest.mark.parametrize("kind", [ELASTIC, THERMO])
def test_orthotropic_documents_run_with_the_von_mises_note(client, kind):
    data = two_regions(kind)
    run_id = done(client, data)
    direct = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert values["von_mises_note"] == direct.summary()["von_mises_note"]
    assert values["maximum_displacement"]["value"] == direct.maximum_displacement


def test_d13_cancel_ends_the_solve_process_and_keeps_nothing(client):
    data = column(step="20 s")
    data["study"]["time"]["values"] = [0, 1e5, 2e5]
    run_id = client.post("/api/model3d/run", json={"doc": data}).json()["run"]
    t0 = time.monotonic()
    while (process := model3d_api.runs.get(run_id).solve_process) is None:
        assert time.monotonic() - t0 < 60 and model3d_api.runs.get(run_id).status == "running"
        time.sleep(0.02)
    folder = model3d_api.runs.get(run_id).solve_dir
    reply = client.post(f"/api/model3d/runs/{run_id}/cancel").json()
    assert reply["cancelled"] and reply["solve"]["exited"] and not process.is_alive()
    held = model3d_api.runs.get(run_id)
    assert held.status == "cancelled" and held.result is None and not heat3d_transient.Path(folder).exists()
    assert client.get(f"/api/model3d/runs/{run_id}/values").status_code == 409


def test_d13_a_run_over_a_bound_ends_in_the_engines_refusal(client):
    data = package(DIFFUSION)
    data["study"]["time"] = {"unit": "s", "values": [0, 1e5], "maximum_step": "1 s"}          # 1e5 steps, 2e7 / 301 nodes
    data["mesh"]["element_size"] = "0.3 mm"
    _run_id, status = started(client, data)
    assert status["status"] == "error" and status["error"]["code"] == "E-MESH-COUNT"
    assert status["error"]["path"] == "study.time.maximum_step"


def test_refusals_carry_the_engines_path(client):
    data = package(STRESS, initial_relative_humidity="120 %")
    reply = client.post("/api/model3d/run", json={"doc": data})
    assert reply.status_code == 400 and reply.json()["path"] == "physics.s.initial_relative_humidity"


def test_the_record_keeps_the_warnings_of_a_run_solved_in_a_process_of_its_own(tmp_path):
    """Found with the prestressed modes page (2026-12-23): the record of such a run had none. The server's side alone:
    the files that the process writes, read back, and the warnings that the record and run.json take from them."""
    data = column()
    del data["study"]["time"]["maximum_step"]
    result = solve(data)
    moisture3d_runs.write(tmp_path, result)
    held = moisture3d_runs.held_from(str(tmp_path), mesh3d_to_arrays(result.mesh, result.doc), data, "c")
    found = heat3d_runs._warnings(SimpleNamespace(result=held))
    assert [w["code"] for w in found] == ["W-STEP-UNBOUNDED"] and found == run_warnings.of(result)
