# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run of a spinning component (``mechanics.rotating_modes3d``) through ``POST /api/model3d/run``.

Registered before the implementation (2026-12-23), RS1, RS9 to RS12: the route's numbers and shapes are those of
``simcase.run`` bit for bit, its warnings the run's; the kind's refusals with their path, also those that only the solve
knows; Cancel ends the solve process; a run over Studio's limits is refused before the solve and pointed to the command
line. The page's functions are checked by ``studio_model3d_rotating.cjs``, the page itself by
``tools/studio_browser/model3d_rotating_browser.mjs`` (by hand)."""
import copy
import csv
import io
import json
import re
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import Document, build_thermal3d_mesh, run  # noqa: E402
from simcase.studio import app, heat3d_transient, model3d_api, rotating3d_runs, solve_limits  # noqa: E402
from ten_node import field_at  # noqa: E402
from test_studio_em_acoustics3d import answer, decoded, started  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
ROTOR, BLADE = "rotating_overhung_rotor", "rotating_blade_oblique"


def example(name=ROTOR, size=None, **entry):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    p = next(iter(data["physics"].values()))
    p.update(entry)
    for key in [k for k, v in p.items() if v is None]:
        del p[key]
    if size:
        data["mesh"]["element_size"] = size
    return data


@pytest.fixture(scope="module")
def client():
    """One server for the file: the runs on one mesh share it, as a page's do."""
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def done(client, doc):
    run_id, status = started(client, doc)
    assert status["status"] == "done", status["error"]
    return run_id


def direct_of(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def done_beside_simcase(client, data):
    """The run and ``simcase.run`` of the same document, which this process solves while the server's own process does."""
    run_id = client.post("/api/model3d/run", json={"doc": data}).json()["run"]
    direct, t0 = direct_of(data), time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < 120, status
        time.sleep(0.05)
    assert status["status"] == "done", status
    return run_id, direct


def exports_and_a_probe(client, run_id, direct):
    text = client.get(f"/api/model3d/runs/{run_id}/export/campbell.csv").text
    assert "the frame that turns with the body" in text and "need not be the same mode" in text
    rows = list(csv.DictReader(line for line in io.StringIO(text) if not line.startswith("#")))
    assert len(rows) == 20 and [float(r["frequency_Hz"]) for r in rows] == direct.frequency.ravel().tolist()
    assert float(rows[4]["angular_velocity_rpm"]) == pytest.approx(15000)
    assert rows[0]["stationary_frequency_Hz"] == "" and rows[16]["stationary_direction"] == "forward"
    text = client.get(f"/api/model3d/runs/{run_id}/export/critical_speeds.csv").text
    rows = list(csv.DictReader(line for line in io.StringIO(text) if not line.startswith("#")))
    assert [float(r["angular_velocity_rad_s"]) for r in rows] == direct.critical_angular_velocity.tolist()
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [5, 5, 100], "mode": 1}).json()
    want = field_at(direct, probe["tetrahedron"], probe["point_m"], "mass_normalized_displacement", 0)      # between the corners too
    assert probe["mode_shape_magnitude"]["value"] == pytest.approx(np.sqrt((np.abs(want) ** 2).sum()), rel=1e-10)
    np.testing.assert_allclose(probe["static_displacement"]["value"],
                               field_at(direct, probe["tetrahedron"], probe["point_m"], "displacement"), rtol=1e-9)
    assert probe["frequency"]["value"] == direct.frequency[2][0]


@pytest.mark.parametrize("name", [ROTOR, BLADE])
def test_rs1_an_example_run_here_is_simcase_run(client, name):
    data = example(name)
    run_id, direct = done_beside_simcase(client, data)
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    s = direct.summary()
    assert [row["angular_velocity"] for row in values["speeds"]] == direct.angular_velocity.tolist()
    for key in ("frequency", "growth_rate", "whirl"):
        assert [row[key] for row in values["speeds"]] == getattr(direct, key).tolist(), key
    for row, want in zip(values["speeds"], s["speeds"]):
        seen = [m["stationary_frame"] for m in want["modes"]]
        assert row["stationary_frequency"] == [None if v is None else v["frequency"]["value"] for v in seen]
        assert row["stationary_direction"] == [None if v is None else v["direction"] for v in seen]
        reasons = [None if k is None else values["stationary_absent_reasons"][k] for k in row["stationary_absent"]]
        assert reasons == [m.get("stationary_frame_absent") for m in want["modes"]]
        assert row["mode_stable"] == [m["stable"] for m in want["modes"]] and row["stable"] == want["stable"]
    if name == ROTOR:
        assert [c["angular_velocity"] for c in values["critical_speeds"]] == direct.critical_angular_velocity.tolist()
    else:
        assert values["critical_speeds"] == [] and values["critical_speed_count"] == 0

    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert record["result"] == "mechanics-rotating-modes3d-run-v1" and "warnings" not in record
    nodes = model3d_api.runs.get(run_id).kept.surface["surface_nodes"]
    shapes = decoded(record["surface"]["rotating_mode_shapes"]).reshape(len(direct.frequency[0]), len(nodes), 3, 2)
    want = direct.mass_normalized_displacement[:, nodes]
    assert np.array_equal(shapes, np.stack([want.real, want.imag], axis=-1).astype(np.float32))
    static = decoded(record["surface"]["static_displacement"]).reshape(-1, 3)
    assert np.array_equal(static, direct.displacement[nodes].astype(np.float32))

    size = np.sqrt((np.abs(want) ** 2).sum(axis=2))
    shown = decoded(answer(client, run_id, "surface", mode=2)["values"])
    np.testing.assert_allclose(shown, size[1], rtol=1e-6)
    assert client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": 5}).json()["detail"] == "mode: 1 to 4"
    if name == ROTOR:                                       # RS5: with growing phase the saved shape turns as the whirl says
        turning = (shapes[..., 0, 0] * shapes[..., 1, 1] - shapes[..., 0, 1] * shapes[..., 1, 0]).sum(axis=1)
        assert np.array_equal(np.sign(turning), np.sign(values["speeds"][2]["whirl"])) and set(np.sign(turning)) == {1, -1}
        exports_and_a_probe(client, run_id, direct)


def test_rs6_a_run_without_shapes_keeps_its_surface_and_says_so(client):
    run_id = done(client, example(size="10 mm", element_order=1, mode_shape_speed=None, critical_speed_count=None))
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert "rotating_mode_shapes" not in record["surface"] and record["surface"]["field"] is None
    assert record["values"]["mode_shape_speed"] is None and record["values"]["critical_speeds"] == []
    reply = client.get(f"/api/model3d/runs/{run_id}/surface")
    assert reply.status_code == 400 and reply.json()["detail"] == rotating3d_runs.NO_SHAPES
    assert "none were asked for" in client.get(f"/api/model3d/runs/{run_id}/export/critical_speeds.csv").text


def test_rs9_the_warnings_of_the_reader_and_of_the_solve_are_kept(client):
    data = example(BLADE, static_deformation="small", element_order=1, mode_shape_speed=None,
                   angular_velocity="20000 rpm", prestress_supports={"z0": "fixed", "z1": "fixed"})
    run_id, direct = done_beside_simcase(client, data)
    want = [{"code": d.code, "path": d.path, "message": d.message, "acknowledged": d.acknowledged}
            for d in direct.doc.diagnostics if d.severity == "warning"]
    # the reader's, the mesh's (a blade 10 mm thick and 200 mm long on linear tetrahedra), the solve's
    assert [w["code"] for w in want] == ["W-PRESTRESS-SUPPORT-RELEASED", "W-P1-LOCKING", "W-LARGE-STATIC-DEFORMATION"]
    # the page words the mesh's from these two numbers (coarseWords of workspace-model3d-rotating.mjs)
    assert re.search(r"about [\d.e+-]+ elements across.*element_size of at most [\d.e+-]+ mm\b", want[1]["message"])
    assert client.get(f"/api/model3d/runs/{run_id}/record").json()["warnings"] == want
    for name in ("campbell.csv", "critical_speeds.csv"):       # a file that holds a frequency says what is wrong with it
        text = client.get(f"/api/model3d/runs/{run_id}/export/{name}").text
        assert [line.split(" ")[2] for line in text.splitlines() if line.startswith("# WARNING ")] == [w["code"] for w in want]


P = "physics.rotor"
BEFORE = {
    "a negative speed": (dict(angular_velocity="-10 rpm"), "E-DOMAIN", P + ".angular_velocity"),
    "a speed twice": (dict(angular_velocity={"unit": "rpm", "values": [1, 1]}), "E-DOMAIN", P + ".angular_velocity"),
    "a speed in Hz": (dict(angular_velocity="50 Hz"), "E-UNIT-NOT-ACCEPTED", P + ".angular_velocity"),
    "a zero axis": (dict(rotation_axis=[0, 0, 0]), "E-DOMAIN", P + ".rotation_axis"),
    "shapes at another speed": (dict(mode_shape_speed="1 rpm"), "E-DOMAIN", P + ".mode_shape_speed"),
    "critical speeds of the large form": (dict(static_deformation="large"), "E-CONTRACT", P + ".critical_speed_count"),
}


@pytest.mark.parametrize("name", BEFORE)
def test_rs10_a_refusal_before_the_run_has_the_kinds_words_and_path(client, name):
    changes, code, path = BEFORE[name]
    data = example(**changes)
    reply = client.post("/api/model3d/run", json={"doc": data})
    assert reply.status_code == 400 and reply.json()["path"] == path and reply.json()["code"] == code
    with pytest.raises(ValueError) as err:
        Document.from_dict(copy.deepcopy(data)).validate()
    assert reply.json()["detail"] in str(err.value) or str(err.value) in reply.json()["detail"]


@pytest.mark.parametrize("changes, code, path, words", [
    (dict(position=["0 mm", "5 mm", "0 mm"]), "E-CONTRACT", P + ".axisymmetric_rotor", "not axisymmetric"),
    (dict(rotation_axis=[0, 1, 0], axisymmetric_rotor=None, critical_speed_count=20, mode_shape_speed=None), "E-DOMAIN", P, "critical speed"),
    (dict(rotation_axis=[0, 1, 0], position=["5 mm", "5 mm", "20 cm"], axisymmetric_rotor=None, critical_speed_count=None,
          mode_shape_speed=None, static_deformation="large", angular_velocity="1e5 rad/s"), "E-DOMAIN", P, "static equilibrium"),
])
def test_rs10_a_refusal_that_the_mesh_or_the_solve_finds(client, changes, code, path, words):
    _run, status = started(client, example(size="10 mm", element_order=1, **changes))
    assert status["status"] == "error" and words in status["error"]["message"]
    assert (status["error"]["code"], status["error"]["path"]) == (code, path)


def test_rs11_cancel_ends_the_solve_process(client):
    data = example(angular_velocity={"unit": "rpm", "values": [100 * k for k in range(100)]}, mode_shape_speed=None)
    run_id = client.post("/api/model3d/run", json={"doc": data}).json()["run"]
    t0 = time.monotonic()
    while (process := model3d_api.runs.get(run_id).solve_process) is None:
        assert time.monotonic() - t0 < 60 and model3d_api.runs.get(run_id).status == "running"
        time.sleep(0.02)
    folder, t0 = model3d_api.runs.get(run_id).solve_dir, time.monotonic()
    reply = client.post(f"/api/model3d/runs/{run_id}/cancel").json()
    assert reply["cancelled"] and reply["solve"]["exited"] and not process.is_alive() and time.monotonic() - t0 < 2
    assert model3d_api.runs.get(run_id).result is None and not heat3d_transient.Path(folder).exists()
    done(client, example(size="10 mm", element_order=1, mode_shape_speed=None, critical_speed_count=None))


def test_rs12_a_run_over_the_limits_is_refused_before_the_solve(client, monkeypatch):
    monkeypatch.setattr(solve_limits, "MAXIMUM_SECONDS", 1.0)
    model3d_api.jobs.kept.clear()
    _run, status = started(client, example())
    message = status["error"]["message"]
    assert status["status"] == "error" and (status["error"]["code"], status["error"]["path"]) == ("E-MESH-COUNT", "mesh.element_size")
    assert "GB of memory" in message and " min and " in message and "fewer speeds" in message
    assert message.endswith("or run the document on the command line: simcase run model.json")
    assert model3d_api.runs.get(_run).solve_process is None
    reply = client.post("/api/model3d/run", json={"doc": example()})        # its mesh is kept now: refused at once
    assert reply.status_code == 400 and reply.json()["detail"] == message and reply.json()["path"] == "mesh.element_size"


@pytest.mark.parametrize("size, length, order", [("5 mm", 100, 2), ("5 mm", 100, 1)])
def test_the_envelope_is_that_of_the_factor(size, length, order):
    """The predicted row lengths are those of the factor that the engine's ordering gives."""
    from galerkin import QuadraticMesh3D
    from scipy import sparse
    from scipy.sparse.linalg import splu

    built = build_thermal3d_mesh(example(size=size))
    mesh = getattr(built, "mesh", built)
    rows = solve_limits.rows_of(mesh, order)
    n, total = len(rows), float(rows.sum()) - len(rows)          # without the diagonal
    solve = mesh if order == 1 else QuadraticMesh3D(mesh)
    assert n == solve.num_nodes
    t = np.asarray(solve.tets)
    k = t.shape[1]
    a = sparse.coo_matrix((np.full(t.size * k, -1.0), (np.repeat(t, k, axis=1).ravel(), np.tile(t, (1, k)).ravel())),
                          shape=(n, n)).tocsr()
    a.data[:] = -1.0
    a = a + sparse.diags(np.full(n, 1e3))
    from scipy.sparse.csgraph import reverse_cuthill_mckee
    q = reverse_cuthill_mckee(a, symmetric_mode=True)
    factor = splu(a[q][:, q].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    assert 0.5 * total < factor.L.nnz - n <= 1.05 * total
