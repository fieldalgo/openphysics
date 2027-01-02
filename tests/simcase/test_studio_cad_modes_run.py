# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A modes study run end to end (cad_document_v17.md sections 3, 4, 6 and 7): the document through the CAD worker,
meshing, the solve, the record cad-modes-v1, its summary, and the exports that read it back (MSH, the VTU route,
simcase.export's VTU and XDMF).

These tests need the CAD worker; without it they are skipped, not passed."""
import base64
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

import cad_worker
from simcase import export
from simcase.studio import cad_export, cad_study, cad_sweep
from test_studio_cad_order2_limits import Jobs

HERE = Path(__file__).parent
BASE = json.loads((HERE / "cad_v17_modes.json").read_text(encoding="utf-8"))["base"]
STEEL = BASE["materials"][0]
VOLUME_M3 = 20e-3 * 10e-3 * 5e-3                      # the plate of the fixture's base, 20 x 10 x 5 mm


@pytest.fixture(scope="module", autouse=True)
def worker():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def document(order=1, count=4, conditions=None):
    doc = copy.deepcopy(BASE)
    if conditions is not None:
        doc["conditions"] = [c for c in doc["conditions"] if c["id"] in conditions]
    doc["studies"] = [dict(id="study7", name="Frequencies", kind="modes", count=count,
                           **({"element_order": 2} if order == 2 else {}))]
    return doc


def run(doc, h=2.0):
    checked = cad_study.check(doc, "study7", h, None)
    assert "refusal" not in checked, checked
    meshed = cad_study.mesh_run(checked, Jobs())
    assert "refusal" not in meshed, meshed
    solved = cad_study.solve(meshed["volume"], meshed["inputs"])
    assert solved.get("ok") is not False and "refused" not in solved, solved
    return cad_study.record("0" * 32, doc, checked["study"], meshed["built"], solved, checked["prepared"]["solid"],
                            meshed["meshes"])


@pytest.fixture(scope="module")
def records():
    return {order: run(document(order)) for order in (1, 2)}


def unpacked(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


@pytest.mark.parametrize("order", [1, 2])
def test_the_record_of_a_run(records, order):
    record = records[order]
    assert record["result"] == "cad-modes-v1" and record["study"] == "study7"
    values = record["values"]
    modes = values["modes"]
    frequencies = [m["frequency_hz"] for m in modes]
    assert len(modes) == 4 and all(math.isfinite(f) and f > 0 for f in frequencies) and frequencies == sorted(frequencies)
    assert all(m["relative_residual"] <= 1e-6 and len(m["effective_mass_kg"]) == 3 for m in modes)
    mass = STEEL["density"] * VOLUME_M3
    assert values["mass_kg"] == pytest.approx(mass, rel=1e-12)
    assert values["bodies"]["body3"]["volume_mm3"] == pytest.approx(1000.0, rel=1e-12)
    for axis in range(3):
        assert math.fsum(m["effective_mass_kg"][axis] for m in modes) <= values["mass_kg"] * (1 + 1e-9)
    assert values["unused_loads"] == ["bc12"]                  # the pressure; the temperatures are not loads here
    field, surface = record["field"], record["surface"]
    nodes = len(unpacked(field["nodes_m"], "<f8", 3))
    if order == 2:
        nodes += len(unpacked(field["quadratic_edges"], "<u4", 2))
        assert record["mesh"]["element_order"] == 2
    assert isinstance(field["mode_shapes"], list) and len(field["mode_shapes"]) == 4
    vertices = len(unpacked(surface["positions"], "<f4", 3)) if "positions" in surface else None
    for shape, shown in zip(field["mode_shapes"], surface["mode_shapes"]):
        phi = unpacked(shape, "<f8", 3)
        assert phi.shape == (nodes, 3)
        size = np.linalg.norm(phi, axis=1)
        assert size.max() == pytest.approx(1.0, rel=1e-12)
        top = np.flatnonzero(np.abs(phi).max(axis=1) == np.abs(phi).max())[0]
        assert phi.ravel()[np.argmax(np.abs(phi).ravel())] > 0 and top >= 0
        if vertices is not None:
            assert len(unpacked(shown, "<f4", 3)) == vertices
    assert "displacement_m" not in field and "von_mises_pa" not in field


def test_a_pressure_and_the_temperatures_do_not_change_the_frequencies(records):
    alone = run(document(1, conditions={"bc11"}))
    assert [m["frequency_hz"] for m in alone["values"]["modes"]] == \
        [m["frequency_hz"] for m in records[1]["values"]["modes"]]
    assert "unused_loads" not in alone["values"]


def test_the_summary(records):
    summary = cad_sweep.record_summary(records[2])
    assert summary[0] == ["element_order", 2]
    assert [k for k, _ in summary[1:]] == ["mode_1_hz", "mode_2_hz", "mode_3_hz", "mode_4_hz", "mass_kg"]
    assert [v for _, v in summary[1:5]] == [m["frequency_hz"] for m in records[2]["values"]["modes"]]


@pytest.mark.parametrize("order", [1, 2])
def test_the_exports_read_every_mode_back(records, order, tmp_path):
    import meshio
    record = records[order]
    frequencies = [m["frequency_hz"] for m in record["values"]["modes"]]
    vtu = export.export_cad_record(record, tmp_path / "modes.vtu", time_index=-1)
    mesh = meshio.read(vtu)
    assert [c.type for c in mesh.cells] == ["tetra10" if order == 2 else "tetra"]
    for n, shape in enumerate(record["field"]["mode_shapes"], 1):
        assert np.array_equal(mesh.point_data[f"mode_{n}"], unpacked(shape, "<f8", 3))
    data = export.read_field_data(vtu)
    assert data["frequency_hz"] == frequencies
    assert data["units"]["mode_1"] == "1" and "mode_<n>" in data["conventions"]["reading"]
    xdmf = export.export_cad_xdmf(record, tmp_path / "modes.xdmf")
    assert export.read_field_data(xdmf)["frequency_hz"] == frequencies
    with meshio.xdmf.TimeSeriesReader(xdmf) as reader:
        points, _ = reader.read_points_cells()
        _, point_data, _ = reader.read_data(0)
    assert np.array_equal(point_data["mode_4"], unpacked(record["field"]["mode_shapes"][3], "<f8", 3))
    name, media, body = cad_export.vtu(record, time_index=-1)          # the server's route: the same bytes
    assert name.endswith(".vtu") and media == "application/octet-stream" and body == vtu.read_bytes()
    msh = cad_export.msh_of_record(record)
    assert isinstance(msh, tuple) and msh[0].endswith(".msh") and msh[2].startswith(b"$MeshFormat")


URL = "/api/model3d/cad/runs"


@pytest.fixture
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app, cad_mesh, model3d_api
    cad_mesh._cache.clear()
    model3d_api._cad_runs.clear()
    return TestClient(app)


def wait(client, run, seconds=300, until=("done", "refused", "cancelled")):
    import time
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        reply = client.get(f"{URL}/{run}").json()
        if reply["status"] in until:
            return reply
        time.sleep(0.05)
    raise AssertionError(reply)


def test_the_job_route_answers_the_record_of_a_run(client, records):
    reply = client.post(URL, json={"doc": document(2), "study": "study7", "h_mm": 2.0}).json()
    assert reply["ok"], reply
    final = wait(client, reply["run"])
    assert final["status"] == "done", final
    assert final["record"]["values"] == records[2]["values"]
    assert final["record"]["field"]["mode_shapes"] == records[2]["field"]["mode_shapes"]


def test_cancel_ends_a_modes_run(client):
    import time
    reply = client.post(URL, json={"doc": document(2, count=12), "study": "study7", "h_mm": 0.6}).json()
    assert reply["ok"], reply
    wait(client, reply["run"], until=("running",))
    cancelled = client.post(f"{URL}/{reply['run']}/cancel").json()
    assert cancelled["status"] == "cancelled" and cancelled["code"] == "CAD_RUN_CANCELLED"
    from simcase.studio import model3d_api
    end = time.monotonic() + 30
    while model3d_api.jobs.child_running() and time.monotonic() < end:
        time.sleep(0.05)
    assert not model3d_api.jobs.child_running()


def test_the_estimate_route_answers_a_modes_study(client):
    reply = client.post("/api/model3d/cad/estimate", json={"doc": document(2), "study": "study7", "h_mm": 2.0}).json()
    assert reply["ok"], reply
    assert reply["tetrahedra"] > 0 and reply["memory_mb"] >= 145 and reply["time_s"] > 0


@pytest.mark.parametrize("order, kind", [(1, "modes"), (2, "modes_p2")])
def test_the_time_of_a_modes_study_is_from_its_count_and_its_volume(order, kind):
    """cad_document_v17.md section 6; a study that lists its one body has the same time, of that body's count."""
    from simcase.studio import cad_limits, cad_mesh
    doc, h = document(order), {1: 0.3, 2: 0.5}[order]
    out = cad_study.estimate(doc, "study7", h)
    checked = cad_study.check(doc, "study7", h, None)
    prepared = dict(checked["prepared"], doc=checked["model"])
    count, _ = cad_mesh.limits_before_meshing(prepared)
    time_s = cad_limits.modes_time_s(kind, count, cad_mesh.counted_volume(prepared))
    assert out["time_s"] == math.ceil(time_s * 10 - 1e-9) / 10 and out["time_margin"] == 1.2
    assert time_s > cad_limits.expected_time_s([kind], count, once=True) + 1
    doc["studies"][0]["bodies"] = [doc["bodies"][0]["body"]]
    assert cad_study.estimate(doc, "study7", h)["time_s"] == out["time_s"]
