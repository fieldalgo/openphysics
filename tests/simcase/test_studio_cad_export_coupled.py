# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The exports of coupled CAD run records (cad_coupled_studies.md, "What a coupled run records"; contract
version 12 section 10 for the formats): a coupled Joule run (``cad-joule-v3``, a conductivity table, CJ1's bar)
and a thermo-structural run with the thermoelastic heat coupled (``cad-structural-v3``, CE7's body) each export
as the summary and time-series tables, VTU (a ZIP of one file per saved time, every field at its time), MSH and
the reproduction bundle, which opens to the same record. The files are read back with the independent readers
of ``cad_export_readers.py`` and compared with the record's arrays.

The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are skipped, not passed."""
import base64
import functools
import hashlib
import io
import json
import zipfile

import numpy as np
import pytest

import cad_export_readers as readers
import test_cad_coupling_runner as CR
from simcase.studio import cad_export

KINDS = {"joule": "cad-joule-v3", "thermoelastic": "cad-structural-v3"}


def unpacked(text, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype="<f8")
    return out if width is None else out.reshape(-1, width)


@functools.lru_cache(maxsize=None)
def record(kind):
    """The record of one coupled run: CJ1's bar with its conductivity table over 50 steps at h 2 mm, or CE7's
    body with the thermoelastic heat over its 10 steps at h 2 mm."""
    case = CR.CASES["CJ1" if kind == "joule" else "CE7"]
    model = CR.Model(case)
    for step in case["steps"]:
        if step["op"] in CR.EDITS:
            getattr(model, step["op"])(step)
    if kind == "joule":
        study = {"kind": "joule", "initial_kelvin": 300.0, "time": {"end_s": 1000.0, "steps": 50, "save_every": 5},
                 "coupling": {"tolerance_k": 1e-9}}
        reply, _ = model.reply(study, 2, jobs=CR.Jobs())
    else:
        (step,) = [s for s in case["steps"] if s.get("label") == "coupled"]
        reply, _ = model.reply(step["study"], step["h_mm"], step["also_studies"], jobs=CR.Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    return reply["record"]


@pytest.fixture
def native():
    CR.native.__wrapped__()


@pytest.fixture(params=sorted(KINDS))
def coupled(request, native):
    return request.param, record(request.param)


def test_a_coupled_run_writes_its_kind_and_keeps_fields_at_every_saved_time(coupled):
    kind, rec = coupled
    assert rec["result"] == KINDS[kind] and rec["maps"] == "kept"
    field = rec["field"]
    saved = len(field["saved_s"])
    assert saved > 1 and len(field["temperature_k"]) == saved
    if kind == "thermoelastic":
        for key in ("displacement_m", "von_mises_pa", "principal_stress_pa"):
            assert isinstance(field[key], list) and len(field[key]) == saved, key


def test_the_summary_and_time_series_tables(coupled):
    kind, rec = coupled
    name, media, data = cad_export.csv(rec, "summary")
    header, body = readers.read_csv(data)
    assert header == ["name", "value"]
    rows = dict(body)
    v = rec["values"]
    iterations = v["coupling"]["iterations"]
    assert float(rows["coupling/iterations"]) == (max(iterations) if isinstance(iterations, list) else iterations)
    if kind == "thermoelastic":
        s = v["structure"]
        assert float(rows["thermal_strain_min"]) == s["thermal_strain_min"]
        assert float(rows["thermal_strain_max"]) == s["thermal_strain_max"]
    name, media, data = cad_export.csv(rec, "time_series")
    header, body = readers.read_csv(data)
    heat = v["heat"]
    assert name.endswith("-time_series.csv") and header[0] == "time_s" and len(body) == len(heat["times_s"])
    assert [float(r[0]) for r in body] == heat["times_s"]


def test_vtu_writes_every_saved_time_with_its_fields(coupled):
    pytest.importorskip("meshio")
    kind, rec = coupled
    field = rec["field"]
    nodes = unpacked(field["nodes_m"], 3)
    name, media, data = cad_export.vtu(rec)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        files = {i.filename: z.read(i) for i in z.infolist()}
    saved = field["saved_s"]
    assert name.endswith(".zip") and sorted(files) == sorted([f"fields_{k}.vtu" for k in range(len(saved))] + ["fields.pvd"])
    assert [t for t, _ in readers.read_pvd(files["fields.pvd"].decode())] == [float(t) for t in saved]
    for k in range(len(saved)):
        got = readers.read_vtu(files[f"fields_{k}.vtu"].decode())
        assert np.array_equal(got["points"], nodes)
        assert np.array_equal(got["point_data"]["temperature"], unpacked(field["temperature_k"][k]))
        if kind == "thermoelastic":
            assert np.array_equal(got["point_data"]["displacement"], unpacked(field["displacement_m"][k], 3))
            assert np.array_equal(got["cell_data"]["von_mises_stress"], unpacked(field["von_mises_pa"][k]))
            principal = unpacked(field["principal_stress_pa"][k], 3)
            for j in range(3):
                assert np.array_equal(got["cell_data"][f"principal_stress_{j + 1}"], principal[:, j])
        else:
            current = field["current_density_a_m2"]
            current = current[k] if isinstance(current, list) else current
            assert np.array_equal(got["cell_data"]["current_density"], unpacked(current, 3))
    # one saved time alone: the same file as in the ZIP
    one = cad_export.vtu(rec, len(saved) - 1)
    assert one[0].endswith(".vtu") and one[2] == files[f"fields_{len(saved) - 1}.vtu"]


def test_msh_is_the_records_mesh(coupled):
    kind, rec = coupled
    field = rec["field"]
    name, media, data = cad_export.msh_of_record(rec)
    mesh = readers.msh_mesh(readers.read_msh(data.decode()))
    assert name.endswith(".msh")
    assert np.array_equal(mesh["nodes"], unpacked(field["nodes_m"], 3))
    tets = np.frombuffer(base64.b64decode(field["tetrahedra"]), dtype="<u4").reshape(-1, 4)
    assert np.array_equal(mesh["tetrahedra"], tets.astype(np.int64))
    assert sorted(mesh["faces"]) == sorted(field["boundary_faces"])


def test_the_bundle_opens_to_the_same_record(coupled):
    kind, rec = coupled
    name, media, data = cad_export.bundle(rec)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        files = {i.filename: z.read(i) for i in z.infolist()}
    assert list(files) == ["manifest.json", "document.json", "record.json"]
    manifest = json.loads(files["manifest.json"])
    assert manifest["result"] == KINDS[kind]
    assert manifest["document_sha256"] == hashlib.sha256(files["document.json"]).hexdigest()
    assert json.loads(files["record.json"]) == json.loads(json.dumps(rec))
    assert json.loads(files["document.json"]) == json.loads(json.dumps(rec["document"]))


def test_each_route_answers_the_functions_bytes(coupled):
    pytest.importorskip("meshio")
    kind, rec = coupled
    c = CR.client()
    for route, body, made in (("csv", dict(record=rec, table="summary"), cad_export.csv(rec, "summary")),
                              ("vtu", dict(record=rec), cad_export.vtu(rec)),
                              ("msh", dict(record=rec), cad_export.msh_of_record(rec)),
                              ("bundle", dict(record=rec), cad_export.bundle(rec))):
        r = c.post(f"/api/model3d/cad/export/{route}", json=body)
        assert r.status_code == 200 and r.content == made[2], route
