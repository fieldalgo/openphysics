# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The server's CAD exports (cad_document_v12.md section 10): POST /api/model3d/cad/export/msh, vtu, csv and
bundle, their file names and refusals, and the reproduction bundle's bytes."""
import copy
import hashlib
import io
import json
import os
import shutil
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_export, cad_sweep

HERE = Path(__file__).parent
STUDY = json.loads((HERE / "cad_study_records.json").read_text())["records"]
STRUCTURE = json.loads((HERE / "cad_structure_records.json").read_text())["records"]
ALL = {**{f"study/{k}": v for k, v in STUDY.items()}, **{f"structure/{k}": v for k, v in STRUCTURE.items()}}


def client():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def node_stringify(value_text):
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is needed to compare with JSON.stringify")
    script = "process.stdout.write(JSON.stringify(JSON.parse(require('fs').readFileSync(0,'utf8'))))"
    return subprocess.run([node, "-e", script], input=value_text, capture_output=True, text=True, check=True).stdout


def test_records_are_written_as_json_stringify_writes_them():
    for path in (HERE / "cad_study_records.json", HERE / "cad_structure_records.json"):
        text = path.read_text()
        assert cad_export.js_json(json.loads(text)) == node_stringify(text), path.name


def test_json_stringify_edge_values():
    value = {"b": [1.0, -0.0, 1e21, 1e-7, 0.1, 2 ** 60, True, None, "é \"\\\n\x01"], "a": {}}
    assert cad_export.js_json(value) == node_stringify(json.dumps(value))


def test_file_names():
    assert cad_export.file_name({"name": "Plate 1/ü"}, "study7", "msh") == "Plate_1__-study7.msh"
    assert cad_export.file_name({"name": "a.b-c_d"}, None, "zip") == "a.b-c_d-steady.zip"
    assert cad_export.file_name({}, None, "csv") == "-steady.csv"


def unzip(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        return {i.filename: z.read(i) for i in z.infolist()}


@pytest.mark.parametrize("name", sorted(ALL))
def test_the_bundle_holds_the_manifest_the_document_and_the_record(name):
    record = ALL[name]
    file, media, data = cad_export.bundle(record)
    assert media == "application/zip" and file.endswith(".zip")
    files = unzip(data)
    assert list(files) == ["manifest.json", "document.json", "record.json"]
    assert files["document.json"].decode() == node_stringify(json.dumps(record["document"]))
    assert files["record.json"].decode() == node_stringify(json.dumps(record))
    manifest = json.loads(files["manifest.json"])
    assert list(manifest) == ["format", "version", "result", "study", "settings", "mesh_key", "versions",
                              "document_sha256"]
    assert manifest["format"] == "openphysics-cad-run" and manifest["version"] == 1
    assert manifest["document_sha256"] == hashlib.sha256(files["document.json"]).hexdigest()
    assert (manifest["result"], manifest["study"], manifest["settings"], manifest["mesh_key"], manifest["versions"]) \
        == (record["result"], record.get("study"), record["settings"], record["mesh_key"], record["versions"])
    assert cad_export.bundle(record)[2] == data                             # the same record, the same bytes


def test_the_csv_tables():
    record = STUDY["transient_heat"]
    name, media, data = cad_export.csv(record, "summary")
    assert media == "text/csv; charset=utf-8" and name == "Acceptance_part-study99.csv"
    assert data.decode() == cad_sweep.summary_csv(record)
    name, _, data = cad_export.csv(record, "time_series")
    assert name == "Acceptance_part-study99-time_series.csv" and data.decode() == cad_sweep.time_series_csv(record)
    refused = cad_export.csv(STUDY["electric"], "time_series")
    assert refused == {"ok": False, "code": "CAD_EXPORT", "refused": "This run has no time series.",
                       "params": {"reason": "maps"}}
    assert cad_export.csv(record, "sweep")["params"] == {"reason": "kind"}
    other = cad_export.csv(record, "other")          # a path refusal: path at the top, no params
    assert (other["code"], other["path"], "params" in other) == ("CAD_SCHEMA", "/table", False)


def without_maps(record):
    out = copy.deepcopy(record)
    out["maps"] = "discarded"
    out.pop("field", None)
    return out


def test_msh_is_write_cad_msh_and_refuses_a_record_without_maps(tmp_path):
    """The route's bytes are simcase.export.write_cad_msh's (test_export_cad_records.py reads them back)."""
    from gmshio import read_msh
    from simcase.export import write_cad_msh
    record = STUDY["electric"]
    name, _, data = cad_export.msh_of_record(record)
    assert name == "Acceptance_part-study99.msh"
    assert data == write_cad_msh(record, tmp_path / "mesh.msh").read_bytes()
    nodes = np.frombuffer(__import__("base64").b64decode(record["field"]["nodes_m"]), "<f8").reshape(-1, 3)
    assert np.array_equal(read_msh(tmp_path / "mesh.msh").points, nodes)
    assert cad_export.msh_of_record(without_maps(record))["params"] == {"reason": "maps"}
    assert cad_export.vtu(without_maps(record))["params"] == {"reason": "maps"}


def test_msh_refuses_a_name_the_writer_cannot_keep():
    record = copy.deepcopy(STUDY["electric"])
    faces = record["field"]["boundary_faces"]
    tag = next(iter(faces))
    faces['bad"name'] = faces.pop(tag)
    out = cad_export.msh_of_record(record)
    assert (out["code"], out["params"]) == ("CAD_EXPORT", {"reason": "name", "name": 'bad"name'})


def test_vtu_one_time_or_the_series():
    pytest.importorskip("meshio")
    record = STUDY["transient_heat"]
    name, media, data = cad_export.vtu(record, 1)
    assert name.endswith(".vtu") and data.startswith(b"<?xml")
    name, media, data = cad_export.vtu(record)
    files = unzip(data)
    assert name.endswith(".zip") and list(files) == ["fields_0.vtu", "fields_1.vtu", "fields_2.vtu", "fields.pvd"]
    for index in (3, -1, True, "1"):
        out = cad_export.vtu(record, index)
        assert (out["code"], out["path"], "params" in out) == ("CAD_SCHEMA", "/time_index", False), index
    assert cad_export.vtu(STUDY["electric"])[0].endswith(".vtu")
    assert cad_export.vtu(STUDY["electric"], -1)[2] == cad_export.vtu(STUDY["electric"])[2]
    assert cad_export.vtu(STUDY["electric"], 0)["path"] == "/time_index"


def test_each_route_answers_the_python_functions_bytes(tmp_path):
    """Section 10: the route's body is the file the Python function writes, format by format."""
    pytest.importorskip("meshio")
    from simcase.export import export_cad_record, write_cad_msh
    c = client()
    transient, electric = STUDY["transient_heat"], STUDY["electric"]
    cases = [("vtu", dict(record=transient), export_cad_record(transient, tmp_path / "a.zip")),
             ("vtu", dict(record=transient, time_index=2), export_cad_record(transient, tmp_path / "b.vtu", time_index=2)),
             ("vtu", dict(record=electric), export_cad_record(electric, tmp_path / "c.vtu")),
             ("msh", dict(record=electric), write_cad_msh(electric, tmp_path / "d.msh"))]
    for route, body, path in cases:
        r = c.post(f"/api/model3d/cad/export/{route}", json=body)
        assert r.status_code == 200 and r.content == path.read_bytes(), (route, path.name)
    r = c.post("/api/model3d/cad/export/csv", json=dict(record=transient, table="time_series"))
    assert r.content.decode() == cad_sweep.time_series_csv(transient)
    r = c.post("/api/model3d/cad/export/vtu", json=dict(record=transient, time_index=-1))
    assert (r.status_code, r.json()["code"], r.json()["path"]) == (200, "CAD_SCHEMA", "/time_index")


def test_an_export_body_over_the_limit_is_http_413(monkeypatch):
    from simcase.studio import model3d_api
    c = client()
    over = str(model3d_api.EXPORT_REQUEST_BYTES + 1)
    for route in ("msh", "vtu", "csv", "bundle"):                   # declared: refused before reading
        r = c.post(f"/api/model3d/cad/export/{route}", content=b"{}",
                   headers={"content-length": over, "content-type": "application/json"})
        assert r.status_code == 413, route
    monkeypatch.setattr(model3d_api, "EXPORT_REQUEST_BYTES", 1000)   # streamed without a length
    chunks = (b'{"record": "' + b"x" * 600, b"x" * 600 + b'"}')
    r = c.post("/api/model3d/cad/export/bundle", content=iter(chunks), headers={"content-type": "application/json"})
    assert r.status_code == 413
    r = c.post("/api/model3d/cad/export/bundle", content=iter([b'{"record": 1}']),
               headers={"content-type": "application/json"})
    assert r.status_code == 200 and r.json()["params"] == {"reason": "kind"}


def test_the_routes_answer_files_with_their_names():
    c = client()
    record = STUDY["transient_heat"]
    r = c.post("/api/model3d/cad/export/csv", json=dict(record=record, table="summary"))
    assert r.status_code == 200 and r.headers["content-disposition"] == 'attachment; filename="Acceptance_part-study99.csv"'
    assert r.content == cad_export.csv(record, "summary")[2]
    r = c.post("/api/model3d/cad/export/bundle", json=dict(record=record))
    assert r.content == cad_export.bundle(record)[2]
    r = c.post("/api/model3d/cad/export/msh", json=dict(record=record))
    assert r.content == cad_export.msh_of_record(record)[2]
    r = c.post("/api/model3d/cad/export/vtu", json=dict(record=without_maps(record)))
    assert r.json()["params"] == {"reason": "maps"} and "path" not in r.json()
    r = c.post("/api/model3d/cad/export/csv", json=dict(record=record, table="other"))
    assert (r.json()["code"], r.json()["path"], "params" in r.json()) == ("CAD_SCHEMA", "/table", False)
    assert c.post("/api/model3d/cad/export/csv", json=dict(record=record)).status_code == 400


def test_msh_of_a_document_is_the_msh_of_its_run():
    """{doc, study, h_mm} meshes as the run does: the same bytes as the MSH of the run's record."""
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")
    from simcase.studio import cad_mesh, cad_study

    class Jobs:
        def claim_slot(self, owner):
            return True

        def release_slot(self, owner):
            pass
    record = STUDY["electric"]
    doc, study, h = record["document"], record["study"], record["settings"]["h_mm"]
    cad_mesh._cache.clear()
    run = cad_study.run(doc, study, h, None, jobs=Jobs())
    assert run["ok"], run
    from_doc = cad_export.msh_of_document(doc, study, h, jobs=Jobs())
    assert from_doc[0] == "Acceptance_part-study99.msh"
    assert from_doc[2] == cad_export.msh_of_record(run["record"])[2]
    r = client().post("/api/model3d/cad/export/msh", json=dict(doc=doc, study=study, h_mm=h))
    assert r.content == from_doc[2]
