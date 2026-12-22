# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 3 corpus cases that need the heat route (M5, M7, M8), run from the corpus.

Each case is read by its ID from cad_parametric_cases.json, the one source of its steps and
expected values. The heat steps run here through Studio's heat route; every other step runs in Node
exactly as in the Node runner (drivers/cad_parametric_driver.cjs, lib/cad_parametric_apply.cjs). The Node
runner skips these cases ("runs in pytest").
"""
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import cad_worker


pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402
import simcase  # noqa: E402
from simcase.studio import app  # noqa: E402

HERE = Path(__file__).parent
DRIVER = HERE / "drivers" / "cad_parametric_driver.cjs"
# The Studio modules the steps import: the imported simcase package's, so the installed-package run
# uses the installed wheel's (lib/cad_parametric_apply.cjs reads OPENPHYSICS_STUDIO_STATIC).
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))  # the worker for the Node driver too
CORPUS = json.loads((HERE / "cad_parametric_cases.json").read_text(encoding="utf-8"))
# The heat route's settings: inputs of the run, not expected values (the cases check codes, a
# meshed solve and the saved record's names).
SETTINGS = dict(h_mm=2, conductivity=10)


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    if not shutil.which("node"):
        pytest.skip("Node.js runs the corpus steps")


def node_step(case, at, doc=None):
    job = subprocess.run(["node", str(DRIVER), case, str(at)],
                         input="" if doc is None else json.dumps(doc), capture_output=True, text=True,
                         timeout=300, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    return json.loads(job.stdout)


def heat_request(doc):
    """The heat route's request for ``doc`` with the run's inputs (cad_document_v6.md section 9). A
    version 1-5 document takes the conductivity from the request. A version 6 or 7 document carries its own
    materials and refuses one in the request, so the same conductivity goes into the document as one
    material on every body, through track A's operations. The inputs are the same; only where the
    conductivity is written changes."""
    if doc.get("version", 0) < 6:
        return dict(doc=doc, **SETTINGS)
    job = subprocess.run(["node", str(DRIVER), "--material", str(SETTINGS["conductivity"])], input=json.dumps(doc),
                         capture_output=True, text=True, timeout=300, env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    return dict(doc=json.loads(job.stdout), h_mm=SETTINGS["h_mm"])


def run_case(case_id):
    """Run case_id's steps; return the heat records the case's heat steps made."""
    case = next(c for c in CORPUS["cases"] if c["id"] == case_id)
    assert case["runner"] == f"pytest:tests/simcase/{Path(__file__).name}::test_cad_parametric_{case_id.lower()}"
    client, doc, records = TestClient(app), node_step(case_id, "start"), []
    for at, step in enumerate(case["steps"]):
        if step["op"] == "heat":
            reply = client.post("/api/model3d/cad/heat", json=heat_request(doc)).json()
            if "code" in step:
                assert not reply["ok"] and reply["code"] == step["code"], reply
            else:
                assert step["mesh"] == "ok" and reply["ok"], reply
                records.append(reply["record"])
        elif step["op"] == "save_heat_record":
            assert records, "save_heat_record needs a heat record"
            record = records[-1]
            known = subprocess.run(["node", str(DRIVER), "--heat-type", record["result"]], capture_output=True,
                                   text=True, timeout=300, env=NODE_ENV)
            if json.loads(known.stdout) is not True:
                # cad_document_v6.md section 9: runs save cad-steady-heat-v4 records (v3 before version 13), read by track A
                pytest.skip(f"needs: Studio's reader of {record['result']} records (track A)")
            # Studio's reader of saved heat records takes it
            job = subprocess.run(["node", str(DRIVER), "--heat-record"],
                                 input=json.dumps(record), capture_output=True, text=True, timeout=300,
                                 env=NODE_ENV)
            assert job.returncode == 0 and json.loads(job.stdout) is True, job.stderr
            if step.get("no_internal_face_tags"):
                # The whole saved record, its embedded document included, names references only:
                # no merged-face or piece label and no internal tag `?<body>/<n>` anywhere in it.
                text = json.dumps(record)
                assert '"?' not in text and "/?" not in text and "?body" not in text
                named = {n for face in record["surface"]["faces"] for n in face["names"]}
                assert set(record["field"]["boundary_faces"]) == named
                assert all(not n.startswith("?") for n in named)
                assert set(record["values"]["outward_w"]) == {
                    f for c in doc["conditions"] for f in c["faces"]}
        else:
            doc = node_step(case_id, at, doc)
    return records


def test_cad_parametric_m5(native):
    run_case("M5")


def test_cad_parametric_m7(native):
    run_case("M7")


def test_cad_parametric_m8(native):
    run_case("M8")
