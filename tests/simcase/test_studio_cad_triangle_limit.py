# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A model whose surfaces need more triangles than the worker samples (300,000, all bodies together) is refused
with that count and the limit, and no face is named (cad_document_v16.md section 21.1).

Six plates of 250 x 250 x 0.8 mm, 1.6 mm apart, at h 2.4 mm: every face samples well, and before, the refusal named
the last plate's start face as one the worker could not sample. The tests need the CAD worker; the server's test
also needs the compiled meshloom kernel. Without them they are skipped, not passed.
"""
import json
import os
import re
import subprocess

import pytest
import cad_enclosure_docs as E
import cad_worker

LIMIT = 300_000


def six_plates():
    commands, planes = [], []
    for i in range(6):
        planes.append(E.wp(i, i * (0.8 + 1.6)))
        commands += [E.rect(f"s{i}", f"wp{i}", 0, 0, 250, 250, f"p{i}_"), E.ext(f"e{i}", f"s{i}", f"body{i}", "new", 0.8)]
    return E.doc(commands, planes)


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def test_the_worker_refuses_by_the_count_not_at_a_face(worker):
    out = subprocess.run([worker, "--plc", "--h-mm=2.4"], input=json.dumps(six_plates()).encode(), capture_output=True,
                         timeout=600)
    reply = json.loads(out.stdout)
    assert reply["ok"] is False and reply["code"] == "CAD_MESH_UNSUPPORTED", reply
    params = reply["params"]
    assert params["reason"] == "triangles" and params["limit"] == LIMIT, params
    assert params["triangles"] > LIMIT and "conditions" not in params
    assert "face" not in params and not re.search(r"\bface\b", reply["refused"])


def test_the_server_passes_the_count_and_the_limit_on():
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    from simcase.studio import cad_mesh
    prepared, refusal = cad_mesh.prepare(six_plates(), 2.4, None)
    assert prepared is None and refusal["code"] == "CAD_MESH_UNSUPPORTED", refusal
    params = refusal["params"]
    assert params["reason"] == "triangles" and params["limit"] == LIMIT and params["triangles"] > LIMIT, params
    assert "face" not in params
