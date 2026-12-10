# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The STEP routes with the pinned protocol 7 worker (cad_document_v7.md sections 4, 9 and 10).

The corpus ring (r 10-15 mm, 2 mm tall) is exported through the export route and listed back
through the list route; its measures are compared with the ring's exact volume and area, which do
not come from the worker: V = pi (15^2 - 10^2) 2 mm^3, A = 2 pi (10 + 15) 2 + 2 pi (15^2 - 10^2) mm^2.
"""
import hashlib
import json
import math
import os
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app

CORPUS = json.loads((Path(__file__).parent / "cad_analysis_cases.json").read_text(encoding="utf-8"))
VOLUME = math.pi * (15**2 - 10**2) * 2
AREA = 2 * math.pi * (10 + 15) * 2 + 2 * math.pi * (15**2 - 10**2)


@pytest.fixture
def client(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))
    return TestClient(app)


def test_an_exported_ring_lists_back_with_its_exact_measures(client):
    doc = CORPUS["fixtures"]["ring"]
    exported = client.post("/api/model3d/cad/step-export", json={"doc": doc}).json()
    assert exported["ok"] is True, exported
    encoded = exported["text"].encode()
    assert exported["sha256"] == hashlib.sha256(encoded).hexdigest() and exported["bytes"] == len(encoded)
    again = client.post("/api/model3d/cad/step-export", json={"doc": doc}).json()
    assert again["text"] == exported["text"]                        # section 9: the same model, the same bytes
    listed = client.post("/api/model3d/cad/step-list", json={"name": "ring.step", "text": exported["text"]}).json()
    assert listed["ok"] is True, listed
    assert (listed["sha256"], listed["bytes"]) == (exported["sha256"], exported["bytes"])
    (solid,) = listed["solids"]
    # section 9: one product holds the bodies, so the solid is the first child of the one root product
    assert solid["closed"] is True and solid["faces"] == 4 and solid["occurrence"] == [0]
    assert solid["measure"]["volume"] == pytest.approx(VOLUME, rel=1e-9)
    assert solid["measure"]["area"] == pytest.approx(AREA, rel=1e-9)
    assert solid["measure"]["bbox"] == {"min": pytest.approx([-15, 0, -15], abs=1e-9),
                                        "max": pytest.approx([15, 2, 15], abs=1e-9)}


def test_a_file_that_is_not_step_is_a_read_refusal(client):
    reply = client.post("/api/model3d/cad/step-list", json={"name": "a.step", "text": "not a STEP file\n"}).json()
    assert reply["ok"] is False and reply["code"] == "CAD_IMPORT"
    assert reply["params"]["reason"] == "read"
