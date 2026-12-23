# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The server's face geometry (cad_document_v16.md section 10, "Face geometry"): the replay request's key
``"face_geometry": true`` passes the worker's ``--face-geometry`` on, ``false`` or ``null`` is a plain replay, and any
other value is refused with ``CAD_SCHEMA`` at ``/face_geometry`` before the worker runs.

The plate of test_studio_cad_defeature.py has planes and holes (cylinders). The tests that replay need the CAD
worker; without it they are skipped, not passed.
"""
import pytest
import cad_worker
from test_studio_cad_defeature import plate


def replay(**body):
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app).post("/api/model3d/cad/replay", json=body).json()


@pytest.fixture(scope="module")
def built():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    return plate()


def test_the_route_passes_the_option_on_and_only_the_rows_gain_geometry(built):
    doc, _ = built
    plain = replay(doc=doc)
    reply = replay(doc=doc, face_geometry=True)
    assert plain["ok"] and reply["ok"], (plain, reply)
    rows, plain_rows = reply["bodies"][0]["face_table"], plain["bodies"][0]["face_table"]
    assert not any("geometry" in r for r in plain_rows)
    # each row is the plain row with `geometry` added, and only plane, cylinder, cone and sphere rows have it
    assert [{k: v for k, v in r.items() if k != "geometry"} for r in rows] == plain_rows
    assert {r["surface"] for r in rows if "geometry" in r} == {"plane", "cylinder"}
    assert all(("geometry" in r) == (r["surface"] in ("plane", "cylinder", "cone", "sphere")) for r in rows)
    radii = sorted({round(r["geometry"]["radius_mm"], 9) for r in rows if r["surface"] == "cylinder"})
    assert {1.0, 1.5, 2.0, 3.0} <= set(radii)                      # the plate's holes of 2, 3, 4 and 6 mm
    # the rest of the reply is the plain replay's
    strip = lambda r: {k: v for k, v in r.items() if k != "bodies"}
    assert strip(reply) == strip(plain)
    # false and null are the plain replay
    assert replay(doc=doc, face_geometry=False) == plain
    assert replay(doc=doc, face_geometry=None) == plain


@pytest.mark.parametrize("value", [1, 0, "true", [True], {"on": True}])
def test_a_value_not_true_or_false_is_refused_before_the_worker(monkeypatch, value):
    from simcase.studio import cad_replay
    # the worker is never asked: a missing worker would answer CAD_WORKER instead
    monkeypatch.setattr(cad_replay, "worker_path", lambda: None)
    doc = {"format": "openphysics-cad", "version": 16, "name": "empty", "unit": "mm", "next_id": 1, "files": [],
           "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    reply = replay(doc=doc, face_geometry=value)
    assert (reply["ok"], reply["code"], reply["path"]) == (False, "CAD_SCHEMA", "/face_geometry")
    assert replay(doc=doc, face_geometry=True)["code"] == "CAD_WORKER"
