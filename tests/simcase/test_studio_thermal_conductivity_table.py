# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's heat routes and a ``temperature_table`` thermal_conductivity (k(T)).

Registered before the implementation (S1): Studio's screens have no payload for a k(T) material yet, so the
server routes refuse it by name, before any job starts, as they first refused radiation and natural
convection. The 2D region routes (steady and transient) answer ``invalid_document`` with the path
``materials.<m>.thermal_conductivity``; the 3D run route answers 400 ``E-CONTRACT`` at that path, and the
builder's check reports the same refusal under Run. The other Studio heat tests are unchanged.
"""
import copy

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import examples  # noqa: E402
from simcase.studio import app, model3d_api  # noqa: E402

TABLE = {"model": "temperature_table", "temperature": {"unit": "K", "values": [250, 900]},
         "values": {"unit": "W/(m K)", "values": [45, 30]}}
WORDS = ("materials.steel.thermal_conductivity: Studio has no payload for a temperature table of "
         "thermal_conductivity yet; give one constant value such as \"2 W/(m K)\", or run the document with simcase")


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def tabled(name):
    doc = copy.deepcopy(examples.EXAMPLES[name])
    doc["materials"]["steel"]["thermal_conductivity"] = copy.deepcopy(TABLE)
    return doc


@pytest.mark.parametrize("name, route", [("thermal_regions", "/api/thermal/"),
                                         ("transient_thermal_regions", "/api/thermal/transient/")])
@pytest.mark.parametrize("action", ["validate", "run"])
def test_s1_the_2d_region_routes_refuse_a_table_by_name(client, name, route, action):
    reply = client.post(route + action, json={"doc": tabled(name), "client_revision": 3, "request_seq": 5})
    body = reply.json()
    print("R3", route + action, reply.status_code, body)
    error = body["error"]
    assert error["code"] == "invalid_document"
    assert error["path"] == "materials.steel.thermal_conductivity"
    assert error["message"] == WORDS


def slab3d():
    return {"openphysics": "0.3", "name": "k(T) slab",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
                "background": {"material": None},
                "features": [{"name": "slab", "type": "layers", "z0": 0,
                              "layers": [{"name": "slab", "thickness": 2, "material": "steel"}]}]}}},
            "materials": {"steel": {"thermal_conductivity": copy.deepcopy(TABLE)}},
            "physics": {"heat": {"type": "thermal.steady3d",
                                 "prescribed_temperature": {"x0": "300 K", "x1": "310 K"}}},
            "mesh": {"element_size": "1 mm"}}


def test_s1_the_3d_run_route_refuses_a_table_by_name(client):
    reply = client.post("/api/model3d/run", json={"doc": slab3d()})
    print("R3 /api/model3d/run", reply.status_code, reply.json())
    assert reply.status_code == 400
    assert reply.json() == {"detail": WORDS, "code": "E-CONTRACT", "path": "materials.steel.thermal_conductivity"}
    assert not model3d_api.runs.runs                 # no run started


def test_s1_the_3d_check_reports_the_run_refusal(client):
    reply = client.post("/api/model3d/check", json={"doc": slab3d()})
    assert reply.status_code == 200
    run = reply.json()["run"]
    print("R3 /api/model3d/check run", run)
    assert run == {"ok": False, "refused": WORDS, "code": "E-CONTRACT", "path": "materials.steel.thermal_conductivity"}
