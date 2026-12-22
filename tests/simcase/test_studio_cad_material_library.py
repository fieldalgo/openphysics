# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""GET /api/model3d/cad/materials: only what physmat holds, each value with its source and temperature.

The values are compared with physmat itself, not with copied numbers. As an independent check, the
Hust and Lankford law for aluminium at physmat's default RRR = 100 is within 2 % of the handbook
conductivity of pure aluminium at 300 K, 237 W/(m K) (Incropera and DeWitt, Table A.1).
"""

import math

import pytest

import physmat


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def offered(reply):
    return {m["name"]: m for m in reply["materials"]}


def test_every_offered_value_is_physmat_s_with_its_source(client):
    reply = client.get("/api/model3d/cad/materials").json()
    assert reply["temperature_k"] == 300.0
    names = offered(reply)
    assert set(names) == {"physmat:" + n for n in physmat.names()
                          if "thermal_conductivity" in physmat.material(n).properties}
    cad_keys = {"youngs_modulus": "young_modulus"}
    for name, entry in names.items():
        m = physmat.material(name.removeprefix("physmat:"))
        for key, prop in m.properties.items():
            cad = cad_keys.get(key, key)
            if cad not in ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity",
                           "young_modulus", "poisson_ratio", "thermal_expansion"):
                assert cad not in entry["properties"]
                continue
            got = entry["properties"][cad]
            assert got["value"] == float(m.property(key, temperature=300.0)), (name, key)
            assert got["source"] == prop.source
        for cad, why in entry["missing"].items():
            assert why == "not in physmat" and cad not in entry["properties"]


def test_air_is_left_out_because_physmat_has_no_conductivity_for_it(client):
    reply = client.get("/api/model3d/cad/materials").json()
    left = {m["name"]: m["reason"] for m in reply["left_out"]}
    assert left["physmat:standard_air"] == "no thermal conductivity in physmat"
    assert "physmat:standard_air" not in offered(reply)


def test_a_temperature_law_is_evaluated_at_the_asked_temperature_and_says_so(client):
    at300 = offered(client.get("/api/model3d/cad/materials").json())["physmat:Al"]["properties"]
    at600 = offered(client.get("/api/model3d/cad/materials", params={"temperature_k": 600}).json())["physmat:Al"]["properties"]
    k300, k600 = at300["thermal_conductivity"], at600["thermal_conductivity"]
    assert (k300["temperature_basis"], k300["temperature_k"]) == ("law", 300.0)
    assert (k600["temperature_basis"], k600["temperature_k"]) == ("law", 600.0)
    assert k600["value"] == float(physmat.material("Al").property("thermal_conductivity", temperature=600.0))
    assert abs(k300["value"] - 237.0) / 237.0 < 0.02
    assert k600["value"] < k300["value"]
    # a fixed value keeps the temperature its source states, whatever is asked
    assert at600["electrical_conductivity"] == at300["electrical_conductivity"]
    assert (at300["electrical_conductivity"]["temperature_basis"], at300["electrical_conductivity"]["temperature_k"]) == ("source", 300.0)
    assert (at300["density"]["temperature_basis"], at300["density"]["temperature_k"]) == (None, None)


def test_units_are_the_cad_document_s(client):
    si = offered(client.get("/api/model3d/cad/materials").json())["physmat:SiO2"]["properties"]
    assert {k: v["unit"] for k, v in si.items()} == {
        "thermal_conductivity": "W/(m·K)", "density": "kg/m³", "specific_heat": "J/(kg·K)",
        "young_modulus": "Pa", "poisson_ratio": "", "thermal_expansion": "1/K"}


@pytest.mark.parametrize("t", ["0", "0.5", "3001", "nan", "inf", "-300"])
def test_a_temperature_outside_1_to_3000_k_is_refused_in_words(client, t):
    reply = client.get("/api/model3d/cad/materials", params={"temperature_k": t})
    assert reply.status_code == 422
    assert reply.json()["detail"] == "temperature_k is the temperature in K at which a law is evaluated, from 1 to 3000"


def test_every_value_is_finite(client):
    for entry in client.get("/api/model3d/cad/materials").json()["materials"]:
        assert all(math.isfinite(p["value"]) for p in entry["properties"].values())
