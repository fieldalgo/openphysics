# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""/api/multiphysics/validate answers a physics type that is not a name with the reader's diagnostics.

studio_refusal gathered the physics types in a set, a TypeError for a list or an object: the route
answered 500 "Studio failed unexpectedly". A type that is not a name is now left to the reader, whose
diagnostics name it at its path; the reply is the route's refusal ({"ok": false, "diagnostics": [...]}).
"""
import copy

import pytest


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.fixture(scope="module")
def template(client):
    t = client.get("/api/multiphysics/template").json()
    return t.get("doc", t)


@pytest.mark.parametrize("value", [[], ["thermal.steady2d"], {}, {"a": 1}, 3, True, None])
def test_a_physics_type_that_is_not_a_name_is_refused_with_diagnostics(client, template, value):
    doc = copy.deepcopy(template)
    name = next(iter(doc["physics"]))
    doc["physics"][name]["type"] = value
    reply = client.post("/api/multiphysics/validate", json={"doc": doc})
    assert reply.status_code == 200, reply.text[:200]
    body = reply.json()
    assert body["ok"] is False and any(d["path"].startswith(f"physics.{name}") for d in body["diagnostics"]), body["diagnostics"]


def test_studio_refusal_skips_types_that_are_not_names_and_keeps_its_words():
    from simcase.studio import multiphysics_api
    tree = {"physics": {"a": {"type": []}, "b": {"type": {}}, "c": {"type": "thermal.steady2d"}}}
    assert multiphysics_api.studio_refusal(tree) is None
    tree["physics"]["d"] = {"type": "em.cavity3d"}
    assert multiphysics_api.studio_refusal(tree) == ("Studio runs heat transfer and optical modes in a multiphysics model; "
                                                    "this model also has em.cavity3d. Run it with simcase run.")
    one = {"physics": {"d": {"type": "em.cavity3d"}}}
    assert multiphysics_api.studio_refusal(one) == "This workspace does not run em.cavity3d documents. Run it with simcase run."


def test_studio_refusal_names_classic_studio_where_it_runs_the_document():
    from simcase import examples
    from simcase.studio import multiphysics_api
    classic = {name for name, tree in examples.EXAMPLES.items()
               if "classic Studio" in (multiphysics_api.studio_refusal(tree) or "")}
    assert classic == {"joule_temperature_regions", "transient_thermal_uniform", "transient_thermal_boundary",
                       "transient_thermal_regions"}
