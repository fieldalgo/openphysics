# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Studio's steady 2D heat routes run radiation and natural convection documents (server side).

A rectangle document with a nonempty ``radiation`` or ``natural_convection`` gives the pair
(``thermal.steady2d-result-v5``, ``thermal2d-p1-node-cell-boundary-v4``) and the payload
``studio-thermal-steady-v3``; a planar region document gives (``thermal.steady2d-regions-result-v3``,
``thermal2d-p1-node-cell-regions-v3``) and ``studio-thermal-steady-regions-v3``. Each payload holds the
arrays of the v2 payload plus ``outward_radiative_heat_rate_per_depth`` and
``outward_natural_convective_heat_rate_per_depth`` (W/m, nodes), each only when its key is given.

- Every array of the payload equals the same document run by simcase directly, value for value, and the
  summary's radiative and natural convective totals are simcase's.
- A document without the keys keeps its pair and payload format.
- The capabilities advertise the new pairs and payload formats after the earlier ones, and the shipped
  ``thermal.js`` takes both the capabilities and the new payloads (checked with Node, skipped without it).
"""

import copy
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, run
from simcase.studio import thermal_api, thermal_regions_api
from test_studio_region_http import assert_idle, client, example, finished, post  # noqa: F401
from test_studio_steady_thermal_http import model

# The shipped client of the imported package (the source tree in a checkout, site-packages when installed).
THERMAL_JS = Path(simcase.__file__).resolve().parent / "studio" / "static" / "thermal.js"
RADIATION = {"emissivity": 0.8, "ambient_temperature": "300 K"}
NATURAL = {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "300 K"}
VARIANTS = {"radiation": {"radiation": RADIATION}, "natural": {"natural_convection": NATURAL},
            "both": {"radiation": RADIATION, "natural_convection": NATURAL}}
ARRAY = {"radiation": "outward_radiative_heat_rate_per_depth",
         "natural_convection": "outward_natural_convective_heat_rate_per_depth"}


def rectangle(keys):
    doc = model(boundary=True)
    p = next(iter(doc["physics"].values()))
    for key, value in keys.items():
        p[key] = {"top": copy.deepcopy(value)}
    return doc


def regions(keys):
    doc = example("thermal_regions")
    p = doc["physics"]["heat1"]
    tag = next(iter(p["convection"]))
    for key, value in keys.items():
        p[key] = {tag: copy.deepcopy(value)}
    return doc


ROUTES = {"rectangle": rectangle, "regions": regions}
NEW = {"rectangle": (thermal_api.V3, thermal_api.PAYLOAD_V3),
       "regions": (thermal_regions_api.STEADY_PAIR_V3, thermal_regions_api.STEADY_PAYLOAD_V3)}
OLD = {"rectangle": (thermal_api.V2, thermal_api.PAYLOAD),
       "regions": (thermal_regions_api.STEADY_PAIR, thermal_regions_api.STEADY_PAYLOAD)}


def payload_of(client, doc):
    identity, status = finished(client, doc)
    assert status["status"] == "done", status
    reply = client.get("/api/jobs/" + identity["job"] + "/result")
    assert reply.status_code == 200, reply.text
    return reply.json()


@pytest.mark.parametrize("variant", list(VARIANTS))
@pytest.mark.parametrize("route", list(ROUTES))
def test_a_document_with_the_keys_runs_and_its_arrays_are_simcase_s(client, route, variant):
    from simcase.studio import server
    keys = VARIANTS[variant]
    doc = ROUTES[route](keys)
    validate = post(client, doc, "validate", route="/api/thermal/")
    assert validate.status_code == 200 and validate.json()["ok"] is True, validate.text
    payload = payload_of(client, doc)
    assert_idle(server._thermal_jobs)
    pair, form = NEW[route]
    assert (payload["result_format"], payload["field_layout"]) == pair and payload["payload_format"] == form
    direct = run(Document.from_dict(doc), verbose=False)
    assert (direct.result_format, direct.field_layout) == pair
    base = thermal_api.BASE_FIELDS + thermal_api.BOUNDARY_FIELDS
    expected = set(base) | {ARRAY[k] for k in keys} | ({"triangle_regions"} if route == "regions" else set())
    assert set(payload["arrays"]) == expected
    for key in expected - {"triangle_regions"}:
        assert payload["arrays"][key] == np.asarray(getattr(direct, thermal_api.PROPERTIES.get(key, key))).tolist(), key
    summary = direct.summary()
    for key, array in ARRAY.items():
        if key in keys:
            assert payload["summary"][array] == json.loads(json.dumps(summary[array])), array
            assert payload["summary"]["field_units"][array] == "W/m"
            assert payload["summary"]["field_locations"][array] == "nodes"
        else:
            assert array not in payload["summary"] and array not in payload["arrays"]


@pytest.mark.parametrize("route", list(ROUTES))
def test_a_document_without_the_keys_keeps_its_pair_and_payload(client, route):
    payload = payload_of(client, ROUTES[route]({}))
    pair, form = OLD[route]
    assert (payload["result_format"], payload["field_layout"]) == pair and payload["payload_format"] == form
    assert not set(ARRAY.values()) & set(payload["arrays"])


@pytest.mark.parametrize("key", ["radiation", "natural_convection"])
@pytest.mark.parametrize("route", list(ROUTES))
def test_an_empty_object_is_the_same_as_no_key(client, route, key):
    doc = ROUTES[route]({})
    next(iter(doc["physics"].values()))[key] = {}
    payload = payload_of(client, doc)
    assert payload["payload_format"] == OLD[route][1]


def test_the_capabilities_advertise_the_new_pairs_after_the_earlier_ones(client):
    caps = client.get("/api/capabilities").json()["thermal.steady2d"]
    assert list(zip(caps["result_formats"], caps["field_layouts"])) == [thermal_api.V1, thermal_api.V2,
                                                                         thermal_api.V3]
    regions_ = caps["regions"]
    assert list(zip(regions_["result_formats"], regions_["field_layouts"])) == [
        thermal_regions_api.STEADY_PAIR, thermal_regions_api.STEADY_PAIR_V3]
    assert regions_["payload_formats"] == [thermal_regions_api.STEADY_PAYLOAD, thermal_regions_api.STEADY_PAYLOAD_V3]


NODE_CHECK = r"""
const T=require(process.argv[1]);
let text='';process.stdin.on('data',d=>text+=d).on('end',()=>{
  const {payload:p,caps}=JSON.parse(text);
  const out={capability:T.capability(caps)!==null,regions:T.regionCapability(caps['thermal.steady2d'].regions)!==null};
  try{const r=(p.arrays.triangle_regions?T.validateRegionPayload:T.validatePayload)(p,null);
    out.payload='accepted';out.arrays=Object.keys(r.arrays).sort();}
  catch(e){out.payload='refused: '+e.message;}
  console.log(JSON.stringify(out));
});
"""


def node_check(payload, caps):
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; the payload is checked by the server tests above")
    done = subprocess.run([node, "-e", NODE_CHECK, str(THERMAL_JS)], input=json.dumps({"payload": payload, "caps": caps}),
                          capture_output=True, text=True, timeout=60, check=True)
    return json.loads(done.stdout)


@pytest.mark.parametrize("variant", list(VARIANTS))
@pytest.mark.parametrize("route", list(ROUTES))
def test_the_shipped_client_takes_the_capabilities_and_the_new_payloads(client, route, variant):
    payload = payload_of(client, ROUTES[route](VARIANTS[variant]))
    got = node_check(payload, client.get("/api/capabilities").json())
    assert got["capability"] is True and got["regions"] is True
    assert got["payload"] == "accepted", got
    expected = set(payload["arrays"]) - {"triangle_regions"}
    assert set(got["arrays"]) == expected


@pytest.mark.parametrize("route", list(ROUTES))
def test_the_shipped_client_still_takes_a_payload_without_the_keys(client, route):
    payload = payload_of(client, ROUTES[route]({}))
    assert node_check(payload, client.get("/api/capabilities").json())["payload"] == "accepted"
