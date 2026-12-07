# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Studio's steady heat routes refuse radiation and natural convection by name (step 1, no payload yet).

Registered on 2026-12-07 before the results (HQ ``work/openphysics-studio-thermal-radiation-precheck.md``):

- P1: on the rectangle and region routes, a document with a nonempty ``radiation``, ``natural_convection``
  or both is ``invalid_document`` at ``physics.<name>.radiation`` (radiation first) or
  ``.natural_convection``, with the registered sentence: 200 (ok false) for validate, 400 for run, no job
  started. A wrong value (emissivity 1.5) keeps simcase's own refusal. An empty object is accepted.
- P2: ``export_fields`` refuses the three new layouts with the registered sentence.
- P3 (byte identity of documents without the keys) is checked against the base commit outside the suite;
  the existing Studio and export tests run unchanged.
"""

import copy

import numpy as np
import pytest

from simcase import Document, run
from simcase.export import NONLINEAR_HEAT_LAYOUTS, export_fields
from simcase.studio import thermal_api
from test_studio_region_http import assert_idle, client, example, post  # noqa: F401
from test_studio_steady_thermal_http import model

SENTENCE = ("Studio does not yet show radiation or natural convection in steady heat results; run this "
            "document with simcase")
RADIATION = {"emissivity": 0.8, "ambient_temperature": "300 K"}
NATURAL = {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "300 K"}
VARIANTS = {"radiation": ({"radiation": RADIATION}, "radiation"),
            "natural": ({"natural_convection": NATURAL}, "natural_convection"),
            "both": ({"radiation": RADIATION, "natural_convection": NATURAL}, "radiation")}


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


def physics_name(doc):
    return next(iter(doc["physics"]))


@pytest.mark.parametrize("variant", list(VARIANTS))
@pytest.mark.parametrize("route", list(ROUTES))
def test_p1_validate_and_run_refuse_by_name(client, route, variant):
    from simcase.studio import server
    keys, first = VARIANTS[variant]
    doc = ROUTES[route](keys)
    expected = {"code": "invalid_document", "message": SENTENCE, "path": f"physics.{physics_name(doc)}.{first}"}
    validate = post(client, doc, "validate", route="/api/thermal/")
    assert validate.status_code == 200 and validate.json()["ok"] is False
    assert validate.json()["error"] == expected
    records = dict(server._thermal_jobs._records)
    response = post(client, doc, "run", route="/api/thermal/")
    assert response.status_code == 400 and response.json()["error"] == expected
    assert_idle(server._thermal_jobs)
    assert server._thermal_jobs._records == records      # no job record made


@pytest.mark.parametrize("route", list(ROUTES))
def test_p1_a_wrong_value_keeps_simcase_s_refusal(client, route):
    doc = ROUTES[route]({"radiation": {**RADIATION, "emissivity": 1.5}})
    error = post(client, doc, "validate", route="/api/thermal/").json()["error"]
    assert error["code"] == "invalid_document" and error["message"] != SENTENCE
    assert "emissivity must be >= 0 and <= 1" in error["message"] and "E-DOMAIN" in error["message"]


@pytest.mark.parametrize("key", ["radiation", "natural_convection"])
@pytest.mark.parametrize("route", list(ROUTES))
def test_p1_an_empty_object_is_accepted(client, route, key):
    doc = ROUTES[route]({})
    next(iter(doc["physics"].values()))[key] = {}
    validate = post(client, doc, "validate", route="/api/thermal/")
    assert validate.status_code == 200 and validate.json()["ok"] is True


def test_p1_the_sentence_is_the_registered_one():
    assert thermal_api.NONLINEAR_REFUSAL == SENTENCE


def _saved(route, tmp_path):
    from test_thermal_radiation_natural_convection import ROUTES as DOCS
    result = run(Document.from_dict(DOCS[route]({"radiation": RADIATION})), verbose=False)
    out = tmp_path / route
    result.save(out)
    return out / "fields.npz"


@pytest.mark.parametrize("route, layout", [("rectangle", "thermal2d-p1-node-cell-boundary-v4"),
                                           ("regions", "thermal2d-p1-node-cell-regions-v3"),
                                           ("axisymmetric", "thermal-axisymmetric-p1-node-cell-regions-v3")])
def test_p2_export_refuses_the_new_layouts_by_name(route, layout, tmp_path):
    fields = _saved(route, tmp_path)
    assert str(np.load(fields, allow_pickle=False)["field_layout"]) == layout
    assert layout in NONLINEAR_HEAT_LAYOUTS
    sentence = (f"layout {layout!r} holds radiation and natural convection heat rates; its VTU export is not "
                "supported yet: read them from fields.npz")
    with pytest.raises(ValueError) as err:
        export_fields(fields, tmp_path / "out.vtu")
    assert str(err.value) == sentence
    assert not (tmp_path / "out.vtu").exists()
