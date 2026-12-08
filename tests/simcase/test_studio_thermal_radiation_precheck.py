# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady heat documents with radiation or natural convection on Studio's routes: what stays from step 1.

Step 1 (registered on 2026-12-07 before the results) refused such documents on the rectangle and region
routes; the routes now run them (``test_studio_thermal_2d_heat_rates.py``). What stays:

- A wrong value (emissivity 1.5) keeps simcase's own refusal, and an empty object is accepted.
- P2: ``export_fields`` refuses the three new layouts with the registered sentence.
"""

import copy

import numpy as np
import pytest

from simcase import Document, run
from simcase.export import NONLINEAR_HEAT_LAYOUTS, export_fields
from test_studio_region_http import client, example, post  # noqa: F401
from test_studio_steady_thermal_http import model

RADIATION = {"emissivity": 0.8, "ambient_temperature": "300 K"}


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


@pytest.mark.parametrize("route", list(ROUTES))
def test_p1_a_wrong_value_keeps_simcase_s_refusal(client, route):
    doc = ROUTES[route]({"radiation": {**RADIATION, "emissivity": 1.5}})
    error = post(client, doc, "validate", route="/api/thermal/").json()["error"]
    assert error["code"] == "invalid_document"
    assert "emissivity must be >= 0 and <= 1" in error["message"] and "E-DOMAIN" in error["message"]


@pytest.mark.parametrize("key", ["radiation", "natural_convection"])
@pytest.mark.parametrize("route", list(ROUTES))
def test_p1_an_empty_object_is_accepted(client, route, key):
    doc = ROUTES[route]({})
    next(iter(doc["physics"].values()))[key] = {}
    validate = post(client, doc, "validate", route="/api/thermal/")
    assert validate.status_code == 200 and validate.json()["ok"] is True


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
