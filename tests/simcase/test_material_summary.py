# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The ``materials`` of a 3D summary hold a complex material value as a complex value object.

The reader holds ``relative_permittivity`` complex (``3.3`` reads as ``3.3+0j``) also when the run does not read
it (``I-UNUSED-PROPERTY``); before, the summary of every 3D kind that writes ``materials`` failed on it.
"""

import copy
import importlib

import pytest

from simcase import Document, run
from simcase.results_common import dumps_summary, material_summary


def _doc():
    return {"openphysics": "0.3", "name": "slab with an unused permittivity",
            "geometry": {"version": 1, "components": {"slab": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": "a", "thickness": 0.25, "material": "m"},
                    {"name": "b", "thickness": 0.25, "material": "n"}]}]}}},
            "materials": {"m": {"thermal_conductivity": "2 W/(m K)", "relative_permittivity": 3.3},
                          "n": {"thermal_conductivity": "4 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d",
                                 "prescribed_temperature": {"z0": "300 K", "z1": "310 K"}}},
            "mesh": {"element_size": "0.5 mm"}}


def test_a_complex_material_value_is_written_as_a_complex_value_object():
    doc = Document.from_dict(_doc())
    assert doc.si["materials"]["m"]["relative_permittivity"] == complex(3.3)
    summary = run(doc, verbose=False).summary()
    assert summary["materials"]["m"]["relative_permittivity"] == {
        "re": 3.3, "im": 0.0, "unit": "1", "time_convention": "exp(-i omega t)"}
    assert summary["materials"]["m"]["thermal_conductivity"] == {"value": 2.0, "unit": "W/(m K)"}


def test_real_values_and_models_are_written_as_before():
    table = {"model": "temperature_table", "temperature": [300.0, 400.0], "values": [2.0, 3.0]}
    out = material_summary({"m": {"thermal_conductivity": 2.0, "poisson_ratio": 0.3}, "t": {"thermal_conductivity": table}})
    assert out == {"m": {"thermal_conductivity": {"value": 2.0, "unit": "W/(m K)"},
                         "poisson_ratio": {"value": 0.3, "unit": "1"}},
                   "t": {"thermal_conductivity": table}}
    assert out["t"]["thermal_conductivity"] is not table


# ----------------------------------------------------------------------------- every summary site
# Registered 2026-12-19: six summary sites built ``materials`` with their own expression and raised TypeError on a
# complex value (reproduced on the nine kinds below); one document per site, with relative_permittivity 3.3 added
# to every material. Real-valued summaries are byte-identical to the old expression (checked over the example
# documents when the sites were switched).

COMPLEX = {"re": 3.3, "im": 0.0, "unit": "1", "time_convention": "exp(-i omega t)"}


def _example(module, name):
    return getattr(importlib.import_module(f"simcase.{module}"), name)


def _from_test(module, builder):
    pytest.importorskip("meshloom")
    return getattr(importlib.import_module(module), builder)()


SITES = {
    "mechanics_nonlinear3d": lambda: _example("mechanics_nonlinear3d_examples", "PLASTICITY_BAR_CYCLE"),
    "mechanics_regions": lambda: _example("mechanics_examples", "ELASTIC_REGIONS"),
    "thermal_regions": lambda: _example("thermal_examples", "THERMAL_REGIONS"),
    "transient_regions": lambda: _example("thermal_examples", "TRANSIENT_THERMAL_REGIONS"),
    "mechanics_transient3d": lambda: _from_test("test_mechanics_transient_thermoelastic3d", "card1_transient"),
    "joule3d": lambda: _from_test("test_joule_transient3d", "bar"),
}


@pytest.mark.parametrize("site", SITES)
def test_every_summary_site_writes_a_complex_material_value(site):
    data = copy.deepcopy(SITES[site]())
    assert data["materials"]
    for spec in data["materials"].values():
        spec["relative_permittivity"] = 3.3
    summary = run(Document.from_dict(data), verbose=False).summary()
    dumps_summary(summary)                               # raised TypeError before
    for name in data["materials"]:
        assert summary["materials"][name]["relative_permittivity"] == COMPLEX
    if site == "joule3d":                                # the temperature model is still written as value objects
        assert summary["materials"]["rod"]["electrical_conductivity"]["model"] == "linear_resistivity"
        assert summary["materials"]["rod"]["electrical_conductivity"]["reference_conductivity"] == {
            "value": 10.0, "unit": "S/m"}
