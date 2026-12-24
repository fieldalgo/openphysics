# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_conjugate2d``: the summary lists every warning of the run, the engine's too, and an acknowledged
one as acknowledged (registered TC4 with the reviewer's change, before the code ran)."""
import copy

import pytest

import simcase
from simcase import Document

TYPE = "thermal.transient_conjugate2d"


def hot_plate(**cooling):
    """The review's TC4 document: a copper plate at 400 K between plastic blocks under water at 300 K, 20 mm/s."""
    tree = {"openphysics": "0.3", "name": "p", "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 10}, "background": {"material": "water"},
                "features": [{"name": "pre", "type": "rect", "x": 0, "y": 0, "w": 5, "h": 1, "material": "plastic"},
                             {"name": "pl", "type": "rect", "x": 5, "y": 0, "w": 20, "h": 1, "material": "copper"},
                             {"name": "post", "type": "rect", "x": 25, "y": 0, "w": 5, "h": 1, "material": "plastic"},
                             {"name": "duct", "type": "rect", "x": 0, "y": 1, "w": 30, "h": 9, "material": "water"}],
                "selections": {"in": {"boundary": "duct.left"}, "out": {"boundary": "duct.right"}}}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "copper": {"thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.45e6 J/(m^3 K)"},
                          "plastic": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "1.6e6 J/(m^3 K)"}},
            "physics": {"cooling": {"type": TYPE, "flow": {"model": "flow.navier_stokes2d",
                                                           "prescribed_velocity": {"in": ["20 mm/s", "0 m/s"]},
                                                           "traction": {"out": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"in": "300 K"}, "inward_heat_flux": {"bottom": "0 W/m^2"},
                                    "initial_temperature": {"pl": "400 K", "duct": "300 K", "pre": "300 K",
                                                            "post": "300 K"}, **cooling}},
            "mesh": {"element_size": "0.5 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.1]}},
            "results": {"save_fields": False, "plots": False}}
    return tree


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


@pytest.mark.slow
def test_g4_1_the_engines_excursion_is_in_the_summary():
    """G4.1 (post hoc): the hot plate's W-TEMPERATURE-EXCURSION, an engine warning, is listed with the kind's own."""
    result = solved(hot_plate())
    recorded = [d.code for d in result.doc.diagnostics if d.severity == "warning"]
    summary = result.summary()
    assert "W-TEMPERATURE-EXCURSION" in recorded
    assert summary["warnings"] == list(dict.fromkeys(recorded)) and summary["acknowledged_warnings"] == []


@pytest.mark.slow
def test_an_acknowledged_warning_is_listed_as_acknowledged():
    """The reviewer's change: accepted, the excursion is neither left out nor open."""
    result = solved(hot_plate(accept={"W-TEMPERATURE-EXCURSION": "a quench from a hot plate, on purpose"}))
    summary = result.summary()
    assert "W-TEMPERATURE-EXCURSION" not in summary["warnings"]
    assert summary["acknowledged_warnings"] == ["W-TEMPERATURE-EXCURSION"]
    assert [d["acknowledged"] for d in summary["diagnostics"] if d["code"] == "W-TEMPERATURE-EXCURSION"] == [
        "a quench from a hot plate, on purpose"]


@pytest.mark.slow
def test_g4_2_the_k5_documents_list_their_warnings():
    """G4.2 (own): a heat capacity typed in kJ (an engine warning) and the steady kind's Peclet note are both listed."""
    tree = hot_plate()
    tree["materials"]["copper"]["volumetric_heat_capacity"] = "3.45e9 J/(m^3 K)"
    tree["physics"]["cooling"]["element_order"] = 1
    summary = solved(tree).summary()
    assert {"W-HEAT-CAPACITY-RANGE", "W-CELL-PECLET-P1-SUPG"} <= set(summary["warnings"])


@pytest.mark.slow
def test_g6_1_an_inward_flux_excuses_the_hot_side_only():
    """G6.1 (post hoc, TC6, with the reviewer's change naming the side): with 1 W/m^2 into the floor the hot plate's
    excursion below the data is judged as without the flux, to 1e-3 of it, and warned; the side above is excused,
    however small the flux."""
    import re
    plain = solved(hot_plate())
    tree = hot_plate()
    tree["physics"]["cooling"]["inward_heat_flux"]["bottom"] = "1 W/m^2"
    heated = solved(tree)
    below, flux_below = plain.heat.excursion_below_data, heated.heat.excursion_below_data
    assert below > 0.5 and abs(flux_below - below) <= 1e-3 * below
    found = [d for d in heated.doc.diagnostics if d.code == "W-TEMPERATURE-EXCURSION"]
    assert len(found) == 1 and re.search(r" K below it ", found[0].message)


@pytest.mark.slow
def test_g7_2_the_peaks_between_outputs_are_reported():
    """G7.2 (post hoc, TC7): the review's hot plate with outputs 0 and 20 s: each region's largest temperature over the
    steps is within 1 % of its rise above 300 K of that of the run with outputs at 0, 0.5, 1, 2, 5, 10 and 20 s, and
    above the largest at the two outputs."""
    def run(times):
        tree = hot_plate()
        tree["study"]["time"]["values"] = list(times)
        return solved(tree)
    sparse, dense = run((0, 20)), run((0, 0.5, 1, 2, 5, 10, 20))
    summary = sparse.summary()["temperature_extremes_by_region"]
    for region in ("pre", "post", "duct"):
        peak = sparse.heat.temperature_extremes_by_region[region][0]
        reference = dense.heat.temperature_extremes_by_region[region][0]
        at_outputs = max(t["maximum"]["value"] for t in (row[region] for row in sparse.summary()["temperature_by_region"]))
        assert abs(peak - reference) <= 1e-2 * (reference - 300.0) and peak > at_outputs
        assert summary[region]["maximum"]["value"] == peak and summary[region]["maximum_time"]["value"] > 0
