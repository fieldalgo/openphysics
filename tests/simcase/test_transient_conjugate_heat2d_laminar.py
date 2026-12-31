# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_conjugate2d``: the Reynolds number of a straight fluid duct and ``W-LAMINAR-LIMIT`` (registered
TC3 with the reviewer's changes, before the code ran). The kind solves laminar flow only; above 2300, the pipe's
number, the result is returned with the warning."""
import copy

import pytest

import simcase
from simcase import Document
from simcase.flow2d import LAMINAR_LIMIT

TYPE = "thermal.transient_conjugate2d"
WATER = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "thermal_conductivity": "0.6 W/(m K)",
         "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def flagged(result):
    return [d for d in result.doc.diagnostics if d.code == "W-LAMINAR-LIMIT"]


def reviewed_channel(speed, element="0.5 mm"):
    """The review's channel: 9 mm of water over a copper plate between two plastic blocks, Navier-Stokes."""
    return {"openphysics": "0.3", "name": "p", "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 10}, "background": {"material": "water"},
                "features": [{"name": "pre", "type": "rect", "x": 0, "y": 0, "w": 5, "h": 1, "material": "plastic"},
                             {"name": "pl", "type": "rect", "x": 5, "y": 0, "w": 20, "h": 1, "material": "copper"},
                             {"name": "post", "type": "rect", "x": 25, "y": 0, "w": 5, "h": 1, "material": "plastic"},
                             {"name": "duct", "type": "rect", "x": 0, "y": 1, "w": 30, "h": 9, "material": "water"}],
                "selections": {"in": {"boundary": "duct.left"}, "out": {"boundary": "duct.right"}}}}},
            "materials": {"water": dict(WATER),
                          "copper": {"thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.45e6 J/(m^3 K)"},
                          "plastic": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "1.6e6 J/(m^3 K)"}},
            "physics": {"cooling": {"type": TYPE, "flow": {"model": "flow.navier_stokes2d",
                                                           "prescribed_velocity": {"in": [speed, "0 m/s"]},
                                                           "traction": {"out": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"in": "300 K"}, "inward_heat_flux": {"bottom": "1e5 W/m^2"},
                                    "initial_temperature": "300 K"}},
            "mesh": {"element_size": element},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 1]}},
            "results": {"save_fields": False, "plots": False}}


def water_channel(speed, element="1 mm"):
    """Water alone, 30 x 9 mm, walls top and bottom (unnamed: at rest), the inlet on the left."""
    return {"openphysics": "0.3", "name": "w", "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 9}, "background": {"material": "water"}}}},
            "materials": {"water": dict(WATER)},
            "physics": {"cooling": {"type": TYPE, "flow": {"model": "flow.navier_stokes2d",
                                                           "prescribed_velocity": {"left": [speed, "0 m/s"]},
                                                           "traction": {"right": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"left": "300 K"}, "initial_temperature": "300 K"}},
            "mesh": {"element_size": element},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.1]}},
            "results": {"save_fields": False, "plots": False}}


@pytest.mark.slow
@pytest.mark.parametrize("speed", [0.3, 1.0])
def test_g3_1_the_reviewed_channel_above_the_limit(speed):
    """G3.1 (post hoc): W-LAMINAR-LIMIT; Re = rho v D_h / mu of the solved mean speed, D_h = 18 mm, to 1e-9."""
    result = solved(reviewed_channel(f"{speed} m/s"))
    duct = result.duct_flow()
    assert duct["shape"] == "plane channel" and duct["hydraulic_diameter"] == pytest.approx(0.018, rel=1e-12)
    assert duct["reynolds_number"] == pytest.approx(1000 * duct["mean_speed"] * 0.018 / 1e-3, rel=1e-9)
    assert duct["mean_speed"] == pytest.approx(speed, rel=1e-6) and duct["reynolds_number"] > LAMINAR_LIMIT
    assert [d.path for d in flagged(result)] == ["physics.cooling"]
    assert "W-LAMINAR-LIMIT" in result.summary()["warnings"]


@pytest.mark.parametrize("speed, warns", [(2250 / 18000, False), (2350 / 18000, True)])
def test_g3_just_below_and_just_above_2300(speed, warns):
    """The reviewer's pair: Re 2250 and 2350 in the water channel; the summary gives the duct either way."""
    result = solved(water_channel(f"{speed!r} m/s"))
    duct = result.summary()["duct_flow"]
    assert duct["reynolds_number"]["value"] == pytest.approx(speed * 18000, rel=1e-3)
    assert duct["laminar_limit"]["value"] == LAMINAR_LIMIT and bool(flagged(result)) == warns


def test_g3_2_a_slow_channel_and_a_block():
    """G3.2 (own): a channel at 5 mm/s gives its duct and no warning; the K3 block document has no duct."""
    slow = solved(water_channel("5 mm/s"))
    assert slow.duct_flow()["reynolds_number"] == pytest.approx(90, rel=1e-3) and not flagged(slow)
    blocked = {"openphysics": "0.3", "name": "heated block in a water channel",
               "geometry": {"version": 1, "components": {"channel": {
                   "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                   "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 3}, "background": {"material": "water"},
                   "features": [{"name": "block", "type": "rect", "x": 6, "y": 0, "w": 3, "h": 1,
                                 "material": "aluminium"}]}}},
               "materials": {"water": dict(WATER), "aluminium": {"thermal_conductivity": "237 W/(m K)",
                                                                 "volumetric_heat_capacity": "2.42e6 J/(m^3 K)"}},
               "physics": {"cooling": {"type": TYPE, "flow": {"prescribed_velocity": {"left": ["5 mm/s", "0 m/s"]},
                                                              "traction": {"right": ["0 Pa", "0 Pa"]}},
                                       "initial_temperature": "300 K", "prescribed_temperature": {"left": "300 K"},
                                       "heat_source_density": {"block": "1e7 W/m^3"}}},
               "mesh": {"element_size": "0.5 mm"},
               "study": {"type": "transient", "time": {"unit": "s", "values": [0, 1, 3]}},
               "results": {"save_fields": False, "plots": False}}
    result = solved(blocked)
    assert result.duct_flow() is None and result.summary()["duct_flow"] is None and not flagged(result)


def test_g3_3_water_alone_is_the_flow_kinds_duct():
    """G3.3 (own): a channel of water alone: duct_flow equals flow.navier_stokes2d's on the same geometry to 1e-12."""
    tree = water_channel("0.05 m/s")
    result = solved(tree)
    flow = copy.deepcopy(tree)
    flow["physics"] = {"flow": {"type": "flow.navier_stokes2d",
                                "prescribed_velocity": {"left": ["0.05 m/s", "0 m/s"], "bottom": ["0 m/s", "0 m/s"],
                                                        "top": ["0 m/s", "0 m/s"]},
                                "traction": {"right": ["0 Pa", "0 Pa"]}}}
    flow["materials"]["water"] = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3"}
    flow.pop("study")
    flow["results"] = {"save_fields": False}
    reference = solved(flow).duct_flow()
    mine = result.duct_flow()
    assert mine["shape"] == reference["shape"]
    for key in ("hydraulic_diameter", "mean_speed", "reynolds_number"):
        assert mine[key] == pytest.approx(reference[key], rel=1e-12)
