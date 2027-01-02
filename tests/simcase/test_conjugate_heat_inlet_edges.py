# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.conjugate2d`` and ``thermal.conjugate3d`` with a solid that reaches the inlet: the inlet's temperature is that of
the entering fluid and takes no heat out of the solid beside it. Water at 20 mm/s over a 1 mm copper plate, 2e4 W/m^2 from
below, 10 mm long: all of the heat leaves with the water, so its mixing-cup temperature rises by q L / (rho c U H)."""
import copy

import pytest

import simcase
from simcase import Document
from simcase.diagnostics import DocumentError

INLET = ["20 mm/s", "0 m/s", "0 m/s"]
RISE = 2e4 * 0.01 / (4.18e6 * 0.02 * 0.002)                         # 1.196 K
SIDE = "stack.channel.domain.x0"


def channel(dimension, inlet, temperature, element):
    box = {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 3 if dimension == 2 else 2}
    if dimension == 2:
        block = {"dimension": "2d", "depth": None, "domain": box, "background": {"material": "copper"},
                 "features": [{"name": "duct", "type": "rect", "x": 0, "y": 1, "w": 10, "h": 2, "material": "water"}],
                 "selections": {"entry": {"boundary": "duct.left"}}}
    else:
        block = {"dimension": "3d", "domain": {**box, "zmin": 0, "zmax": 3}, "background": {"material": None},
                 "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                     {"name": "plate", "thickness": 1, "material": "copper"},
                     {"name": "channel", "thickness": 2, "material": "water"}]}]}
    n = dimension
    return {"openphysics": "0.3", "name": "a plate that reaches the inlet", "geometry": {
                "version": 1, "components": {"channel": {"length_unit": "mm", **block}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "copper": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"cooling": {
                "type": f"thermal.conjugate{n}d",
                "flow": {"model": f"flow.stokes{n}d", "prescribed_velocity": {inlet: INLET[:n]},
                         "traction": {"right": ["0 Pa"] * n}},
                "prescribed_temperature": temperature,
                "inward_heat_flux": {"bottom" if n == 2 else "z0": "2e4 W/m^2"}}},
            "mesh": {"element_size": element}}


def solved(tree):
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    return result, result.summary(), [d for d in result.doc.diagnostics if d.code == "W-INLET-CONDUCTION"]


def test_the_water_takes_the_heat_in_2d():
    result, summary, held = solved(channel(2, "entry", {"entry": "300 K"}, "0.125 mm"))
    assert summary["mixing_cup_temperature"]["right"]["value"] - 300 == pytest.approx(RISE, rel=0.04)
    assert abs(summary["inward_heat_rate_per_depth"]["entry"]["value"]) < 0.02 * 200     # 159 of 200 W/m before
    assert not held and result.temperature.max() - 300 == pytest.approx(12.38, rel=0.05) # 0.0625 mm; 3.0 K before
    assert "W-BACKFLOW-TEMPERATURE" not in summary["warnings"]           # "left" holds the edges of "entry" too


def test_a_layers_side_is_an_inlet_of_its_own_in_3d():
    """The part of "left" on the channel's layer, by the name the meshloom route gives it."""
    result, summary, held = solved(channel(3, SIDE, {SIDE: "300 K"}, "1 mm"))
    inlet = result.boundary_flows()[f"selection:{SIDE}"]
    brought = (inlet["enthalpy_flow"] - 300 * inlet["rho_c_flow"]) / inlet["rho_c_flow"]     # K, by the elements at the plate
    rise = summary["mixing_cup_temperature"]["right"]["value"] - 300
    assert rise == pytest.approx(RISE + brought, rel=0.05) and 0.3 * RISE < brought < 0.5 * RISE and not held
    assert [d.path for d in result.doc.diagnostics if d.code == "W-INLET-TEMPERATURE"] == [
        f"physics.cooling.prescribed_temperature.{SIDE}"]
    assert set(summary["volumetric_flow_rate"]) == {SIDE, "right", "bottom", "top", "z1"}      # the copper end is not fluid's


@pytest.mark.parametrize("dimension", [2, 3])
def test_an_inlet_temperature_that_also_holds_the_solid_is_reported(dimension):
    _result, summary, held = solved(channel(dimension, "left", {"left": "300 K"}, "1 mm"))
    assert [d.path for d in held] == ["physics.cooling.prescribed_temperature.left"]
    assert "also holds the solid that ends there: it takes" in held[0].message
    assert "W-INLET-CONDUCTION" in summary["warnings"]
    assert summary["mixing_cup_temperature"]["right"]["value"] - 300 < 0.3 * RISE


def test_the_solids_end_keeps_its_own_temperature():
    """A temperature written for the plate's end holds the point it shares with the inlet, also another one."""
    tree = channel(3, SIDE, {SIDE: "300 K", "stack.plate.domain.x0": "310 K"}, "2 mm")
    result, _summary, held = solved(tree)
    nodes = result.mesh.nodes
    corner = (nodes[:, 0] < 1e-9) & (abs(nodes[:, 2] - 1e-3) < 1e-9)
    assert corner.sum() > 1 and set(result.temperature[corner]) == {310.0}
    assert not any("holds the solid" in d.message for d in held)


@pytest.mark.parametrize("change, match", [
    (lambda e: e["prescribed_temperature"].pop(SIDE), "fluid enters through 'stack.channel.domain.x0'"),
    (lambda e: e["prescribed_temperature"].update(left="300 K"), "shares mesh faces with"),
    (lambda e: e["prescribed_temperature"].update({"stack.lid.domain.x0": "300 K"}), "no tag of that name")])
def test_layer_names_are_checked(change, match):
    tree = channel(3, SIDE, {SIDE: "300 K", "z1": "300 K"}, "2 mm")
    change(tree["physics"]["cooling"])
    with pytest.raises(DocumentError, match=match):
        simcase.run(Document.from_dict(tree), verbose=False)


def test_an_inlet_that_conducts_heat_through_the_water_is_reported():
    """At a tenth of the speed about 10 % of the heat goes upstream through the water, out at the inlet."""
    tree = channel(2, "entry", {"entry": "300 K"}, "0.125 mm")
    tree["physics"]["cooling"]["flow"]["prescribed_velocity"]["entry"] = ["2 mm/s", "0 m/s"]
    result = simcase.run(Document.from_dict(tree), verbose=False)
    found = [d for d in result.doc.diagnostics if d.code == "W-INLET-CONDUCTION"]
    assert [d.path for d in found] == ["physics.cooling.prescribed_temperature.entry"]
    assert "by conduction through the entering fluid" in found[0].message and "Start the duct" in found[0].message
    assert result.inlet_conduction(result.boundary_flows())["entry"]["fluid"][1] == pytest.approx(0.1, abs=0.02)


def test_what_two_plates_bring_does_not_cancel():
    """One plate heats the inlet's elements beside it and the other cools them: the net is zero, and both are wrong."""
    tree = channel(2, "entry", {"entry": "300 K"}, "0.25 mm")
    tree["geometry"]["components"]["channel"]["domain"]["ymax"] = 4
    tree["physics"]["cooling"]["inward_heat_flux"]["top"] = "-2e4 W/m^2"
    result, summary, _held = solved(tree)
    entry = result.boundary_flows()["entry"]
    assert abs(entry["enthalpy_flow"] - 300 * entry["rho_c_flow"]) < 0.02 * entry["entering_deviation"]
    assert result.entering_deviation(result.boundary_flows())["entry"] == pytest.approx(2 * 0.067, rel=0.15)
    assert "W-INLET-TEMPERATURE" in summary["warnings"]


@pytest.mark.parametrize("dimension", [2, 3])
def test_the_advice_is_a_duct_before_the_solid(dimension):
    """And not smaller elements: a plate that conducts much better than the fluid gets colder with each finer mesh."""
    inlet = "entry" if dimension == 2 else SIDE
    result, _summary, _held = solved(channel(dimension, inlet, {inlet: "300 K"}, "1 mm"))
    told = [d.message for d in result.doc.diagnostics if d.code == "W-INLET-TEMPERATURE"]
    assert len(told) == 1 and "Start the duct before the solid" in told[0] and "they do not replace that" in told[0]
    assert "compare the temperatures" not in told[0]


def test_an_outlet_on_the_side_of_the_inlet_is_no_backflow():
    """A U bend: "left" holds the named inlet and the outlet, and fluid enters through the inlet only."""
    tree = channel(2, "entry", {"entry": "300 K"}, "0.5 mm")
    block = tree["geometry"]["components"]["channel"]
    block["domain"]["ymax"] = 6
    block["features"] = [{"name": n, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": "water", "region": "duct"}
                         for n, x, y, w, h in (("low", 0, 1, 9, 1.5), ("high", 0, 3.5, 9, 1.5), ("bend", 7, 2.5, 2, 1))]
    block["selections"] = {"entry": {"boundary": "low.left"}, "exit": {"boundary": "high.left"}}
    tree["physics"]["cooling"]["flow"]["traction"] = {"exit": ["0 Pa", "0 Pa"]}
    result, summary, _held = solved(tree)
    flows = result.boundary_flows()
    assert flows["left"]["inflow"] == pytest.approx(flows["entry"]["inflow"], rel=1e-12) and flows["exit"]["flow"] > 0
    assert "W-BACKFLOW-TEMPERATURE" not in summary["warnings"] and not summary["backflow"]


def test_a_profile_takes_its_place_by_its_fastest_vector():
    from simcase.conjugate_heat2d import slowest_first
    profile = {"profile": "fully_developed", "mean_velocity": (0.2, 0.0)}
    given = {"fast": (0.3, 0.0), "inlet": profile, "wall": (0.0, 0.0), "slow": (0.1, 0.0)}
    for names in (list(given), list(given)[::-1]):
        assert list(slowest_first({n: given[n] for n in names})) == ["wall", "slow", "inlet", "fast"]
