# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.buoyant2d`` and ``thermal.transient_buoyant2d`` with a solid that reaches the inlet: the inlet's temperature
is that of the entering fluid and takes no heat out of the solid. Water at 20 mm/s over a 1 mm copper plate, 2e4 W/m^2 from
below, 10 mm long (criteria B1 to B4 of the registration of 2026-12-24)."""
import copy

import numpy as np
import pytest

import simcase
from simcase import Document

RISE = 2e4 * 0.01 / (4.18e6 * 0.02 * 0.002)                         # 1.196 K: all of the heat in the water


def channel(kind, expansion="1e-12 1/K", element="0.5 mm", temperature="300 K"):
    water = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "thermal_conductivity": "0.6 W/(m K)",
             "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}
    entry = {"type": kind, "flow": {"prescribed_velocity": {"top": ["0 m/s"] * 2, "entry": ["20 mm/s", "0 m/s"]},
                                    "traction": {"exit": ["0 Pa"] * 2}},
             "prescribed_temperature": {"entry": temperature}, "inward_heat_flux": {"bottom": "2e4 W/m^2"}}
    copper = {"thermal_conductivity": "400 W/(m K)"}
    if kind != "thermal.conjugate2d":
        water["isobaric_expansion_coefficient"] = expansion
        entry.update(reference_temperature="300 K", gravitational_acceleration=["0 m/s^2", "-9.81 m/s^2"])
    tree = {"openphysics": "0.3", "name": "a plate that reaches the inlet", "geometry": {"version": 1, "components": {
                "channel": {"length_unit": "mm", "dimension": "2d", "depth": None,
                            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 3}, "background": {"material": "copper"},
                            "features": [{"name": "duct", "type": "rect", "x": 0, "y": 1, "w": 10, "h": 2,
                                          "material": "water"}],
                            "selections": {"entry": {"boundary": "duct.left"}, "exit": {"boundary": "duct.right"}}}}},
            "materials": {"water": water, "copper": copper}, "physics": {"cooling": entry},
            "mesh": {"element_size": element}}
    if kind == "thermal.transient_buoyant2d":
        copper["volumetric_heat_capacity"] = "3.45e6 J/(m^3 K)"
        entry["initial_temperature"] = "300 K"
        tree["study"] = {"type": "transient", "time": {"unit": "s", "values": list(range(31))}}
        tree["results"] = {"output_times": {"unit": "s", "values": [0, 15, 30]}}
    return tree


def solved(tree):
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    return result, {d.code: d for d in result.doc.diagnostics}


def test_without_buoyancy_the_temperature_is_that_of_the_conjugate_kind():
    buoyant, conjugate = (solved(channel(kind))[0].heat.temperature
                          for kind in ("thermal.buoyant2d", "thermal.conjugate2d"))
    assert np.ptp(conjugate) > 10 and np.abs(np.asarray(buoyant) - np.asarray(conjugate)).max() < 1e-6


def test_the_water_takes_the_heat_of_a_buoyant_flow():
    result, notes = solved(channel("thermal.buoyant2d", "2.1e-4 1/K", "0.25 mm"))
    out = result.boundary_flows()["exit"]
    assert out["enthalpy_flow"] / out["rho_c_flow"] - 300 == pytest.approx(RISE, rel=0.1)
    assert abs(result.heat_by_tag()["entry"]) < 0.03 * 200                                  # 161 of 200 W/m before
    assert notes["W-INLET-TEMPERATURE"].path == "physics.cooling.prescribed_temperature.entry"
    assert "Start the duct before the solid" in notes["W-INLET-TEMPERATURE"].message
    assert "W-INLET-CONDUCTION" not in notes


def test_an_inlet_temperature_that_also_holds_the_solid_is_reported():
    tree = channel("thermal.buoyant2d")
    tree["physics"]["cooling"]["prescribed_temperature"] = {"left": "300 K"}
    _result, notes = solved(tree)
    assert "also holds the solid that ends there: it takes" in notes["W-INLET-CONDUCTION"].message


def test_a_transient_run_ends_at_the_steady_temperature():
    steady = np.asarray(solved(channel("thermal.buoyant2d"))[0].heat.temperature)
    result, notes = solved(channel("thermal.transient_buoyant2d"))
    assert np.abs(result.field("temperature")[-1] - steady).max() < 1e-3 * np.ptp(steady)
    assert "W-INLET-TEMPERATURE" in notes


def test_the_entering_fluid_follows_its_table_and_the_shared_point_does_not():
    table = [300 + 0.1 * k for k in range(31)]
    result, _notes = solved(channel("thermal.transient_buoyant2d", temperature={"unit": "K", "values": table}))
    kwargs = result.prepared.kwargs
    [free] = kwargs["free_temperature_dofs"]["entry"]
    held = [d for d in result.prepared.held_temperatures if not isinstance(d, str)]
    temperature = result.field("temperature")
    for k, level in zip((0, 15, 30), temperature):
        assert level[held] == pytest.approx(table[k], rel=1e-12)
    assert len(held) > 5 and temperature[-1][free] > table[-1] + 5


@pytest.mark.parametrize("free, match", [({"left": [0]}, "no tag of prescribed_temperature"),
                                         ({"entry": [10 ** 6]}, "P2 dofs of the tag's edges"),
                                         ({"entry": "all"}, "leaves the tag no dof")])
def test_the_engine_checks_the_free_dofs(free, match):
    from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow
    from simcase.transient_buoyant2d import prepare
    doc = Document.from_dict(channel("thermal.transient_buoyant2d"))
    doc.validate()
    prep = prepare(doc)
    if free.get("entry") == "all":
        free = {"entry": [d for d in prep.held_temperatures if not isinstance(d, str)]
                + list(prep.kwargs["free_temperature_dofs"]["entry"])}
    with pytest.raises(ValueError, match=match):
        solve_transient_buoyant_flow(prep.mesh, time=[0.0, 1.0], initial_temperature=prep.initial_temperature,
                                     **{**prep.kwargs, "free_temperature_dofs": free})
