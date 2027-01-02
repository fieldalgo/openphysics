# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_conjugate2d`` with a solid that reaches the inlet (registered TC1 with its amendment, before the
repaired code ran): an inlet named on the fluid alone leaves its points on the solid free, as in thermal.conjugate2d,
and the steady kind's inlet warnings are judged at every output time against one scale for the run. Water at 20 mm/s
over a 1 mm copper plate, 2e4 W/m^2 from below, 10 mm long (the documents of test_conjugate_heat_inlet_edges)."""
import copy

import numpy as np
import pytest

import simcase
from simcase import Document

TYPE = "thermal.transient_conjugate2d"
SETTLED = (0, 1, 10, 100, 1000, 1e4)
CODES = ("W-INLET-CONDUCTION", "W-INLET-TEMPERATURE", "W-BACKFLOW-TEMPERATURE")


def channel(inlet, temperature, element, transient=True, speed="20 mm/s", times=SETTLED):
    box = {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 3}
    entry = {"type": TYPE if transient else "thermal.conjugate2d",
             "flow": {"model": "flow.stokes2d", "prescribed_velocity": {inlet: [speed, "0 m/s"]},
                      "traction": {"right": ["0 Pa", "0 Pa"]}},
             "prescribed_temperature": dict(temperature), "inward_heat_flux": {"bottom": "2e4 W/m^2"}}
    tree = {"openphysics": "0.3", "name": "a plate that reaches the inlet", "geometry": {
                "version": 1, "components": {"channel": {
                    "length_unit": "mm", "dimension": "2d", "depth": None, "domain": box,
                    "background": {"material": "copper"},
                    "features": [{"name": "duct", "type": "rect", "x": 0, "y": 1, "w": 10, "h": 2, "material": "water"}],
                    "selections": {"entry": {"boundary": "duct.left"}}}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "copper": {"thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.45e6 J/(m^3 K)"}},
            "physics": {"cooling": entry}, "mesh": {"element_size": element},
            "results": {"save_fields": False, "plots": False}}
    if transient:
        entry["initial_temperature"] = "300 K"
        tree["study"] = {"type": "transient", "time": {"unit": "s", "values": list(times)}}
    return tree


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def found(result):
    return sorted((d.code, d.path) for d in result.doc.diagnostics if d.code in CODES)


def assert_settled(result):
    """Registered: the last step's storage is at most 1e-6 of the run's largest rate."""
    assert abs(result.heat.heat_storage_rate_per_depth[-1]) <= 1e-6 * result.run_scale()


def test_g1_1_the_plate_rises_as_in_the_steady_kind():
    """G1.1 to G1.3 on the review's plate at 0.5 mm: the rise is the steady kind's to 1e-3 of it, the engine holds the
    steady kind's held temperatures dof for dof, the inlet's points on the solid take nothing, and "left" is no
    backflow."""
    result = solved(channel("entry", {"entry": "300 K"}, "0.5 mm"))
    steady = solved(channel("entry", {"entry": "300 K"}, "0.5 mm", transient=False))
    assert_settled(result)
    rise, steady_rise = result.temperature[-1].max() - 300, steady.temperature.max() - 300
    assert abs(rise - steady_rise) <= 1e-3 * steady_rise
    held = result.prepared.held_temperatures
    assert held == steady.prepared.held_temperatures and "entry" not in held
    from simcase.conjugate_common import fixed_dofs, solid_dofs
    mesh, order = result.mesh, result.heat.element_order
    dofs = np.array(sorted(fixed_dofs(mesh, order, 2, ["entry"])))
    on_solid = dofs[solid_dofs(mesh, order, 2, result.prepared.fluid_regions)[dofs]]
    assert len(on_solid) and abs(result.heat.reaction_heat_rate_at_output[-1][on_solid].sum()) < 0.01 * 200
    assert found(result) == found(steady) and "W-BACKFLOW-TEMPERATURE" not in result.summary()["warnings"]


@pytest.mark.slow
@pytest.mark.parametrize("case", ["left held", "two plates", "u bend", "slow water"])
def test_g1_4_the_steady_kinds_inlet_warnings_in_time(case):
    """G1.4: settled, the same inlet codes at the same paths as thermal.conjugate2d on the same document."""
    def tree(transient):
        if case == "left held":
            return channel("left", {"left": "300 K"}, "1 mm", transient)
        if case == "slow water":
            return channel("entry", {"entry": "300 K"}, "0.125 mm", transient, speed="2 mm/s")
        t = channel("entry", {"entry": "300 K"}, "0.25 mm" if case == "two plates" else "0.5 mm", transient)
        block = t["geometry"]["components"]["channel"]
        if case == "two plates":
            block["domain"]["ymax"] = 4
            t["physics"]["cooling"]["inward_heat_flux"]["top"] = "-2e4 W/m^2"
        else:
            block["domain"]["ymax"] = 6
            block["features"] = [{"name": n, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": "water",
                                  "region": "duct"}
                                 for n, x, y, w, h in (("low", 0, 1, 9, 1.5), ("high", 0, 3.5, 9, 1.5), ("bend", 7, 2.5, 2, 1))]
            block["selections"] = {"entry": {"boundary": "low.left"}, "exit": {"boundary": "high.left"}}
            t["physics"]["cooling"]["flow"]["traction"] = {"exit": ["0 Pa", "0 Pa"]}
        return t
    result, steady = solved(tree(True)), solved(tree(False))
    assert_settled(result)
    assert found(result) == found(steady)
    if case != "u bend":
        assert found(result)


@pytest.mark.slow                    # with the 2D file's default selection it would pass this piece's 60 s budget
@pytest.mark.parametrize("heated", [False, True])
def test_g1_6_a_hot_start_raises_no_inlet_warning(heated):
    """G1.6: water enters at 320 K into the block document's water at 300 K, with and without the block heated."""
    entry = {"type": TYPE, "flow": {"prescribed_velocity": {"left": ["5 mm/s", "0 m/s"]},
                                    "traction": {"right": ["0 Pa", "0 Pa"]}},
             "initial_temperature": "300 K", "element_order": 2, "prescribed_temperature": {"left": "320 K"}}
    if heated:
        entry["heat_source_density"] = {"block": "1e7 W/m^3"}
    tree = {"openphysics": "0.3", "name": "heated block in a water channel",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 3}, "background": {"material": "water"},
                "features": [{"name": "block", "type": "rect", "x": 6, "y": 0, "w": 3, "h": 1,
                              "material": "aluminium"}]}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "aluminium": {"thermal_conductivity": "237 W/(m K)",
                                        "volumetric_heat_capacity": "2.42e6 J/(m^3 K)"}},
            "physics": {"cooling": entry}, "mesh": {"element_size": "0.5 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.05, 0.5, 1, 3, 10, 30]}},
            "results": {"save_fields": False, "plots": False}}
    result = solved(tree)
    assert not [c for c, _p in found(result) if c.startswith("W-INLET")]


def test_an_unsettled_end_tells_each_silent_inlet_on_its_own():
    """Two water ducts through the copper plate, joined before the outlet, from a start at 330 K to 1 s: the inlet of
    the lower duct at 300 K warns (W-INLET-TEMPERATURE), the upper one at the start's 330 K is silent, and the last
    step is still mostly storage. The upper inlet is told I-INLET-UNSETTLED at its own path and the warned one is not
    (before the change neither was: any inlet warning dropped the info for every inlet)."""
    tree = channel("a_in", {"a_in": "300 K", "b_in": "330 K"}, "0.5 mm", times=(0, 0.5, 1))
    block = tree["geometry"]["components"]["channel"]
    block["domain"]["ymax"] = 6
    block["features"] = [{"name": n, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": "water"}
                         for n, x, y, w, h in (("a", 0, 1, 10, 1.5), ("b", 0, 3.5, 10, 1.5), ("join", 8, 2.5, 2, 1))]
    block["selections"] = {"a_in": {"boundary": "a.left"}, "b_in": {"boundary": "b.left"}}
    entry = tree["physics"]["cooling"]
    entry["flow"]["prescribed_velocity"]["b_in"] = ["20 mm/s", "0 m/s"]
    entry["initial_temperature"] = "330 K"
    notes = [d for d in solved(tree).doc.diagnostics if "INLET" in d.code]
    told = sorted((d.code, d.path) for d in notes)
    assert all("Start the duct before the solid" in d.message for d in notes if d.code == "W-INLET-TEMPERATURE")
    assert told == [("I-INLET-UNSETTLED", "physics.cooling.prescribed_temperature.b_in"),
                    ("W-INLET-TEMPERATURE", "physics.cooling.prescribed_temperature.a_in")]
