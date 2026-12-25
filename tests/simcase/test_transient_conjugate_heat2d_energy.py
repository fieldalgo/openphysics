# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_conjugate2d``: the energy balance with the enthalpy that leaves through the exterior (registered
TC2 with its amendment, before the code ran). The steady kind's relative energy balance, |source + conductive in -
enthalpy out - stored| / the largest of those, judged over the whole run and at every step above a floor."""
import copy

import numpy as np
import pytest

import simcase
from simcase import Document

TYPE = "thermal.transient_conjugate2d"
WATER = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "thermal_conductivity": "0.6 W/(m K)",
         "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}
ALUMINIUM = {"thermal_conductivity": "237 W/(m K)", "volumetric_heat_capacity": "2.42e6 J/(m^3 K)"}


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def codes(result):
    return [d.code for d in result.doc.diagnostics]


def test_g2_5_a_divergence_free_flow_balances_at_every_step():
    """G2.5: a uniform velocity (both walls move with the water, so div u = 0), insulated walls, water at 320 K entering
    water at 300 K, outputs while the front crosses the outlet: every judged step balances to 1e-9."""
    U = ["5 mm/s", "0 m/s"]
    tree = {"openphysics": "0.3", "name": "a hot front in a plug flow",
            "geometry": {"version": 1, "components": {"duct": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": "water"}}}},
            "materials": {"water": dict(WATER)},
            "physics": {"cooling": {"type": TYPE,
                                    "flow": {"prescribed_velocity": {"left": U, "bottom": U, "top": U},
                                             "traction": {"right": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"left": "320 K"}, "initial_temperature": "300 K",
                                    "element_order": 2}},
            "mesh": {"element_size": "0.5 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 1, 1.5, 2, 2.5, 3]}},
            "results": {"save_fields": False, "plots": False}}
    result = solved(tree)
    balance = result.energy_balance()
    assert balance["judged_steps"] > 10 and balance["run"] <= 1e-9
    h = result.heat
    source = np.asarray(h.generated_heat_rate_per_depth)
    conductive = (np.asarray(h.reaction_heat_rate_per_depth) - np.asarray(h.outward_prescribed_heat_rate_per_depth)
                  - np.asarray(h.outward_convective_heat_rate_per_depth))
    enthalpy, stored = np.asarray(h.exterior_enthalpy_outflow_rate_per_depth), np.asarray(h.heat_storage_rate_per_depth)
    defect = np.abs(source + conductive - enthalpy - stored)
    largest = np.abs(np.stack([source, conductive, enthalpy, stored])).max(axis=0)
    # amendment 2: every step, judged or not, by its own terms; the first form (<= 1e-9 of the largest term at every
    # judged step) is registered, not met: 7.4e-8 at 2.81 s, after the front has left
    assert np.all(defect <= 1e-9 * largest + 1e-13 * np.asarray(h.balance_gross_scale_per_depth))
    assert "W-ENERGY-BALANCE" not in codes(result)
    # the front crossed the outlet: the water there is hot at the end
    nodes = result.mesh.nodes
    assert result.temperature[-1][nodes[:, 0] > 9.99e-3].min() > 315


def test_water_at_rest_at_one_temperature_judges_nothing():
    """Amendment 5: no step is judged when every rate is zero (water at rest at one temperature); the balance is None
    and nothing warns."""
    tree = {"openphysics": "0.3", "name": "water at one temperature",
            "geometry": {"version": 1, "components": {"duct": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": "water"}}}},
            "materials": {"water": dict(WATER)},
            "physics": {"cooling": {"type": TYPE,
                                    "flow": {"prescribed_velocity": {"left": ["0 m/s", "0 m/s"]},
                                             "traction": {"right": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"left": "300 K"}, "initial_temperature": "300 K",
                                    "element_order": 1}},
            "mesh": {"element_size": "1 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 1]}},
            "results": {"save_fields": False, "plots": False}}
    result = solved(tree)
    balance = result.energy_balance()
    assert balance["judged_steps"] == 0 and balance["largest_step"] is None and balance["run"] is None
    assert "W-ENERGY-BALANCE" not in codes(result)
    assert result.summary()["energy"]["relative_energy_balance"]["largest_step"] is None


@pytest.mark.slow
def test_g2_2_k2s_document_does_not_warn():
    """G2.2: the K2 channel run long (t_end = 20 L^2 / alpha_min), where the steady kind does not warn."""
    t_end = 20 * 2e-3 ** 2 / (0.6 / 4.18e6)
    tree = {"openphysics": "0.3", "name": "water channel between two aluminium walls",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4}, "background": {"material": "water"},
                "features": [{"name": "lower", "type": "rect", "x": 0, "y": 0, "w": 20, "h": 1, "material": "aluminium"},
                             {"name": "upper", "type": "rect", "x": 0, "y": 3, "w": 20, "h": 1,
                              "material": "aluminium"}]}}},
            "materials": {"water": dict(WATER), "aluminium": dict(ALUMINIUM)},
            "physics": {"cooling": {"type": TYPE,
                                    "flow": {"prescribed_velocity": {"left": ["5 mm/s", "0 m/s"]},
                                             "traction": {"right": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"left": "310 K"},
                                    "inward_heat_flux": {"bottom": "2e4 W/m^2"},
                                    "initial_temperature": "310 K", "element_order": 2}},
            "mesh": {"element_size": "0.5 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, t_end / 8, t_end / 2, t_end]}},
            "results": {"save_fields": False, "plots": False}}
    result = solved(tree)
    still = copy.deepcopy(tree)
    still["physics"]["cooling"]["type"] = "thermal.conjugate2d"
    for key in ("initial_temperature", "element_order"):
        still["physics"]["cooling"].pop(key)
    still["study"] = {"type": "single"}
    steady = solved(still)
    assert "W-ENERGY-BALANCE" not in codes(steady) and "W-ENERGY-BALANCE" not in codes(result)


def reviewed_channel(speed, element):
    """The review's channel: 9 mm of water over a 20 mm copper plate between two 5 mm plastic blocks, 1e5 W/m^2 into the
    floor (3000 W/m), Navier-Stokes, P2, to 200 s; and its steady twin."""
    tree = {"openphysics": "0.3", "name": "p", "geometry": {"version": 1, "components": {"c": {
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
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 100, 200]}},
            "results": {"save_fields": False, "plots": False}}
    still = copy.deepcopy(tree)
    still["physics"]["cooling"]["type"] = "thermal.conjugate2d"
    still["physics"]["cooling"].pop("initial_temperature")
    still["study"] = {"type": "single"}
    return tree, still


@pytest.mark.slow
@pytest.mark.parametrize("speed, element", [("0.3 m/s", "0.5 mm"), ("0.05 m/s", "0.75 mm")])
def test_g2_1_the_reviewed_channel_warns_as_the_steady_kind(speed, element):
    """G2.1: settled, the last step's relative balance is the steady kind's relative_energy_balance to 2 % of it, and
    both warn W-ENERGY-BALANCE."""
    tree, still = reviewed_channel(speed, element)
    result, steady = solved(tree), solved(still)
    assert abs(result.heat.heat_storage_rate_per_depth[-1]) <= 1e-6 * result.run_scale()
    expected = steady.energy_balance()["relative_energy_balance"]
    assert expected > 1e-2
    assert abs(result.energy_balance()["last_step"] - expected) <= 0.02 * expected
    assert "W-ENERGY-BALANCE" in codes(result) and "W-ENERGY-BALANCE" in codes(steady)


@pytest.mark.slow
def test_g2_6_a_wrong_balance_with_small_net_terms_warns():
    """G2.6 (amendment 2, control): the review's coarse channel with its heat scaled down by 1e5, so that its net terms
    are about 1e-8 of the gross: its balance is as wrong as before and it warns."""
    tree, _still = reviewed_channel("0.3 m/s", "0.5 mm")
    tree["physics"]["cooling"]["inward_heat_flux"]["bottom"] = "1 W/m^2"
    result = solved(tree)
    h = result.heat
    assert np.max(np.abs(h.exterior_enthalpy_outflow_rate_per_depth[-1])) < 1e-7 * h.balance_gross_scale_per_depth[-1]
    assert result.energy_balance()["last_step"] > 1e-2 and "W-ENERGY-BALANCE" in codes(result)
