# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.conjugate2d / conjugate3d: the energy balance of water at one temperature is rounding, not an imbalance.

With no source the water stays at the inlet's 300 K, every term of the balance is rounding of the enthalpy the flow
carries (8e-12 W/m of about 1.9e4 in the 2D example), and the relative balance was 1.0 with W-ENERGY-BALANCE. Its
scale now has a floor of 1e-9 of that enthalpy throughput. A true imbalance above the floor still warns (injected).
"""
import copy
import dataclasses

import pytest

import simcase
from simcase.conjugate_examples import CONJUGATE_HEAT_BLOCK_DUCT3D, CONJUGATE_HEAT_CHIP_CHANNEL


def run(doc):
    return simcase.run(simcase.Document(doc), verbose=False)


def no_source(doc, size=None):
    d = copy.deepcopy(doc)
    d["physics"]["cooling"].pop("heat_source_density")
    if size:
        d["mesh"]["element_size"] = size
        d["results"]["save_fields"] = False
    return d


@pytest.mark.parametrize("doc, size", [(CONJUGATE_HEAT_CHIP_CHANNEL, None), (CONJUGATE_HEAT_BLOCK_DUCT3D, "1 mm")],
                         ids=["2d", "3d"])
def test_water_at_one_temperature_is_balanced(doc, size):
    s = run(no_source(doc, size)).summary()
    assert s["energy_balance"]["relative_energy_balance"] < 1e-5            # 1.0 before
    assert "W-ENERGY-BALANCE" not in s["warnings"]


def _inject(result, extra):
    """Add ``extra`` to the enthalpy outflow, as a discretization that loses heat would."""
    h = result.heat
    name = "exterior_enthalpy_outflow_per_depth" if hasattr(h, "exterior_enthalpy_outflow_per_depth") else \
        "exterior_enthalpy_outflow"
    result.heat = dataclasses.replace(h, **{name: getattr(h, name) + extra})
    result.add_warnings()
    return result.summary()


def test_an_injected_imbalance_warns_in_water_at_one_temperature():
    r = run(no_source(CONJUGATE_HEAT_CHIP_CHANNEL))
    floor = r.energy_balance()["rounding_floor"]
    s = _inject(r, 1e3 * floor)                                             # 1000 times the floor (about 0.04 W/m)
    assert s["energy_balance"]["relative_energy_balance"] > 1e-2 and "W-ENERGY-BALANCE" in s["warnings"]


def test_an_injected_imbalance_warns_beside_a_heated_chip():
    r = run(copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL))
    assert "W-ENERGY-BALANCE" not in r.summary()["warnings"]                # 2.3e-3
    s = _inject(r, 0.03 * 30.0)                                             # 3 % of the chip's 30 W/m
    assert s["energy_balance"]["relative_energy_balance"] > 1e-2 and "W-ENERGY-BALANCE" in s["warnings"]
