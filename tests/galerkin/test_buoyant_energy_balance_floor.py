# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow / low_mach_buoyant_flow: a closed cavity at one temperature is balanced, not 100 % off.

With both walls at one temperature every heat rate is rounding (about 1e-27 W/m), and relative_energy_balance, the
net over the largest term, was 1.0 (thermal.buoyant2d warned W-ENERGY-BALANCE). The scale now holds the heat rows'
rounding, eps * sum(|A| |T|) over BALANCE_ROUNDING (1e-3), as galerkin.transient_buoyant_flow's warnings. Without
that term (monkeypatched away) the air cavity reads 1.0 again. The low-Mach engine has the same scale; its cavity's
net is exactly 0 on this mesh, so it read 0 before and after, and the test only keeps it balanced.
"""
import copy

import pytest

import buoyant_low_mach_cases as lcases
import galerkin._buoyant_flow_common as common
import simcase
from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
from simcase.buoyant_examples import BUOYANT_CAVITY


def _air_cavity():
    d = copy.deepcopy(BUOYANT_CAVITY)
    d["results"]["save_fields"] = False
    d["physics"]["convection"]["prescribed_temperature"] = {"left": "298.15 K", "right": "298.15 K"}
    return simcase.run(simcase.Document(d), verbose=False)


def _low_mach_cavity():
    m, data, s = lcases.benchmark_data(8, 1e4)
    data["prescribed_temperature"] = {"left": s["t0"], "right": s["t0"]}
    return solve_low_mach_buoyant_flow(m, **data)


def test_an_air_cavity_at_one_temperature_is_balanced():
    r = _air_cavity()
    assert r.engine.relative_energy_balance < 1e-12                      # 1.0 before
    assert "W-ENERGY-BALANCE" not in r.summary()["warnings"]


def test_a_low_mach_cavity_at_one_temperature_is_balanced():
    assert _low_mach_cavity().relative_energy_balance < 1e-12


def test_without_the_rounding_term_the_air_cavity_reads_one(monkeypatch):
    monkeypatch.setattr(common, "BALANCE_ROUNDING", float("inf"))
    r = _air_cavity()
    assert r.engine.relative_energy_balance == pytest.approx(1.0, rel=1e-6)
    assert "W-ENERGY-BALANCE" in r.summary()["warnings"]
