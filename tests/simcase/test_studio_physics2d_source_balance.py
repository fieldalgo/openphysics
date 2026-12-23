# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Darcy balance with fluid from inside only (review A9): a source and no inflow through a boundary measures the
net against the source (``ratio_of`` ``"source"``), not "no inflow"; with an inflow the record is as it was."""

from __future__ import annotations

from simcase.studio.physics2d_porous import flow_balance


def summary(rates, source):
    return {"outward_volumetric_flow_rate_per_depth": {k: {"value": v} for k, v in rates.items()},
            "fluid_source_rate_per_depth": {"value": source}}


def test_a_source_without_inflow_is_measured_against_the_source():
    b = flow_balance(summary({"left": 3.0e-5, "right": 3.0e-5 + 1e-12}, 6.0e-5))
    assert b["largest_inflow"] == 0.0 and b["ratio_of"] == "source"
    assert b["net"] == b["sum"] - 6.0e-5
    assert b["ratio"] == b["net"] / 6.0e-5


def test_with_an_inflow_the_balance_is_as_before():
    b = flow_balance(summary({"in": -2.0e-5, "out": 3.0e-5}, 1.0e-5))
    assert "ratio_of" not in b
    assert b["ratio"] == b["net"] / 2.0e-5 and b["net"] == b["sum"] - 1.0e-5
    b = flow_balance(summary({"in": -2.0e-5, "out": 2.0e-5}, 0.0))
    assert set(b) == {"what", "sum", "largest_inflow", "ratio", "unit"}
