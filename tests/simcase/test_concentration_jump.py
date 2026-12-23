# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONCENTRATION-JUMP``: two boundaries that fix a species at different concentrations and meet without a gap. What
diffuses in through one and out through the other changes by 2 D dc / pi ln 2 at every halving of the element at a
right angle; their sum does not."""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, examples, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
PATH = "physics.reactor.prescribed_concentration"


def solve(doc):
    result = run(Document.from_dict(doc), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-CONCENTRATION-JUMP"]


def strip(given, size="0.25 mm", velocity=None):
    """A 2 mm square of the channel's species, pure diffusion unless a velocity is given; ``{boundary: {species: c}}``."""
    doc = copy.deepcopy(examples.SPECIES_CHANNEL_STOKES_REACTOR)
    entry = doc["physics"]["reactor"]
    entry["species"] = {n: entry["species"][n] for n in "AB"}
    entry["reactions"] = []
    doc["geometry"]["components"]["channel"]["domain"]["xmax"] = 2
    del entry["mass_transfer"], entry["flow"]
    if velocity:
        entry["advection_velocity"] = velocity
    entry["prescribed_concentration"] = {t: {n: f"{c} mol/m^3" for n, c in per.items()} for t, per in given.items()}
    doc["mesh"]["element_size"] = size
    return doc


def supporting(top, size="0.05 mm"):
    doc = json.loads((EXAMPLES / "electrochemistry_binary_layer.json").read_text(encoding="utf-8"))
    doc["materials"]["electrolyte"] = {"electrical_conductivity": "1 S/m"}
    doc["physics"] = {"layer": {
        "type": "electrochemistry.tertiary2d", "temperature": "298.15 K", "transport": "supporting-electrolyte",
        "species": {"O": {"charge_number": 1, "diffusion_coefficient": "1e-9 m^2/s"}},
        "bulk": {"right": {"concentration": {"O": "10 mol/m^3"}, "electric_potential": "0 V"}},
        "prescribed_concentration": {"top": {"O": top}}}}
    doc["mesh"]["element_size"] = size
    return doc


@pytest.mark.parametrize("order", [("left", "bottom"), ("bottom", "left")])
def test_the_diffusive_inflows_grow_apart_and_their_sum_does_not(order):
    values = {"left": 3, "bottom": 1}
    left, bottom = [], []
    for size in ("0.125 mm", "0.0625 mm", "0.03125 mm"):
        result, warnings = solve(strip({t: {"A": values[t], "B": 1} for t in order}, size))
        assert [d.path for d in warnings] == [f"{PATH}.{order[1]}"]
        for word in ("grows without bound", "values of this mesh", "Their sum and the concentration field are not affected", "leave a gap",
                     f"A: {values[order[0]]} and {values[order[1]]} mol/m^3"):
            assert word in warnings[0].message
        assert "B:" not in warnings[0].message                                    # one concentration everywhere
        inflow = result.balance()["A"]["diffusive_inflow"]
        left.append(inflow["left"])
        bottom.append(inflow["bottom"])
    step = 1e-8 * 2 / (math.pi / 2) * math.log(2)
    assert np.diff(left) == pytest.approx([step, step], rel=0.02)
    assert np.diff(bottom) == pytest.approx([-step, -step], rel=0.02)
    assert np.abs(np.add(left, bottom)).max() < 1e-9 * abs(step)                  # a closed square: nothing accumulates


def test_the_channel_with_absorbing_walls_warns_at_each_wall():
    _result, warnings = solve(strip({"bottom": {"A": 0}, "top": {"A": 0}, "left": {"A": 1, "B": 1}},
                                    velocity=["1 mm/s", "0 mm/s"]))
    assert [d.path for d in warnings] == [f"{PATH}.left"] * 2
    assert "'bottom' and 'left'" in warnings[0].message and "'top' and 'left'" in warnings[1].message


@pytest.mark.parametrize("given", [
    {"left": {"A": 1, "B": 2}, "bottom": {"A": 1, "B": 2}},                     # one concentration of each
    {"left": {"A": 1, "B": 1}, "right": {"A": 0, "B": 1}},                      # the width of the square between them
    {"left": {"A": 1}, "bottom": {"B": 0}}])                                    # each species on one boundary
def test_boundaries_that_agree_or_do_not_touch_give_no_warning(given):
    assert solve(strip(given))[1] == []


def test_a_bulk_that_meets_a_prescribed_concentration_warns():
    rates = []
    for size in ("0.025 mm", "0.0125 mm", "0.00625 mm"):
        result, warnings = solve(supporting("5 mol/m^3", size))
        assert [d.path for d in warnings] == ["physics.layer.prescribed_concentration.top"]
        assert "O: 10 and 5 mol/m^3" in warnings[0].message
        rates.append(float(result.final.inward_species_rate_per_depth["right"]["O"]))
    step = 1e-9 * 5 / (math.pi / 2) * math.log(2)
    assert np.diff(rates) == pytest.approx([step, step], rel=0.02)
    assert solve(supporting("10 mol/m^3"))[1] == []


@pytest.mark.parametrize("name", ["species_tubular_reactor", "species_channel_stokes_reactor",
                                  "electrochemistry_binary_layer", "electrochemistry_porous_transient"])
def test_no_shipped_example_warns(name):
    assert solve(json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8")))[1] == []


def test_two_concentrations_that_differ_are_not_shown_as_the_same_number():
    _result, (warning,) = solve(strip({"left": {"A": 1, "B": 1}, "bottom": {"A": 1.0000001, "B": 1}}, size="0.5 mm"))
    assert "A: 1 and 1.0000001 mol/m^3" in warning.message or "A: 1.0000001 and 1 mol/m^3" in warning.message
