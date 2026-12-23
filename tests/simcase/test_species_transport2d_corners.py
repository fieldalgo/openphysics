# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``species.transport2d`` documents whose prescribed concentrations meet at a corner: an inlet beside a wall carries
what it prescribes whatever is written first, and what two inlets lose is in the summary and a warning."""
import copy
import itertools

import numpy as np
import pytest

from simcase import Document, examples, run

ORDERS = list(itertools.permutations(("bottom", "top", "left")))


def channel(order, size="0.5 mm", flow=True, transient=False, values=(("left", 1), ("bottom", 0), ("top", 0))):
    doc = copy.deepcopy(examples.SPECIES_CHANNEL_STOKES_REACTOR)
    entry = doc["physics"]["reactor"]
    entry["species"], entry["reactions"] = {"A": entry["species"]["A"]}, []
    del entry["mass_transfer"]
    if not flow:
        del entry["flow"]
        entry["advection_velocity"] = ["1 mm/s", "0 mm/s"]
    values = dict(values)
    entry["prescribed_concentration"] = {t: {"A": f"{values[t]} mol/m^3"} for t in order if t in values}
    doc["mesh"]["element_size"] = size
    if transient:
        doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.5, 1]}}
        entry.update(initial_concentration={"A": "0 mol/m^3"}, time_stepping="fixed")
    return doc


def corner_edge(result):
    """The length of the bottom's edge at the corner with the left side, m."""
    x, y = result.arrays()["node_coordinates"].T
    return np.min(x[(y == y.min()) & (x > x.min())]) - x.min()


def solve(doc):
    result = run(Document.from_dict(doc), verbose=False)
    warnings = [d for d in result.doc.diagnostics if d.code == "W-PRESCRIBED-INFLOW"]
    return result, result.summary(), warnings


@pytest.mark.parametrize("flow", [True, False])
@pytest.mark.parametrize("size, transient", [("0.5 mm", False), ("0.25 mm", False), ("0.5 mm", True)])
def test_an_inlet_beside_walls_carries_its_concentration_in_every_order(size, transient, flow):
    first = None
    for order in ORDERS:
        result, summary, warnings = solve(channel(order, size, flow, transient))
        field = result.arrays()["concentration"]
        first = field if first is None else first
        assert np.array_equal(field, first)
        # 1 mm/s x 1 mol/m^3 x 2 mm
        inlet = summary["prescribed_inflow"]["A"]["left"]
        assert inlet["requested"]["unit"] == "mol/(m s)"
        assert inlet["requested"]["value"] == pytest.approx(2e-6, rel=1e-10)
        assert inlet["actual"]["value"] == pytest.approx(2e-6, rel=1e-10)
        # the transient balance is summed over the run of 1 s
        assert summary["balance"]["A"]["advective_inflow"]["left"] == pytest.approx(2e-6, rel=1e-10)
        assert summary["corner_nodes_taken_from"] == {"A": {"bottom": {"left": 1}, "top": {"left": 1}}}
        assert not warnings


def test_two_inlets_at_a_corner_warn_with_the_size_of_the_loss():
    fields = []
    for order in (("left", "bottom"), ("bottom", "left")):
        doc = channel(order, flow=False, values={"left": 1, "bottom": 2})
        doc["physics"]["reactor"]["advection_velocity"] = ["1 mm/s", "0.1 mm/s"]
        result, summary, warnings = solve(doc)
        fields.append(result.concentration["A"])
        inflow = summary["prescribed_inflow"]["A"]
        assert inflow["left"]["actual"]["value"] == pytest.approx(inflow["left"]["requested"]["value"], rel=1e-10)
        # the bottom's end node holds 1, not 2 mol/m^3, over half an edge at 0.1 mm/s
        assert inflow["bottom"]["requested"]["value"] == pytest.approx(2 * 1e-4 * 20e-3, rel=1e-10)
        lost = inflow["bottom"]["requested"]["value"] - inflow["bottom"]["actual"]["value"]
        assert lost == pytest.approx(1 * 1e-4 * corner_edge(result) / 2, rel=1e-10)
        assert summary["corner_nodes_taken_from"] == {"A": {"bottom": {"left": 1}}}
        assert not warnings                                                      # 0.4 % of the largest inflow
    assert np.array_equal(*fields)

    doc = channel(("left", "bottom"), flow=False, values={"left": 1, "bottom": 2})
    doc["physics"]["reactor"]["advection_velocity"] = ["0.1 mm/s", "0.09 mm/s"]
    doc["physics"]["reactor"]["prescribed_concentration"]["bottom"] = {"A": "0.1 mol/m^3"}
    result, summary, warnings = solve(doc)
    assert [d.path for d in warnings] == ["physics.reactor.prescribed_concentration.bottom.A"]
    inflow = summary["prescribed_inflow"]["A"]["bottom"]
    share = abs(inflow["actual"]["value"] - inflow["requested"]["value"]) / 2e-7
    assert share == pytest.approx(0.9 * 9e-5 * corner_edge(result) / 2 / 2e-7, rel=1e-10)
    assert f"{100 * share:.3g} %" in warnings[0].message and "'left'" in warnings[0].message


def test_a_name_that_fluid_enters_and_leaves_by_gives_no_false_warning():
    doc = channel(("left",), flow=False)
    entry = doc["physics"]["reactor"]
    entry["advection_velocity"] = ["1 mm/s", "0.2 mm/s"]
    doc["geometry"]["components"]["channel"]["selections"] = {"lid": {"boundary": {"any": ["domain.left", "domain.top"]}}}
    entry["prescribed_concentration"] = {"lid": {"A": "1 mol/m^3"}, "right": {"A": "0 mol/m^3"}}
    _result, summary, warnings = solve(doc)
    inflow = summary["prescribed_inflow"]["A"]
    assert list(inflow) == ["lid"] and not warnings
    assert inflow["lid"]["requested"]["value"] == pytest.approx(2e-6, rel=1e-10)
    assert inflow["lid"]["actual"]["value"] == pytest.approx(2e-6, rel=1e-10)


def test_the_shipped_examples_have_no_such_node():
    for name in ("SPECIES_TUBULAR_REACTOR", "SPECIES_CHANNEL_STOKES_REACTOR"):
        _result, summary, warnings = solve(getattr(examples, name))
        assert summary["corner_nodes_taken_from"] == {} and summary["prescribed_inflow"] == {} and not warnings
