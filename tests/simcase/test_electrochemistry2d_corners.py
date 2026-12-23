# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``corner_nodes_taken_from`` of the electrochemistry kinds against the values the engine's solution holds at the nodes
two boundaries share."""
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solve(doc):
    result = run(Document.from_dict(doc), verbose=False)
    return result, result.summary()["corner_nodes_taken_from"]


def nodes_of(result, *tags):
    sets = [set(np.asarray(result.mesh.boundary_edges[t]).ravel().tolist()) for t in tags]
    return sorted(set.intersection(*sets))


def supporting(bulk, concentration, potential=None):
    """A supporting electrolyte with species O and P; ``bulk`` and ``concentration`` as ``{boundary: {species: c}}``."""
    doc = example("electrochemistry_binary_layer")
    doc["materials"]["electrolyte"] = {"electrical_conductivity": "1 S/m"}
    entry = {"type": "electrochemistry.tertiary2d", "temperature": "298.15 K", "transport": "supporting-electrolyte",
             "species": {n: {"charge_number": 1, "diffusion_coefficient": "1e-9 m^2/s"} for n in "OP"},
             "bulk": {t: {"concentration": {n: f"{c} mol/m^3" for n, c in per.items()}, "electric_potential": "0 V"}
                      for t, per in bulk.items()},
             "prescribed_concentration": {t: {n: f"{c} mol/m^3" for n, c in per.items()}
                                          for t, per in concentration.items()}}
    if potential:
        entry["prescribed_electric_potential"] = potential
    doc["physics"] = {"layer": entry}
    return doc


@pytest.mark.parametrize("order", [("bottom", "top", "left"), ("left", "bottom", "top"), ("bottom", "left", "top")])
def test_a_potential_node_holds_the_value_written_last(order):
    volts = {"bottom": 0.0, "top": 0.2, "left": 0.1}
    doc = example("electrochemistry_secondary_cell")
    del doc["physics"]["cell"]["electrodes"]
    doc["physics"]["cell"]["prescribed_electric_potential"] = {t: f"{volts[t]} V" for t in order}
    result, taken = solve(doc)
    expected = {}
    for wall in ("bottom", "top"):
        node, = nodes_of(result, wall, "left")
        value = result.electric_potential[node]
        keeper = wall if value == volts[wall] else "left"
        assert value == volts[keeper] and order.index(keeper) == max(order.index(wall), order.index("left"))
        loser = "left" if keeper == wall else wall
        expected.setdefault(loser, {})[keeper] = 1
    assert taken == {"electric_potential": expected}


@pytest.mark.parametrize("order", [("top", "left"), ("left", "top")])
def test_a_concentration_node_holds_the_value_set_last(order):
    given = {"top": {"O": 5, "P": 3}, "left": {"O": 1, "P": 3}}
    result, taken = solve(supporting({"right": {"O": 10, "P": 3}}, {t: given[t] for t in order}))
    corner, = nodes_of(result, "top", "left")
    assert result.concentration["O"][corner] == given[order[1]]["O"]
    beside_bulk, = nodes_of(result, "top", "right")                     # the bulk is set before prescribed_concentration
    assert result.concentration["O"][beside_bulk] == 5
    assert taken == {"concentration": {"O": {"right": {"top": 1}, order[0]: {order[1]: 1}}}}    # P agrees everywhere


def test_a_bulk_potential_gives_way_to_a_prescribed_one():
    result, taken = solve(supporting({"right": {"O": 10, "P": 3}}, {}, {"top": "1 mV"}))
    node, = nodes_of(result, "top", "right")
    assert result.electric_potential[node] == pytest.approx(1e-3, rel=1e-15)
    assert taken == {"electric_potential": {"right": {"top": 1}}}


@pytest.mark.parametrize("name", ["electrochemistry_secondary_cell", "electrochemistry_binary_layer",
                                  "electrochemistry_porous_transient"])
def test_the_shipped_examples_have_no_such_node(name):
    assert solve(example(name))[1] == {}
