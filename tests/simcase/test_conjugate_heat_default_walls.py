# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.conjugate2d`` and ``thermal.conjugate3d``: a border of the fluid that no flow key names is a no-slip wall
(docs/packages/simcase/conjugate_heat.md), not an open one, and a point two boundaries share does not depend on the order
of the keys. Water over a heated copper plate, 20 mm/s at the left."""
import copy

import numpy as np
import pytest

import simcase
from simcase import Document
from simcase.diagnostics import DocumentError

INLET, WALL, OPEN = ["20 mm/s", "0 m/s", "0 m/s"], ["0 m/s"] * 3, ["0 Pa"] * 3
NOTE = "physics.cooling.flow.prescribed_velocity"


def channel(dimension, velocity, traction=("right",), element=None):
    """The 10 mm long, 2 mm high channel on a 1 mm plate; ``velocity``: {boundary: three components}."""
    n = dimension
    box = {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 3 if n == 2 else 2}
    if n == 2:
        block = {"dimension": "2d", "depth": None, "domain": box, "background": {"material": "water"},
                 "features": [{"name": "plate", "type": "rect", "x": 0, "y": 0, "w": 10, "h": 1, "material": "copper"}]}
    else:
        block = {"dimension": "3d", "domain": {**box, "zmin": 0, "zmax": 3}, "background": {"material": None},
                 "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                     {"name": "plate", "thickness": 1, "material": "copper"},
                     {"name": "channel", "thickness": 2, "material": "water"}]}]}
    return {"openphysics": "0.3", "name": "channel on a plate", "geometry": {
                "version": 1, "components": {"channel": {"length_unit": "mm", **block}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "copper": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"cooling": {
                "type": f"thermal.conjugate{n}d",
                "flow": {"prescribed_velocity": {b: v[:n] for b, v in velocity.items()},
                         **({"traction": {b: OPEN[:n] for b in traction}} if traction else {})},
                "prescribed_temperature": {"left": "300 K"},
                "inward_heat_flux": {"bottom" if n == 2 else "z0": "2e4 W/m^2"}}},
            "mesh": {"element_size": element or ("0.5 mm" if n == 2 else "2 mm")}}


def solved(tree):
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    notes = [d for d in result.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY" and d.path == NOTE]
    return result, {tag: v["flow"] for tag, v in result.boundary_flows().items()}, notes


@pytest.mark.parametrize("dimension, walls", [(2, ["top"]), (3, ["bottom", "top", "z1"])])
def test_an_unnamed_border_is_the_wall_the_document_could_write(dimension, walls):
    result, flows, notes = solved(channel(dimension, {"left": INLET}))
    written, _flows, none = solved(channel(dimension, {**{w: WALL for w in walls}, "left": INLET}))
    assert flows["right"] == pytest.approx(-flows["left"], rel=1e-9)            # 2D: 0.56 of it while "top" was open
    assert not any(abs(flows[w]) > 1e-12 * abs(flows["left"]) for w in walls)
    for name, values in written.arrays().items():
        assert np.array_equal(result.arrays()[name], values), name
    assert [d.message.split(" has no")[0] for d in notes] == [
        "the fluid's border on " + ", ".join(map(repr, walls))] and "no-slip wall" in notes[0].message
    assert not none


def test_a_border_named_in_part_is_a_wall_on_the_rest():
    tree = channel(2, {"slot": INLET})                          # the outer border of the upper left corner region
    block = tree["geometry"]["components"]["channel"]
    block["features"].append({"name": "port", "type": "rect", "x": 0, "y": 2, "w": 1, "h": 1, "material": "water"})
    block["selections"] = {"slot": {"boundary": {"between": ["port", "exterior"]}}}
    entry = tree["physics"]["cooling"]
    entry["prescribed_temperature"] = {"slot": "300 K"}
    result, flows, notes = solved(tree)
    assert [flows["right"], -flows["left"]] == pytest.approx([-flows["slot"]] * 2, rel=1e-9)      # "left" holds "slot"
    assert "'left', 'top'" in notes[0].message
    nodes, map_ = result.arrays()["node_coordinates"], result.arrays()["flow_node_to_node"]
    speed = np.linalg.norm(result.arrays()["velocity"][:len(map_)], axis=1)
    x, y = nodes[map_].T
    below = (x < 1e-9) & (y < 1.9e-3)
    assert below.sum() >= 2 and not speed[below].any()


def test_a_border_named_by_a_zero_traction_stays_open():
    _result, flows, notes = solved(channel(2, {"left": INLET}, ("right", "top")))
    assert flows["top"] > 0.3 * -flows["left"] and not notes


@pytest.mark.parametrize("dimension", [2, 3])
def test_an_inlet_without_an_outlet_is_refused(dimension):
    with pytest.raises(DocumentError, match="bring more fluid in than out, and no boundary is open") as caught:
        simcase.run(Document.from_dict(channel(dimension, {"left": INLET}, ())), verbose=False)
    assert caught.value.code == "E-CONTRACT" and caught.value.path == "physics.cooling.flow.traction"


@pytest.mark.parametrize("dimension, walls", [(2, ["top"]), (3, ["bottom", "top", "z1"])])
def test_the_order_of_the_keys_does_not_change_the_flow(dimension, walls):
    """The points an inlet shares with a wall are the wall's, whichever is written first."""
    still = {w: WALL for w in walls}
    first = solved(channel(dimension, {"left": INLET, **still}))[0]
    last = solved(channel(dimension, {**still, "left": INLET}))[0]
    for name, values in last.arrays().items():
        assert np.array_equal(first.arrays()[name], values), name
    assert first.pressure_drop(first.boundary_flows()) == last.pressure_drop(last.boundary_flows())
