# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TRANSIENT-OVERSHOOT``: a transient heat document whose temperature leaves the range conduction allows."""
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.heat_range import CODE, range_note

HOT = {"heat_transfer_coefficient": "10000 W/(m^2 K)", "ambient_temperature": "400 K"}


def rectangle(step, count=5, initial="300 K", **entry):
    """A 10 mm x 2 mm rectangle of 10 x 2 cells, k 1 W/(m K), rho c 1e6 J/(m^3 K)."""
    return {"openphysics": "0.3", "name": "slab", "geometry": {"length_unit": "mm", "depth": None, "domain": {
        "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}}, "materials": {},
        "physics": {"heat": {"type": "thermal.transient2d", "thermal_conductivity": "1 W/(m K)",
                             "volumetric_heat_capacity": "1e6 J/(m^3 K)", "initial_temperature": initial,
                             "prescribed_temperature": {}, **entry}},
        "mesh": {"subdivision_count": [10, 2]},
        "study": {"type": "transient", "time": {"unit": "s", "values": [k * step for k in range(count + 1)]}},
        "results": {"save_fields": True, "plots": False}}


def regions(step, axisymmetric=False):
    """The same material as a region document; one side stepped to 400 K by a table."""
    tree = rectangle(step)
    component = {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2},
                 "background": {"material": "body"}, "features": []}
    if axisymmetric:
        component["dimension"] = "axisymmetric"
        del component["depth"]
    side = "right" if axisymmetric else "left"
    tree["geometry"] = {"version": 1, "components": {"slab": component}}
    tree["materials"] = {"body": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"}}
    tree["physics"]["heat"] = {"type": "thermal.transient2d", "initial_temperature": "300 K",
                               "prescribed_temperature": {side: {"unit": "K", "values": [300] + [400] * 5}}}
    tree["mesh"] = {"element_size": "1 mm"}
    return tree


def stack(step):
    """The same slab in 3D, heated through its bottom."""
    tree = regions(step)
    tree["geometry"]["components"]["slab"] = {
        "dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 10},
        "background": {"material": None}, "features": [{"name": "slab", "type": "layers", "z0": 0, "layers": [
            {"name": "slab", "thickness": 10, "material": "body"}]}]}
    tree["physics"]["heat"] = {"type": "thermal.transient3d", "initial_temperature": "300 K", "convection": {"z0": dict(HOT)}}
    return tree


def solved(tree):
    doc = Document.from_dict(tree)
    result = run(doc, verbose=False)
    told = [d for d in result.summary()["diagnostics"] if d["code"] == CODE]
    return doc, result, told


BUILDS = [lambda dt: rectangle(dt, convection={"left": HOT}), regions, lambda dt: regions(dt, True), stack]
NAMES = ["rectangle", "regions", "axisymmetric", "3d"]


@pytest.mark.parametrize("build", BUILDS, ids=NAMES)
def test_a_heated_body_colder_than_its_start_is_reported(build):
    _doc, result, told = solved(build(0.01))
    assert [d["path"] for d in told] == ["study.time"]
    lowest = float(np.min(result.temperature))
    assert lowest < 299 and f"is at {lowest:.6g} K" in told[0]["message"] and "below the lowest" in told[0]["message"]
    _doc, result, told = solved(build(1.0))                             # long enough for heat to cross an element
    assert not told and float(np.min(result.temperature)) > 300 - 1e-6


@pytest.mark.parametrize("build", BUILDS, ids=NAMES)
def test_the_advised_step_and_the_advised_size_remove_it(build):
    """The message's own numbers, put into the document."""
    text = solved(build(0.01))[2][0]["message"]
    step = float(re.search(r"at least ([0-9.e+-]+) s there", text)[1])
    size = float(re.search(r"at most ([0-9.e+-]+) m where", text)[1])
    assert not solved(build(step))[2]
    tree = build(0.01)
    if "subdivision_count" in tree["mesh"]:
        tree["mesh"]["subdivision_count"] = [int(np.ceil(np.sqrt(2) * 0.01 / size)), int(np.ceil(np.sqrt(2) * 0.002 / size))]
    else:
        tree["mesh"]["element_size"] = f"{size / 1.8} m"                      # an element_size is not its longest edge
        if tree["physics"]["heat"]["type"] == "thermal.transient3d":            # a thinner column: fewer elements
            tree["geometry"]["components"]["slab"]["domain"].update(xmax=0.5, ymax=0.5, zmax=2)
            tree["geometry"]["components"]["slab"]["features"][0]["layers"][0]["thickness"] = 2
    assert not solved(tree)[2]


def test_a_cooled_body_hotter_than_its_start_is_reported():
    cold = {"heat_transfer_coefficient": "10000 W/(m^2 K)", "ambient_temperature": "300 K"}
    _doc, result, told = solved(rectangle(0.01, initial="400 K", convection={"left": cold}))
    assert len(told) == 1 and "above the highest" in told[0]["message"] and float(np.max(result.temperature)) > 401


def test_the_note_is_on_the_callers_document_once():
    doc = Document.from_dict(rectangle(0.01, convection={"left": HOT}))
    for _ in range(2):
        run(doc, verbose=False)
    assert len([d for d in doc.diagnostics if d.code == CODE]) == 1


TIME = [0.0, 1.0, 2.0]


def history(*rows):
    return np.array(rows, dtype=float)


@pytest.mark.parametrize("entry, rows, reported", [
    ({}, ([300, 400], [295, 400], [300, 400]), True),
    ({}, ([300, 400], [299.5, 400], [300, 400]), False),                                          # within 1 % of the span
    ({"heat_source_density": -1.0}, ([300, 400], [250, 400], [250, 400]), False),                 # a sink may cool
    ({"heat_source_density": -1.0}, ([300, 400], [300, 410], [300, 400]), True),                  # but not heat
    ({"heat_source_density": {"a": 1.0, "b": -1.0}}, ([300, 400], [250, 450], [250, 450]), False),
    ({"inward_heat_flux": {"left": 5.0}}, ([300, 400], [300, 450], [300, 460]), False),
    ({"inward_heat_flux": {"left": 5.0}}, ([300, 400], [290, 450], [300, 460]), True),
    ({"prescribed_temperature": {"left": [300, 280, 300]}}, ([300, 400], [280, 400], [285, 400]), False),
    ({"prescribed_temperature": {"left": [300, 300, 280]}}, ([300, 400], [280, 400], [280, 400]), True),   # not yet given
    ({"convection": {"left": {"heat_transfer_coefficient": 1.0, "ambient_temperature": 200.0}}},
     ([300, 400], [250, 400], [230, 400]), False),
    ({"convection": {"left": {"heat_transfer_coefficient": 0.0, "ambient_temperature": 200.0}}},
     ([300, 400], [250, 400], [230, 400]), True),
    ({"radiation": {"left": {"emissivity": 0.0, "ambient_temperature": 200.0}}}, ([300, 400], [250, 400], [230, 400]), True),
    ({"radiation": {"left": {"emissivity": 0.5, "ambient_temperature": 200.0}}}, ([300, 400], [250, 400], [230, 400]), False)])
def test_the_range_counts_what_can_heat_and_cool(entry, rows, reported):
    assert (range_note(entry, TIME, history(*rows), [[0.0], [1.0]], [[0, 1]], 1.0) is not None) == reported
