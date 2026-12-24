# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two boundaries that meet at one prescribed value divide the current, charge or heat of the node between them: two
mirrored pads side by side on a flat side get equal values, whatever their names and order, and the sum is kept."""
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run, shared_nodes

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
MATERIAL = {"electric.steady2d": {"electrical_conductivity": "100 S/m"},
            "joule.steady2d": {"electrical_conductivity": "100 S/m", "thermal_conductivity": "10 W/(m K)"},
            "em.electrostatics2d": {"relative_permittivity": 1}, "em.electrostatics3d": {"relative_permittivity": 1}}
MATERIAL["joule.temperature2d"] = MATERIAL["joule.steady2d"]


def pads(kind, size, names=("p1", "p2"), order=None):
    """A 2 mm x 1 mm plate (a 1 mm deep box in 3D) with two 0.5 mm pads at 1 V, mirrored about x = 1 mm, below 0 V."""
    solid = kind.endswith("3d")
    domain = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}
    features = [{"name": n, "type": "rect", "material": "m", "x": x, "y": 0, "w": 0.5, "h": 0.5}
                for n, x in (("f", 0.5), ("g", 1))]
    if solid:
        domain.update(zmin=0, zmax=1)
        features = [{"name": n, "type": "box", "material": "m", "xmin": x, "xmax": x + 0.5, "ymin": 0.25, "ymax": 0.75,
                     "zmin": 0, "zmax": 0.5} for n, x in (("f", 0.5), ("g", 1))]
    component = {"dimension": "3d" if solid else "2d", "length_unit": "mm", "domain": domain,
                 "background": {"material": "m"}, "features": features,
                 "selections": {n: {"boundary": {"between": [f, "exterior"]}} for n, f in zip(names, "fg")}}
    if solid:
        component["selections"]["roof"] = {"boundary": "domain.z1"}
    else:
        component["depth"] = None
    top = "roof" if solid else "top"
    volts = {names[0]: "1 V", names[1]: "1 V", top: "0 V"}
    entry = {"type": kind, "prescribed_electric_potential": {n: volts[n] for n in order or volts}}
    if "joule" in kind:
        entry["prescribed_temperature"] = {top: "300 K"}
    if kind == "joule.temperature2d":
        entry.update(initial_temperature="300 K", iteration={
            "relaxation_factor": 1, "temperature_tolerance": "1e-8 K", "relative_tolerance": 1e-10, "iteration_limit": 50})
    return {"openphysics": "0.3", "name": "pads", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"m": MATERIAL[kind]}, "physics": {"p": entry}, "mesh": {"element_size": size},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def totals(doc):
    result = run(Document.from_dict(doc), verbose=False)
    summary = result.summary()
    found = summary.get("charge_per_depth") or summary.get("charge") or summary["balance"]["outward_current_per_depth"]
    return {name: entry["value"] for name, entry in found.items()}


@pytest.mark.parametrize("kind", ["electric.steady2d", "joule.steady2d", "joule.temperature2d", "em.electrostatics2d"])
@pytest.mark.parametrize("size", ["0.25 mm", "0.1 mm"])
def test_mirrored_pads_get_equal_values_whatever_their_names_and_order(kind, size):
    first = totals(pads(kind, size))
    assert first["p1"] == pytest.approx(first["p2"], rel=1e-3)
    assert first["p1"] + first["p2"] == pytest.approx(-first["top"], rel=1e-9)
    renamed = totals(pads(kind, size, names=("p2", "p1")))
    assert (renamed["p2"], renamed["p1"]) == pytest.approx((first["p1"], first["p2"]), rel=1e-9)
    reordered = totals(pads(kind, size, order=("top", "p2", "p1")))
    assert reordered == pytest.approx(first, rel=1e-9)


def test_electrodes_of_a_box_do_not_depend_on_their_order():
    first = totals(pads("em.electrostatics3d", "0.25 mm"))
    other = totals(pads("em.electrostatics3d", "0.25 mm", order=("p2", "roof", "p1")))
    assert other == pytest.approx(first, rel=1e-9)
    assert first["p1"] == pytest.approx(first["p2"], rel=0.02)              # the tetrahedra are not mirrored
    assert first["p1"] + first["p2"] == pytest.approx(-first["roof"], rel=1e-9)


def test_electrodes_at_different_potentials_keep_the_rule_of_the_first_name():
    doc = pads("em.electrostatics2d", "0.25 mm")
    doc["physics"]["p"]["prescribed_electric_potential"]["p2"] = "0.5 V"
    result = run(Document.from_dict(doc), verbose=False)
    assert result.charge == pytest.approx(dict(result.solved.charge_per_depth), rel=1e-12)


@pytest.mark.parametrize("solid", [False, True])
def test_heated_pads_in_a_flow_do_not_depend_on_their_order(solid):
    doc = json.loads((EXAMPLES / f"{'conjugate_block_duct3d' if solid else 'conjugate_chip_channel'}.json").read_text(
        encoding="utf-8"))
    component = next(iter(doc["geometry"]["components"].values()))
    entry = doc["physics"]["cooling"]
    del entry["heat_source_density"]
    if solid:
        component["features"] = [{"name": n, "type": "box", "xmin": x, "xmax": x + 1, "ymin": 0.5, "ymax": 1.5, "zmin": 0,
                                  "zmax": 0.6, "material": "copper"} for n, x in (("f", 3), ("g", 4))]
        component["selections"].update(walls={"boundary": {"any": ["domain.y0", "domain.y1", "domain.z1"]}})
    else:
        component["features"] = [{"name": n, "type": "rect", "x": x, "y": 0, "w": 1.5, "h": 1, "material": "silicon"}
                                 for n, x in (("f", 6), ("g", 7.5))]
        component["selections"] = {}
    component["selections"].update({n: {"boundary": {"between": [f, "exterior"]}} for n, f in (("p1", "f"), ("p2", "g"))})
    doc["mesh"]["element_size"] = "0.8 mm" if solid else "0.5 mm"
    inlet = "inlet" if solid else "left"
    found = []
    for order in (("p1", "p2"), ("p2", "p1")):
        entry["prescribed_temperature"] = {inlet: "300 K", **{n: "320 K" for n in order}}
        result = run(Document.from_dict(doc), verbose=False)
        found.append(result.heat_by_tag())
        reaction = result.heat.reaction_heat_rate if solid else result.heat.reaction_heat_rate_per_depth
        assert sum(found[-1].values()) == pytest.approx(float(np.sum(reaction)), rel=1e-9)
    assert found[1] == pytest.approx(found[0], rel=1e-9)


def test_the_division_follows_the_lengths_and_leaves_other_names_out():
    nodes = np.array([[0.0, 0.0], [1.0, 0.0], [4.0, 0.0], [9.0, 0.0], [9.0, 1.0]])
    edges = {"a": np.array([[0, 1]]), "b": np.array([[1, 2]]), "c": np.array([[3, 4]])}
    sizes = {name: shared_nodes.measures(nodes, e) for name, e in edges.items()}
    values = np.array([1.0, 8.0, 5.0, 7.0, 7.0])
    assert shared_nodes.divided(edges, sizes, values) == {"a": 1.0 + 2.0, "b": 6.0 + 5.0}
    assert shared_nodes.divided(edges, sizes, values, {"a": 0, "b": 1, "c": 1}) == {"a": 9.0, "b": 5.0}
    triangle = np.array([[0.0, 0, 0], [2, 0, 0], [0, 3, 0]])
    assert shared_nodes.measures(triangle, [[0, 1, 2]]) == pytest.approx([3.0])
    ring = shared_nodes.measures(nodes, edges["b"], axisymmetric=True)
    assert ring == pytest.approx([np.pi * (4.0 ** 2 - 1.0 ** 2)])                    # the annulus from r = 1 to 4
