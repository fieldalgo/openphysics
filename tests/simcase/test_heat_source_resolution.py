# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SOURCE-RESOLUTION``: a heated layer about one element thick loses the temperature rise inside it."""
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.source_resolution import CODE, heights

THIN, FLUX = 0.05e-3, 1e4                     # m, W/m^2 generated in the layer


def layers(conductivity=0.01, thickness=THIN, dimension=2, size="0.5 mm", layer_size=None, heated=True):
    """1 mm (100 W/(m K)), the heated layer, 1 mm (0.5 W/(m K)), 300 K at both ends."""
    parts = [("cold", 1.0, 100.0), ("heater", thickness * 1e3, conductivity), ("cover", 1.0, 0.5)]
    materials = {name: {"thermal_conductivity": f"{k} W/(m K)"} for name, _t, k in parts}
    entry = {"type": f"thermal.steady{dimension}d"}
    if heated:
        entry["heat_source_density"] = {"heater": f"{FLUX / thickness!r} W/m^3"}
    total = sum(t for _n, t, _k in parts)
    if dimension == 2:
        features, x = [], 0.0
        for name, t, _k in parts:
            features.append({"name": name, "type": "rect", "x": x, "y": 0, "w": t, "h": 1, "material": name})
            x += t
        if layer_size:
            features[1]["element_size"] = layer_size
        materials["rest"] = {"thermal_conductivity": "1 W/(m K)"}
        component = {"dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "rest"},
                     "domain": {"xmin": 0, "xmax": total, "ymin": 0, "ymax": 1}, "features": features}
        entry["prescribed_temperature"] = {"left": "300 K", "right": "300 K"}
    else:
        component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                     "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": total},
                     "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                         {"name": name, "thickness": t, "material": name} for name, t, _k in parts]}]}
        entry["prescribed_temperature"] = {"z0": "300 K", "z1": "300 K"}
    return {"openphysics": "0.3", "name": "layers", "geometry": {"version": 1, "components": {"c": component}},
            "materials": materials, "physics": {"heat": entry}, "mesh": {"element_size": size},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def highest(conductivity=0.01, thickness=THIN):
    """The exact largest rise over 300 K: the flux q x + f crosses the layer, f from the drop over the whole stack."""
    q, below, above = FLUX / thickness, 1e-3 / 100.0, 1e-3 / 0.5
    f = -(q * thickness ** 2 / (2 * conductivity) + q * thickness * above) / (below + thickness / conductivity + above)
    x = np.linspace(0, thickness, 20001)
    return float(np.max(-f * below - f * x / conductivity - q * x ** 2 / (2 * conductivity)))


#: q h^2 / (8 k) of the layer at 0.01 W/(m K), K
BEND = FLUX * THIN / (8 * 0.01)


def bend_of(told):
    return float(re.search(r"by ([0-9.e+-]+) K within", told[0]["message"])[1])


def solved(tree):
    result = run(Document.from_dict(tree), verbose=False)
    return result, [d for d in result.summary()["diagnostics"] if d["code"] == CODE]


@pytest.mark.parametrize("dimension, region", [(2, "heater"), (3, "heater")])
def test_a_heated_layer_of_one_element_is_reported(dimension, region):
    result, told = solved(layers(dimension=dimension))
    rise = float(np.max(result.temperature)) - 300
    assert abs(rise / highest() - 1) > 0.2                                        # what the warning is about
    assert [d["path"] for d in told] == [f"physics.heat.heat_source_density.{region}"]
    assert 0.6 * BEND < bend_of(told) <= 1.01 * BEND                         # an element's smallest height, up to the layer's


def test_the_advised_size_removes_it():
    _result, told = solved(layers())
    size = re.search(r"about ([0-9.e+-]+) m there", told[0]["message"])[1]
    result, told = solved(layers(layer_size=f"{size} m"))
    assert not told and float(np.max(result.temperature)) - 300 == pytest.approx(highest(), rel=0.05)


def test_no_word_without_heat_or_where_the_layer_conducts_well():
    assert not solved(layers(heated=False))[1]
    assert not solved(layers(conductivity=100.0))[1]


def rectangle(count):
    """A uniformly heated rectangle of the first document form, 20 mm long: rise q L^2/(8 k) = 5 K."""
    return {"openphysics": "0.3", "name": "bar", "geometry": {"length_unit": "mm", "depth": None, "domain": {
        "xmin": 0, "xmax": 20, "ymin": 0, "ymax": 1}}, "materials": {},
        "physics": {"heat": {"type": "thermal.steady2d", "thermal_conductivity": "1 W/(m K)",
                             "heat_source_density": "1e5 W/m^3", "prescribed_temperature": {"left": "300 K", "right": "300 K"}}},
        "mesh": {"subdivision_count": [count, 40 // count]}, "study": {"type": "single"},
        "results": {"save_fields": False, "plots": False}}


def test_a_table_conductivity_and_a_rectangle():
    tree = layers()
    tree["materials"]["heater"]["thermal_conductivity"] = {
        "model": "temperature_table", "temperature": {"unit": "K", "values": [200, 1000]},
        "values": {"unit": "W/(m K)", "values": [0.01, 0.01]}}
    assert solved(tree)[1][0]["message"] == solved(layers())[1][0]["message"]
    assert not solved(rectangle(40))[1]


def test_heights_of_a_triangle_and_a_tetrahedron():
    assert heights([[0, 0], [4, 0], [0, 3]], [[0, 1, 2]]) == pytest.approx([12 / 5])
    corner = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert heights(corner, [[0, 1, 2, 3]]) == pytest.approx([1 / np.sqrt(3)])


def test_the_heated_layers_own_conductivity_is_read():
    """A cover a hundred times better changes the span, not the bend."""
    for cover in ("0.5 W/(m K)", "50 W/(m K)"):
        tree = layers()
        tree["materials"]["cover"]["thermal_conductivity"] = cover
        assert 0.6 * BEND < bend_of(solved(tree)[1]) <= 1.01 * BEND


#: how a plate can lose its heat: the entry of its two sides, W/(m^2 K) or an emissivity, and 300 K around it
COOLED = {"convection": {"heat_transfer_coefficient": "10 W/(m^2 K)"},
          "radiation": {"emissivity": 0.9},
          "natural_convection": {"heat_transfer_coefficient": "5 W/(m^2 K)", "reference_temperature_difference": "10 K",
                                 "exponent": 0.25}}


@pytest.mark.parametrize("kind", COOLED)
def test_a_plate_that_only_its_surroundings_cool_is_silent(kind):
    """2 mm, far above its surroundings and almost uniform: the bend is nothing beside the rise over the ambient temperature."""
    tree = rectangle(2)
    tree["mesh"]["subdivision_count"] = [2, 1]
    tree["geometry"]["domain"].update(xmax=2)
    heat = tree["physics"]["heat"]
    heat.update(heat_source_density="1e6 W/m^3", prescribed_temperature={},
                **{kind: {side: {**COOLED[kind], "ambient_temperature": "300 K"} for side in ("left", "right")}})
    result, told = solved(tree)
    temperature = np.asarray(result.temperature)
    assert temperature.min() > 340 and np.ptp(temperature) < 1
    assert not told


def test_an_ambient_that_takes_no_heat_does_not_widen_the_span():
    from simcase.source_resolution import ambients
    entry = {"convection": {"a": {"heat_transfer_coefficient": 0.0, "ambient_temperature": 900.0},
                            "b": {"heat_transfer_coefficient": 5.0, "ambient_temperature": 280.0}},
             "radiation": {"a": {"emissivity": 0.0, "ambient_temperature": 4.0}, "b": {"emissivity": 0.5, "ambient_temperature": 290.0}},
             "enclosure_radiation": {"c": {"emissivity": 0.5, "ambient_temperature": 310.0}},
             "prescribed_temperature": {"d": 300.0}, "type": "thermal.steady2d"}
    assert ambients(entry) == [280.0, 290.0, 310.0]


def test_a_conductivity_that_depends_on_the_direction_counts_as_its_smallest():
    from types import SimpleNamespace

    from simcase.conductivity_resolution import differences
    from simcase.source_resolution import bends, smallest
    turned = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    assert smallest([40.0, 7.0, 5.0]) == 5.0 and smallest(3.0) == 3.0
    assert smallest(turned @ np.diag([40.0, 7.0, 5.0]) @ turned.T) == pytest.approx(5.0)
    mesh = SimpleNamespace(nodes=np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]]), tets=np.array([[0, 1, 2, 3]]),
                           regions=np.array([0]), region_names=["a"])
    for k in ([40.0, 7.0, 5.0], {"a": np.diag([40.0, 7.0, 5.0])}):
        assert bends(mesh, k, 120.0, np.zeros(4)) == pytest.approx([120.0 / 3 / (8 * 5.0)])
        assert not differences(mesh, k, np.arange(4.0))[0].any()


def one_temperature(dimension, source="1e6 W/m^3", size="10 mm", layers=1):
    """A plate 1 mm thick (0.5 W/(m K)) with 300 K on both faces: with one element through it, no node is free."""
    if dimension == 2:
        component = {"dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "body"},
                     "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}, "features": []}
        faces = ("bottom", "top")
    else:
        component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                     "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 1},
                     "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                         {"name": f"body{i}", "thickness": 1 / layers, "material": "body"} for i in range(layers)]}]}
        faces = ("z0", "z1")
    return {"openphysics": "0.3", "name": "plate", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"body": {"thermal_conductivity": "0.5 W/(m K)"}},
            "physics": {"heat": {"type": f"thermal.steady{dimension}d", "heat_source_density": source,
                                 "prescribed_temperature": dict.fromkeys(faces, "300 K")}},
            "mesh": {"element_size": size}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


@pytest.mark.parametrize("dimension", [2, 3])
def test_a_heated_plate_whose_nodes_all_have_one_temperature_is_reported(dimension):
    """The whole rise, q t^2/(8 k) = 0.25 K, is lost. The warning divided by the span of 0 K, and the run ended in an OverflowError
    (found 2026-12-31)."""
    result, told = solved(one_temperature(dimension))
    assert np.ptp(result.temperature) == 0
    assert [d["path"] for d in told] == ["physics.heat.heat_source_density"]
    message = told[0]["message"]
    assert "All nodes of the mesh have one temperature" in message and "through its 0.001 m" in message
    assert 0.99 * 0.125 <= bend_of(told) <= 1.01 * 0.25                 # a triangle that halves a square: its height is t/sqrt(2)
    size = re.search(r"about ([0-9.e+-]+) m there", message)[1]
    count = int(re.search(r"(\d+) or more", message)[1])
    advised = {"size": f"{size} m"} if dimension == 2 else {"size": "2 mm", "layers": count}
    result, told = solved(one_temperature(dimension, **advised))
    assert not told and float(np.max(result.temperature)) - 300 == pytest.approx(0.25, rel=0.02)


@pytest.mark.parametrize("source, reported", [("-1e6 W/m^3", True), ("0 W/m^3", False), ("1e-9 W/m^3", False)])
def test_one_temperature_with_a_sink_no_heat_or_heat_below_its_rounding(source, reported):
    _result, told = solved(one_temperature(2, source))
    assert bool(told) is reported
