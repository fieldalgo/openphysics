# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stage 3, first lowering: a version 1 ``layers`` component as a Wavebit RCWA stack.

Pre-registered (2026-12-23; fixed before implementation):
- W1: the lowered stack against the same structure written by hand in Wavebit, with literal numbers
  that share no code with the lowering: per-order reflectance and transmittance differ by exactly 0
  where both hold the same doubles (a circle with a notch; three layers with two maps; a polygon and
  a trapezoid; a line spanning the cell; a domain off the origin; a document written in micrometres
  and lowered to nanometres), and by at most 1e-12 where the unit of the lowered lengths differs
  (the micrometre document lowered to micrometres, wavelength scaled).
- W2: 25 seeded documents (1-3 layers, a footprint of 1-4 rect, circle, polygon and trapezoid features
  inside a cell off the origin, maps that sometimes remap a region or the background): Wavebit's own
  sampling of every lowered layer (``rcwa.sample_structure``, 64 x 64 cell-centred samples) against
  an oracle that reads the written numbers and shares no code with the lowering (exact rational
  point membership, the last feature wins, then the map). 0 mismatches among the samples whose point
  and its four neighbours one sample away agree in the oracle (a sample beside a boundary may be a
  blend in Wavebit's renderer).
- W3: one document per refusal: its code, its path and every name in the message.
- W4: R + T = 1 within 1e-10 on every lossless W1 structure.

The refusals (W3) need no Wavebit and run without it; W1, W2 and W4 are skipped where it is not
installed.
"""

import copy
import random
from fractions import Fraction

import numpy as np
import pytest

from simcase.geometry_document import GeometryError, parse
from simcase.geometry_wavebit import DEFAULT_UNIT, WAVEBIT_UNITS, RcwaStack, rcwa_stack

EPSILON = {"air": 1.0, "SiO2": 1.45 ** 2, "TiO2": 2.4 ** 2, "Si3N4": 2.0 ** 2, "resist": 1.6 ** 2}


def _wavebit():
    wavebit = pytest.importorskip("wavebit")
    from wavebit import rcwa
    return wavebit, rcwa, {name: wavebit.Material(epsilon=value) for name, value in EPSILON.items()}


def _document(footprint_features, layers, *, unit="nm", xmin=-225, xmax=225, ymin=-225, ymax=225, zmax=None,
              background="air", parameters=None, footprint_extra=None):
    height = sum(lay["thickness"] for lay in layers) if zmax is None else zmax
    cell = {"dimension": "2d", "length_unit": unit, "depth": None,
            "domain": {"xmin": xmin, "xmax": xmax, "ymin": ymin, "ymax": ymax},
            "background": {"material": background}, "features": footprint_features}
    cell.update(footprint_extra or {})
    return {"openphysics": "0.3", "geometry": {
        "version": 1, "parameters": parameters or {},
        "components": {
            "cell": cell,
            "meta": {"dimension": "3d", "length_unit": unit,
                     "domain": {"xmin": xmin, "xmax": xmax, "ymin": ymin, "ymax": ymax, "zmin": 0, "zmax": height},
                     "background": {"material": background},
                     "features": [{"id": "stack", "name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}}}


PILLAR = [{"name": "pillar", "type": "circle", "cx": 0, "cy": 0, "r": 100, "material": "TiO2"},
          {"name": "notch", "type": "rect", "x": 40, "y": -30, "w": 100, "h": 60, "material": "air"}]


def _solve(rcwa, wavebit, stack, units, wavelength=633.0, orders=(3, 3)):
    problem = rcwa.Problem(stack=stack, units=units, excitation=rcwa.Excitation(
        wavelength=wavelength, sources=(rcwa.PlaneWave(polarization="s"),)))
    result = rcwa.run(problem, numerics=rcwa.Numerics(orders=orders))
    return np.asarray(result.R), np.asarray(result.T)


def _hand(rcwa, wavebit, layers, period=(450.0, 450.0), top="air", bottom="SiO2", length="nm"):
    m = {name: wavebit.Material(epsilon=value) for name, value in EPSILON.items()}
    built = [rcwa.Layer(thickness=t, background=m[bg],
                        regions=[rcwa.Region(geometry=g, material=m[name]) for g, name in regions])
             for t, bg, regions in layers]
    return rcwa.Stack(period=period, layers=built, top=m[top], bottom=m[bottom]), wavebit.Units(length=length)


def _w1_cases(rcwa):
    """name -> (document, lowering arguments, hand-written layers and stack arguments, wavelength)."""
    notch = [(rcwa.Circle(radius=100.0, center=(0.0, 0.0)), "TiO2"),
             (rcwa.Rectangle(size=(100.0, 60.0), center=(90.0, 0.0)), "air")]
    cases = {}
    cases["a circle with a notch"] = (
        _document(PILLAR, [{"name": "pillars", "thickness": 600, "footprint": "cell"}]),
        {}, ([(600.0, "air", notch)], {}), 633.0)
    cases["three layers with two maps"] = (
        _document(PILLAR, [
            {"name": "buffer", "thickness": 80, "material": "Si3N4"},
            {"name": "lower", "thickness": 300, "footprint": "cell",
             "map": {"pillar": "Si3N4", "background": "resist"}},
            {"name": "upper", "thickness": 250, "footprint": "cell", "map": {"notch": {"material": "resist"}}},
            {"name": "cap", "thickness": 40, "material": "SiO2"}]),
        {}, ([(80.0, "Si3N4", []),
              (300.0, "resist", [(notch[0][0], "Si3N4"), (notch[1][0], "air")]),
              (250.0, "air", [(notch[0][0], "TiO2"), (notch[1][0], "resist")]),
              (40.0, "SiO2", [])], {}), 633.0)
    cases["a polygon and a trapezoid"] = (
        _document([
            {"name": "ell", "type": "polygon", "material": "TiO2",
             "points": [[-150, -150], [50, -150], [50, -50], [-50, -50], [-50, 100], [-150, 100]]},
            {"name": "ridge", "type": "trapezoid", "cx": 110, "y": -20, "w": 120, "w_top": 60, "h": 150,
             "material": "Si3N4"}],
            [{"name": "pattern", "thickness": 400, "footprint": "cell"}]),
        {}, ([(400.0, "air", [
            (rcwa.Polygon(vertices=((-150.0, -150.0), (50.0, -150.0), (50.0, -50.0), (-50.0, -50.0),
                                    (-50.0, 100.0), (-150.0, 100.0))), "TiO2"),
            (rcwa.Polygon(vertices=((50.0, -20.0), (170.0, -20.0), (140.0, 130.0), (80.0, 130.0))), "Si3N4")])],
            {}), 633.0)
    cases["a line spanning the cell"] = (
        _document([{"name": "line", "type": "rect", "x": -80, "y": -225, "w": 160, "h": 450, "material": "TiO2"}],
                  [{"name": "grating", "thickness": 300, "footprint": "cell"}]),
        {}, ([(300.0, "air", [(rcwa.Rectangle(size=(160.0, 450.0), center=(0.0, 0.0)), "TiO2")])], {}), 633.0)
    shifted = [dict(PILLAR[0], cx=1225, cy=-775), dict(PILLAR[1], x=1265, y=-805)]
    cases["a domain off the origin"] = (
        _document(shifted, [{"name": "pillars", "thickness": 600, "footprint": "cell"}],
                  xmin=1000, xmax=1450, ymin=-1000, ymax=-550),
        {}, ([(600.0, "air", notch)], {}), 633.0)
    micro = [{"name": "pillar", "type": "circle", "cx": 0, "cy": 0, "r": "0.1", "material": "TiO2"},
             {"name": "notch", "type": "rect", "x": "0.04", "y": "-0.03", "w": "0.1", "h": "0.06", "material": "air"}]
    micro_document = _document(micro, [{"name": "pillars", "thickness": 0.6, "footprint": "cell"}], unit="um",
                               xmin=-0.225, xmax=0.225, ymin=-0.225, ymax=0.225)
    cases["micrometres lowered to nanometres"] = (
        micro_document, {"length_unit": "nm"}, ([(600.0, "air", notch)], {}), 633.0)
    by_parameter = [{"name": "pillar", "type": "circle", "cx": 0, "cy": 0, "r": "dia/2", "material": "TiO2"},
                    {"name": "notch", "type": "rect", "x": "dia/2 - 60", "y": -30, "w": "dia/2", "h": 60,
                     "material": "air"}]
    cases["lengths written as parameter expressions"] = (
        _document(by_parameter, [{"name": "pillars", "thickness": "3*dia", "footprint": "cell"}],
                  xmin="-pitch/2", xmax="pitch/2", ymin="-pitch/2", ymax="pitch/2", zmax="3*dia",
                  parameters={"pitch": {"value": "450 nm"}, "dia": {"value": "0.2 um"}}),
        {}, ([(600.0, "air", notch)], {}), 633.0)
    return cases, micro_document


W1_NAMES = ("a circle with a notch", "three layers with two maps", "a polygon and a trapezoid",
            "a line spanning the cell", "a domain off the origin", "micrometres lowered to nanometres",
            "lengths written as parameter expressions")


@pytest.mark.parametrize("name", W1_NAMES)
def test_w1_w4_a_lowered_stack_solves_as_the_hand_written_one(name):
    wavebit, rcwa, materials = _wavebit()
    cases, _ = _w1_cases(rcwa)
    document, arguments, (hand_layers, hand_arguments), wavelength = cases[name]
    lowered = rcwa_stack(document, materials=materials, above="air", below="SiO2", **arguments)
    assert isinstance(lowered, RcwaStack) and lowered.component == "meta"
    R, T = _solve(rcwa, wavebit, lowered.stack, lowered.units, wavelength)
    R0, T0 = _solve(rcwa, wavebit, *_hand(rcwa, wavebit, hand_layers, **hand_arguments), wavelength)
    assert R.shape == R0.shape and T.shape == T0.shape
    assert float(np.abs(R - R0).max()) == 0.0 and float(np.abs(T - T0).max()) == 0.0        # W1
    assert abs(float(R.sum() + T.sum()) - 1.0) <= 1e-10                                    # W4


def test_w1_the_micrometre_document_lowered_to_micrometres_agrees_to_1e_12():
    wavebit, rcwa, materials = _wavebit()
    cases, micro_document = _w1_cases(rcwa)
    lowered = rcwa_stack(micro_document, materials=materials, above="air", below="SiO2")
    assert lowered.length_unit == "um" and lowered.units == wavebit.Units(length="um")
    assert tuple(lowered.stack.period) == (0.45, 0.45)
    R, T = _solve(rcwa, wavebit, lowered.stack, lowered.units, 0.633)
    _, _, (hand_layers, hand_arguments), _ = cases["a circle with a notch"]
    R0, T0 = _solve(rcwa, wavebit, *_hand(rcwa, wavebit, hand_layers, **hand_arguments), 633.0)
    assert float(np.abs(R - R0).max()) <= 1e-12 and float(np.abs(T - T0).max()) <= 1e-12


def test_the_names_behind_the_stack_are_kept_in_order():
    wavebit, rcwa, materials = _wavebit()
    cases, _ = _w1_cases(rcwa)
    lowered = rcwa_stack(cases["three layers with two maps"][0], materials=materials, above="air",
                         below="SiO2", component="meta")
    assert lowered.layers == ("buffer", "lower", "upper", "cap")
    assert lowered.regions == ((), ("pillar", "notch"), ("pillar", "notch"), ())
    assert [float(layer.thickness) for layer in lowered.stack.layers] == [80.0, 300.0, 250.0, 40.0]
    assert lowered.stack.top == materials["air"] and lowered.stack.bottom == materials["SiO2"]
    # a parsed model lowers as its document does
    again = rcwa_stack(parse(cases["three layers with two maps"][0]), materials=materials, above="air",
                       below="SiO2")
    assert again.stack == lowered.stack


# ----------------------------------------------------------------------------- W2: the oracle

def _inside_polygon(points, x, y):
    """Exact crossing-number test of a point strictly off the outline (rationals)."""
    inside = False
    for (x0, y0), (x1, y1) in zip(points, points[1:] + points[:1]):
        if (y0 > y) != (y1 > y) and x < x0 + Fraction(y - y0) * (x1 - x0) / (y1 - y0):
            inside = not inside
    return inside


def _oracle_material(features, background, mapping, x, y):
    """The material at (x, y) of a footprint as written: the last feature holding the point wins."""
    region, own = "background", background
    for f in features:
        if f["type"] == "rect":
            hit = f["x"] < x < f["x"] + f["w"] and f["y"] < y < f["y"] + f["h"]
        elif f["type"] == "circle":
            hit = (x - f["cx"]) ** 2 + (y - f["cy"]) ** 2 < f["r"] ** 2
        elif f["type"] == "polygon":
            hit = _inside_polygon([tuple(p) for p in f["points"]], x, y)
        else:
            half, half_top = Fraction(f["w"], 2), Fraction(f["w_top"], 2)
            hit = _inside_polygon([(f["cx"] - half, f["y"]), (f["cx"] + half, f["y"]),
                                   (f["cx"] + half_top, f["y"] + f["h"]), (f["cx"] - half_top, f["y"] + f["h"])], x, y)
        if hit:
            region, own = f["name"], f["material"]
    mapped = mapping.get(region, own)
    return mapped["material"] if isinstance(mapped, dict) else mapped


def _seeded_document(seed):
    rng = random.Random(seed)
    names = ["TiO2", "Si3N4", "resist", "SiO2"]
    x0, y0, size = rng.randrange(-900, 900), rng.randrange(-900, 900), rng.choice([400, 500, 640])
    features = []
    for k in range(rng.randint(1, 4)):
        kind = rng.choice(["rect", "circle", "polygon", "trapezoid"])
        f = {"name": f"f{k}", "type": kind, "material": rng.choice(names)}
        if kind == "rect":
            w, h = rng.randrange(40, size // 2), rng.randrange(40, size // 2)
            f.update(x=x0 + rng.randrange(0, size - w), y=y0 + rng.randrange(0, size - h), w=w, h=h)
        elif kind == "circle":
            r = rng.randrange(30, size // 4)
            f.update(cx=x0 + rng.randrange(r, size - r), cy=y0 + rng.randrange(r, size - r), r=r)
        elif kind == "trapezoid":
            w, w_top, h = rng.randrange(60, size // 2), rng.randrange(20, size // 2), rng.randrange(40, size // 2)
            half = (max(w, w_top) + 1) // 2
            f.update(cx=x0 + rng.randrange(half, size - half), y=y0 + rng.randrange(0, size - h), w=w, w_top=w_top, h=h)
        else:
            # a triangle of area well off zero, corners in three separate bands of the cell
            band = size // 3
            f["points"] = [[x0 + rng.randrange(5, band - 5), y0 + rng.randrange(5, band - 5)],
                           [x0 + rng.randrange(2 * band + 5, size - 5), y0 + rng.randrange(5, size - 5)],
                           [x0 + rng.randrange(5, band - 5), y0 + rng.randrange(2 * band + 5, size - 5)]]
        features.append(f)
    layers = []
    for k in range(rng.randint(1, 3)):
        lay = {"name": f"l{k}", "thickness": rng.randrange(50, 400), "footprint": "cell"}
        if rng.random() < 0.6:
            lay["map"] = {rng.choice([f["name"] for f in features] + ["background"]): rng.choice(names + ["air"])}
            if rng.random() < 0.5:
                key = next(iter(lay["map"]))
                lay["map"][key] = {"material": lay["map"][key]}
        layers.append(lay)
    document = _document(features, layers, xmin=x0, xmax=x0 + size, ymin=y0, ymax=y0 + size)
    return document, features, layers, (x0, y0, size)


@pytest.mark.parametrize("seed", range(25))
def test_w2_wavebit_samples_every_lowered_layer_as_the_document_reads(seed):
    wavebit, rcwa, materials = _wavebit()
    document, features, layers, (x0, y0, size) = _seeded_document(seed)
    lowered = rcwa_stack(document, materials=materials, above="air", below="SiO2")
    problem = rcwa.Problem(stack=lowered.stack, units=lowered.units, excitation=rcwa.Excitation(
        wavelength=633.0, sources=(rcwa.PlaneWave(polarization="s"),)))
    n = 64
    step = Fraction(size, n)
    centres = [Fraction(2 * j + 1, 2) * step for j in range(n)]
    compared = 0
    for index, lay in enumerate(layers):
        sampled = np.asarray(rcwa.sample_structure(problem, layer=index, samples=n))        # (y, x), row 0 at ymin
        assert sampled.shape == (n, n)
        mapping = lay.get("map", {})
        for i in range(n):
            for j in range(n):
                x, y = x0 + centres[j], y0 + centres[i]
                here = _oracle_material(features, "air", mapping, x, y)
                around = {_oracle_material(features, "air", mapping, x + dx, y + dy)
                          for dx, dy in ((step, 0), (-step, 0), (0, step), (0, -step))}
                if around != {here}:
                    continue                                    # beside a boundary: may be a blend
                compared += 1
                assert sampled[i, j] == EPSILON[here], (seed, lay["name"], i, j, here, sampled[i, j])
    assert compared > n * n * len(layers) // 2                  # the comparison is not vacuous


# ----------------------------------------------------------------------------- W3: refusals

def _refused(document, **arguments):
    arguments = {"materials": dict.fromkeys(EPSILON, object()), "above": "air", "below": "SiO2", **arguments}
    with pytest.raises(GeometryError) as caught:
        rcwa_stack(document, **arguments)
    assert caught.value.code == "E-CONTRACT"
    return caught.value


ONE_LAYER = [{"name": "pillars", "thickness": 600, "footprint": "cell"}]


def test_w3_a_feature_past_the_cell_is_refused_not_wrapped():
    for feature in ({"name": "pillar", "type": "circle", "cx": 200, "cy": 0, "r": 100, "material": "TiO2"},
                    {"name": "pillar", "type": "rect", "x": 200, "y": 0, "w": 30, "h": 10, "material": "TiO2"},
                    {"name": "pillar", "type": "polygon", "points": [[0, 0], [100, 0], [0, 226]], "material": "TiO2"},
                    {"name": "pillar", "type": "trapezoid", "cx": 200, "y": 0, "w": 20, "w_top": 60, "h": 10,
                     "material": "TiO2"}):
        error = _refused(_document([feature], ONE_LAYER))
        assert error.path == "geometry.components.cell.features[0]"
        assert "'pillar'" in str(error) and "'cell'" in str(error) and "'periodic'" in str(error)
    # a feature that touches the cell edge from inside is taken
    rcwa_ok = _document([{"name": "pillar", "type": "rect", "x": 195, "y": 0, "w": 30, "h": 10, "material": "TiO2"}],
                        ONE_LAYER)
    pytest.importorskip("wavebit")
    _, _, materials = _wavebit()
    assert rcwa_stack(rcwa_ok, materials=materials, above="air", below="SiO2").regions == (("pillar",),)


def test_w3_features_a_layer_does_not_take_are_refused_by_type():
    path = {"name": "blob", "type": "path", "start": [0, 0], "material": "TiO2",
            "segments": [{"line": [50, 0]}, {"arc": {"center": [0, 0], "to": [0, 50], "ccw": True}}, {"line": [0, 0]}]}
    error = _refused(_document([path], ONE_LAYER))
    assert error.path == "geometry.components.cell.features[0]" and "'blob'" in str(error) and "path" in str(error)
    segment = {"name": "strip", "type": "segment", "points": [[0, 0], [50, 0]]}
    error = _refused(_document([segment], ONE_LAYER))
    assert error.path == "geometry.components.cell.features[0]" and "'strip'" in str(error) and "segment" in str(error)


def test_w3_an_imprinted_footprint_is_refused():
    error = _refused(_document(PILLAR, ONE_LAYER, footprint_extra={"finalize": "imprint"}))
    assert error.path == "geometry.components.cell.finalize" and "'cell'" in str(error) and "'imprint'" in str(error)


def test_w3_void_and_unknown_materials_are_refused_at_their_place():
    void = copy.deepcopy(PILLAR)
    void[1]["material"] = None
    error = _refused(_document(void, ONE_LAYER))
    assert error.path == "geometry.components.cell.features[1].material" and "void" in str(error)
    mapped = [{"name": "pillars", "thickness": 600, "footprint": "cell", "map": {"pillar": None}}]
    error = _refused(_document(PILLAR, mapped))
    assert error.path == "geometry.components.cell.features[0].material" and "void" in str(error)
    error = _refused(_document(PILLAR, ONE_LAYER), materials={"air": object(), "SiO2": object()})
    assert error.path == "geometry.components.cell.features[0].material" and "'TiO2'" in str(error)
    error = _refused(_document(PILLAR, [{"name": "film", "thickness": 600, "material": "gold"}]), component="meta")
    assert error.path == "geometry.components.meta.features[0].layers[0].material" and "'gold'" in str(error)
    error = _refused(_document(PILLAR, ONE_LAYER), above="vacuum")
    assert error.path == "above" and "'vacuum'" in str(error)
    error = _refused(_document(PILLAR, ONE_LAYER, background=None))
    assert error.path == "geometry.components.cell.background.material" and "void" in str(error)


def test_w3_the_component_must_be_one_layers_feature_filling_its_z_range():
    document = _document(PILLAR, ONE_LAYER)
    error = _refused(document, component="cell")
    assert error.path == "geometry.components.cell.dimension" and "'cell'" in str(error) and "2d" in str(error)
    error = _refused(document, component="nowhere")
    assert "'nowhere'" in str(error)
    boxed = copy.deepcopy(document)
    boxed["geometry"]["components"]["meta"]["features"].append(
        {"name": "lid", "type": "box", "xmin": -50, "xmax": 50, "ymin": -50, "ymax": 50, "zmin": 100, "zmax": 200,
         "material": "TiO2"})
    error = _refused(boxed)
    assert error.path == "geometry.components.meta.features[1]" and "'lid'" in str(error) and "box" in str(error)
    tall = copy.deepcopy(document)
    tall["geometry"]["components"]["meta"]["domain"]["zmax"] = 700
    error = _refused(tall)
    assert error.path == "geometry.components.meta.domain" and "'meta'" in str(error)
    two = copy.deepcopy(document)
    two["geometry"]["components"]["other"] = copy.deepcopy(two["geometry"]["components"]["meta"])
    error = _refused(two)
    assert error.path == "geometry.components" and "meta" in str(error) and "other" in str(error)


def test_w3_without_wavebit_the_refusal_says_how_to_install_it(monkeypatch):
    monkeypatch.setitem(__import__("sys").modules, "wavebit", None)
    error = _refused(_document(PILLAR, ONE_LAYER))
    assert error.path == "geometry" and "pip install wavebit" in str(error)


def test_the_unit_tables_cover_every_length_unit_of_the_document():
    from simcase.geometry_document import pm_per_length_unit
    for unit, lowered in DEFAULT_UNIT.items():
        assert pm_per_length_unit(unit, "unit")[1] > 0 and lowered in WAVEBIT_UNITS
    with pytest.raises(ValueError, match="length_unit"):
        rcwa_stack(_document(PILLAR, ONE_LAYER), materials=dict.fromkeys(EPSILON, object()), above="air",
                   below="SiO2", length_unit="pm")
