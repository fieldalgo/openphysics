# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-REGION-COVERED`` and ``I-SHAPE-CLIPPED``: a 2D rectangle or trapezoid that reaches outside the domain.

The two-layer wall of the tutorial, 40 mm wide: with its first layer written 60 mm wide the second one was gone
without a word. The answer does not change; the document says what the domain leaves of it.
"""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError
from simcase.cli import main

WALL = json.loads((Path(__file__).parents[2] / "examples/simcase/layered_wall.json").read_text(encoding="utf-8"))
CODES = ("W-REGION-COVERED", "I-REGION-COVERED", "I-SHAPE-CLIPPED")


def flat(**layer):
    data = copy.deepcopy(WALL)
    data["geometry"]["shapes"][0].update(layer)
    return data


def version_1(*features):
    data = copy.deepcopy(WALL)
    data["geometry"] = {"version": 1, "components": {"wall": {
        "dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10},
        "background": {"material": "low_k"}, "features": list(features)}}}
    return data


def rect(name="left_layer", material="high_k", **size):
    return {"name": name, "type": "rect", "x": 0, "y": 0, "w": 10, "h": 10, "material": material, **size}


def found(data):
    return [(d.code, d.path, d.message, d.acknowledged) for d in Document.from_dict(data).diagnostics if d.code in CODES]


COVERED = ("shape 'left_layer' reaches outside the domain (x = 0 to 60 mm, the domain x = 0 to 40 mm) and covers all of "
           "it: nothing is left of 'background' (low_k). Check its size and the domain")


def test_a_layer_wider_than_the_domain_is_a_warning_in_both_forms_of_the_geometry():
    assert found(flat(w=60)) == [("W-REGION-COVERED", "geometry.shapes[0]", COVERED, None)]
    assert found(version_1(rect(w=60))) == [("W-REGION-COVERED", "geometry.components.wall.features[0]", COVERED, None)]


def test_an_earlier_shape_under_it_is_named_and_one_of_the_same_material_is_not():
    (one,) = found(version_1(rect("chip", "low_k", x=5, w=5), rect(w=60)))
    assert "nothing is left of 'background' (low_k) and 'chip' (low_k)" in one[2]
    (one,) = found(version_1(rect("chip", "high_k", x=5, w=5), rect(w=60)))
    assert "nothing is left of 'background' (low_k). " in one[2]


def test_a_shape_that_the_domain_cuts_is_an_information():
    (one,) = found(flat(x=-5))
    assert one[:2] == ("I-SHAPE-CLIPPED", "geometry.shapes[0]")
    assert one[2] == "shape 'left_layer' reaches outside the domain, which cuts it: it has x = -5 to 5 mm, the domain x = 0 to 40 mm"
    assert found(version_1({"name": "t", "type": "trapezoid", "cx": 0, "y": 0, "w": 8, "h": 5, "material": "high_k"}))[0][0] == "I-SHAPE-CLIPPED"
    covers_with_its_own_material = version_1(rect(material="low_k", w=60))
    del covers_with_its_own_material["materials"]["high_k"]
    assert [f[0] for f in found(covers_with_its_own_material)] == ["I-SHAPE-CLIPPED"]


@pytest.mark.parametrize("data", [WALL, flat(w=39.9), version_1(rect(w=40, material="low_k")),
                                  version_1({"name": "pin", "type": "circle", "cx": 0, "cy": 5, "r": 3, "material": "high_k"})])
def test_a_shape_that_ends_on_the_domain_and_a_circle_on_a_symmetry_side_are_silent(data):
    assert found(data) == []


@pytest.mark.parametrize("x", [50, -10])
def test_a_shape_wholly_outside_is_left_to_the_message_it_had(x):
    strip = json.loads((Path(__file__).parents[2] / "examples/simcase/soi_strip.json").read_text(encoding="utf-8"))
    strip["geometry"]["shapes"].append({"name": "far", "type": "rect", "x": x, "y": 0, "w": 1, "h": 1, "material": "physmat:Si"})
    assert found(strip) == []
    with pytest.raises(DocumentError, match="'left_layer' covers 0 square mm") as caught:
        Document.from_dict(flat(x=x)).validate()
    assert not {d.code for d in caught.value.diagnostics} & set(CODES)


def test_a_rectangle_of_the_domains_size_is_an_information():
    for data in (flat(w=40), version_1(rect(w=40))):
        ((code, _path, message, _ack),) = found(data)
        assert (code, message) == ("I-REGION-COVERED", "shape 'left_layer' is as large as the domain: nothing is left of 'background' (low_k)")


@pytest.mark.parametrize("shape, covers", [
    ({"type": "circle", "cx": 20, "cy": 5, "r": 21}, True), ({"type": "circle", "cx": 20, "cy": 5, "r": 20}, False),
    ({"type": "trapezoid", "cx": 20, "y": 0, "w": 60, "w_top": 40, "h": 10}, True),
    ({"type": "trapezoid", "cx": 20, "y": 0, "w": 60, "w_top": 39, "h": 10}, False),
    ({"type": "polygon", "points": [[-1, -1], [50, -1], [50, 20], [-1, 20]]}, True),
    ({"type": "polygon", "points": [[-1, -1], [50, -1], [50, 20], [20, 5], [-1, 20]]}, False)])
def test_the_other_shapes_cover_only_when_every_part_of_the_domain_is_in_them(shape, covers):
    shape = {"name": "big", "material": "high_k", **shape}
    codes = [code for code, *_ in found(version_1(shape))]
    assert ("W-REGION-COVERED" in codes) is covers
    if shape["type"] != "trapezoid":
        flat_ = copy.deepcopy(WALL)
        flat_["geometry"]["shapes"] = [shape]
        assert [code for code, *_ in found(flat_)] == codes


def test_a_hole_that_is_filled_is_named():
    (one,) = found(version_1(rect("slot", None, x=5, w=5), rect(w=60)))
    assert "nothing is left of 'background' (low_k) and 'slot' (a hole)" in one[2]


def test_accept_on_the_geometry_lets_strict_pass(tmp_path):
    path = tmp_path / "wall.json"
    for accept, status in ((None, 3), ({"W-REGION-COVERED": "the second layer is added later"}, 0)):
        data = flat(w=60)
        if accept:
            data["geometry"]["accept"] = accept
            assert found(data)[0][3] == accept["W-REGION-COVERED"]
        path.write_text(json.dumps(data), encoding="utf-8")
        assert main(["validate", str(path), "--strict"]) == status
