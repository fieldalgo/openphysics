# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Flat shapes that end on a wall of the domain, or on each other, up to the rounding of ``x + w``: -2.6 + 4.8 is
2.1999999999999997, and the strip between that and a wall at 2.2 had no mesh."""
import numpy as np
import pytest
from shapely.geometry import MultiPolygon, box

from simcase import Document, run
from simcase.geometry import _welded, resolve_regions
from simcase.modes_document import kernel_document
from simcase.views import modes_mesh

SCALE = {"um": 0, "mm": -3, "m": -6, "nm": 3}


def document(x0, x1, *, unit="um", split=None):
    """A substrate from wall to wall, in one rect or in two that meet at ``split``, with a core on it. All in um."""
    def q(value):
        return float(f"{value!r}e{SCALE[unit]}")                      # the decimals as a reader writes them in the unit

    def rect(name, x, y, end, h, material):
        width = round(end - x, 9)
        return {"name": name, "type": "rect", "x": q(x), "y": q(y), "w": q(width), "h": q(h), "material": material}
    ends = [x0, x1] if split is None else [x0, split, x1]
    shapes = [rect(f"s{i}", a, -1.0, b, 1.0, "glass") for i, (a, b) in enumerate(zip(ends[:-1], ends[1:]))]
    return {"openphysics": "0.3", "name": "wall", "geometry": {
                "length_unit": unit, "depth": None, "domain": {"xmin": q(x0), "xmax": q(x1), "ymin": q(-1.0), "ymax": q(1.0)},
                "background": {"material": "air"}, "shapes": [*shapes, rect("core", -0.3, 0.0, 0.3, 0.4, "core")]},
            "materials": {"air": {"refractive_index": 1.0}, "glass": {"refractive_index": 1.5}, "core": {"refractive_index": 2.0}},
            "physics": {"em1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1 um", "mode_count": 1,
                                "boundary": {side: "pec" for side in ("left", "right", "top", "bottom")}}},
            "mesh": {"element_size": "0.2 um"}, "study": {"type": "single"}}


def regions(tree):
    return {name: geometry for name, _m, geometry, _s, _c in resolve_regions(modes_mesh(kernel_document(Document.from_dict(tree))).canonical)}


@pytest.mark.parametrize("unit", SCALE)
@pytest.mark.parametrize("x0, x1", [(-2.6, 2.2), (-2.37, 2.64), (-1.254, 1.594), (-1.809187, 2.330693)])
def test_a_rect_from_wall_to_wall_meshes(x0, x1, unit):
    found = regions(document(x0, x1, unit=unit))
    assert found["s0"].bounds == (x0, -1.0, x1, 0.0) and found["background"].bounds == (x0, 0.0, x1, 1.0)
    result = run(Document.from_dict(document(x0, x1, unit=unit)), verbose=False)
    assert 1.5 < float(np.real(result.effective_index[0, 0])) < 2.0


@pytest.mark.parametrize("x0, split, x1", [(-2.6, 2.1999999, 2.5), (-2.6, 1.3, 2.2), (-1.1, 0.7, 1.9)])
def test_two_rects_that_meet_leave_nothing_between_them(x0, split, x1):
    found = regions(document(x0, x1, split=split))
    assert found["s0"].bounds[2] == found["s1"].bounds[0]
    assert found["background"].bounds[1] == 0.0                       # no strip of background reaches down between them


@pytest.mark.parametrize("wide_first", [True, False])
def test_a_wide_layer_drawn_first_meets_a_narrow_one(wide_first):
    """-100.1 + 100.4 misses 0.3 by 1.5e-14, the rounding of the wide layer's numbers and not of the narrow one's."""
    tree = document(-100.1, 0.5)
    layers = [{"name": name, "type": "rect", "x": x, "y": -1.0, "w": w, "h": 1.0, "material": "glass"}
              for name, x, w in (("wide", -100.1, 100.4), ("narrow", 0.3, 0.2))]
    tree["geometry"]["shapes"] = layers if wide_first else layers[::-1]
    assert -100.1 + 100.4 != 0.3
    found = regions(tree)
    assert found["wide"].bounds[2] == found["narrow"].bounds[0] and found["background"].bounds[1] == 0.0
    if wide_first:
        tree["mesh"]["element_size"] = "1 um"
        assert run(Document.from_dict(tree), verbose=False).effective_index.shape == (1, 1)


def test_ninety_nine_random_rects_of_a_few_decimals_mesh():
    rng = np.random.default_rng(3)
    for digits in (1, 2, 3):
        for _ in range(33):
            x0, x1 = round(-rng.uniform(1, 3), digits), round(rng.uniform(1, 3), digits)
            assert regions(document(x0, x1))["background"].bounds[1] == 0.0, (x0, x1)


def test_a_gap_that_is_written_stays():
    found = regions(document(-2.6, 2.2, split=1.0))
    tree = document(-2.6, 2.2)
    tree["geometry"]["shapes"][0]["w"] = 4.799999                     # 1 pm short of the wall
    assert regions(tree)["s0"].bounds[2] == pytest.approx(2.199999, abs=1e-12) and found["s1"].bounds[2] == 2.2


def test_only_rounding_is_welded():
    walls = [(0.0, 2.2), (0.0, 1.0)]
    near, far = 2.2 - 4e-16, 2.2 - 1e-13
    first, second, third = _welded([box(0, 0, near, 1), box(0, 0, far, 1), box(0, 0, far * (1 + 2e-16), 0.5)], [(5.0, 1.0)] * 3, walls)
    assert first.bounds[2] == 2.2 and second.bounds[2] == far and third.bounds[2] == far
    assert isinstance(_welded([MultiPolygon([box(0, 0, near, 1)])], [(5.0, 1.0)], walls)[0], MultiPolygon)
