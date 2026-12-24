# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A rect whose far side is meant to lie on a wall or on another rect lies on it, whatever its decimals below 1 pm: ``x + w`` is
rounded once. With x and w rounded each on its own a strip of 1 pm stayed, and the mesher filled it until its point limit."""
from decimal import Decimal as D
import random

import pytest

from simcase import Document, run
from simcase.geometry_document import size_on_grid

#: a version 1 block still rounds x and w each on its own (geometry_document.md, "Internal grid", rule 4)
FORMS = ["flat"]


def document(form, wall, split, *, top=("0.45", "1.2"), digits=9):
    """Two rects side by side from wall to wall, and one on top up to the upper wall. All in um, as decimals."""
    x0, x1 = map(D, wall)
    y0, y1 = D("-1.234567891").quantize(D(1).scaleb(-digits)), D(top[1])
    rect = lambda name, a, b, c, d, m: {"name": name, "type": "rect", "x": float(a), "y": float(c), "w": float(b - a), "h": float(d - c),      # noqa: E731
                                        "material": m}
    shapes = [rect("sl", x0, D(split), y0, D(0), "g"), rect("sr", D(split), x1, y0, D(0), "k"), rect("cap", x0, x1, D(top[0]), y1, "k")]
    domain = {"xmin": float(x0), "xmax": float(x1), "ymin": float(y0), "ymax": float(y1)}
    if form == "flat":
        geometry = {"length_unit": "um", "depth": None, "domain": domain, "background": {"material": "a"}, "shapes": shapes}
    else:
        geometry = {"version": 1, "components": {"c": {"dimension": "2d", "length_unit": "um", "depth": None, "domain": domain,
                                                       "background": {"material": "a"}, "features": shapes}}}
    return {"openphysics": "0.3", "name": "ends", "geometry": geometry,
            "materials": {m: {"thermal_conductivity": f"{k} W/(m K)"} for m, k in (("a", 1), ("g", 2), ("k", 3))},
            "physics": {"p": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K", "top": "310 K"}}},
            "mesh": {"element_size": "0.5 um"}}


def ends(doc, form):
    """The far sides (pm) of the three rects, and the right and upper wall."""
    pm = doc._resolution.pm if form == "flat" else doc.geometry_model.pm_values
    head = "geometry.shapes" if form == "flat" else "geometry.components.c.features"
    base = "geometry.domain" if form == "flat" else "geometry.components.c.domain"
    side = lambda i, a, b: pm[f"{head}[{i}].{a}"] + pm[f"{head}[{i}].{b}"]                    # noqa: E731
    return {"split": (side(0, "x", "w"), pm[f"{head}[1].x"]), "right": (side(1, "x", "w"), side(2, "x", "w"), pm[f"{base}.xmax"]),
            "top": (side(2, "y", "h"), pm[f"{base}.ymax"])}


@pytest.mark.parametrize("form", FORMS)
def test_the_document_of_the_report_meshes(form):
    doc = Document.from_dict(document(form, ("-1.347822699", "2.535660524"), "0.123456789", top=("0.450000001", "1.200000003")))
    assert all(len(set(v)) == 1 for v in ends(doc, form).values())
    assert len(run(doc, verbose=False).mesh.triangles) < 2000


@pytest.mark.parametrize("form", FORMS)
def test_sides_at_one_place_are_at_one_place(form):
    rng = random.Random(11)
    for k in range(60):
        digits = 7 + k % 3
        at = lambda a, b: str(D(str(rng.uniform(a, b))).quantize(D(1).scaleb(-digits)))      # noqa: E731, B023
        doc = Document.from_dict(document(form, (at(-3, -1), at(1, 3)), at(-.5, .5), top=(at(.2, .8), at(1, 2)), digits=digits))
        assert all(len(set(v)) == 1 for v in ends(doc, form).values()), k


@pytest.mark.parametrize("form", FORMS)
def test_numbers_on_the_grid_and_a_written_gap_stay(form):
    d = document(form, ("-1.347822", "2.535660"), "0.123456", top=("0.45", "1.2"), digits=6)
    shapes = d["geometry"]["shapes"] if form == "flat" else d["geometry"]["components"]["c"]["features"]
    shapes[1]["w"] = float(D("2.535659") - D("0.123456"))
    found = ends(Document.from_dict(d), form)
    assert found["right"][2] - found["right"][0] == 1 and found["right"][1] == found["right"][2]


@pytest.mark.parametrize("unit, digits, scale", [("um", 7, 1), ("mm", 10, 1), ("m", 13, 1), ("m", 12, 400)])
def test_sizes_and_places_computed_in_doubles(unit, digits, scale):
    """A wall halfway between two pm goes to the even one; x + w misses it by the rounding of doubles. The last case has numbers on the grid
    whose doubles are 0.1 to 0.5 pm apart."""
    rng, halves = random.Random(5), 0
    for k in range(150):
        at = lambda a, b: float(D(repr(rng.uniform(a, b) * scale)).quantize(D(1).scaleb(-digits)))      # noqa: E731
        x0, s, x1, y0, y1 = at(-3, -1), at(-.5, .5), at(1, 3), at(-2, -1), at(1, 2)
        split = x0 + (s - x0) if scale == 1 else s
        shapes = [{"name": n, "type": "rect", "x": x, "y": y0, "w": w, "h": y1 - y0, "material": "a"}
                  for n, x, w in (("l", x0, s - x0), ("r", split, x1 - split))]
        doc = Document.from_dict({**document("flat", ("-1", "1"), "0"), "materials": {"a": {"thermal_conductivity": "1 W/(m K)"}},
                                  "mesh": {"element_size": f"{scale / 2} {unit}"},
                                  "geometry": {"length_unit": unit, "depth": None, "background": {"material": "a"}, "shapes": shapes,
                                               "domain": {"xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1}}})
        pm = lambda a: doc._resolution.pm[f"geometry.{a}"]                                              # noqa: E731, B023
        assert pm("shapes[0].x") + pm("shapes[0].w") == pm("shapes[1].x"), k
        assert pm("shapes[1].x") + pm("shapes[1].w") == pm("domain.xmax"), k
        assert pm("shapes[0].y") + pm("shapes[0].h") == pm("domain.ymax"), k
        halves += any(D(repr(v)).scaleb(digits - 1) % 1 in (D("0.5"), D("-0.5")) for v in (x1, y1, s))
    assert halves > 20


def test_the_size_that_is_stored():
    assert size_on_grid(5, 7) == 7 and size_on_grid(D("-1347822.699"), D("3883483.223")) == 2535661 + 1347823
    assert size_on_grid(D("-186697.5"), 1461539) == 1274842 + 186698                          # the wall at 1274841.5 is stored at 1274842
    doc = Document.from_dict(document("flat", ("-1.347822699", "2.535660524"), "0.123456789"))
    said = [x for x in doc.diagnostics if x.path == "geometry.shapes[2].w"]
    assert [x.code for x in said] == ["W-PM-ROUNDING"] and "stored as 3883484 pm" in said[0].message
