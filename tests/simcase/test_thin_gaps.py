# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-GEOMETRY-GAP``: a very thin strip between two shapes of a 2D component. The gates GP1 to GP5 were registered before the code
(2026-12-24)."""
import copy
from decimal import Decimal
import glob
import json
from pathlib import Path
import random

import numpy as np
import pytest

from simcase import Document, geometry_engine, thin_gaps
from simcase.thermal_regions import handoff_03, region_mesh_um

ROOT = Path(__file__).resolve().parents[2]
NAMES = {(0, 0): "domain.left", (0, 1): "domain.right", (1, 0): "domain.bottom", (1, 1): "domain.top"}


def rect(name, x, y, w, h, material="wall"):
    return {"name": name, "type": "rect", **{k: float(v) for k, v in dict(x=x, y=y, w=w, h=h).items()}, "material": material}


def document(features, size=(100, 100), dimension="2d", accept=None, element="20 mm"):
    component = {"dimension": dimension, "length_unit": "mm", "domain": {"xmin": 0, "xmax": size[0], "ymin": 0, "ymax": size[1]},
                 "background": {"material": "air"}, "features": features, **({"depth": None} if dimension == "2d" else {}),
                 **({} if accept is None else {"accept": {"W-GEOMETRY-GAP": accept}})}
    return {"openphysics": "0.3", "name": "gap", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {m: {"thermal_conductivity": k} for m, k in (("air", "1 W/(m K)"), ("wall", "2 W/(m K)"))
                          if m == "air" or any(f["material"] == m for f in features)},
            "physics": {"p": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K", "top": "310 K"}}},
            "mesh": {"element_size": element}}


def told(d):
    doc = Document.from_dict(copy.deepcopy(d))
    return [x for x in doc.diagnostics if x.code == "W-GEOMETRY-GAP"]


def strips(d):
    return thin_gaps.find(Document.from_dict(copy.deepcopy(d)).complex())


def triangles(d):
    return len(region_mesh_um(handoff_03(Document.from_dict(d)))[0].triangles)


def drawn(rng):
    """``(document, the strips written by hand)``: two boxes with rounded sizes, their strip on either axis, between them or to the
    outside, sometimes beside a void or covered by a third box."""
    axis, kind = rng.randrange(2), rng.choice(["box and domain", "two boxes", "covered", "void", "none", "wide"])
    mm = lambda v: Decimal(str(round(v, 3)))                                 # noqa: E731
    gap = mm(rng.uniform(0.002, 0.028)) if kind != "wide" else mm(rng.uniform(0.04, 2))
    start, length = mm(rng.uniform(1, 40)), mm(rng.uniform(5, 50))
    if kind == "none":
        gap = Decimal(0)
    end = Decimal(100) if kind == "box and domain" or kind == "covered" else mm(rng.uniform(40, 60))
    low = mm(rng.uniform(5, 30))
    flip = lambda n, a, s, b, t, m="wall": rect(n, a, s, b, t, m) if axis == 0 else rect(n, s, a, t, b, m)      # noqa: E731
    features = [flip("one", low, start, end - gap - low, length)]
    top = NAMES[axis, 1]
    if kind != "box and domain" and kind != "covered":
        more = mm(rng.uniform(-0.5, 3))
        features.append(flip("two", end, start + more, Decimal(20), length, None if kind == "void" else "wall"))
        top = f"two.{('left', 'bottom')[axis]}"
        overlap = (max(start, start + more), min(start, start + more) + length)
    else:
        overlap = (start, start + length)
    if kind == "covered":
        features.append(flip("cover", end - 2, start - 1, Decimal(2), length + 2))
    if kind in ("none", "wide", "covered"):
        return document(features), []
    return document(features), [(axis, f"one.{('right', 'top')[axis]}", top, float(gap), float(overlap[1] - overlap[0]))]


@pytest.mark.parametrize("seed", range(60))
def test_gp1_documents_with_the_answer_written_by_hand(seed):
    d, wanted = drawn(random.Random(seed))
    found = [(axis, low, high, (b - a) * 1e-9, length * 1e-9) for axis, low, high, a, b, length, *_ in strips(d)]
    assert [f[:3] for f in found] == [w[:3] for w in wanted]
    assert np.allclose([f[3:] for f in found], [w[3:] for w in wanted], rtol=1e-9, atol=1e-9)
    assert len(told(d)) == (sum((12 if w[2].startswith("two") and d["geometry"]["components"]["c"]["features"][1]["material"] else 7) * w[4] / w[3] + 60
                                 for w in wanted) >= 1000)


def test_gp1_an_axisymmetric_component_and_several_strips():
    boxes = [rect("low", 0, 0, 99.99, 40), rect("high", 0, 40.01, 99.995, 40)]
    d = document(boxes, dimension="axisymmetric")
    found = strips(d)
    assert {f[1:3] for f in found} == {("low.right", "domain.right"), ("low.top", "high.bottom"), ("high.right", "domain.right")}
    assert [f[8] for f in found] == sorted((f[8] for f in found), reverse=True) and found[0][1] == "low.top"
    assert "(2 more such strips)" in told(d)[0].message


def test_gp2_the_shipped_examples_and_meant_widths_are_quiet():
    seen = 0
    for path in glob.glob(str(ROOT / "examples" / "**" / "*.json"), recursive=True):
        try:
            doc = Document.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))
        except (ValueError, KeyError, TypeError, AttributeError):
            continue
        seen += any(c.dimension != "3d" for c in doc.geometry_model.components.values()) if doc.geometry_model else 0
        assert not [x for x in doc.diagnostics if x.code == "W-GEOMETRY-GAP"], path
    assert seen >= 40
    assert not told(document([rect("film", 0, 50, 100, 0.01)]))
    assert not told(document([rect("one", 0, 0, 99.9, 50)])) 
    assert not told(document([rect("one", 0, 0, 99.99, 0.5)])) and not told(document([rect("one", 0, 0, 99.99, 0.005)]))     # few triangles
    assert told(document([rect("one", 0, 0, 99.97, 50)])) and not told(document([rect("one", 0, 0, 99.969999999, 50)]))       # 3e-4 itself, and 1 pm more


def test_short_strips_count_together():
    """Chips 0.15 mm wide 0.01 mm under a lid, 15 times as long as wide each: the review's document, with 10 chips."""
    chips = lambda h: [rect("lid", 0, 50, 100, 50)] + [rect(f"b{i}", round(3.2 * i + 1, 3), 30, 0.15, h) for i in range(10)]   # noqa: E731
    assert not told(document(chips(19.99)[:3]))
    d, meet = document(chips(19.99)), document(chips(20))
    (said,) = told(d)
    assert "(9 more such strips)" in said.message and not told(meet)
    count = float(said.message.split("about ")[1].split(" triangles")[0].replace(",", ""))
    made, plain = (triangles(q) for q in (d, meet))
    assert 0.5 * (made - plain) <= count <= 2 * (made - plain)


@pytest.mark.parametrize("a, b", [("wall", "wall"), ("wall", None), (None, None)])
def test_the_number_of_triangles_between_two_shapes(a, b):
    boxes = lambda g: [rect("a", 30, 30, 40, 20, a), rect("b", 30, 50 + g, 40, 20 - g, b)]              # noqa: E731
    made, plain = triangles(document(boxes(0.02))), triangles(document(boxes(0)))
    assert 0.5 * (made - plain) <= thin_gaps.triangles(strips(document(boxes(0.02)))) <= 2 * (made - plain)


def test_a_cheap_strip_does_not_stop_strict():
    """The review's document: about 600 triangles more, well under a second."""
    assert not told(document([rect("a", 50, 50, 1, 0.5), rect("b", 50, 50.52, 1, 0.5)]))


def test_reading_evaluates_the_geometry_once(monkeypatch):
    d, calls, real = document([rect("wall", 0, 0, 99.98, 50)]), [], geometry_engine.evaluate_component
    monkeypatch.setattr(geometry_engine, "evaluate_component", lambda comp, *a, **k: calls.append(comp.name) or real(comp, *a, **k))
    doc = Document.from_dict(d)
    assert calls == ["c"] and [x.code for x in doc.diagnostics].count("W-GEOMETRY-GAP") == 1


@pytest.mark.parametrize("gap, length", [(0.029, 40), (0.02, 20), (0.01, 2), (0.01, 10), (0.005, 5)])
def test_gp3_gp4_the_number_of_triangles_and_the_advice(gap, length):
    d = document([rect("wall", 0, 0, Decimal(100) - Decimal(str(gap)), length)])
    (said,) = told(d)
    assert "wall.right" in said.message and "the right side of the domain (x = 100 mm)" in said.message and f"only {gap} mm wide" in said.message
    count = float(said.message.split("about ")[1].split(" triangles")[0].replace(",", ""))
    meet = document([rect("wall", 0, 0, 100, length)])                 # as the warning advises
    assert not told(meet)
    made, plain = (triangles(q) for q in (d, meet))
    assert 0.5 * (made - plain) <= count <= 2 * (made - plain)


def test_gp5_it_is_said_before_meshing_and_can_be_accepted(tmp_path, capsys, monkeypatch):
    from simcase import cli
    features = [rect("wall", 0, 0, 99.98, 10)]
    path = tmp_path / "gap.json"
    path.write_text(json.dumps(document(features)), encoding="utf-8")
    assert cli.main(["validate", str(path)]) == 0 and "W-GEOMETRY-GAP" in capsys.readouterr().out
    assert cli.main(["validate", str(path), "--strict"]) == 3
    (accepted,) = told(document(features, accept="a real gap"))
    assert accepted.acknowledged
    path.write_text(json.dumps(document(features, accept="a real gap")), encoding="utf-8")
    assert cli.main(["validate", str(path), "--strict"]) == 0
    capsys.readouterr()

    def stop(*_a, **_k):
        raise ValueError("meshing starts here")
    monkeypatch.setattr("simcase.thermal_regions.region_mesh_um", stop)
    path.write_text(json.dumps(document(features)), encoding="utf-8")
    assert cli.main(["run", str(path), "--out", str(tmp_path / "out")]) == 1
    out = capsys.readouterr()
    assert "W-GEOMETRY-GAP" in out.out and "meshing starts here" in out.err
