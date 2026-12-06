# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``geometry.resolve_regions`` on large random mixes of shapes, against a reference written here in the
earlier form: each shape minus the union of every later shape, one ``unary_union`` per shape.

``resolve_regions`` builds those unions once, from the last shape back. GEOS then nodes the shapes in a
different grouping, so on mixed input a region's vertices can come in another order and its coordinates
can differ in the last bits. On these three seeds about 19 of some 160 regions differ in bytes, by a
symmetric difference of at most 5.1e-15 of the region's area. The test allows up to 1e-12 of the region's
area, and a sliver under the minimum area on one side only; names, materials, mesh sizes, exact circles
and the background must match exactly.
"""
import json
import math
import random
from pathlib import Path

import pytest
from shapely.geometry import box
from shapely.ops import unary_union
from simcase import Document
from simcase.geometry import (
    AREA_EPS,
    _isolated_circle,
    _min_area,
    _polygonal,
    resolve_regions,
    shape_polygon,
)
from simcase.modes_document import kernel_document

ROOT = Path(__file__).resolve().parents[2]
#: allowed symmetric difference between a region and the reference, relative to the region's area
RELATIVE_AREA = 1e-12


def _shapes(seed: int, n: int) -> list[dict]:
    """Identical copies, small disjoint and large overlapping rectangles, circles, convex polygons and
    shapes inside others, in a 100 um square."""
    rng = random.Random(seed)
    out = []
    for i in range(n):
        name, k = f"s{i}", rng.random()
        x, y = rng.uniform(-50, 50), rng.uniform(-50, 50)
        if k < 0.15 and out:
            s = dict(out[rng.randrange(len(out))])
        elif k < 0.4:
            s = {"type": "rect", "x": x, "y": y, "w": rng.uniform(0.5, 3), "h": rng.uniform(0.5, 3)}
        elif k < 0.6:
            s = {"type": "rect", "x": x, "y": y, "w": rng.uniform(5, 30), "h": rng.uniform(5, 30)}
        elif k < 0.75:
            s = {"type": "circle", "cx": x, "cy": y, "r": rng.uniform(0.5, 10)}
        elif k < 0.9:
            # a convex polygon: points on a circle at increasing angles
            r, m = rng.uniform(2, 8), rng.randint(3, 8)
            angles = sorted(rng.uniform(0, 6.283185307179586) for _ in range(m))
            s = {"type": "polygon", "points": [[x + r * math.cos(a), y + r * math.sin(a)] for a in angles]}
        else:   # a small circle inside an earlier shape
            c = shape_polygon(out[rng.randrange(len(out))]).representative_point() if out else None
            s = {"type": "circle", "cx": c.x if c else x, "cy": c.y if c else y, "r": 0.2}
        s.update(name=name, material="physmat:Si" if i % 2 else "physmat:SiO2")
        out.append(s)
    return out


def _frame(seed: int, n: int):
    tree = json.loads((ROOT / "examples/simcase/soi_strip.json").read_text(encoding="utf-8"))
    tree["geometry"]["domain"] = {"xmin": -60, "xmax": 60, "ymin": -60, "ymax": 60}
    tree["mesh"] = {"element_size": "2 um"}      # only the geometry is resolved here; no mesh is built
    tree["geometry"]["shapes"] = _shapes(seed, n)
    return kernel_document(Document.from_dict(tree))


def _reference(doc) -> tuple[dict, object]:
    """({name: (region, exact circle or None)}, background) in the earlier form, slivers kept."""
    dom = doc.domain
    clip = box(dom["xmin"], dom["ymin"], dom["xmax"], dom["ymax"])
    polys = [_polygonal(shape_polygon(s).intersection(clip)) for s in doc.shapes]
    out = {}
    for i, s in enumerate(doc.shapes):
        geom = _polygonal(polys[i].difference(unary_union(polys[i + 1:]))) if i + 1 < len(polys) else polys[i]
        exact = None
        if s["type"] == "circle" and abs(geom.area - polys[i].area) < AREA_EPS * polys[i].area \
                and _isolated_circle(s, i, polys, clip):
            exact = {"center": (s["cx"], s["cy"]), "r": s["r"]}
        out[s["name"]] = (geom, exact)
    return out, _polygonal(clip.difference(unary_union(polys)))


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_mixed_shapes_match_the_per_shape_union_to_rounding(seed):
    doc = _frame(seed, 300)
    (want, background), min_area = _reference(doc), _min_area(doc)
    got = resolve_regions(doc)
    names = [r[0] for r in got]
    assert names[-1] == "background"
    assert got[-1][2].equals_exact(background, 0)       # the background is built as before
    by_shape = {s["name"]: s for s in doc.shapes}
    for name, material, geom, size, exact in got[:-1]:
        ref, ref_exact = want[name]
        assert material == by_shape[name]["material"]
        assert size == by_shape[name].get("mesh_size")
        assert geom.symmetric_difference(ref).area <= RELATIVE_AREA * ref.area, name
        assert exact == ref_exact, name
    for name, (ref, _) in want.items():     # a region on the reference side only must be a sliver
        if name not in names:
            assert ref.area < min_area, name
    total = sum(r[2].area for r in got)
    assert abs(total - 120 * 120) <= 1e-9 * 120 * 120          # the regions still tile the domain
