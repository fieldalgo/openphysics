# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``covered_by`` beside cylinders and spheres in Studio's 3D check (review of slice E1, finding 3).

The check listed a later cylinder or sphere under ``covered_by`` whenever its bounding box overlapped
the earlier feature's box, so a box or a rect extrude read "covered in part by" a cylinder that took
nothing from it. Rule now: a later feature is listed when it keeps volume and the two bodies share
positive volume inside the domain, decided exactly on the parsed model's pm values
(``model3d_api._share_volume``), with no bounding box of a curved body.

Pre-registered gates (fixed before the code):
1. The review's document: a rect extrude a (x, y 5..7.2), a box b (5..6)^2 over it and a cylinder at
   (8, 8) with r 1, whose axis is 1.13 from a's corner: a is covered by b only; the same with a box in
   a's place.
2. A written table of pairs with their truth stated here: every row of the pair table, with among
   them a prism wholly inside a cylinder and a cylinder wholly inside a prism, a disc in the notch of
   a concave polygon, a disc that only touches an edge or a corner, a corner 1 pm inside and 1 pm
   outside r, exactly tangent cylinders (a 3-4-5 triple), a sphere above a box by less and by more
   than its cap, and a pair that overlaps only outside the domain: 100 %.
3. Seeded pairs per row against a witness grid that does not use the rule's method: a pair is kept
   when the grid finds a point strictly inside both bodies and the domain with the curved body
   shrunk by 0.05 mm ("share"), or finds none with it grown by 0.05 mm ("apart"); the rest (too close
   to call on a grid) are drawn again. 200 kept pairs per row, with at least 40 of each truth:
   0 disagreements.
"""
import math
import random
from fractions import Fraction

import numpy as np
import pytest

from model3d_fixtures import doc
from simcase import parse_geometry

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app, model3d_api  # noqa: E402

PM = 10 ** 9                                     # pm per mm


def box(name, x, y, z=(0, 2.5), material="m"):
    return {"name": name, "type": "box", "xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1], "zmin": z[0], "zmax": z[1],
            "material": material}


def extrude(name, profile, z=(0, 2.5), material="m"):
    return {"name": name, "type": "extrude", "profile": profile, "zmin": z[0], "zmax": z[1], "material": material}


def rect(x, y, w, h):
    return {"type": "rect", "x": x, "y": y, "w": w, "h": h}


def polygon(points):
    return {"type": "polygon", "points": [list(p) for p in points]}


def cylinder(name, cx, cy, r, z=(0, 2.5), material="mc"):
    return {"name": name, "type": "cylinder", "axis": "z", "cx": cx, "cy": cy, "r": r, "zmin": z[0], "zmax": z[1], "material": material}


def sphere(name, cx, cy, cz, r, material="ms"):
    return {"name": name, "type": "sphere", "cx": cx, "cy": cy, "cz": cz, "r": r, "material": material}


def slab(name, z0, t):
    return {"name": name, "type": "layers", "z0": z0, "layers": [{"name": "l", "thickness": t, "material": "ml"}]}


def share(a, b, **kw) -> bool:
    comp = parse_geometry(doc([a, b], **kw)).components["c"]
    one, two = comp.features
    assert model3d_api._share_volume(comp, one, two) == model3d_api._share_volume(comp, two, one)
    return model3d_api._share_volume(comp, one, two)


# ---- gate 1: the review's document -------------------------------------------------------------------

@pytest.fixture(scope="module")
def client():
    return TestClient(app)


@pytest.mark.parametrize("first", ["rect extrude", "box"])
def test_a_cylinder_that_takes_nothing_is_not_listed(client, first):
    a = extrude("a", rect(5, 5, 2.2, 2.2)) if first == "rect extrude" else box("a", (5, 7.2), (5, 7.2))
    d = doc([a, box("b", (5, 6), (5, 6), material="m2"), cylinder("pin", 8, 8, 1)])
    view = client.post("/api/model3d/check", json={"doc": d, "component": "c"}).json()
    assert view["ok"] is True
    row, b, pin = view["features"]
    assert (row["coverage"], row["covered_by"], row["text"]) == ("partial", [1], "covered in part by 2 (b)")
    assert row["owned"] == pytest.approx((2.2 * 2.2 - 1) * 2.5, rel=1e-12)
    assert (b["covered_by"], pin["covered_by"], pin["coverage"]) == ([], [], "full")
    # a cylinder inside a (the engine takes a cylinder inside or outside every side, not across one): listed
    d = doc([a, box("b", (5, 6), (5, 6), material="m2"), cylinder("pin", 6.6, 6.6, 0.5)])
    view = client.post("/api/model3d/check", json={"doc": d, "component": "c"}).json()
    assert view["ok"] is True, view
    row = view["features"][0]
    assert (row["coverage"], row["covered_by"], row["text"]) == ("partial", [1, 2], "covered in part by 2 (b), 3 (pin)")


# ---- gate 2: the written table -----------------------------------------------------------------------

NOTCH = polygon([(1, 1), (7, 1), (7, 6), (4, 3), (1, 6)])        # concave: a notch whose point is (4, 3)
ONE_PM = 1e-9                                                    # 1 pm in mm
TABLE = [
    # prism x cylinder
    ("box and a cylinder through its middle", box("a", (2, 6), (2, 6)), cylinder("c", 4, 4, 1), {}, True),
    ("box wholly inside a cylinder (no edge near the rim)", box("a", (4.5, 5.5), (4.5, 5.5)), cylinder("c", 5, 5, 3), {}, True),
    ("cylinder wholly inside a box", box("a", (1, 9), (1, 9)), cylinder("c", 5, 5, 0.5), {}, True),
    ("cylinder beside a box, 0.13 from its corner", box("a", (5, 7.2), (5, 7.2)), cylinder("c", 8, 8, 1), {}, False),
    ("disc touching a box's side only", box("a", (2, 4), (2, 6)), cylinder("c", 5, 4, 1), {}, False),
    ("disc touching a box's corner only (3-4-5)", box("a", (1, 2), (1, 2)), cylinder("c", 5, 6, 5), {"domain": (0, 12, 0, 12, 0, 2.5)}, False),
    ("corner 1 pm inside r", box("a", (1, 2 + ONE_PM), (1, 2)), cylinder("c", 5, 6, 5), {"domain": (0, 12, 0, 12, 0, 2.5)}, True),
    ("corner 1 pm outside r", box("a", (1, 2 - ONE_PM), (1, 2)), cylinder("c", 5, 6, 5), {"domain": (0, 12, 0, 12, 0, 2.5)}, False),
    ("same footprint, z ranges that only touch", box("a", (2, 6), (2, 6), (0, 1)), cylinder("c", 4, 4, 1, (1, 2)), {}, False),
    ("rect extrude and a cylinder over its corner", extrude("a", rect(5, 5, 2.2, 2.2)), cylinder("c", 7.8, 7.8, 1), {}, True),
    ("trapezoid extrude, a disc beyond its sloped side", extrude("a", {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2, "h": 3}),
     cylinder("c", 7.5, 4.5, 0.5), {}, False),
    ("trapezoid extrude, a disc across its sloped side", extrude("a", {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2, "h": 3}),
     cylinder("c", 6.8, 3.5, 0.5), {}, True),
    ("a disc in the notch of a concave polygon", extrude("a", NOTCH), cylinder("c", 4, 5.5, 0.5), {}, False),
    ("a disc over the notch's point", extrude("a", NOTCH), cylinder("c", 4, 3.3, 0.5), {}, True),
    ("a disc wholly inside the concave polygon", extrude("a", NOTCH), cylinder("c", 2, 2, 0.5), {}, True),
    ("a slab layer and a cylinder above it", slab("a", 0, 1), cylinder("c", 5, 5, 1, (1, 2.5)), {}, False),
    ("a slab layer and a cylinder through it", slab("a", 0, 1), cylinder("c", 5, 5, 1, (0.5, 2.5)), {}, True),
    ("a box and a cylinder that overlap only outside the domain", box("a", (8, 14), (2, 6)), cylinder("c", 12, 4, 1), {}, False),
    ("a box and a cylinder that overlap only above the domain", box("a", (2, 6), (2, 6), (2, 4)), cylinder("c", 4, 4, 1, (2.5, 4)), {}, False),
    # prism x sphere
    ("a sphere inside a box", box("a", (2, 8), (2, 8)), sphere("s", 5, 5, 1.25, 0.5), {}, True),
    ("a sphere above a box by less than its cap", box("a", (2, 8), (2, 8), (0, 1)), sphere("s", 5, 5, 1.4, 0.5), {}, True),
    ("a sphere above a box by more than its cap", box("a", (2, 8), (2, 8), (0, 1)), sphere("s", 5, 5, 1.6, 0.5), {}, False),
    ("a sphere resting on a box (tangent)", box("a", (2, 8), (2, 8), (0, 1)), sphere("s", 5, 5, 1.5, 0.5), {}, False),
    ("a sphere beside a box's edge, diagonally out of reach", box("a", (2, 4), (2, 4), (0, 1)), sphere("s", 4.4, 4.4, 1.2, 0.5), {}, False),
    ("a sphere over a box's corner", box("a", (2, 4), (2, 4), (0, 1)), sphere("s", 4.2, 4.2, 1.2, 0.5), {}, True),
    ("a sphere in the notch of a concave polygon", extrude("a", NOTCH), sphere("s", 4, 5.5, 1.25, 0.5), {}, False),
    # cylinder x cylinder
    ("tangent cylinders (3-4-5)", cylinder("a", 2, 2, 2), cylinder("c", 5, 6, 3), {}, False),
    ("cylinders 1 pm closer than tangent", cylinder("a", 2, 2, 2 + ONE_PM), cylinder("c", 5, 6, 3), {}, True),
    ("nested cylinders", cylinder("a", 5, 5, 2), cylinder("c", 5.5, 5, 0.5), {}, True),
    ("stacked cylinders, cap to cap", cylinder("a", 5, 5, 1, (0, 1)), cylinder("c", 5, 5, 1, (1, 2)), {}, False),
    # sphere x sphere
    ("tangent spheres (2-3-6-7)", sphere("a", 2, 2, 0.6, 0.3), sphere("s", 2.2, 2.3, 1.2, 0.4), {}, False),
    ("nested spheres", sphere("a", 5, 5, 1.25, 1), sphere("s", 5.2, 5, 1.25, 0.3), {}, True),
    ("spheres apart", sphere("a", 2, 2, 1.25, 0.5), sphere("s", 4, 2, 1.25, 0.5), {}, False),
    # cylinder x sphere
    ("a sphere inside a cylinder", cylinder("a", 5, 5, 2), sphere("s", 5.5, 5, 1.25, 0.5), {}, True),
    ("a sphere beside a cylinder (tangent)", cylinder("a", 5, 5, 2), sphere("s", 7.5, 5, 1.25, 0.5), {}, False),
    ("a sphere across a cylinder's side", cylinder("a", 5, 5, 2), sphere("s", 7.4, 5, 1.25, 0.5), {}, True),
    ("a sphere above a short cylinder by more than its cap", cylinder("a", 5, 5, 2, (0, 1)), sphere("s", 5, 5, 1.6, 0.5), {}, False),
    ("a sphere over a short cylinder's rim", cylinder("a", 5, 5, 2, (0, 1)), sphere("s", 7.2, 5, 1.2, 0.5), {}, True),
    ("a sphere past a short cylinder's rim", cylinder("a", 5, 5, 2, (0, 1)), sphere("s", 7.4, 5, 1.3, 0.5), {}, False),
    # prism x prism (unchanged: the boxes inside the domain)
    ("two boxes that overlap", box("a", (1, 5), (1, 5)), box("b", (3, 8), (3, 8)), {}, True),
    ("two boxes that overlap only outside the domain", box("a", (8, 14), (1, 5)), box("b", (11, 16), (3, 8)), {}, False),
    ("a box and a rect extrude that touch", box("a", (1, 5), (1, 5)), extrude("b", rect(5, 1, 2, 2)), {}, False),
]


@pytest.mark.parametrize("label,a,b,kw,truth", TABLE, ids=[row[0] for row in TABLE])
def test_the_written_pairs(label, a, b, kw, truth):
    assert share(a, b, **kw) is truth


def test_the_table_has_both_truths_in_every_row_of_the_pair_table():
    kind = lambda f: "prism" if f["type"] in ("box", "extrude", "layers") else f["type"]  # noqa: E731
    seen = {}
    for _, a, b, _, truth in TABLE:
        seen.setdefault(tuple(sorted((kind(a), kind(b)))), set()).add(truth)
    assert seen == {k: {True, False} for k in (("cylinder", "prism"), ("prism", "sphere"), ("cylinder", "cylinder"),
                                               ("sphere", "sphere"), ("cylinder", "sphere"), ("prism", "prism"))}


# ---- gate 3: seeded pairs against a witness grid -------------------------------------------------------

DOMAIN = (0, 10, 0, 10, 0, 2.5)
MARGIN = 0.05                                    # mm


def inside_fn(f, grow=0.0):
    """Points (N, 3) in mm -> strictly inside the feature's body; a curved body grown by ``grow``."""
    if f["type"] == "cylinder":
        return lambda p: (((p[:, 0] - f["cx"]) ** 2 + (p[:, 1] - f["cy"]) ** 2 < (f["r"] + grow) ** 2)
                          & (p[:, 2] > f["zmin"] - grow) & (p[:, 2] < f["zmax"] + grow))
    if f["type"] == "sphere":
        return lambda p: (p[:, 0] - f["cx"]) ** 2 + (p[:, 1] - f["cy"]) ** 2 + (p[:, 2] - f["cz"]) ** 2 < (f["r"] + grow) ** 2
    if f["type"] == "box":
        return lambda p: ((p[:, 0] > f["xmin"]) & (p[:, 0] < f["xmax"]) & (p[:, 1] > f["ymin"]) & (p[:, 1] < f["ymax"])
                          & (p[:, 2] > f["zmin"]) & (p[:, 2] < f["zmax"]))
    prof = f["profile"]
    if prof["type"] == "rect":
        pts = [(prof["x"], prof["y"]), (prof["x"] + prof["w"], prof["y"]), (prof["x"] + prof["w"], prof["y"] + prof["h"]),
               (prof["x"], prof["y"] + prof["h"])]
    elif prof["type"] == "trapezoid":
        pts = [(prof["cx"] - prof["w"] / 2, prof["y"]), (prof["cx"] + prof["w"] / 2, prof["y"]),
               (prof["cx"] + prof["w_top"] / 2, prof["y"] + prof["h"]), (prof["cx"] - prof["w_top"] / 2, prof["y"] + prof["h"])]
    else:
        pts = prof["points"]

    def inside(p):
        odd = np.zeros(len(p), dtype=bool)
        for (ax, ay), (bx, by) in zip(pts, pts[1:] + pts[:1]):
            if ay == by:
                continue
            crosses = ((ay > p[:, 1]) != (by > p[:, 1])) & (p[:, 0] < ax + (p[:, 1] - ay) * (bx - ax) / (by - ay))
            odd ^= crosses
        return odd & (p[:, 2] > f["zmin"]) & (p[:, 2] < f["zmax"])
    return inside


def window(f, grow):
    """A region that holds the whole (grown) curved body: where a shared point would have to be."""
    r = f["r"] + grow
    z = (f["cz"] - r, f["cz"] + r) if f["type"] == "sphere" else (f["zmin"] - grow, f["zmax"] + grow)
    return (f["cx"] - r, f["cx"] + r), (f["cy"] - r, f["cy"] + r), z


def witness(a, b, grow) -> bool:
    """A grid point (step 0.02 mm, offset off the round values) strictly inside both bodies and the
    domain, the curved one(s) grown by ``grow`` (negative: shrunk)."""
    curved = b if b["type"] in ("cylinder", "sphere") else a
    (x0, x1), (y0, y1), (z0, z1) = window(curved, max(grow, 0.0))
    axes = [np.arange(max(lo, dlo) + 0.0037, min(hi, dhi), 0.02) for (lo, hi), (dlo, dhi) in
            (((x0, x1), DOMAIN[0:2]), ((y0, y1), DOMAIN[2:4]), ((z0, z1), DOMAIN[4:6]))]
    if any(len(ax) == 0 for ax in axes):
        return False
    xs, ys = np.meshgrid(axes[0], axes[1], indexing="ij")
    grow_of = lambda f: grow if f["type"] in ("cylinder", "sphere") else 0.0  # noqa: E731
    fa, fb = inside_fn(a, grow_of(a)), inside_fn(b, grow_of(b))
    for z in axes[2]:
        p = np.stack([xs.ravel(), ys.ravel(), np.full(xs.size, z)], axis=1)
        if np.any(fa(p) & fb(p)):
            return True
    return False


def random_prism(rng):
    kind = rng.choice(["box", "rect", "trapezoid", "triangle", "notch"])
    x, y = round(rng.uniform(1, 6), 2), round(rng.uniform(1, 6), 2)
    w, h = round(rng.uniform(1, 3), 2), round(rng.uniform(1, 3), 2)
    z0 = rng.choice([0, 0.5])
    z = (z0, round(z0 + rng.choice([0.5, 1, 2]), 2))
    if kind == "box":
        return box("a", (x, x + w), (y, y + h), z)
    if kind == "rect":
        return extrude("a", rect(x, y, w, h), z)
    if kind == "trapezoid":
        return extrude("a", {"type": "trapezoid", "cx": round(x + w / 2, 3), "y": y, "w": w, "w_top": round(w / 2, 3), "h": h}, z)
    if kind == "triangle":
        return extrude("a", polygon([(x, y), (x + w, y), (round(x + w / 2, 3), y + h)]), z)
    return extrude("a", polygon([(x, y), (x + w, y), (x + w, y + h), (round(x + w / 2, 3), round(y + h / 2, 3)), (x, y + h)]), z)


def random_cylinder(rng, name="c"):
    r = round(rng.uniform(0.3, 1.2), 2)
    z0 = rng.choice([0, 0.5, 1])
    return cylinder(name, round(rng.uniform(1.5, 8.5), 2), round(rng.uniform(1.5, 8.5), 2), r, (z0, min(2.5, z0 + rng.choice([1, 1.5, 2.5]))))


def random_sphere(rng, name="s"):
    r = round(rng.uniform(0.3, 0.9), 2)
    return sphere(name, round(rng.uniform(1.5, 8.5), 2), round(rng.uniform(1.5, 8.5), 2), round(rng.uniform(r + 0.05, 2.45 - r), 2), r)


ROWS = {"prism x cylinder": (random_prism, random_cylinder), "prism x sphere": (random_prism, random_sphere),
        "cylinder x cylinder": (lambda rng: random_cylinder(rng, "a"), random_cylinder),
        "sphere x sphere": (lambda rng: random_sphere(rng, "a"), random_sphere),
        "cylinder x sphere": (lambda rng: random_cylinder(rng, "a"), random_sphere)}
PAIRS = 200


@pytest.mark.parametrize("row", list(ROWS))
def test_seeded_pairs_agree_with_the_witness_grid(row):
    make_a, make_b = ROWS[row]
    rng = random.Random(sum(map(ord, row)))
    kept, disagreements, drawn = {True: 0, False: 0}, [], 0
    while sum(kept.values()) < PAIRS:
        drawn += 1
        assert drawn < 20 * PAIRS
        a, b = make_a(rng), make_b(rng)
        if rng.random() < 0.5:                          # near pairs: the second body next to the first
            ref = a["profile"].get("x", a["profile"].get("cx", None)) if a["type"] == "extrude" else None
            ax = a.get("cx", a.get("xmin", ref if ref is not None else a["profile"]["points"][0][0] if a["type"] == "extrude" else 5))
            ay = a.get("cy", a.get("ymin", a["profile"].get("y", a["profile"]["points"][0][1] if "points" in a["profile"] else 5)
                             if a["type"] == "extrude" else 5))
            b["cx"], b["cy"] = round(min(8.5, max(1.5, ax + rng.uniform(-1.5, 3.5))), 2), round(min(8.5, max(1.5, ay + rng.uniform(-1.5, 3.5))), 2)
        truth = True if witness(a, b, -MARGIN) else False if not witness(a, b, MARGIN) else None
        if truth is None or kept[truth] >= PAIRS - 40:  # too close to call on a grid; or enough of this truth
            continue
        kept[truth] += 1
        if share(a, b) is not truth:
            disagreements.append((truth, a, b))
    print(f"coverage pairs, {row}: {PAIRS} kept of {drawn} drawn, {kept[True]} share and {kept[False]} apart, "
          f"{len(disagreements)} disagreements")
    assert min(kept.values()) >= 40
    assert disagreements == []


# ---- review 2, note 8: two prisms are decided by their boxes only when both are axis-aligned ---------

TRIANGLE = polygon([(1, 1), (4, 1), (1, 4)])                # its box is 1..4 x 1..4
CORNER = polygon([(4, 4), (3.5, 4), (4, 3.5)])              # inside that box, outside the triangle
TRAPEZOID = {"type": "trapezoid", "cx": 3.75, "y": 3.5, "w": 0.5, "w_top": 0.25, "h": 0.5}


@pytest.mark.parametrize("one, two", [
    (extrude("tri", TRIANGLE), extrude("r", rect(3.5, 3.5, 0.5, 0.5))),
    (extrude("trap", TRAPEZOID), extrude("tri", TRIANGLE)),
    (extrude("tri", TRIANGLE), extrude("corner", CORNER)),
    (extrude("tri", TRIANGLE), box("b", (3.5, 4), (3.5, 4))),
], ids=["polygon x rect", "trapezoid x polygon", "polygon x polygon", "polygon x box"])
def test_a_sloped_prism_is_not_decided_by_its_bounding_box(one, two):
    """The second review found _share_volume True for pairs like these, whose boxes overlap and whose
    bodies do not. The route does not reach them today (the engine refuses a trapezoid or polygon
    extrude beside a cylinder or sphere); if it ever does, the check refuses by name instead of
    answering from a bounding box."""
    from simcase import GeometryError
    comp = parse_geometry(doc([one, two])).components["c"]
    for a, b in (comp.features, comp.features[::-1]):
        with pytest.raises(GeometryError) as err:
            model3d_api._share_volume(comp, a, b)
        assert str(err.value) == (f"internal: Studio decides whether {a.name!r} and {b.name!r} share volume only for "
                                  "boxes, slab layers and rect extrudes beside a cylinder or sphere")
        assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.c")


def test_axis_aligned_prisms_are_still_decided_by_their_boxes():
    small = extrude("r", rect(3.5, 3.5, 0.5, 0.5))
    assert share(small, box("b", (3.75, 5), (3.75, 5))) is True
    assert share(small, box("b", (4, 5), (3.5, 4))) is False                 # they touch on a face
    assert share(small, extrude("q", rect(3.9, 3.9, 1, 1))) is True
    assert share(extrude("p", polygon([(1, 1), (3, 1), (3, 2), (1, 2)])), box("b", (2, 5), (1.5, 5))) is True   # a rectangle written as a polygon
