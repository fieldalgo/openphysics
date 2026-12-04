# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The positive-area rule for regions in a prism section."""
import random
from fractions import Fraction

import pytest

from model3d_fixtures import doc as prism_doc, e1
from simcase import GeometryError, display_complex3d, parse_geometry

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient

from simcase.studio import app


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def prism(name, points, z=(0, 1), material="m"):
    return {"name": name, "type": "extrude", "profile": {"type": "polygon", "points": [list(p) for p in points]},
            "zmin": z[0], "zmax": z[1], "material": material}


@pytest.mark.parametrize("height,regions", [
    (0, ["lower"]), (1, ["core", "lower"]), (1.25, ["core"]), (1.5, ["core", "upper"]), (2.5, ["upper"]),
])
def test_horizontal_plane_includes_both_layers_on_an_interface(client, height, regions):
    view = client.post("/api/model3d/section", json={"doc": e1(), "component": "c", "axis": "z", "at": height})
    assert view.json()["regions"] == regions


DIAMOND = [(5, 2), (8, 5), (5, 8), (2, 5)]
THROUGH_VERTICES = [
    ("a diamond along its horizontal diagonal", [prism("dia", DIAMOND)], "y", 5, ["background", "dia"]),
    ("a diamond along its vertical diagonal", [prism("dia", DIAMOND)], "x", 5, ["background", "dia"]),
    ("a diamond off its diagonal", [prism("dia", DIAMOND)], "x", 4, ["background", "dia"]),
    ("a diamond at its lowest corner edge", [prism("dia", DIAMOND)], "y", 2, ["background"]),
    ("a plane along a square side", [prism("sq", [(2, 2), (6, 2), (6, 6), (2, 6)])], "x", 6,
     ["background", "sq"]),
    ("a later triangle in a square, along its axis: the square is met at the apex only",
     [prism("sq", [(2, 2), (6, 2), (6, 6), (2, 6)]), prism("tri", [(4, 2), (6, 6), (2, 6)], material="m2")],
     "x", 4, ["background", "tri"]),
    ("the same, along the side the two share", [prism("sq", [(2, 2), (6, 2), (6, 6), (2, 6)]),
                                                prism("tri", [(4, 2), (6, 6), (2, 6)], material="m2")],
     "y", 6, ["background", "tri"]),
    ("a later diamond whose corners split a square's cell", [prism("sq", [(2, 2), (8, 2), (8, 8), (2, 8)]),
                                                            prism("dia", DIAMOND, material="m2")],
     "y", 5, ["background", "dia"]),
    ("the same, off the diagonal", [prism("sq", [(2, 2), (8, 2), (8, 8), (2, 8)]), prism("dia", DIAMOND, material="m2")],
     "y", 4, ["background", "dia", "sq"]),
    ("a hexagon through two opposite corners", [prism("hex", [(3, 2), (5, 2), (6, 4), (5, 6), (3, 6), (2, 4)])],
     "y", 4, ["background", "hex"]),
    ("a trapezoid at the plane through its bottom edge",
     [{"name": "trap", "type": "extrude", "zmin": 0, "zmax": 1, "material": "m",
       "profile": {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2, "h": 3}}], "y", 2, ["background", "trap"]),
    ("a trapezoid at the plane through its corner edge only",
     [{"name": "trap", "type": "extrude", "zmin": 0, "zmax": 1, "material": "m",
       "profile": {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2, "h": 3}}], "x", 7, ["background"]),
    ("a void diamond along its diagonal", [prism("dia", DIAMOND, material=None)], "y", 5, ["background"]),
]


@pytest.mark.parametrize("label,features,axis,at,regions", THROUGH_VERTICES, ids=[row[0] for row in THROUGH_VERTICES])
def test_a_section_through_vertices_lists_the_regions_it_meets_in_positive_area(client, label, features, axis, at, regions):
    view = client.post("/api/model3d/section", json={"doc": prism_doc(features), "component": "c", "axis": axis, "at": at}).json()
    assert view["ok"] and view["regions"] == regions


SECTION_SHAPES = ([(0, 0), (3, 0), (0, 3)], [(0, 0), (3, 0), (3, 3)], [(2, 0), (4, 2), (2, 4), (0, 2)], [(0, 0), (4, 0), (3, 2), (1, 2)],
                  [(1, 0), (3, 0), (4, 2), (3, 4), (1, 4), (0, 2)], [(0, 0), (4, 0), (4, 2), (2, 2), (2, 4), (0, 4)],
                  [(0, 0), (4, 0), (4, 4), (0, 4)], [(0, 0), (4, 1), (5, 5), (1, 4)], [(0, 0), (4, 0), (2, 1), (4, 4), (0, 4)])


def section_case(seed):
    """One to four polygon prisms on a 0.5 mm lattice (later wins), some void, some reaching outside the
    domain; and for the reference their polygons, z ranges and materials."""
    rng = random.Random(seed)
    features = []
    for i in range(rng.randint(1, 4)):
        shape, half = rng.choice(SECTION_SHAPES), rng.choice([1, 2])
        ox, oy = rng.randint(-2, 16), rng.randint(-2, 16)
        z = rng.choice([(0, 1), (0, 2.5), (1, 2), (0.5, 1.5)])
        points = [((x * half + ox) / 2, (y * half + oy) / 2) for x, y in shape]
        features.append(prism(f"p{i}", points, z, None if rng.random() < 0.15 else f"m{i}"))
    return features


def regions_met_reference(features, a: int, at) -> set:
    """The regions a plane x = at (a = 0) or y = at (a = 1) meets in positive area, from the document
    alone (exact rationals; no engine code). Along the line, between two consecutive points where it
    meets an outline or the domain, the owner just to either side of the line is one region or
    void (later wins); a region is met when it owns such a piece over a z range of positive height."""
    b = 1 - a
    at = Fraction(str(at))
    polys = [([tuple(Fraction(str(c)) for c in p) for p in f["profile"]["points"]], Fraction(str(f["zmin"])),
              Fraction(str(f["zmax"])), f["name"], f["material"]) for f in features]
    cuts = {Fraction(0), Fraction(10)}
    for pts, *_ in polys:
        for p, q in zip(pts, pts[1:] + pts[:1]):
            if p[a] == at:
                cuts.add(p[b])
            if (p[a] < at < q[a]) or (q[a] < at < p[a]):
                cuts.add(p[b] + (q[b] - p[b]) * (at - p[a]) / (q[a] - p[a]))
    cuts = sorted(c for c in cuts if 0 <= c <= 10)
    levels = sorted({Fraction(0), Fraction(5, 2)} | {z for _, z0, z1, _, _ in polys for z in (z0, z1) if 0 < z < Fraction(5, 2)})

    def inside(pts, point) -> bool:                 # the point is on no outline (it is off the line by eps)
        x, y = point
        hit = False
        for p, q in zip(pts, pts[1:] + pts[:1]):
            if (p[1] > y) != (q[1] > y) and x < p[0] + (y - p[1]) * (q[0] - p[0]) / (q[1] - p[1]):
                hit = not hit
        return hit
    eps, met = Fraction(1, 10 ** 6), set()
    for lo, hi in zip(cuts, cuts[1:]):
        for side in (at - eps, at + eps):
            if not 0 < side < 10:
                continue
            point = [None, None]
            point[a], point[b] = side, (lo + hi) / 2
            for z0, z1 in zip(levels, levels[1:]):
                owner = ("background", "air")
                for pts, f0, f1, name, material in polys:
                    if f0 <= z0 and z1 <= f1 and inside(pts, point):
                        owner = (name, material)
                if owner[1] is not None:
                    met.add(owner[0])
    return met


def test_the_regions_of_x_and_y_sections_equal_an_exact_reference_on_seeded_prisms(client):
    """Every x and y plane through a vertex coordinate of the profiles, and half-way between
    neighbouring ones, on 60 seeded sets: the regions listed are exactly those the plane meets in
    positive area by regions_met_reference. Sets the engine refuses by name are left out."""
    planes = sets = 0
    for seed in range(60):
        features = section_case(seed)
        d = prism_doc(features)
        try:
            display_complex3d(parse_geometry(d), "c")
        except GeometryError:
            continue
        sets += 1
        for a, axis in enumerate("xy"):
            coords = sorted({Fraction(str(p[a])) for f in features for p in f["profile"]["points"] if 0 <= p[a] <= 10} | {Fraction(0), Fraction(10)})
            for at in sorted(set(coords) | {(u + v) / 2 for u, v in zip(coords, coords[1:])}):
                view = client.post("/api/model3d/section", json={"doc": d, "component": "c", "axis": axis, "at": float(at)}).json()
                assert view["ok"], (seed, axis, at, view)
                want = regions_met_reference(features, a, at)
                assert set(view["regions"]) == want, (seed, axis, float(at), view["regions"], sorted(want))
                planes += 1
    print(f"sections against the reference: {sets} sets, {planes} planes")
    assert sets >= 40 and planes >= 1000
