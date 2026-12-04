# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The engine's pinched cells: a cell whose loops touch at vertices, beside other holes.

Valid documents were refused with "internal: a pinched face of the complex has no triangulation".
With two or more holes the triangulation bridged each hole by its shortest bridge, and a bridge could
end on the wrong occurrence of a vertex an earlier bridge already used, cross an earlier bridge, or
enter a hole loop that passes through a vertex twice (two extrudes touching at that vertex) at the
wrong one of its occurrences. The gates, fixed before the change that answers them:

- G2: ``pinch()`` (a slab, two triangles sharing an apex, two more triangles) forms and meshes; of the
  seeded ``pinch_case`` sets 0 are refused, and each formed complex has the exact region volumes worked
  out from the document.
- T1: four written documents with a hole loop through a vertex twice beside another hole form, with
  their exact region volumes; the smallest also meshes with them.
- T2, T3: ``apex_nearest`` (the shared vertex is the nearest bridge end, asserted inside the generator)
  and ``lattice_touch`` (polygons touching on a lattice) are not refused.
- T4: every triangulation the build makes for T1-T3 is exact by ``cell_problems``, which uses none of
  the engine's code.

What is claimed is what these families measure, not that every pinched cell has a triangulation. The
pull-request tier runs 40 pinch sets and 5 seeds of each family (each refused before the change); all
of them run with OPENPHYSICS_GEOMETRY3D_FULL=1 (400 pinch sets, 300 of each family).
"""
import itertools
import os
from fractions import Fraction

import pytest

import model3d_holes_fixtures as H
from simcase import GeometryError, display_complex3d, parse_geometry
from simcase import geometry_engine3d as engine

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
MM = 10 ** 9


def complex_of(d):
    return display_complex3d(parse_geometry(d), "c")


def strictly_inside(loops, p) -> bool:
    u, v = Fraction(p[0]), Fraction(p[1])
    inside = False
    for loop in loops:
        for a, b in zip(loop, loop[1:] + loop[:1]):
            if min(a[0], b[0]) <= u <= max(a[0], b[0]) and min(a[1], b[1]) <= v <= max(a[1], b[1]) and \
                    (b[0] - a[0]) * (v - a[1]) == (b[1] - a[1]) * (u - a[0]):
                return False
            if (a[1] > v) != (b[1] > v) and u < a[0] + (v - a[1]) * Fraction(b[0] - a[0]) / (b[1] - a[1]):
                inside = not inside
    return inside


# ---- G2: the engine's own pinched cells --------------------------------------------------------------

def pinch_volumes(d) -> dict:
    """Exact region volumes (pm^3) of a pinch document: each triangle is 0.5 mm wide and 0.5 mm high
    over 1 mm; the slab keeps the rest of its 100 mm^3; the background the 150 mm^3 above."""
    names = [f["name"] for f in d["geometry"]["components"]["c"]["features"][1:]]
    eighth = MM ** 3 // 8
    return {**{n: eighth for n in names}, "ms": 100 * MM ** 3 - len(names) * eighth, "background": 150 * MM ** 3}


def test_g2_the_pinch_with_two_more_triangles_forms_with_its_exact_volumes(triangulations):
    for extra in ((), ("t1",), ("t1", "t3"), ("t1", "t2", "t3", "t4", "t5")):
        d = H.pinch(extra)
        del triangulations[:]
        cx = complex_of(d)
        assert {r: cx.volume_of_region(r) for r in cx.region_names()} == pinch_volumes(d), extra
        assert triangulations, extra
        for outer, holes, triangles in triangulations:
            assert cell_problems(outer, holes, triangles) == [], extra


def test_g2_the_pinch_meshes():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    from simcase import build_mesh3d
    result = build_mesh3d(H.pinch())
    assert len(result.mesh.tets) > 0
    assert set(result.mesh.region_names) == {"ms", "t0", "t1", "t3", "p", "background"}


PINCH_SEEDS = range(400) if FULL else range(40)


def test_g2_the_seeded_pinch_sets_form_with_their_exact_volumes():
    refused = []
    for seed in PINCH_SEEDS:
        d = H.pinch_case(seed)
        try:
            cx = complex_of(d)
        except GeometryError as exc:
            refused.append((seed, str(exc)))
            continue
        assert {r: cx.volume_of_region(r) for r in cx.region_names()} == pinch_volumes(d), seed
    print(f"G2 pinch sets: {len(PINCH_SEEDS)} seeds, {len(refused)} refused")
    assert refused == []



# ---- a hole loop that passes through a vertex twice -------------------------------------------------
#
# Two extrudes that touch at one vertex make ONE hole loop of the cell around them, and that loop
# passes through the shared vertex twice. Beside another hole, the bridge from such a loop could
# enter it at the wrong one of the two occurrences. Pre-registered pass rules: the four written
# documents and every seed of apex_nearest and lattice_touch form (0 refused); every triangulation
# the build makes for them is exact by cell_problems below, which uses nothing of the engine.

APEX_SEEDS = tuple(range(300)) if FULL else (1, 4, 5, 6, 8)             # all five refused before the fix
LATTICE_SEEDS = tuple(range(300)) if FULL else (6, 20, 41, 47, 48)      # all five refused before the fix


def cell_problems(outer, holes, triangles) -> list:
    """[] when the triangles are exactly the cell: (i) corners on the loops' vertices, (ii) positive
    orientation, (iii) no two share interior area, (iv) each lies in the cell (no loop edge passes
    through its open interior, its centroid is inside the outer loop and outside every hole) and
    (v) their areas sum to the cell's. Exact; a hole loop may pass through a vertex twice."""
    loops = [list(outer)] + [list(h) for h in holes]
    corners = {tuple(p) for lp in loops for p in lp}
    tris = [tuple(tuple(p) for p in t) for t in triangles]
    problems = []
    if any(p not in corners for t in tris for p in t):
        problems.append("(i) a corner is not a loop vertex")
    if any(H.orient(*t) <= 0 for t in tris):
        problems.append("(ii) a triangle is not of positive orientation")
    if any(H.tri_overlap(s, t) for s, t in itertools.combinations(tris, 2)):
        problems.append("(iii) two triangles overlap")

    def passes_through(a, b, t):
        lo, hi = Fraction(0), Fraction(1)           # the part of ab strictly inside t is lo < s < hi
        for p, q in zip(t, t[1:] + t[:1]):
            fa, fb = H.orient(p, q, a), H.orient(p, q, b)
            if fa <= 0 and fb <= 0:
                return False
            if fa <= 0:
                lo = max(lo, Fraction(-fa, fb - fa))
            elif fb <= 0:
                hi = min(hi, Fraction(fa, fa - fb))
        return lo < hi
    edges = [(lp[i], lp[(i + 1) % len(lp)]) for lp in loops for i in range(len(lp))]
    if any(passes_through(a, b, t) for t in tris for a, b in edges):
        problems.append("(iv) a loop edge passes through a triangle")
    if any(not strictly_inside(loops, [sum(Fraction(p[i]) for p in t) / 3 for i in range(2)]) for t in tris):
        problems.append("(iv) a centroid is not inside the cell")

    def area2(lp):
        return abs(sum(lp[i][0] * lp[(i + 1) % len(lp)][1] - lp[(i + 1) % len(lp)][0] * lp[i][1] for i in range(len(lp))))
    if sum(H.orient(*t) for t in tris) != area2(loops[0]) - sum(area2(lp) for lp in loops[1:]):
        problems.append("(v) the areas do not sum to the cell's")
    return problems


def test_the_exact_checker_refuses_wrong_triangulations():
    """cell_problems on a square with a square hole: the right triangles pass; a missing triangle, one
    over the hole, a flipped one and a doubled one are each named."""
    outer, hole = [(0, 0), (6, 0), (6, 6), (0, 6)], [(2, 2), (2, 4), (4, 4), (4, 2)]
    a, b, c, d = outer
    e, f, g, h = (2, 2), (4, 2), (4, 4), (2, 4)
    good = [(a, b, f), (a, f, e), (b, c, g), (b, g, f), (c, d, h), (c, h, g), (d, a, e), (d, e, h)]
    assert cell_problems(outer, [hole], good) == []
    assert cell_problems(outer, [hole], good[:-1]) == ["(v) the areas do not sum to the cell's"]
    assert "(iv) a centroid is not inside the cell" in cell_problems(outer, [hole], good + [(e, f, g)])
    assert "(ii) a triangle is not of positive orientation" in cell_problems(outer, [hole], [(a, f, b)] + good[1:])
    assert "(iii) two triangles overlap" in cell_problems(outer, [hole], good + good[:1])
    assert "(iv) a loop edge passes through a triangle" in cell_problems(outer, [hole], [(a, b, g)])
    assert "(i) a corner is not a loop vertex" in cell_problems(outer, [hole], [(a, b, (3, 1))])


@pytest.fixture
def triangulations(monkeypatch):
    """Every (outer, holes, triangles) the build asks of the engine's pinched-cell triangulation."""
    made, inner = [], engine._triangulate

    def recorded(outer, holes):
        triangles = inner(outer, holes)
        made.append((outer, holes, triangles))
        return triangles
    monkeypatch.setattr(engine, "_triangulate", recorded)
    return made


def mm3(value) -> Fraction:
    return Fraction(value) * MM ** 3


def area_mm2(points) -> Fraction:
    """The area of a polygon written in mm, exactly from its decimal numbers (shoelace)."""
    pts = [(Fraction(str(x)), Fraction(str(y))) for x, y in points]
    return abs(sum(pts[i][0] * pts[(i + 1) % len(pts)][1] - pts[(i + 1) % len(pts)][0] * pts[i][1]
                   for i in range(len(pts)))) / 2


def on_slab_volumes(d) -> dict:
    """Region volumes of a slab 0..1 with separate polygon extrudes on it (z 1..2), from the document."""
    areas = {f["name"]: area_mm2(f["profile"]["points"]) for f in d["geometry"]["components"]["c"]["features"][1:]}
    return {"ms": mm3(100), "background": mm3(150 - sum(areas.values())), **{n: mm3(a) for n, a in areas.items()}}


def in_plate_volumes(d) -> dict:
    """Region volumes of a polygon plate 0..1 with separate polygon extrudes inside it, from the document."""
    plate, *holes = d["geometry"]["components"]["c"]["features"]
    areas = {f["name"]: area_mm2(f["profile"]["points"]) for f in holes}
    whole = area_mm2(plate["profile"]["points"])
    return {"plate": mm3(whole - sum(areas.values())), "background": mm3(250 - whole), **{n: mm3(a) for n, a in areas.items()}}


def volumes(cx) -> dict:
    return {r: cx.volume_of_region(r) for r in cx.region_names()}


@pytest.mark.parametrize("name", ["D1", "A", "B", "C"])
def test_t1_the_written_documents_with_a_pinched_hole_loop_form_with_their_exact_volumes(name, triangulations):
    from simcase import estimate_mesh3d
    d = H.pinched_hole_written()[name]
    cx = complex_of(d)
    assert volumes(cx) == (on_slab_volumes(d) if name == "D1" else in_plate_volumes(d))
    assert estimate_mesh3d(d, "c").tetrahedra > 0
    loops = [[outer] + holes for outer, holes, _ in triangulations]
    assert any(len(set(h)) < len(h) for cell in loops for h in cell[1:]), "no hole loop passes through a vertex twice"
    for outer, holes, triangles in triangulations:
        assert cell_problems(outer, holes, triangles) == []


def test_t1_the_smallest_written_document_meshes_with_its_region_volumes():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    import numpy as np
    from simcase import build_mesh3d
    d = H.pinched_hole_written()["D1"]
    mesh = build_mesh3d(d).mesh
    p = mesh.nodes[mesh.tets]                                     # metres
    vol = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    measured = {name: float(vol[mesh.regions == i].sum()) for i, name in enumerate(mesh.region_names)}
    expected = {k: float(v / MM ** 3) * 1e-9 for k, v in on_slab_volumes(d).items() if k != "p8"}     # p8 is void
    assert measured == pytest.approx(expected, rel=1e-12, abs=0)


def test_t2_apex_nearest_forms_with_its_exact_volumes(triangulations):
    """Triangles touching at a vertex that is the nearest bridge end (asserted inside the generator).
    155 of seeds 0-299 were refused on 5caf77fcc."""
    cells = 0
    for seed in APEX_SEEDS:
        d = H.apex_nearest(seed)
        del triangulations[:]
        try:
            cx = complex_of(d)
        except GeometryError as exc:
            pytest.fail(f"apex_nearest({seed}) raised: {exc}")
        assert volumes(cx) == on_slab_volumes(d), seed
        assert any(len(set(h)) < len(h) for _, holes, _ in triangulations for h in holes), seed
        for outer, holes, triangles in triangulations:
            assert cell_problems(outer, holes, triangles) == [], seed
        cells += len(triangulations)
    print(f"T2 apex_nearest: {len(APEX_SEEDS)} seeds, 0 refused, {cells} pinched cells exact")


def test_t3_lattice_touch_forms_and_every_pinched_cell_is_exact(triangulations):
    """Polygons touching on a lattice (126 of seeds 0-299 were refused on 5caf77fcc): 0 refused,
    the region volumes sum to the domain's exactly, every triangulation exact."""
    cells = repeated = 0
    for seed in LATTICE_SEEDS:
        d = H.lattice_touch(seed)
        del triangulations[:]
        try:
            cx = complex_of(d)
        except GeometryError as exc:
            pytest.fail(f"lattice_touch({seed}) raised: {exc}")
        assert sum(volumes(cx).values()) == mm3(250), seed
        for outer, holes, triangles in triangulations:
            assert cell_problems(outer, holes, triangles) == [], seed
            repeated += any(len(set(h)) < len(h) for h in holes)
        cells += len(triangulations)
    assert repeated >= len(LATTICE_SEEDS) // 20
    print(f"T3 lattice_touch: {len(LATTICE_SEEDS)} seeds, 0 refused, {cells} pinched cells exact "
          f"({repeated} with a hole loop through a vertex twice)")


def test_the_interior_angle_at_each_occurrence_of_a_repeated_hole_vertex():
    """A hole loop runs clockwise, so the cell is on the left of its edges, as for the outer loop:
    the same rule gives the angle of the cell at a hole's vertex. Two triangles that touch at T make
    one loop through T twice; a point is in the angle of exactly one of the two occurrences."""
    T = (0, 0)
    hole = [T, (-2, 0), (-1, 1), T, (0, -1), (-1, -1)]      # clockwise: the upper left triangle, then the lower
    assert engine._signed_area2(hole) < 0
    narrow, wide = (-3, -1), (5, 0)                          # between the two triangles on the left; on the right
    assert [engine._in_wedge(hole, i, narrow) for i in (0, 3)] == [True, False]
    assert [engine._in_wedge(hole, i, wide) for i in (0, 3)] == [False, True]
