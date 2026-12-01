# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Faces with several holes: ``simcase.face_triangles3d`` and the engine's pinched cells.

The independent review of slice E1 (2026-11-29) found valid documents refused with "internal: a
pinched face of the complex has no triangulation": a face with two or more holes whose hole bridges
met at one vertex. Pre-registered gates (fixed before the fix):

- G2: the engine's own build. ``pinch()`` (a slab, two triangles sharing an apex, two more triangles)
  forms and meshes; of the seeded ``pinch_case`` sets (93 of seeds 0-399 were refused) 0 are refused,
  and each formed complex has the exact region volumes worked out from the document.
- G3: the review's layouts, its generators unchanged: a slab with n = 2, 3, 4, 5, 8, 12 random small
  sloped-sided extrudes (seeds 100-139) and a plate with n = 2, 3, 5, 8, 16 random void box holes
  (seeds 0-39): 0 raised, and every face exact by a check that does not use the engine's
  triangulation: every corner a loop vertex of the face on its exact plane; every triangle of
  positive area, its centroid strictly inside the face; the triangles pairwise disjoint; their areas
  summing to the face's (rationals).
- G4: written documents with a face that is not rectilinear and has 2, 3 and 8 holes, checked as G3.
- B2 (work, not seconds): the exact orientation tests ``face_triangles3d`` makes for the cap of one
  star polygon extrude of 64, 128, 256 and 512 points: at most 4.5 times more at each doubling, and
  at most 60 x 512^2 at 512; plates with 4, 16 and 64 holes are reported. The ear clipping never
  falls back to the dynamic programme on any document here.

The second review (2026-11-29) found the class not closed: 28 of its 4,120 documents were still
refused, each with a hole loop that passes through a vertex twice (two extrudes touching at that
vertex) beside another hole. Its four written documents, a family of my own that makes the shared
vertex the nearest bridge end (apex_nearest: 155 of 300 seeds refused) and a family of polygons
touching on a lattice (lattice_touch: 28 of 300 refused) are T1-T3 below, with an exact check of
every triangulation the build makes that uses none of the engine's code. What is claimed is what
these families measure, not that every pinched cell has a triangulation.

Five seeds per layout run in the pull-request tier, all of them with OPENPHYSICS_GEOMETRY3D_FULL=1
(40 per G3 layout, 400 pinch sets, 300 each of apex_nearest and lattice_touch).
"""
import itertools
import math
import os
from fractions import Fraction

import pytest

import model3d_holes_fixtures as H
from model3d_fixtures import doc
from simcase import GeometryError, display_complex3d, face_triangles3d, parse_geometry
from simcase import geometry_engine3d as engine
from simcase.geometry_engine3d import SLOPED

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
MM = 10 ** 9


def complex_of(d):
    return display_complex3d(parse_geometry(d), "c")


def chart(face):
    return (0, 2) if face.axis == SLOPED else tuple(i for i in range(3) if i != face.axis)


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


def face_problems(cx, face) -> list:
    """The review's exact face check, with the corners and the centroids: [] when the triangles are a
    triangulation of the face on its own vertices."""
    ua, va = chart(face)
    triangles = face_triangles3d(cx, face.index)
    corners = {tuple(p) for loop in face.loops for p in loop}
    loops = [[(p[ua], p[va]) for p in loop] for loop in face.loops]
    flat = [tuple((p[ua], p[va]) for p in t) for t in triangles]
    problems = []
    if any(not (isinstance(p, tuple) and all(type(c) in (int, Fraction) for c in p)) for t in triangles for p in t):
        problems.append("a point is not a tuple of ints and rationals")
    if any(tuple(p) not in corners for t in triangles for p in t):
        problems.append("a corner is not a loop vertex")
    if face.axis == SLOPED:
        nx, ny, d = face.plane
        off = any(nx * p[0] + ny * p[1] != d for t in triangles for p in t)
    else:
        off = any(p[face.axis] != face.coord for t in triangles for p in t)
    if off:
        problems.append("a corner is off the face's plane")

    def area2(lp):
        return sum(lp[i][0] * lp[(i + 1) % len(lp)][1] - lp[(i + 1) % len(lp)][0] * lp[i][1] for i in range(len(lp)))
    if sum(abs(H.orient(*t)) for t in flat) != abs(area2(loops[0])) - sum(abs(area2(lp)) for lp in loops[1:]):
        problems.append("the areas do not sum to the face's")
    if any(H.orient(*t) == 0 for t in flat):
        problems.append("a degenerate triangle")
    if len({H.orient(*t) > 0 for t in flat}) > 1:
        problems.append("mixed winding")
    if any(not strictly_inside(loops, [sum(Fraction(p[i]) for p in t) / 3 for i in range(2)]) for t in flat):
        problems.append("a centroid is not strictly inside the face")
    if len(flat) <= 400 and any(H.tri_overlap(flat[i], flat[j]) for i, j in itertools.combinations(range(len(flat)), 2)):
        problems.append("two triangles overlap")
    return problems


def check_document(d) -> tuple:
    """(faces, faces with two or more holes, the largest hole count) of a document whose every face is exact."""
    cx = complex_of(d)
    many = most = 0
    for face in cx.faces:
        assert face_problems(cx, face) == [], (face.index, len(face.loops) - 1)
        many += len(face.loops) > 2
        most = max(most, len(face.loops) - 1)
    return len(cx.faces), many, most


def rectilinear(face) -> bool:
    if face.axis == SLOPED:
        return False
    ua, va = chart(face)
    return all(p[ua] == q[ua] or p[va] == q[va] for loop in face.loops for p, q in zip(loop, loop[1:] + loop[:1]))


@pytest.fixture(autouse=True)
def no_fallback():
    """The ear clipping answers every face here itself: it never falls back to the dynamic programme."""
    before = engine._FACE_WORK["fallbacks"]
    yield
    assert engine._FACE_WORK["fallbacks"] == before


# ---- G4: written documents -------------------------------------------------------------------------

WRITTEN = {"2 holes (the review's two triangles)": (H.two_triangles, 2),
           "3 holes": (lambda: H.many_holes(3, 110), 3),
           "8 holes": (lambda: H.many_holes(8, 100), 8)}


@pytest.mark.parametrize("case", list(WRITTEN))
def test_g4_a_face_that_is_not_rectilinear_with_several_holes_is_triangulated_exactly(case):
    make, holes = WRITTEN[case]
    cx = complex_of(make())
    found = [f for f in cx.faces if not rectilinear(f) and len(f.loops) - 1 == holes]
    assert found, sorted({len(f.loops) - 1 for f in cx.faces})
    for face in cx.faces:
        assert face_problems(cx, face) == [], (case, face.index)
    for face in found:                      # n vertices and h holes give n + 2 h - 2 triangles
        n = sum(len(loop) for loop in face.loops)
        assert len(face_triangles3d(cx, face.index)) == n + 2 * holes - 2


# ---- G3: the review's layouts ----------------------------------------------------------------------

SLOPED_SEEDS = H.SLOPED_SEEDS if FULL else H.SLOPED_SEEDS[:5]
PLATE_SEEDS = H.PLATE_SEEDS if FULL else H.PLATE_SEEDS[:5]


@pytest.mark.parametrize("n", H.SLOPED_COUNTS)
def test_g3_a_slab_with_n_small_sloped_extrudes_raises_nothing_and_is_exact(n):
    faces = many = 0
    for seed in SLOPED_SEEDS:
        try:
            count, multi, _ = check_document(H.many_holes(n, seed))
        except GeometryError as exc:
            pytest.fail(f"many_holes({n}, {seed}) raised: {exc}")
        faces += count
        many += multi
    assert many >= len(SLOPED_SEEDS)                 # each document has faces with two or more holes
    print(f"G3 sloped n = {n}: {len(SLOPED_SEEDS)} seeds, {faces} faces ({many} with two or more holes), 0 raised")


@pytest.mark.parametrize("n", H.PLATE_COUNTS)
def test_g3_a_plate_with_n_void_box_holes_raises_nothing_and_is_exact(n):
    faces = many = 0
    for seed in PLATE_SEEDS:
        try:
            count, multi, most = check_document(H.plate(n, seed))
        except GeometryError as exc:
            pytest.fail(f"plate({n}, {seed}) raised: {exc}")
        assert most == n
        faces += count
        many += multi
    print(f"G3 plate n = {n}: {len(PLATE_SEEDS)} seeds, {faces} faces ({many} with two or more holes), 0 raised")


# ---- G2: the engine's own pinched cells --------------------------------------------------------------

def pinch_volumes(d) -> dict:
    """Exact region volumes (pm^3) of a pinch document: each triangle is 0.5 mm wide and 0.5 mm high
    over 1 mm; the slab keeps the rest of its 100 mm^3; the background the 150 mm^3 above."""
    names = [f["name"] for f in d["geometry"]["components"]["c"]["features"][1:]]
    eighth = MM ** 3 // 8
    return {**{n: eighth for n in names}, "ms": 100 * MM ** 3 - len(names) * eighth, "background": 150 * MM ** 3}


def test_g2_the_pinch_with_two_more_triangles_forms_with_its_exact_volumes():
    for extra in ((), ("t1",), ("t1", "t3"), ("t1", "t2", "t3", "t4", "t5")):
        d = H.pinch(extra)
        cx = complex_of(d)
        assert {r: cx.volume_of_region(r) for r in cx.region_names()} == pinch_volumes(d), extra
        check_document(d)


def test_g2_the_pinch_meshes():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    from simcase import build_mesh3d
    result = build_mesh3d(H.pinch())
    assert len(result.mesh.tets) > 0
    assert set(result.mesh.region_names) == {"ms", "t0", "t1", "t3", "p", "background"}


def test_an_internal_refusal_of_the_build_names_the_component(monkeypatch):
    """A refusal raised without a path inside the build (``_Builder.run``) leaves with the component's
    path, its words, its code and its class, so a page can place it. Forced here by making the
    triangulation fail, once with GeometryError and once with a subclass of it. (Refusals of the
    parser are not covered by this: some of them still carry no path.)"""
    class Narrower(GeometryError):
        pass
    from simcase import estimate_mesh3d
    for raised in (GeometryError, Narrower):
        def no_triangulation(outer, holes, raised=raised):
            raise raised("internal: a pinched face of the complex has no triangulation")
        monkeypatch.setattr(engine, "_triangulate", no_triangulation)
        for build in (lambda d: display_complex3d(parse_geometry(d), "c"), lambda d: estimate_mesh3d(d, "c")):
            with pytest.raises(GeometryError) as err:
                build(H.pinch())
            assert type(err.value) is raised
            assert str(err.value) == "internal: a pinched face of the complex has no triangulation"
            assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.c")
            assert [(d.code, d.path, d.message) for d in err.value.diagnostics] == [
                ("E-CONTRACT", "geometry.components.c", "internal: a pinched face of the complex has no triangulation")]

def test_an_internal_refusal_beside_a_cylinder_names_the_component(monkeypatch):
    """A component with a cylinder or sphere builds its prisms through the same builder: a refusal
    raised there without a path is placed at the component on that route too. Forced."""
    from simcase import display_shapes3d, estimate_mesh3d

    def refuse(*args, **kwargs):
        raise GeometryError("internal: forced for the test")
    d = doc([{"name": "b", "type": "box", "xmin": 1, "xmax": 4, "ymin": 1, "ymax": 4, "zmin": 0, "zmax": 1, "material": "mb"},
             {"name": "pin", "type": "cylinder", "axis": "z", "cx": 7, "cy": 7, "r": 1, "zmin": 0.5, "zmax": 2, "material": "mc"}])
    display_shapes3d(parse_geometry(d), "c")                     # forms when nothing is forced
    monkeypatch.setattr(engine, "_plan_vertices", refuse)
    for build in (lambda: display_shapes3d(parse_geometry(d), "c"), lambda: estimate_mesh3d(d, "c")):
        with pytest.raises(GeometryError) as err:
            build()
        assert type(err.value) is GeometryError and str(err.value) == "internal: forced for the test"
        assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.c")



@pytest.mark.parametrize("block, where, words", [
    ({"selections": {"s": {"region": "nothing_here"}}}, "selections.s",
     "selection 's': 'nothing_here' is not a selection, a region or a feature id"),
    ({"selections": {"s": {"region": {"feature": "zz"}}}}, "selections.s", "selection 's': no feature 'zz'"),
    ({"selections": {"s": {"region": {"any": ["s"]}}}}, "selections.s", "selection 's': selection 's' refers to itself"),
    ({"selections": {"s": {"region": {"material": "unobtainium"}}}}, "selections.s",
     "component 'c': selection 's' selects nothing"),
    ({"boundary_tags": [{"tag": "t", "select": {"boundary": {"feature": "zz"}}}]}, "boundary_tags[0].select",
     "boundary_tags 't': no feature 'zz'"),
])
def test_a_selection_refusal_of_the_build_carries_the_selections_own_path(block, where, words):
    """Review 2, finding 4: the component path is only for a refusal that has none. A selection or a
    boundary tag that the build cannot resolve is refused at its own place in the document, with the
    words it had."""
    d = H.pinch()
    d["geometry"]["components"]["c"].update(block)
    with pytest.raises(GeometryError) as err:
        display_complex3d(parse_geometry(d), "c")
    assert type(err.value) is GeometryError
    assert (str(err.value), err.value.code, err.value.path) == (words, "E-CONTRACT", f"geometry.components.c.{where}")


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


# ---- B2: the work is counted ---------------------------------------------------------------------------

def star(n):
    """One polygon extrude of n points on two circles (every other vertex reflex), on a 1 um grid."""
    pts = [[round(5 + (4 if i % 2 else 2.5) * math.cos(2 * math.pi * i / n), 3),
            round(5 + (4 if i % 2 else 2.5) * math.sin(2 * math.pi * i / n), 3)] for i in range(n)]
    return doc([H.ex("star", {"type": "polygon", "points": pts})], background=None)


def orientations(cx, face) -> int:
    before = engine._FACE_WORK["orientations"]
    face_triangles3d(cx, face.index)
    return engine._FACE_WORK["orientations"] - before


def test_b2_the_work_of_a_polygon_cap_grows_no_faster_than_quadratically():
    counts = {}
    for n in (64, 128, 256, 512):
        cx = complex_of(star(n))
        cap = next(f for f in cx.faces if f.provenance == frozenset({"star.top"}))
        assert sum(len(loop) for loop in cap.loops) == n
        counts[n] = orientations(cx, cap)
        assert face_problems(cx, cap) == [] if n <= 128 else len(face_triangles3d(cx, cap.index)) == n - 2
    ratios = [counts[2 * n] / counts[n] for n in (64, 128, 256)]
    print(f"B2 orientation tests: {counts}; ratios per doubling {[round(r, 2) for r in ratios]}; "
          f"count(512) / 512^2 = {counts[512] / 512 ** 2:.2f}")
    assert all(r <= 4.5 for r in ratios)
    assert counts[512] <= 60 * 512 ** 2


def test_b2_the_work_of_a_plate_with_many_holes_is_reported():
    counts = {}
    for side in (2, 4, 8):                           # 4, 16 and 64 square holes on a grid
        feats = [H.box("plate", 0, 10, 0, 10, 0, 1)]
        step = Fraction(10, side)
        for i in range(side):
            for j in range(side):
                x, y = float(step * i + step / 4), float(step * j + step / 4)
                feats.append(H.box(f"h{i}_{j}", x, x + float(step / 2), y, y + float(step / 2), 0, 1, None))
        cx = complex_of(doc(feats, background=None))
        top = max((f for f in cx.faces if f.axis == 2), key=lambda f: (len(f.loops), f.coord))
        assert len(top.loops) - 1 == side * side
        counts[side * side] = (sum(len(loop) for loop in top.loops), orientations(cx, top))
        assert len(face_triangles3d(cx, top.index)) == counts[side * side][0] + 2 * side * side - 2
    powers = [math.log(counts[b][1] / counts[a][1]) / math.log(counts[b][0] / counts[a][0]) for a, b in ((4, 16), (16, 64))]
    print(f"B2 plates: holes -> (vertices, orientation tests) {counts}; power in the vertex count {[round(p, 2) for p in powers]}")
    assert all(p <= 3.2 for p in powers)             # the stated worst case is cubic with many holes


# ---- a hole loop that passes through a vertex twice (the second review, 2026-11-29) ------------------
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
    check_document(d)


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
    assert measured == pytest.approx(expected, rel=1e-12)


def test_t2_apex_nearest_forms_with_its_exact_volumes(triangulations):
    """My own family: the repeated vertex is the nearest bridge end (asserted inside the generator).
    155 of its seeds 0-299 were refused before the fix."""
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
    """The second review's family (28 of its seeds 0-299 were refused before the fix): 0 refused,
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


# ---- the second review's notes 6 and 7: work with many holes, and the branches no document reaches ----

def test_b2_work_with_many_hidden_holes_grows_at_most_cubically():
    """Reported, with a gate fixed before measuring: on H.walls (every hole's nearest vertices hidden
    behind walls) the exact orientation tests grow by at most 9 at each doubling of the hole count,
    i.e. no faster than the cube of the vertex count. (Quadratic is promised only without holes.)"""
    counts = {}
    for h in (4, 8, 16, 32, 64):
        outer, holes = H.walls(h)
        before = engine._FACE_WORK["orientations"]
        triangles = engine._ear_triangulation(outer, holes)
        counts[len(outer) + sum(map(len, holes))] = engine._FACE_WORK["orientations"] - before
        if h <= 16:
            assert cell_problems(outer, holes, triangles) == []
        else:                                        # the pairwise overlap test is too slow here: orientation and area
            assert all(H.orient(*t) > 0 for t in triangles)
            assert sum(H.orient(*t) for t in triangles) == abs(engine._signed_area2(outer)) - \
                sum(abs(engine._signed_area2(hole)) for hole in holes)
    values = list(counts.values())
    ratios = [round(b / a, 2) for a, b in zip(values, values[1:])]
    print(f"B2 hidden holes: vertices -> orientation tests {counts}; ratios per doubling {ratios}")
    assert max(ratios) <= 9


def two_hole_face():
    cx = complex_of(H.two_triangles())
    return cx, next(f for f in cx.faces if len(f.loops) == 3)


@pytest.mark.parametrize("answer", ["none", "one triangle short", "a flipped triangle"])
def test_the_fallback_answers_a_face_the_ear_clipping_does_not(monkeypatch, answer):
    """Forced (no document here reaches it): when the ear clipping returns nothing, or triangles that
    fail face_triangles3d's own check, the dynamic programme answers the face, exactly, and the
    fallback is counted."""
    cx, face = two_hole_face()
    monkeypatch.setitem(engine._FACE_WORK, "fallbacks", engine._FACE_WORK["fallbacks"])     # restored for no_fallback
    real = engine._ear_triangulation

    def broken(outer, holes):
        triangles = real(outer, holes)
        return {"none": None, "one triangle short": triangles[:-1],
                "a flipped triangle": [triangles[0][::-1]] + triangles[1:]}[answer]
    monkeypatch.setattr(engine, "_ear_triangulation", broken)
    before = engine._FACE_WORK["fallbacks"]
    assert face_problems(cx, face) == []
    assert engine._FACE_WORK["fallbacks"] == before + 1


def test_a_face_without_any_triangulation_is_refused_by_name(monkeypatch):
    """Forced: when the ear clipping and the dynamic programme both fail, face_triangles3d refuses
    with the component, the face and its size, at the component's path."""
    cx, face = two_hole_face()
    monkeypatch.setitem(engine._FACE_WORK, "fallbacks", engine._FACE_WORK["fallbacks"])

    def no_triangulation(outer, holes):
        raise GeometryError("internal: a pinched face of the complex has no triangulation")
    monkeypatch.setattr(engine, "_ear_triangulation", lambda outer, holes: None)
    monkeypatch.setattr(engine, "_triangulate", no_triangulation)
    with pytest.raises(GeometryError) as err:
        face_triangles3d(cx, face.index)
    assert str(err.value) == (f"geometry.components.c: internal: no triangulation was found for face {face.index} "
                              "(10 vertices, 2 holes)")
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.c")


def test_the_ear_clipping_returns_none_when_a_hole_has_no_bridge():
    """The other exit of the ear clipping: a hole that sees no vertex of the boundary (here a hole
    outside its outer loop, which no face of a complex has) gives None, not triangles."""
    assert engine._ear_triangulation([(0, 0), (4, 0), (4, 4), (0, 4)], [[(10, 10), (10, 11), (11, 10)]]) is None
