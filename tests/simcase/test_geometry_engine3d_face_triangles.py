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

Five seeds per layout run in the pull-request tier, all of them with OPENPHYSICS_GEOMETRY3D_FULL=1.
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
