# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The builder's check (/api/model3d/check) of a 3d component holding extrudes.

A 3d component takes extrudes of a rect, trapezoid or polygon profile in the region complex. The
check's feature coverage read every feature that is not a box as slab layers, so such a component
answered 500 (``KeyError: 'z0'`` in ``_boxes``). These checks were fixed before the fix:

- E1, the builder's W5 document with a rect extrude (``model3d_builder_browser.mjs``, row S3
  extrude): the check answers it with the coverage of both features.
- E2, each profile's volume inside the domain is exact (rationals, then the component's unit): with
  nothing covering it, it equals the volume the complex gives the feature's own cells, also where the
  profile reaches outside the domain.
- E3, "covered by" lists a later feature only where the two shapes share volume: a box in the notch
  of an L-shaped polygon (their bounding boxes overlap, the shapes only touch) covers nothing; two
  interlocking L shapes neither.
- E4, every feature type a 3d component may be written with, and every profile an extrude may be
  written with, has a sample here; for each, alone and beside a box in both orders, the check answers
  (200, ``ok`` true or a refusal), never an exception. A feature type added to the contract without a
  sample fails this test.
"""
from fractions import Fraction

import pytest

from simcase import GeometryError, display_complex3d, parse_geometry
from simcase import geometry_document

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def doc3d(features, *, domain=(0, 10, 0, 10, 0, 5)):
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    return {"openphysics": "0.3", "materials": {"m": {}, "air": {}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "um", "domain": dict(zip(keys, domain)),
                "background": {"material": "air"}, "features": features}}}}


def check(client, doc):
    reply = client.post("/api/model3d/check", json={"doc": doc, "component": "c"})
    assert reply.status_code == 200 and reply.headers["cache-control"] == "no-store"
    return reply.json()


def box(name, lo, hi):
    return {"name": name, "type": "box", "xmin": lo[0], "xmax": hi[0], "ymin": lo[1], "ymax": hi[1],
            "zmin": lo[2], "zmax": hi[2], "material": "m"}


def extrude(name, profile, z=(0, 1)):
    return {"name": name, "type": "extrude", "zmin": z[0], "zmax": z[1], "material": "m", "profile": profile}


def owned_by_complex(doc, index):
    """The exact volume (um^3) the complex gives feature ``index``'s own cells."""
    cx = display_complex3d(parse_geometry(doc), "c")
    pm3 = Fraction(10 ** 6) ** 3
    return float(sum(Fraction(c.volume) for c in cx.cells if c.feature_index == index) / pm3)


RECT = {"type": "rect", "x": 0, "y": 0, "w": 1, "h": 1}
TRAPEZOID = {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "h": 2, "w_top": 2}        # area (4 + 2) / 2 * 2 = 6
L_SHAPE = {"type": "polygon", "points": [[1, 1], [5, 1], [5, 3], [3, 3], [3, 5], [1, 5]]}   # area 8 + 4 = 12


# ---- E1 -----------------------------------------------------------------------------------------

def test_e1_the_builder_w5_rect_extrude_is_checked(client):
    view = check(client, doc3d([box("b0", (0, 0, 0), (1, 1, 1)), extrude("e", RECT)]))
    assert view["ok"] is True
    b0, e = view["features"]
    assert (b0["type"], b0["volume"], b0["owned"], b0["coverage"], b0["covered_by"], b0["text"]) == (
        "box", 1.0, 0.0, "none", [1], "covered by 2 (e); adds no region")
    assert (e["type"], e["volume"], e["owned"], e["coverage"], e["covered_by"], e["text"]) == (
        "extrude", 1.0, 1.0, "full", [], "")


# ---- E2 -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("profile, z, volume", [
    (RECT, (0, 1), 1.0),
    (TRAPEZOID, (0, 1), 6.0),
    (L_SHAPE, (0, 2), 24.0),
    ({"type": "rect", "x": -2, "y": 8, "w": 4, "h": 4}, (4, 7), 2 * 2 * 1.0),        # x and y and z clipped
    ({"type": "trapezoid", "cx": 0, "y": 0, "w": 6, "h": 3, "w_top": 2}, (0, 1), 6.0),  # the half at x >= 0
    ({"type": "polygon", "points": [[-3, -3], [3, -3], [3, 3]]}, (0, 1), 4.5),            # one quarter inside
], ids=["rect", "trapezoid", "concave polygon", "rect clipped", "trapezoid clipped", "triangle clipped"])
def test_e2_an_extrude_volume_inside_the_domain_is_exact(client, profile, z, volume):
    doc = doc3d([extrude("e", profile, z)])
    (e,) = check(client, doc)["features"]
    assert e["volume"] == volume and e["owned"] == owned_by_complex(doc, 0) == volume
    assert (e["coverage"], e["covered_by"], e["text"]) == ("full", [], "")


def test_e2_an_extrude_partly_taken_by_a_later_box(client):
    doc = doc3d([extrude("e", L_SHAPE, (0, 2)), box("b", (1, 1, 0), (2, 2, 1))])
    e, b = check(client, doc)["features"]
    assert (e["volume"], e["owned"], e["coverage"], e["covered_by"], e["text"]) == (
        24.0, 23.0, "partial", [1], "covered in part by 2 (b)")
    assert b["coverage"] == "full"


# ---- E3 -----------------------------------------------------------------------------------------

def test_e3_a_box_in_the_notch_of_an_l_shape_does_not_cover_it(client):
    # the box (3..5, 3..5) fills the L's notch: their bounding boxes overlap, the shapes only touch
    doc = doc3d([extrude("e", L_SHAPE, (0, 2)), box("b", (3, 3, 0), (5, 5, 2))])
    e, b = check(client, doc)["features"]
    assert (e["coverage"], e["covered_by"], e["owned"]) == ("full", [], 24.0)
    doc = doc3d([box("b", (3, 3, 0), (5, 5, 2)), extrude("e", L_SHAPE, (0, 2))])
    b, e = check(client, doc)["features"]
    assert (b["coverage"], b["covered_by"], b["owned"]) == ("full", [], 8.0)


def test_e3_two_interlocking_l_shapes_do_not_cover_each_other(client):
    other = {"type": "polygon", "points": [[5, 3], [7, 3], [7, 7], [3, 7], [3, 5], [5, 5]]}   # fills the notch's corner
    doc = doc3d([extrude("a", L_SHAPE, (0, 2)), extrude("b", other, (0, 2))])
    a, b = check(client, doc)["features"]
    assert (a["coverage"], a["covered_by"]) == ("full", [])
    assert b["owned"] == owned_by_complex(doc, 1) == b["volume"]
    # moved one unit down-left, b takes part of a
    moved = {"type": "polygon", "points": [[4, 2], [6, 2], [6, 6], [2, 6], [2, 4], [4, 4]]}
    doc = doc3d([extrude("a", L_SHAPE, (0, 2)), extrude("b", moved, (0, 2))])
    a, b = check(client, doc)["features"]
    assert (a["coverage"], a["covered_by"]) == ("partial", [1])
    assert a["owned"] == owned_by_complex(doc, 0) == 24.0 - 2.0 * 2


# ---- E4 -----------------------------------------------------------------------------------------

#: one sample per feature type a 3d component may be written with
SAMPLES_3D = {
    "box": box("s", (2, 2, 1), (4, 4, 2)),
    "cylinder": {"name": "s", "type": "cylinder", "axis": "z", "cx": 5, "cy": 5, "r": 1, "zmin": 0, "zmax": 5,
                 "material": "m"},
    "sphere": {"name": "s", "type": "sphere", "cx": 5, "cy": 5, "cz": 2, "r": 1, "material": "m"},
    "extrude": extrude("s", RECT),
    "layers": {"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "a", "thickness": 1, "material": "m"},
                                                                   {"name": "b", "thickness": 2, "material": "air"}]},
}
#: one sample per profile an extrude may be written with
SAMPLES_PROFILE = {
    "rect": RECT,
    "trapezoid": TRAPEZOID,
    "polygon": L_SHAPE,
    "circle": {"type": "circle", "cx": 5, "cy": 5, "r": 1},
}


def test_e4_every_feature_type_and_profile_has_a_sample():
    assert set(SAMPLES_3D) == set(geometry_document._FIELDS_3D)
    profiles = set()
    try:
        parse_geometry(doc3d([extrude("s", {"type": "no such profile"})]))
    except GeometryError as exc:      # the parser's own list: "expected one inline rect, circle, polygon or trapezoid"
        profiles = {w.strip(" ,") for w in str(exc).split("inline", 1)[1].replace(" or ", ", ").split(",")}
    assert profiles and set(SAMPLES_PROFILE) == profiles


def _cases():
    out = []
    for kind, sample in SAMPLES_3D.items():
        out.append((kind, sample))
    for kind, profile in SAMPLES_PROFILE.items():
        out.append((f"extrude {kind}", extrude("s", profile)))
    return out


@pytest.mark.parametrize("label, feature", _cases(), ids=[c[0] for c in _cases()])
@pytest.mark.parametrize("beside", ["alone", "after a box", "before a box"])
def test_e4_the_check_answers_every_feature_type(client, label, feature, beside):
    other = box("o", (1, 1, 0), (6, 6, 3))
    features = {"alone": [feature], "after a box": [other, feature], "before a box": [feature, other]}[beside]
    view = check(client, doc3d(features))
    if view["ok"]:
        assert [f["id"] for f in view["features"]] == [f["name"] for f in features]
    else:
        assert view["code"] and view["refused"]


# ---- E5: the drawn faces and the section of sloped and non-rectilinear faces --------------------

def _array(view, key, dtype, width):
    import base64
    import numpy as np
    return np.frombuffer(base64.b64decode(view[key]), dtype=dtype).reshape(-1, width).astype(np.float64)


@pytest.mark.parametrize("profile", [TRAPEZOID, L_SHAPE, {"type": "polygon", "points": [[-3, -3], [3, -3], [3, 3]]}],
                         ids=["trapezoid", "concave polygon", "triangle clipped"])
def test_e5_every_face_is_drawn_with_its_area(client, profile):
    import numpy as np
    view = client.post("/api/model3d/display", json={"doc": doc3d([extrude("e", profile, (1, 3))]),
                                                     "component": "c"}).json()
    assert view["ok"] is True
    pos, tri = _array(view, "positions", "<f4", 3), _array(view, "indices", "<u4", 3).astype(int)
    unit = view["metres_per_unit"]
    for f in view["faces"]:
        t = tri[f["first_triangle"]:f["first_triangle"] + f["triangle_count"]]
        a, b, c = pos[t[:, 0]], pos[t[:, 1]], pos[t[:, 2]]
        drawn = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / unit ** 2
        assert drawn == pytest.approx(f["area"], rel=1e-5), f
        if f["axis"] is None:              # a sloped side: vertical, no single coordinate
            assert f["at"] is None and np.ptp(pos[t.ravel(), 2]) > 0
    assert sum(f["axis"] is None for f in view["faces"]) == {"trapezoid": 2, "concave polygon": 0,
                                                             "triangle clipped": 1}[
        "trapezoid" if profile is TRAPEZOID else "concave polygon" if profile is L_SHAPE else "triangle clipped"]


@pytest.mark.parametrize("axis, at, ends", [
    ("z", 2, [((3, 2, 2), (7, 2, 2)), ((7, 2, 2), (6, 4, 2)), ((6, 4, 2), (4, 4, 2)), ((4, 4, 2), (3, 2, 2))]),
    ("x", 3.5, [((3.5, 3, 1), (3.5, 3, 3)), ((3.5, 2, 1), (3.5, 3, 1)), ((3.5, 2, 3), (3.5, 3, 3))]),
    ("y", 3, [((3.5, 3, 1), (6.5, 3, 1)), ((3.5, 3, 3), (6.5, 3, 3)), ((3.5, 3, 1), (3.5, 3, 3)),
              ((6.5, 3, 1), (6.5, 3, 3))]),
], ids=["z through the sloped sides", "x through one sloped side", "y across"])
def test_e5_the_section_cuts_a_trapezoid_extrude_exactly(client, axis, at, ends):
    # the trapezoid's corners (3, 2), (7, 2), (6, 4), (4, 4) um, z 1..3; segments are metres from the domain centre
    import numpy as np
    doc = doc3d([extrude("e", TRAPEZOID, (1, 3))])
    view = client.post("/api/model3d/section", json={"doc": doc, "component": "c", "axis": axis, "at": at}).json()
    assert view["ok"] is True and view["regions"] == ["background", "e"]
    um = _array(view, "segments", "<f4", 6).reshape(-1, 2, 3) * 1e6 + np.array([5, 5, 2.5])
    assert np.allclose(um[:, :, "xyz".index(axis)], at, atol=1e-5)
    got = {tuple(sorted(tuple(float(x) for x in np.round(p, 5)) for p in s)) for s in um}
    for e0, e1 in ends:
        assert tuple(sorted((tuple(map(float, e0)), tuple(map(float, e1))))) in got, sorted(got)


# ---- E6: a section lists a face only where the plane shares a segment of positive length with it --

TRIANGLE_CLIPPED = {"type": "polygon", "points": [[-3, -3], [3, -3], [3, 3]]}
NINE = {        # the documents of E1-E3, as features
    "rect after a box": [box("b0", (0, 0, 0), (1, 1, 1)), extrude("e", RECT)],
    "trapezoid": [extrude("e", TRAPEZOID)],
    "L": [extrude("e", L_SHAPE, (0, 2))],
    "rect clipped": [extrude("e", {"type": "rect", "x": -2, "y": 8, "w": 4, "h": 4}, (4, 7))],
    "trapezoid clipped": [extrude("e", {"type": "trapezoid", "cx": 0, "y": 0, "w": 6, "h": 3, "w_top": 2})],
    "triangle clipped": [extrude("e", TRIANGLE_CLIPPED)],
    "L and a box": [extrude("e", L_SHAPE, (0, 2)), box("b", (1, 1, 0), (2, 2, 1))],
    "L and a notch box": [extrude("e", L_SHAPE, (0, 2)), box("b", (3, 3, 0), (5, 5, 2))],
    "notch box and L": [box("b", (3, 3, 0), (5, 5, 2)), extrude("e", L_SHAPE, (0, 2))],
}


def _shares_a_segment(face, a, at) -> bool:
    """Oracle, exact: whether the plane coordinate[a] == at meets the face (closed, holes excluded) in a
    segment of positive length. A face lying in the plane is not cut (the section skips it).

    A sloped face is taken as the code takes it: one vertical quad of four points (its x-y line times
    its z range). That model is the engine's for a sloped extrude side; the assertion below fails if a
    sloped face ever has another shape, so the assumption cannot break silently."""
    pts = [tuple(Fraction(c) for c in p) for loop in face.loops for p in loop]
    if face.axis == a:
        return False
    if face.axis not in (0, 1, 2):              # a vertical quad: its x-y line and its z range
        assert len(face.loops) == 1 and len(pts) == 4, (face.index, face.loops)
        z = [p[2] for p in pts]
        xy = sorted({(p[0], p[1]) for p in pts})
        if a == 2:
            return min(z) <= at <= max(z)
        lo, hi = sorted((xy[0][a], xy[-1][a]))
        return lo <= at <= hi
    other = next(i for i in range(3) if i not in (a, face.axis))
    edges = [((Fraction(p[a]), Fraction(p[other])), (Fraction(q[a]), Fraction(q[other])))
             for loop in face.loops for p, q in zip(loop, loop[1:] + loop[:1])]
    params = set()
    for (pa, po), (qa, qo) in edges:
        if pa == qa == at:
            params |= {po, qo}
        elif min(pa, qa) <= at <= max(pa, qa) and pa != qa:
            params.add(po + (qo - po) * (at - pa) / (qa - pa))
    params = sorted(params)

    def inside_or_on(s):
        on = any(min(pa, qa) <= at <= max(pa, qa) and min(po, qo) <= s <= max(po, qo)
                 and (qa - pa) * (s - po) == (qo - po) * (at - pa) for (pa, po), (qa, qo) in edges)
        crossings = sum(1 for (pa, po), (qa, qo) in edges if (po > s) != (qo > s)
                        and at < pa + (qa - pa) * (s - po) / (qo - po))
        return on or crossings % 2 == 1
    return any(inside_or_on((s0 + s1) / 2) for s0, s1 in zip(params, params[1:]))


def _section(client, doc, axis, at):
    import numpy as np
    view = client.post("/api/model3d/section", json={"doc": doc, "component": "c", "axis": axis, "at": at}).json()
    assert view["ok"] is True, view
    seg = _array(view, "segments", "<f4", 6).reshape(-1, 2, 3)
    return view, np.linalg.norm(seg[:, 1] - seg[:, 0], axis=1)


def test_e6_a_plane_touching_an_apex_lists_no_point_faces(client):
    # y = 3 meets the clipped triangle only along its apex edge x = 3, y = 3, z 0..1: e.e2 (5) and the
    # sloped side e.e3 (11) share that edge; e.bottom (1) and e.top (2) meet the plane at one point
    view, length = _section(client, doc3d([extrude("e", TRIANGLE_CLIPPED)]), "y", 3)
    assert view["faces"] == [0, 3, 4, 5, 6, 11]
    assert (length > 0).all()


def test_e6_the_minimal_apex_case(client):
    # a triangle extrude whose apex (5, 4) touches the plane y = 4: the two sloped sides share the
    # vertical edge x = 5, y = 4, z 1..3 with it; the top and bottom faces meet it at one point each
    doc = doc3d([extrude("e", {"type": "polygon", "points": [[3, 2], [7, 2], [5, 4]]}, (1, 3))])
    cx = display_complex3d(parse_geometry(doc), "c")
    view, length = _section(client, doc, "y", 4)
    assert (length > 0).all()
    want = [f.index for f in cx.faces if _shares_a_segment(f, 1, Fraction(4_000_000))]
    assert view["faces"] == want
    assert sum(cx.faces[i].axis not in (0, 1, 2) for i in want) == 2


def _planes(seed=7, count=36):
    """Seeded planes through vertices and edges of the nine documents' complexes (integer pm only)."""
    import random
    rng = random.Random(seed)
    out = []
    names = sorted(NINE)
    while len(out) < count:
        name = rng.choice(names)
        doc = doc3d(NINE[name])
        cx = display_complex3d(parse_geometry(doc), "c")
        a = rng.randrange(3)
        coords = sorted({Fraction(p[a]) for f in cx.faces for loop in f.loops for p in loop})
        if rng.random() < 0.6:
            at = rng.choice(coords)                                 # through a vertex
        else:
            k = rng.randrange(len(coords) - 1)
            at = (coords[k] + coords[k + 1]) / 2                    # between two vertex levels
        if at.denominator != 1 or not cx.domain["xyz"[a] + "min"] <= at <= cx.domain["xyz"[a] + "max"]:
            continue
        out.append((name, "xyz"[a], int(at)))
    return out


@pytest.mark.parametrize("name, axis, at_pm", _planes() + [(n, ax, at) for n in sorted(NINE)
                                                            for ax, at in (("z", 2_000_000), ("x", 3_500_000),
                                                                           ("y", 3_000_000))])
def test_e6_every_section_segment_has_length_and_faces_follow_the_positive_length_rule(client, name, axis, at_pm):
    doc = doc3d(NINE[name])
    cx = display_complex3d(parse_geometry(doc), "c")
    a = "xyz".index(axis)
    view, length = _section(client, doc, axis, at_pm / 10 ** 6)
    assert (length > 0).all(), (name, axis, at_pm, length.tolist())
    want = [f.index for f in cx.faces if _shares_a_segment(f, a, Fraction(at_pm))]
    assert view["faces"] == want, (name, axis, at_pm)


# ---- E7: "covered by" counts only volume shared inside the domain ----------------------------------

def test_e7_a_later_feature_that_overlaps_only_outside_the_domain_does_not_cover(client):
    # a reaches outside the domain at x < 0; b's arm x -4..-1 overlaps a there only, and its other arm
    # (y 6..8) keeps volume inside the domain: b takes nothing of a inside the domain
    a = box("a", (-5, 0, 0), (2, 2, 1))
    b = extrude("b", {"type": "polygon", "points": [[-4, 0], [-1, 0], [-1, 6], [5, 6], [5, 8], [-4, 8]]})
    view = check(client, doc3d([a, b]))
    fa, fb = view["features"]
    assert fb["owned"] > 0
    assert (fa["coverage"], fa["covered_by"], fa["text"], fa["volume"], fa["owned"]) == ("full", [], "", 4.0, 4.0)


# ---- E8: the clockwise polygon, a later feature that owns nothing, no degenerate triangle -------------

def test_e8_a_clockwise_polygon_answers_as_its_counter_clockwise_twin(client):
    clockwise = {"type": "polygon", "points": list(reversed(L_SHAPE["points"]))}
    (e,) = check(client, doc3d([extrude("e", clockwise, (0, 2))]))["features"]
    assert (e["volume"], e["owned"], e["coverage"]) == (24.0, 24.0, "full")
    view = client.post("/api/model3d/display", json={"doc": doc3d([extrude("e", clockwise, (0, 2))]), "component": "c"}).json()
    assert view["ok"] is True


def test_e8_a_later_extrude_that_owns_nothing_does_not_cover(client):
    # b lies inside the L and is itself covered whole by c: the L is covered by c, not by b
    inner = extrude("b", {"type": "polygon", "points": [[1, 1], [2, 1], [2, 2], [1, 2]]}, (0, 2))
    doc = doc3d([extrude("a", L_SHAPE, (0, 2)), inner, box("c", (1, 1, 0), (2, 2, 2))])
    a, b, c = check(client, doc)["features"]
    assert (b["owned"], b["coverage"], b["covered_by"]) == (0.0, "none", [2])
    assert (a["coverage"], a["covered_by"], a["text"]) == ("partial", [2], "covered in part by 3 (c)")


def test_e8_no_drawn_triangle_repeats_a_vertex(client):
    # the triangle's top and bottom faces are cut into strips; the last strip ends in the apex (5, 4)
    profile = {"type": "polygon", "points": [[3, 2], [7, 2], [5, 4]]}
    import numpy as np
    view = client.post("/api/model3d/display", json={"doc": doc3d([extrude("e", profile, (1, 3))]), "component": "c"}).json()
    tri = _array(view, "indices", "<u4", 3).astype(int)
    pos = _array(view, "positions", "<f4", 3)
    assert all(len(set(t)) == 3 for t in tri.tolist())
    area = 0.5 * np.linalg.norm(np.cross(pos[tri[:, 1]] - pos[tri[:, 0]], pos[tri[:, 2]] - pos[tri[:, 0]]), axis=1)
    assert (area > 0).all()


def test_e8_a_face_whose_edges_run_along_its_axes_is_drawn_as_before(client):
    # documents without a sloped edge keep main's triangles: two per rectangle of _rectangles (the card,
    # and an L whose faces all run along the axes)
    import json
    import simcase
    from simcase.studio.model3d_api import _rectangles
    card = json.loads((__import__("pathlib").Path(simcase.__file__).parent / "studio" / "static" /
                       "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    for doc in (card, doc3d([extrude("e", L_SHAPE, (0, 2)), box("b", (1, 1, 0), (2, 2, 1))])):
        view = client.post("/api/model3d/display", json={"doc": doc}).json()
        cx = display_complex3d(parse_geometry(doc), view["component"])
        assert [f["triangle_count"] for f in view["faces"]] == [2 * len(_rectangles(f)) for f in cx.faces]
