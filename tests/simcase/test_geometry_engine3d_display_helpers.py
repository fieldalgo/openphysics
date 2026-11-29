# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.face_triangles3d`` and ``simcase.cell_features3d``: exact display helpers of the 3D complex.

On the documents of ``model3d_extrude_fixtures`` (rect, trapezoid and polygon extrudes, beside layers,
later wins with a void, 20 seeded sets of slice 2's generator) and two box documents (a box with a hole
through it; card-like slab layers). Everything is exact (``fractions.Fraction``); nothing is meshed.

- ``face_triangles3d``: every corner is a vertex of the face's own loops and lies on the face's exact
  plane; the triangles' signed areas in the face's plane have one sign and sum exactly to the face's
  exact area (a sloped side: by its exact squared area); every centroid is strictly inside the face.
- ``cell_features3d``: per feature, the volume of the cells that list it equals the volume of the
  feature's prism clipped to the domain, computed here from the document (polygon clipped to the
  domain rectangle times the z overlap); the largest index listed is the cell's owner; an empty tuple
  is a background cell.
"""
from fractions import Fraction

import pytest

import model3d_extrude_fixtures as X
import simcase
from model3d_fixtures import doc, e1
from simcase import GeometryError, cell_features3d, display_complex3d, face_triangles3d, parse_geometry
from simcase.geometry_engine3d import SLOPED

MM = 10 ** 9                                    # pm per mm


def box(name, lo, hi, material="m"):
    return {"name": name, "type": "box", "xmin": lo[0], "xmax": hi[0], "ymin": lo[1], "ymax": hi[1],
            "zmin": lo[2], "zmax": hi[2], "material": material}


def frame():
    """A box with a void box through it: horizontal faces with a hole, all edges axis-aligned."""
    return doc([box("plate", (1, 1, 0), (9, 9, 1)), box("hole", (4, 4, 0), (6, 6, 1), None)])


DOCUMENTS = list(X.taken_documents()) + [("frame", frame()), ("E1 slab layers", e1())]
IDS = [label for label, _ in DOCUMENTS]


def complex_of(d):
    return display_complex3d(parse_geometry(d), "c")


def chart(face):
    return (0, 2) if face.axis == SLOPED else tuple(i for i in range(3) if i != face.axis)


def on_plane(face, p) -> bool:
    if face.axis == SLOPED:
        nx, ny, d = face.plane
        return nx * p[0] + ny * p[1] == d
    return p[face.axis] == face.coord


def strictly_inside(face, p) -> bool:
    ua, va = chart(face)
    u, v = Fraction(p[ua]), Fraction(p[va])
    inside = False
    for loop in face.loops:
        for a, b in zip(loop, loop[1:] + loop[:1]):
            au, av, bu, bv = (Fraction(a[ua]), Fraction(a[va]), Fraction(b[ua]), Fraction(b[va]))
            if min(au, bu) <= u <= max(au, bu) and min(av, bv) <= v <= max(av, bv) and \
                    (bu - au) * (v - av) == (bv - av) * (u - au):
                return False                                    # on the boundary
            if (av > v) != (bv > v) and u < au + (v - av) * (bu - au) / (bv - av):
                inside = not inside
    return inside


def chart_area2(face, loops) -> Fraction:
    """Twice the area of loops (outer minus holes) in the face's chart, exact."""
    ua, va = chart(face)
    twice = [abs(sum(Fraction(p[ua]) * q[va] - Fraction(q[ua]) * p[va] for p, q in zip(lp, lp[1:] + lp[:1])))
             for lp in loops]
    return twice[0] - sum(twice[1:])


def test_the_helpers_are_public():
    assert {"face_triangles3d", "cell_features3d"} <= set(simcase.__all__)
    assert simcase.face_triangles3d is face_triangles3d and simcase.cell_features3d is cell_features3d


@pytest.mark.parametrize("label,d", DOCUMENTS, ids=IDS)
def test_face_triangles_are_exact_and_on_the_faces_own_vertices(label, d):
    cx = complex_of(d)
    for face in cx.faces:
        triangles = face_triangles3d(cx, face.index)
        assert triangles == face_triangles3d(cx, face.index)            # the same for the same complex
        corners = {tuple(p) for loop in face.loops for p in loop}
        ua, va = chart(face)
        signs, total = set(), Fraction(0)
        for t in triangles:
            assert len(t) == 3 and all(isinstance(p, tuple) and len(p) == 3 for p in t)
            assert all(type(c) in (int, Fraction) for p in t for c in p)
            assert all(p in corners for p in t), (label, face.index)
            assert all(on_plane(face, p) for p in t)
            (a, b, c) = t
            area2 = (Fraction(b[ua]) - a[ua]) * (Fraction(c[va]) - a[va]) - (Fraction(b[va]) - a[va]) * (Fraction(c[ua]) - a[ua])
            assert area2 != 0
            signs.add(area2 > 0)
            total += abs(area2)
            assert strictly_inside(face, [sum(Fraction(p[i]) for p in t) / 3 for i in range(3)]), (label, face.index)
        assert len(signs) == 1
        assert total == chart_area2(face, face.loops), (label, face.index)   # they cover the face and do not overlap
        if face.axis == SLOPED:                 # in the chart (x, z) the area is |dx| dz; the face's is its length times dz
            (xa, ya, za), (xb, yb, _), (_, _, zb), _ = face.loops[0]
            squared = ((Fraction(xb) - xa) ** 2 + (Fraction(yb) - ya) ** 2) * (Fraction(zb) - za) ** 2
            assert float(face.area) ** 2 == pytest.approx(float(squared), rel=1e-14)
            assert (total / 2) ** 2 * ((Fraction(xb) - xa) ** 2 + (Fraction(yb) - ya) ** 2) == squared * (Fraction(xb) - xa) ** 2
        else:
            assert total / 2 == face.area


def test_face_triangles_of_a_face_with_a_hole_and_of_a_sloped_side():
    cx = complex_of(frame())
    ring = next(f for f in cx.faces if f.axis == 2 and len(f.loops) == 2)
    assert len(face_triangles3d(cx, ring.index)) == 8                  # 8 vertices, one hole: 8 triangles
    cx = complex_of(X.x2())
    side = next(f for f in cx.faces if f.provenance == frozenset({"pad.right"}))
    assert side.axis == SLOPED
    triangles = face_triangles3d(cx, side.index)               # the side from (7, 2) to (6, 5) mm, z 0 to 1
    assert len(triangles) == 2
    assert {p for t in triangles for p in t} == {(7 * MM, 2 * MM, 0), (6 * MM, 5 * MM, 0), (6 * MM, 5 * MM, MM),
                                                 (7 * MM, 2 * MM, MM)}
    with pytest.raises(IndexError, match="face 99: the complex of 'c' has faces 0 to 11"):
        face_triangles3d(cx, 99)
    with pytest.raises(IndexError):
        face_triangles3d(cx, -1)


# ---- cell_features3d -----------------------------------------------------------------------------

def _clip(poly, axis, bound, keep_below):
    """Sutherland-Hodgman: poly clipped to coordinate[axis] <= bound (or >=), exact."""
    out = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        inside_p = p[axis] <= bound if keep_below else p[axis] >= bound
        inside_q = q[axis] <= bound if keep_below else q[axis] >= bound
        if inside_p:
            out.append(p)
        if inside_p != inside_q:
            w = (bound - p[axis]) / (q[axis] - p[axis])
            out.append(tuple(p[i] + (q[i] - p[i]) * w for i in range(2)))
    return out


def _area(poly) -> Fraction:
    return abs(sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(poly, poly[1:] + poly[:1]))) / 2 if poly else Fraction(0)


def prism_volumes(d) -> list:
    """Per feature, the exact volume (mm^3) of its body inside the domain, from the document's numbers."""
    comp = d["geometry"]["components"]["c"]
    dom = {k: Fraction(str(v)) for k, v in comp["domain"].items()}
    q = lambda v: Fraction(str(v))  # noqa: E731

    def volume(poly, z0, z1):
        for axis, lo, hi in ((0, dom["xmin"], dom["xmax"]), (1, dom["ymin"], dom["ymax"])):
            poly = _clip(_clip(poly, axis, hi, True), axis, lo, False) if poly else poly
        return _area(poly) * max(Fraction(0), min(z1, dom["zmax"]) - max(z0, dom["zmin"]))
    out = []
    for f in comp["features"]:
        if f["type"] == "layers":
            rect = [(dom["xmin"], dom["ymin"]), (dom["xmax"], dom["ymin"]), (dom["xmax"], dom["ymax"]), (dom["xmin"], dom["ymax"])]
            z, total = q(f["z0"]), Fraction(0)
            for lay in f["layers"]:
                total += volume(rect, z, z + q(lay["thickness"]))
                z += q(lay["thickness"])
            out.append(total)
            continue
        if f["type"] == "box":
            x0, x1, y0, y1 = (q(f[k]) for k in ("xmin", "xmax", "ymin", "ymax"))
            poly = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        else:
            p = f["profile"]
            if p["type"] == "rect":
                x, y, w, h = (q(p[k]) for k in ("x", "y", "w", "h"))
                poly = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
            elif p["type"] == "trapezoid":
                cx, y, w, h = (q(p[k]) for k in ("cx", "y", "w", "h"))
                wt = q(p.get("w_top", p["w"]))
                poly = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
            else:
                poly = [(q(x), q(y)) for x, y in p["points"]]
        out.append(volume(poly, q(f["zmin"]), q(f["zmax"])))
    return out


NUMERIC = [(label, d) for label, d in DOCUMENTS if label != "X6 parameters"]


@pytest.mark.parametrize("label,d", NUMERIC, ids=[label for label, _ in NUMERIC])
def test_cell_features_give_each_features_exact_volume_and_the_owner(label, d):
    cx = complex_of(d)
    held = cell_features3d(cx)
    assert len(held) == len(cx.cells)
    count = len(d["geometry"]["components"]["c"]["features"])
    volumes = [Fraction(0)] * count
    for cell, listed in zip(cx.cells, held):
        assert isinstance(listed, tuple) and all(type(i) is int and 0 <= i < count for i in listed)
        assert list(listed) == sorted(set(listed))
        assert (max(listed) if listed else -1) == cell.feature_index, (label, cell.index)     # later wins
        assert (listed == ()) == (cell.feature == "background")
        for i in listed:
            volumes[i] += cell.volume
    assert [v / MM ** 3 for v in volumes] == prism_volumes(d), label


def test_cell_features_of_later_wins_name_every_feature_over_a_cell():
    cx = complex_of(X.x5())                     # blk, tri, trap, hole (void)
    held = set(cell_features3d(cx))
    assert {(0,), (0, 1), (0, 1, 2), (0, 2, 3), (1,), (2,), ()} <= held
    hole = [c for c, listed in zip(cx.cells, cell_features3d(cx)) if 3 in listed]
    assert hole and all(c.void and c.feature == "hole" for c in hole)


def test_the_helpers_take_a_complex_and_an_integer_index_only():
    import numpy as np
    cx = complex_of(X.x2())
    assert face_triangles3d(cx, np.int64(3)) == face_triangles3d(cx, 3)        # any integer (operator.index)
    for bad in (None, "c", {"faces": []}, X.x2()):
        for fn, args in ((face_triangles3d, (bad, 0)), (cell_features3d, (bad,))):
            with pytest.raises(TypeError, match=rf"{fn.__name__} takes a Complex3D \(what display_complex3d or "
                                                 rf"evaluate3d returns\), not {type(bad).__name__}"):
                fn(*args)
    for bad, name in ((True, "a bool"), (1.0, "float"), ("1", "str"), (None, "NoneType")):
        with pytest.raises(TypeError, match=f"face is an integer index, not {name}"):
            face_triangles3d(cx, bad)
    with pytest.raises(IndexError, match="face 12: the complex of 'c' has faces 0 to 11"):
        face_triangles3d(cx, np.int64(12))


def test_a_complex_with_cylinders_or_spheres_is_refused_by_name():
    curved = display_complex3d(parse_geometry(X.x8()), "c")
    assert type(curved).__name__ == "CurvedComplex3D"
    for fn, args in ((face_triangles3d, (curved, 0)), (cell_features3d, (curved,))):
        with pytest.raises(GeometryError) as err:
            fn(*args)
        assert err.value.code == "E-CONTRACT" and err.value.path == "geometry.components.c"
        assert str(err.value) == (f"geometry.components.c: {fn.__name__} takes the complex of boxes, slab layers and "
                                  "extrudes; component 'c' holds cylinders or spheres, whose faces are curved "
                                  "(simcase.display_shapes3d draws them)")


# ---- footprint layers (stage 5, slice 5b) ----------------------------------------------------------

FOOTPRINT_SEEDS = tuple(range(20))


def footprint_documents():
    """Slice 5b's seeded sets: a stack with footprint layers (rect, trapezoid and polygon footprint
    features, maps, voids) among boxes and extrudes. That module needs meshloom's kernel."""
    try:
        import test_geometry_engine3d_footprint as slice5b
    except pytest.skip.Exception:
        pytest.skip("test_geometry_engine3d_footprint needs meshloom's kernel")
    return [slice5b.g1l_doc(seed)[0] for seed in FOOTPRINT_SEEDS]


def test_the_helpers_are_exact_on_footprint_layers():
    """A footprint layer is a stack of prisms of one feature (its background over the domain, then one
    per footprint feature). ``cell_features3d`` lists that feature once for every cell in the layer's
    slab, so its volume is the whole slab's inside the domain, whatever the map makes void; the
    owner rule and the triangles' exactness hold as for the other documents."""
    kinds, cells, faces = set(), 0, 0
    for d in footprint_documents():
        cx = complex_of(d)
        kinds |= {p.kind for p in cx.prisms}
        held = cell_features3d(cx)
        count = len(d["geometry"]["components"]["c"]["features"])
        volumes = [Fraction(0)] * count
        for cell, listed in zip(cx.cells, held):
            assert list(listed) == sorted(set(listed)) and all(type(i) is int and 0 <= i < count for i in listed)
            assert (max(listed) if listed else -1) == cell.feature_index
            assert (listed == ()) == (cell.feature == "background")
            for i in listed:
                volumes[i] += cell.volume
        assert [v / MM ** 3 for v in volumes] == prism_volumes(d)
        cells += len(held)
        for face in cx.faces:
            triangles = face_triangles3d(cx, face.index)
            corners = {tuple(p) for loop in face.loops for p in loop}
            ua, va = chart(face)
            total = Fraction(0)
            for a, b, c in triangles:
                assert {a, b, c} <= corners and all(on_plane(face, p) for p in (a, b, c))
                total += abs((Fraction(b[ua]) - a[ua]) * (Fraction(c[va]) - a[va])
                             - (Fraction(b[va]) - a[va]) * (Fraction(c[ua]) - a[ua]))
            assert total == chart_area2(face, face.loops)
        faces += len(cx.faces)
    assert "footprint" in kinds
    print(f"footprint layers: {len(FOOTPRINT_SEEDS)} documents, {cells} cells, {faces} faces, prism kinds {sorted(kinds)}")
