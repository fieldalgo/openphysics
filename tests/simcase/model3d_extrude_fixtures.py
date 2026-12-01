# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents of the Studio 3D checks for ``extrude`` features (slice E1 of the Studio 3D builder).

Taken documents X1-X6 and X8 (mm, the domain of ``model3d_fixtures.doc``), the seeded sets X7 and the
refused documents R1-R7 of W5. ``g1p_case`` is a copy of stage 5 slice 2's G1-P generator in
``test_geometry_engine3d_extrude.py``, which skips as a whole module without meshloom's kernel; the
display needs no mesher, so its checks keep their own copy, and ``test_studio_model3d_extrude.py``
checks that the copy gives the same sets.
"""
import copy
import math
import random
from fractions import Fraction

from model3d_fixtures import doc

GRIDP = (4, 3, 2)                       # the G1-P domain [0, 4] x [0, 3] x [0, 2] mm
X7_SEEDS = tuple(range(20))

RECT = {"type": "rect", "x": 2, "y": 2, "w": 3, "h": 2}
TRAPEZOID = {"type": "trapezoid", "cx": 5, "y": 2, "w": 4, "w_top": 2, "h": 3}
TRIANGLE = {"type": "polygon", "points": [[1, 1], [6, 1], [3, 7]]}
CONCAVE = {"type": "polygon", "points": [[1, 1], [7, 1], [7, 6], [4, 3], [1, 6]],
           "edges": ["south", "east", "ne", "nw", "west"]}
SLABS = {"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "a", "thickness": 1, "material": "ma"},
                                                              {"name": "b", "thickness": 1.5, "material": "mb"}]}


def extrude(name, profile, z=(0, 1), material="m"):
    return {"name": name, "type": "extrude", "profile": copy.deepcopy(profile), "zmin": z[0], "zmax": z[1],
            "material": material}


def x1():
    """One rect extrude."""
    return doc([extrude("pad", RECT)])


def x2():
    """One trapezoid extrude: two sloped sides."""
    return doc([extrude("pad", TRAPEZOID)])


def x3():
    """One triangle extrude (polygon, parts e1..e3)."""
    return doc([extrude("pad", TRIANGLE)])


def x3b():
    """A concave polygon extrude with named edges."""
    return doc([extrude("pad", CONCAVE)])


def x4():
    """Two slab layers (z 0-1 and 1-2.5) and a trapezoid extrude across their interface (z 0.5-2)."""
    return doc([copy.deepcopy(SLABS), extrude("pad", TRAPEZOID, (0.5, 2), "mc")])


def x5():
    """Later wins: a box, a triangle extrude over part of it, a trapezoid over both and a void rect extrude
    (a hole) inside the trapezoid; the sloped edges cross, so some points are derived rationals."""
    box = {"name": "blk", "type": "box", "xmin": 1, "xmax": 6, "ymin": 1, "ymax": 4, "zmin": 0, "zmax": 2,
           "material": "m0"}
    return doc([box, extrude("tri", TRIANGLE, (0, 1.5), "m1"), extrude("trap", TRAPEZOID, (0.5, 2.5), "m2"),
                extrude("hole", {"type": "rect", "x": 4.5, "y": 3, "w": 1, "h": 1}, (1, 2), None)])


def x6():
    """A rect extrude written with parameters and expressions."""
    d = doc([extrude("pad", {"type": "rect", "x": "5 - w / 2", "y": 2, "w": "w", "h": 2}, (0, "t"))])
    d["geometry"]["parameters"] = {"w": {"value": "3 mm"}, "t": {"value": "1 mm"}}
    return d


def x8():
    """A rect extrude beside a cylinder through the slab (a general component: the display shape route)."""
    return doc([extrude("pad", RECT, (0, 2.5)),
                {"name": "pin", "type": "cylinder", "axis": "z", "cx": 8, "cy": 8, "r": 1, "zmin": 0, "zmax": 2.5,
                 "material": "m"}])


# ---- X7: the seeded sets (a copy of test_geometry_engine3d_extrude.g1p_case) ---------------------

def _num(q: Fraction):
    return int(q) if q.denominator == 1 else float(q)


def _star(rng, pts):
    """The points in angular order around their mean (a simple, star-shaped polygon), or None."""
    pts = list(dict.fromkeys(pts))
    if len(pts) < 3:
        return None
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    keyed = sorted(pts, key=lambda p: math.atan2(float(p[1] - cy), float(p[0] - cx)))
    angles = [math.atan2(float(p[1] - cy), float(p[0] - cx)) for p in keyed]
    if len(set(angles)) != len(angles) or (cx, cy) in keyed:
        return None
    n = len(keyed)
    for i in range(n):                   # no three consecutive points on one line
        a, b, c = keyed[i - 1], keyed[i], keyed[(i + 1) % n]
        if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) == 0:
            return None
    return keyed


def g1p_case(seed):
    rng = random.Random(seed)
    half = lambda lo, hi: Fraction(rng.randint(2 * lo, 2 * hi), 2)  # noqa: E731
    features, corners = [], []
    if rng.random() < 0.25:
        layers = [{"name": f"L{j}", "thickness": rng.choice([1, 0.5]), "material": f"s{j}"}
                  for j in range(rng.randint(1, 2))]
        features.append({"name": "stack", "type": "layers", "z0": 0, "layers": layers})
    n = rng.randint(1, 8 - len(features))
    for i in range(n):
        name = f"f{i}"
        kind = rng.choice(["box", "rect", "trapezoid", "polygon", "polygon", "polygon"])
        zmin = rng.randint(-1 if rng.random() < 0.1 else 0, GRIDP[2] - 1)
        zmax = rng.randint(zmin + 1, GRIDP[2] + (1 if rng.random() < 0.1 else 0))
        material = None if rng.random() < 0.15 else f"m{i}"
        if kind == "box":
            x0, y0 = half(0, GRIDP[0] - 1), half(0, GRIDP[1] - 1)
            x1, y1 = x0 + half(1, 3), y0 + half(1, 2)
            f = {"type": "box", "xmin": _num(x0), "xmax": _num(x1), "ymin": _num(y0), "ymax": _num(y1)}
            poly = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        elif kind == "rect":
            x, y, w, h = half(0, GRIDP[0] - 1), half(0, GRIDP[1] - 1), half(1, 3), half(1, 2)
            f = {"type": "extrude", "profile": {"type": "rect", "x": _num(x), "y": _num(y), "w": _num(w),
                                                "h": _num(h)}}
            poly = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
        elif kind == "trapezoid":
            cx, y, w, wt, h = half(1, 3), half(0, 2), half(1, 3), half(1, 3), half(1, 2)
            f = {"type": "extrude", "profile": {"type": "trapezoid", "cx": _num(cx), "y": _num(y), "w": _num(w),
                                                "w_top": _num(wt), "h": _num(h)}}
            poly = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
        else:
            poly = None
            for _ in range(50):
                pts = [(half(0, GRIDP[0]), half(0, GRIDP[1])) for _ in range(rng.randint(3, 6))]
                if corners and rng.random() < 0.5:              # share a vertex: a touch or a T-junction
                    pts[0] = rng.choice(corners)
                poly = _star(rng, pts)
                if poly is not None:
                    break
            if poly is None:
                poly = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))]
            prof = {"type": "polygon", "points": [[_num(x), _num(y)] for x, y in poly]}
            if rng.random() < 0.3:
                prof["edges"] = [f"s{j}" for j in range(len(poly))]
            f = {"type": "extrude", "profile": prof}
        f.update({"name": name, "material": material})
        if kind == "box":
            f.update({"zmin": zmin, "zmax": zmax})
        else:
            f.update({"zmin": zmin, "zmax": zmax})
        features.append(f)
        n_ = len(poly)
        corners += list(poly) + [((poly[j][0] + poly[(j + 1) % n_][0]) / 2, (poly[j][1] + poly[(j + 1) % n_][1]) / 2)
                                 for j in range(n_)]
    background = None if seed % 2 else "bg"
    return features, background


def g1p_doc(seed):
    features, background = g1p_case(seed)
    return doc(features, domain=(0, GRIDP[0], 0, GRIDP[1], 0, GRIDP[2]), background=background, size="0.25 mm")


def taken_documents():
    """(label, document) of W1 and W2 for extrudes: X1-X6 and the 20 seeded sets X7."""
    for label, make in (("X1 rect", x1), ("X2 trapezoid", x2), ("X3 polygon", x3), ("X3b concave polygon", x3b),
                        ("X4 beside layers", x4), ("X5 later wins", x5), ("X6 parameters", x6)):
        yield label, make()
    for seed in X7_SEEDS:
        yield f"X7 seed {seed}", g1p_doc(seed)


# ---- W5: one refused document per stem an extrude is party to -----------------------------------

def _with_footprint(d, feature):
    """d with a 2d component ``fp`` holding one feature, for a footprint layer."""
    d["geometry"]["components"]["fp"] = {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10}, "background": {"material": "air"},
        "features": [feature]}
    return d


def x9():
    """A footprint layer beside extrudes (taken since stage 5 slice 5b): a triangle extrude (z 0-1), then
    a stack from z 0.5 of a footprint layer ``a`` (1 mm; the footprint holds one rect, 2-4 x 2-4 mm, of
    material m in a background of air) and a slab layer ``b`` (0.5 mm), then a trapezoid extrude (z 1-2.5)."""
    stack = {"name": "f", "type": "layers", "z0": 0.5,
             "layers": [{"name": "a", "thickness": 1, "footprint": "fp"}, {"name": "b", "thickness": 0.5, "material": "mb"}]}
    d = doc([extrude("tri", TRIANGLE, (0, 1), "m1"), stack, extrude("trap", TRAPEZOID, (1, 2.5), "m2")])
    return _with_footprint(d, {"name": "fpad", "type": "rect", "x": 2, "y": 2, "w": 2, "h": 2, "material": "m"})


def r1():
    """An extruded circle: the staging stem at the extrude."""
    return doc([extrude("pad", RECT), extrude("e", {"type": "circle", "cx": 7, "cy": 7, "r": 1})])


def r2():
    """Footprint layers with a circle in the footprint, beside an extrude: refused at the layers feature
    (before slice 5b as footprint layers beside other features, since then for the circle)."""
    foot = {"name": "f", "type": "layers", "z0": 0, "layers": [{"name": "a", "thickness": 1, "footprint": "fp"}]}
    return _with_footprint(doc([extrude("pad", RECT), foot]),
                           {"name": "dot", "type": "circle", "cx": 5, "cy": 5, "r": 1, "material": "m"})


def r3():
    """A polygon (sloped) extrude beside a general cylinder: refused at the extrude."""
    return doc([extrude("pad", TRIANGLE),
                {"name": "pin", "type": "cylinder", "axis": "z", "cx": 8, "cy": 8, "r": 1, "zmin": 0, "zmax": 2.5,
                 "material": "m"}])


def r4():
    """A trapezoid extrude beside a sphere: refused at the extrude."""
    return doc([extrude("pad", TRAPEZOID),
                {"name": "ball", "type": "sphere", "cx": 8, "cy": 8, "cz": 1.2, "r": 0.5, "material": "m"}])


def r5():
    """``circle_segments`` on an extrude's side: refused at mesh.controls[0]."""
    d = x3()
    d["mesh"]["controls"] = [{"select": {"boundary": "pad.e2"}, "circle_segments": 8}]
    return d


def r6():
    """Two values of an extrude's parts that round to one double (slice 2's G6 document, in pm)."""
    k = 5 * 10 ** 16                          # 50 km in pm: doubles are 7.3 pm apart there
    y = k // 2
    feats = [extrude("A", {"type": "rect", "x": 0, "y": 0, "w": 2 * k, "h": y}, (0, k), "Cu"),
             extrude("B", {"type": "polygon", "points": [[k, y - 1], [k + 1, y + 1], [k - 3, y + 2]]}, (0, k), "Al")]
    return doc(feats, unit="pm", domain=(0, 2 * k, 0, 2 * k, 0, k), background=None, size="10 km")


def r7():
    """Two trapezoid extrudes whose sides are 1 nm apart: below the mesher tolerance (E-CONTRACT)."""
    return doc([extrude("p1", TRAPEZOID),
                extrude("p2", {"type": "trapezoid", "cx": 5, "y": 2, "w": 4.000001, "w_top": 2, "h": 3}, (0, 2))])
