"""Stage 5, slice 5-display review fixes (D-6, D-9, D-7, D-11, D-14 of the #487 review).

Pre-registered (2026-11-29; fixed before the code):

- D5-L (D-6): a section's regions follow one convention, the prism route's: a non-void region is met when
  the closed plane meets it in a set of positive area. A plane on an interface lists both sides, a plane on a
  feature's own face lists the feature, a plane on the domain boundary lists the cells inside it, and a plane
  tangent to a cylinder or sphere meets it in a line or a point only, so it lists nothing there (D5''s
  tangent rule). Planes on every feature coordinate of the 25 G1c pull-request seeds, on every axis (box
  bounds, cylinder z ends, centres and centre +- r, sphere centres and centre +- r, both domain faces), against
  the oracle below: 0 mismatches. D5''s recorded result (random planes) is not touched.

  The oracle shares no code with the engine or the display. For each side s in (+, -) it takes the
  one-sided limit of every feature on the plane, exactly in Fractions: a box is there from + when
  lo <= at < hi (from -: lo < at <= hi) and open in the plane; a cylinder along z likewise on its z range,
  an open disk; a cylinder across x or y, and a sphere, when |at - c| < r, an open strip or disk. The region
  at a witness point is the last feature there, else the background; the oracle's regions are the non-void
  regions over both sides and all witnesses
  (on a domain face, the one side inside the domain). Witnesses: the centre and the four quarter points of every cell
  of the grid of the plane's breakpoints (domain and box bounds, the extremes and centres of every disk and
  strip, and the circles' crossings with the other breakpoint lines and with each other). The in-plane tests
  run in floats; a witness closer than 1e-9 mm to a boundary it is tested against is re-tested exactly.
  An oracle miss counts as a failure (as D5's first registration did).

  A second, independent reference (not the oracle): on the same planes, for every region with no curved
  face, the prism route's answer, Studio's ``_cell_spans`` on the curved complex's base prism complex. It is
  valid for axis-aligned cells only (a cell whose closed extent holds the plane meets it in positive area);
  G1c has no sloped extrudes, so every base cell of the 25 seeds is axis-aligned and none is left out.
"""

from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import test_geometry_curved3d as C  # noqa: E402
import test_geometry_display3d_curved as D_curved  # noqa: E402
from platform_values import ON_LINUX  # noqa: E402
from simcase import display_shapes3d, parse_geometry  # noqa: E402

PM_PER_MM = 10 ** 9
SEEDS = list(range(0, 200, 8))
#: D-7's 200 nested pairs run on every run of this file. With OPENPHYSICS_GEOMETRY3D_FULL=1, N1 checks all 300 of its
#: nested-pair documents and N2(i) compares the arrays of every D-7 document without a raised circle; without it, N1
#: checks every 5th (60, coarsened ones among them) and N2(i) every 8th D-7 document. The assertions are the same.
FULL = __import__("os").environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
GRID = [Fraction(g) for g in C.GRID]


def shapes_of(d):
    return display_shapes3d(parse_geometry(d))


# ----------------------------------------------------------------------------- the D5-L oracle

def _region(f):
    return f.get("region") or f["name"]


def _box_bounds(f):
    return [(Fraction(f[f"{a}min"]), Fraction(f[f"{a}max"])) for a in "xyz"]


def _along(lo, hi, at, side):
    return lo <= at < hi if side > 0 else lo < at <= hi


def plane_shapes(feats, axis, at, side):
    """The features present on the plane ``axis = at`` (mm) in the limit from ``side``: (feature, shape),
    shape ("rect", (u0, u1), (v0, v1)) or ("disk", (cu, cv), rho2) or ("strip", w-centre, half2, (z0, z1)),
    in-plane coordinates (u, v) the two other axes in order."""
    out = []
    for f in feats:
        if f["type"] == "box":
            b = _box_bounds(f)
            if _along(*b[axis], at, side):
                u, v = (b[i] for i in range(3) if i != axis)
                out.append((f, ("rect", u, v)))
        elif f["type"] == "cylinder":
            z0, z1 = C._clip_z(f)
            cx, cy, r = Fraction(f["cx"]), Fraction(f["cy"]), Fraction(f["r"])
            if axis == 2:
                if _along(z0, z1, at, side):
                    out.append((f, ("disk", (cx, cy), r * r)))
            else:
                d = at - (cx if axis == 0 else cy)
                if abs(d) < r and z0 < z1:
                    out.append((f, ("strip", cy if axis == 0 else cx, r * r - d * d, (z0, z1))))
        else:
            c = [Fraction(f[k]) for k in ("cx", "cy", "cz")]
            r = Fraction(f["r"])
            d = at - c[axis]
            if abs(d) < r:
                out.append((f, ("disk", tuple(c[i] for i in range(3) if i != axis), r * r - d * d)))
    return out


def _inside_exact(shape, q):
    kind = shape[0]
    if kind == "rect":
        (u0, u1), (v0, v1) = shape[1], shape[2]
        return u0 < q[0] < u1 and v0 < q[1] < v1
    if kind == "disk":
        (cu, cv), rho2 = shape[1], shape[2]
        return (q[0] - cu) ** 2 + (q[1] - cv) ** 2 < rho2
    w, half2, (z0, z1) = shape[1], shape[2], shape[3]
    return (q[0] - w) ** 2 < half2 and z0 < q[1] < z1


def _inside_float(shape, P):
    """(inside, margin) per point in floats; margin is the distance (mm) to the shape's boundary."""
    kind = shape[0]
    if kind == "rect":
        (u0, u1), (v0, v1) = [tuple(map(float, s)) for s in shape[1:3]]
        m = np.minimum.reduce([P[:, 0] - u0, u1 - P[:, 0], P[:, 1] - v0, v1 - P[:, 1]])
        return m > 0, np.abs(m)
    if kind == "disk":
        (cu, cv), rho = (float(shape[1][0]), float(shape[1][1])), math.sqrt(float(shape[2]))
        m = rho - np.hypot(P[:, 0] - cu, P[:, 1] - cv)
        return m > 0, np.abs(m)
    w, half, (z0, z1) = float(shape[1]), math.sqrt(float(shape[2])), (float(shape[3][0]), float(shape[3][1]))
    m = np.minimum.reduce([half - np.abs(P[:, 0] - w), P[:, 1] - z0, z1 - P[:, 1]])
    return m > 0, np.abs(m)


def _breakpoints(axis, shapes_both):
    others = [i for i in range(3) if i != axis]
    bu = {0.0, float(GRID[others[0]])}
    bv = {0.0, float(GRID[others[1]])}
    circles = []
    for _f, s in shapes_both:
        if s[0] == "rect":
            bu.update(map(float, s[1]))
            bv.update(map(float, s[2]))
        elif s[0] == "disk":
            (cu, cv), rho = (float(s[1][0]), float(s[1][1])), math.sqrt(float(s[2]))
            bu.update((cu - rho, cu, cu + rho))
            bv.update((cv - rho, cv, cv + rho))
            circles.append((cu, cv, rho))
        else:
            w, half = float(s[1]), math.sqrt(float(s[2]))
            bu.update((w - half, w, w + half))
            bv.update(map(float, s[3]))
    for cu, cv, rho in circles:                       # crossings with the other breakpoint lines
        for u in list(bu):
            if abs(u - cu) < rho:
                h = math.sqrt(rho * rho - (u - cu) ** 2)
                bv.update((cv - h, cv + h))
        for v in list(bv):
            if abs(v - cv) < rho:
                h = math.sqrt(rho * rho - (v - cv) ** 2)
                bu.update((cu - h, cu + h))
    for i, (au, av, ar) in enumerate(circles):        # circle-circle crossings
        for bu_, bv_, br in circles[i + 1:]:
            dd = math.hypot(bu_ - au, bv_ - av)
            if 0 < dd < ar + br and dd > abs(ar - br):
                a = (ar * ar - br * br + dd * dd) / (2 * dd)
                h = math.sqrt(max(ar * ar - a * a, 0.0))
                mu, mv = au + a * (bu_ - au) / dd, av + a * (bv_ - av) / dd
                for sgn in (1, -1):
                    bu.add(mu + sgn * h * (bv_ - av) / dd)
                    bv.add(mv - sgn * h * (bu_ - au) / dd)
    clip = lambda s, hi: sorted(x for x in s if 0.0 <= x <= hi)  # noqa: E731
    return clip(bu, float(GRID[others[0]])), clip(bv, float(GRID[others[1]]))


def _witnesses(bu, bv):
    pts = []
    for u0, u1 in zip(bu, bu[1:]):
        if u1 - u0 <= 0:
            continue
        for v0, v1 in zip(bv, bv[1:]):
            if v1 - v0 <= 0:
                continue
            for fu, fv in ((0.5, 0.5), (0.25, 0.25), (0.75, 0.25), (0.25, 0.75), (0.75, 0.75)):
                pts.append((u0 + fu * (u1 - u0), v0 + fv * (v1 - v0)))
    return np.array(pts, dtype=np.float64)


def oracle_regions(feats, background, axis, at):
    """The non-void regions the closed plane ``axis = at`` (mm, exact) meets in positive area."""
    inside = [s for s in (1, -1) if (s > 0 and at < GRID[axis]) or (s < 0 and at > 0)]   # not from outside
    sides = {s: plane_shapes(feats, axis, at, s) for s in inside}
    bu, bv = _breakpoints(axis, [x for s in inside for x in sides[s]])
    P = _witnesses(bu, bv)
    out = set()
    for s in inside:
        label = np.full(len(P), -1)
        for k, (_f, shape) in enumerate(sides[s]):
            inside, margin = _inside_float(shape, P)
            close = np.nonzero(margin < 1e-9)[0]
            for i in close:                           # re-tested exactly
                q = (Fraction(P[i, 0]), Fraction(P[i, 1]))
                inside[i] = _inside_exact(shape, q)
            label[inside] = k
        for k in set(label.tolist()):
            if k < 0:
                if background is not None:
                    out.add("background")
            else:
                f = sides[s][k][0]
                if f["material"] is not None:
                    out.add(_region(f))
    return out


def feature_coordinates(feats, axis):
    """Every feature coordinate on ``axis`` inside the closed domain, both domain faces included (mm)."""
    lim = GRID[axis]
    out = {Fraction(0), lim}
    for f in feats:
        if f["type"] == "box":
            out.update(_box_bounds(f)[axis])
        elif f["type"] == "cylinder":
            if axis == 2:
                out.update(C._clip_z(f))
            else:
                c, r = Fraction(f["cx" if axis == 0 else "cy"]), Fraction(f["r"])
                out.update((c - r, c, c + r))
        else:
            c, r = Fraction(f["c" + "xyz"[axis]]), Fraction(f["r"])
            out.update((c - r, c, c + r))
    return sorted(x for x in out if 0 <= x <= lim)


def d5l_planes():
    return [(seed, axis, at) for seed in SEEDS for axis in range(3)
            for at in feature_coordinates(C.g1c_case(seed)[0], axis)]


# ----------------------------------------------------------------------------- D5-L

def _base_regions(cx, axis, at_pm):
    """The second reference: the prism route's regions (Studio's ``_cell_spans``) on the base complex."""
    from simcase.studio.model3d_api import _cell_spans
    base = cx.base
    return {c.region for c in base.cells if _cell_spans(base, c, axis, at_pm)}


@pytest.mark.parametrize("seed", SEEDS)
def test_d5l_sections_on_feature_coordinates_meet_the_oracle_s_regions(seed, record_property):
    from simcase import geometry_curved3d as curved
    d, feats, background = C.g1c_doc(seed)
    D = shapes_of(d)
    comp = parse_geometry(d).components["c"]
    cx = curved.analyse(comp, {"controls": [], "size": None, "element_count_limit": 0})[1]
    curved_regions = {n for f in D.faces if f.shape != "plane" or f.segments for n in f.minus + f.plus}
    mismatched, prism = [], []
    for axis in range(3):
        for at in feature_coordinates(feats, axis):
            at_pm = int(at * PM_PER_MM)
            got = set(D.section(axis, at_pm)["regions"])
            want = oracle_regions(feats, background, axis, at)
            if got != want:
                mismatched.append(("xyz"[axis], str(at), sorted(got), sorted(want)))
            plain = {r.name for r in D.regions if not r.void} - curved_regions
            ref = _base_regions(cx, axis, at_pm) & plain
            if got & plain != ref:
                prism.append(("xyz"[axis], str(at), sorted(got & plain), sorted(ref)))
    record_property("d5l_mismatches", str(mismatched))
    record_property("d5l_prism_mismatches", str(prism))
    assert not mismatched, f"D5-L seed {seed}: regions differ from the oracle: {mismatched}"
    assert not prism, f"D5-L seed {seed}: regions differ from the prism route's: {prism}"


def _doc(feats, domain=(0, 4, 0, 3, 0, 2), size="0.25 mm"):
    return C.s1.doc(feats, domain=domain, background="bg", size=size)


def test_d6_the_reviewer_s_cases():
    """Layers l1/l2 (interface z = 1), a box over z 0..2 and a blind via; two same-region boxes."""
    layers = {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "l1", "thickness": 1, "material": "a", "region": "a"},
        {"name": "l2", "thickness": 1, "material": "b", "region": "b"}]}
    chip = {"name": "chip", "type": "box", "xmin": 0.5, "xmax": 1.5, "ymin": 0.5, "ymax": 1.5, "zmin": 0, "zmax": 2,
            "material": "Si"}
    via = {"name": "via", "type": "cylinder", "cx": 3, "cy": 1.5, "r": 0.3, "zmin": 0, "zmax": 1.5, "material": "Cu"}
    D = shapes_of(_doc([layers, chip, via]))
    assert sorted(D.section("z", 999_999_000)["regions"]) == ["a", "chip", "via"]
    assert sorted(D.section("z", PM_PER_MM)["regions"]) == ["a", "b", "chip", "via"]
    halves = [{"name": n, "type": "box", "xmin": x0, "xmax": x1, "ymin": 0, "ymax": 3, "zmin": 0, "zmax": 1,
               "material": "Cu", "region": "body"} for n, x0, x1 in (("p", 1, 3), ("q", 3, 5))]
    ball = {"name": "ball", "type": "sphere", "cx": 3, "cy": 1.5, "cz": 1.5, "r": 0.3, "material": "Cu"}
    D = shapes_of(_doc([*halves, ball], domain=(0, 6, 0, 3, 0, 2)))
    assert "body" in D.section("x", 2_999_999_000)["regions"]
    assert "body" in D.section("x", 3 * PM_PER_MM)["regions"]


# ----------------------------------------------------------------------------- D-9: outlines at the domain faces
#
# Pre-registered: at both domain faces of every axis (6 planes per seed) on the 25 G1c PR seeds,
# (a) every display planar face with no circle (its complex face has no circle loop and no hole) covers,
#     along the line, exactly the intervals the prism route's rule gives on its base face (Studio's
#     ``_rectangles``, ``c0 <= at <= c1``, ``_union``): 0 mismatches;
# (b) the whole outline has no free end: every segment end coincides (within 1e-12 l) with another
#     segment's end or lies on another segment's interior (a T-junction): 0 free ends.


def _prism_spans(face, a, at):
    from simcase.studio.model3d_api import _rectangles, _union
    ua, va = (i for i in range(3) if i != face.axis)
    spans = []
    for u0, u1, v0, v1 in _rectangles(face):
        (c0, c1), (s0, s1) = ((u0, u1), (v0, v1)) if ua == a else ((v0, v1), (u0, u1))
        if c0 <= at <= c1:
            spans.append((s0, s1))
    return _union(spans)


def _display_spans(segments, face, a):
    from simcase.studio.model3d_api import _union
    ua, va = (i for i in range(3) if i != face.axis)
    along = va if ua == a else ua
    return _union([tuple(sorted((float(p[along]), float(q[along])))) for p, q in segments])


def free_ends(segments, tol):
    S = np.asarray(segments, dtype=np.float64).reshape(-1, 2, 3)
    ends = S.reshape(-1, 3)
    free = 0
    for k, e in enumerate(ends):
        s = k // 2
        same = np.linalg.norm(ends - e, axis=1) <= tol
        same[2 * s] = same[2 * s + 1] = False
        if same.any():
            continue
        p, q = S[:, 0], S[:, 1]
        d = q - p
        L2 = np.einsum("ij,ij->i", d, d)
        t = np.einsum("ij,ij->i", e - p, d) / np.where(L2 > 0, L2, 1)
        foot = p + np.clip(t, 0, 1)[:, None] * d
        on = (np.linalg.norm(foot - e, axis=1) <= tol) & (t > 0) & (t < 1)
        on[s] = False
        free += not on.any()
    return free


@pytest.mark.parametrize("seed", SEEDS)
def test_d9_outlines_at_both_domain_faces(seed, record_property):
    from simcase import geometry_curved3d as curved
    d, feats, background = C.g1c_doc(seed)
    D = shapes_of(d)
    comp = parse_geometry(d).components["c"]
    cx = curved.analyse(comp, {"controls": [], "size": None, "element_count_limit": 0})[1]
    base = cx.base
    by_base: dict = {}
    for cf in cx.faces:
        if cf.kind == "plane" and cf.base is not None:
            by_base.setdefault(cf.base, []).append(cf)
    mismatched, free, empty = [], 0, []
    for a in range(3):
        for at in (D.domain["xyz"[a] + "min"], D.domain["xyz"[a] + "max"]):
            cut = D.section(a, at)
            if not len(cut["segments"]):
                empty.append(("xyz"[a], at))
            free += free_ends(cut["segments"], 1e-12 * D.length)
            for b, pieces in by_base.items():
                if any(isinstance(lp, tuple) for cf in pieces for lp in cf.loops) or any(cf.holes for cf in pieces):
                    continue
                bf = base.faces[b]
                if bf.axis == a:
                    continue
                want = _prism_spans(bf, a, at)
                segs = [s for s, fi in zip(cut["segments"], cut["faces"].tolist()) if any(fi == cf.index for cf in pieces)]
                got = _display_spans(segs, bf, a)
                if [tuple(map(float, w)) for w in want] != got:
                    mismatched.append(("xyz"[a], at, b, want, got))
    record_property("d9_mismatches", len(mismatched))
    record_property("d9_free_ends", free)
    assert not empty, f"D-9 seed {seed}: no outline at {empty}"
    assert not mismatched, f"D-9(a) seed {seed}: {mismatched[:3]}"
    assert free == 0, f"D-9(b) seed {seed}: {free} free ends"


def test_d9_the_reviewer_s_counts():
    """General route: z = 0 and z = 2 give the same number of segments, as do x = 0 and x = 6."""
    layers = {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "l1", "thickness": 1, "material": "a", "region": "a"},
        {"name": "l2", "thickness": 1, "material": "b", "region": "b"}]}
    via = {"name": "via", "type": "cylinder", "cx": 3, "cy": 1.5, "r": 0.3, "zmin": 0, "zmax": 2, "material": "Cu"}
    chip = {"name": "chip", "type": "box", "xmin": 0.5, "xmax": 1.5, "ymin": 0.5, "ymax": 1.5, "zmin": 0, "zmax": 2,
            "material": "Si"}
    D = shapes_of(_doc([layers, chip, via], domain=(0, 6, 0, 3, 0, 2)))
    n = {k: len(D.section(ax, at)["segments"]) for k, ax, at in
         (("z0", "z", 0), ("z1", "z", 2 * PM_PER_MM), ("x0", "x", 0), ("x1", "x", 6 * PM_PER_MM))}
    assert n["z0"] == n["z1"] > 0 and n["x0"] == n["x1"] > 0, n


# ----------------------------------------------------------------------------- D-7: a nested disk near the wall
#
# Pre-registered: the outer circle of a nested pair is drawn with n_outer = max(rule(r_o), n_min),
# n_min = ceil(pi / acos((d + r_i) / r_o)) + 1, on every face and section of its column, so the inner circle
# (and its inscribed polygon) lies strictly inside the outer polygon's incircle r_o cos(pi / n). A seeded search
# of 200 documents (4 x 3 x 2 mm, h 0.25 mm): an outer cylinder of r_o in [0.3, 1] mm at (2, 1.5) over the full
# z range, an inner one of r_i in [0.05, 0.3 r_o] at gap g = r_o - d - r_i, log-uniform in [3e-8 diag,
# 1e-3 r_o], toward a chord midpoint of the outer rule's n-gon (100) or a random direction (100), over the full
# z range or z 0..1 (half each). Every document build_mesh3d's pre-mesh path accepts is drawn: 0 exceptions,
# every inner ring vertex strictly inside the outer polygon (exact orientation test on the doubles), D4 (ring
# vertices on their circle within 1e-12 l); the display never raises anything but a named GeometryError, and every
# display refusal is also a build refusal with the same code, path and words (D-14). Plus the gap/r decades
# 1e-1 ... 1e-6 and the reviewer's case.

DIAG = math.sqrt(4 ** 2 + 3 ** 2 + 2 ** 2)


def nested_doc(r_o, r_i, gap, theta, partial, domain=(0, 4, 0, 3, 0, 2), centre=(2, 1.5)):
    d = r_o - r_i - gap
    cx = round(centre[0] + d * math.cos(theta), 9)
    cy = round(centre[1] + d * math.sin(theta), 9)
    outer = {"name": "big", "type": "cylinder", "cx": centre[0], "cy": centre[1], "r": r_o, "zmin": domain[4],
             "zmax": domain[5], "material": "Cu"}
    inner = {"name": "small", "type": "cylinder", "cx": cx, "cy": cy, "r": r_i, "zmin": domain[4],
             "zmax": (domain[4] + domain[5]) / 2 if partial else domain[5], "material": "Al"}
    return _doc([outer, inner], domain=domain)


def nested_cases():
    import random
    rng = random.Random(7_000_007)
    out = []
    for k in range(200):
        r_o = round(rng.uniform(0.3, 1.0), 3)
        r_i = round(rng.uniform(0.05, 0.3 * r_o), 3)
        gap = 10 ** rng.uniform(math.log10(3e-8 * DIAG), math.log10(1e-3 * r_o))
        if k < 100:
            n = min(256, max(48, math.ceil(2 * math.pi * r_o / (DIAG / 200))))
            theta = 2 * math.pi * (rng.randrange(n) + 0.5) / n
        else:
            theta = rng.uniform(0, 2 * math.pi)
        out.append((r_o, r_i, gap, theta, k % 2 == 1))
    return out


def _orient2(a, b, p):
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def _strictly_inside(p, polygon):
    """Whether the point p of doubles is strictly left of every edge of the polygon (n, 2), exactly: in doubles where the sign is
    certain (Shewchuk's first error bound of the orientation determinant), in fractions on the edges where it is not."""
    from fractions import Fraction as F
    assert np.isfinite(polygon).all() and np.isfinite(p).all()
    a, b = polygon, np.roll(polygon, -1, axis=0)
    left = (b[:, 0] - a[:, 0]) * (p[1] - a[:, 1])
    right = (b[:, 1] - a[:, 1]) * (p[0] - a[:, 0])
    value, unsure = left - right, 3.4e-16 * (np.abs(left) + np.abs(right))
    if np.any(value < -unsure):
        return False
    exact = [F(float(x)) for x in p]
    return all(_orient2([F(float(x)) for x in a[j]], [F(float(x)) for x in b[j]], exact) > 0
               for j in np.flatnonzero(value <= unsure))


def nested_violations(D):
    """(inner ring vertices not strictly inside the outer polygon, ring vertices off their circle beyond
    1e-12 l) over every planar face that holds both circles and every cylinder side."""
    off = 0
    sides = [f for f in D.faces if f.shape == "cylinder"]
    rings = {}
    for f in sides:
        _, cx, cy, r, z0, z1, n = f._cut
        ring = f.vertices[:n, :2]
        rings[(cx, cy, r)] = ring
        off += int(np.sum(np.abs(np.hypot(ring[:, 0] - cx, ring[:, 1] - cy) - r) > 1e-12 * D.length))
    (ko, outer), (ki, inner) = sorted(rings.items(), key=lambda kv: -kv[0][2])
    out_bad = sum(not _strictly_inside(p, outer) for p in inner)
    return out_bad, off


def _premesh(d):
    """None when build_mesh3d's pre-mesh path accepts the document (its estimate aside), else the refusal."""
    from simcase.geometry_document import GeometryError
    from simcase.geometry_engine3d import _prepare
    try:
        _prepare(d)
    except GeometryError as e:
        if e.code != "E-MESH-ESTIMATE":
            return e
    return None


def _check_nested(cases):
    from simcase.geometry_document import GeometryError
    drawn, refused, failures = 0, 0, []
    for case in cases:
        d = nested_doc(*case)
        built = _premesh(d)
        try:
            D = shapes_of(d)
        except GeometryError as e:
            if built is None:
                failures.append((case, f"display refused a document build accepts: {e}"))
            elif (str(e), e.code, e.path) != (str(built), built.code, built.path):
                failures.append((case, f"display refused in other words than build: {e} / {built}"))
            refused += 1
            continue
        except Exception as e:                        # noqa: BLE001 - the defect this test is for
            failures.append((case, f"{type(e).__name__}: {e}"))
            continue
        drawn += 1
        bad, off = nested_violations(D)
        if bad or off:
            failures.append((case, f"{bad} inner vertices outside, {off} off their circle"))
    return drawn, refused, failures


def test_d7_seeded_nested_disks_near_the_wall_are_drawn(record_property):
    cases = nested_cases()
    drawn, refused, failures = _check_nested(cases)
    record_property("d7_drawn", drawn)
    record_property("d7_refused", refused)
    assert not failures, f"D-7: {len(failures)} failures, first {failures[:3]}"
    assert (drawn, refused) == (len(cases), 0) and len(cases) == 200


@pytest.mark.parametrize("decade", [1, 2, 3, 4, 5, 6])
def test_d7_gap_over_r_decades(decade):
    r_o = 1.0
    drawn, refused, failures = _check_nested([(r_o, 0.2, r_o * 10 ** -decade, 2 * math.pi * 0.5 / 128, False)])
    assert not failures and drawn == 1, failures


def test_d7_the_reviewer_s_case():
    """Outer r 2 mm (n 176), inner r 0.2 mm toward a chord midpoint, gap 1e-4 mm: drawn (it raised
    "ValueError: loop edges ... intersect")."""
    domain = (0, 6, 0, 6, 0, 1)
    length = math.sqrt(36 + 36 + 1) / 200
    n = min(256, max(48, math.ceil(2 * math.pi * 2 / length)))
    case = (2.0, 0.2, 1e-4, 2 * math.pi * 0.5 / n, False)
    d = nested_doc(*case, domain=domain, centre=(3, 3))
    D = shapes_of(d)
    assert nested_violations(D) == (0, 0)


def test_d7b_without_the_kernel_the_general_display_is_refused_by_name(monkeypatch):
    from simcase.geometry_document import GeometryError
    monkeypatch.setattr(meshloom, "kernel_available", lambda: False)
    with pytest.raises(GeometryError) as err:
        shapes_of(nested_doc(1.0, 0.2, 0.1, 0.0, False))
    e = err.value
    assert (e.code, e.path) == ("E-CONTRACT", "geometry.components.c")
    assert str(e) == ("component 'c': drawing its planar faces needs meshloom's compiled kernel, which is not "
                      "available here (meshloom.kernel_available() is False)")


# ----------------------------------------------------------------------------- D-11: the display's own cost
#
# Pre-registered (2026-11-29: coarsen, do not refuse for size alone): the display estimates its
# triangles (planar face V + 2H - 2, cylinder piece 2n, sphere 20 f^2); above DISPLAY_TRIANGLES (200,000) every
# circle's n goes under one cap N, the largest in [12, 256] within the budget (a nested pair's minimum still
# wins); still over at the floor, E-CONTRACT. Gates: the 100-via document drawn at the full rule; the 400-via
# document drawn coarsened within the budget; a document over the budget at the floor refused; D2-D4 on
# coarsened displays; D6 digests unchanged (test_geometry_display3d_curved.py). Times and sizes are reported in
# the commit, not asserted.


def via_doc(k, layers=4):
    feats = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": f"l{i}", "thickness": 1, "material": f"m{i % 2}", "region": f"l{i}"} for i in range(layers)]}]
    feats += [{"name": f"v{i}_{j}", "type": "cylinder", "cx": 0.5 + i, "cy": 0.5 + j, "r": 0.2, "zmin": 0,
               "zmax": layers, "material": "Cu", "region": "via"} for i in range(k) for j in range(k)]
    return C.s1.doc(feats, domain=(0, k, 0, k, 0, layers), background="bg", size="0.25 mm")


def drawn(D):
    return sum(len(f.triangles) for f in D.faces)


def test_d11_100_vias_are_drawn_at_the_full_rule():
    from simcase import geometry_display3d as G
    D = shapes_of(via_doc(10))
    assert D.coarsened is None and drawn(D) == 72_642 <= G.DISPLAY_TRIANGLES
    assert {f.segments for f in D.faces if f.shape == "cylinder"} == {48}


def test_d11_400_vias_are_drawn_coarsened_within_the_budget():
    from simcase import geometry_display3d as G
    D = shapes_of(via_doc(20))
    assert D.coarsened == 32 and drawn(D) <= G.DISPLAY_TRIANGLES
    assert {f.segments for f in D.faces if f.shape == "cylinder"} == {32}
    assert drawn(D) == 194_442                         # the estimate, exactly: the CDT adds no point


def test_d11_a_document_over_the_budget_at_the_floor_is_refused():
    from simcase.geometry_document import GeometryError
    balls = [{"name": f"s{i}_{j}", "type": "sphere", "cx": 0.25 + 0.5 * i, "cy": 0.25 + 0.5 * j, "cz": 0.5,
              "r": 0.2, "material": "Cu", "region": "ball"} for i in range(20) for j in range(20)]
    with pytest.raises(GeometryError) as err:
        shapes_of(C.s1.doc(balls, domain=(0, 10, 0, 10, 0, 1), background="bg", size="0.25 mm"))
    e = err.value
    assert (e.code, e.path) == ("E-CONTRACT", "geometry.components.c")
    assert str(e) == ("component 'c': the display would draw about 512012 triangles with every circle at 12 sides "
                      "(planar faces V + 2H - 2, cylinder pieces 2n, spheres 20 f^2); display_shapes3d draws at "
                      "most 200000")


@pytest.mark.parametrize("seed", [8, 16, 24])
def test_d11_d2_d3_d4_hold_on_a_coarsened_display(seed, monkeypatch):
    """D2 reads the names and face ids (not the polygon), D3 the exact areas and volumes the display carries
    (not the polygon's), D4 the drawn vertices (the polygon): each must hold when the circles are coarsened.
    The budget is set midway between the seed's drawing at the floor and at the full rule, so that it coarsens
    (seeds with cylinders: 8, 16, 24)."""
    import test_geometry_display3d_curved as DC
    from simcase import geometry_display3d as G
    full = drawn(shapes_of(C.g1c_doc(seed)[0]))
    monkeypatch.setattr(G, "DISPLAY_TRIANGLES", 0)
    with pytest.raises(Exception) as err:             # the floor's count, from the refusal's words
        shapes_of(C.g1c_doc(seed)[0])
    at_floor = int(str(err.value).split("about ")[1].split(" ")[0])
    assert at_floor < full, f"seed {seed} has nothing to coarsen"
    monkeypatch.setattr(G, "DISPLAY_TRIANGLES", (at_floor + full) // 2)
    D = shapes_of(C.g1c_doc(seed)[0])
    assert D.coarsened is not None and drawn(D) <= G.DISPLAY_TRIANGLES
    DC.test_d2_d3_d4_faces_names_measures_and_vertices(seed, lambda *a: None)


def test_d11_the_face_cache_does_not_mix_documents():
    """Two documents with equal faces and different regions: the second display reuses the drawn arrays (same
    plane, loops and n) and keeps its own names, sides and areas, which the cache key leaves out because they
    are not drawn."""
    a = via_doc(4)
    b = via_doc(4)
    for f in b["geometry"]["components"]["c"]["features"]:
        if f["type"] == "cylinder":
            f["region"] = "other"
        else:
            for lay in f["layers"]:
                lay["region"] += "_b"
    Da, Db = shapes_of(a), shapes_of(b)
    pairs = [(fa, fb) for fa, fb in zip(Da.faces, Db.faces) if fa.shape == "plane" and len(fa.vertices) >= 256]
    assert pairs and all(fa.vertices is fb.vertices and fa.triangles is fb.triangles for fa, fb in pairs)
    assert all(set(fb.minus + fb.plus) & {"other", "l0_b", "l1_b", "l2_b", "l3_b", "background"} for _, fb in pairs)
    assert not any("via" in fb.minus + fb.plus for fb in Db.faces)
    assert all(not fb.vertices.flags.writeable for _, fb in pairs)


# ----------------------------------------------------------------------------- D-14: draw what can be drawn
#
# Pre-registered (2026-11-29): the display draws what can be drawn and refuses only what
# it cannot draw, and never crashes; whatever it refuses, build_mesh3d refuses too, with the same code, path and
# words. Build's mesh checks (the mesher tolerance, rule H1 on cylinder ends, pieces too small; the ``mesh`` part
# of Studio's check) stay out of the
# display, so Studio's contract holds: the shape forms and a below-tolerance or rounding refusal arrives in
# ``mesh`` (W5). Rows: build refuses each document; the display draws the tolerance rows and the cylinder-end
# rounding row, and refuses by name the prism rounding row (it crashed: "the facet's outer loop is collinear")
# and the all-void row (nothing to draw).


def _cyl(n, cx, cy, r, z0, z1, m="Cu"):
    return {"name": n, "type": "cylinder", "cx": cx, "cy": cy, "r": r, "zmin": z0, "zmax": z1, "material": m}


def _box(n, x0, x1, y0, y1, z0, z1, m="Si"):
    return {"name": n, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1,
            "material": m}


_MM = dict(domain=(0, 4, 0, 3, 0, 2), size="0.25 mm")
_BIG = dict(unit="pm", domain=(0, 9_007_000_000_000_000, 0, 1_000_000_000_000_000, 0, 9_007_000_000_000_000),
            size="1 km")
_P = 1_000_000_000_000_000                             # 1 km in pm
DRAWN, REFUSED = "drawn", "refused"
D14 = {
    "a cylinder 1 pm from a box side (the reviewer's)": (
        [_box("b", 0, 1, 0, 3, 0, 2), _cyl("v", 1.5 + 1e-9, 1.5, 0.5, 0, 2), _cyl("w", 3.2, 1.5, 0.3, 0, 2)], "bg", _MM, DRAWN),
    "every cell void": ([_cyl("v", 1, 1.5, 0.3, 0, 2, None), _cyl("w", 3, 1.5, 0.3, 0, 2, None)], None, _MM,
                        REFUSED),
    "a piece below the tolerance between two boxes": (
        [_box("a", 0, 1, 0, 3, 0, 2), _box("b", 1.000000001, 2, 0, 3, 0, 2), _cyl("v", 3, 1.5, 0.3, 0, 2),
         _cyl("w", 3.5, 0.5, 0.2, 0, 2)], "bg", _MM, DRAWN),
    "two prism values that round to one double": (
        [_box("west", 0, 9_000_000_000_000_001, 0, _P, 0, _P, "Cu"),
         _box("east", 9_000_000_000_000_002, 9_007_000_000_000_000, 0, _P, 0, _P, "Al"),
         _cyl("v", 3 * _P, _P // 2, _P // 10, 0, _P), _cyl("w", 6 * _P, _P // 2, _P // 10, 0, _P)], "bg", _BIG,
        REFUSED),
    "a cylinder end and a prism value that round to one double": (
        [_box("low", 0, 9_007_000_000_000_000, 0, _P, 0, 9_000_000_000_000_001),
         _cyl("v", 3 * _P, _P // 2, _P // 10, 0, 9_000_000_000_000_002), _cyl("w", 6 * _P, _P // 2, _P // 10, 0, _P)],
        "bg", _BIG, DRAWN),
    "a builder via 1 pm from the domain side": ([_cyl("v", 0.5 + 1e-9, 1.5, 0.5, 0, 2)], "bg", _MM, DRAWN),
}


@pytest.mark.parametrize("case", sorted(D14))
def test_d14_the_display_draws_what_it_can_and_refuses_in_build_s_words(case):
    from simcase.geometry_document import GeometryError
    from simcase.geometry_engine3d import build_mesh3d
    feats, background, kw, expected = D14[case]
    d = C.s1.doc(feats, background=background, **kw)
    with pytest.raises(GeometryError) as built:
        build_mesh3d(d)
    b = built.value
    if expected == DRAWN:
        D = shapes_of(d)
        assert D.faces
        return
    with pytest.raises(GeometryError) as shown:
        shapes_of(d)
    s = shown.value
    assert (str(s), s.code, s.path) == (str(b), b.code, b.path)


# ----------------------------------------------------------------------------- nested pairs decided exactly (N1)
#
# Stated before the code (2026-11-29): nesting and n_min are decided on the exact pm integers (strict
# nesting (r_o - r_i)^2 > dx^2 + dy^2; the gap g from integer square roots, a lower bound); a nested pair's
# outer circle takes the smallest n whose sagitta r_o (1 - cos(pi/n)) is at most g / 2, so its inscribed n-gon
# clears the inner circle by at least g / 2, and that n always wins over the D-11 cap. A pair whose gap is below
# build_mesh3d's mesher tolerance cannot be drawn: only then the display runs build's pre-mesh sequence and
# reports build's first refusal. N1: 300 frozen seeded nested-pair documents (half with a lowered triangle budget
# so that coarsening happens): 0 exceptions other than GeometryError; every display refusal is build's own
# (same code, path and words) and traced to an undrawable nested pair, or is one of the named display
# refusals; every drawn document's inner ring strictly inside the outer polygon; D-14's drawn rows stay drawn.


def _via_array_with_pair(k, big, small, layers=4, size="1 mm"):
    feats = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": f"l{i}", "thickness": 1, "material": f"m{i % 2}", "region": f"l{i}"} for i in range(layers)]}]
    feats += [{"name": f"v{i}_{j}", "type": "cylinder", "cx": 0.5 + i, "cy": 0.5 + j, "r": 0.2, "zmin": 0,
               "zmax": layers, "material": "Cu", "region": "via"} for i in range(k) for j in range(k)
              if not (i < 2 and j < 2)]
    feats += [big, small]
    return C.s1.doc(feats, domain=(0, k, 0, k, 0, layers), background="bg", size=size)


def test_n1_a_coarsened_via_array_keeps_its_nested_pair_s_minimum():
    """The 400-via document with a nested pair (n_min 42 under the rule's 48) crashed when coarsened."""
    d_ = 0.997 * 0.4 - 0.05
    big = _cyl("big", 1, 1, 0.4, 0, 4, "Al")
    small = _cyl("small", round(1 + d_ * math.cos(math.pi / 32), 9), round(1 + d_ * math.sin(math.pi / 32), 9), 0.05,
                 0, 4, "W")
    D = shapes_of(_via_array_with_pair(20, big, small))
    assert D.coarsened is not None
    assert nested_violations_named(D, "big", "small") == (0, 0)


def test_n1_a_pair_whose_nesting_rounds_away_in_floats_is_refused_in_build_s_words():
    """q rounds to 1.0 in floats; the exact decision sees a sub-pm gap, which build refuses."""
    from simcase.geometry_document import GeometryError
    from simcase.geometry_engine3d import _prepare
    d = C.s1.doc([_cyl("big", 2, 1.5, 1.000000001, 0, 2), _cyl("small", 2.8, 1.50004, 0.2, 0, 2, "Al")],
                 background="bg", **_MM)
    with pytest.raises(GeometryError) as built:
        _prepare(d)
    with pytest.raises(GeometryError) as shown:
        shapes_of(d)
    b, s = built.value, shown.value
    assert (str(s), s.code, s.path) == (str(b), b.code, b.path)


def nested_violations_named(D, big, small):
    """(inner ring vertices of ``small`` not strictly inside ``big``'s polygon, ring vertices off their circle)."""
    rings, off = {}, 0
    for f in D.faces:
        if f.shape != "cylinder":
            continue
        _, cx, cy, r, z0, z1, n = f._cut
        ring = f.vertices[:n, :2]
        off += int(np.sum(np.abs(np.hypot(ring[:, 0] - cx, ring[:, 1] - cy) - r) > 1e-12 * D.length))
        for nm in f.names:
            rings.setdefault(nm.split(".")[0], ring)
    return sum(not _strictly_inside(p, rings[big]) for p in rings[small]), off


def n1_cases():
    """Frozen before the first run: 300 nested pairs, 150 in the 4 x 3 x 2 mm domain and 150 in a 4 x 4 via array
    (4 layers); gap log-uniform in [1e-4 pm, 1e-3 r_o]; toward a chord midpoint of the rule's n-gon or random;
    the inner cylinder over the full z range or half of it; the triangle budget lowered (to 60 % of the drawing at
    the full rule) in every second document."""
    import random
    rng = random.Random(9_100_009)
    out = []
    for k in range(300):
        r_o = round(rng.uniform(0.3, 0.9 if k < 150 else 0.45), 3)
        r_i = round(rng.uniform(0.05, 0.3 * r_o), 3)
        gap_mm = 10 ** rng.uniform(math.log10(1e-13), math.log10(1e-3 * r_o))
        if rng.random() < 0.5:
            n = min(256, max(48, math.ceil(2 * math.pi * r_o / (DIAG / 200))))
            theta = 2 * math.pi * (rng.randrange(n) + 0.5) / n
        else:
            theta = rng.uniform(0, 2 * math.pi)
        out.append((k, r_o, r_i, gap_mm, theta, rng.random() < 0.5, k % 2 == 1))
    return out


def n1_doc(case):
    k, r_o, r_i, gap_mm, theta, partial, _lower = case
    if k < 150:
        return nested_doc(r_o, r_i, gap_mm, theta, partial)
    d_ = r_o - r_i - gap_mm
    big = _cyl("big", 1, 1, r_o, 0, 4, "Al")
    small = _cyl("small", round(1 + d_ * math.cos(theta), 9), round(1 + d_ * math.sin(theta), 9), r_i, 0,
                 2 if partial else 4, "W")
    return _via_array_with_pair(4, big, small, size="0.5 mm")


def test_n1_seeded_nested_pairs_never_raise_and_refuse_only_in_build_s_words(monkeypatch, record_property):
    from simcase import geometry_display3d as G
    from simcase.geometry_document import GeometryError
    budget = G.DISPLAY_TRIANGLES
    failures, drawn, refused, coarse = [], 0, 0, 0
    cases = n1_cases() if FULL else n1_cases()[::5]
    for case in cases:
        d = n1_doc(case)
        built = _premesh(d)
        monkeypatch.setattr(G, "DISPLAY_TRIANGLES", budget)
        if case[-1]:
            try:
                monkeypatch.setattr(G, "DISPLAY_TRIANGLES", int(0.6 * drawn_count(shapes_of(d))))
            except GeometryError:
                pass
        try:
            D = shapes_of(d)
        except GeometryError as e:
            refused += 1
            if built is None or (str(e), e.code, e.path) != (str(built), built.code, built.path):
                if "display_shapes3d draws at most" not in str(e):
                    failures.append((case[0], f"display refusal not build's: {e} / {built}"))
            continue
        except Exception as e:                        # noqa: BLE001 - what this gate is for
            failures.append((case[0], f"{type(e).__name__}: {e}"))
            continue
        drawn += 1
        coarse += D.coarsened is not None
        bad, off = nested_violations_named(D, "big", "small")
        if bad or off:
            failures.append((case[0], f"{bad} inner vertices outside, {off} off their circle"))
        margin, half = nested_margin(D, "big", "small")
        if not (margin >= half - 1e-3 and half >= 80):  # the n-gon clears the inner circle by g/2 (to 1e-3 pm of
            # float rounding of the exact values), and g/2 >= 80 pm for any pair build accepts
            failures.append((case[0], f"margin {margin} pm under g/2 = {half} pm"))
    record_property("n1", f"drawn {drawn}, refused {refused}, coarsened {coarse}")
    assert not failures, f"N1: {len(failures)} failures, first {failures[:3]}"
    assert drawn + refused == len(cases) == (300 if FULL else 60) and drawn and coarse


def nested_margin(D, big, small):
    """(r_o cos(pi/n) - (d + r_i), g / 2) in pm for the drawn pair: the outer n-gon's clearance of the inner circle
    against half the exact gap (both floats of the exact pm values)."""
    cuts = {}
    for f in D.faces:
        if f.shape == "cylinder":
            for nm in f.names:
                cuts.setdefault(nm.split(".")[0], f._cut)
    _, ox, oy, ro, _, _, n = cuts[big]
    _, ix, iy, ri, _, _, _ = cuts[small]
    d = math.hypot(ix - ox, iy - oy)
    return ro * math.cos(math.pi / n) - (d + ri), (ro - ri - d) / 2


def drawn_count(D):
    return sum(len(f.triangles) for f in D.faces)



# ----------------------------------------------------------------------------- the floor words and the face bound (N2)
#
# Stated before the code (2026-11-29): the floor refusal says what was tried; the sides that nesting raises above the
# rule, summed per planar face, are at most NESTED_SIDES (16,000), a count of sides that does not bound the drawing
# time; a document with no raised circle is never touched by it. N2: (i) every document of the D-7 and D-11 sets and
# the G1c PR seeds with no raised circle is drawn with arrays identical to those recorded before the face bound
# (geometry3d_display_array_digests.json); (ii) 8 and 16 near-wall pairs on one face are refused by the face bound
# in its words, with numbers that match the n map; (iii) one pair at the tolerance through 12 layers is refused by the
# triangle budget in the floor words (stated before running), numbers checked. Seconds are reported, never gated.

ARRAY_DIGESTS = Path(__file__).parent / "geometry3d_display_array_digests.json"


def _arrays_digest(D):
    import hashlib
    import json as _json
    h = hashlib.sha256()
    for f in D.faces:
        h.update(_json.dumps(list(f.names)).encode())
        for a in (f.vertices, f.triangles, f.edges):
            h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def _raised(D):
    from simcase import geometry_display3d as G
    return any(f.shape == "cylinder" and f.segments > G.ring_segments(f._cut[3], D.length) for f in D.faces)


def test_n2_documents_without_a_raised_circle_draw_their_recorded_arrays():
    import json as _json
    recorded = _json.loads(ARRAY_DIGESTS.read_text(encoding="utf-8"))
    prints = D_curved.read_fingerprints(D_curved.FINGERPRINTS)["n2"]
    docs = {f"d7-{k}": nested_doc(*c) for k, c in enumerate(nested_cases()) if FULL or k % 8 == 0}
    docs.update({f"vias-{k}": via_doc(k) for k in (4, 10, 20)})
    docs.update({f"g1c-{s}": C.g1c_doc(s)[0] for s in SEEDS})
    compared, differ = 0, []
    for key, d in docs.items():
        D = shapes_of(d)
        if _raised(D):
            continue
        compared += 1
        if ON_LINUX and _arrays_digest(D) != recorded[key]:
            differ.append(key)
        if D_curved.fingerprints_differ(D, prints[key], measures=False):
            differ.append(key)
    assert compared >= (28 if FULL else 20) and not differ, (compared, differ)


def _pairs_doc(k, gap):
    feats = []
    for i in range(k):
        feats.append({**_cyl(f"big{i}", 0.5 + i, 0.5, 0.45, 0, 1), "region": f"big{i}"})
        feats.append({**_cyl(f"small{i}", round(0.5 + i + 0.45 - 0.1 - gap, 9), 0.5, 0.1, 0, 1, "Al"),
                      "region": f"small{i}"})
    return C.s1.doc(feats, domain=(0, k, 0, 1, 0, 1), background="bg", size="0.5 mm")


@pytest.mark.parametrize("k, gap", [(8, 3e-7), (16, 6e-7)])
def test_n2_several_near_wall_pairs_on_one_face_are_refused_by_the_face_bound(k, gap):
    from simcase import geometry_display3d as G
    from simcase import geometry_curved3d as curved
    from simcase.geometry_document import GeometryError
    d = _pairs_doc(k, gap)
    assert _premesh(d) is None                         # build accepts it
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    e, msg = err.value, str(err.value)
    assert (e.code, e.path) == ("E-CONTRACT", "geometry.components.c")
    comp = parse_geometry(d).components["c"]
    A = curved.analyse(comp, {"controls": [], "size": None, "element_count_limit": 0})[0]
    dom = comp.domain
    diag = math.sqrt(sum((dom[a + "max"] - dom[a + "min"]) ** 2 for a in "xyz"))
    why = {}
    full, nested, _ = G.nested_segments(A.cyls, diag / 200, 3e-8 * diag, why)
    raised = {key: full[key] for key in full if nested[key] > G.ring_segments(key[2], diag / 200)}
    total = sum(raised.values())                       # the z0 face holds every big circle as a hole
    most = max(raised, key=lambda key: raised[key])
    assert f"has circles that nesting raises to {total} sides in all" in msg
    assert f"(the most: {why[most][0]!r} at {raised[most]} sides for {why[most][1]!r}" in msg
    assert msg.endswith("display_shapes3d draws at most 16000 such sides on one face")


def test_n2_one_pair_at_the_tolerance_through_12_layers_is_refused_by_the_triangle_budget():
    from simcase.geometry_document import GeometryError
    layers = {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": f"l{i}", "thickness": 0.25 if i < 4 else 0.125, "material": f"m{i % 2}", "region": f"l{i}"}
        for i in range(12)]}
    tol = 3e-8 * DIAG
    d = C.s1.doc([layers, _cyl("big", 2, 1.5, 1.4, 0, 2), _cyl("small", round(2 + 1.4 - 0.2 - 1.01 * tol, 9), 1.5,
                                                               0.2, 0, 2, "Al")],
                 background="bg", domain=(0, 4, 0, 3, 0, 2), size="0.5 mm")
    assert _premesh(d) is None
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    msg = str(err.value)
    assert "triangles with every circle at 12 sides or at the fewest its nesting needs (the most: 'big' at" in msg
    n = int(msg.split("'big' at ")[1].split(" ")[0])
    assert 9000 < n < 12_900 and "for 'small' " in msg and msg.endswith("display_shapes3d draws at most 200000")


# ----------------------------------------------------------------------------- the face cache across threads (N3)
#
# Stated before the code (2026-11-29): one lock guards every read, write and eviction of the planar-face
# cache (the drawing runs outside it), and the cache is bounded by bytes (FACE_CACHE_BYTES, 64 MB of arrays) as
# well as by entries (64). N3: four threads on the real _polygon_face (only _draw_polygon_face stubbed), with the
# cache's ``get`` made to yield between ``get`` and ``move_to_end`` (the race made deterministic), rotate 80 keys
# over the 64 entries: 0 exceptions; and after drawing more than 64 MB the cache holds at most 64 MB.


class _YieldingCache(__import__("collections").OrderedDict):
    def get(self, key, default=None):
        import time
        out = super().get(key, default)
        time.sleep(0)
        return out


def _stub_draw(nbytes=8):
    def draw(axis, coord, loops, ns):
        v = np.zeros((max(nbytes // 24, 1), 3))
        return v, np.zeros((1, 3), dtype=np.int64), np.zeros((1, 2, 3)), 0
    return draw


def _square_loops(k, points=300):
    return [[(k * 10, 0, 0)] + [(k * 10 + j, 1, 0) for j in range(1, points)]]


def test_n3_the_face_cache_is_safe_across_threads(monkeypatch):
    import threading
    from simcase import geometry_display3d as G
    monkeypatch.setattr(G, "_FACE_CACHE", _YieldingCache())
    monkeypatch.setattr(G, "_draw_polygon_face", _stub_draw())
    errors = []

    def worker(seed):
        try:
            for j in range(20_000):
                G._polygon_face(2, 0, _square_loops((seed * 7 + j) % 80), 1.0)
        except Exception as e:                        # noqa: BLE001 - what this test is for
            errors.append(repr(e))
    old = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    try:
        threads = [threading.Thread(target=worker, args=(s,)) for s in range(4)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
    finally:
        sys.setswitchinterval(old)
    assert not errors, f"{len(errors)} errors, first {errors[:2]}"


def test_n3_the_face_cache_is_bounded_by_bytes(monkeypatch):
    from simcase import geometry_display3d as G
    monkeypatch.setattr(G, "_FACE_CACHE", __import__("collections").OrderedDict())
    monkeypatch.setattr(G, "_draw_polygon_face", _stub_draw(nbytes=4 * 2 ** 20))   # 4 MB a face
    for k in range(40):                                # 160 MB drawn, 40 entries
        G._polygon_face(2, 0, _square_loops(k), 1.0)
    held = sum(sum(a.nbytes for a in entry[:3]) for entry in G._FACE_CACHE.values())
    assert held <= G.FACE_CACHE_BYTES == 64 * 2 ** 20 and len(G._FACE_CACHE) <= 64



# ----------------------------------------------------------------------------- meshloom missing; a tangent section (7d, 7f)

def test_7d_without_meshloom_the_general_display_is_refused_by_name(monkeypatch):
    import builtins
    from simcase.geometry_document import GeometryError
    real = builtins.__import__

    def no_meshloom(name, *a, **k):
        if name == "meshloom" or name.startswith("meshloom."):
            raise ModuleNotFoundError("No module named 'meshloom'")
        return real(name, *a, **k)
    d = nested_doc(1.0, 0.2, 0.1, 0.0, False)
    monkeypatch.setattr(builtins, "__import__", no_meshloom)
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    e = err.value
    assert (e.code, e.path) == ("E-CONTRACT", "geometry.components.c")
    assert str(e) == ("component 'c': drawing its planar faces needs meshloom, which is not installed "
                      "(build it from source: packages/meshloom of github.com/fieldalgo/openphysics)")


def test_7f_a_section_tangent_to_a_cylinder_gives_the_one_line_it_touches():
    """A blind cylinder (z 0..1 of 2) at (2, 1.5), r 0.5: the plane x = 2.5 touches its side along one vertical
    line, and the section gives exactly that one segment of zero width in y; it lists no region for the cylinder
    (D5''s tangent rule)."""
    d = C.s1.doc([_cyl("v", 2, 1.5, 0.5, 0, 1), _cyl("w", 3.5, 0.5, 0.2, 0, 2)], background="bg", **_MM)
    D = shapes_of(d)
    cut = D.section("x", int(2.5 * PM_PER_MM))
    side = [seg for seg, fi in zip(cut["segments"], cut["faces"].tolist()) if "v.side" in D.faces[fi].names]
    assert len(side) == 1
    (p, q), = side
    assert p[1] == q[1] == 1.5 * PM_PER_MM and {p[2], q[2]} == {0.0, 1.0 * PM_PER_MM}
    assert "v" not in cut["regions"]


# ----------------------------------------------------------------------------- the exact gap of a nested pair
#
# A nested pair cannot be drawn exactly when its gap g = r_o - r_i - sqrt(dx^2 + dy^2) is below build_mesh3d's
# mesher tolerance (the float 3e-8 of the diagonal, compared exactly); every other nested pair is drawn at the n of
# an exact lower bound of g. A pair under 1 pm and above the tolerance, which build accepts, was refused ("lies
# within 1 pm of the wall of ...") when g was taken as an integer below it.


def _um_ring_and_core():
    return C.s1.doc([_cyl("ring", 5, 4, 3, 0, 5), _cyl("core", 6.999999, 4.001095, 1, 0, 5, "Al")], background="bg",
                    unit="um", domain=(0, 10, 0, 8, 0, 5), size="0.5 um")


def test_a_nested_pair_under_1_pm_above_the_tolerance_is_drawn_at_micrometre_scale():
    """ring (5, 4) um, r 3 um, holds core (6.999999, 4.001095) um, r 1 um: the exact gap is 0.70 pm and the
    tolerance 0.41 pm. build_mesh3d's pre-mesh path accepts it, and the display draws it with the core's ring
    strictly inside the ring's n-gon, which clears it by at least g / 2."""
    d = _um_ring_and_core()
    assert _premesh(d) is None
    D = shapes_of(d)
    assert nested_violations_named(D, "ring", "core") == (0, 0)
    margin, half = nested_margin(D, "ring", "core")
    assert 0.34 < half < 0.36 and margin >= half - 1e-3, (margin, half)


def test_nested_minimum_decides_drawability_on_the_exact_gap():
    """The same pair in pm: the exact gap (R - sqrt(D), R = 2,000,000, D = 1,999,999^2 + 1,095^2) lies between
    0.69 and 0.71 pm, so it is drawable at a tolerance of 0.69 pm and not at 0.71 pm; the gap returned is a
    positive lower bound of it, and n is the smallest n whose sagitta is at most half that bound."""
    from types import SimpleNamespace as NS
    from simcase.geometry_display3d import nested_minimum
    o = NS(cx=5_000_000, cy=4_000_000, r=3_000_000)
    i = NS(cx=6_999_999, cy=4_001_095, r=1_000_000)
    R, D_ = 2_000_000, 1_999_999 ** 2 + 1_095 ** 2
    assert (R - Fraction(69, 100)) ** 2 > D_ > (R - Fraction(71, 100)) ** 2      # 0.69 < g < 0.71 exactly
    assert nested_minimum(o, i, 0.71)[0] is None
    n, low = nested_minimum(o, i, 0.69)
    assert n is not None and 0 < low and (R - low) ** 2 >= D_                    # 0 < low <= g
    assert float(low) > 0.69
    assert 3_000_000 * (1 - math.cos(math.pi / n)) <= float(low) / 2 * (1 + 1e-9)
    assert 3_000_000 * (1 - math.cos(math.pi / (n - 1))) > float(low) / 2 * (1 - 1e-9)


# ----------------------------------------------------------------------------- nested pairs far from the origin
#
# The display draws in float pm. At an offset of 4e18 pm the floats' spacing is 512 pm, so a near-wall pair's
# n-gons, taken absolutely, can cross; the facet triangulation then refused the loops with ValueError. A face that
# the triangulation refuses so is triangulated again from its points taken relative to an exact integer origin
# (the middle of its loops' extent); a face refused both ways is refused by name (E-CONTRACT). Up to the 9e18 pm
# domain of the tests above, the display raises nothing but GeometryError.


def _far_pair(x0, gap=162):
    """pm: domain 4e9 x 3e9 x 2e9 from (x0, x0, 0); big r 1.4e9 at its centre holds small r 2e8, gap ``gap`` pm,
    toward the chord midpoint of big's n-gon of the nesting minimum (9,244 sides for 162 pm)."""
    w, h, z = 4 * 10 ** 9, 3 * 10 ** 9, 2 * 10 ** 9
    cx, cy, r_o, r_i = x0 + w // 2, x0 + h // 2, 1_400_000_000, 200_000_000
    d, theta = r_o - r_i - gap, math.pi / 9244
    feats = [_cyl("big", cx, cy, r_o, 0, z),
             _cyl("small", cx + round(d * math.cos(theta)), cy + round(d * math.sin(theta)), r_i, 0, z, "Al")]
    return C.s1.doc(feats, background="bg", unit="pm", domain=(x0, x0 + w, x0, x0 + h, 0, z), size="0.5 mm")


def negative_triangles(D):
    """The drawn triangles of the planar faces whose orientation on the drawn float vertices, taken exactly, is
    negative (folded over)."""
    bad = 0
    for f in D.faces:
        if f.shape != "plane":
            continue
        u, v = [i for i in range(3) if i != f._cut[1]]
        P = [(Fraction(float(p[u])), Fraction(float(p[v]))) for p in f.vertices]
        for a, b, c in f.triangles:
            if (P[b][0] - P[a][0]) * (P[c][1] - P[a][1]) - (P[b][1] - P[a][1]) * (P[c][0] - P[a][0]) < 0:
                bad += 1
    return bad


FAR = ("lies too far from the origin for its details in doubles: face ", " would be drawn folded. Move the geometry "
       "toward the origin or use a smaller length unit.")


def _assert_far_refusal(e, comp="c"):
    assert e.code == "E-CONTRACT" and e.path.startswith(f"geometry.components.{comp}.features[")
    assert str(e).startswith(f"component {comp!r}: cylinder ") and FAR[0] in str(e) and str(e).endswith(FAR[1])


@pytest.mark.parametrize("x0, drawn", [(0, True), (4 * 10 ** 18, False), (8 * 10 ** 18, False),
                                       (9 * 10 ** 18 - 4 * 10 ** 9, False)])
def test_a_near_wall_pair_far_from_the_origin_is_drawn_unfolded_or_refused(x0, drawn):
    """At x0 = 0 the pair is drawn with every planar triangle positively oriented and the small ring inside the big
    n-gon; further out the drawn floats fold the face (12, 218 and 1,088 negative triangles before the check), so
    the display refuses by name, at the big cylinder."""
    from simcase.geometry_document import GeometryError
    d = _far_pair(x0)
    assert _premesh(d) is None
    if drawn:
        D = shapes_of(d)
        assert negative_triangles(D) == 0 and nested_violations_named(D, "big", "small")[0] == 0
        return
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    _assert_far_refusal(err.value)
    assert err.value.path == "geometry.components.c.features[0]" and "cylinder 'big'" in str(err.value)


def _second_far(x0, k, n=9236, gap=162):
    """pm: domain 4e9 x 3e9 x 2e9 from (x0, x0, 0); big r 1.4e9 at its centre holds small r 2e8, gap ``gap`` pm,
    toward the midpoint of chord k of a ``n``-gon."""
    w, h, z = 4 * 10 ** 9, 3 * 10 ** 9, 2 * 10 ** 9
    cx, cy, r_o, r_i = x0 + w // 2, x0 + h // 2, 1_400_000_000, 200_000_000
    d, theta = r_o - r_i - gap, math.pi * (2 * k + 1) / n
    feats = [_cyl("big", cx, cy, r_o, 0, z),
             _cyl("small", cx + round(d * math.cos(theta)), cy + round(d * math.sin(theta)), r_i, 0, z, "Al")]
    return C.s1.doc(feats, background="bg", unit="pm", domain=(x0, x0 + w, x0, x0 + h, 0, z), size="0.5 mm")


def test_a_fold_the_absolute_triangulation_accepts_is_refused(monkeypatch):
    """x0 8e18, chord 3: meshloom triangulates the absolute floats without a refusal and the face folds (222
    negative triangles before the check); the display refuses by name."""
    import meshloom._core as core
    from simcase import geometry_display3d as G
    from simcase.geometry_document import GeometryError
    real, refused = core.triangulate_facet, []

    def counting(points, loops):
        try:
            return real(points, loops)
        except ValueError:
            refused.append(1)
            raise
    monkeypatch.setattr(core, "triangulate_facet", counting)
    G._clear_face_cache()
    d = _second_far(8 * 10 ** 18, 3)
    assert _premesh(d) is None
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    _assert_far_refusal(err.value)
    assert not refused


def _metre_scale_far():
    g = {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "m",
        "domain": {"xmin": "8898.18713376514", "xmax": "8898.187137293623", "ymin": "4449.09356688257",
                   "ymax": "4449.093570313562", "zmin": "0", "zmax": 3.15403e-07},
        "background": {"material": "bg"},
        "features": [
            {"name": "c0_0", "type": "cylinder", "cx": "8898.187135529381", "cy": "4449.093568598066",
             "r": 1.325221e-06, "zmin": "0", "zmax": "0.000000315403", "material": "Cu", "region": "c0_0"},
            {"name": "c0_1", "type": "cylinder", "cx": "8898.187135810715", "cy": "4449.093567547136",
             "r": 2.37264e-07, "zmin": "0", "zmax": 1.57701e-07, "material": "Al", "region": "c0_1"},
            {"name": "c0_2", "type": "cylinder", "cx": "8898.187135833772", "cy": "4449.093567347253",
             "r": 3.6055e-08, "zmin": "0", "zmax": 7.885e-08, "material": "W", "region": "c0_2"}]}}}
    return {"openphysics": "0.3", "geometry": g, "mesh": {"element_size": "0.5 um"}}


def test_a_micrometre_pair_8_9_km_from_the_origin_is_refused_by_name():
    """Unit m, about 8.9 km from the origin, a domain of about 3.5 um: the exact gap of c0_1 in c0_0 is above the
    tolerance but its g / 2 margin is below the floats' spacing there, so the drawn face folds (2 negative
    triangles before the check); build's pre-mesh path accepts it."""
    from simcase.geometry_document import GeometryError
    d = _metre_scale_far()
    assert _premesh(d) is None
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    _assert_far_refusal(err.value)


def test_a_face_the_triangulation_refuses_both_ways_is_refused_by_name(monkeypatch):
    import meshloom._core as core
    from simcase import geometry_display3d as G
    from simcase.geometry_document import GeometryError

    def refuse(points, loops):
        raise ValueError("loop edges 0-1 and 5-6 intersect")
    monkeypatch.setattr(core, "triangulate_facet", refuse)
    G._clear_face_cache()
    with pytest.raises(GeometryError) as err:
        shapes_of(nested_doc(1.0, 0.2, 0.1, 0.0, False))
    e = err.value
    assert (e.code, e.path) == ("E-CONTRACT", "geometry.components.c")
    assert str(e).startswith("component 'c': face ")
    assert str(e).endswith(" cannot be triangulated for display in absolute or in local coordinates (loop edges "
                           "0-1 and 5-6 intersect)")


# ----------------------------------------------------------------------------- the face bound at 16,000 and 16,001
#
# Two nested pairs side by side (pm: domain 4e9 x 2e9 x 1e8; outer r 9.5e8 at (1e9, 1e9) and (3e9, 1e9), inner
# r 1e8 at an offset (849,994,559, dy) from each): dy 3,000,093 needs n 8,000 and dy 3,000,105 needs n 8,001 (a gap of
# about 146.5 pm, the tolerance 134.2 pm). The z0 and z1 faces hold both outer circles: 16,000 raised sides in all is
# within NESTED_SIDES, 16,001 is refused. The faces' drawing is stubbed: the bound is decided before it.


def _bound_doc(dy_second):
    c0, c1, y, r_o, r_i, dx = 10 ** 9, 3 * 10 ** 9, 10 ** 9, 950_000_000, 100_000_000, 849_994_559
    feats = [{**_cyl("big0", c0, y, r_o, 0, 10 ** 8), "region": "big0"},
             {**_cyl("small0", c0 + dx, y + 3_000_093, r_i, 0, 10 ** 8, "Al"), "region": "small0"},
             {**_cyl("big1", c1, y, r_o, 0, 10 ** 8), "region": "big1"},
             {**_cyl("small1", c1 + dx, y + dy_second, r_i, 0, 10 ** 8, "Al"), "region": "small1"}]
    return C.s1.doc(feats, background="bg", unit="pm", domain=(0, 4 * 10 ** 9, 0, 2 * 10 ** 9, 0, 10 ** 8),
                    size="0.5 mm")


@pytest.mark.parametrize("dy_second, total, refused", [(3_000_093, 16_000, False), (3_000_105, 16_001, True)])
def test_the_face_bound_draws_16000_raised_sides_and_refuses_16001(dy_second, total, refused, monkeypatch):
    from simcase import geometry_display3d as G
    from simcase.geometry_document import GeometryError
    d = _bound_doc(dy_second)
    assert _premesh(d) is None
    monkeypatch.setattr(G, "_draw_polygon_face", _stub_draw())
    G._clear_face_cache()
    if refused:
        with pytest.raises(GeometryError) as err:
            shapes_of(d)
        assert f"has circles that nesting raises to {total} sides in all (the most: 'big1' at 8001 sides" \
            in str(err.value)
        assert str(err.value).endswith("display_shapes3d draws at most 16000 such sides on one face")
    else:
        D = shapes_of(d)
        sides = sorted(f.segments for f in D.faces if f.shape == "cylinder" and f.names[0].startswith("big"))
        assert sides == [8000, 8000] and sum(sides) == total
    G._clear_face_cache()


# ----------------------------------------------------------------------------- far documents, a set to re-run
#
# 100 frozen documents of one near-wall pair far from the origin (pm: the 4 x 3 x 2 mm domain of _second_far shifted
# by x0 log-uniform in [1e17, 9e18 - 4e9]; gap log-uniform in [170 pm, 1e5 pm], the tolerance being 161.6 pm; toward
# the midpoint of a chord of the pair's nesting n-gon or at random). Each one build's pre-mesh path accepts is drawn
# with 0 negative triangles and the small ring inside the big n-gon, or refused by name as too far from the origin;
# nothing else. All 100 with OPENPHYSICS_GEOMETRY3D_FULL=1, every 10th without.


def far_cases():
    import random
    from types import SimpleNamespace as NS
    from simcase.geometry_display3d import nested_minimum
    rng = random.Random(4_400_044)
    out = []
    for k in range(100):
        x0 = int(10 ** rng.uniform(17, math.log10(9 * 10 ** 18 - 4 * 10 ** 9)))
        gap = 10 ** rng.uniform(math.log10(170), 5)
        if k % 2 == 0:
            d = 1_200_000_000 - gap
            n = nested_minimum(NS(cx=0, cy=0, r=1_400_000_000), NS(cx=round(d), cy=0, r=200_000_000), 0)[0]
            theta = math.pi * (2 * rng.randrange(64) + 1) / n
        else:
            theta = rng.uniform(0, 2 * math.pi)
        out.append((x0, gap, theta))
    return out


def far_doc(case):
    x0, gap, theta = case
    w, h, z = 4 * 10 ** 9, 3 * 10 ** 9, 2 * 10 ** 9
    cx, cy, r_o, r_i = x0 + w // 2, x0 + h // 2, 1_400_000_000, 200_000_000
    d = r_o - r_i - gap
    feats = [_cyl("big", cx, cy, r_o, 0, z),
             _cyl("small", cx + round(d * math.cos(theta)), cy + round(d * math.sin(theta)), r_i, 0, z, "Al")]
    return C.s1.doc(feats, background="bg", unit="pm", domain=(x0, x0 + w, x0, x0 + h, 0, z), size="0.5 mm")


def test_far_documents_are_drawn_unfolded_or_refused_by_name(record_property):
    from simcase.geometry_document import GeometryError
    cases = far_cases() if FULL else far_cases()[::10]
    drawn, far, built, failures = 0, 0, 0, []
    for j, case in enumerate(cases):
        d = far_doc(case)
        b = _premesh(d)
        try:
            D = shapes_of(d)
        except GeometryError as e:
            if b is not None and (str(e), e.code, e.path) == (str(b), b.code, b.path):
                built += 1
            elif b is None and FAR[0] in str(e) and str(e).endswith(FAR[1]):
                far += 1
            else:
                failures.append((j, f"refusal neither build's nor the far one: {e}"))
            continue
        except Exception as e:                        # noqa: BLE001 - what this gate is for
            failures.append((j, f"{type(e).__name__}: {e}"))
            continue
        if b is not None:
            failures.append((j, f"drawn, build refuses: {b}"))
        neg, outside = negative_triangles(D), nested_violations_named(D, "big", "small")[0]
        if neg or outside:
            failures.append((j, f"{neg} negative triangles, {outside} inner vertices outside"))
        drawn += 1
    record_property("far", f"drawn {drawn}, refused far {far}, refused by build {built}")
    assert not failures, f"{len(failures)} failures, first {failures[:3]}"
    assert drawn + far + built == len(cases) == (100 if FULL else 10)


# ----------------------------------------------------------------------------- the exact decision against floats
#
# pm: domain 1e15 x 1e15 x 100,000,990,000,000 (tolerance 42,532,342.731... pm); big r 4e14 at (5e14, 5e14) holds
# small r 1e14 at an offset (299,999,957,467,651, 61,329,669). Its exact gap is below the tolerance by about 4e-5 pm,
# while the floats put it above (by 0.0188 pm as R - sqrt(D), and build's own hypot clearance accepts it). So the
# exact test calls the pair undrawable, build's pre-mesh checks refuse nothing, and the display draws the pair at
# the n of its exact gap's lower bound.

_EDGE = dict(L=10 ** 15, Z=100_000_990_000_000, c=5 * 10 ** 14, dx=299_999_957_467_651, dy=61_329_669)


def _edge_doc():
    e = _EDGE
    feats = [_cyl("big", e["c"], e["c"], 4 * 10 ** 14, 0, e["Z"]),
             _cyl("small", e["c"] + e["dx"], e["c"] + e["dy"], 10 ** 14, 0, e["Z"], "Al")]
    return C.s1.doc(feats, background="bg", unit="pm", domain=(0, e["L"], 0, e["L"], 0, e["Z"]), size="10 m")


def test_nested_minimum_does_not_decide_in_floats():
    from types import SimpleNamespace as NS
    from simcase.geometry_display3d import nested_minimum
    e = _EDGE
    tol = 3e-8 * math.sqrt(2 * float(e["L"]) ** 2 + float(e["Z"]) ** 2)
    R, D_ = 3 * 10 ** 14, e["dx"] ** 2 + e["dy"] ** 2
    assert (R - Fraction(tol)) ** 2 < D_                               # exact: g < tolerance
    assert float(R) - math.sqrt(D_) >= tol                             # floats: g >= tolerance
    found = nested_minimum(NS(cx=0, cy=0, r=4 * 10 ** 14), NS(cx=e["dx"], cy=e["dy"], r=10 ** 14), tol)
    assert found[0] is None and 0 < found[1] < tol


def test_a_pair_the_exact_test_calls_undrawable_and_build_accepts_is_drawn_at_its_n():
    from simcase import geometry_display3d as G
    d = _edge_doc()
    assert _premesh(d) is None
    D = shapes_of(d)
    big = [f for f in D.faces if f.shape == "cylinder" and "big.side" in f.names][0]
    assert big.segments > G.ring_segments(4 * 10 ** 14, D.length) and big.segments == 9635
    assert negative_triangles(D) == 0 and nested_violations_named(D, "big", "small") == (0, 0)


# ----------------------------------------------------------------------------- the folded-face check itself
#
# _negative_triangles takes the float determinant where its error bound settles the sign and the exact determinant
# of the same floats otherwise. Two hand-made triples near 1e18, each on the line y = x with one coordinate moved by
# one ulp: in the first the float determinant is negative but inside the bound (the exact half decides it); in the
# second the float determinant is positive and the exact one negative (trusting the float sign would miss it).

_INSIDE = ((5.057943870632477e+18, 5.057943870632477e+18), (4.08693007075922e+18, 4.08693007075922e+18),
           (3.8072839101614403e+18, 3.807283910161441e+18))
_WRONG = ((8.608823274427428e+18, 8.608823274427429e+18), (3.3455345605790915e+18, 3.3455345605790915e+18),
          (3.8129454146934743e+18, 3.812945414693475e+18))


def _float_and_exact(p):
    (ax, ay), (bx, by), (cx, cy) = p
    left, right = (bx - ax) * (cy - ay), (by - ay) * (cx - ax)
    F_ = [Fraction(t) for t in (ax, ay, bx, by, cx, cy)]
    exact = (F_[2] - F_[0]) * (F_[5] - F_[1]) - (F_[3] - F_[1]) * (F_[4] - F_[0])
    return left - right, abs(left) + abs(right), exact


@pytest.mark.parametrize("triple, float_sign", [(_INSIDE, -1), (_WRONG, 1)])
def test_negative_triangles_decides_near_collinear_floats_exactly(triple, float_sign):
    from simcase.geometry_display3d import _ORIENT_BOUND, _negative_triangles
    det, scale, exact = _float_and_exact(triple)
    assert exact < 0 and abs(det) <= _ORIENT_BOUND * scale and (det > 0) == (float_sign > 0)
    uv = np.array(triple, dtype=np.float64)
    assert _negative_triangles(uv, np.array([[0, 1, 2]])) == 1
    assert _negative_triangles(uv, np.array([[0, 2, 1]])) == 0


def test_a_face_triangulated_after_the_local_retry_is_checked_too(monkeypatch):
    """A stand-in makes meshloom refuse every absolute attempt, so every planar face of the x0 = 4e18 pair is
    triangulated from its local points; the face big.bottom / domain.z0 still folds on its drawn floats and is
    refused."""
    import meshloom._core as core
    from simcase import geometry_display3d as G
    from simcase.geometry_document import GeometryError
    real, calls = core.triangulate_facet, [0]

    def absolute_refused(points, loops):
        calls[0] += 1
        if calls[0] % 2:
            raise ValueError("stand-in: the absolute attempt is refused")
        return real(points, loops)
    monkeypatch.setattr(core, "triangulate_facet", absolute_refused)
    G._clear_face_cache()
    with pytest.raises(GeometryError) as err:
        shapes_of(_far_pair(4 * 10 ** 18))
    _assert_far_refusal(err.value)
    assert "face big.bottom, domain.z0 would be drawn folded" in str(err.value)
    G._clear_face_cache()


def test_a_folded_face_without_a_circle_is_refused_at_the_component(monkeypatch):
    """No document reaches it today (beside a general cylinder only boxes, slab layers and rect extrudes are
    taken): a stand-in reports a face of straight edges only as folded; the display refuses at the component."""
    from simcase import geometry_display3d as G
    from simcase.geometry_document import GeometryError
    real = G._draw_polygon_face

    def fold_straight_faces(axis, coord, loops, ns):
        if not any(lp[0] == "circle" for lp in loops):
            raise G._Folded()
        return real(axis, coord, loops, ns)
    monkeypatch.setattr(G, "_draw_polygon_face", fold_straight_faces)
    G._clear_face_cache()
    d = C.s1.doc([_box("b", 0, 1, 0, 3, 0, 2), _cyl("v", 2.5, 1.5, 0.5, 0, 2), _cyl("w", 3.5, 0.5, 0.2, 0, 2)],
                 background="bg", **_MM)
    with pytest.raises(GeometryError) as err:
        shapes_of(d)
    e = err.value
    assert (e.code, e.path) == ("E-CONTRACT", "geometry.components.c")
    assert str(e).startswith("component 'c': face ") and str(e).endswith(
        " lies too far from the origin for its details in doubles and would be drawn folded. Move the geometry "
        "toward the origin or use a smaller length unit.")
    G._clear_face_cache()


def test_a_triangle_collapsed_to_zero_area_is_not_counted_as_folded():
    """Only a triangle turned over refuses: three floats near 1e18 exactly on y = x (zero area; the float
    determinant is inside the bound, so the exact half decides) count 0 in both orientations and both orders."""
    from simcase.geometry_display3d import _negative_triangles
    a, b = 5.057943870632477e+18, 4.08693007075922e+18
    c = float(np.nextafter(3.8072839101614403e+18, np.inf))
    for triple in (((a, a), (b, b), (c, c)), ((a, a), (c, c), (b, b))):
        det, scale, exact = _float_and_exact(triple)
        assert exact == 0
        uv = np.array(triple, dtype=np.float64)
        assert _negative_triangles(uv, np.array([[0, 1, 2], [0, 2, 1]])) == 0


# ---- the drawn circles are the same on every platform ---------------------------------------------

def test_the_drawn_unit_circle_is_correctly_rounded():
    """cos and sin of the angles 2 pi k / n are each the double nearest the exact value (mpmath at 200 bits), so a
    libm that rounds differently (macOS, Windows, or Linux for 85 values at n 48 to 256) draws the same n-gon."""
    mp = pytest.importorskip("mpmath")
    from simcase import geometry_display3d as G
    mp.mp.prec = 200
    for n in (48, 51, 76, 96, 101, 183, 256):
        cos, sin = G._unit_circle(n)
        t = 2 * math.pi * np.arange(n) / n
        assert [float(mp.cos(mp.mpf(float(x)))) for x in t] == cos.tolist(), n
        assert [float(mp.sin(mp.mpf(float(x)))) for x in t] == sin.tolist(), n


def test_a_ring_does_not_depend_on_numpys_cos_and_sin(monkeypatch):
    """numpy's cos and sin moved by one ulp (as another libm may round) leave a drawn ring as it was."""
    from simcase import geometry_display3d as G
    before = G._ring(0.25, -1.5, 3.0, 96).copy()
    up = lambda f: (lambda x, *a, **k: np.nextafter(f(x, *a, **k), np.inf))
    monkeypatch.setattr(G.np, "cos", up(np.cos))
    monkeypatch.setattr(G.np, "sin", up(np.sin))
    G._UNIT_CIRCLES.clear()
    assert np.array_equal(G._ring(0.25, -1.5, 3.0, 96), before)
