# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.view_factors_2d against the registered criteria (HQ work/openphysics-galerkin-thermal-radiation.md, B).

(a) Howell catalogue formulas, transcribed here independently of the module (web edition read 2026-12-07,
    https://www.thermalradiation.net/sectionc/C-<n>.html; formulas only): relative 1e-13.
(b) reciprocity and enclosure row sums: 1e-12.
(c) the independent double integral of tests/_support/view_factor_quadrature.py (visibility exact, split at the
    shadow boundaries): relative 1e-9 (absolute 1e-12 below F = 1e-3); its own orders n and 2n agree to 1e-12.
(d) limits; (e) refusals.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from refsol import view_factors_2d as vf
from view_factor_quadrature import Arc, Segment, view_factor

PI = math.pi


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12): purely relative unless abs is given."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)


def _idx(result, a, b):
    return result.view_factor[result.surfaces.index(a), result.surfaces.index(b)]


# ---- (a) the catalogue, transcribed --------------------------------------------------------------------------

def c1(H):
    return math.sqrt(1.0 + H * H) - H


def c2(B, C):
    return (math.sqrt((B + C) ** 2 + 4.0) - math.sqrt((C - B) ** 2 + 4.0)) / (2.0 * B)


def c4(alpha):
    return 1.0 - math.sin(alpha / 2.0)


def c5a(A, alpha):
    return (A + 1.0 - math.sqrt(A * A + 1.0 - 2.0 * A * math.cos(alpha))) / 2.0


def c62(B1, B2):
    return (math.atan(B1) - math.atan(B2)) / (2.0 * PI)


def c65(R):
    return 1.0 - (2.0 / PI) * (math.sqrt(1.0 - R * R) + R * math.asin(R))


def c67(E, a1, a2):
    # tan^-1 read on its continuous branch: add pi each time alpha/2 passes pi/2
    def term(alpha):
        x = alpha / 2.0
        return math.atan((1.0 + E) / (1.0 - E) * math.tan(x)) + PI * math.floor((x + PI / 2.0) / PI)
    return ((a2 - a1) / 2.0 + term(a2) - term(a1)) / (2.0 * PI)


def c68(X):
    return (math.sqrt(X * X - 1.0) + math.asin(1.0 / X) - X) / PI


def c69(R, S):
    C = 1.0 + R + S
    return (PI + math.sqrt(C * C - (R + 1.0) ** 2) - math.sqrt(C * C - (R - 1.0) ** 2)
            + (R - 1.0) * math.acos(R / C - 1.0 / C) - (R + 1.0) * math.acos(R / C + 1.0 / C)) / (2.0 * PI)


@pytest.mark.parametrize("R", [0.1, 0.5, 0.9])
def test_a_concentric_cylinders_c63(R):
    f = vf.concentric_cylinders(radius=(R, 1.0))
    assert f.view_factor[0, 0] == 0.0
    assert f.view_factor[0, 1] == _approx(1.0, rel=1e-13)
    assert f.view_factor[1, 0] == _approx(R, rel=1e-13)
    assert f.view_factor[1, 1] == _approx(1.0 - R, rel=1e-13)


@pytest.mark.parametrize("R", [0.2, 0.7])
def test_a_half_circle_c64_c65(R):
    f = vf.concentric_arc(radius=(R, 1.0), arc_angle=PI)
    assert _idx(f, "cylinder", "arc") == _approx(0.5, rel=1e-13)                  # C-64
    assert _idx(f, "arc", "arc") == _approx(c65(R), rel=1e-13)                    # C-65


@pytest.mark.parametrize("E", [0.0, 0.3, 0.6])
@pytest.mark.parametrize("arc", [(0.3, 1.9), (2.5, 4.0), (0.0, 2.0 * PI)])
def test_a_eccentric_cylinder_c67(E, arc):
    f = vf.eccentric_cylinder_arc(radius=(0.3, 1.0), offset=E, arc_angle=arc)
    assert f.view_factor[0] == _approx(c67(E, *arc), rel=1e-13)


@pytest.mark.parametrize("X", [1.05, 2.0, 10.0])
def test_a_equal_parallel_cylinders_c68(X):
    f = vf.parallel_cylinders(radius=(1.0, 1.0), gap=2.0 * (X - 1.0))
    assert f.view_factor[0] == _approx(c68(X), rel=1e-13)
    assert f.view_factor[1] == _approx(c68(X), rel=1e-13)
    assert c69(1.0, 2.0 * (X - 1.0)) == _approx(c68(X), rel=1e-13)               # C-68 is C-69 at R = 1


@pytest.mark.parametrize("R, S", [(2.0, 0.5), (0.3, 3.0)])
def test_a_unequal_parallel_cylinders_c69(R, S):
    f = vf.parallel_cylinders(radius=(1.0, R), gap=S)
    assert f.view_factor[0] == _approx(c69(R, S), rel=1e-13)


@pytest.mark.parametrize("B1, B2", [(3.0, 1.0), (2.0, -1.0), (0.5, -4.0)])
def test_a_cylinder_to_strip_c62(B1, B2):
    f = vf.cylinder_strip(radius=0.5, separation=1.0, offset=(B2, B1))
    assert f.view_factor[0] == _approx(c62(B1, B2), rel=1e-13)


@pytest.mark.parametrize("H", [0.1, 1.0, 10.0])
def test_a_opposed_strips_c1(H):
    f = vf.parallel_strips(length=(1.0, 1.0), separation=H, offset=0.0)
    assert _idx(f, "strip_1", "strip_2") == _approx(c1(H), rel=1e-13)
    assert _idx(f, "strip_2", "strip_1") == _approx(c1(H), rel=1e-13)


@pytest.mark.parametrize("B, C", [(1.0, 2.0), (0.5, 3.0)])
def test_a_centred_strips_c2(B, C):
    f = vf.parallel_strips(length=(B, C), separation=1.0, offset=0.0)
    assert _idx(f, "strip_1", "strip_2") == _approx(c2(B, C), rel=1e-13)


@pytest.mark.parametrize("alpha", [PI / 6, PI / 2, 5 * PI / 6])
def test_a_equal_wedge_c4(alpha):
    f = vf.wedge(length=(1.0, 1.0), included_angle=alpha)
    assert _idx(f, "plate_1", "plate_2") == _approx(c4(alpha), rel=1e-13)


@pytest.mark.parametrize("A, alpha", [(0.4, PI / 3), (2.5, 2 * PI / 3)])
def test_a_unequal_wedge_c5a(A, alpha):
    # direction fixed by (c) before (a): A = a/b, A1 (length b) -> A2 (length a); plate_1 = A1
    b = 1.0
    f = vf.wedge(length=(b, A * b), included_angle=alpha)
    assert _idx(f, "plate_1", "plate_2") == _approx(c5a(A, alpha), rel=1e-13)


# ---- (b) reciprocity and enclosure sums --------------------------------------------------------------------------

def _enclosures():
    for R in (0.1, 0.5, 0.9):
        yield vf.concentric_cylinders(radius=(R, 1.0))
    for R in (0.2, 0.5, 0.7):
        for beta in (PI / 3, 2 * PI / 3 - 1e-3, 2 * PI / 3, 2 * PI / 3 + 1e-3, PI, 4 * PI / 3, 5 * PI / 3, 2 * PI):
            yield vf.concentric_arc(radius=(R, 1.0), arc_angle=beta)
    for H in (0.1, 1.0, 10.0):
        yield vf.parallel_strips(length=(1.0, 1.0), separation=H, offset=0.0)
    for B, C in ((1.0, 2.0), (0.5, 3.0)):
        yield vf.parallel_strips(length=(B, C), separation=1.0, offset=0.0)
    yield vf.parallel_strips(length=(1.0, 2.0), separation=0.7, offset=0.9)
    yield vf.parallel_strips(length=(1.0, 0.5), separation=0.3, offset=-2.0)
    for alpha in (PI / 6, PI / 2, 5 * PI / 6):
        yield vf.wedge(length=(1.0, 1.0), included_angle=alpha)
    for A, alpha in ((0.4, PI / 3), (2.5, 2 * PI / 3)):
        yield vf.wedge(length=(1.0, A), included_angle=alpha)
    for w, h, a, x0, y0 in VF7_INSIDE:
        yield vf.strips_with_cylinder_enclosure(length=w, separation=h, radius=a, position=(x0, y0))


VF7_CASES = [(2.0, 1.0, 0.2, 0.0, 0.0), (2.0, 1.0, 0.35, 0.4, 0.1), (1.0, 2.0, 0.3, 0.8, -0.5),
             (3.0, 1.0, 0.45, -0.2, 0.0), (2.0, 1.0, 0.05, 1.5, 0.0)]
VF7_INSIDE = [c for c in VF7_CASES if abs(c[3]) + c[2] < c[0] / 2]


def test_b_reciprocity_and_row_sums():
    count = 0
    for f in _enclosures():
        lf = f.perimeter[:, None] * f.view_factor
        scale = np.maximum(np.abs(lf), np.abs(lf.T))
        mask = scale > 0
        assert np.max(np.abs(lf - lf.T)[mask] / scale[mask]) <= 1e-12, f.surfaces
        rows = f.view_factor.sum(axis=1)
        assert np.max(np.abs(rows - 1.0)) <= 1e-12, (f.surfaces, rows)
        assert np.all(f.view_factor >= -1e-15) and np.all(f.view_factor <= 1.0 + 1e-15)
        count += 1
    assert count == 3 + 24 + 3 + 2 + 2 + 3 + 2 + len(VF7_INSIDE) and len(VF7_INSIDE) == 3


@pytest.mark.parametrize("E", [0.0, 0.3, 0.6])
def test_b_pairs_reciprocity_and_closing_arcs(E):
    cuts = [0.0, 0.3, 1.9, 2.5, 4.0, 2.0 * PI]
    total = 0.0
    for a1, a2 in zip(cuts[:-1], cuts[1:]):
        f = vf.eccentric_cylinder_arc(radius=(0.3, 1.0), offset=E, arc_angle=(a1, a2))
        assert f.perimeter[0] * f.view_factor[0] == _approx(f.perimeter[1] * f.view_factor[1], rel=1e-12)
        total += f.view_factor[0]
    assert abs(total - 1.0) <= 1e-12
    for f in (vf.parallel_cylinders(radius=(1.0, 2.0), gap=0.5), vf.cylinder_strip(radius=0.5, separation=1.0,
                                                                                  offset=(-1.0, 2.0))):
        assert f.perimeter[0] * f.view_factor[0] == _approx(f.perimeter[1] * f.view_factor[1], rel=1e-12)


# ---- (c) the independent double integral ---------------------------------------------------------------------

def _check(value, source, target, discs=(), label=""):
    lo = view_factor(source, target, discs, order=32)
    hi = view_factor(source, target, discs, order=64)
    assert abs(hi - lo) <= 1e-12, (label, lo, hi)
    print(f"(c) {label}: |closed - integral| = {abs(value - hi):.1e}, orders {abs(hi - lo):.1e}")
    if abs(hi) < 1e-3:
        assert abs(value - hi) <= 1e-12, (label, value, hi)
    else:
        assert value == _approx(hi, rel=1e-9), label
    return hi


def _outer_arc(r, th0, th1):
    return Arc((0.0, 0.0), r, th0, th1, inward=True)


@pytest.mark.parametrize("beta", [PI / 3, 2 * PI / 3 - 1e-3, 2 * PI / 3, 2 * PI / 3 + 1e-3, PI, 4 * PI / 3, 5 * PI / 3])
def test_c_concentric_arc(beta):
    r1, r2 = 0.5, 1.0
    f = vf.concentric_arc(radius=(r1, r2), arc_angle=beta)
    arc, opening = _outer_arc(r2, 0.0, beta), _outer_arc(r2, beta, 2 * PI)
    cyl = Arc((0.0, 0.0), r1, 0.0, 2 * PI, inward=False)
    disc = [((0.0, 0.0), r1)]
    _check(_idx(f, "arc", "arc"), arc, arc, disc, "arc-arc")
    _check(_idx(f, "arc", "opening"), arc, opening, disc, "arc-opening")
    _check(_idx(f, "arc", "cylinder"), arc, cyl, (), "arc-cylinder")
    _check(_idx(f, "cylinder", "arc"), cyl, arc, (), "cylinder-arc")


def test_c_eccentric_cylinder():
    e, rc, r, (a1, a2) = 0.3, 0.3, 1.0, (0.3, 1.9)
    f = vf.eccentric_cylinder_arc(radius=(rc, r), offset=e, arc_angle=(a1, a2))
    # circle centre at (e, 0); the angle alpha points along (-cos alpha, sin alpha) = polar angle pi - alpha
    arc = Arc((e, 0.0), r, PI - a2, PI - a1, inward=True)
    cyl = Arc((0.0, 0.0), rc, 0.0, 2 * PI, inward=False)
    _check(f.view_factor[0], cyl, arc, (), "cylinder-arc")
    _check(f.view_factor[1], arc, cyl, (), "arc-cylinder")


@pytest.mark.parametrize("r2, s", [(1.0, 2.0), (2.0, 0.5)])
def test_c_parallel_cylinders(r2, s):
    f = vf.parallel_cylinders(radius=(1.0, r2), gap=s)
    c1_ = Arc((0.0, 0.0), 1.0, -PI, PI, inward=False)
    c2_ = Arc((1.0 + r2 + s, 0.0), r2, 0.0, 2 * PI, inward=False)
    _check(f.view_factor[0], c1_, c2_, (), "1-2")


@pytest.mark.parametrize("B1, B2", [(3.0, 1.0), (2.0, -1.0), (0.5, -4.0)])
def test_c_cylinder_strip(B1, B2):
    f = vf.cylinder_strip(radius=0.5, separation=1.0, offset=(B2, B1))
    cyl = Arc((0.0, 0.0), 0.5, -PI, PI, inward=False)
    strip = Segment((B2, -1.0), (B1, -1.0))
    _check(f.view_factor[0], cyl, strip, (), "cylinder-strip")
    _check(f.view_factor[1], strip, cyl, (), "strip-cylinder")


def test_c_offset_strips_and_wedge():
    w1, w2, h, x = 1.0, 2.0, 0.7, 0.9
    f = vf.parallel_strips(length=(w1, w2), separation=h, offset=x)
    s1 = Segment((-w1 / 2, 0.0), (w1 / 2, 0.0))
    s2 = Segment((x + w2 / 2, h), (x - w2 / 2, h))
    _check(_idx(f, "strip_1", "strip_2"), s1, s2, (), "strip_1-strip_2")
    left = Segment((x - w2 / 2, h), (-w1 / 2, 0.0))
    _check(_idx(f, "strip_1", "opening_left"), s1, left, (), "strip_1-left")
    a, b, alpha = 1.0, 0.6, 1.1
    g = vf.wedge(length=(a, b), included_angle=alpha)
    p1 = Segment((0.0, 0.0), (a, 0.0))
    p2 = Segment((b * math.cos(alpha), b * math.sin(alpha)), (0.0, 0.0))
    _check(_idx(g, "plate_1", "plate_2"), p1, p2, (), "plate_1-plate_2")


def _rectangle(w, h):
    A, B, C, D = (-w / 2, -h / 2), (w / 2, -h / 2), (w / 2, h / 2), (-w / 2, h / 2)
    return {"bottom": Segment(A, B), "opening_right": Segment(B, C), "top": Segment(C, D), "opening_left": Segment(D, A)}


@pytest.mark.parametrize("w, h, a, x0, y0", VF7_CASES)
def test_c_strips_with_cylinder(w, h, a, x0, y0):
    f = vf.strips_with_cylinder(length=w, separation=h, radius=a, position=(x0, y0))
    sides = _rectangle(w, h)
    disc = [((x0, y0), a)]
    _check(f.view_factor[0], sides["bottom"], sides["top"], disc, "bottom-top")
    _check(f.view_factor[1], sides["top"], sides["bottom"], disc, "top-bottom")


def test_c_strips_with_cylinder_enclosure_added_check():
    # added check (beyond the registered five): the adjacent sides and the cylinder of an enclosure case
    w, h, a, x0, y0 = 2.0, 1.0, 0.35, 0.4, 0.1
    f = vf.strips_with_cylinder_enclosure(length=w, separation=h, radius=a, position=(x0, y0))
    sides = _rectangle(w, h)
    disc = [((x0, y0), a)]
    cyl = Arc((x0, y0), a, -PI, PI, inward=False)
    for i, j in (("bottom", "opening_left"), ("bottom", "opening_right"), ("opening_left", "opening_right"),
                 ("top", "opening_right")):
        _check(_idx(f, i, j), sides[i], sides[j], disc, f"{i}-{j}")
    _check(_idx(f, "bottom", "cylinder"), sides["bottom"], cyl, (), "bottom-cylinder")
    _check(_idx(f, "cylinder", "opening_left"), cyl, sides["opening_left"], (), "cylinder-left")


def test_c_strips_outside_the_rectangle_equal_the_free_strips():
    for w, h, a, x0, y0 in VF7_CASES[2::2]:
        if abs(x0) - a >= w / 2:
            free = vf.parallel_strips(length=(w, w), separation=h, offset=0.0)
            f = vf.strips_with_cylinder(length=w, separation=h, radius=a, position=(x0, y0))
            assert f.view_factor[0] == _approx(_idx(free, "strip_1", "strip_2"), rel=1e-13)


# ---- (d) limits ------------------------------------------------------------------------------------------------

def test_d_touching_cylinders(record_property):
    touch = (PI / 2 - 1.0) / PI
    near = vf.parallel_cylinders(radius=(1.0, 1.0), gap=1e-8).view_factor[0]
    record_property("equal_gap_1e-8_difference", abs(near - touch))
    print(f"VF4 s/r = 1e-8: |F - (pi/2 - 1)/pi| = {abs(near - touch):.3e}")
    assert abs(near - touch) <= 1e-6
    assert vf.parallel_cylinders(radius=(1.0, 1.0), gap=0.0).view_factor[0] == _approx(touch, rel=1e-13)
    zero = vf.parallel_cylinders(radius=(1.0, 2.0), gap=0.0).view_factor[0]
    assert zero == _approx(c69(2.0, 0.0), rel=1e-13)
    near2 = vf.parallel_cylinders(radius=(1.0, 2.0), gap=1e-8).view_factor[0]
    print(f"VF4 (1, 2) s = 1e-8: |F - F(0)| = {abs(near2 - zero):.3e}")
    assert abs(near2 - zero) <= 1e-6


@pytest.mark.parametrize("r2", [1.0, 2.0])
def test_d_distant_cylinders(r2):
    errs = []
    for d in (100.0, 200.0, 400.0):
        f = vf.parallel_cylinders(radius=(1.0, r2), gap=d - 1.0 - r2).view_factor[0]
        errs.append(abs(f * PI * d / r2 - 1.0))
    assert errs[0] / errs[1] >= 3.5 and errs[1] / errs[2] >= 3.5, errs


def test_d_strips_close_and_far():
    f = vf.parallel_strips(length=(1.0, 1.0), separation=1e-8, offset=0.0)
    assert 1.0 - _idx(f, "strip_1", "strip_2") <= 1e-8
    e = [abs(_idx(vf.parallel_strips(length=(1.0, 2.0), separation=h, offset=0.9), "strip_1", "strip_2") - 0.6)
         for h in (1e-4, 1e-6)]
    assert e[0] / e[1] >= 50.0, e
    errs = []
    for h in (100.0, 200.0, 400.0):
        f = vf.parallel_strips(length=(1.0, 1.0), separation=h, offset=0.0)
        errs.append(abs(_idx(f, "strip_1", "strip_2") * 2.0 * h / 1.0 - 1.0))
    assert errs[0] / errs[1] >= 3.5 and errs[1] / errs[2] >= 3.5, errs


@pytest.mark.parametrize("a, b", [(1.0, 0.6), (0.6, 1.0)])
def test_d_wedge_limits(a, b):
    closed = vf.wedge(length=(a, b), included_angle=1e-6)
    assert abs(_idx(closed, "plate_1", "plate_2") - min(a, b) / a) <= 1e-10
    flat = vf.wedge(length=(a, b), included_angle=PI - 1e-6)
    assert _idx(flat, "plate_1", "plate_2") <= 1e-10


def test_d_wide_strip_and_plane():
    a = 1.0
    f = vf.cylinder_strip(radius=0.5, separation=a, offset=(-1e8 * a, 1e8 * a))
    assert abs(f.view_factor[0] - 0.5) <= 1e-7
    plane = vf.cylinder_strip(radius=0.5, separation=a)
    assert plane.view_factor[0] == 0.5 and plane.view_factor[1] == 0.0 and math.isinf(plane.perimeter[1])


def _small_disc_differences():
    free = c1(1.0 / 2.0)
    return [abs(vf.strips_with_cylinder(length=2.0, separation=1.0, radius=a, position=(0.0, 0.0)).view_factor[0]
                - free) for a in (0.1, 0.05, 0.025)]


def test_d_small_disc_preregistered_halving():
    # registered (d) VF7: (w, h) = (2, 1), centred disc, a = 0.1, 0.05, 0.025: the difference from the free strips
    # (C-1) at most halves each time. Unmet: measured ratios 0.5105 and 0.5052 (the blocked measure is concave in
    # a); kept as registered, see test_d_small_disc_added_check.
    diffs = _small_disc_differences()
    assert diffs[1] <= 0.5 * diffs[0] and diffs[2] <= 0.5 * diffs[1], diffs


def test_d_small_disc_added_check():
    # added check (after the registered halving test, which is unmet): a small centred disc removes the lines
    # through it, measure 2a times the angle 2 atan(w/h) of the directions through the centre that meet both
    # strips, so the difference is a 2 atan(w/h)/w (1 + O(a)); the relative correction halves with a.
    w, h = 2.0, 1.0
    lead = [a * 2.0 * math.atan(w / h) / w for a in (0.1, 0.05, 0.025)]
    rel = [abs(d / l - 1.0) for d, l in zip(_small_disc_differences(), lead)]
    print(f"VF7 a -> 0: differences {_small_disc_differences()}, relative to the first order {rel}")
    assert rel[0] / rel[1] >= 1.8 and rel[1] / rel[2] >= 1.8 and rel[2] <= 0.02, rel


def test_d_strips_with_cylinder_limits():
    blocked = vf.strips_with_cylinder(length=0.8, separation=1.0, radius=0.5 - 1e-9, position=(0.0, 0.0))
    assert abs(blocked.view_factor[0]) <= 1e-12
    w, a = 2.0, 0.2
    target = (1.0 - 2.0 * a / w) ** 2
    errs = []
    for ratio in (250.0, 500.0, 1000.0):
        h = ratio * w
        f = vf.strips_with_cylinder(length=w, separation=h, radius=a, position=(0.0, 0.0)).view_factor[0]
        errs.append(abs(f / c1(h / w) - target))
    print(f"VF7 h -> inf: |F/F_free - (1 - 2a/w)^2| = {errs}")
    assert errs[0] > errs[1] > errs[2] and errs[2] <= 1e-3, errs


def test_d_arc_limits():
    f = vf.concentric_arc(radius=(0.5, 1.0), arc_angle=1e-6)
    assert 0.0 <= _idx(f, "arc", "arc") <= 1e-12
    g = vf.concentric_arc(radius=(1e-9, 1.0), arc_angle=PI)
    assert abs(_idx(g, "arc", "arc") - (1.0 - 2.0 / PI)) <= 1e-8


# ---- (e) refusals ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("call", [
    lambda: vf.concentric_cylinders(radius=(0.0, 1.0)),
    lambda: vf.concentric_cylinders(radius=(1.0, 1.0)),
    lambda: vf.concentric_cylinders(radius=(-1.0, 1.0)),
    lambda: vf.concentric_arc(radius=(0.5, 1.0), arc_angle=0.0),
    lambda: vf.concentric_arc(radius=(0.5, 1.0), arc_angle=2 * PI + 1e-9),
    lambda: vf.concentric_arc(radius=(0.5, 1.0), arc_angle=float("nan")),
    lambda: vf.eccentric_cylinder_arc(radius=(0.3, 1.0), offset=0.7, arc_angle=(0.0, 1.0)),
    lambda: vf.eccentric_cylinder_arc(radius=(0.3, 1.0), offset=-0.1, arc_angle=(0.0, 1.0)),
    lambda: vf.eccentric_cylinder_arc(radius=(0.3, 1.0), offset=0.1, arc_angle=(1.0, 0.5)),
    lambda: vf.eccentric_cylinder_arc(radius=(0.3, 1.0), offset=0.1, arc_angle=(0.0, 7.0)),
    lambda: vf.parallel_cylinders(radius=(1.0, 1.0), gap=-1e-3),
    lambda: vf.parallel_cylinders(radius=(0.0, 1.0), gap=1.0),
    lambda: vf.cylinder_strip(radius=1.0, separation=1.0, offset=(0.0, 1.0)),
    lambda: vf.cylinder_strip(radius=0.5, separation=1.0, offset=(1.0, 0.0)),
    lambda: vf.cylinder_strip(radius=0.5, separation=1.0, offset=(-math.inf, math.inf)),
    lambda: vf.parallel_strips(length=(1.0, 0.0), separation=1.0, offset=0.0),
    lambda: vf.parallel_strips(length=(1.0, 1.0), separation=0.0, offset=0.0),
    lambda: vf.wedge(length=(1.0, 1.0), included_angle=0.0),
    lambda: vf.wedge(length=(1.0, 1.0), included_angle=PI),
    lambda: vf.wedge(length=(1.0, -1.0), included_angle=1.0),
    lambda: vf.strips_with_cylinder(length=2.0, separation=1.0, radius=0.3, position=(0.0, 0.25)),
    lambda: vf.strips_with_cylinder(length=2.0, separation=1.0, radius=0.5, position=(0.0, 0.0)),
    lambda: vf.strips_with_cylinder_enclosure(length=2.0, separation=1.0, radius=0.3, position=(0.8, 0.0)),
    lambda: vf.concentric_cylinders(radius=(True, 1.0)),
    lambda: vf.wedge(length=(1.0, 1.0, 1.0), included_angle=1.0),
])
def test_e_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: vf.concentric_cylinders(radius=("1 mm", 1.0)),
    lambda: vf.concentric_arc(radius=(0.5, 1.0), arc_angle="90 deg"),
    lambda: vf.parallel_cylinders(radius=(1.0, 1.0), gap="1 mm"),
    lambda: vf.cylinder_strip(radius=0.5, separation="1 m"),
    lambda: vf.wedge(length=(1.0, 1.0), included_angle="60 deg"),
    lambda: vf.strips_with_cylinder(length=2.0, separation=1.0, radius=0.2, position=("0 m", 0.0)),
])
def test_e_text_is_refused(call):
    with pytest.raises(TypeError):
        call()
