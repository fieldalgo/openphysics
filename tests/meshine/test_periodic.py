# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``generate(periodic=...)``: opposite sides with the same nodes.

The criteria PM2-PM4, PM8 and PM10 were registered before the option existed. The references are independent of the
mesher: exact polygon areas, the translation itself and the requested angle. The 200 drawn cells of
``periodic_cells.py`` are meshed through documents in tests/simcase/test_periodic_cells.py. The sharp corners on a
side were added afterwards (post hoc): the first version did not finish 14 of 120 such inputs, and the registered
cells do not contain them.
"""

import numpy as np
import pytest

from meshine import Circle, Domain, box_sides, generate, rectangle
from meshine import MeshInputError

SIDES = [("left", "right"), ("bottom", "top")]
UNIT = box_sides(0, 1, 0, 1)


def side(mesh, name):
    return mesh.nodes[np.unique(mesh.boundary_edges[name])]


def matches_exactly(mesh, lo=(0.0, 0.0), hi=(1.0, 1.0)):
    """Both pairs of box sides hold the same doubles along the side, and lie on the box exactly."""
    for one, two, axis in (("left", "right", 0), ("bottom", "top", 1)):
        a, b = side(mesh, one), side(mesh, two)
        assert np.all(a[:, axis] == lo[axis]) and np.all(b[:, axis] == hi[axis])
        assert np.array_equal(np.sort(a[:, 1 - axis]), np.sort(b[:, 1 - axis]))
        assert {lo[1 - axis], hi[1 - axis]} <= set(a[:, 1 - axis])          # the corners


def smallest_angle(mesh):
    p = mesh.nodes[mesh.triangles]
    out = []
    for k in range(3):
        u, v = p[:, (k + 1) % 3] - p[:, k], p[:, (k + 2) % 3] - p[:, k]
        out.append(np.arctan2(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]), (u * v).sum(axis=1)))
    return float(np.degrees(np.min(out)))


def areas(mesh):
    p = mesh.nodes[mesh.triangles]
    a = 0.5 * ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
               - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    return np.array([a[mesh.regions == i].sum() for i in range(len(mesh.region_names))])


def polygon_area(loop):
    x, y = np.array(loop, dtype=float).T
    return 0.5 * float(x @ np.roll(y, -1) - y @ np.roll(x, -1))


def off_centre(size=0.1):
    d, c = Domain(size), Circle((0.42, 0.55), 0.2)
    return d.add_region("matrix", rectangle(0, 0, 1, 1), holes=[c]).add_region("fibre", c)


def one_sided(size=0.1):
    """A box on the left side alone, a triangle on the bottom alone; every vertex lies on one side only."""
    box = [(0, 0.3), (0.2, 0.3), (0.2, 0.57), (0, 0.57)]
    tri = [(0.55, 0), (0.8, 0), (0.7, 0.2)]
    matrix = [(0, 0), (0.55, 0), (0.7, 0.2), (0.8, 0), (1, 0), (1, 1), (0, 1), (0, 0.57), (0.2, 0.57), (0.2, 0.3), (0, 0.3)]
    d = Domain(size)
    for name, loop in (("matrix", matrix), ("box", box), ("tri", tri)):
        d.add_region(name, loop)
    return d, [polygon_area(loop) for loop in (matrix, box, tri)]


def test_an_off_centre_circle_that_does_not_pair_by_itself():
    plain = generate(off_centre(0.0537), UNIT)
    mesh = generate(off_centre(0.0537), UNIT, periodic=SIDES)
    assert not np.array_equal(np.sort(side(plain, "left")[:, 1]), np.sort(side(plain, "right")[:, 1])) \
        or not np.array_equal(np.sort(side(plain, "bottom")[:, 0]), np.sort(side(plain, "top")[:, 0]))
    matches_exactly(mesh)
    assert smallest_angle(mesh) >= 28.0
    assert len(mesh.triangles) <= 1.5 * len(plain.triangles)
    rim = mesh.nodes[np.unique(mesh.interfaces[next(iter(mesh.interfaces))])]
    assert np.max(np.abs(np.hypot(*(rim - [0.42, 0.55]).T) / 0.2 - 1)) <= 1e-12


@pytest.mark.parametrize("size", [0.2, 0.05])
def test_a_vertex_on_one_side_only_is_put_on_both(size):
    domain, exact = one_sided(size)
    mesh = generate(domain, UNIT, periodic=SIDES)
    matches_exactly(mesh)
    assert {0.3, 0.57} <= set(side(mesh, "right")[:, 1]) and {0.55, 0.8} <= set(side(mesh, "top")[:, 0])
    assert np.max(np.abs(areas(mesh) / exact - 1)) <= 1e-12
    assert smallest_angle(mesh) >= 28.0


#: post hoc: sharp corners on both sides at different heights, with plain meshes that finish
SHARP = {
    "acute, both ends of the bottom": ([(0, 0), (0.424, 0), (0, 0.111)], [(1, 1), (0.599, 1), (1, 0.824)]),
    "acute beside a short piece": ([(0, 0.296), (0.165, 0.312), (0, 0.582)], [(1, 0.567), (0.96, 0.337), (1, 0.339)]),
    "acute on one side": ([(0, 0.232), (0.134, 0.354), (0, 0.332)], [(1, 0.566), (0.958, 0.377), (1, 0.218)]),
    "incompatible through its twin": ([(0, 0.469), (0.075, 0.621), (0, 0.781)], [(1, 0.762), (0.838, 0.479), (1, 0.296)]),
}


def with_triangles(left, right):
    """The unit box with a triangle on its left and one on its right side, cut out of the matrix."""
    outer = {"left": [(0, 1), (0, 0)], "right": [(1, 0), (1, 1)]}
    if left[0] == (0, 0):                                    # corner triangles
        matrix = [left[1], (1, 0), right[2], right[1], (0, 1), left[2]]
    else:
        matrix = [*outer["right"][:1], right[2], right[1], right[0], *outer["right"][1:],
                  *outer["left"][:1], left[2], left[1], left[0], *outer["left"][1:]]
    d = Domain(0.1)
    for name, loop in (("matrix", matrix), ("a", left), ("b", right)):
        d.add_region(name, loop)
    return d, np.array([polygon_area(loop) for loop in (matrix, left, right)])


@pytest.mark.parametrize("name", SHARP)
def test_sharp_corners_on_a_paired_side_finish(name):
    domain, exact = with_triangles(*SHARP[name])
    assert np.all(exact > 0) and abs(exact.sum() - 1) < 1e-12
    mesh = generate(domain, UNIT, periodic=SIDES)
    matches_exactly(mesh)
    assert np.max(np.abs(areas(mesh) / exact - 1)) <= 1e-12


def test_slanted_sides_match_to_rounding():
    corners = np.array([[0, 0], [1, 0.2], [1.3, 1.1], [0.3, 0.9]])

    def name(p):
        for k, label in enumerate(("bottom", "right", "top", "left")):
            a, b = corners[k], corners[(k + 1) % 4]
            if abs((b - a)[0] * (p[1] - a[1]) - (b - a)[1] * (p[0] - a[0])) < 1e-9:
                return label
        return "outer"
    c = Circle((0.55, 0.45), 0.2)
    d = Domain(0.08).add_region("matrix", corners, holes=[c]).add_region("fibre", c)
    mesh = generate(d, name, periodic=SIDES)
    for one, two, t in (("left", "right", corners[1]), ("bottom", "top", corners[3])):
        a, b = side(mesh, one) + t, side(mesh, two)
        order = [np.argsort(q @ [1, 2]) for q in (a, b)]
        assert len(a) == len(b) and np.max(np.abs(a[order[0]] - b[order[1]])) <= 1e-15


def test_one_pair_leaves_the_other_sides_alone():
    domain, _ = one_sided()
    mesh = generate(domain, UNIT, periodic=[("right", "left")])
    assert np.array_equal(np.sort(side(mesh, "left")[:, 1]), np.sort(side(mesh, "right")[:, 1]))
    assert 0.55 not in side(mesh, "top")[:, 0]


def test_none_and_no_pair_give_todays_mesh():
    today, none, empty = (generate(off_centre(), UNIT, **kw) for kw in ({}, {"periodic": None}, {"periodic": []}))
    for mesh in (none, empty):
        assert np.array_equal(mesh.nodes, today.nodes) and np.array_equal(mesh.triangles, today.triangles)


def by_tag(tags):
    """A boundary namer: the first tag whose test the midpoint passes."""
    return lambda p: next((name for name, test in tags if test(*p)), "outer")


TRAPEZOID = [(0, 0), (1, 0), (1, 0.8), (0, 1)]
KITE = [(0, 0), (1, 0), (1.3, 1), (0, 1)]
NOTCH = [(0, 0), (1, 0), (1, 0.4), (0.9, 0.5), (1, 0.6), (1, 1), (0, 1)]
REFUSED = {
    "a missing name": (rectangle(0, 0, 1, 1), UNIT, [("left", "east")], MeshInputError, "'east'.*does not have"),
    "different lengths": (TRAPEZOID, UNIT, [("left", "right")], MeshInputError, "'left' and 'right' have different lengths"),
    "not parallel": (KITE, by_tag([("left", lambda x, y: x < 1e-9), ("right", lambda x, y: x > 1)]),
                     [("left", "right")], MeshInputError, "'left' and 'right' are not parallel"),
    "a curved side": (Circle((0.5, 0.5), 0.3), by_tag([("left", lambda x, y: x < 0.5), ("right", lambda x, y: True)]),
                      [("left", "right")], MeshInputError, "'left' is curved"),
    "a bent side": (NOTCH, by_tag([("left", lambda x, y: x < 1e-9), ("right", lambda x, y: x > 0.9 and 0 < y < 1)]),
                    [("left", "right")], MeshInputError, "'right' is not straight"),
    "a gap": (NOTCH, UNIT, [("left", "right")], MeshInputError, "'right' is not one unbroken line"),
    "one line": ([(0, 0), (1, 0), (2, 0), (2, 1), (0, 1)],
                 by_tag([("a", lambda x, y: y == 0 and x < 1), ("b", lambda x, y: y == 0)]),
                 [("a", "b")], MeshInputError, "'a' and 'b' lie on one line"),
    "a side twice": (rectangle(0, 0, 1, 1), UNIT, [("left", "right"), ("left", "top")], ValueError, "'left' twice"),
    "a side with itself": (rectangle(0, 0, 1, 1), UNIT, [("left", "left")], ValueError, "'left' twice"),
    "not a pair": (rectangle(0, 0, 1, 1), UNIT, [("left", "right", "top")], ValueError, "pairs of side names"),
    "a pair of text": (rectangle(0, 0, 1, 1), UNIT, ["lr"], ValueError, "pairs of side names"),
    "text": (rectangle(0, 0, 1, 1), UNIT, "left", TypeError, "pairs of side names"),
    "a number": (rectangle(0, 0, 1, 1), UNIT, 3, TypeError, "pairs of side names"),
}


@pytest.mark.parametrize("name", REFUSED)
def test_a_pair_that_does_not_fit_is_refused_before_meshing(name):
    loop, namer, pairs, error, words = REFUSED[name]
    rounds = []
    with pytest.raises(error, match=words):
        generate(Domain(0.2).add_region("a", loop), namer, periodic=pairs, on_progress=lambda *a: rounds.append(a))
    assert rounds == []


def test_the_point_cap_counts_the_vertices_put_on_the_other_side():
    domain, _ = one_sided()
    with pytest.raises(RuntimeError, match=r"^more than 13 points; the input domain has 15"):
        generate(domain, UNIT, periodic=SIDES, max_points=13)
