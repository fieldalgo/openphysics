# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""meshine's public numbers are refused where they are given, naming the argument.

Before these checks, measured on the code they replace:

* ``Circle`` took a NaN or infinite radius or centre and a boolean radius, truncated
  ``n=8.7`` to 8 and took a centre of three coordinates or ``None``; the bad ones ended in
  ``Domain.build``'s "the input has no extent", about a domain that has one.
* ``rectangle`` returned NaN, infinite, text and boolean corners; text corners such as
  ``"1"`` were then read as numbers by NumPy and meshed.
* ``Domain(size=nan)`` or ``inf`` gave a mesh of the input vertices alone (4 nodes for a
  square), ``0`` or a negative size ran up to the 300,000-point cap; ``size="0.1"`` was
  read as a number. A NaN or negative ``merge_eps``, and a ``param_eps`` of 0.5 or more
  or NaN, left a T-junction unsplit and ``generate`` failed on a boundary point the
  triangulation cannot resolve; a negative ``param_eps`` puts collinear points beyond a
  segment's ends into it.
* ``Domain.add_region``: a region ``size`` behaved as ``Domain``'s; text coordinates were
  meshed, boolean ones read as 0 and 1, and a NaN, infinite or ``None`` coordinate ended
  in "the input has no extent".
* ``generate`` took a NaN, negative or boolean ``min_angle``, a NaN or infinite
  ``size_factor`` (no size refinement), a NaN or infinite ``max_points`` (no cap) and a
  negative or NaN ``smooth``.
"""

import re

import numpy as np
import pytest
from meshine import Circle, Domain, MeshInputError, generate, rectangle
from meshine.geometry import PARAM_EPS

NAN, INF = float("nan"), float("inf")
_TEXT = ["1", "0.5", b"1"]
_NOT_REAL = [True, False, np.True_, 1 + 0j, np.complex128(0.5), np.array(0.5), [0.5], None]
_NONFINITE = [NAN, np.float32("nan"), INF, np.float64("-inf"), 10 ** 400]


def _value_error(call, *words):
    with pytest.raises(ValueError) as info:
        call()
    assert type(info.value) is ValueError, "an argument check is a plain ValueError"
    for word in words:
        assert word in str(info.value), (word, str(info.value))
    return str(info.value)


def _type_error(call, *words):
    with pytest.raises(TypeError) as info:
        call()
    for word in words:
        assert word in str(info.value), (word, str(info.value))


def _square(size=0.3, **kwargs):
    d = Domain(size=size, **kwargs)
    d.add_region("a", rectangle(0, 0, 1, 1))
    return d


# ---- Circle ------------------------------------------------------------------------------

@pytest.mark.parametrize("radius", _TEXT)
def test_circle_radius_text_is_a_type_error(radius):
    _type_error(lambda: Circle((0, 0), radius), "Circle", "radius", "not text")


@pytest.mark.parametrize("radius", [*_NOT_REAL, *_NONFINITE, 0, 0.0, -1.0, np.float32(-0.5)])
def test_circle_radius_must_be_finite_and_positive(radius):
    _value_error(lambda: Circle((0, 0), radius), "Circle: radius", "0 < radius < inf", repr(radius))


@pytest.mark.parametrize("n", ["16"])
def test_circle_n_text_is_a_type_error(n):
    _type_error(lambda: Circle((0, 0), 1.0, n), "Circle", "n", "not text")


@pytest.mark.parametrize("n", [8.7, 16.0, np.float64(16), NAN, INF, True, np.True_, None, 7, 0, -8,
                               np.int64(7), 1 + 0j])
def test_circle_n_must_be_an_integer_from_8(n):
    _value_error(lambda: Circle((0, 0), 1.0, n), "Circle: n", "n >= 8", repr(n))


@pytest.mark.parametrize("center", [("0", 0), (b"0", 0)])
def test_circle_center_text_is_a_type_error(center):
    _type_error(lambda: Circle(center, 1.0), "Circle", "center", "not text")


@pytest.mark.parametrize("center", [(NAN, 0), (0, INF), (10 ** 400, 0), (True, 0), (0, None), (1j, 0),
                                    (0, 0, 0), (0,), None, 0.0, [[0, 0]]])
def test_circle_center_must_be_two_finite_real_coordinates(center):
    _value_error(lambda: Circle(center, 1.0), "Circle: center")


@pytest.mark.parametrize("center, radius, n", [((0, 0), 1, 8), ((np.float32(0.5), np.int64(-2)), np.float32(0.25),
                                                                np.int32(12)), (np.array([1.0, 2.0]), np.float64(3), 64)])
def test_circle_takes_python_and_numpy_numbers(center, radius, n):
    c = Circle(center, radius, n)
    assert c.center.dtype == np.float64 and c.center.shape == (2,)
    assert type(c.radius) is float and c.radius == float(radius)
    assert type(c.n) is int and c.n == int(n)


# ---- rectangle ---------------------------------------------------------------------------

_CORNERS = ("xmin", "ymin", "xmax", "ymax")


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize("bad", _TEXT)
def test_rectangle_text_is_a_type_error(index, bad):
    args = [0, 0, 1, 1]
    args[index] = bad
    _type_error(lambda: rectangle(*args), "rectangle", _CORNERS[index], "not text")


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize("bad", [*_NOT_REAL, *_NONFINITE])
def test_rectangle_corners_must_be_finite_real_numbers(index, bad):
    args = [0, 0, 1, 1]
    args[index] = bad
    _value_error(lambda: rectangle(*args), f"rectangle: {_CORNERS[index]}")


@pytest.mark.parametrize("args, names", [((0, 0, 0, 1), "xmin != xmax"), ((0, 2, 1, 2), "ymin != ymax"),
                                         ((0.5, 0.5, 0.5, 0.5), "xmin != xmax")])
def test_rectangle_needs_an_area(args, names):
    _value_error(lambda: rectangle(*args), "rectangle", names)


def test_rectangle_returns_the_given_corners_and_swapped_bounds_mesh_the_same_square():
    """A rectangle is a loop and meshine meshes either orientation: swapped bounds are the same
    square traversed the other way, so they are kept (measured: 25 nodes and 32 triangles each)."""
    assert rectangle(0, np.float32(0.5), 2, 3) == [(0, np.float32(0.5)), (2, np.float32(0.5)), (2, 3), (0, 3)]
    meshes = []
    for corners in [(0, 0, 1, 1), (1, 0, 0, 1), (1, 1, 0, 0)]:
        d = Domain(size=0.3)
        d.add_region("a", rectangle(*corners))
        m = generate(d)
        meshes.append((len(m.nodes), len(m.triangles), round(float(m.areas.sum()), 12)))
    assert meshes == [(25, 32, 1.0)] * 3


# ---- Domain ------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["size", "merge_eps", "param_eps", "snap_eps"])
@pytest.mark.parametrize("bad", _TEXT)
def test_domain_text_is_a_type_error(name, bad):
    _type_error(lambda: Domain(**{name: bad}), "Domain", name, "not text")


@pytest.mark.parametrize("bad", [*_NOT_REAL, *_NONFINITE, 0, 0.0, -0.1])
def test_domain_size_must_be_finite_and_positive(bad):
    _value_error(lambda: Domain(size=bad), "Domain: size", "0 < size < inf")


@pytest.mark.parametrize("name", ["merge_eps", "snap_eps"])
@pytest.mark.parametrize("bad", [*_NOT_REAL, *_NONFINITE, -1e-12, -1.0])
def test_domain_merge_and_snap_eps_must_be_finite_and_non_negative(name, bad):
    _value_error(lambda: Domain(**{name: bad}), f"Domain: {name}", f"0 <= {name} < inf")


@pytest.mark.parametrize("bad", [*_NOT_REAL, *_NONFINITE, 0.5, 0.7, 1.0, -1e-12, -0.1])
def test_domain_param_eps_must_lie_in_zero_to_one_half(bad):
    _value_error(lambda: Domain(param_eps=bad), "Domain: param_eps", "0 <= param_eps < 0.5")


def _t_junction(**kwargs):
    """Three squares: the vertex (1, 1) of the two on top sits inside the bottom one's top side."""
    d = Domain(size=0.4, **kwargs)
    d.add_region("bottom", rectangle(0, 0, 2, 1))
    d.add_region("left", rectangle(0, 1, 1, 2))
    d.add_region("right", rectangle(1, 1, 2, 2))
    return d


@pytest.mark.parametrize("kwargs", [{"param_eps": 0.5}, {"param_eps": NAN}, {"merge_eps": NAN},
                                    {"merge_eps": -1.0}])
def test_a_tolerance_that_leaves_a_t_junction_unsplit_is_refused_by_domain(kwargs):
    """Before: Domain took these and generate failed later, on the unsplit T-junction's vertex,
    with "the triangulation cannot resolve 1 boundary point(s)" (4 for the merge_eps cases)."""
    with pytest.raises(ValueError) as info:
        _t_junction(**kwargs)
    assert type(info.value) is ValueError and "Domain:" in str(info.value)


@pytest.mark.parametrize("param_eps", [0.0, PARAM_EPS, 0.49, np.float32(1e-6)])
def test_a_t_junction_still_splits_inside_the_range(param_eps):
    m = generate(_t_junction(param_eps=param_eps))
    assert (len(m.nodes), len(m.triangles)) == (81, 128)


def test_domain_takes_python_and_numpy_numbers():
    d = Domain(size=np.float32(0.25), merge_eps=0, param_eps=np.float64(0.25), snap_eps=np.int64(0))
    assert (d.default_size, d.merge_eps, d.param_eps, d.snap_eps) == (0.25, 0.0, 0.25, 0.0)
    assert all(type(v) is float for v in (d.default_size, d.merge_eps, d.param_eps, d.snap_eps))


# ---- Domain.add_region -------------------------------------------------------------------

@pytest.mark.parametrize("bad", _TEXT)
def test_region_size_text_is_a_type_error(bad):
    _type_error(lambda: Domain().add_region("a", rectangle(0, 0, 1, 1), size=bad),
                "Domain.add_region", "size", "not text")


@pytest.mark.parametrize("bad", [True, np.True_, 1 + 0j, np.array(0.5), [0.5], *_NONFINITE, 0, 0.0, -0.1])
def test_region_size_must_be_none_or_finite_and_positive(bad):
    _value_error(lambda: Domain().add_region("a", rectangle(0, 0, 1, 1), size=bad),
                 "Domain.add_region: size", "0 < size < inf")


_SQUARE = [(0, 0), (1, 0), (1, 1), (0, 1)]


def _with(vertex):
    loop = list(_SQUARE)
    loop[1] = vertex
    return loop


@pytest.mark.parametrize("vertex", [("1", 0), (1, b"0")])
@pytest.mark.parametrize("where", ["outer", "hole"])
def test_region_text_coordinates_are_a_type_error(vertex, where):
    d = Domain()
    if where == "outer":
        call = lambda: d.add_region("a", _with(vertex))
    else:
        call = lambda: d.add_region("a", rectangle(-1, -1, 2, 2), holes=[_with(vertex)])
    _type_error(call, "Domain.add_region", "not text")


@pytest.mark.parametrize("vertex", [(True, 0), (np.True_, 0), (1 + 0j, 0), (None, 0), (NAN, 0), (INF, 0),
                                    (10 ** 400, 0), (1, np.float32("nan"))])
@pytest.mark.parametrize("where", ["outer", "hole"])
def test_region_coordinates_must_be_finite_real_numbers(vertex, where):
    d = Domain()
    if where == "outer":
        call = lambda: d.add_region("a", _with(vertex))
    else:
        call = lambda: d.add_region("a", rectangle(-1, -1, 2, 2), holes=[_with(vertex)])
    odd = next(v for v in vertex if not (type(v) is int and v in (0, 1)))
    _value_error(call, "Domain.add_region", "coordinates", repr(odd))


def test_a_loop_without_three_points_is_still_refused_by_build():
    """The shape of a loop is the domain's geometry: MeshInputError from build, as before."""
    d = Domain(size=0.2)
    d.add_region("a", [(0, 0), (1, 0)])
    with pytest.raises(MeshInputError, match=re.escape("region 'a': a loop needs >= 3 vertices")):
        generate(d)


def test_region_holes_given_as_a_generator_are_kept():
    """The check walks the loops once with the ones it stores, so one-pass holes still count."""
    d = Domain(size=0.3)
    d.add_region("a", rectangle(0, 0, 1, 1), holes=(h for h in [rectangle(0.4, 0.4, 0.6, 0.6)]))
    assert len(d._pending[0][1]) == 2
    m = generate(d)
    assert abs(float(m.areas.sum()) - 0.96) < 1e-12


def test_region_takes_python_and_numpy_numbers_and_circles():
    d = Domain(size=0.3)
    d.add_region("a", np.array(_SQUARE, dtype=np.float32), size=np.float32(0.2))
    d.add_region("b", [(np.int64(1), 0), (2, 0), (2.0, np.float64(1)), (1, 1)], size=None,
                 holes=[Circle((1.5, 0.5), 0.2, n=16)])
    d.add_region("c", Circle((1.5, 0.5), 0.2, n=16), size=np.int64(1))
    m = generate(d)
    assert set(np.asarray(m.regions).tolist()) == {0, 1, 2}


# ---- generate ----------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["min_angle", "size_factor", "max_rounds", "max_points", "smooth"])
def test_generate_text_is_a_type_error(name):
    _type_error(lambda: generate(_square(), **{name: "1"}), "generate", name, "not text")


@pytest.mark.parametrize("bad", [NAN, -1.0, -INF, True, np.True_, 1j, None, np.array(28.0)])
def test_generate_min_angle_must_be_a_real_number_from_zero(bad):
    _value_error(lambda: generate(_square(), min_angle=bad), "generate: min_angle", "0 <= min_angle < 34")


@pytest.mark.parametrize("bad", [34, 40.0, INF])
def test_generate_min_angle_above_33_keeps_its_message(bad):
    text = _value_error(lambda: generate(_square(), min_angle=bad))
    assert text == "min_angle above ~33 degrees cannot be guaranteed; use <= 33"


@pytest.mark.parametrize("bad", [*_NOT_REAL, *_NONFINITE, 0, 0.0, -0.6])
def test_generate_size_factor_must_be_finite_and_positive(bad):
    _value_error(lambda: generate(_square(), size_factor=bad), "generate: size_factor", "0 < size_factor < inf")


_BAD_COUNTS = [2.0, 2.5, NAN, INF, True, np.True_, None, np.int64(-5), -1, 1j]


# max_points=None is the documented way to turn the point cap off; every other count refuses None.
@pytest.mark.parametrize("name, low, bad", [(name, low, bad)
                                            for name, low in [("max_rounds", 1), ("max_points", 1), ("smooth", 0)]
                                            for bad in _BAD_COUNTS
                                            if not (name == "max_points" and bad is None)])
def test_generate_counts_must_be_integers(name, low, bad):
    _value_error(lambda: generate(_square(), **{name: bad}), f"generate: {name}", f"{name} >= {low}")


@pytest.mark.parametrize("name", ["max_rounds", "max_points"])
def test_generate_max_rounds_and_points_start_at_one(name):
    _value_error(lambda: generate(_square(), **{name: 0}), f"generate: {name}", f"{name} >= 1")


def test_generate_takes_python_and_numpy_numbers_and_the_documented_range():
    base = generate(_square())
    for kwargs in [{"min_angle": 0}, {"min_angle": np.float32(28)}, {"min_angle": 33.5},
                   {"size_factor": np.float64(0.6)}, {"max_rounds": np.int64(80)},
                   {"max_points": np.int32(300_000)}, {"smooth": np.int8(2)}]:
        m = generate(_square(), **kwargs)
        assert len(m.triangles) > 0
    same = generate(_square(), min_angle=np.float32(28), size_factor=np.float64(0.6), max_rounds=np.int64(80),
                    max_points=np.int64(300_000), smooth=np.int64(2))
    np.testing.assert_array_equal(same.nodes, base.nodes)
    np.testing.assert_array_equal(same.triangles, base.triangles)
