# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``box_sides`` refuses a box it cannot name and still names every valid box as before.

``gmshio.geo.box_sides`` is a twin of ``meshine.box_sides`` (gmshio must not import
meshine), so ``tests/meshine/test_meshine_box_sides.py`` is this file with the other import.
Keep the two files the same.

Before the checks, swapped bounds swapped "left" and "right", a NaN bound or a negative
or NaN ``eps`` named every side "outer", and an infinite bound or ``eps=1`` named every
side "left" -- all without an error.
"""

import re

import numpy as np
import pytest

from gmshio.geo import box_sides

_BOUNDS = ("xmin", "xmax", "ymin", "ymax")
_UNIT = {"xmin": 0.0, "xmax": 1.0, "ymin": 0.0, "ymax": 1.0}
_NONFINITE = [float("nan"), np.float32("nan"), float("inf"), np.float64("inf"),
              float("-inf"), 10 ** 400]
_NOT_REAL = [True, False, np.True_, 1 + 0j, np.complex128(0.5), np.array(0.5), [0.5], None]
_TEXT = ["1", "0.5", b"1"]


def _probes(xmin, xmax, ymin, ymax):
    """Points on, near and away from each side, as fractions of the box."""
    w, h = xmax - xmin, ymax - ymin
    xs = [xmin, xmax, xmin + w / 2, xmin + w * 1e-9, xmin + w * 1e-7, xmin + w * 1e-4,
          xmax - w * 1e-7, xmin + w * 0.3]
    ys = [ymin, ymax, ymin + h / 2, ymin + h * 1e-9, ymin + h * 1e-7, ymin + h * 1e-4,
          ymax - h * 1e-7, ymin + h * 0.6]
    return [(x, y) for x in xs for y in ys]


def _names(namer, box):
    return "".join(namer(p)[0] for p in _probes(*box))


# the first letter of the name at each of the 64 probes, recorded before the checks existed
_BEFORE = [
    ((0, 1, 0, 1), {}, "llllllllrrrrrrrrbtoboooollllllllbtoboooobtoboooobtoboooobtoboooo"),
    ((-3, 3, -2, 2), {}, "llllllllrrrrrrrrbtoboooollllllllbtoboooobtoboooobtoboooobtoboooo"),
    ((-5e-6, 5e-6, -2e-6, 3e-6), {},
     "llllllllrrrrrrrrbtoboooollllllllbtoboooobtoboooobtoboooobtoboooo"),
    ((1e6, 1e6 + 3, -7, -2), {}, "llllllllrrrrrrrrbtoboooollllllllbtoboooobtoboooobtoboooobtoboooo"),
    ((0.1, 0.7, 0.2, 0.3), {}, "llllllllrrrrrrrrbtoboooollllllllbtoboooobtoboooobtoboooobtoboooo"),
    ((0, 1, 0, 1), {"eps": 0.0}, "llllllllrrrrrrrrbtoooooobtoooooobtoooooobtoooooobtoooooobtoooooo"),
    ((0, 1, 0, 1), {"eps": 0.2}, "llllllllrrrrrrrrbtobbbtollllllllllllllllllllllllrrrrrrrrbtobbbto"),
    ((0, 40, 0, 20), {"eps": 1e-6}, "llllllllrrrrrrrrbtobbotollllllllllllllllbtobbotorrrrrrrrbtobboto"),
]


@pytest.mark.parametrize("box, kwargs, names", _BEFORE)
def test_valid_boxes_name_every_probe_as_before(box, kwargs, names):
    assert _names(box_sides(*box, **kwargs), [float(v) for v in box]) == names


@pytest.mark.parametrize("kind", [int, float, np.int32, np.int64, np.float32, np.float64])
def test_numpy_scalars_and_integers_name_like_the_same_python_floats(kind):
    """Bounds are compared as Python floats, like the vertices they name. NumPy float32
    bounds used to subtract in float32, so with ``eps=0`` a point 6e-9 inside the left side
    of (-3, 3, -2, 2) was named "left"."""
    box = [kind(v) for v in (-3, 3, -2, 2)]
    same = [float(v) for v in box]
    for kwargs in ({}, {"eps": 0}, {"eps": kind(0)}, {"eps": np.float32(1e-6)}):
        assert _names(box_sides(*box, **kwargs), same) == _names(box_sides(*same, **kwargs), same)
    assert box_sides(*box, eps=0)((-3 + 6e-9, 0.5)) == "outer"


def test_the_middle_of_each_side_is_named_for_that_side():
    for box in [(0, 1, 0, 1), (0, 1e8, 0, 1), (-1e-300, 1e-300, 0, 1e-300),
                (-1e300, 1e300, -1e300, 1e300)]:
        x0, x1, y0, y1 = box
        namer = box_sides(*box)
        xc, yc = x0 / 2 + x1 / 2, y0 / 2 + y1 / 2
        got = (namer((x0, yc)), namer((x1, yc)), namer((xc, y0)), namer((xc, y1)), namer((xc, yc)))
        assert got == ("left", "right", "bottom", "top", "outer"), (box, got)


@pytest.mark.parametrize("name", _BOUNDS)
@pytest.mark.parametrize("value", _TEXT)
def test_text_bound_is_a_type_error(name, value):
    with pytest.raises(TypeError, match=rf"^box_sides: {name} must be a finite real number, "
                                        rf"not text; got {re.escape(repr(value))}$"):
        box_sides(**{**_UNIT, name: value})


@pytest.mark.parametrize("name", _BOUNDS)
@pytest.mark.parametrize("value", _NONFINITE + _NOT_REAL, ids=repr)
def test_bound_that_is_not_a_finite_real_number_is_refused(name, value):
    with pytest.raises(ValueError, match=rf"^box_sides: {name} must be a finite real number "
                                         r"given as a Python or NumPy integer or float; got "):
        box_sides(**{**_UNIT, name: value})


@pytest.mark.parametrize("box, lo, hi", [
    ((1, 0, 0, 1), "xmin", "xmax"), ((1, 1, 0, 1), "xmin", "xmax"),
    ((0, 1, 2, -2), "ymin", "ymax"), ((0, 1, 0.5, 0.5), "ymin", "ymax"),
    ((np.float32(1), np.float32(0), 0, 1), "xmin", "xmax"),
])
def test_swapped_or_equal_bounds_are_refused(box, lo, hi):
    """Swapped bounds used to swap the names; equal bounds named one side and not the other."""
    with pytest.raises(ValueError, match=rf"^box_sides: need {lo} < {hi}; got {lo}=.*, {hi}=.*$"):
        box_sides(*box)


@pytest.mark.parametrize("box", [(-1e308, 1e308, 0, 1), (0, 1, -1e308, 1e308),
                                 (0, 1.5e308, 0, 1.5e308)])
def test_box_whose_size_overflows_is_refused(box):
    """An infinite width used to name every side "left"."""
    with pytest.raises(ValueError, match=r"^box_sides: the box is too large: its width, height "
                                         r"and diagonal must be finite; got "):
        box_sides(*box)


@pytest.mark.parametrize("value", _TEXT)
def test_text_eps_is_a_type_error(value):
    with pytest.raises(TypeError, match=rf"^box_sides: eps must be a finite non-negative real "
                                        rf"number, not text; got {re.escape(repr(value))}$"):
        box_sides(0, 1, 0, 1, eps=value)


@pytest.mark.parametrize("value", _NONFINITE + _NOT_REAL + [-1e-9, -1, np.float32(-1e-6)],
                         ids=repr)
def test_eps_that_is_not_finite_and_non_negative_is_refused(value):
    """A negative or NaN ``eps`` used to name every side "outer"."""
    with pytest.raises(ValueError, match=r"^box_sides: eps must be a finite non-negative real "
                                         r"number \(0 <= eps < inf\) given as a Python or NumPy "
                                         r"integer or float; got "):
        box_sides(0, 1, 0, 1, eps=value)


@pytest.mark.parametrize("box, eps", [((0, 1, 0, 1), 1.0), ((0, 1, 0, 1), 0.36),
                                      ((0, 1, 0, 1e-9), 1e-9), ((0, 4, 0, 1), 0.122)])
def test_eps_whose_bands_meet_is_refused(box, eps):
    """``eps=1`` used to name every side "left"; on a 1 x 1e-9 box the default ``eps`` named
    the top side "bottom"."""
    with pytest.raises(ValueError, match=r"^box_sides: eps is too large for this box: eps times "
                                         r"the diagonal, .*, must be less than half the shorter "
                                         r"side, .*, or a point is within it of two opposite "
                                         rf"sides; got eps={re.escape(repr(eps))}$"):
        box_sides(*box, eps=eps)


@pytest.mark.parametrize("box, eps", [((0, 1, 0, 1), 0.35), ((0, 1, 0, 1), -0.0),
                                      ((0, 4, 0, 1), 0.121), ((0, 1, 0, 1e-9), 4e-10)])
def test_eps_just_inside_the_limit_names_every_side(box, eps):
    x0, x1, y0, y1 = box
    namer = box_sides(*box, eps=eps)
    xc, yc = (x0 + x1) / 2, (y0 + y1) / 2
    assert (namer((x0, yc)), namer((x1, yc)), namer((xc, y0)), namer((xc, y1))) == \
        ("left", "right", "bottom", "top")
