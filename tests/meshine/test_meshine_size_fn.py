# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``generate(..., size_fn=...)`` refuses a value that is not a size function, and sizes that are
not finite positive lengths, naming the first triangle centroid that received one.

Before these checks, measured on the code they replace (a 2 x 1 rectangle, region size 0.3,
``max_points=20000``):

* a number or text as ``size_fn`` raised ``TypeError: 'float' object is not callable`` from
  inside the first refinement round, after the domain was built;
* sizes that are all NaN, or a function returning ``None``, gave the 6 input nodes and no size
  refinement; one NaN among valid sizes left that triangle unrefined (134 nodes);
* a size of 0, a negative size and ``-inf`` ran to the point cap (``MeshSizeLimitError``);
* ``+inf`` meshed as if ``size_fn`` were not given (45 nodes); boolean sizes were read as 1.0,
  complex ones lost their imaginary part (with a ``ComplexWarning``) and text such as ``"0.1"``
  was parsed as a number;
* an ``(n, 1)`` or ``(2, n)`` array ended in an ``IndexError`` and ``n + 1`` sizes in NumPy's
  broadcast error, neither naming ``size_fn``.
"""

import re

import numpy as np
import pytest
from meshine import Domain, generate, rectangle, shapes


def _rect():
    d = Domain(size=0.3)
    d.add_region("a", rectangle(0, 0, 2, 1))
    return d


def _value_error(call, *words):
    with pytest.raises(ValueError) as info:
        call()
    assert type(info.value) is ValueError, "an argument check is a plain ValueError"
    for word in words:
        assert word in str(info.value), (word, str(info.value))
    return str(info.value)


@pytest.mark.parametrize("bad", [0.1, 1, "0.1", b"h", np.full(3, 0.1), [lambda x, y: 0.1], True])
def test_size_fn_must_be_callable_and_is_checked_before_the_domain(bad):
    empty = Domain(size=0.3)                       # no region: building it would fail first
    message = _value_error(lambda: generate(empty, size_fn=bad), "generate: size_fn",
                           "callable", repr(bad)[:8])
    assert "not callable" not in message           # not Python's own error from inside a round


@pytest.mark.parametrize("value, shown", [
    (np.nan, "nan"), (-0.1, "-0.1"), (0.0, "0.0"), (np.inf, "inf"), (-np.inf, "-inf")])
@pytest.mark.parametrize("form", ["array", "scalar"])
def test_size_fn_values_must_be_finite_and_positive(value, shown, form):
    def h(x, y):
        return np.full(len(x), value) if form == "array" else value
    message = _value_error(lambda: generate(_rect(), size_fn=h, max_points=5000),
                           "generate: size_fn", "0 < size < inf", shown)
    assert re.search(r"at \(-?[\d.e+-]+, -?[\d.e+-]+\)", message), message


def test_size_fn_names_the_first_offending_point_and_its_value():
    def h(x, y):
        return np.where(x > 1.5, np.nan, 0.2)
    message = _value_error(lambda: generate(_rect(), size_fn=h), "generate: size_fn", "nan")
    x, y = map(float, re.search(r"at \(([^,]+), ([^)]+)\)", message).groups())
    assert x > 1.5 and 0 < y < 1, message
    assert h(np.array([x]), np.array([y]))[0] != h(np.array([x]), np.array([y]))[0]   # NaN there


@pytest.mark.parametrize("make, shape", [
    (lambda n: np.full((n, 1), 0.1), lambda n: f"got shape ({n}, 1)"),
    (lambda n: np.full((2, n), 0.1), lambda n: f"got shape (2, {n})"),
    (lambda n: np.full(n + 1, 0.1), lambda n: f"got shape ({n + 1},)"),
    (lambda n: np.full(1 if n > 1 else 2, 0.1), lambda n: "got shape ("),
    (lambda n: [[0.1, 0.2], [0.1]], lambda n: "not a sequence NumPy cannot make an array of"),
])
def test_size_fn_values_must_be_one_per_centroid_or_one_number(make, shape):
    seen = []
    message = _value_error(lambda: generate(_rect(), size_fn=lambda x, y: seen.append(len(x)) or make(len(x))),
                           "generate: size_fn", "triangle centroids")
    assert shape(seen[-1]) in message and f"shape ({seen[-1]},)" in message or "NumPy" in message, message


@pytest.mark.parametrize("make", [
    lambda n: None, lambda n: np.ones(n, dtype=bool), lambda n: True,
    lambda n: np.full(n, 0.1 + 0j), lambda n: 0.1 + 0j, lambda n: np.array([object()] * n),
    lambda n: np.full(n, np.datetime64("2026-01-01")),
])
def test_size_fn_values_must_be_real_numbers(make):
    _value_error(lambda: generate(_rect(), size_fn=lambda x, y: make(len(x))),
                 "generate: size_fn", "real numbers")


@pytest.mark.parametrize("make", [lambda n: np.full(n, "0.1"), lambda n: "0.1",
                                  lambda n: [b"0.1"] * n])
def test_size_fn_text_values_raise_type_error(make):
    with pytest.raises(TypeError, match="generate: size_fn, .*not text"):
        generate(_rect(), size_fn=lambda x, y: make(len(x)))


@pytest.mark.parametrize("size_fn", [
    shapes.size_graded(0.05, 0.5, 2.0),
    shapes.corner_graded(0.1, [(0.0, 0.0)], length=1.0),
    shapes.corner_graded(0.1, [], length=1.0),
    lambda x, y: 0.07, lambda x, y: np.float32(0.07), lambda x, y: 1, lambda x, y: np.array(0.07),
    lambda x, y: [0.08] * len(x), lambda x, y: np.ones(len(x), dtype=np.int64),
    lambda x, y: (0.05 + 0.02 * x).astype(np.float32), lambda x, y: np.full(len(x), 1e300),
])
def test_valid_size_functions_still_mesh(size_fn):
    mesh = generate(_rect(), size_fn=size_fn)
    assert mesh.num_triangles > 0


def test_none_is_still_no_size_function():
    assert np.array_equal(generate(_rect(), size_fn=None).nodes, generate(_rect()).nodes)
