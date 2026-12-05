# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``Mesh.physical_tag`` and ``Mesh.cells_in`` refuse arguments of the wrong type.

A name that is not a ``str`` (``1``, ``b"a"``, ``None``) used to be looked up and
reported as "no physical group named 1", as if the mesh lacked the group, and a
``dim`` such as ``"2"`` or ``2.0`` silently matched nothing. Both now raise
``TypeError`` naming the method, the argument, the type and the value. A
boolean ``dim`` is refused too, though ``True == 1``. Correct arguments, NumPy
integers for ``dim`` included, give the same answers as before.
"""

import numpy as np
import pytest

from gmshio.mesh import CellBlock, Mesh


def _mesh():
    block = CellBlock(1, "line", 7, np.array([[0, 1], [1, 2]]), np.array([1, 2]))
    return Mesh(np.zeros((3, 3)), np.arange(1, 4), [block],
                physical_names={(1, 5): "wall", (2, 6): "plate"},
                entity_physical={(1, 7): (5,)})


@pytest.mark.parametrize("name", [1, 1.0, b"wall", None, ["wall"], ("wall",)])
@pytest.mark.parametrize("method", ["physical_tag", "cells_in"])
def test_a_name_that_is_not_a_str_raises_type_error(method, name):
    m = _mesh()
    call = (lambda: m.physical_tag(name)) if method == "physical_tag" else \
        (lambda: m.cells_in(name, "line"))
    with pytest.raises(TypeError) as info:
        call()
    message = str(info.value)
    assert message.startswith(f"Mesh.{method}: name must be a str, not {type(name).__name__}")
    assert message.endswith(f"got {name!r}")


@pytest.mark.parametrize("dim", ["1", 1.0, True, False, np.bool_(True), np.float64(1), [1]])
def test_a_dim_that_is_not_an_int_or_none_raises_type_error(dim):
    with pytest.raises(TypeError) as info:
        _mesh().physical_tag("wall", dim)
    message = str(info.value)
    assert message.startswith("Mesh.physical_tag: dim must be an int or None, not "
                              f"{type(dim).__name__}")
    assert message.endswith(f"got {dim!r}")


@pytest.mark.parametrize("dim", [None, 1, np.int64(1), np.int32(1)])
def test_correct_arguments_answer_as_before(dim):
    m = _mesh()
    assert m.physical_tag("wall", dim) == 5
    assert type(m.physical_tag("wall", dim)) is int
    assert m.physical_tag(np.str_("plate")) == 6
    assert m.cells_in("wall", "line").tolist() == [[0, 1], [1, 2]]
    assert m.cells_in(np.str_("wall"), "line").tolist() == [[0, 1], [1, 2]]


def test_a_missing_name_of_the_right_type_is_still_a_key_error():
    m = _mesh()
    with pytest.raises(KeyError, match="no physical group named 'door'"):
        m.physical_tag("door")
    with pytest.raises(KeyError, match="no physical group named 'wall' of dim 2"):
        m.physical_tag("wall", 2)
    with pytest.raises(KeyError, match="of dim 1"):
        m.cells_in("plate", "line")
