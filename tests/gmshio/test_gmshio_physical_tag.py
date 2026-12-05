# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``Mesh.physical_tag`` says why a name is ambiguous.

A name given to two physical groups of the same dimension used to be reported as
"used in several dimensions; pass dim=", which is wrong: passing ``dim=`` did not
help. Now a name repeated within one dimension raises ``ValueError`` naming that
dimension and the tags, and a name used once in each of several dimensions still
raises ``KeyError`` asking for ``dim=``, now naming the dimensions.
"""

import numpy as np
import pytest

from gmshio import read_msh, to_fem3d
from gmshio.mesh import Mesh

# one tetrahedron; its four faces split over two surface groups that share one name
_DUPLICATE_SURFACE = "\n".join([
    "$MeshFormat", "4.1 0 8", "$EndMeshFormat",
    "$PhysicalNames", "3", '2 1 "a"', '2 2 "a"', '3 3 "v"', "$EndPhysicalNames",
    "$Entities", "0 0 2 1",
    "1 0 0 0 1 1 1 1 1 0", "2 0 0 0 1 1 1 1 2 0", "1 0 0 0 1 1 1 1 3 0",
    "$EndEntities",
    "$Nodes", "1 4 1 4", "3 1 0 4", "1", "2", "3", "4",
    "0 0 0", "1 0 0", "0 1 0", "0 0 1", "$EndNodes",
    "$Elements", "3 5 1 5",
    "2 1 2 2", "1 1 3 2", "2 1 2 4",
    "2 2 2 2", "3 1 4 3", "4 2 3 4",
    "3 1 4 1", "5 1 2 3 4",
    "$EndElements", ""])


def _mesh(names):
    return Mesh(np.zeros((0, 3)), np.zeros(0, dtype=int), physical_names=names)


@pytest.mark.parametrize("dim", [None, 2])
def test_a_name_repeated_within_one_dimension_names_that_dimension(dim):
    m = _mesh({(2, 1): "a", (2, 2): "a"})
    with pytest.raises(ValueError) as info:
        m.physical_tag("a", dim)
    message = str(info.value)
    assert message.startswith("Mesh.physical_tag: ")
    assert "2 physical groups of dimension 2 (tags 1, 2)" in message
    assert "several dimensions" not in message
    assert message.endswith("got 'a'")


def test_the_repeat_is_reported_even_when_other_dimensions_use_the_name_once():
    m = _mesh({(2, 1): "a", (2, 2): "a", (3, 3): "a"})
    assert m.physical_tag("a", 3) == 3
    for dim in (None, 2):
        with pytest.raises(ValueError, match=r"dimension 2 \(tags 1, 2\)"):
            m.physical_tag("a", dim)


def test_a_name_once_in_each_of_several_dimensions_still_asks_for_dim():
    m = _mesh({(2, 1): "a", (3, 1): "a"})
    with pytest.raises(KeyError) as info:
        m.physical_tag("a")
    message = info.value.args[0]
    assert message.startswith("Mesh.physical_tag: ")
    assert "dimensions 2, 3" in message and "pass dim=" in message
    assert m.physical_tag("a", 2) == 1 and m.physical_tag("a", 3) == 1


def test_lookups_that_worked_are_unchanged():
    m = _mesh({(1, 7): "edge", (2, 7): "face", (3, 9): "v"})
    assert [m.physical_tag("edge"), m.physical_tag("face", 2), m.physical_tag("v")] == [7, 7, 9]
    with pytest.raises(KeyError, match="no physical group named 'v' of dim 2"):
        m.physical_tag("v", 2)
    with pytest.raises(KeyError, match="no physical group named 'nope'"):
        m.physical_tag("nope")


def test_to_fem3d_reports_the_repeated_surface_name_from_a_file(tmp_path):
    path = tmp_path / "dup.msh"
    path.write_bytes(_DUPLICATE_SURFACE.encode("ascii"))
    m = read_msh(path)
    assert m.names(2) == ["a", "a"]
    with pytest.raises(ValueError, match=r"'a' names 2 physical groups of dimension 2 \(tags 1, 2\)"):
        to_fem3d(m)
