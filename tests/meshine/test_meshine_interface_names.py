# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Interface names ``"a|b"`` that ``write_msh(..., interfaces=True)`` writes.

An interface between regions ``a`` and ``b`` becomes the surface physical group
``a + "|" + b``. The name is not split again anywhere: ``gmshio.read_msh`` and
``galerkin.read_msh`` look groups up by the whole name. Measured on a mesh written
by ``write_msh`` (meshine, gmshio and galerkin at the same commit):

* two surface groups with the same name (an interface name equal to a boundary
  tag, or two interfaces whose joined names agree, such as ``("a", "b|c")`` and
  ``("a|b", "c")``): ``gmshio.to_fem3d`` raised ``KeyError`` ("used in several
  dimensions"), ``galerkin.read_msh`` kept one group's nodes and dropped the other.
  ``write_msh`` now refuses such a mesh, naming both sources, and writes nothing.
* a region name containing ``|`` whose interface name is unique (``("a", "b|c")``
  alone): the group comes back whole through both readers. It is ambiguous only to a
  reader that splits the name, and none does, so it is accepted.
* the same pair under ``(a, b)`` and ``(b, a)``: two different names, nothing is
  lost; ``check`` refuses the reversed key and ``extrude`` never makes one.
"""

import pytest

from meshine import Domain, TetMesh, box_sides, check, extrude, generate, rectangle, write_msh
from meshine.mesh3d import validate


def _layers(materials):
    d = Domain(size=0.6)
    d.add_region("q", rectangle(0, 0, 1, 1))
    z = [i / len(materials) for i in range(len(materials) + 1)]
    return extrude(generate(d, box_sides(0, 1, 0, 1)), z, {"q": list(materials)})


def test_two_interfaces_with_the_same_joined_name_are_refused(tmp_path):
    m = check(_layers(["a", "b|c", "a|b", "c"]))
    assert {"a|b|c"} == {f"{a}|{b}" for a, b in m.interfaces} - {"a|b|b|c"}
    write_msh(m, tmp_path / "plain.msh")                 # interfaces not written: no clash
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError) as err:
        write_msh(m, path, interfaces=True)
    message = str(err.value)
    assert message.startswith("write_msh: mesh.interfaces[('a|b', 'c')]")
    assert "mesh.interfaces[('a', 'b|c')]" in message
    assert message.endswith("got 'a|b|c'")
    assert not path.exists()


def test_an_interface_named_like_a_boundary_tag_is_refused(tmp_path):
    base = _layers(["lower", "upper"])
    faces = {("lower|upper" if k == "bottom" else k): v for k, v in base.boundary_faces.items()}
    m = check(TetMesh(base.nodes, base.tetrahedra, base.regions, base.region_names, faces,
                      interfaces=base.interfaces))
    write_msh(m, tmp_path / "plain.msh")                 # the tag alone is a fine name
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError) as err:
        write_msh(m, path, interfaces=True)
    message = str(err.value)
    assert message.startswith("write_msh: mesh.interfaces[('lower', 'upper')]")
    assert "a key of mesh.boundary_faces" in message and message.endswith("got 'lower|upper'")
    assert not path.exists()


def test_a_unique_name_with_a_bar_comes_back_whole(tmp_path):
    gmshio = pytest.importorskip("gmshio")
    galerkin = pytest.importorskip("galerkin")
    m = check(_layers(["a", "b|c"]))
    assert list(m.interfaces) == [("a", "b|c")]
    path = write_msh(m, tmp_path / "m.msh", interfaces=True)
    fem = gmshio.to_fem3d(gmshio.read_msh(path))
    assert fem.region_names == ["a", "b|c"]
    (faces,) = m.interfaces.values()
    assert "a|b|c" not in fem.boundary_faces  # an interior group: to_fem3d keeps it off the boundary
    assert sorted(map(sorted, fem.interior_faces["a|b|c"].tolist())) == sorted(map(sorted, faces.tolist()))
    # galerkin keys the interface by the regions on either side, not by splitting the name
    back = galerkin.read_msh(path)
    assert "a|b|c" not in back.boundary and list(back.interfaces) == [("a", "b|c")]
    assert sorted(map(sorted, back.interfaces[("a", "b|c")].tolist())) == sorted(map(sorted, faces.tolist()))


def test_extrude_keys_each_pair_once_in_name_order():
    m = _layers(["b|c", "a", "a|b", "c"])
    assert all(a < b for a, b in m.interfaces) and validate(m) == []
    reversed_key = TetMesh(m.nodes, m.tetrahedra, m.regions, m.region_names, m.boundary_faces,
                           interfaces={(b, a): f[:, [0, 2, 1]] for (a, b), f in m.interfaces.items()})
    assert any("with a < b" in p for p in validate(reversed_key))
