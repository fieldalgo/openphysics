"""Boundary names and volume names that ``write_msh`` and ``read_msh`` used to lose quietly.

Measured with galerkin's own round trip (``write_msh`` then ``read_msh``) before the
checks existed:

* a name of ``mesh.boundary`` without a tag in ``physical`` was not written;
* a name of ``physical`` that the mesh does not have, a boundary whose edge list is
  empty or missing, a solid boundary whose node set covers no exterior face, and one
  whose faces all went to an earlier name, were written as physical groups without
  elements, and ``read_msh`` (like gmshio) drops such a group;
* a solid boundary whose node set also covers faces of an earlier name lost those faces
  without a word: with ``physical={"x0": 1, "all": 2}`` on this box, ``all`` read back
  40 of its 48 faces (and 25 of its 26 nodes);
* two physical volumes with one name raised ``ValueError("region_names must be unique
  strings")`` from ``Mesh3D`` without saying which file.

``write_msh`` now refuses the first two before it opens the file, and ``read_msh`` names
the file and both tags. Valid meshes are written byte for byte as before.

Every file is written as bytes, so the tests see the same bytes on Windows.
"""

import re

import numpy as np
import pytest

from galerkin import box_mesh, read_msh, write_msh
from galerkin.gmsh import GmshFormatError
from galerkin.mesh import Mesh, layered_rectangle_mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D

SOLID = box_mesh(1.0, 0.8, 0.6, 2, 2, 2)
PLANAR = rectangle_mesh(1.0, 0.5, 2, 2)
SOLID_TAGS = {name: i + 1 for i, name in enumerate(sorted(SOLID.boundary))}
PLANAR_TAGS = {name: i + 1 for i, name in enumerate(sorted(PLANAR.boundary))}


def _solid(**extra):
    return Mesh3D(SOLID.nodes, SOLID.tets, {**SOLID.boundary, **extra})


def _planar(boundary=None, edges=None):
    return Mesh(PLANAR.nodes, PLANAR.triangles, {**PLANAR.boundary, **(boundary or {})},
                {**PLANAR.boundary_edges, **(edges or {})})


#: (mesh, physical, the name the message names, a phrase it must contain)
LOST = {
    "solid physical leaves a name out": (SOLID, {"x0": 1}, "mesh.boundary['x1']", "no tag in physical"),
    "planar physical leaves a name out": (PLANAR, {"left": 1}, "mesh.boundary['right']",
                                          "no tag in physical"),
    "planar edges without a node set": (
        _planar(edges={"rim": PLANAR.boundary_edges["top"]}), None,
        "mesh.boundary_edges['rim']", "no tag in physical"),
    "solid physical has an extra name": (SOLID, {**SOLID_TAGS, "ghost": 9}, "physical['ghost']",
                                         "names no boundary"),
    "planar physical has an extra name": (PLANAR, {**PLANAR_TAGS, "ghost": 9}, "physical['ghost']",
                                          "names no boundary"),
    "solid empty node set": (_solid(empty=np.zeros(0, int)), None, "mesh.boundary['empty']",
                             "without elements"),
    "solid node set covering no face": (_solid(corner=np.array([0])), None,
                                        "mesh.boundary['corner']", "without elements"),
    "solid name shadowed by an earlier one": (
        Mesh3D(SOLID.nodes, SOLID.tets, {"all": np.unique(SOLID.boundary_faces()),
                                         "x0": SOLID.boundary["x0"]}),
        None, "mesh.boundary['x0']", "shares 8 exterior faces with mesh.boundary['all']"),
    "solid name partly shadowing a later one": (
        Mesh3D(SOLID.nodes, SOLID.tets, {"all": np.unique(SOLID.boundary_faces()),
                                         "x0": SOLID.boundary["x0"]}),
        {"x0": 1, "all": 2}, "mesh.boundary['all']",
        "shares 8 exterior faces with mesh.boundary['x0']"),
    "planar empty edge list": (_planar({"empty": np.zeros(0, int)}, {"empty": np.zeros((0, 2), int)}),
                               None, "mesh.boundary['empty']", "without elements"),
    "planar node set without edges": (_planar({"pts": np.array([0, 1])}), None,
                                      "mesh.boundary['pts']", "without elements"),
}


@pytest.mark.parametrize("case", list(LOST))
def test_a_name_that_would_not_come_back_is_refused_before_the_file_opens(case, tmp_path):
    mesh, physical, where, phrase = LOST[case]
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError, match="^write_msh: " + re.escape(where)) as info:
        write_msh(mesh, path, physical)
    assert phrase in str(info.value)
    assert not path.exists()


def test_a_region_without_triangles_is_refused(tmp_path):
    m = layered_rectangle_mesh([0.4, 1.0], 0.5, 2, 2, region_names=["a", "b"])
    empty = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, np.zeros_like(m.regions),
                 ["a", "b"])
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError, match=r"^write_msh: region 'b' has no triangle"):
        write_msh(empty, path)
    assert not path.exists()


@pytest.mark.parametrize("mesh,physical", [
    (SOLID, None), (SOLID, {"z1": 7, "x0": -3, "x1": 2, "y0": 11, "y1": 4, "z0": 5}),
    (PLANAR, None), (PLANAR, {"top": 3, "left": -1, "right": 8, "bottom": 2}),
    (layered_rectangle_mesh([0.4, 1.0], 0.5, 2, 2, region_names=["a", "b"]), None),
])
def test_every_name_still_comes_back(mesh, physical, tmp_path):
    path = tmp_path / "m.msh"
    write_msh(mesh, path, physical)
    back = read_msh(path)
    got = back.tagged_faces if hasattr(back, "tets") else back.boundary_edges
    assert sorted(got) == sorted(mesh.boundary)
    assert all(len(v) for v in got.values())


def _two_volumes(first, second, named=True):
    """One tetrahedron in each of two physical volumes 1 and 2, named ``first`` and ``second``."""
    names = f'3 1 "{first}"\n3 2 "{second}"\n' if named else ""
    text = ("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
            f"$PhysicalNames\n{2 if named else 0}\n{names}$EndPhysicalNames\n"
            "$Nodes\n5\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n5 0 0 -1\n$EndNodes\n"
            "$Elements\n2\n1 4 2 1 1 1 2 3 4\n2 4 2 2 2 1 3 2 5\n$EndElements\n")
    return text.encode("utf-8")


def test_two_volumes_with_one_name_are_refused_with_the_path(tmp_path):
    path = tmp_path / "dup.msh"
    path.write_bytes(_two_volumes("core", "core"))
    with pytest.raises(GmshFormatError) as info:
        read_msh(path)
    message = str(info.value)
    assert message.startswith(f"read_msh: path {str(path)!r}: physical volumes 1 and 2 are both "
                              f"named 'core'")
    assert "regions are looked up by name" in message


def test_an_unnamed_volume_clashing_with_a_numeric_name_is_refused(tmp_path):
    path = tmp_path / "dup.msh"
    text = _two_volumes("2", "x").replace(b'3 2 "x"\n', b"").replace(b"$PhysicalNames\n2", b"$PhysicalNames\n1")
    path.write_bytes(text)
    with pytest.raises(GmshFormatError, match="tag 2 has no name, so it is called by its number"):
        read_msh(path)


def test_two_volumes_with_their_own_names_still_read(tmp_path):
    path = tmp_path / "ok.msh"
    path.write_bytes(_two_volumes("core", "clad"))
    back = read_msh(path)
    assert back.region_names == ["core", "clad"] and back.regions.tolist() == [0, 1]
    path.write_bytes(_two_volumes("", "", named=False))
    assert read_msh(path).region_names == ["1", "2"]


def test_node_sets_meeting_only_at_an_edge_still_write(tmp_path):
    """x0 and y0 share the nodes of one edge, but no face lies in both."""
    path = tmp_path / "m.msh"
    write_msh(Mesh3D(SOLID.nodes, SOLID.tets, {"x0": SOLID.boundary["x0"],
                                               "y0": SOLID.boundary["y0"]}), path)
    back = read_msh(path)
    assert {k: len(v) for k, v in back.tagged_faces.items()} == {"x0": 8, "y0": 8}
