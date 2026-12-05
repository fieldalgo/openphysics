"""Boundary groups and regions of a ``write_msh`` file after Gmsh reads and saves it.

Measured with Gmsh 4.15.2 before the fix: ``write_msh`` put every element in
elementary entity 1. Gmsh keeps physical groups per entity, so on saving it gave the
one entity every physical group of that dimension:

* msh41: galerkin's ``read_msh`` (which keeps an entity's first group) read back one
  boundary name of six, and ``gmshio`` gave all six names all 64 boundary faces;
* msh22: every element was written once per group, so each of six names read back all
  64 faces instead of its own 8 or 12, and a two-region planar mesh had each triangle
  twice.

``write_msh`` now gives each physical group its own entity, numbered from 1 per
dimension in the order the groups are written. Files with one group per dimension are
unchanged byte for byte.

A triangle outside every region (region -1, physical tag 0) is not saved by Gmsh, so
after a re-save the boundary edges around it refer to nodes no triangle uses and
``read_msh`` refuses the file; that limitation is pinned here too.

Every file is written as bytes, so the tests see the same bytes on Windows.
"""

import subprocess

import numpy as np
import pytest

from galerkin import box_mesh, read_msh, write_msh
from galerkin.gmsh import GmshFormatError
from galerkin.mesh import Mesh, layered_rectangle_mesh

SOLID = box_mesh(1.0, 0.8, 0.6, 3, 2, 2)
PLANAR = layered_rectangle_mesh([0.4, 1.0], 0.5, 2, 2, region_names=["a", "b"])

MESHES = {
    "solid": (SOLID, None),
    "solid with tags": (SOLID, {"z1": 7, "x0": 3, "x1": 2, "y0": 11, "y1": 4, "z0": 5}),
    "planar": (PLANAR, None),
}


def _entities(path):
    """{(element type, elementary tag): set of physical tags} from a written 2.2 file."""
    lines = path.read_bytes().decode("utf-8").split("\n")
    start = lines.index("$Elements") + 2
    out = {}
    for line in lines[start:lines.index("$EndElements")]:
        f = line.split()
        out.setdefault((int(f[1]), int(f[4])), set()).add(int(f[3]))
    return out


@pytest.mark.parametrize("case", list(MESHES))
def test_each_entity_carries_one_physical_group(case, tmp_path):
    mesh, physical = MESHES[case]
    path = tmp_path / "m.msh"
    write_msh(mesh, path, physical)
    entities = _entities(path)
    assert all(len(groups) == 1 for groups in entities.values()), entities
    # and each group lives in one entity
    owners = {}
    for (etype, entity), groups in entities.items():
        owners.setdefault((etype, groups.pop()), set()).add(entity)
    assert all(len(e) == 1 for e in owners.values()), owners


def test_one_group_per_dimension_keeps_entity_one(tmp_path):
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    one = type(mesh)(mesh.nodes, mesh.tets, {"wall": np.unique(mesh.boundary_faces())})
    path = tmp_path / "m.msh"
    write_msh(one, path)
    assert set(_entities(path)) == {(2, 1), (4, 1)}


# ---------------------------------------------------------------------------
# Gmsh 4.15.2 reading and saving the file

def _gmsh_command():
    try:
        import gmshio
    except ImportError:
        return None
    return gmshio.gmsh_command()


needs_gmsh = pytest.mark.skipif(_gmsh_command() is None, reason="gmshio or Gmsh not found")


def _resave(src, dst, fmt):
    subprocess.run([*_gmsh_command(), str(src), "-save", "-format", fmt, "-o", str(dst), "-v", "0"],
                   check=True, capture_output=True, timeout=120)


def _canonical(faces):
    return sorted(map(tuple, np.sort(np.asarray(faces), axis=1).tolist()))


def _by_coordinates(nodes, faces):
    """Faces as sorted coordinate tuples, so node numbering does not matter."""
    return sorted(tuple(sorted(map(tuple, np.round(nodes[f], 12).tolist())))
                  for f in np.asarray(faces).tolist())


@needs_gmsh
@pytest.mark.parametrize("fmt", ["msh22", "msh41"])
@pytest.mark.parametrize("case", list(MESHES))
def test_galerkin_reads_every_group_back_after_gmsh_saves_it(case, fmt, tmp_path):
    mesh, physical = MESHES[case]
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    write_msh(mesh, src, physical)
    _resave(src, dst, fmt)
    before, after = read_msh(src), read_msh(dst)
    if hasattr(before, "tets"):
        assert sorted(after.tagged_faces) == sorted(before.tagged_faces)
        for name, faces in before.tagged_faces.items():
            assert _by_coordinates(after.nodes, after.tagged_faces[name]) == \
                _by_coordinates(before.nodes, faces), name
        assert len(after.tets) == len(before.tets)
    else:
        assert sorted(after.boundary_edges) == sorted(before.boundary_edges)
        for name, edges in before.boundary_edges.items():
            assert _by_coordinates(after.nodes, after.boundary_edges[name]) == \
                _by_coordinates(before.nodes, edges), name
        assert after.region_names == before.region_names
        assert len(after.triangles) == len(before.triangles)
        assert np.bincount(after.regions).tolist() == np.bincount(before.regions).tolist()


@needs_gmsh
@pytest.mark.parametrize("case", list(MESHES))
def test_gmshio_reads_every_group_back_after_gmsh_saves_it(case, tmp_path):
    import gmshio
    mesh, physical = MESHES[case]
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    write_msh(mesh, src, physical)
    _resave(src, dst, "msh41")
    before = read_msh(src)
    if hasattr(before, "tets"):
        back = gmshio.to_fem3d(gmshio.read_msh(dst))
        assert sorted(back.boundary_faces) == sorted(before.tagged_faces)
        for name, faces in before.tagged_faces.items():
            assert _by_coordinates(back.nodes, back.boundary_faces[name]) == \
                _by_coordinates(before.nodes, faces), name
    else:
        back = gmshio.to_fem2d(gmshio.read_msh(dst))
        assert sorted(back.boundary_edges) == sorted(before.boundary_edges)
        for name, edges in before.boundary_edges.items():
            assert _by_coordinates(back.nodes, back.boundary_edges[name]) == \
                _by_coordinates(before.nodes, edges), name
        assert back.region_names == before.region_names
        assert np.bincount(back.regions).tolist() == np.bincount(before.regions).tolist()


@needs_gmsh
@pytest.mark.parametrize("fmt", ["msh22", "msh41"])
def test_gmsh_drops_triangles_outside_every_region(fmt, tmp_path):
    regions = PLANAR.regions.copy()
    regions[:3] = -1
    mesh = Mesh(PLANAR.nodes, PLANAR.triangles, PLANAR.boundary, PLANAR.boundary_edges,
                regions, PLANAR.region_names)
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    write_msh(mesh, src)
    assert (read_msh(src).regions == -1).sum() == 3
    _resave(src, dst, fmt)
    with pytest.raises(GmshFormatError, match="references nodes not in any triangle"):
        read_msh(dst)


# ---------------------------------------------------------------------------
# A negative physical tag after Gmsh saves the file
#
# Measured with Gmsh 4.15.2 before the fix, on SOLID written with x0 = -1, y0 = -3,
# z0 = -5: a msh22 save keeps `2 -1 "x0"` in $PhysicalNames but writes tag 1 on each
# element line and reverses its nodes, so read_msh named the group "1" (and "3", "5")
# and its faces came back wound the other way. Gmsh itself, reading that file and
# saving msh41, puts the entity in group +1. A msh41 save keeps -1 and the winding.

NEGATIVE = {"x0": -1, "x1": 2, "y0": -3, "y1": 4, "z0": -5, "z1": 6}


def _oriented(mesh, faces):
    """Faces as coordinate cycles starting at the smallest corner, so winding counts."""
    out = set()
    for f in np.asarray(faces).tolist():
        c = [tuple(np.round(mesh.nodes[v], 12).tolist()) for v in f]
        k = c.index(min(c))
        out.add(tuple(c[k:] + c[:k]))
    return out


def _as_gmsh_msh22_saves_it(raw: bytes, tag: int) -> bytes:
    """``raw`` with the element lines of group ``tag`` (< 0) as a Gmsh 4.15.2 msh22 save
    writes them: the positive tag, the nodes in reverse order."""
    lines = raw.decode("utf-8").split("\n")
    start = lines.index("$Elements") + 2
    for i in range(start, lines.index("$EndElements")):
        f = lines[i].split()
        if int(f[3]) == tag:
            lines[i] = " ".join(f[:3] + [str(-tag)] + f[4:5] + f[5:][::-1])
    return "\n".join(lines).encode("utf-8")


def test_a_negative_tag_written_by_write_msh_reads_back(tmp_path):
    path = tmp_path / "m.msh"
    write_msh(SOLID, path, NEGATIVE)
    assert sorted(read_msh(path).tagged_faces) == sorted(NEGATIVE)


@pytest.mark.parametrize("case", ["solid", "planar"])
def test_a_group_whose_negative_tag_lost_its_sign_is_refused(case, tmp_path):
    mesh, physical = (SOLID, NEGATIVE) if case == "solid" else \
        (PLANAR, {"bottom": -1, "left": 2, "right": -3, "top": 4})
    src, path = tmp_path / "a.msh", tmp_path / "m.msh"
    write_msh(mesh, src, physical)
    path.write_bytes(_as_gmsh_msh22_saves_it(src.read_bytes(), -1))
    kind, name = ("surface", "x0") if case == "solid" else ("curve", "bottom")
    with pytest.raises(GmshFormatError) as err:
        read_msh(path)
    message = str(err.value)
    assert message.startswith(f"read_msh: path {str(path)!r}: physical {kind} 1 has no name, but "
                              f"physical {kind} -1 is named {name!r}."), message
    assert "-format msh41" in message, message


def test_a_positive_group_beside_an_unrelated_negative_name_still_reads(tmp_path):
    """Only a group t without a name while -t has one is refused."""
    path = tmp_path / "m.msh"
    write_msh(SOLID, path, {"x0": -1, "x1": 1, "y0": 3, "y1": 4, "z0": 5, "z1": 6})
    assert sorted(read_msh(path).tagged_faces) == ["x0", "x1", "y0", "y1", "z0", "z1"]


@needs_gmsh
def test_gmsh_msh22_save_of_a_negative_tag_is_refused(tmp_path):
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    write_msh(SOLID, src, NEGATIVE)
    _resave(src, dst, "msh22")
    with pytest.raises(GmshFormatError, match=r"physical surface 1 has no name, but physical "
                                              r"surface -1 is named 'x0'"):
        read_msh(dst)


@needs_gmsh
def test_gmsh_msh41_save_keeps_a_negative_tag_and_its_winding(tmp_path):
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    write_msh(SOLID, src, NEGATIVE)
    _resave(src, dst, "msh41")
    before, after = read_msh(src), read_msh(dst)
    assert sorted(after.tagged_faces) == sorted(NEGATIVE)
    for name in NEGATIVE:
        assert _oriented(after, after.tagged_faces[name]) == \
            _oriented(before, before.tagged_faces[name]), name
