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
