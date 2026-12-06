"""Physical groups without elements in a file ``read_msh`` reads.

Measured with Gmsh 4.15.2 before the change: meshing a ``.geo`` that declares an empty
group (``Physical Curve("empty", 9) = {};``) writes it to ``$PhysicalNames`` in both
msh22 and msh41, and ``gmshio.to_fem2d`` keeps it as ``boundary_edges["empty"]`` of
shape (0, 2); ``gmshio.to_fem3d`` keeps an empty surface as ``boundary_faces`` of shape
(0, 3) and an empty volume as a ``region_names`` entry with no tetrahedron. galerkin's
``read_msh`` dropped all three, so the two readers disagreed on the same file and a
boundary condition naming the group failed later with a bare ``KeyError``.

``read_msh`` now keeps them as gmshio does. An empty group whose name a group with
elements already has adds nothing. ``write_msh`` still refuses to write a group
without elements (a Gmsh re-save drops it).

Every file is written as bytes, so the tests see the same bytes on Windows.
"""

import subprocess

import numpy as np
import pytest

from galerkin import box_mesh, read_msh, write_msh
from galerkin.mesh import layered_rectangle_mesh

PLANAR = layered_rectangle_mesh([0.4, 1.0], 0.5, 2, 2, region_names=["a", "b"])
SOLID = box_mesh(1, 1, 1, 2, 2, 2)


def _with_names(mesh, *lines: str) -> bytes:
    """What write_msh writes for ``mesh``, with more $PhysicalNames entries ``lines``."""
    import os
    import tempfile
    fd, path = tempfile.mkstemp(suffix=".msh")
    os.close(fd)
    try:
        write_msh(mesh, path)
        with open(path, "rb") as fh:
            raw = fh.read()
    finally:
        os.unlink(path)
    head, rest = raw.split(b"$PhysicalNames\n", 1)
    count, rest = rest.split(b"\n", 1)
    extra = b"".join(line.encode("utf-8") + b"\n" for line in lines)
    return head + b"$PhysicalNames\n" + str(int(count) + len(lines)).encode() + b"\n" + extra + rest


def _read(tmp_path, raw):
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    return read_msh(path)


def test_an_empty_planar_curve_is_an_empty_boundary(tmp_path):
    mesh = _read(tmp_path, _with_names(PLANAR, '1 99 "ghost"'))
    assert mesh.boundary_edges["ghost"].shape == (0, 2)
    assert mesh.boundary["ghost"].shape == (0,)
    for name, edges in PLANAR.boundary_edges.items():
        assert len(mesh.boundary_edges[name]) == len(edges), name
    assert list(mesh.boundary_edges) == ["bottom", "left", "right", "top", "ghost"]   # tag order


def test_an_empty_planar_surface_is_a_region_without_cells(tmp_path):
    mesh = _read(tmp_path, _with_names(PLANAR, '2 99 "void"'))
    assert mesh.region_names == ["a", "b", "void"]
    assert np.bincount(mesh.regions, minlength=3).tolist() == [8, 8, 0]


def test_an_empty_solid_surface_is_an_empty_tagged_group(tmp_path):
    mesh = _read(tmp_path, _with_names(SOLID, '2 99 "ghost"'))
    assert mesh.tagged_faces["ghost"].shape == (0, 3)
    assert mesh.boundary["ghost"].shape == (0,)
    assert {k: len(v) for k, v in mesh.tagged_faces.items() if k != "ghost"} == \
        {name: 8 for name in SOLID.boundary}
    assert mesh.interfaces == {}


def test_an_empty_volume_is_a_region_without_cells(tmp_path):
    mesh = _read(tmp_path, _with_names(SOLID, '3 99 "void"'))
    assert mesh.region_names == ["domain", "void"]
    assert np.bincount(mesh.regions, minlength=2).tolist() == [len(SOLID.tets), 0]


def test_an_empty_volume_adds_no_regions_when_some_tetrahedra_have_none(tmp_path):
    """Regions are kept only when every tetrahedron lies in a volume; that is unchanged."""
    raw = _with_names(SOLID, '3 99 "void"').decode("utf-8")
    lines = raw.split("\n")
    start = lines.index("$Elements") + 2
    at = next(i for i in range(start, len(lines)) if lines[i].split()[1:2] == ["4"])
    f = lines[at].split()
    lines[at] = " ".join(f[:3] + ["0"] + f[4:])
    mesh = _read(tmp_path, "\n".join(lines).encode("utf-8"))
    assert mesh.regions is None and mesh.region_names is None


def test_an_empty_group_named_like_a_full_one_adds_nothing(tmp_path):
    mesh = _read(tmp_path, _with_names(PLANAR, '1 99 "left"', '1 98 "ghost"', '1 97 "ghost"'))
    assert len(mesh.boundary_edges["left"]) == len(PLANAR.boundary_edges["left"])
    assert list(mesh.boundary_edges).count("ghost") == 1


# ---------------------------------------------------------------------------
# Files Gmsh 4.15.2 writes itself, read by galerkin and by gmshio

def _gmsh_command():
    try:
        import gmshio
    except ImportError:
        return None
    return gmshio.gmsh_command()


needs_gmsh = pytest.mark.skipif(_gmsh_command() is None, reason="gmshio or Gmsh not found")

GEO_2D = """Point(1) = {0, 0, 0, 0.5}; Point(2) = {1, 0, 0, 0.5};
Point(3) = {1, 1, 0, 0.5}; Point(4) = {0, 1, 0, 0.5};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4}; Plane Surface(1) = {1};
Physical Curve("bottom", 8) = {1}; Physical Curve("empty", 9) = {};
Physical Surface("a", 1) = {1}; Physical Surface("void", 2) = {};
"""

GEO_3D = """SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Physical Volume("a", 1) = {1}; Physical Volume("void", 3) = {};
Physical Surface("x0", 10) = {1}; Physical Surface("empty", 11) = {};
Mesh.MeshSizeMax = 0.6;
"""


def _mesh(tmp_path, geo, dim, fmt):
    src, dst = tmp_path / "g.geo", tmp_path / f"g-{fmt}.msh"
    src.write_bytes(geo.encode("utf-8"))
    subprocess.run([*_gmsh_command(), str(src), f"-{dim}", "-format", fmt, "-o", str(dst), "-v", "0"],
                   check=True, capture_output=True, timeout=120)
    return dst


@needs_gmsh
@pytest.mark.parametrize("fmt", ["msh22", "msh41"])
def test_gmsh_planar_empty_groups_read_as_gmshio_reads_them(fmt, tmp_path):
    import gmshio
    mesh = read_msh(_mesh(tmp_path, GEO_2D, 2, fmt))
    other = gmshio.to_fem2d(gmshio.read_msh(_mesh(tmp_path, GEO_2D, 2, "msh41")))
    assert list(mesh.boundary_edges) == list(other.boundary_edges) == ["bottom", "empty"]
    assert mesh.boundary_edges["empty"].shape == other.boundary_edges["empty"].shape == (0, 2)
    assert mesh.region_names == other.region_names == ["a", "void"]
    assert np.bincount(mesh.regions, minlength=2).tolist() == \
        np.bincount(other.regions, minlength=2).tolist()


@needs_gmsh
@pytest.mark.parametrize("fmt", ["msh22", "msh41"])
def test_gmsh_solid_empty_groups_read_as_gmshio_reads_them(fmt, tmp_path):
    import gmshio
    mesh = read_msh(_mesh(tmp_path, GEO_3D, 3, fmt))
    other = gmshio.to_fem3d(gmshio.read_msh(_mesh(tmp_path, GEO_3D, 3, "msh41")))
    assert list(mesh.tagged_faces) == list(other.boundary_faces) == ["x0", "empty"]
    assert mesh.tagged_faces["empty"].shape == other.boundary_faces["empty"].shape == (0, 3)
    assert mesh.region_names == other.region_names == ["a", "void"]
    assert np.bincount(mesh.regions, minlength=2).tolist() == \
        np.bincount(other.regions, minlength=2).tolist()
