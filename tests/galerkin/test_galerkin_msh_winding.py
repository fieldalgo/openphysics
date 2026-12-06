"""Winding of the boundary triangles ``write_msh`` writes for a tetrahedral mesh.

Measured before the fix: ``write_msh`` wrote the faces of ``Mesh3D.boundary_faces()``,
which are sorted node triples, so about half of them pointed into the mesh. After
``read_msh`` (and after Gmsh 4.15.2 re-saved the file as msh41 or msh22),
``Mesh3D.check()`` reported 24 of 48 tagged faces of ``box_mesh(1, 1, 1, 2, 2, 2)``
wound inward, and ``gmshio.to_fem3d`` kept the same 24 inward faces.

``write_msh`` now writes ``outward_boundary_faces()``: the same faces in the same order,
only the node order inside a triangle changes, so node, cell and group lines keep
their bytes.
"""

import subprocess

import numpy as np
import pytest

from galerkin import Mesh3D, box_mesh, read_msh, write_msh

MESHES = {
    "unit 2x2x2": box_mesh(1.0, 1.0, 1.0, 2, 2, 2),
    "box 3x2x4": box_mesh(2.0, 1.0, 3.0, 3, 2, 4),
}


def _inward(mesh, tagged_faces):
    """How many faces of tagged_faces are not a cyclic rotation of the outward-wound face."""
    outward = {tuple(sorted(f)): f for f in mesh.outward_boundary_faces().tolist()}
    count = 0
    for faces in tagged_faces.values():
        for f in np.asarray(faces).tolist():
            g = outward[tuple(sorted(f))]
            count += f not in (g, g[1:] + g[:1], g[2:] + g[:2])
    return count


def _triangle_lines(path):
    lines = path.read_bytes().decode("utf-8").split("\n")
    body = lines[lines.index("$Elements") + 2:lines.index("$EndElements")]
    return [line.split() for line in body if line.split()[1] == "2"]


@pytest.mark.parametrize("case", list(MESHES))
def test_written_boundary_faces_point_out_of_the_mesh(case, tmp_path):
    mesh = MESHES[case]
    path = tmp_path / "m.msh"
    write_msh(mesh, path)
    back = read_msh(path)
    assert _inward(back, back.tagged_faces) == 0
    back.check()


@pytest.mark.parametrize("case", list(MESHES))
def test_only_the_node_order_inside_a_triangle_changes(case, tmp_path):
    mesh = MESHES[case]
    path = tmp_path / "m.msh"
    write_msh(mesh, path)
    written = [sorted(int(v) - 1 for v in f[-3:]) for f in _triangle_lines(path)]
    assert written == mesh.boundary_faces().tolist()


def _gmsh_command():
    try:
        import gmshio
    except ImportError:
        return None
    return gmshio.gmsh_command()


needs_gmsh = pytest.mark.skipif(_gmsh_command() is None, reason="gmshio or Gmsh not found")


@needs_gmsh
@pytest.mark.parametrize("fmt", ["msh41", "msh22"])
def test_faces_stay_outward_after_gmsh_saves_the_file(fmt, tmp_path):
    src, dst = tmp_path / "m.msh", tmp_path / f"m.{fmt}.msh"
    write_msh(MESHES["unit 2x2x2"], src)
    subprocess.run([*_gmsh_command(), str(src), "-save", "-format", fmt, "-o", str(dst), "-v", "0"],
                   check=True, capture_output=True, timeout=120)
    back = read_msh(dst)
    assert sum(len(f) for f in back.tagged_faces.values()) == 48
    assert _inward(back, back.tagged_faces) == 0
    back.check()
    if fmt == "msh41":                       # gmshio reads format 4.1 only
        import gmshio
        fem = gmshio.to_fem3d(gmshio.read_msh(dst))
        solid = Mesh3D(fem.nodes, fem.tetrahedra, {})
        assert _inward(solid, fem.boundary_faces) == 0
