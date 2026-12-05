# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``to_fem3d`` keeps surface groups that lie inside the mesh out of the boundary.

A physical surface whose every triangle has a tetrahedron on both sides (an
interface between two volumes, such as the ``"a|b"`` groups that
``meshine.write_msh(..., interfaces=True)`` writes) used to land in
``boundary_faces`` with the walls, so ``galerkin.from_mesher`` refused the mesh
("tagged faces are not exterior faces"). Such a group now goes to
``interior_faces``. A group with at least one exterior triangle stays a boundary
group as before, and a mesh without interior groups converts exactly as before.
"""

import numpy as np
import pytest

from gmshio import find_gmsh, generate, read_msh, to_fem3d

needs_gmsh = pytest.mark.skipif(find_gmsh() is None, reason="gmsh executable not found")

# two tetrahedra sharing the face (1, 2, 3); 0-based node indices
NODES = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
TETS = {"lower": [(0, 1, 2, 3)], "upper": [(1, 2, 3, 4)]}
WALLS = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 4), (1, 4, 3), (2, 3, 4)]
SEAM = [(1, 2, 3)]


def _write(path, surfaces):
    """MSH 4.1 ASCII with one entity per physical group, written with "\\n" line ends."""
    names = list(surfaces) + list(TETS)
    lines = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(names))]
    lines += [f'2 {j + 1} "{n}"' for j, n in enumerate(surfaces)]
    lines += [f'3 {len(surfaces) + i + 1} "{n}"' for i, n in enumerate(TETS)]
    lines += ["$EndPhysicalNames", "$Entities", f"0 0 {len(surfaces)} {len(TETS)}"]
    lines += [f"{j + 1} 0 0 0 1 1 1 1 {j + 1} 0" for j in range(len(surfaces))]
    lines += [f"{i + 1} 0 0 0 1 1 1 1 {len(surfaces) + i + 1} 0" for i in range(len(TETS))]
    lines += ["$EndEntities", "$Nodes", f"1 {len(NODES)} 1 {len(NODES)}", f"3 1 0 {len(NODES)}"]
    lines += [str(k + 1) for k in range(len(NODES))]
    lines += [" ".join(map(str, p)) for p in NODES]
    lines.append("$EndNodes")
    blocks = [(2, j + 1, 2, cells) for j, cells in enumerate(surfaces.values())]
    blocks += [(3, i + 1, 4, cells) for i, cells in enumerate(TETS.values())]
    total = sum(len(b[3]) for b in blocks)
    lines += ["$Elements", f"{len(blocks)} {total} 1 {total}"]
    tag = 1
    for dim, entity, etype, cells in blocks:
        lines.append(f"{dim} {entity} {etype} {len(cells)}")
        for row in cells:
            lines.append(f"{tag} " + " ".join(str(v + 1) for v in row))
            tag += 1
    lines.append("$EndElements")
    path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
    return read_msh(path)


def _canonical(faces):
    return sorted(tuple(sorted(f)) for f in np.asarray(faces).tolist())


def test_a_group_inside_the_mesh_is_not_boundary(tmp_path):
    fem = to_fem3d(_write(tmp_path / "seam.msh", {"walls": WALLS, "seam": SEAM}))
    assert list(fem.boundary_faces) == ["walls"] and list(fem.boundary_nodes) == ["walls"]
    assert list(fem.interior_faces) == ["seam"]
    assert _canonical(fem.interior_faces["seam"]) == [(1, 2, 3)]
    assert _canonical(fem.boundary_faces["walls"]) == _canonical(WALLS)


def test_from_mesher_accepts_the_mesh(tmp_path):
    galerkin = pytest.importorskip("galerkin")
    fem = to_fem3d(_write(tmp_path / "seam.msh", {"walls": WALLS, "seam": SEAM}))
    mesh = galerkin.from_mesher(fem)
    assert sorted(mesh.tagged_faces) == ["walls"]


def test_a_group_with_an_exterior_triangle_stays_boundary(tmp_path):
    fem = to_fem3d(_write(tmp_path / "mixed.msh", {"walls": WALLS[1:], "mixed": SEAM + WALLS[:1]}))
    assert list(fem.boundary_faces) == ["walls", "mixed"]
    assert fem.interior_faces == {}
    assert _canonical(fem.boundary_faces["mixed"]) == _canonical(SEAM + WALLS[:1])


def test_a_mesh_without_interior_groups_converts_as_before(tmp_path):
    fem = to_fem3d(_write(tmp_path / "walls.msh", {"walls": WALLS}))
    assert fem.interior_faces == {}
    assert list(fem.boundary_faces) == ["walls"]
    assert fem.boundary_faces["walls"].tolist() == [list(f) for f in WALLS]
    assert fem.boundary_nodes["walls"].tolist() == [0, 1, 2, 3, 4]


@needs_gmsh
def test_a_physical_surface_between_two_gmsh_volumes_is_interior():
    script = "\n".join([
        'SetFactory("OpenCASCADE");',
        "Box(1) = {0, 0, 0, 1, 1, 0.5};",
        "Box(2) = {0, 0, 0.5, 1, 1, 0.5};",
        "v() = BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; };",
        'Physical Volume("lower") = {1};',
        'Physical Volume("upper") = {2};',
        "s() = Abs(Boundary{ Volume{1}; });",
        "t() = Abs(Boundary{ Volume{2}; });",
        "seam() = {};",
        "For i In {0:#s()-1}",
        "  For j In {0:#t()-1}",
        "    If (s(i) == t(j))",
        "      seam() += s(i);",
        "    EndIf",
        "  EndFor",
        "EndFor",
        "walls() = s();",
        "walls() -= seam();",
        "walls() += t();",
        "walls() -= seam();",
        'Physical Surface("walls") = {walls()};',
        'Physical Surface("seam") = {seam()};',
        ""])
    fem = to_fem3d(generate(script, dim=3, clmax=0.5, verbosity=0))
    assert list(fem.boundary_faces) == ["walls"] and list(fem.interior_faces) == ["seam"]
    seam = fem.nodes[np.unique(fem.interior_faces["seam"])]
    assert np.allclose(seam[:, 2], 0.5)
    galerkin = pytest.importorskip("galerkin")
    assert sorted(galerkin.from_mesher(fem).tagged_faces) == ["walls"]


def test_the_face_keys_do_not_overflow_for_many_nodes():
    # past about 2.1 million nodes n**3 no longer fits in int64; the fallback must agree
    from gmshio.fem import _shared_faces
    tets = np.array([t for cells in TETS.values() for t in cells])
    faces = np.array(WALLS + SEAM)
    small, large = _shared_faces(tets, len(NODES)), _shared_faces(tets, 2 ** 21 + 5)
    assert small(faces).tolist() == large(faces).tolist() == [False] * 6 + [True]
