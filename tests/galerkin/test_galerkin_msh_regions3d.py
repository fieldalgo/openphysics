# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The regions and interfaces of a tetrahedral mesh through ``write_msh`` and ``read_msh``.

Until 2026-12-24 ``write_msh`` put every tetrahedron of a ``Mesh3D`` into one volume called "domain", without a word: a
mesh of two materials came back as one, and its interfaces were gone. A mesh with nothing to lose is written byte for
byte as before (the two hashes are of files that the code before the change wrote).
"""
import hashlib

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh, read_msh, rectangle_mesh, write_msh
from galerkin.hexahedra import QuadraticHexMesh3D, box_hex_mesh

BOX_SHA = "f5c11838b700909b902d8826db410c499817f97f6b3d267c53f96dd3eb58133f"
RECTANGLE_SHA = "5449849713d007918fbda2672c1bf6ea72f7f9e023e7b7caec287c3154a2c449"


def two_regions(names=("steel", "glass"), key=(0, 1), interface_names=None, interfaces=True):
    """Cells left and right of x = 0.5 in a box, and the faces between them wound from ``names[key[0]]`` to the other."""
    box = box_mesh(1.0, 0.5, 0.25, 4, 2, 1)
    regions = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    faces = []
    for tet in box.tets[regions == key[0]]:
        for local in ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)):                 # outward from the tetrahedron
            if np.all(box.nodes[tet[list(local)], 0] == 0.5):
                faces.append(tet[list(local)])
    pair = names[key[0]], names[key[1]]
    return Mesh3D(box.nodes, box.tets, regions=regions, region_names=list(names), tagged_faces=box.tagged_faces,
                  interfaces={pair: np.array(faces)} if interfaces else None,
                  interface_names={pair: interface_names} if interface_names else None)


def faces_as_sets(faces):
    return sorted(tuple(sorted(f)) for f in np.asarray(faces).tolist())


@pytest.mark.parametrize("name", [None, "bond line"])
@pytest.mark.parametrize("key", [(0, 1), (1, 0)])
def test_regions_faces_and_interfaces_come_back(tmp_path, name, key):
    mesh = two_regions(key=key, interface_names=name)
    write_msh(mesh, tmp_path / "m.msh")
    back = read_msh(tmp_path / "m.msh")
    assert back.region_names == ["steel", "glass"]
    for field in ("nodes", "tets", "regions"):
        assert np.array_equal(getattr(back, field), getattr(mesh, field)), field
    assert {k: faces_as_sets(v) for k, v in back.tagged_faces.items()} == {k: faces_as_sets(v) for k, v in mesh.tagged_faces.items()}
    assert back.boundary.keys() == mesh.boundary.keys() and all(np.array_equal(back.boundary[k], np.unique(v)) for k, v in mesh.boundary.items())
    ((pair, faces),), ((given, written),) = back.interfaces.items(), mesh.interfaces.items()
    assert pair == ("glass", "steel") and faces_as_sets(faces) == faces_as_sets(written) and len(faces) == 4
    assert back.interface_names[pair] == (name or "|".join(given))
    x = back.nodes[faces]                                                          # wound from the first region to the second
    assert (np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])[:, 0] < 0).all()
    back.check()
    first, second = tmp_path / "first.msh", tmp_path / "second.msh"
    write_msh(back, first)
    write_msh(read_msh(first), second)
    assert first.read_bytes() == second.read_bytes()


def test_a_mesh_with_nothing_to_lose_is_written_as_before(tmp_path):
    def sha(mesh):
        write_msh(mesh, tmp_path / "m.msh")
        return hashlib.sha256((tmp_path / "m.msh").read_bytes()).hexdigest()
    box = box_mesh(1.0, 0.5, 0.25, 2, 1, 1)
    assert box.region_names == ["domain"] and sha(box) == BOX_SHA
    assert sha(Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces)) == BOX_SHA
    assert sha(rectangle_mesh(1.0, 0.5, 2, 1)) == RECTANGLE_SHA


def test_one_region_keeps_its_name(tmp_path):
    box = box_mesh(1.0, 0.5, 0.25, 2, 1, 1)
    write_msh(Mesh3D(box.nodes, box.tets, regions=box.regions, region_names=["core"], tagged_faces=box.tagged_faces), tmp_path / "m.msh")
    assert read_msh(tmp_path / "m.msh").region_names == ["core"]


def test_a_conductivity_per_region_gives_the_same_heat_after_a_round_trip(tmp_path):
    from galerkin.thermal3d import solve_steady_heat_3d
    mesh = two_regions()
    write_msh(mesh, tmp_path / "m.msh")

    def middle(m):
        held = {int(n): t for tag, t in (("x0", 1.0), ("x1", 0.0)) for n in m.boundary[tag]}
        t = solve_steady_heat_3d(m, thermal_conductivity={"steel": 50.0, "glass": 1.0}, prescribed_temperature=held).temperature
        return float(np.asarray(t)[m.nodes[:, 0] == 0.5].mean())
    assert middle(read_msh(tmp_path / "m.msh")) == middle(mesh) == pytest.approx(50 / 51, rel=1e-9)


def test_what_cannot_come_back_is_refused_before_the_file_is_opened(tmp_path):
    path = tmp_path / "m.msh"
    good = two_regions()
    (pair, faces), = good.interfaces.items()

    def changed(**more):
        given = {"regions": good.regions, "region_names": good.region_names, "tagged_faces": good.tagged_faces, "interfaces": good.interfaces}
        return Mesh3D(good.nodes, good.tets, **{**given, **more})
    for mesh, words in (
            (changed(region_names=["steel", "glass", "air"]), "region 'air' has no tetrahedron"),
            (changed(interface_names={pair: "x0"}), "which another surface group has"),
            (changed(interfaces={pair: good.tagged_faces["x0"]}), "do not lie between these two regions"),
            (changed(regions=None, region_names=None), "needs mesh.regions")):
        with pytest.raises(ValueError, match=words):
            write_msh(mesh, path)
    hexes = box_hex_mesh([0, 1], [0, 1], [0, 1])
    for mesh in (QuadraticMesh3D.from_mesh(good), hexes, QuadraticHexMesh3D.from_mesh(hexes)):
        with pytest.raises(TypeError, match=f"not {type(mesh).__name__}: second-order"):
            write_msh(mesh, path)
    assert not path.exists()
