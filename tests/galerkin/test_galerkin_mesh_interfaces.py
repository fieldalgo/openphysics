"""gmshio's ``interior_faces`` reach ``Mesh3D.interfaces`` through ``from_mesher``.

Measured before: ``from_mesher(gmshio.to_fem3d(...))`` of a meshine stack written with
``write_msh(interfaces=True)`` returned ``interfaces == {}``; the two interface groups
``"die|mold"`` and ``"die|substrate"`` that gmshio had kept apart in ``interior_faces``
were dropped without a word. ``read_msh`` of the same file put them in
``tagged_faces``, so ``check()`` failed and ``dirichlet_from_faces`` fixed nodes inside
the mesh; it now stores them as interfaces by the same rule.

The region pair of an interface comes from the two tetrahedra on each face, never
from splitting the name at ``|`` (a region name may contain one), and the faces are
wound from the first region of the name-sorted pair to the second, as meshine's
``TetMesh.interfaces``. The expected interfaces here come from a brute-force walk over
the faces of every tetrahedron, independent of the code under test.
"""

import re

import numpy as np
import pytest

from galerkin import box_mesh, from_mesher

LAYERS = {"substrate": (0.0, 0.4), "die": (0.4, 0.6), "mo|ld": (0.6, 1.0)}


def _layered(names=LAYERS):
    """A Kuhn box 2x2x5 with tetrahedra assigned to z layers; box sides tagged."""
    box = box_mesh(1.0, 1.0, 1.0, 2, 2, 5)
    z = box.nodes[box.tets].mean(axis=1)[:, 2]
    region_names = list(names)
    regions = np.array([next(i for i, (lo, hi) in enumerate(names.values()) if lo <= c < hi)
                        for c in z])
    return box, regions, region_names


def _brute_force_interfaces(nodes, tets, regions, names):
    """{(a, b): set of faces as rotations starting at the smallest node}, wound a -> b."""
    owners = {}
    for t, tet in enumerate(tets.tolist()):
        for skip in range(4):
            face = tuple(sorted(v for i, v in enumerate(tet) if i != skip))
            owners.setdefault(face, []).append((t, tet[skip]))
    out = {}
    for face, own in owners.items():
        if len(own) != 2 or regions[own[0][0]] == regions[own[1][0]]:
            continue
        (ta, apex_a), (tb, _) = sorted(own, key=lambda o: names[regions[o[0]]])
        p = nodes[list(face)]
        normal = np.cross(p[1] - p[0], p[2] - p[0])
        f = list(face) if np.dot(normal, p[0] - nodes[apex_a]) > 0 else [face[0], face[2], face[1]]
        out.setdefault((names[regions[ta]], names[regions[tb]]), set()).add(_rotated(f))
    return out


def _rotated(face):
    r = face.index(min(face))
    return tuple(face[r:] + face[:r])


def _as_sets(interfaces):
    return {k: {_rotated(f) for f in np.asarray(v).tolist()} for k, v in interfaces.items()}


def _source(box, regions, names, interior):
    return {"nodes": box.nodes, "tetrahedra": box.tets, "regions": regions,
            "region_names": names, "boundary_faces": box.tagged_faces,
            "interior_faces": interior}


def _interior_groups(box, regions, names):
    expected = _brute_force_interfaces(box.nodes, box.tets, regions, names)
    return expected, {f"{a}|{b}": np.array(sorted(faces)) for (a, b), faces in expected.items()}


def test_interior_faces_become_interfaces_wound_from_a_to_b():
    box, regions, names = _layered()
    expected, interior = _interior_groups(box, regions, names)
    assert sorted(expected) == [("die", "mo|ld"), ("die", "substrate")]
    # hand the groups over wound the wrong way round: the winding comes from the tetrahedra
    flipped = {k: v[:, [0, 2, 1]] for k, v in interior.items()}
    mesh = from_mesher(_source(box, regions, names, flipped))
    assert list(mesh.interfaces) == sorted(expected)
    assert _as_sets(mesh.interfaces) == expected
    assert sorted(mesh.tagged_faces) == sorted(box.tagged_faces)
    mesh.check()


def test_a_group_is_keyed_by_its_regions_whatever_its_name():
    box, regions, names = _layered()
    expected, interior = _interior_groups(box, regions, names)
    renamed = {"seam": interior["die|substrate"], "x|y": interior["die|mo|ld"]}
    mesh = from_mesher(_source(box, regions, names, renamed))
    assert _as_sets(mesh.interfaces) == expected


def test_a_mesh_without_interior_faces_is_unchanged():
    box, regions, names = _layered()
    mesh = from_mesher(_source(box, regions, names, {}))
    assert mesh.interfaces == {}


@pytest.mark.parametrize("change,phrase", [
    ("one pair twice", "both lie between regions 'die' and 'substrate'"),
    ("same region", "on both sides"),
    ("two pairs", "more than one pair of regions"),
    ("exterior", "not shared by two tetrahedra"),
])
def test_an_interior_group_that_is_not_one_interface_is_refused(change, phrase):
    box, regions, names = _layered()
    _, interior = _interior_groups(box, regions, names)
    if change == "one pair twice":
        half = interior["die|substrate"]
        interior = {"contact": half[:4], "die|substrate": half[4:]}
    elif change == "same region":
        inside = _brute_force_interfaces(box.nodes, box.tets, np.zeros_like(regions), ["x"])
        assert inside == {}
        # faces between two substrate tetrahedra: z = 0.2 plane
        f = box.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
        plane = f[np.isclose(box.nodes[f][:, :, 2], 0.2).all(axis=1)]
        interior = {"substrate|substrate": np.unique(np.sort(plane, axis=1), axis=0)}
    elif change == "two pairs":
        interior = {"die|substrate": np.concatenate(list(interior.values()))}
    else:
        interior = {"die|substrate": np.concatenate([interior["die|substrate"], box.tagged_faces["z0"]])}
    with pytest.raises(ValueError, match="^from_mesher: interior_faces") as info:
        from_mesher(_source(box, regions, names, interior))
    assert phrase in str(info.value)


def test_a_meshine_stack_through_gmshio_keeps_its_interfaces(tmp_path):
    meshine = pytest.importorskip("meshine")
    gmshio = pytest.importorskip("gmshio")
    box, regions, names = _layered({"substrate": (0.0, 0.4), "die": (0.4, 0.6), "mold": (0.6, 1.0)})
    expected = _brute_force_interfaces(box.nodes, box.tets, regions, names)
    stack = meshine.TetMesh(box.nodes, box.tets, regions, names, box.tagged_faces,
                            interfaces={k: np.array(sorted(v)) for k, v in expected.items()})
    meshine.check(stack)
    path = meshine.write_msh(stack, tmp_path / "s.msh", interfaces=True)
    fem = gmshio.to_fem3d(gmshio.read_msh(path))
    assert sorted(fem.interior_faces) == ["die|mold", "die|substrate"]
    mesh = from_mesher(fem)
    # gmshio keeps the node order of the file, which is meshine's
    assert np.array_equal(mesh.nodes, box.nodes)
    assert _as_sets(mesh.interfaces) == expected


# ---------------------------------------------------------------------------
# read_msh: surface groups inside the mesh

def _msh22(path, box, regions, names, groups, volumes=True):
    """A 2.2 file: each surface group and each region its own physical group and entity."""
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames",
             str(len(groups) + (len(names) if volumes else 0))]
    lines += [f'2 {i + 1} "{name}"' for i, name in enumerate(groups)]
    if volumes:
        lines += [f'3 {100 + i} "{name}"' for i, name in enumerate(names)]
    lines += ["$EndPhysicalNames", "$Nodes", str(len(box.nodes))]
    lines += [f"{i + 1} {x!r} {y!r} {z!r}" for i, (x, y, z) in enumerate(box.nodes.tolist())]
    elements = [(2, i + 1, f) for i, faces in enumerate(groups.values()) for f in np.asarray(faces).tolist()]
    elements += [(4, 100 + r if volumes else 0, t) for t, r in zip(box.tets.tolist(), regions.tolist())]
    lines += ["$EndNodes", "$Elements", str(len(elements))]
    lines += [f"{n + 1} {etype} 2 {tag} {tag or 999} " + " ".join(str(v + 1) for v in nodes)
              for n, (etype, tag, nodes) in enumerate(elements)]
    lines += ["$EndElements", ""]
    path.write_bytes("\n".join(lines).encode("utf-8"))
    return path


def test_read_msh_keeps_interfaces_off_the_boundary(tmp_path):
    from galerkin import read_msh
    box, regions, names = _layered()
    expected, interior = _interior_groups(box, regions, names)
    groups = {**box.tagged_faces, "die|substrate": interior["die|substrate"],
              "seam": interior["die|mo|ld"][:, [0, 2, 1]]}
    mesh = read_msh(_msh22(tmp_path / "m.msh", box, regions, names, groups))
    assert sorted(mesh.tagged_faces) == sorted(mesh.boundary) == sorted(box.tagged_faces)
    assert _as_sets(mesh.interfaces) == expected
    assert mesh.validate() == []


def test_read_msh_reads_a_meshine_stack_written_with_interfaces(tmp_path):
    meshine = pytest.importorskip("meshine")
    from galerkin import read_msh
    box, regions, names = _layered({"substrate": (0.0, 0.4), "die": (0.4, 0.6), "mold": (0.6, 1.0)})
    expected = _brute_force_interfaces(box.nodes, box.tets, regions, names)
    stack = meshine.TetMesh(box.nodes, box.tets, regions, names, box.tagged_faces,
                            interfaces={k: np.array(sorted(v)) for k, v in expected.items()})
    plain = read_msh(meshine.write_msh(stack, tmp_path / "a.msh"))
    full = read_msh(meshine.write_msh(stack, tmp_path / "b.msh", interfaces=True))
    assert sorted(full.tagged_faces) == sorted(plain.tagged_faces) == sorted(box.tagged_faces)
    assert {k: v.tolist() for k, v in full.boundary.items()} == \
        {k: v.tolist() for k, v in plain.boundary.items()}
    assert plain.interfaces == {}
    assert _as_sets(full.interfaces) == expected
    full.check()


@pytest.mark.parametrize("change,phrase", [
    ("same region", "on both sides"),
    ("two pairs", "more than one pair of regions"),
    ("one pair twice", "both lie between regions 'die' and 'substrate'"),
    ("no volumes", "carry no region names"),
])
def test_read_msh_refuses_an_interior_group_that_is_not_one_interface(change, phrase, tmp_path):
    from galerkin import read_msh
    from galerkin.gmsh import GmshFormatError
    box, regions, names = _layered()
    _, interior = _interior_groups(box, regions, names)
    volumes = True
    if change == "same region":
        f = box.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
        plane = f[np.isclose(box.nodes[f][:, :, 2], 0.2).all(axis=1)]
        extra = {"inner": np.unique(np.sort(plane, axis=1), axis=0)}
    elif change == "two pairs":
        extra = {"both": np.concatenate(list(interior.values()))}
    elif change == "one pair twice":
        half = interior["die|substrate"]
        extra = {"contact": half[:4], "die|substrate": half[4:]}
    else:
        extra, volumes = {"die|substrate": interior["die|substrate"]}, False
    path = _msh22(tmp_path / "m.msh", box, regions, names, {**box.tagged_faces, **extra}, volumes)
    with pytest.raises(GmshFormatError, match=f"^read_msh: path {re.escape(repr(str(path)))}: ") as info:
        read_msh(path)
    assert phrase in str(info.value)


def test_read_msh_leaves_a_mixed_group_on_the_boundary(tmp_path):
    from galerkin import read_msh
    box, regions, names = _layered()
    _, interior = _interior_groups(box, regions, names)
    groups = {**box.tagged_faces, "mixed": np.concatenate([interior["die|substrate"], box.tagged_faces["z0"][:1]])}
    groups["z0"] = box.tagged_faces["z0"][1:]
    mesh = read_msh(_msh22(tmp_path / "m.msh", box, regions, names, groups))
    assert "mixed" in mesh.tagged_faces and mesh.interfaces == {}
    assert any("not exterior" in p for p in mesh.validate())


# ---------------------------------------------------------------------------
# Mesh3D.interface_names: the name of the group each interface came from
#
# Measured before: read_msh of a file whose interior group is the Gmsh physical
# surface "seam" stored interfaces[("die", "mo|ld")] and kept no trace of "seam";
# from_mesher did the same for gmshio's interior_faces. Both now fill
# Mesh3D.interface_names, keyed like interfaces; the copies galerkin makes of a
# Mesh3D (QuadraticMesh3D's linear mesh, the cavity solvers' scaled mesh, a moved
# mesh) carry it.

def test_read_msh_keeps_the_name_of_each_interface_group(tmp_path):
    from galerkin import read_msh
    box, regions, names = _layered()
    _, interior = _interior_groups(box, regions, names)
    groups = {**box.tagged_faces, "die|substrate": interior["die|substrate"],
              "seam": interior["die|mo|ld"]}
    mesh = read_msh(_msh22(tmp_path / "m.msh", box, regions, names, groups))
    assert mesh.interface_names == {("die", "mo|ld"): "seam", ("die", "substrate"): "die|substrate"}
    assert list(mesh.interface_names) == list(mesh.interfaces)


def test_from_mesher_keeps_the_name_of_each_interior_group():
    box, regions, names = _layered()
    _, interior = _interior_groups(box, regions, names)
    renamed = {"seam": interior["die|substrate"], "x|y": interior["die|mo|ld"]}
    mesh = from_mesher(_source(box, regions, names, renamed))
    assert mesh.interface_names == {("die", "mo|ld"): "x|y", ("die", "substrate"): "seam"}


def test_interfaces_given_without_names_have_none():
    box, regions, names = _layered()
    expected, interior = _interior_groups(box, regions, names)
    source = _source(box, regions, names, {})
    source["interfaces"] = {k: np.array(sorted(v)) for k, v in expected.items()}
    mesh = from_mesher(source)
    assert sorted(mesh.interfaces) == sorted(expected) and mesh.interface_names == {}
    assert box_mesh(1, 1, 1, 1, 1, 1).interface_names == {}


def test_interface_names_must_name_an_interface():
    from galerkin.mesh3d import Mesh3D
    box, regions, names = _layered()
    expected, _ = _interior_groups(box, regions, names)
    interfaces = {k: np.array(sorted(v)) for k, v in expected.items()}
    with pytest.raises(ValueError, match=r"^interface_names\[\('a', 'b'\)\] names no interface"):
        Mesh3D(box.nodes, box.tets, regions=regions, region_names=names,
               interfaces=interfaces, interface_names={("a", "b"): "seam"})
    with pytest.raises(TypeError, match=r"must be a str, not int"):
        Mesh3D(box.nodes, box.tets, regions=regions, region_names=names,
               interfaces=interfaces, interface_names={("die", "substrate"): 3})


def test_copies_of_a_mesh_carry_the_interface_names():
    from galerkin import QuadraticMesh3D
    from galerkin._cavity_common import normalized_mesh
    from galerkin._moving import _moved_mesh
    box, regions, names = _layered()
    _, interior = _interior_groups(box, regions, names)
    mesh = from_mesher(_source(box, regions, names, {"seam": interior["die|substrate"]}))
    assert mesh.interface_names == {("die", "substrate"): "seam"}
    assert QuadraticMesh3D(mesh).linear_mesh.interface_names == mesh.interface_names
    assert normalized_mesh(mesh, "test")[0].interface_names == mesh.interface_names
    moved = _moved_mesh(mesh, np.zeros_like(mesh.nodes), 0.0)
    assert moved.interface_names == mesh.interface_names
