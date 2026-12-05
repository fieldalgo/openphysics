"""gmshio's ``interior_faces`` reach ``Mesh3D.interfaces`` through ``from_mesher``.

Measured before: ``from_mesher(gmshio.to_fem3d(...))`` of a meshine stack written with
``write_msh(interfaces=True)`` returned ``interfaces == {}``; the two interface groups
``"die|mold"`` and ``"die|substrate"`` that gmshio had kept apart in ``interior_faces``
were dropped without a word.

The region pair of an interface comes from the two tetrahedra on each face, never
from splitting the name at ``|`` (a region name may contain one), and the faces are
wound from the first region of the name-sorted pair to the second, as meshine's
``TetMesh.interfaces``. The expected interfaces here come from a brute-force walk over
the faces of every tetrahedron, independent of the code under test.
"""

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
