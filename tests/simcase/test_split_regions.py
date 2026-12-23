# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.split_regions: own nodes on each side of a region interface (gate K9 of the thermoelectric contact).

The mesh is a box of tetrahedra cut into regions by the centroids. Volumes, areas and tags must stay; the number of
copies of a node is counted by hand, and compared with Studio's independent splitter.
"""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from simcase.split_regions import split_regions

N = 4


def cut_box(rule, names):
    """The unit box in N^3 cells of six tetrahedra; ``rule`` gives a region index from the centroids' coordinates."""
    box = box_mesh(1., 1., 1., N, N, N)
    regions = rule(*box.nodes[box.tets].mean(axis=1).T).astype(int)
    return Mesh3D(box.nodes, box.tets, regions=regions, region_names=names, tagged_faces=box.tagged_faces)


def three(x, y, z):
    """c fills the upper half; a and b the lower, side by side: the three meet on the line x = z = 1/2."""
    return np.where(z > .5, 2, np.where(x > .5, 1, 0))


def area(mesh, faces):
    p = mesh.nodes[faces]
    return .5*np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()


def copies(split):
    return np.bincount(split.source, minlength=split.size)


def check(mesh, split):
    split.mesh.check()
    assert np.array_equal(split.mesh.nodes, mesh.nodes[split.source]) and np.array_equal(split.mesh.volumes(), mesh.volumes())
    assert np.array_equal(split.mesh.regions, mesh.regions)
    assert np.array_equal(split.source[split.mesh.tets], mesh.tets)
    for tag, faces in mesh.tagged_faces.items():
        assert np.array_equal(split.source[split.mesh.tagged_faces[tag]], faces)
        assert np.array_equal(split.faces(faces), split.mesh.tagged_faces[tag])
    values = np.random.default_rng(0).random((2, len(split.source)))
    assert np.allclose(split.gather(values).sum(axis=1), values.sum(axis=1), rtol=1e-14)


def test_two_regions():
    mesh = cut_box(lambda x, y, z: z > .5, ["a", "b"])
    split = split_regions(mesh, {("b", "a"): ("of b", "of a")})
    check(mesh, split)
    on = np.isclose(mesh.nodes[:, 2], .5)
    assert np.array_equal(copies(split), np.where(on, 2, 1))
    b, a = (split.mesh.tagged_faces[tag] for tag in ("of b", "of a"))
    assert np.array_equal(np.sort(split.source[a], axis=1), np.sort(split.source[b], axis=1))
    assert not np.intersect1d(a, b).size and area(split.mesh, a) == pytest.approx(1, rel=1e-12)
    for faces, sign, region in ((b, -1, 1), (a, 1, 0)):          # outward from its own side, and on its own side
        p = split.mesh.nodes[faces]
        assert np.all(sign*np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])[:, 2] > 0)
        assert set(split.mesh.regions[np.isin(split.mesh.tets, faces).any(axis=1)]) == {region}


def test_an_interface_that_ends_inside_the_body():
    """b is a small block on a: only their interface is doubled, its rim included."""
    mesh = cut_box(lambda x, y, z: np.where(z < .5, 0, np.where((x < .5) & (y < .5), 1, 2)), ["a", "b", "void"])
    keep = mesh.regions < 2
    used, tets = np.unique(mesh.tets[keep], return_inverse=True)
    parts = dict(regions=mesh.regions[keep], region_names=["a", "b"])
    mesh = Mesh3D(mesh.nodes[used], tets.reshape(-1, 4), **parts)
    mesh = Mesh3D(mesh.nodes, mesh.tets, **parts, tagged_faces={"skin": mesh.outward_boundary_faces()})
    split = split_regions(mesh, {("a", "b"): ("1", "2")})
    check(mesh, split)
    x, y, z = mesh.nodes.T
    assert np.array_equal(copies(split) == 2, np.isclose(z, .5) & (x < .51) & (y < .51))
    assert area(split.mesh, split.mesh.tagged_faces["1"]) == pytest.approx(.25, rel=1e-12)


@pytest.mark.parametrize("pairs, on_the_line, area_of", [
    ([("a", "b")], 1, .5), ([("a", "b"), ("a", "c")], 2, .5), ([("a", "b"), ("b", "c"), ("c", "a")], 3, .5),
    ([("a", "c"), ("b", "c")], 2, .5)])
def test_three_regions_on_a_line(pairs, on_the_line, area_of):
    """The bonds of the other pairs stay: the line's nodes get one copy per group that is still bonded."""
    mesh = cut_box(three, ["a", "b", "c"])
    split = split_regions(mesh, {pair: (f"{pair}0", f"{pair}1") for pair in pairs})
    check(mesh, split)
    x, y, z = mesh.nodes.T
    faces = {frozenset("ab"): np.isclose(x, .5) & (z < .49), frozenset("ac"): np.isclose(z, .5) & (x < .49),
             frozenset("bc"): np.isclose(z, .5) & (x > .51)}
    want = np.ones(mesh.num_nodes, dtype=int)
    for pair in pairs:
        want[faces[frozenset(pair)]] = 2
        assert area(split.mesh, split.mesh.tagged_faces[f"{pair}0"]) == pytest.approx(area_of, rel=1e-12)
    want[np.isclose(x, .5) & np.isclose(z, .5)] = on_the_line
    assert np.array_equal(copies(split), want)


def test_the_same_copies_as_studios_splitter():
    """Studio's CAD mesher separates bodies by its own code (all pairs but the bonded ones)."""
    from simcase.studio.cad_mesh import split_nodes
    mesh = cut_box(three, ["a", "b", "c"])
    slots = np.sort(mesh.tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3), axis=1)
    owner = np.repeat(mesh.regions, 4)
    order = np.lexsort(slots.T[::-1])
    slots, owner = slots[order], owner[order]
    twice = np.flatnonzero(np.all(slots[1:] == slots[:-1], axis=1))
    bond = slots[twice[(np.minimum(owner[twice], owner[twice + 1]) == 1) & (np.maximum(owner[twice], owner[twice + 1]) == 2)]]
    theirs = split_nodes({"tetrahedra": mesh.tets, "regions": mesh.regions, "nodes_m": mesh.nodes,
                          "bodies": ["a", "b", "c"], "faces": {"bond": bond}}, {"bond"})
    ours = split_regions(mesh, {("a", "b"): ("1", "2"), ("a", "c"): ("3", "4")})
    assert np.array_equal(np.bincount(theirs["source"]), copies(ours))
    # the same tetrahedra share a node in both
    pairs = np.unique(np.column_stack([theirs["tetrahedra"].ravel(), ours.mesh.tets.ravel()]), axis=0)
    assert len(pairs) == len(theirs["source"]) == len(ours.source)


def test_refusals():
    mesh = cut_box(lambda x, y, z: np.floor(3*z), ["a", "b", "c"])
    for pairs, words in (({("a", "c"): ("1", "2")}, "share no face"), ({("a", "d"): ("1", "2")}, "not a pair"),
                         ({("a", "a"): ("1", "2")}, "not a pair"),
                         ({("a", "b"): ("1", "2"), ("b", "a"): ("3", "4")}, "given twice"),
                         ({("a", "b"): (next(iter(mesh.tagged_faces)), "2")}, "already has a tag")):
        with pytest.raises(ValueError, match=words):
            split_regions(mesh, pairs)
    split = split_regions(mesh, {("a", "b"): ("1", "2")})
    with pytest.raises(ValueError, match="no exterior triangle"):
        split.faces(split.source[split.mesh.tagged_faces["1"]])
