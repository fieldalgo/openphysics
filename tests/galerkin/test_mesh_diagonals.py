# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""rectangle_mesh, layered_rectangle_mesh, annulus_mesh and box_mesh with diagonals="alternating".

The default meshes are those of before the keyword (the cells' corners written out here), the alternating ones hold
the same nodes and tags, are their own mirror image for even counts, and give symmetric answers. The sizes of the
asymmetry on the default meshes are in docs/packages/galerkin/mesh_diagonals.md (studies/mesh_diagonals.py)."""

import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from galerkin.mesh import annulus_mesh, layered_annulus_mesh, layered_rectangle_mesh, rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d

PLANAR = {
    "rectangle": lambda d, nx=6, ny=4: rectangle_mesh(3.0, 2.0, nx, ny, d),
    "layered": lambda d, nx=6, ny=4: layered_rectangle_mesh([1.0, 2.0, 3.0], 2.0, nx // 3, ny, ["a", "b", "a2"], d),
    "annulus": lambda d, nx=3, ny=8: annulus_mesh(1.0, 2.0, nx, ny, d),
}


def cells(cells_, corners):
    """Two triangles per cell of four corners, cut from the first to the third."""
    return np.array([t for c in cells_ for a, b, c2, d in [corners(*c)] for t in ((a, b, c2), (a, c2, d))])


def areas(mesh):
    p = mesh.nodes[mesh.triangles]
    a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    return 0.5 * (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])


def mirrored(mesh, simplices, axis, about):
    """Whether reflecting coordinate ``axis`` about ``about`` maps the set of simplices onto itself."""
    image = mesh.nodes.copy()
    image[:, axis] = 2 * about - image[:, axis]
    distance = np.linalg.norm(image[:, None] - mesh.nodes[None], axis=2)
    partner = distance.argmin(axis=1)
    assert distance.min(axis=1).max() <= 1e-12 * np.abs(mesh.nodes).max()
    return {frozenset(s) for s in simplices.tolist()} == {frozenset(s) for s in partner[simplices].tolist()}


def test_the_default_meshes_are_unchanged():
    nx, ny = 6, 4
    grid = [(i, j) for j in range(ny) for i in range(nx)]
    want = cells(grid, lambda i, j: (j * 7 + i, j * 7 + i + 1, j * 7 + i + 8, j * 7 + i + 7))
    assert np.array_equal(rectangle_mesh(3.0, 2.0, nx, ny).triangles, want)
    assert np.array_equal(layered_rectangle_mesh([1.0, 3.0], 2.0, [2, 4], ny).triangles, want)
    rings = [(r, t) for r in range(3) for t in range(8)]
    want = cells(rings, lambda r, t: (r * 8 + t, r * 8 + 8 + t, r * 8 + 8 + (t + 1) % 8, r * 8 + (t + 1) % 8))
    got = annulus_mesh(1.0, 2.0, 3, 8).triangles
    assert {frozenset(t) for t in got.tolist()} == {frozenset(t) for t in want.tolist()}


@pytest.mark.parametrize("kind", PLANAR)
def test_the_same_grid_is_cut_the_other_way_in_half_the_cells(kind):
    one, two = PLANAR[kind]("uniform"), PLANAR[kind]("alternating")
    assert np.array_equal(one.nodes, two.nodes) and one.triangles.shape == two.triangles.shape
    assert one.boundary.keys() == two.boundary.keys()
    for tag in one.boundary:
        assert np.array_equal(one.boundary[tag], two.boundary[tag])
        assert np.array_equal(one.boundary_edges[tag], two.boundary_edges[tag])
    assert np.all(areas(two) > 0) and areas(two).sum() == pytest.approx(areas(one).sum(), rel=1e-13)
    if one.regions is not None:
        assert np.array_equal(one.regions, two.regions) and one.region_names == two.region_names
    same = {frozenset(t) for t in one.triangles.tolist()} & {frozenset(t) for t in two.triangles.tolist()}
    assert len(same) == len(one.triangles) // 2


@pytest.mark.parametrize("kind, axis, about", [("rectangle", 0, 1.5), ("rectangle", 1, 1.0), ("layered", 0, 1.5),
                                               ("layered", 1, 1.0), ("annulus", 0, 0.0), ("annulus", 1, 0.0)])
def test_alternating_meshes_are_their_own_mirror_image(kind, axis, about):
    for split, expected in (("alternating", True), ("uniform", False)):
        mesh = PLANAR[kind](split)
        assert mirrored(mesh, mesh.triangles, axis, about) is expected


def test_the_annulus_is_the_layered_one():
    one, two = annulus_mesh(1.0, 2.0, 3, 8, "alternating"), layered_annulus_mesh(1.0, [2.0], 3, 8, None, "alternating")
    assert np.array_equal(one.triangles, two.triangles) and np.array_equal(one.nodes, two.nodes)


def test_refusals():
    for kind, build in PLANAR.items():
        for bad in ("one_direction", True, None):
            with pytest.raises(ValueError, match="diagonals must be 'uniform' or 'alternating'"):
                build(bad)
    with pytest.raises(ValueError, match="even n_theta"):
        annulus_mesh(1.0, 2.0, 2, 7, "alternating")
    rectangle_mesh(1.0, 1.0, 3, 5, "alternating")        # an open grid takes odd counts (not mirror-symmetric then)


@pytest.mark.parametrize("nx, ny", [(4, 4), (4, 5), (5, 4), (5, 5)])
def test_corner_triangles_go_only_with_even_counts(nx, ny):
    for split in ("uniform", "alternating"):
        mesh = rectangle_mesh(1.0, 1.0, nx, ny, split)
        edge = np.isin(np.arange(mesh.num_nodes), np.concatenate(list(mesh.boundary.values())))
        corners = int(edge[mesh.triangles].all(axis=1).sum())
        assert corners == (0 if split == "alternating" and nx % 2 == ny % 2 == 0 else 2)


def test_a_symmetric_block_gives_a_symmetric_answer():
    r = solve_elasticity(rectangle_mesh(1.0, 1.0, 8, 8, "alternating"), youngs_modulus=1.0, poisson_ratio=0.3,
                         plane="strain", traction={"top": (0.0, -1.0)},
                         prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0})
    u = r.displacement.reshape(9, 9, 2)
    assert abs(u[..., 0] + u[:, ::-1, 0]).max() <= 1e-12 * abs(u).max()
    assert abs(u[..., 1] - u[:, ::-1, 1]).max() <= 1e-12 * abs(u).max()


# -- box_mesh -----------------------------------------------------------------------------------------------

def test_box_meshes():
    one, two = (box_mesh(3.0, 2.0, 1.0, 4, 2, 2, d) for d in ("uniform", "alternating"))
    # the default: every tetrahedron runs from its cube's low corner to its high corner
    steps = np.stack(np.unravel_index(one.tets, (5, 3, 3)), axis=-1).sum(axis=2)
    assert np.all(steps.max(axis=1) - steps.min(axis=1) == 3)
    assert np.array_equal(box_mesh(3.0, 2.0, 1.0, 4, 2, 2).tets, one.tets)
    assert np.array_equal(one.nodes, two.nodes) and one.tets.shape == two.tets.shape
    for tag in one.boundary:
        assert np.array_equal(one.boundary[tag], two.boundary[tag])
        assert len(one.tagged_faces[tag]) == len(two.tagged_faces[tag])
    two.check()
    p = two.nodes[two.tets]
    volume = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    assert abs(volume).sum() == pytest.approx(6.0, rel=1e-13)
    for axis, about in ((0, 1.5), (1, 1.0), (2, 0.5)):
        assert mirrored(two, two.tets, axis, about) and not mirrored(one, one.tets, axis, about)
    for bad in ("one_direction", True, None):
        with pytest.raises(ValueError, match="diagonals must be 'uniform' or 'alternating'"):
            box_mesh(1.0, 1.0, 1.0, 1, 1, 1, bad)


def test_a_square_beam_has_one_bending_frequency():
    mesh = box_mesh(1.0, 0.1, 0.1, 8, 2, 2, "alternating")
    clamp = {(int(i), c): 0.0 for i in mesh.boundary["x0"] for c in range(3)}
    f = solve_structural_modes_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0,
                                  prescribed_displacement=clamp, mode_count=2).frequency
    assert abs(f[1] / f[0] - 1) <= 1e-8
