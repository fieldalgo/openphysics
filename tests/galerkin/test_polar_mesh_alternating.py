# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""disk_mesh and layered_annulus_mesh with diagonals="alternating": a mirror-symmetric split of the same grid."""

import numpy as np
import pytest
from galerkin.mesh import disk_mesh, layered_annulus_mesh
from scipy.spatial import cKDTree

MESHES = {
    "disk": lambda d, n=96: disk_mesh([20e-3, 24e-3, 25e-3], [8, 4, 2], n, ["iron", "magnet", "gap"], diagonals=d),
    "annulus": lambda d, n=96: layered_annulus_mesh(25e-3, [26e-3, 30e-3, 40e-3], [2, 4, 5], n,
                                                    ["gap", "band", "yoke"], diagonals=d),
}


def _signed_areas(mesh):
    x = mesh.nodes[mesh.triangles]
    return 0.5*((x[:, 1, 0] - x[:, 0, 0])*(x[:, 2, 1] - x[:, 0, 1]) - (x[:, 2, 0] - x[:, 0, 0])*(x[:, 1, 1] - x[:, 0, 1]))


def _mirror_invariant(mesh):
    """Reflect y -> -y, map each node to the node it lands on (within 1e-12 of the radius), and compare the sets
    of triangles as node-index triples."""
    scale = float(np.abs(mesh.nodes).max())
    mirrored = mesh.nodes*np.array([1.0, -1.0])
    image = cKDTree(mesh.nodes).query(mirrored)
    assert np.all(image[0] <= 1e-12*scale)
    triangles = {frozenset(t) for t in mesh.triangles.tolist()}
    return triangles == {frozenset(t) for t in image[1][mesh.triangles].tolist()}


def _edges(mesh):
    t = np.sort(mesh.triangles, axis=1)
    return {tuple(e) for e in np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [0, 2]]]).tolist()}


@pytest.mark.parametrize("kind", MESHES)
def test_n2_alternating_meshes_are_mirror_invariant_and_uniform_ones_are_not(kind):
    assert _mirror_invariant(MESHES[kind]("alternating"))
    assert _mirror_invariant(MESHES[kind]("alternating", 384))
    assert not _mirror_invariant(MESHES[kind]("uniform"))


@pytest.mark.parametrize("kind", MESHES)
def test_n4_the_same_grid_split_the_other_way_in_half_the_cells(kind):
    uni, alt = MESHES[kind]("uniform"), MESHES[kind]("alternating")
    assert np.array_equal(alt.nodes, uni.nodes)
    assert alt.boundary.keys() == uni.boundary.keys()
    for tag in uni.boundary:
        assert np.array_equal(alt.boundary[tag], uni.boundary[tag])
        assert np.array_equal(alt.boundary_edges[tag], uni.boundary_edges[tag])
    assert list(alt.region_names) == list(uni.region_names)
    assert alt.triangles.shape == uni.triangles.shape
    assert np.all(_signed_areas(alt) > 0)
    for region in range(len(uni.region_names)):
        a_uni = _signed_areas(uni)[uni.regions == region].sum()
        a_alt = _signed_areas(alt)[alt.regions == region].sum()
        assert abs(a_alt - a_uni) <= 1e-13*a_uni
    # every quadrilateral is cut once: the ring and radial edges are shared, and half the diagonals change
    e_uni, e_alt = _edges(uni), _edges(alt)
    assert len(e_alt) == len(e_uni)
    quads = 96*(len(uni.triangles) - (96 if kind == "disk" else 0))//(2*96)
    assert len(e_uni - e_alt) == quads//2


@pytest.mark.parametrize("kind", MESHES)
def test_n5_refusals(kind):
    with pytest.raises(ValueError, match="needs an even n_theta"):
        MESHES[kind]("alternating", 95)
    for bad in ("checkerboard", "Alternating", True, None, 1):
        with pytest.raises(ValueError, match="diagonals must be 'uniform' or 'alternating'"):
            MESHES[kind](bad)
    MESHES[kind]("uniform", 95)                 # an odd n_theta stays allowed for the default split
