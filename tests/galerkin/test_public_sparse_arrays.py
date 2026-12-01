# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The public assembly functions return SciPy ``csr_array`` with 32-bit indices.

32-bit because SciPy 1.11's ``scipy.sparse.csgraph.connected_components``, given
64-bit indices, prints an ignored exception and returns no components (labels
-9999) instead of raising; the engine hands assembled stiffness matrices to it
(``extend_velocity``, the 3D electric solve). The values are checked bit for bit
against SciPy's own ``coo_matrix`` route, which the functions used before.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from galerkin.assembly import assemble_boundary_mass, assemble_mass, assemble_stiffness
from galerkin.assembly3d import assemble_mass_3d, assemble_stiffness_3d
from galerkin.core.sparse import CooMatrix
from galerkin.edge import EdgeSpace, assemble_curlcurl, assemble_edge_grad, assemble_edge_mass
from galerkin.edge3d import EdgeSpace3D, assemble_curlcurl_3d, assemble_edge_grad_3d, assemble_edge_mass_3d
from galerkin.kernels import assemble_mode_system
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh

MESH = rectangle_mesh(1.0, 0.5, 6, 4)
MESH3D = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)


def _public():
    space, space3d = EdgeSpace(MESH), EdgeSpace3D(MESH3D)
    a, b, _ = assemble_mode_system(MESH, 2.25, 3.0)
    return {
        "assemble_stiffness": assemble_stiffness(MESH, 1.0),
        "assemble_mass": assemble_mass(MESH, 2.0),
        "assemble_boundary_mass": assemble_boundary_mass(
            MESH, np.concatenate(list(MESH.boundary_edges.values())), 1.5),
        "assemble_curlcurl": assemble_curlcurl(space),
        "assemble_edge_mass": assemble_edge_mass(space),
        "assemble_edge_grad": assemble_edge_grad(space),
        "assemble_stiffness_3d": assemble_stiffness_3d(MESH3D),
        "assemble_mass_3d": assemble_mass_3d(MESH3D),
        "assemble_curlcurl_3d": assemble_curlcurl_3d(space3d),
        "assemble_edge_mass_3d": assemble_edge_mass_3d(space3d),
        "assemble_edge_grad_3d": assemble_edge_grad_3d(space3d),
        "assemble_mode_system A": a,
        "assemble_mode_system B": b,
    }


@pytest.mark.parametrize("name", list(_public()))
def test_public_assembly_is_a_csr_array_with_32_bit_indices(name):
    matrix = _public()[name]
    assert isinstance(matrix, sp.csr_array), type(matrix)
    assert matrix.indices.dtype == np.int32 and matrix.indptr.dtype == np.int32


def test_to_scipy_sums_duplicates_bit_for_bit_as_coo_matrix_did():
    rng = np.random.default_rng(3)
    rows, cols = rng.integers(0, 40, 600), rng.integers(0, 30, 600)
    values = rng.standard_normal(600) * 10.0 ** rng.integers(-8, 8, 600)
    got = CooMatrix(rows, cols, values, (40, 30)).to_scipy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)  # coo_matrix is deprecated in SciPy 2.0
        want = sp.coo_matrix((values, (rows, cols)), shape=(40, 30)).tocsr()
    assert np.array_equal(got.indptr, want.indptr) and np.array_equal(got.indices, want.indices)
    assert got.data.tobytes() == want.data.tobytes()


@pytest.mark.parametrize("stiffness", [lambda: assemble_stiffness(MESH, 1.0), lambda: assemble_stiffness_3d(MESH3D)],
                         ids=["2d", "3d"])
def test_connected_components_sees_one_connected_mesh(stiffness):
    count, labels = connected_components(stiffness(), directed=False)
    assert count == 1 and np.all(labels == 0)


def test_array_interface_product_and_sum():
    K = assemble_stiffness(MESH, 1.0)
    x = np.linspace(0.0, 1.0, MESH.num_nodes)
    product = K @ x  # the matrix product, not an entrywise broadcast
    assert product.shape == (MESH.num_nodes,)
    assert np.allclose(product, K.toarray() @ x, rtol=0.0, atol=1e-13 * np.abs(K.data).max())
    assert K.sum(axis=1).shape == (MESH.num_nodes,)
