# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent check of the point evaluation of galerkin.coupling.transfer3d (CAD stage 7d prototype):
scikit-fem 12.0.2 (BSD-3-Clause, the crosscheck extra) evaluates the same P1 field on the same source
mesh at the same points, through its own element finder and basis. The values agree to 1e-12 relative.
scikit-fem is imported only here, when the test runs."""
import numpy as np

from crosscheck import require_tool
from galerkin.mesh3d import box_mesh
from galerkin.coupling import transfer3d as T


def test_point_values_agree_with_scikit_fem():
    skfem = require_tool("scikit-fem")
    src = box_mesh(1.0, 0.5, 0.3, 9, 5, 4)
    u = np.sin(2 * src.nodes[:, 0]) * np.cos(3 * src.nodes[:, 1]) * np.exp(src.nodes[:, 2])
    rng = np.random.default_rng(11)
    pts = rng.uniform([0.01, 0.01, 0.01], [0.99, 0.49, 0.29], size=(500, 3))
    ours = T.interpolate_points(src, u, pts).values
    mesh = skfem.MeshTet(src.nodes.T.copy(), src.tets.T.copy())
    basis = skfem.Basis(mesh, skfem.ElementTetP1())
    theirs = basis.interpolator(u)(pts.T)
    assert np.max(np.abs(ours - theirs)) <= 1e-12 * np.max(np.abs(theirs))

