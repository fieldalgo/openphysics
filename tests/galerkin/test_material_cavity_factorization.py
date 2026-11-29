# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The material cavity's sparse LU factorizations keep the symmetric ordering's diagonal pivots.

``MMD_AT_PLUS_A`` orders A^T + A for a symmetric permutation; with SuperLU's default partial
pivoting (``SymmetricMode`` off, ``diag_pivot_thresh=1``) it chooses off-diagonal pivots, which
breaks the supernodes. On the meshloom E5 mesh at h = 0.06 m (28313 free edges) the shifted
factorization took 187 s that way and 3.9 s in symmetric mode with ``diag_pivot_thresh=0.1``,
the same fill. Every factorization of the solver (the gradient Gram matrix, the shifted
operator and the impedance iteration's operator) must use the symmetric settings.
"""

import numpy as np
import scipy.sparse.linalg as spla

from galerkin import material_cavity
from galerkin import CavityMaterialRegion, solve_material_cavity_box

COPPER = 5.8e7


def test_every_factorization_uses_symmetric_mode_with_threshold_pivoting(monkeypatch):
    calls = []
    original = spla.splu

    def recording(matrix, *args, **kwargs):
        factor = original(matrix, *args, **kwargs)
        rhs = np.random.default_rng(1).standard_normal(matrix.shape[0]) + 0j
        solution = factor.solve(rhs)
        error = np.linalg.norm(matrix @ solution - rhs) / (
            np.linalg.norm(rhs) + abs(matrix).max() * np.linalg.norm(solution))
        calls.append((matrix.shape[0], kwargs, error))
        return factor

    monkeypatch.setattr(spla, "splu", recording)
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1.0, 0.8, 0.3),
                                relative_permittivity=2.2 + 0.02j)
    result = solve_material_cavity_box(box_size=(1.0, 0.8, 0.6), subdivision_count=(5, 4, 4), regions=[slab],
                                       mode_count=2, target_frequency=200e6,
                                       electrical_conductivity={"z0": COPPER})
    assert np.all(result.iteration_count >= 1)            # the impedance iteration factorized too
    sizes = sorted({size for size, _, _ in calls})
    assert len(calls) >= 3 and len(sizes) >= 2, calls     # Gram matrix and shifted operators
    for size, kwargs, error in calls:
        assert kwargs == {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.1,
                          "options": {"SymmetricMode": True}}, (size, kwargs)
        assert error <= 1e-12, (size, error)
    assert material_cavity._LU_OPTIONS == {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.1,
                                           "options": {"SymmetricMode": True}}
