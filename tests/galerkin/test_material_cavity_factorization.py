# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The material cavity's sparse LU factorizations use main's options (MMD_AT_PLUS_A, SuperLU defaults).

A faster setting (SymmetricMode with diag_pivot_thresh 0.1 or 1.0) was withdrawn from #488: on
the review's 432-box copper-wall scan it turned cases that solve with these options into
"growing (active) resonance" refusals (0.1: 4 ok -> fail; 1.0: 1 ok -> fail). The refusal comes
from the check on the two non-returned candidates, whose noise any change in rounding can flip;
the speed change waits for that check to be restricted to returned modes. Every factorization
of the solver (the gradient Gram matrix, the shifted operator and the impedance iteration's
operator) must therefore keep main's options.
"""

import numpy as np
import scipy.sparse.linalg as spla

from galerkin import CavityMaterialRegion, solve_material_cavity_box

COPPER = 5.8e7


def test_every_factorization_uses_the_minimum_degree_ordering_with_superlu_defaults(monkeypatch):
    calls = []
    original = spla.splu

    def recording(matrix, *args, **kwargs):
        factor = original(matrix, *args, **kwargs)
        rhs = np.random.default_rng(1).standard_normal(matrix.shape[0]) + 0j
        solution = factor.solve(rhs)
        error = np.linalg.norm(matrix @ solution - rhs) / (
            np.linalg.norm(rhs) + abs(matrix).max() * np.linalg.norm(solution))
        calls.append((matrix.shape[0], args, kwargs, error))
        return factor

    monkeypatch.setattr(spla, "splu", recording)
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1.0, 0.8, 0.3),
                                relative_permittivity=2.2 + 0.02j)
    result = solve_material_cavity_box(box_size=(1.0, 0.8, 0.6), subdivision_count=(5, 4, 4), regions=[slab],
                                       mode_count=2, target_frequency=200e6,
                                       electrical_conductivity={"z0": COPPER})
    assert np.all(result.iteration_count >= 1)            # the impedance iteration factorized too
    sizes = sorted({size for size, _, _, _ in calls})
    assert len(calls) >= 3 and len(sizes) >= 2, calls     # Gram matrix and shifted operators
    for size, args, kwargs, error in calls:
        assert args == () and kwargs == {"permc_spec": "MMD_AT_PLUS_A"}, (size, args, kwargs)
        assert error <= 1e-12, (size, error)


def test_a_copper_floor_case_that_solves_on_main_still_solves():
    """Review of #488, finding 1: with diag_pivot_thresh 0.1 this case raised "growing (active)
    resonance" on a non-returned candidate. Main's options return these six modes."""
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1, 1, 0.4),
                                relative_permittivity=4.0)
    result = solve_material_cavity_box(box_size=(1, 1, 1), subdivision_count=(5, 5, 5), regions=[slab], mode_count=6,
                                       target_frequency=1.4 * 299792458 / 2, electrical_conductivity={"z0": COPPER})
    np.testing.assert_allclose(result.resonant_frequency.real / 1e6,
                               [198.899, 198.899, 212.073, 219.324, 219.324, 227.756], atol=5e-4)
