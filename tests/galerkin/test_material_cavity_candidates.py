# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The material cavity's eigenvalue checks apply to the candidates it returns.

``_nearest_eigenpairs`` computes more candidates than its callers keep (the initial solve keeps
``values[:count]``, a degenerate-group refinement ``new_values[:len(group)]``). The refusals of a
growing (active) or non-positive eigenvalue guard what a caller receives, so roundoff in a
candidate beyond ``count`` must not refuse the solve, while the same value among the kept ones
still does.
"""

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import CavityMaterialRegion, solve_material_cavity_box
from galerkin import material_cavity

STIFFNESS = sp.csr_array(np.diag([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]).astype(complex))
MASS = sp.csr_array(np.eye(6, dtype=complex))
SIGMA, COUNT = 1.1, 2


def _nearest(monkeypatch, extra=None, sigma=SIGMA):
    """_nearest_eigenpairs on a diagonal pencil (dense path), with one eigenpair appended."""
    inner = material_cavity.la.eig

    def eig(a, b):
        values, vectors = inner(a, b)
        if extra is None:
            return values, vectors
        return np.append(values, extra), np.column_stack([vectors, np.full(len(values), 1 / np.sqrt(6))])

    monkeypatch.setattr(material_cavity.la, "eig", eig)
    return material_cavity._nearest_eigenpairs(
        STIFFNESS, MASS, (None, None, None), sigma, COUNT, dense=True, interior_count=0,
        kernel_cutoff=1e-12, physical_count=6)


def test_a_growing_candidate_beyond_count_is_not_refused(monkeypatch):
    values, vectors = _nearest(monkeypatch)
    noisy = 50.0 * (1 - 1e-6j)                    # Im = -1e-6 |k^2|, the nearest-last candidate
    with_extra, with_extra_vectors = _nearest(monkeypatch, noisy)
    assert np.array_equal(with_extra[:COUNT], values[:COUNT])
    assert np.array_equal(with_extra_vectors[:, :COUNT], vectors[:, :COUNT])


# Each bad value is the nearest of all to its shift, so it is among the returned ones.
@pytest.mark.parametrize("bad,sigma,words", [(1.15 * (1 - 1e-6j), SIGMA, "growing \\(active\\)"),
                                             (-0.01 + 0j, 0.05, "non-positive real")])
def test_a_bad_candidate_among_the_returned_ones_is_still_refused(monkeypatch, bad, sigma, words):
    with pytest.raises(RuntimeError, match=words):
        _nearest(monkeypatch, bad, sigma)


def test_a_caller_never_receives_a_candidate_beyond_count(monkeypatch):
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1.0, 0.8, 0.3),
                                relative_permittivity=4 + 0.4j)

    def solve():
        return solve_material_cavity_box(box_size=(1.0, 0.8, 0.6), subdivision_count=(4, 4, 4), regions=[slab],
                                         mode_count=5, target_frequency=150e6)

    plain = solve()
    inner, appended = material_cavity.spla.eigs, []

    def eigs(operator, k, **kwargs):
        transformed, vectors = inner(operator, k=k, **kwargs)
        # nu = 1 / (k^2 - sigma) a thousandth of the smallest computed: k^2 - sigma = R (1 - 1e-6 j)
        # with R far above every computed |k^2 - sigma|, a growing candidate the farthest of all.
        far = 1e3 / np.min(np.abs(transformed)) * (1 - 1e-6j)
        appended.append(far)
        vector = np.random.default_rng(1).standard_normal(vectors.shape[0]) + 0j
        return (np.append(transformed, 1 / far),
                np.column_stack([vectors, vector / np.linalg.norm(vector)]))

    monkeypatch.setattr(material_cavity.spla, "eigs", eigs)
    noisy = solve()
    assert appended
    assert np.array_equal(noisy.resonant_frequency, plain.resonant_frequency)
    assert np.array_equal(noisy.mass_normalized_electric_field_line_integral,
                          plain.mass_normalized_electric_field_line_integral)
