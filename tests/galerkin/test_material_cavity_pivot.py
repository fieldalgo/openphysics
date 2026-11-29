# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The returned material cavity eigenvectors keep their phase convention under magnitude ties.

``MaterialCavityResult`` promises that each mode's largest-magnitude edge coefficient is real
and positive. The solver fixed the phase on the unscaled free-edge vector and then divided by
sqrt(length_scale). On the symmetric Kuhn box most modes have 4- or 8-fold exact magnitude
ties among edges whose coefficients differ in sign, and that division can re-round a 1-ulp
lead into a tie, so the returned argmax was another tied entry. On main one of the 18 box
cases below returned a pivot with real part -0.527 (n = 4, 150 MHz, eps = 4 + 0.4j). With
other roundoff the flipped entry carried 1e-14 of phase roundoff instead: under the
Sandybridge OpenBLAS kernel, with the symmetric-mode LU, in
test_near_target_matches_complete_dense_complex_spectrum[4-150000000.0-6].
``_returned_pivot_phase`` now checks the returned array itself.
"""

import itertools
import warnings

import numpy as np
import pytest

from galerkin import CavityMaterialRegion, solve_material_cavity_box
from galerkin.material_cavity import _returned_pivot_phase

# y and its next double x = y + 1 ulp: x leads before the in-place division by sqrt(L) and ties after it.
Y = 0.8458555352225786
LENGTH_SCALE = 1.377744409836362
# Two exactly tied coefficients; rounding makes each lose the argmax under its own rotation.
NO_CONSISTENT_PIVOT = (0.3325122279331513 - 0.49439833731327326j, -0.46476798325541857 + 0.3728066783252254j)


def _meets_contract(q):
    pivots = q[np.argmax(np.abs(q), axis=0), np.arange(q.shape[1])]
    return bool(np.all(pivots.real > 0) and np.all(abs(pivots.imag) <= 1e-14 * pivots.real))


def test_a_one_ulp_lead_lost_to_the_si_scaling_is_corrected():
    x = np.nextafter(Y, 1.0)
    # The solver's phase step saw x as the largest entry (already real and positive) ...
    unscaled = np.array([[-Y + 0j], [x + 0j], [0.1 + 0.05j]])
    assert np.argmax(np.abs(unscaled[:, 0])) == 1
    returned = unscaled.copy()
    returned /= np.sqrt(LENGTH_SCALE)                # the solver's in-place SI scaling
    # ... but after the division the two tie and the returned argmax is the negative entry.
    assert abs(returned[0, 0]) == abs(returned[1, 0]) and not _meets_contract(returned)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        phase = _returned_pivot_phase(returned)
    assert _meets_contract(returned * phase)
    np.testing.assert_allclose(abs(phase), 1.0, rtol=1e-15)


def test_a_column_that_meets_the_contract_is_left_bit_for_bit():
    q = np.array([[0.2 - 0.1j, 0.0 + 0.0j], [0.7 + 0.0j, -0.3 + 0.0j], [0.1 + 0.3j, 0.9 + 0.0j]])
    assert np.array_equal(_returned_pivot_phase(q), np.ones(2, dtype=complex))


def test_without_a_consistent_pivot_the_first_tied_coefficient_is_made_real_with_a_warning():
    q = np.array([[0.1 + 0.0j, 0.5 + 0.0j], [NO_CONSISTENT_PIVOT[0], 0.1 + 0.0j],
                  [NO_CONSISTENT_PIVOT[1], 0.2 + 0.0j]])
    assert abs(q[1, 0]) == abs(q[2, 0])
    with pytest.warns(RuntimeWarning, match="cavity mode 0"):
        phase = _returned_pivot_phase(q)
    first = q[1, 0] * phase[0]
    assert first.real > 0 and abs(first.imag) <= 1e-14 * first.real
    assert phase[1] == 1


LENGTHS = (1.0, 0.8, 0.6)
CASES = list(itertools.product((150e6, 200e6, 260e6), (4 + 0.4j, 2.2 + 0.02j, 4.0), (1.0, 1.2 + 0.05j)))


@pytest.mark.parametrize("target,eps,mu", CASES)
def test_every_returned_mode_of_the_symmetric_box_meets_the_phase_contract(target, eps, mu):
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1.0, 0.8, 0.3),
                                relative_permittivity=eps, relative_permeability=mu)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        result = solve_material_cavity_box(box_size=LENGTHS, subdivision_count=(4, 4, 4), regions=[slab],
                                           mode_count=5, target_frequency=target)
    assert _meets_contract(result.mass_normalized_electric_field_line_integral)
