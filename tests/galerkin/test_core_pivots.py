# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The pivot that fixes an eigenvector's phase does not move with the last bit of a tie."""
import numpy as np
import pytest

from galerkin.core.pivots import TIE, pivot_index


def _symmetric():
    # Entries 2 and 5 tie in magnitude with opposite signs, as on a mirror-symmetric mesh.
    return np.array([0.1, -0.3, 0.7, 0.2, 0.05, -0.7, 0.3])


@pytest.mark.parametrize("entry", [2, 5])
@pytest.mark.parametrize("grow", [True, False])
def test_one_ulp_either_way_keeps_the_lowest_tied_index(entry, grow):
    v = _symmetric()
    assert pivot_index(v) == 2
    v[entry] = np.nextafter(v[entry], np.copysign(np.inf, v[entry]) if grow else 0.0)
    assert abs(abs(v[2]) - abs(v[5])) == np.spacing(0.7)      # one unit in the last place
    assert pivot_index(v) == 2
    # argmax follows the larger of the two, which is what the rule removes.
    assert np.argmax(abs(v)) == (entry if grow else 7 - entry)


def test_columns_and_complex_values_follow_the_same_rule():
    v = _symmetric()
    w = v.copy()
    w[5] = np.nextafter(w[5], -np.inf)          # |w[5]| one ulp above |w[2]|
    columns = np.stack([v, w, np.roll(w, 1)], axis=1) * np.exp(0.4j)
    np.testing.assert_array_equal(pivot_index(columns, axis=0), [2, 2, 3])
    assert pivot_index(w * np.exp(0.4j)) == 2


def test_a_clear_maximum_is_argmax():
    v = _symmetric()
    v[5] *= 1 + 10 * TIE
    assert pivot_index(v) == 5
    columns = np.stack([v, -v], axis=1)
    np.testing.assert_array_equal(pivot_index(columns, axis=0), [5, 5])


def test_non_finite_values_keep_argmax_so_callers_still_refuse_them():
    v = _symmetric()
    v[4] = np.nan
    assert pivot_index(v) == np.argmax(abs(v)) == 4
    columns = np.stack([_symmetric(), v], axis=1)
    np.testing.assert_array_equal(pivot_index(columns, axis=0), [2, 4])


def test_shapes_are_checked():
    with pytest.raises(ValueError, match="1-D"):
        pivot_index(np.ones((2, 2)))
    with pytest.raises(ValueError, match="axis"):
        pivot_index(np.ones(3), axis=0)
