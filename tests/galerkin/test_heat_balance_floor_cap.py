# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The rounding floor of the heat balance counts at most 1e-6 of the throughput (galerkin._heat_balance.FLOOR_CAP).

With conductivities of 1e300 or 1e-300 W/(m K) the nodal scales reach about 1e14 against a throughput of 1e-3 to 1,
and the uncapped floor (28 to 124 times the throughput) accepted an imbalance equal to the throughput; simcase then
reported no heat-solve refusal. With the cap such a balance is refused, as before the floor; a floor below the cap
is unchanged.
"""
import numpy as np
import pytest

from galerkin._heat_balance import FLOOR_CAP, balance_accepted, balance_decision

EPS = np.finfo(float).eps


def test_the_cap_is_registered():
    assert FLOOR_CAP == 1e-6


@pytest.mark.parametrize("imbalance, throughput, nodal, accepted", [
    (1.0, 1.0, 1e14, False),                          # floor 0.089 x throughput: capped, an O(1) imbalance refused
    (2e-3, 6e-3, 1.929e14, False),                    # the 1e300 W/(m K) thermoelastic case (imbalance / scale 1/3)
    (4.0, 4.0, 5.607e17, False),                      # the 1e-300 W/(m K) steady case (imbalance = throughput)
    (9e-7, 1.0, 1e14, True),                          # within the cap
    (1.0000001e-6 + 1e-10, 1.0, 1e14, False),         # just above the cap plus the relative term
    (1e-10 + 4 * EPS * 1e6, 1.0, 1e6, True),          # below the cap: the floor of before, unchanged
])
def test_the_cap(imbalance, throughput, nodal, accepted):
    assert balance_accepted(imbalance, throughput, nodal) is accepted


def test_a_capped_balance_is_refused_by_the_decision():
    assert balance_decision(1.0, 4.0, 4.0, 5.607e17) is None
