# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.buckling3d under a thermal prestress: the restrained bar.

The pinned columns of ``test_buckling3d_columns.py`` with both ends held axially and a uniform rise of
1 K: sigma0 = -E alpha dT, so the load factor is the critical rise, pi^2 b^2 / (12 alpha L^2) for an
Euler column, times the Engesser factor of the same column. Criteria, fixed before the first run: at
n = 4 within 0.5 % of that corrected rise, order >= 3 over n = 1, 2, 4, tail <= 1e-4. A rise varying
linearly across the section is solved and its factor recorded in the message of a sanity check only.
"""
import math

import pytest

import buckling3d_cases as C
from refsol import buckling as R

pytestmark = pytest.mark.slow


def corrected_rise(slender):
    L = C.B * slender
    euler = R.euler_column(youngs_modulus=C.E, second_moment_of_area=C.B ** 4 / 12, length=L,
                           kind="pinned-pinned").critical_force
    return math.pi ** 2 * C.B ** 2 / (12 * C.ALPHA * L ** 2) * C.engesser(slender, "pinned-pinned") / euler


@pytest.mark.parametrize("slender", [20, 40])
def test_the_restrained_bar_buckles_at_the_corrected_critical_rise(slender):
    lams = [C.column_case(slender, n, "pinned-pinned", thermal=True, count=2)[1].load_factor[0] for n in (1, 2, 4)]
    rel = lams[2] / corrected_rise(slender) - 1
    order, tail = C.order_and_tail(lams)
    assert abs(rel) <= 5e-3, rel
    assert order >= 3, order
    assert tail <= 1e-4, tail


def test_a_rise_varying_across_the_section_still_buckles():
    lam = C.column_case(20, 2, "pinned-pinned", thermal=True, count=1,
                        temperature=lambda nodes: 301.0 + nodes[:, 0] / C.B)[1].load_factor[0]
    assert 0 < lam < corrected_rise(20), lam
