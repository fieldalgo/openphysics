# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: the 1 mV voltage step estimate judged on the small-error cases S7, S8 and
S10, with P2 (slow).

The cases, the true error and the criteria are in lithium_ion_step_cases.py; the other cases are in
test_lithium_ion_step_estimate.py and test_lithium_ion_step_estimate_s9.py. Every number printed here is recorded on
docs/packages/galerkin/lithium_ion.md ("Step estimate").
"""
import pytest

from lithium_ion_step_cases import LIMIT, check_case, judged, step_case

pytestmark = pytest.mark.slow

SMALL = ["S7", "S8", "S10"]


@pytest.mark.parametrize("name", SMALL)
def test_a1_step_case(name):
    check_case(name)


def test_a1_p2_at_most_one_warning_among_three_cases_below_half_the_limit():
    cases = {n: step_case(n) for n in SMALL}
    below = [n for n, c in cases.items() if judged(c) and c["error"] < LIMIT / 2]
    false = [n for n in below if cases[n]["warned"]]
    print(f"A1 P2: reference not converged {[n for n, c in cases.items() if not judged(c)]}; below L/2 {below}, "
          f"false warnings {false}")
    assert len(below) >= 3 and len(false) <= 1
