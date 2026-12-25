# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: the 1 mV voltage step estimate judged on S9, 2C graded to 2 s steps (slow).

The cases, the true error and the criteria are in lithium_ion_step_cases.py; the other cases are in
test_lithium_ion_step_estimate.py and test_lithium_ion_step_estimate_small_errors.py. Every number printed here is
recorded on docs/packages/galerkin/lithium_ion.md ("Step estimate").
"""
import pytest

from lithium_ion_step_cases import LIMIT, check_case, judged

pytestmark = pytest.mark.slow


@pytest.mark.parametrize("name", ["S9"])
def test_a1_step_case(name):
    c = check_case(name)
    if judged(c) and c["error"] < LIMIT / 2:
        assert not c["warned"], f"P2: {name} is below LIMIT / 2 and warned"
