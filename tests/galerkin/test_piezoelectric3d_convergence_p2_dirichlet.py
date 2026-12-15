# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Pre-registered row S5, P2, variant (a): the order between n = 6 and n = 12 (slow; see
test_piezoelectric3d_convergence.py for the case and the gates)."""
import pytest

from test_piezoelectric3d_convergence import _check


@pytest.mark.slow
def test_s5_p2_dirichlet(record_property):
    _check(2, (6, 12), "a", record_property)
