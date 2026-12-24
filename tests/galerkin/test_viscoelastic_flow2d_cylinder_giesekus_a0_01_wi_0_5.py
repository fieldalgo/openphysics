# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V7 of the viscoelastic-flow registration at alpha 0.01, Wi 0.5: the Giesekus drag on C3 against Becker et al. (2023)
Table 3, M3 (beta = 0.59 confirmed in their section 5.1.1). One case of V7 per file; see
test_viscoelastic_flow2d_cylinder.py."""
import pytest

from test_viscoelastic_flow2d_cylinder import BECKER_M3, case

ALPHA, WI = 0.01, 0.5


@pytest.mark.slow
def test_v7_giesekus_cylinder_against_becker(record_property):
    K = case("C3", WI, "giesekus", ALPHA)
    ref = BECKER_M3[ALPHA][WI]
    error = abs(K - ref) / ref
    record_property("K", K)
    record_property("error", error)
    print("V7", ALPHA, "Wi", WI, "K", K, "error", error)
    assert error <= (2e-3 if WI == 0.7 else 1e-3), error
