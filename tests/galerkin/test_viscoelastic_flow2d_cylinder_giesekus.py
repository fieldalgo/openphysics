# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V7 of the viscoelastic-flow registration: the Giesekus drag on C3 against Becker et al. (2023) Table 3, M3, alpha
0.01 and 0.1 (beta = 0.59 confirmed in their section 5.1.1). Slow (about 1.7 h alone); see
test_viscoelastic_flow2d_cylinder.py."""
import pytest

from test_viscoelastic_flow2d_cylinder import (BECKER_M3, ETA_P, ETA_S, K_REF, V6B_MEASURED, _CACHE, chain,  # noqa: F401
                                               cylinder_mesh, drag)


@pytest.mark.slow
@pytest.mark.parametrize("alpha", [0.01, 0.1], ids=str)
def test_v7_giesekus_cylinder_against_becker(alpha, record_property):
    K = chain("C3", list(BECKER_M3[alpha]), "giesekus", alpha)
    errors = {Wi: abs(K[Wi] - ref) / ref for Wi, ref in BECKER_M3[alpha].items()}
    record_property("K", K)
    record_property("errors", errors)
    print("V7", alpha, "K", K, "errors", errors)
    assert all(errors[Wi] <= (2e-3 if Wi == 0.7 else 1e-3) for Wi in errors), errors
