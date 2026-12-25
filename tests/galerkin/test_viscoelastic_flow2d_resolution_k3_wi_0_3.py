# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Calibration runs K3 of the resolution registration (S1 v2.1, section 4) at Wi 0.3: Oldroyd-B flow past a
cylinder, beta 0.59, on C1 and C2 against C3 (the C3 polymer stress moved to their vertices by linear interpolation),
and G3 (the indicator costs at most 1 % of the C3 solve). Each run as in test_viscoelastic_flow2d_resolution_k1_k2.py.
Slow (about 25 minutes)."""
import pytest

import viscoelastic_resolution_cases as rc

pytestmark = pytest.mark.slow


def test_k3_cylinder(record_property):
    rc.cylinder_runs(0.3, record_property)
