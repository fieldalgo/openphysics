# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A regression case of V8 (the rotating, diffusing Gaussian with SUPG) of the 2D reacting-species verification.

The judged V8 is a study run (studies/species_transport_long_cases.py v8): one revolution on nx = 64, 128 and 256,
with the registered bounds. This short case is a regression check, not the judgment: a quarter revolution on
nx = 64, with bounds set from its run on 2026-12-22 (L2 0.0355, minimum -1.1e-4 of the peak).
"""
import pytest

from species_transport_cases import rotating


@pytest.mark.slow
def test_v8_rotating_gaussian_supg_regression():
    _, c, error, result = rotating(64, "supg", end_time=0.25)
    print(f"\nV8 regression (nx = 64, a quarter revolution): L2 {error:.4e}, minimum {c.min():.4e}, "
          f"steps {result.accepted_steps} ({result.rejected_steps} rejected)")
    assert error <= 0.05
    assert c.min() >= -0.01
