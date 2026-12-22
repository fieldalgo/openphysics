# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit finite-strain dynamics on linear tetrahedra: C1 bar wave, C2 bar vibration and C6 against the implicit engine (slow judgement ladders).

Split from test_explicit_dynamics3d.py so that the slow ladders spread over the CI parts; the criteria are in
docs/packages/galerkin/explicit_dynamics3d.md and the cases in explicit_dynamics_cases.py.
"""
import pytest

import explicit_dynamics_cases as cases


@pytest.mark.slow
def test_c1_bar_wave():
    free = [cases.bar_wave(n, "free") for n in (40, 80, 160)]
    fixed = cases.bar_wave(160, "fixed")
    print("\nC1", free, fixed)
    assert free[-1]["rel"] <= 2e-2
    assert cases.orders([f["rel"] for f in free])[-1] >= 1.8
    assert abs(free[-1]["end_peak_over_2V0"] - 1) <= 2e-2
    assert abs(fixed["end_stress_over_2rhocV0"] - 1) <= 2e-2
    assert abs(fixed["mid_peak_time_rel"]) <= 1e-2
    assert free[-1]["energy"] <= 1e-3 and free[-1]["momentum"] <= 1e-9


@pytest.mark.slow
def test_c2_free_axial_vibration():
    row = cases.bar_vibration(80)
    assert abs(row["vs_discrete"]) <= 1e-3 and abs(row["vs_exact"]) <= 5e-3, row
    assert max(abs(x) for x in row["modes_vs_exact"]) <= 2e-2, row


@pytest.mark.slow
def test_c6_against_the_implicit_engine():
    coarse, fine = (cases.implicit_comparison(n) for n in (40, 80))
    assert fine["rel"] <= 3e-2 and fine["rel"] < coarse["rel"], (coarse, fine)
