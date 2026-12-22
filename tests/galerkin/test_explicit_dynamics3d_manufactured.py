# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit finite-strain dynamics on linear tetrahedra: C3 manufactured finite-strain motion (slow judgement ladders).

Split from test_explicit_dynamics3d.py so that the slow ladders spread over the CI parts; the criteria are in
docs/packages/galerkin/explicit_dynamics3d.md and the cases in explicit_dynamics_cases.py.
"""
import pytest

import explicit_dynamics_cases as cases


@pytest.mark.slow
def test_c3_manufactured_finite_strain():
    space = [cases.manufactured_run(n, time_step_ratio=0.5) for n in (4, 8, 16)]
    assert cases.orders([r["l2"] for r in space])[-1] >= 1.8, space
    assert space[-1]["energy"] <= 1e-3, space[-1]
    assert cases.time_ladder()["orders"][-1] >= 1.9
