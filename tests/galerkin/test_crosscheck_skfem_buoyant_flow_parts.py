# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow with two separate fluid parts against stored values of an independent scikit-fem solution
(separate-fluid-parts registration, check P3).

The record (reference_values/scikit-fem/buoyant_flow_parts.json) is a blind scikit-fem assembly and full Newton
solve of the same discretization, written from the case text and stored before this engine computed the case:
double glazing on [0, 24/11] x [0, 1] (24 x 8 cells), two air gaps (x < 1 and x > 13/11) with a conducting pane
between them (k 5, rho_c 0), Ra 1e4 per gap width, Pr 0.71, the registered corner split per gap, no stabilization,
each gap's pressure with zero mean over that gap. Values are compared at coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / range <= 1e-9 for u, p and T.
"""
from pathlib import Path

import numpy as np
import pytest

import buoyant_flow_cases as cases
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "buoyant_flow_parts.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_buoyant_flow_parts.py"]


def test_the_double_glazing_equals_scikit_fem_s(stored):
    values = stored.arrays
    _mesh, result = cases.glazing(1e4)
    assert [p["enclosed"] for p in result.fluid_parts] == [True, True]
    worst = {}
    for name, ours, points in (
            ("velocity", result.velocity, cases.velocity_points(result)),
            ("pressure", result.pressure, result.fluid_mesh.nodes),
            ("temperature", result.temperature, cases.temperature_points(result))):
        theirs = cases.keyed(values[f"glazing_{name}_points"], values[f"glazing_{name}"])
        mine = cases.keyed(points, ours)
        assert mine.shape == theirs.shape, (name, mine.shape, theirs.shape)
        assert np.array_equal(mine[:, :2], theirs[:, :2]), name
        span = max(float(np.ptp(theirs[:, 2:])), np.finfo(float).tiny)
        worst[name] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / span
    print("P3 glazing: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()))
    assert max(worst.values()) <= THRESHOLD, worst
