# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow against stored values of an independent scikit-fem solution (registration B4).

The record (reference_values/scikit-fem/buoyant_flow.json) is a blind scikit-fem assembly and full Newton solve of
the same discretization (Taylor-Hood flow on the fluid triangles, P2 temperature, no stabilization), written from
the case text and stored before this engine computed the cases: the side-heated square cavity at Ra 1e4 (Pr 0.71)
on a 16 x 16 mesh with the registered corner split, and the same with a conducting solid layer below y = 0.25
(k 5, rho_c 0, Q 4). Values are compared at coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / range <= 1e-9 for u, T and the mean-free p.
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
    return load_reference(HERE / "buoyant_flow.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_buoyant_flow.py"]


@pytest.mark.parametrize("case", ["cavity", "layer"])
def test_the_solution_equals_scikit_fem_s(stored, case):
    values = stored.arrays
    _mesh, result = cases.cavity(16, 1e4, layer=None if case == "cavity" else 0.25,
                                 solid=None if case == "cavity" else {"solid": 4.0, "fluid": 0.0})
    worst = {}
    for name, ours, points in (
            ("velocity", result.velocity, cases.velocity_points(result)),
            ("pressure", cases.mean_free_pressure(result), result.fluid_mesh.nodes),
            ("temperature", result.temperature, cases.temperature_points(result))):
        theirs = cases.keyed(values[f"{case}_{name}_points"], values[f"{case}_{name}"])
        mine = cases.keyed(points, ours)
        assert mine.shape == theirs.shape, (name, mine.shape, theirs.shape)
        assert np.array_equal(mine[:, :2], theirs[:, :2]), name
        span = max(float(np.ptp(theirs[:, 2:])), np.finfo(float).tiny)
        worst[name] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / span
    print(f"B4 {case}: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()))
    assert max(worst.values()) <= THRESHOLD, worst
