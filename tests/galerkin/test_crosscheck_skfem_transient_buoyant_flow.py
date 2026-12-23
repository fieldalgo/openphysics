# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_buoyant_flow against stored values of an independent scikit-fem solution (registration T8).

The record (reference_values/scikit-fem/transient_buoyant_flow.json) is a blind scikit-fem assembly with full Newton
per time step of the same discretization (Taylor-Hood flow, P2 temperature, no stabilization, backward Euler then
BDF2), written from the case text and stored before this engine computed the case: the side-heated square cavity at
Ra 1e4 (Pr 0.71) on a 16 x 16 mesh with the registered corner split, from rest with T = 1/2 inside (walls 1 and 0),
dt 0.01, 20 steps. Values at steps 10 and 20 are compared at coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / range <= 1e-9 for u, T and the mean-free p.
"""
from pathlib import Path

import numpy as np
import pytest

import buoyant_flow_cases as cases
import transient_buoyant_flow_cases as tc
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "transient_buoyant_flow.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_transient_buoyant_flow.py"]


@pytest.mark.slow  # 6.3 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_the_solution_equals_scikit_fem_s(stored):
    values = stored.arrays
    _mesh, result = tc.from_rest(16, 1e4, np.linspace(0.0, 0.2, 21), newton_tolerance=1e-12, field_interval=10)
    assert list(result.field_steps) == [0, 10, 19, 20]
    worst = {}
    for step in (10, 20):
        level = list(result.field_steps).index(step)
        for name, ours, points in (
                ("velocity", result.velocity[level], tc.dof_points(result.fluid_mesh)),
                ("pressure", tc.mean_free(result.fluid_mesh, result.pressure[level]), result.fluid_mesh.nodes),
                ("temperature", result.temperature[level], tc.dof_points(result.mesh))):
            theirs = cases.keyed(values[f"{name}_points"], values[f"step{step}_{name}"])
            mine = cases.keyed(points, ours)
            assert mine.shape == theirs.shape, (name, mine.shape, theirs.shape)
            assert np.array_equal(mine[:, :2], theirs[:, :2]), name
            span = max(float(np.ptp(theirs[:, 2:])), np.finfo(float).tiny)
            worst[f"{name} {step}"] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / span
    print("T8: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()))
    assert max(worst.values()) <= THRESHOLD, worst
