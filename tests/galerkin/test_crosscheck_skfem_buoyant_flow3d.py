# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow3d against stored values of an independent scikit-fem solution (amendment item 10).

The record (reference_values/scikit-fem/buoyant_flow3d.json) is a blind scikit-fem assembly and full Newton solve
of the same discretization, written from the case text and stored before this solver existed (its generator and
values are earlier commits than the solver): on the unit cube with n = 4 and the registered corner split, the G1
manufactured solution with oblique gravity (fluid only, plain Galerkin, the ITEM10 parameter set of
buoyant_flow3d_cases) and the side-heated cube at Ra 1e4, Pr 0.71, plain Galerkin and SUPG. Values are compared at
coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / range <= 1e-9 for u, p and T, and for the hot
and cold heat rates of the cube relative to the hot rate.
"""
from pathlib import Path

import numpy as np
import pytest

import buoyant_flow3d_cases as cases
from galerkin.buoyant_flow3d import solve_buoyant_flow_3d
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "buoyant_flow3d.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_buoyant_flow3d.py"]
    g1 = stored.record["inputs"]["cases"]["g1"]
    item = cases.ITEM10
    assert (g1["rho"], g1["mu"], g1["k"], g1["rc"], g1["beta"], g1["t_ref"], tuple(g1["g"])) == (
        item["rho"], item["mu"], item["k_f"], item["rc"], item["beta"], item["t_ref"], item["g"])


def _solve(case):
    if case == "g1":
        mesh = cases.manufactured_mesh(4)
        return solve_buoyant_flow_3d(mesh, **cases.manufactured_kwargs(mesh, c=cases.ITEM10))
    return cases.cavity(4, 1e4, stabilization="supg" if case == "g4_supg" else "none")[1]


@pytest.mark.parametrize("case", ["g1", "g4", "g4_supg"])
def test_the_solution_equals_scikit_fem_s(stored, case, record_property):
    values = stored.arrays
    result = _solve(case)
    worst = {}
    for name, ours, points, key in (
            ("velocity", result.velocity, cases.velocity_points(result), "p2_points"),
            ("pressure", result.pressure, result.fluid_mesh.nodes, "p1_points"),
            ("temperature", result.temperature, cases.temperature_points(result), "p2_points")):
        theirs = cases.keyed(values[f"{case}_{key}"], values[f"{case}_{name}"])
        mine = cases.keyed(points, ours)
        assert mine.shape == theirs.shape, (name, mine.shape, theirs.shape)
        assert np.array_equal(mine[:, :3], theirs[:, :3]), name
        span = max(float(np.ptp(theirs[:, 3:])), np.finfo(float).tiny)
        worst[name] = float(np.max(np.abs(mine[:, 3:] - theirs[:, 3:]))) / span
    if case != "g1":
        hot, cold = cases.heat_rates(result)
        ref = values[f"{case}_heat_rates"]
        worst["heat_rates"] = max(abs(hot - ref[0]), abs(cold - ref[1])) / abs(ref[0])
    print(f"item 10 {case}: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()))
    record_property(f"item10_{case}", worst)
    assert result.warnings == ()
    assert max(worst.values()) <= THRESHOLD, worst
