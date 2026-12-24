# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow with temperature laws against stored values of an independent scikit-fem solution (V12).

The record (reference_values/scikit-fem/buoyant_flow_variable_properties.json) is a blind scikit-fem assembly and full
Newton solve of the same discretization (Taylor-Hood flow, P2 temperature, mu and k at the quadrature points of the
6 x 6 Gauss-Duffy rule, no stabilization), written from the case text and stored before this engine computed the
case: the Boussinesq cavity at Ra 1e4, epsilon 0.6 around 600 K, Sutherland viscosity (mu* 1.68e-5 Pa s, T* 273 K,
S 110.5 K) and k = mu c_p / Pr, on a 16 x 16 mesh with the corner split. Values are compared at coordinate keys
rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / range <= 1e-9 for u, the mean-free p and T.
"""
from pathlib import Path

import numpy as np
import pytest

import buoyant_flow_cases as cases
import buoyant_flow_variable_cases as vcases
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "buoyant_flow_variable_properties.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_buoyant_flow_variable_properties.py"]


def test_v12_the_sutherland_cavity_equals_scikit_fem_s(stored):
    values = stored.arrays
    _mesh, result, _scales = vcases.cavity(16, 1e4, 0.6)
    worst = {}
    for name, ours, points in (
            ("velocity", result.velocity, cases.velocity_points(result)),
            ("pressure", cases.mean_free_pressure(result), result.fluid_mesh.nodes),
            ("temperature", result.temperature, cases.temperature_points(result))):
        theirs = cases.keyed(values[f"sutherland_{name}_points"], values[f"sutherland_{name}"])
        mine = cases.keyed(points, ours)
        assert mine.shape == theirs.shape, (name, mine.shape, theirs.shape)
        assert np.array_equal(mine[:, :2], theirs[:, :2]), name
        span = max(float(np.ptp(theirs[:, 2:])), np.finfo(float).tiny)
        worst[name] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / span
    print("V12 L1 Sutherland: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()))
    assert max(worst.values()) <= THRESHOLD, worst
