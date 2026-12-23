# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.low_mach_buoyant_flow against stored values of an independent scikit-fem solution (V12).

The record (reference_values/scikit-fem/low_mach_buoyant_flow.json) is a blind scikit-fem assembly and full Newton
solve of the same discretization (Taylor-Hood flow, P2 temperature, mu, k and rho = P / (R T) at the quadrature points
of the 6 x 6 Gauss-Duffy rule, the bordered thermodynamic pressure with the part's mass row, no stabilization),
written from the case text and stored before this engine computed the cases: the Le Quere et al. (2005) cavity T2
(Sutherland, eps 0.6 around 600 K, sealed at 101325 Pa and 600 K) at Ra 1e4 on 16 x 16, and the manufactured case of
V3 with its solid layer on 8 x 8. Values are compared at coordinate keys rounded to 1e-12.

Thresholds, registered before the comparison: max |difference| / range <= 1e-9 for u, the mean-free p and T, and
the thermodynamic pressure within 1e-11 relative. The mass of each run is V9a's (1e-12 relative).
"""
from pathlib import Path

import numpy as np
import pytest

import buoyant_flow_cases as cases
import buoyant_low_mach_cases as lcases
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD, PRESSURE = 1e-9, 1e-11


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "low_mach_buoyant_flow.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_low_mach_buoyant_flow.py"]


@pytest.mark.parametrize("case", ["t2", "layer"])
def test_v12_the_low_mach_cases_equal_scikit_fem_s(stored, case):
    values = stored.arrays
    if case == "t2":
        _mesh, result, _scales = lcases.benchmark(16, 1e4, case="T2")
    else:
        _errors, result = lcases.mms(8, 0.25)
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
    pressure = abs(result.thermodynamic_pressure[0] / float(values[f"{case}_thermodynamic_pressure"][0]) - 1)
    mass = abs(result.mass[0] / result.fill_mass[0] - 1)
    print(f"V12 {case}: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items())
          + f", P {pressure:.2e}; V9a mass {mass:.1e}")
    assert max(worst.values()) <= THRESHOLD, worst
    assert pressure <= PRESSURE
    assert mass <= 1e-12
