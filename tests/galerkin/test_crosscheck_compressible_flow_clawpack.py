# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow against stored Clawpack 5.15.0 values: Lax and Liu's four-quadrant Riemann problem,
configuration 3 (gate X1 registered 2026-12-22; docs/packages/galerkin/compressible_flow.md).

The reference (reference_values/clawpack: generator, requirements, the record lax_liu3.json and its payload) is PyClaw's unsplit HLLE solver on
1200 x 1200 cells, stored as 3 x 3 block averages (400 x 400); it is read here, never run. Our runs: n x n split
squares, n = 50, 100, 200 (fixed before the evaluated run); the density at our centroids is compared with the
bilinear interpolant of the stored grid, as an area-weighted L1 difference relative to the reference's L1 norm.

X1's bound (<= 3e-2 at n = 200) is registered and not met (docs/validation/registered-not-met.md): 6.9e-2, 6.4e-2,
6.3e-2. The extrapolated sides where gas enters are not exact on split squares (the page's X1 note). The value is
recorded and the met clause (the difference falls over the ladder) asserted; the unmet bound is not. The suite runs
n = 50 and 100; n = 200 is a study run, not in the test suite (its numbers are on the page).
"""
import time
from pathlib import Path

import numpy as np
import pytest
from reference_loader import load_reference

import compressible_cases as cc

STORED = Path(__file__).with_name("reference_values") / "clawpack"


def _reference():
    return load_reference(STORED / "lax_liu3.json")


def _difference(n):
    result = cc.lax_liu3(n)
    reference = cc.stored_grid_at(_reference().arrays["density"], result.cell_centroids)
    area = np.full(len(reference), 1.0 / len(reference))
    return result, cc.l1(area, result.density[-1], reference)


def test_stored_reference_is_the_recorded_run():
    ref = _reference()
    grid = ref.arrays["density"]
    assert [r["version"] for r in ref.record["references"]] == ["5.15.0"]
    assert ref.inputs["end_time"] == 0.3 and ref.inputs["gamma"] == 1.4    # the case cc.lax_liu3 builds
    assert grid.shape == tuple(ref.inputs["stored_grid"]) == (400, 400)
    assert np.isfinite(grid).all() and grid.min() > 0


def test_coarse_regression(record_property):
    # regression guard at n = 25 (not a registered gate)
    _result, difference = _difference(25)
    record_property("l1_difference", difference)
    assert difference <= 0.15


@pytest.mark.slow
def test_x1_lax_liu_configuration_3(record_property):
    differences = []
    for n in (50, 100):
        start = time.perf_counter()
        result, difference = _difference(n)
        differences.append(difference)
        record_property(f"n{n}", {"l1_difference": difference, "steps": result.step_count,
                                  "seconds": round(time.perf_counter() - start, 1),
                                  "first_order_cell_stages": result.first_order_cell_stages})
    record_property("registered_bound", 3.0e-2)
    assert differences[0] > differences[1]
