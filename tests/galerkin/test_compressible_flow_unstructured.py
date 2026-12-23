# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on perturbed unstructured triangles: Toro's tests 1 to 3 along three directions
(gate R4 registered 2026-12-22; docs/packages/galerkin/compressible_flow.md)."""
import numpy as np
import pytest

import compressible_cases as cc

needs_gmsh = pytest.mark.skipif(cc.gmsh_command() is None, reason="gmshio or Gmsh not found")
DIRECTIONS = {"x": 0.0, "y": np.pi / 2, "diagonal": np.pi / 4}


TOGETHER = [(1, "y"), (1, "diagonal"), (2, "y")]     # each below 30 s alone: run as one test (the slow list)
ROWS = [(case, direction) for case in (1, 3, 2) for direction in DIRECTIONS if (case, direction) not in TOGETHER]
NAMES = {1: "sod", 3: "strong_shock", 2: "near_vacuum"}


def _r4_row(case, direction, record_property):
    result, mesh, rho = cc.shock_tube_along(case, DIRECTIONS[direction], 1 / 200)
    error = cc.l1(cc.cell_areas(mesh), result.density[-1], rho)
    record_property("triangles", len(mesh.triangles))
    record_property("l1_rho", error)
    record_property("steps", result.step_count)
    record_property("first_order_cell_stages", result.first_order_cell_stages)
    assert result.density.min() > 0 and result.pressure.min() > 0
    if case == 1:
        assert error <= 2.0e-2


@needs_gmsh
@pytest.mark.slow
@pytest.mark.parametrize("case,direction", ROWS, ids=[f"{NAMES[c]}-{d}" for c, d in ROWS])
def test_r4_unstructured_strip(case, direction, record_property):
    _r4_row(case, direction, record_property)


@needs_gmsh
@pytest.mark.slow
def test_r4_unstructured_strips_sod_y_diagonal_and_near_vacuum_y(record_property):
    for case, direction in TOGETHER:
        tag = f"{NAMES[case]}-{direction}"
        _r4_row(case, direction, lambda key, value, tag=tag: record_property(f"{tag}:{key}", value))


@needs_gmsh
def test_r4_coarse_regression(record_property):
    # regression guard of R4 at h = 1/50 (not a registered gate; the registered rows above run at 1/200): Sod
    # along the diagonal (L1 1.8e-2 measured when this guard was added) and the near vacuum along y stay positive
    result, mesh, rho = cc.shock_tube_along(1, DIRECTIONS["diagonal"], 1 / 50)
    error = cc.l1(cc.cell_areas(mesh), result.density[-1], rho)
    record_property("l1_rho", error)
    assert error <= 3.6e-2
    vacuum, _mesh, _rho = cc.shock_tube_along(2, DIRECTIONS["y"], 1 / 50)
    assert vacuum.density.min() > 0 and vacuum.pressure.min() > 0
