# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on perturbed unstructured triangles: Toro's tests 1 to 3 along three directions
(gate R4 registered 2026-12-22; docs/packages/galerkin/compressible_flow.md)."""
import numpy as np
import pytest

import compressible_cases as cc

needs_gmsh = pytest.mark.skipif(cc.gmsh_command() is None, reason="gmshio or Gmsh not found")
DIRECTIONS = {"x": 0.0, "y": np.pi / 2, "diagonal": np.pi / 4}


@needs_gmsh
@pytest.mark.slow
@pytest.mark.parametrize("direction", list(DIRECTIONS))
@pytest.mark.parametrize("case", [1, 3, 2], ids=["sod", "strong_shock", "near_vacuum"])
def test_r4_unstructured_strip(case, direction, record_property):
    result, mesh, rho = cc.shock_tube_along(case, DIRECTIONS[direction], 1 / 200)
    error = cc.l1(cc.cell_areas(mesh), result.density[-1], rho)
    record_property("triangles", len(mesh.triangles))
    record_property("l1_rho", error)
    record_property("steps", result.step_count)
    record_property("first_order_cell_stages", result.first_order_cell_stages)
    assert result.density.min() > 0 and result.pressure.min() > 0
    if case == 1:
        assert error <= 2.0e-2
