# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on a slender converging-diverging nozzle, by time marching (gate Q1 registered
2026-12-22; docs/packages/galerkin/compressible_flow.md)."""
import numpy as np
import pytest

import compressible_cases as cc

needs_gmsh = pytest.mark.skipif(cc.gmsh_command() is None, reason="gmshio or Gmsh not found")


@needs_gmsh
@pytest.mark.slow
def test_q1_slender_nozzle(record_property):
    # fixed before the evaluated run: h = 0.05 (20 cells over the throat half-height), end time 12 (the exit Mach
    # changed by 5e-5 between t = 10 and 20 at h = 0.1), started from the quasi-1D flow; the exit-plane mean is
    # the area-weighted mean over the cells within h of the exit
    size = 0.05
    result, mesh = cc.nozzle(size, 12.0)
    x = result.cell_centroids[:, 0]
    area = cc.cell_areas(mesh)
    band = x > 10.0 - size
    mach = float(np.sum(area[band] * result.mach_number[-1][band]) / np.sum(area[band]))
    exact = cc.area_mach(cc.nozzle_wall(10.0), True)
    record_property("exit_mach", mach)
    record_property("exact", exact)
    record_property("relative_error", mach / exact - 1)
    record_property("steps", result.step_count)
    record_property("residual_drop", float(result.density_residual[-1] / result.density_residual[0]))
    assert abs(mach / exact - 1) <= 2.0e-2
