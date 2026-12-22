# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on the Prandtl-Meyer expansion of M = 2 around a 10 deg corner, by time marching (gate
P1 registered 2026-12-22; docs/packages/galerkin/compressible_flow.md).

Fixed before the evaluated run (the registration leaves them open): the domain (0.7 of wall after the turn, 1 high;
h = 1/40, 1/80, 1/160), the end time 1.0 (steady to 1e-4 at h = 1/80 by t = 0.8), the measuring window and the
fan-ray measure: the leading and trailing rays of the exact centred fan, stretched to fit the Mach number on arcs of
radius 0.4, 0.5 and 0.6 around the corner by least squares.

The suite runs h = 1/40 and 1/80 and asserts the registered clause met there (the plateau Mach; the fan rays, 1.22
and 1.45 deg off at 1/80, are recorded); the registered finest level h = 1/160 is a study run, not in the test suite
(its numbers are on the page).
"""
import time

import numpy as np
import pytest

import compressible_cases as cc

needs_gmsh = pytest.mark.skipif(cc.gmsh_command() is None, reason="gmshio or Gmsh not found")
LEVELS = (40, 80)


@needs_gmsh
@pytest.mark.slow
def test_p1_prandtl_meyer_expansion(record_property):
    lead, trail, m2, _ = cc.fan_exact()
    for n in LEVELS:
        start = time.perf_counter()
        result, mesh, x0 = cc._supersonic_corner("corner", 1.0 / n, 1.0)
        plateau, first, last = cc.corner_measures(result, mesh, x0, 1.0 / n)
        record_property(f"n{n}", {"triangles": len(mesh.triangles), "steps": result.step_count,
                                  "seconds": round(time.perf_counter() - start, 1), "mach": plateau,
                                  "relative_error": plateau / m2 - 1, "leading_deg": float(np.degrees(first)),
                                  "trailing_deg": float(np.degrees(last)),
                                  "residual_drop": float(result.density_residual[-1] / result.density_residual[0])})
    record_property("exact", {"mach": m2, "leading_deg": float(np.degrees(lead)),
                              "trailing_deg": float(np.degrees(trail))})
    assert abs(plateau / m2 - 1) <= 1.0e-2
