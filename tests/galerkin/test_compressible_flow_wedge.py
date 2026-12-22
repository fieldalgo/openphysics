# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on the oblique shock of a 10 deg wedge at M = 2, by time marching (gate W1 registered
2026-12-22; docs/packages/galerkin/compressible_flow.md).

Fixed before the evaluated run (the registration leaves them open): the domain (0.7 of wall after the turn, 1 high;
mesh sizes h = 1/40, 1/80, 1/160 of that height), the end time 1.2 (the plateau was steady to 1e-4 at h = 1/80 by
t = 1.1) and the measuring windows of compressible_cases.
The suite runs h = 1/40 and 1/80 and asserts the registered clauses met there; the registered finest level h = 1/160
is a study run, not in the test suite (its numbers are on the page).
"""
import time

import numpy as np
import pytest

import compressible_cases as cc

needs_gmsh = pytest.mark.skipif(cc.gmsh_command() is None, reason="gmshio or Gmsh not found")
LEVELS = (40, 80)


@needs_gmsh
@pytest.mark.slow
def test_w1_oblique_shock(record_property):
    beta, ratio, _ = cc.oblique_shock(2.0, cc.TURN)
    errors = []
    for n in LEVELS:
        start = time.perf_counter()
        result, mesh, x0 = cc._supersonic_corner("wedge", 1.0 / n, 1.2)
        plateau, angle, stations = cc.wedge_measures(result, mesh, x0, 1.0 / n)
        errors.append(abs(plateau / ratio - 1))
        record_property(f"n{n}", {"triangles": len(mesh.triangles), "steps": result.step_count,
                                  "seconds": round(time.perf_counter() - start, 1), "p2_p1": plateau,
                                  "relative_error": plateau / ratio - 1, "angle_deg": float(np.degrees(angle)),
                                  "stations": stations,
                                  "residual_drop": float(result.density_residual[-1] / result.density_residual[0])})
    record_property("exact", {"beta_deg": float(np.degrees(beta)), "p2_p1": ratio})
    assert errors[-1] <= 1.0e-2
    assert abs(np.degrees(angle - beta)) <= 0.5
    assert errors[-1] < errors[0]
