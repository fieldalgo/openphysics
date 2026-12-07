# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""R2's criterion not met, kept apart so it can be kept or removed: (d) pollution at fixed kh for P2.

Registered before running: meshes (N, N/8, N/8), N = 8, 16, 32, element kh = 2 pi/8, k = 2 pi (1, 2, 4), each
error ratio > 1.5. Measured: errors 2.18e-3, 2.32e-3, 3.62e-3, ratios 1.07 and 1.56. The first ratio, on the
coarsest cross-section (n = 1), was flagged before running as at risk. Threshold unchanged; no skip, no xfail.
"""
import numpy as np

from test_acoustics3d import K_TUBE, RHO_C, nodal_rel, tube_exact
from test_acoustics3d_r2 import solve


def test_r2_d_pollution_at_fixed_kh_p2():
    errors = []
    for mult in (1, 2, 4):
        k = K_TUBE * mult
        nodes, p = solve(8 * mult, mult, 2, k, RHO_C)
        exact, _ = tube_exact(nodes[:, 0], k, RHO_C)
        errors.append(nodal_rel(p, exact))
    ratios = np.array(errors[1:]) / np.array(errors[:-1])
    print(f"R2-d P2: errors {errors}, ratios {ratios} (2 +- 0.4 reported)")
    assert np.all(ratios > 1.5), ratios
