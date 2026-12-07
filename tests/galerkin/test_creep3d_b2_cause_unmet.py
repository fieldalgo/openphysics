# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered criterion C3 of the B2(b) cause study, not met; kept apart so it can be kept or removed.

C3: B2 with Garofalo at nr = 8, 16, 32, 64 against a 1600-element 1D reference, order >= 0.9 at
32 -> 64. Measured: relative L2 errors 0.2387, 0.1552, 0.0908, 0.0492; orders 0.62, 0.77, 0.885
(13 min 54 s). The threshold is unchanged; no skip, no xfail.
"""
import numpy as np
import pytest

from test_creep3d_b2_cause import order
from test_creep3d_cylinder import GAROFALO, Radial, _errors, run_3d


@pytest.mark.slow
def test_c3_creep_cylinder_order_at_finer_meshes():
    runs = [run_3d(nr, GAROFALO, None) for nr in (8, 16, 32, 64)]
    probes = np.concatenate([np.hypot(*m.nodes[m.tets].mean(axis=1)[:, :2].T) for m, _ in runs])
    stress, p = Radial(1600, GAROFALO, None, probes).run()
    errors, start = [], 0
    for mesh, h in runs:
        sl = slice(start, start + mesh.num_tets)
        start += mesh.num_tets
        errors.append(_errors(mesh, h, stress[:, sl], p[:, sl]))
    print(f"C3 errors {errors} orders {order(errors)}")
    assert order(errors)[-1] >= 0.9, (errors, order(errors))
