# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Held-out set H1 of the resolution registration (S1 v2.1, section 5): turning cylinders, radii 1 and 3 (closed
form), Oldroyd-B at Wi 1.5 and 5 on 6 x 48 and 12 x 96 with both cell shapes, and Giesekus alpha 0.5 at Wi 5 on both
12 x 96 meshes (reference: the 1D steady equations by scipy). Judged with the threshold fixed on the calibration set.
Each run as in test_viscoelastic_flow2d_resolution_k1_k2.py. Slow (about 12 minutes)."""
import pytest

import viscoelastic_resolution_cases as rc

pytestmark = pytest.mark.slow
H1 = [k for k in rc.HELD_OUT if k[0] == "H1"]


@pytest.mark.parametrize("key", H1, ids=[f"{k[1]}-{k[3]:g}-{k[4].split()[0]}-{k[4].split()[-1]}" for k in H1])
def test_h1_turning_cylinders(key, record_property):
    _set, _model, alpha, Wi, mesh_name = key
    n, _x, _nt, diagonals = mesh_name.split()
    rc.check(key, *rc.couette_run(Wi, 3.0, int(n), diagonals, alpha), record_property, rc.HELD_OUT)
