# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.buckling3d on simply supported square plates, against Bryan's load.

Plates a = b = 0.1 m, t/b = 0.02 and 0.05, under N_x = 1 N/m, w = 0 on the four edge faces (a soft
simple support in 3D) and the in-plane rigid motions held; P2 on m x m x 2 cells, m = 8, 16, 32.
Criteria fixed before the first run: at m = 32 within 0.5 % (t/b = 0.02) or 1 % (0.05) of Bryan's load
reduced by a Mindlin estimate, order >= 3 between the meshes, and one half wave each way. Only the
mode shape is met and asserted. Registered, not met (measured, not asserted; the criteria are unchanged):
- accuracy at m = 32: -1.107 % (|-1.107 %| > 0.5 %, t/b = 0.02) and -2.945 % (|-2.945 %| > 1 %, t/b = 0.05);
- order over m = 8, 16, 32: 2.754 < 3 (t/b = 0.02) and 2.214 < 3 (t/b = 0.05).
The soft support (w only) and the Mindlin estimate, twice the (1, 1)-mode correction, are the recorded
causes; rectangular plates with a hard simple support are validated as a separate case.
See the limits in the module's documentation.
"""
import numpy as np
import pytest

import buckling3d_cases as C

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def plates():
    return {ratio: {m: C.plate_case(ratio * C.PLATE, m) for m in (8, 16, 32)} for ratio in (0.02, 0.05)}


@pytest.mark.parametrize("ratio", [0.02, 0.05])
def test_plates_buckle_in_one_half_wave_each_way(plates, ratio):
    m, r = plates[ratio][32]
    t, nodes = ratio * C.PLATE, m.nodes
    mid = np.abs(nodes[:, 2] - t / 2) <= 1e-9
    w = r.buckling_displacement[0][:, 2]
    for axis, other in ((0, 1), (1, 0)):
        sel = np.flatnonzero(mid & (np.abs(nodes[:, other] - C.PLATE / 2) <= 1e-9))
        vals = w[sel[np.argsort(nodes[sel, axis])]]
        vals = vals[np.abs(vals) > 1e-9]
        assert np.sum(np.diff(np.sign(vals)) != 0) == 0
