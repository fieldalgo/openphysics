# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.buckling3d on simply supported square plates, against Bryan's load.

Plates a = b = 0.1 m, t/b = 0.02 and 0.05, under N_x = 1 N/m, w = 0 on the four edge faces (a soft
simple support in 3D) and the in-plane rigid motions held; P2 on m x m x 2 cells, m = 8, 16, 32.
Criteria fixed before the first run: at m = 32 within 0.5 % (t/b = 0.02) or 1 % (0.05) of Bryan's load
reduced by a Mindlin estimate, order >= 3 between the meshes, and one half wave each way. Only the
mode shape is met: the accuracy and order checks below fail (-1.11 % and -2.94 %, orders 2.75 and
2.21). The Mindlin estimate used, r = N/(kappa G t) / (1 + N/(kappa G t)), is twice the (1, 1)-mode
correction; see the limits in the module's documentation.
"""
import numpy as np
import pytest

import buckling3d_cases as C
from refsol import buckling as R

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def plates():
    return {ratio: {m: C.plate_case(ratio * C.PLATE, m) for m in (8, 16, 32)} for ratio in (0.02, 0.05)}


def mindlin_reduced_bryan(ratio):
    t = ratio * C.PLATE
    nk = R.plate_simply_supported(youngs_modulus=C.E, poisson_ratio=C.NU, thickness=t,
                                  length=(C.PLATE, C.PLATE)).critical_force_per_length
    rr = nk / (5 / 6 * C.G * t)
    return nk * (1 - rr / (1 + rr))


@pytest.mark.parametrize("ratio,allow", [(0.02, 5e-3), (0.05, 1e-2)])
def test_plates_are_within_the_band_of_the_mindlin_reduced_bryan_load(plates, ratio, allow):
    rel = plates[ratio][32][1].load_factor[0] / mindlin_reduced_bryan(ratio) - 1
    assert abs(rel) <= allow, rel


@pytest.mark.parametrize("ratio", [0.02, 0.05])
def test_plates_converge_at_order_three_or_more(plates, ratio):
    order, _ = C.order_and_tail([plates[ratio][m][1].load_factor[0] for m in (8, 16, 32)])
    assert order >= 3, order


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
