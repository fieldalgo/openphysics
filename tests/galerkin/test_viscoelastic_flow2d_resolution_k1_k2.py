# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Calibration runs K1 (planar channel, closed form) and K2 (turning cylinders, radii 1 and 2, closed form) of the
resolution registration (S1 v2.1, section 4). Each run: e_tau, the N1 error and the largest B_w within 2 % of the
first run, its class, and the warning exactly at B_w >= RESOLUTION_THRESHOLD. K2 on 24 x 192 is registered but was
not computed: two attempts were stopped for memory (peak 12.7 GB of a 15 GB limit; the gauge row of the enclosed
flow fills the LU), and the calibration has 30 of its 33 runs. Slow (about 6 minutes)."""
import pytest

import viscoelastic_resolution_cases as rc

pytestmark = pytest.mark.slow
K1 = [k for k in rc.CALIBRATION if k[0] == "K1"]
K2 = [k for k in rc.CALIBRATION if k[0] == "K2"]


@pytest.mark.parametrize("key", K1, ids=[f"{k[1]}-{k[3]:g}-{k[4].replace(' ', '')}" for k in K1])
def test_k1_channel(key, record_property):
    _set, _model, alpha, Wi, mesh_name = key
    rc.check(key, *rc.channel_run(Wi, int(mesh_name.split()[1]), alpha), record_property, rc.CALIBRATION)


@pytest.mark.parametrize("key", K2, ids=[f"{k[3]:g}-{k[4].split()[0]}" for k in K2])
def test_k2_turning_cylinders(key, record_property):
    _set, _model, alpha, Wi, mesh_name = key
    n, _x, _nt, diagonals = mesh_name.split()
    rc.check(key, *rc.couette_run(Wi, 2.0, int(n), diagonals, alpha), record_property, rc.CALIBRATION)
