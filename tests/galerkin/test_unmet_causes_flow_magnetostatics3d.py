# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Diagnostics behind the documented causes of unmet criteria in 3D magnetostatics and 3D Stokes (post hoc).

These assert the measured diagnostics that the pages quote, never an unmet criterion: the case scripts are
magnetostatics3d_causes.py and stokes3d_causes.py. Margins are wide, since the values come from iterative
eigenvalue and condition estimates.
"""
import numpy as np
import pytest

import magnetostatics3d_causes as mc
import stokes3d_causes as sc


def test_layered_box_condition_grows_with_the_contrast():
    # MS-6: kappa of the cotree block (the registered 1-norm estimate). Registered case (6^3, mu2 = 50): above the
    # decidability limit kappa eps 100 <= 1e-10 (kappa <= 4.5e3) by more than ten times; contrast 1 at 6^3 (normal
    # field) below it.
    np.random.seed(20261222)
    limit = 1e-10/(mc.EPS*100)
    registered = mc.cotree_kappa(mc.layered_box(6, "normal", mu2=50.0))
    plain = mc.cotree_kappa(mc.layered_box(6, "normal", mu2=1.0))
    assert registered > 10*limit and plain < limit, (registered, plain, limit)


def test_first_incomplete_factor_is_not_capped_up_to_n8():
    # ST-3: at n = 8 the drop-1e-4 factor is the same with fill factor 10 and 1000 (the cap does not bind) and
    # preconditions the scalar stiffness to kappa < 1.05.
    S = sc.manufactured_block(8)
    capped, free = sc.factor_record(S, 1e-4, 10), sc.factor_record(S, 1e-4, 1000)
    assert capped["nnz_L"] == free["nnz_L"] and capped["kappa"] < 1.05, (capped, free)


@pytest.mark.slow
def test_first_incomplete_factor_degrades_through_its_fill_cap_at_n16():
    # ST-3: at n = 16 the fill factor 10 cap binds: kappa of the preconditioned stiffness above 30 with the cap,
    # below 2 at the same drop tolerance without it (measured 73.4 and 1.28).
    S = sc.manufactured_block(16)
    capped, free = sc.factor_record(S, 1e-4, 10), sc.factor_record(S, 1e-4, 1000)
    assert capped["kappa"] > 30 and free["kappa"] < 2, (capped, free)


def test_duct_flow_rate_of_the_interpolant():
    # ST-2: the outward flux of the P2 interpolant of the exact aspect-2 profile, no solve: -6.93e-4 at n = 8 (and
    # -5.24e-5 at n = 16, measured), so a flow-rate error of about 1e-5 at n = 16 is below what the interpolant
    # reaches.
    from test_stokes3d import duct_flow_rate, duct_mesh
    value = sc.interpolant_flow_rate(duct_mesh(8, 0.5), 0.5)/duct_flow_rate(0.5) - 1
    assert -8e-4 < value < -6e-4, value


def test_pressure_scale_spectrum_at_n4():
    # ST-1: D2 at n = 4, P_v without dropping: the negative interval of P^-1 K shrinks with the pressure scale but not
    # as 1/s at its outer end (-0.412 at s = 1, -5.4e-3 at s = 100), while MINRES counts rise only 118 -> 181.
    one, hundred = (sc.preconditioned_spectrum(4, 0.0, 1000, s) for s in (1.0, 100.0))
    assert abs(one["negative"][0]/100/hundred["negative"][0] - 1) > 0.2, (one, hundred)
    assert abs(one["negative"][1]/100/hundred["negative"][1] - 1) < 0.1, (one, hundred)
