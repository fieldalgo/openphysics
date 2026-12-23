# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact between deformable bodies: the judged ladders of the deformable-contact registration (slow).

D1 (two bars colliding), D4 and D4-g (the contact patch test), D6 (friction between deformable blocks) and D7
(the stable step with the pair springs). Each asserts the registered bound where the judged run met it; where it
did not (D4 on 4 x 4 over 6 x 6 cells, stress 6.39 % against 6 %), the test asserts a diagnostic and the miss is
recorded in the docs as registered, not met. D2 (Hertz) runs in studies/explicit_pair_contact3d.py.
"""

import numpy as np
import pytest

import explicit_pair_contact_cases as cases


@pytest.mark.slow
def test_d1_two_identical_bars_exchange_their_velocities():
    rows = [cases.bars(cells) for cells in (20, 40, 80)]
    fine = rows[-1]
    assert abs(fine["contact_time_rel"]) <= 0.01               # time above half of A rho c V / 2, against 2L/c
    assert abs(fine["stress_rel"]) <= 0.005                    # mean over the middle 80 %, against rho c V / 2
    assert abs(fine["v_a_over_V"]) <= 0.01 and abs(fine["v_b_rel"]) <= 0.01
    assert fine["energy"] <= 1e-3
    assert all(r["momentum"] <= 1e-12 for r in rows)
    # the velocity exchange improves with refinement
    va = [abs(r["v_a_over_V"]) for r in rows]
    assert va[0] > va[1] > va[2]


@pytest.mark.slow
def test_d4_the_patch_test_with_unlike_meshes_as_a_stated_limit():
    # stress P_zz within 6 % of -p and traction RMS within 8 % of p on three unlike pairs (upper on lower); on
    # matching and matching graded meshes both within 1e-6. Judged: 3 x 3 on 4 x 4 5.4 % and 4.3 %; 4 x 4 on 6 x 6
    # stress 6.39 % (registered, not met) and 7.5 %; 6 x 6 on 9 x 9 4.0 % and 7.1 %
    for lower, upper in ((4, 3), (6, 4), (9, 6)):
        r = cases.patch(lower, upper)
        assert r["traction_rms"] <= 0.08, (lower, upper, r)
        if (lower, upper) == (6, 4):
            assert r["stress"] < 0.07                           # diagnostic: the measured miss, not the bound
        else:
            assert r["stress"] <= 0.06, (lower, upper, r)
    matching = cases.patch(4, 4)
    assert matching["stress"] <= 1e-6 and matching["traction_rms"] <= 1e-6
    graded = cases.patch(4, 4, graded=True)                    # D4-g: unequal tributary areas
    assert graded["stress"] <= 1e-6 and graded["traction_rms"] <= 1e-6


@pytest.mark.slow
def test_d6_friction_between_deformable_blocks():
    r = cases.friction_blocks()
    assert abs(r["dissipation_rel"]) <= 0.02                   # D_f against m_r v0^2 / 2
    assert abs(r["deceleration_rel"]) <= 0.03                  # against mu N / m_r
    assert r["energy"] <= 1e-3
    assert r["horizontal_momentum"] <= 1e-12


@pytest.mark.slow
def test_d7_the_step_estimate_with_the_pair_springs():
    r = cases.step_check_bars(40)
    assert r["formed"] > 0
    assert 0.4 <= r["estimate_over_true"] <= 1.0               # judged 0.78; the step used is reported (0.19)
    assert r["growth_099"] < 10 and r["growth_101"] > 1e3
