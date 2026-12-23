# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with rigid contact: the judgement ladders (slow).

Each test asserts the registered bound of a criterion that the judged run met. For a criterion recorded as
registered, not met (docs/packages/galerkin/explicit_dynamics3d.md), it asserts only a diagnostic guard, labelled
as such, never the registered bound.
"""
import pytest

import explicit_contact_cases as cases


@pytest.fixture(scope="module")
def bar_rows():
    # n = 40 and 80 (the n = 80 run also serves K3); n = 160 runs by hand in studies/explicit_contact3d_unmet.py
    return {40: cases.bar_rebound(40), 80: cases.bar_rebound(80, keep=True)}


@pytest.mark.slow
def test_k1_bar_rebound(bar_rows):
    coarse, fine = bar_rows[40], bar_rows[80]
    assert abs(fine["contact_time_rel"]) <= 1.5e-2
    assert abs(coarse["contact_time_rel"]) > abs(fine["contact_time_rel"])
    assert abs(fine["stress_over_rhocV"] - 1) <= 2e-2
    # K1-c was judged at n = 160 (0.9930); n = 80 gives 0.9884: its own value as a regression bound
    assert abs(fine["rebound_over_V"] - 1) <= 1.3e-2, fine
    # K1-d and K1-e are registered, not met (1.30 %, 4.7e-3 at n = 160): diagnostic guards only
    assert fine["strain_after"] <= 3e-2 and fine["energy"] <= 1e-2, fine


@pytest.mark.slow
def test_k3_no_tension_at_separation(bar_rows):
    row = bar_rows[80]
    assert row["min_normal_force"] >= 0.0 and row["force_where_open"] == 0.0
    assert row["force_after_release"] == 0.0 and row["off_contact_force"] == 0.0


@pytest.mark.slow
def test_k4_sliding_block_diagnostics():
    row = cases.sliding_block()
    assert abs(row["dissipation_rel"]) <= 1e-2 and row["drift"] <= 1e-3, row
    # K4-a and K4-c are registered, not met (frictional sliding is unstable in this model): diagnostic guards only
    assert abs(row["distance_rel"]) <= 5e-2 and abs(row["mean_deceleration_over_mu_g"] - 1) <= 5e-2, row


@pytest.mark.slow
def test_k5_stick_and_slip_on_an_incline():
    stick, slip = cases.inclined_block(0.2), cases.inclined_block(0.5)
    assert stick["stick_slide_over_size"] <= 1e-3, stick
    # K5-b is registered, not met (+1.40 %): a diagnostic guard only
    assert abs(slip["acceleration_rel"]) <= 5e-2, slip


@pytest.mark.slow
def test_k6_moving_plane_as_a_piston():
    row = cases.piston(80)
    assert abs(row["work_rel"]) <= 2e-2 and row["energy"] <= 1e-3, row
    # K6-a is registered, not met (1.52 x the stage-1 value): a diagnostic guard only
    assert row["rel"] <= 3*row["stage1_rel"], row


@pytest.mark.slow
@pytest.mark.parametrize("name", ["bar", "cube"])
def test_k7_stable_step_with_contact_springs(name):
    row = cases.contact_step(name)
    assert 0.5 <= row["ratio"] <= 1.0, row
    below = row["runs"][0.99]
    assert below["stopped"] is None and below["shadow_rise"] <= 1e-4 and below["open_contact_nodes"] == 0, row
    if name == "bar":
        above = row["runs"][1.01]
        assert above["stopped"] is not None or above["growth"] >= 1e6, row


@pytest.mark.slow
def test_k12_moving_plane_with_friction_diagnostics():
    row = cases.moving_plane()
    assert abs(row["dissipation_rel"]) <= 1e-2 and abs(row["work_rel"]) <= 1e-2, row
    assert row["velocity_after"] <= 1e-3, row
    # K12-a and K12-d are registered, not met: diagnostic guards only
    assert abs(row["slide_rel"]) <= 5e-2 and row["energy"] <= 1e-2, row


@pytest.mark.slow
def test_friction_instability_growth_matches_the_linearised_mode():
    # post hoc (amendment 2): the fastest mode of linearised steady sliding grows in the explicit run at the rate
    # of the central-difference map
    row = cases.measured_swing_growth(0.1, end=2.5, v0=3.0, swing_floor=0.01)
    assert abs(row["mode_rate"]/row["predicted"]["discrete"] - 1) <= 0.1, row


@pytest.mark.slow
def test_k7_growth_rate_at_1_01_on_the_bar():
    # amendment 3 (post hoc): the top mode grows at the rate of the central-difference map while every contact
    # node is closed; the cube's window is empty (registered, not met) and is not asserted
    row = cases.contact_step_rate("bar")
    assert row["decades"] >= 1.0 and abs(row["rate_rel"]) <= 0.1, row
    # above the stable step the run may invert an element once a node has opened (on some floating-point kernels,
    # e.g. OPENBLAS_CORETYPE=Haswell, at step 3,078 of 5,000); the growth is measured before that, in the closed phase
    assert row["stopped"] is None or row["first_open"] < row["recorded_steps"], row


@pytest.mark.slow
def test_friction_instability_confirmed_on_the_coarse_block_at_mu_0_3():
    # amendment 3, case (B), post hoc: the mode amplitude less its forced part, over at least one decade with
    # every bottom node closed and sliding
    row = cases.mode_growth((4, 4, 2), 0.3, 0.45)
    assert row["decades"] >= 1.0 and abs(row["rate_rel"]) <= 0.1, row


@pytest.mark.slow
def test_friction_law_while_every_node_slides():
    # amendment 3, reported: the dissipation is the Coulomb work while every node slides, and the negative
    # per-pair dissipation is a small fraction of it (diagnostic guards)
    row = cases.mode_growth((4, 4, 2), 0.1, 0.3)["friction"]
    assert row["window_t"][1] - row["window_t"][0] >= 0.2 and abs(row["rel"]) <= 1e-6, row
    assert row["negative_over_d_f"] >= -1e-3 and abs(row["recomputed_against_engine"]) <= 1e-12, row


@pytest.mark.slow
def test_k13_rollback_cost_reported():
    # amendment 3, reported: a rollback changes the final contact force and reaction little (diagnostic guard)
    row = cases.rollback_cost()[0.5]
    assert row["adaptive"]["rollbacks"] >= 1 and row["fixed"]["rollbacks"] == 0, row
    assert abs(row["force_rel"]) <= 2e-2 and abs(row["reaction_rel"]) <= 2e-2, row


@pytest.mark.slow
def test_k13_contact_force_converges_with_the_penalty():
    # reported (post hoc): doubling kappa raises the force by about the penetration over the imposed compression,
    # and the change halves with each doubling (diagnostic guards)
    rows = [cases.compression_force_history(kappa) for kappa in (1.0, 2.0, 4.0)]
    first, second = rows[1]["final"]/rows[0]["final"] - 1, rows[2]["final"]/rows[1]["final"] - 1
    assert 0 < second < 0.7*first and first <= rows[0]["penetration"]/rows[0]["compression"], rows
    assert rows[0]["peak"] == rows[0]["final"], rows
