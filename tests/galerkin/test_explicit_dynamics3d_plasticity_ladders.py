# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with J2 plasticity: the judged cases P1-b to P4 (slow).

Each test asserts the registered bound of a criterion that the judged run met. For a criterion recorded as
registered, not met (docs/packages/galerkin/explicit_dynamics3d.md), it asserts only a labelled diagnostic guard.
The finest cylinder (16 x 32 cells) runs by hand in studies/explicit_plasticity3d.py.
"""
import pytest

import explicit_plasticity_cases as cases


@pytest.mark.slow
def test_p1b_uniaxial_stress_for_the_three_hardening_laws():
    rows = {name: cases.uniaxial_stress(name) for name in ("linear", "voce", "table")}
    assert rows["linear"]["stress_error"] <= 1e-3, rows["linear"]
    # P1-b is registered, not met for Voce (1.04e-3) and the table (1.63e-3): diagnostic guards only
    assert rows["voce"]["stress_error"] <= 3e-3 and rows["table"]["stress_error"] <= 3e-3, rows
    # P6: the energy balance against the work
    assert all(r["energy"] <= 1e-3 for r in rows.values()), rows


@pytest.mark.slow
def test_p2_the_cylinder_against_the_implicit_engine():
    row = cases.against_implicit()
    assert row["compared"] >= 20 and row["max_rel"] <= 1e-2, row


@pytest.mark.slow
def test_p3_limit_load_and_pressure_field_without_locking():
    coarse, fine = cases.limit_load(4, True), cases.limit_load(8, True)
    assert abs(fine["p_over_limit"] - 1) <= 1e-2, fine
    assert fine["pressure_rms_over_sy"] <= 0.05 and fine["pressure_rms_over_sy"] < coarse["pressure_rms_over_sy"]
    assert fine["energy"] <= 1e-3, fine
    # P3-c (reported): the plain element locks on the same mesh (1.038 p_L at the judgement)
    plain = cases.limit_load(8, False)
    assert plain["p_over_limit"] > 1.02, plain


@pytest.mark.slow
def test_p4_plastic_waves_in_uniaxial_strain():
    rows = [cases.plastic_waves(cells) for cells in (200, 400, 800)]
    finest = rows[-1]
    assert abs(finest["plateau_rel"]) <= 1e-2 and abs(finest["c_e_rel"]) <= 2e-2 and abs(finest["c_p_rel"]) <= 2e-2
    assert abs(rows[0]["c_e_rel"]) > abs(rows[1]["c_e_rel"]) > abs(finest["c_e_rel"])
    # the decrease of the plateau and c_p errors with refinement is registered, not met: diagnostic guards only
    assert all(abs(r["plateau_rel"]) <= 1e-2 and abs(r["c_p_rel"]) <= 2e-2 for r in rows), rows
    # P6, and the reported momentum balance
    assert all(r["energy"] <= 1e-3 and abs(r["momentum_balance"]) <= 1e-12 for r in rows), rows
