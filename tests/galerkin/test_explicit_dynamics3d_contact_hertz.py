# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with rigid contact: K2, Hertz indentation by a moving rigid sphere (slow).

Split from test_explicit_dynamics3d_contact_ladders.py so that the slow ladders spread over the CI parts. The
assertions follow the same rule: the registered bound where it was met, a labelled diagnostic guard or regression
bound where not.
"""
import pytest

import explicit_contact_cases as cases


# the judged values at h_min = a/3 and a/6 (K2, 6f2012ef); the finest mesh, h_min = a/12, runs by hand in
# studies/explicit_contact3d_unmet.py
JUDGED = {0: dict(force_rel_half=0.2962355404165491, force_rel_full=0.1515453777861422),
          1: dict(force_rel_half=0.20052313083289142, force_rel_full=0.11413944979944546)}


@pytest.mark.slow
def test_k2_hertz_indentation():
    rows = [cases.hertz_indentation(level) for level in (0, 1)]
    for key in ("force_rel_half", "force_rel_full"):
        assert abs(rows[0][key]) > abs(rows[1][key]), (key, rows)
    assert all(r["energy_over_work"] <= 2e-3 for r in rows), rows
    # K2-a is registered, not met (+11.7 %, +10.5 % on the finest mesh). On these two meshes the forces are
    # asserted against their own judged values: regression bounds, not the registered criterion
    for level, row in enumerate(rows):
        for key, value in JUDGED[level].items():
            assert abs(row[key] - value) <= 5e-3, (level, key, row)


# the default contact step cap (omega_c dt <= 0.5), measured after the judgement at h_min = a/3: a separate record,
# not a replacement of the judged values above
DEFAULT_CAP_LEVEL0 = dict(force_rel_half=0.30099, force_rel_full=0.1428)


@pytest.mark.slow
def test_k2_hertz_indentation_with_the_default_contact_step_cap():
    row = cases.hertz_indentation(0, contact_step_limit=0.5)
    assert row["energy_over_work"] <= 2e-3, row
    for key, value in DEFAULT_CAP_LEVEL0.items():
        assert abs(row[key] - value) <= 5e-3, (key, row)
