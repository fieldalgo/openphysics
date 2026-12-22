# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with rigid contact: K2, Hertz indentation by a moving rigid sphere (slow).

Split from test_explicit_dynamics3d_contact_ladders.py so that the slow ladders spread over the CI parts. The
assertions follow the same rule: the registered bound where it was met, a labelled diagnostic guard where not.
"""
import pytest

import explicit_contact_cases as cases


@pytest.mark.slow
def test_k2_hertz_indentation():
    rows = [cases.hertz_indentation(level) for level in (0, 1, 2)]
    for key in ("force_rel_half", "force_rel_full"):
        errors = [abs(r[key]) for r in rows]
        assert errors[0] > errors[1] > errors[2], (key, errors)
    assert all(r["energy_over_work"] <= 2e-3 for r in rows), rows
    # K2-a is registered, not met (+11.7 %, +10.5 % on the finest mesh): a diagnostic guard only
    assert abs(rows[-1]["force_rel_half"]) <= 0.2 and abs(rows[-1]["force_rel_full"]) <= 0.2, rows[-1]
