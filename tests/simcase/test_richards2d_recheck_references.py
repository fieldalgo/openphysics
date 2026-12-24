# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: the references of the re-check's registered cases (C1-C9, E1-E9), recomputed and compared
with richards2d_recheck_references.json, which AK17 and AK18 read (slow: the fine runs take minutes)."""
import json
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import richards2d_recheck_cases as cases  # noqa: E402

STORED = json.loads((HERE / "richards2d_recheck_references.json").read_text())


def test_the_recheck_references_reproduce():
    """Every stored reference of C1-C10, U1-U6 and E1-E9, recomputed (one test: about 85 to 145 s)."""
    for key in sorted(STORED["hidden"]):
        fresh = cases.hidden_reference(key, cases.hidden_cases()[key])
        stored = STORED["hidden"][key]
        for name, value in fresh.items():
            if isinstance(value, bool):
                assert value == stored[name], (key, name)
            else:
                assert abs(value - stored[name]) <= 1e-9 * max(abs(stored[name]), 1e-12), (key, name, value)
    for key in sorted(STORED.get("saturation", {})):
        fresh = cases.hidden_reference(key, cases.saturation_cases()[key])
        stored = STORED["saturation"][key]
        for name, value in fresh.items():
            assert abs(value - stored[name]) <= 1e-9 * max(abs(stored[name]), 1e-12), (key, name, value)
    for key in sorted(STORED["evaporation"]):
        fresh = cases.evaporation_reference(key)
        stored = STORED["evaporation"][key]
        for name in ("e", "amount_mm", "reference_mm"):
            assert abs(fresh[name] - stored[name]) <= 1e-9 * max(abs(stored[name]), 1e-12), (key, name, fresh[name])
