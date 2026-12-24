# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: the stored references of the two-mesh head's cases, recomputed, and the outcomes of the
development meshes TH1 leaves out for time (slow: the 8 times finer runs take minutes)."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import richards2d_two_mesh_cases as cases  # noqa: E402
from test_richards2d_two_mesh_head import STORED, judge  # noqa: E402


def test_the_two_mesh_references_reproduce():
    """Every stored error, recomputed to 1e-9, and the slow development meshes' outcomes."""
    for group, built in (("development", cases.development_cases()), ("held_out", cases.HELD_OUT)):
        for key, data in built.items():
            stored = STORED[group][key]
            if "reference_refused" in stored:
                continue
            fresh = cases.reference(data)["error"]
            assert abs(fresh - stored["error"]) <= 1e-9 * max(abs(stored["error"]), 1e-12), (key, fresh)
    judge("development", {k: v for k, v in cases.development_cases().items() if k.startswith("S7")})
