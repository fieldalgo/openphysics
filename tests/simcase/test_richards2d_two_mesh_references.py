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

#: uniform flow (S6) and the hydrostatic column (H3): P1 holds their head exactly on every mesh, so the stored error is
#: rounding, which differs between BLAS kernels (S6 on 5 cells: 4.20e-11 on SkylakeX, 3.85e-11 on Haswell)
EXACT = {"S6", "H3"}


def test_the_two_mesh_references_reproduce():
    """Every stored error, recomputed to 1e-9 of itself (EXACT: no error above 1e-9), and the slow development meshes' outcomes."""
    for group, built in (("development", cases.development_cases()), ("held_out", cases.HELD_OUT)):
        for key, data in built.items():
            stored = STORED[group][key]
            if "reference_refused" in stored:
                continue
            fresh = cases.reference(data)["error"]
            if key.split()[0] in EXACT:
                assert max(fresh, stored["error"]) <= 1e-9, (key, fresh)
            else:
                assert abs(fresh - stored["error"]) <= 1e-9 * abs(stored["error"]), (key, fresh)
    judge("development", {k: v for k, v in cases.development_cases().items() if k.startswith("S7")})
