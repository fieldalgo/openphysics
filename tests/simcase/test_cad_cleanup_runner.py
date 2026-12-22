# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 8 clean-up corpus run through Studio's route on the pinned worker. Only cases the corpus marks
"wired" run here; registered cases are run by hand with cad_cleanup_run.py until the acceptance track wires them."""

import json
import os
from pathlib import Path

import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_cleanup_cases.json").read_text(encoding="utf-8"))
WIRED = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"]


def test_every_case_has_a_runner_function():
    import cad_cleanup_run as R

    assert sorted(R.CASES) == sorted(c["id"] for c in CORPUS["cases"])


@pytest.mark.parametrize("cid", WIRED)
def test_case(cid):
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER")
    if not worker:
        pytest.skip("the pinned CAD worker is required")
    pytest.importorskip("fastapi")
    import cad_cleanup_run as R

    R.configure(worker, studio=True)
    status, _, checks = R.run_case(cid)
    assert status == "pass", [(w, g) for w, ok, g in checks if not ok]
