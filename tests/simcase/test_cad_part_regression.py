# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G1 of the CAD stage 5a acceptance corpus (cad_part_cases.json): the stage 3 and stage 4 acceptance
stays green on the version 7 path.

The case's steps are run by test_cad_part_runner.run_case, as every other case of the corpus; it has
its own file only so that the test shards can place it apart from that runner. It runs the 44 stage 4
cases and the stage 3 corpus's runners again (about 400 s on one machine), which the shard balancer
weighs per file.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import test_cad_part_runner as R  # noqa: E402
from test_cad_part_runner import native  # noqa: E402,F401  (the fixture: worker, mesher, Node)

WIRED = [c["id"] for c in R.CORPUS["cases"] if c["status"] == "wired"
         and c.get("runner", "").startswith(f"pytest:tests/simcase/{Path(__file__).name}::")]


@pytest.mark.parametrize("case_id", WIRED)
def test_case(native, case_id):
    assert R.CASES[case_id]["runner"] == f"pytest:tests/simcase/{Path(__file__).name}::test_case[{case_id}]"
    R.run_case(case_id)


def test_this_file_runs_g1_alone():
    assert WIRED == ["G1"]
