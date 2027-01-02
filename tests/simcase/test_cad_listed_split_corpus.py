# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The listed-split corpus is what its builder writes, and its gates follow from the values it stores."""
import itertools
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_listed_split_values as V

CORPUS = json.loads((HERE / "cad_listed_split_cases.json").read_text(encoding="utf-8"))


def test_the_file_is_what_the_builder_writes():
    r = subprocess.run([sys.executable, str(HERE / "cad_listed_split_values.py"), "--check"], check=False)
    assert r.returncode == 0


def test_cases_and_steps():
    assert [c["id"] for c in CORPUS["cases"]] == ["LS1", "LS2", "LS3", "LS4", "LS5", "LS6"]
    for c in CORPUS["cases"]:
        assert c["status"] == "registered" and c["expect_text"], c["id"]
        labels = [s["label"] for s in c["steps"] if s["op"] == "run"]
        assert len(labels) == len(set(labels)), c["id"]
        for s in c["steps"]:
            assert s["op"] in ("start", "set_material", "set_condition", "set_interface", "run"), s
            if s["op"] == "start":
                assert s["fixture"] in CORPUS["fixtures"]


def test_the_gates_follow_from_the_measured_changes():
    # twice the relative change from h 2.5 to 1.25 mm, rounded up, at least 1 %
    def gate(a, b):
        return max(2 * abs(a - b) / b, 0.01)
    ref = V.REFERENCE_ENERGY
    assert V.MEASURED["reference"][1] >= gate(ref[1][1], ref[1][2]) > V.MEASURED["reference"][1] - 1e-3
    assert V.MEASURED["reference"][2] >= gate(ref[2][1], ref[2][2]) > V.MEASURED["reference"][2] - 1e-3
    # the reference converges: each order's energy rises with refinement, order 2 within 0.8 % at its last step
    for order in (1, 2):
        e = [ref[order][k] for k in sorted(ref[order])]
        assert all(a < b for a, b in itertools.pairwise(e))
    assert abs(ref[2][4] / ref[2][2] - 1) < 0.008
