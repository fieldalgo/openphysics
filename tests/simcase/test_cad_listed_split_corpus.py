# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The listed-split corpus is what its builder writes, and its gates follow from the values it stores."""
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_listed_split_values as V

CORPUS = json.loads((HERE / "cad_listed_split_cases.json").read_text(encoding="utf-8"))


def test_the_file_is_what_the_builder_writes():
    r = subprocess.run([sys.executable, str(HERE / "cad_listed_split_values.py"), "--check"], check=False)
    assert r.returncode == 0


def test_cases_and_steps():
    assert [c["id"] for c in CORPUS["cases"]] == [f"LS{i}" for i in range(1, 10)]
    for c in CORPUS["cases"]:
        # LS1 to LS6 passed on the listed re-split; LS7 to LS9 were registered before the fix of what they add
        want = "registered" if c["id"] in ("LS7", "LS8", "LS9") else "wired"
        assert c["status"] == want and c["expect_text"], c["id"]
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


def _bands(case):
    """{(run label without its state, quantity): (low, high) of each expectation's gate}, per state."""
    out = {}
    for s in case["steps"]:
        if s["op"] != "run":
            continue
        state = "bonded" if s["label"].startswith("bonded-") else "separated"
        run = s["label"].removeprefix("bonded-")
        for key, want in s["expect"].items():
            if "tol" not in want:          # corner_triangle: a fact of the mesh, not a value
                continue
            values = want.get("values", want.get("value"))
            values = values if isinstance(values, list) else [values]
            rel = want["tol"].get("rel", 0.0)
            for i, v in enumerate(values):
                out.setdefault((run, key, i), {})[state] = (v * (1 - rel), v * (1 + rel)) if v > 0 else (0.0, 0.0)
    return out


def test_the_wrapped_pair_gates_and_contrast():
    ref = V.REFERENCE_WRAP
    # each gate is twice the reference's own relative change at the run's order (k 2 to 4, or 1 to 2 at h 4 mm)
    for state, quantity, order, ks, gate in [("separated", "difference_k", 1, (2, 4), 0.033),
                                            ("separated", "difference_k", 1, (1, 2), 0.104),
                                            ("separated", "difference_k", 2, (2, 4), 0.01),
                                            ("separated", "opening_m", 1, (2, 4), 0.641),
                                            ("separated", "opening_m", 2, (2, 4), 0.169),
                                            ("separated", "energy_j", 1, (2, 4), 0.521),
                                            ("separated", "energy_j", 2, (2, 4), 0.124),
                                            ("separated", "frequencies_hz", 1, (2, 4), 0.401),
                                            ("separated", "frequencies_hz", 2, (2, 4), 0.065),
                                            ("bonded", "difference_k", 1, (2, 4), 0.058),
                                            ("bonded", "difference_k", 1, (1, 2), 0.076),
                                            ("bonded", "difference_k", 2, (2, 4), 0.023),
                                            ("bonded", "energy_j", 1, (2, 4), 0.205),
                                            ("bonded", "energy_j", 2, (2, 4), 0.022),
                                            ("bonded", "frequencies_hz", 1, (2, 4), 0.183),
                                            ("bonded", "frequencies_hz", 2, (2, 4), 0.011)]:
        a, b = (np.atleast_1d(ref[state][quantity][order][k]) for k in ks)
        measured = max(2 * float(np.max(np.abs(b - a) / np.abs(b))), 0.01)
        assert gate >= measured > gate - 1e-3, (state, quantity, order, ks)
        assert V.wrap_gate(state, quantity, order, ks) == gate
    # the reference converges at order 2: each quantity within its gate of the finest mesh from k 4 to 6
    for state in ref:
        for quantity, per in ref[state].items():
            a, b = np.atleast_1d(per[2][4]), np.atleast_1d(per[2][6])
            assert np.all(np.abs(a / b - 1) < 0.06), (state, quantity)
    # separated and bonded are told apart: the two states' gates do not overlap for the temperature difference,
    # the opening and the energy at both orders, and for modes 4 and 5 (the pair's) at order 2
    told = set()
    for case in CORPUS["cases"][6:]:
        for (run, key, i), states in _bands(case).items():
            sep, bon = states["separated"], states["bonded"]
            if sep[1] < bon[0] or bon[1] < sep[0]:
                told.add((run, key, i))
    want = {("heat-o1-h4", "mean_difference", 0), ("heat-o1", "mean_difference", 0),
            ("heat-o2", "mean_difference", 0), ("statics-o1", "opening", 0), ("statics-o2", "opening", 0),
            ("statics-o1", "energy_total", 0), ("statics-o2", "energy_total", 0),
            ("modes-o2", "frequencies", 3), ("modes-o2", "frequencies", 4)}
    assert want <= told, want - told
    # every run of the wrapped pair checks that its mesh holds the corner triangle
    for case in CORPUS["cases"][6:]:
        for s in case["steps"]:
            if s["op"] == "run":
                assert s["expect"]["corner_triangle"] == {"bodies": ["body3", "body8"], "third": "body12",
                                                          "axis": 1, "at_mm": 5.0}, s["label"]
