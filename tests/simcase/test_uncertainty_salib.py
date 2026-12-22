# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate G11: simcase.uncertainty's Sobol indices and Morris statistics equal SALib 1.6.0's (MIT) on the
same outputs: S_i and S_Ti within 1e-12 absolute, mu, mu* and sigma within 1e-12 relative.

SALib is not a dependency: studies/uncertainty_salib_reference.py ran it once, in a separate
environment (SALib 1.6.0, numpy 2.5.5), on the outputs this test recomputes, and stored its estimates
in uncertainty_salib_reference.json with the SHA-256 of every array it was given. The test recomputes
the same outputs (the studies script's specs), checks the digests and compares. The digests are checked
where the C library is the stored outputs' (Linux x86_64); elsewhere sin, exp and log change the outputs'
last digits, and the 1e-12 comparison of the estimates alone holds.
"""
from __future__ import annotations

import importlib.util
import json
import platform
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = Path(__file__).parent / "uncertainty_salib_reference.json"
SAME_C_LIBRARY = platform.system() == "Linux" and platform.machine() == "x86_64"


def _study():
    spec = importlib.util.spec_from_file_location("uncertainty_salib_reference",
                                                  ROOT / "studies" / "uncertainty_salib_reference.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_g11_sobol_indices_and_morris_equal_salib_on_the_same_outputs():
    ours = _study().export()
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    assert ref["salib"] == "1.6.0"
    worst_sobol = 0.0
    for name, reps in ref["sobol"].items():
        case = ours["sobol"][name]
        names = list(case["simcase"])
        for r, rep in enumerate(reps):
            assert case["replicates"][r]["sha256"] == rep["sha256"] or not SAME_C_LIBRARY, (name, r)
            for i, x in enumerate(names):
                worst_sobol = max(worst_sobol, abs(case["simcase"][x]["first"][r] - rep["S1"][i]),
                                  abs(case["simcase"][x]["total"][r] - rep["ST"][i]))
    m = ours["morris"]
    assert m["sha256"] == ref["morris"]["sha256"] or not SAME_C_LIBRARY
    worst_morris = 0.0
    for i, (x, v) in enumerate(m["simcase"].items()):
        for key in ("mu", "mu_star", "sigma"):
            z = ref["morris"][key][i]
            worst_morris = max(worst_morris, abs(v[key] - z) / abs(z) if v[key] != z else 0.0)
    print(f"G11: largest Sobol difference {worst_sobol:.3g} (absolute), Morris {worst_morris:.3g} (relative)")
    assert worst_sobol <= 1e-12
    assert worst_morris <= 1e-12
