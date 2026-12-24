# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: the pressure head as the second watched quantity of ``resolution_check`` in steady runs
(registered before the code: the lab study openphysics-simcase-richards2d, two-mesh-head.md).

- TH1: the development cases S1-S7: every mesh whose head is more than 10 % of its range off is warned, none within
  5 % is, and uniform flow (S6) is not judged.
- TH2: the held-out cases H1-H6, verdicts registered before their first run: the same criteria; the hydrostatic
  column (H3) is not judged. H4's reference (8 times finer) has no converged steady state, so its error is not known;
  it is warned (a change of 100 %).
- TH3: a transient run whose inflow is all a given flux says that the amount is fixed by the flux (not judged).

The errors are stored in richards2d_two_mesh_references.json (recomputed by the slow
test_richards2d_two_mesh_references.py).
"""
import copy
import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import richards2d_two_mesh_cases as cases  # noqa: E402

STORED = json.loads((HERE / "richards2d_two_mesh_references.json").read_text())
#: the development meshes run here (S7 at 0.05 and 0.1 m take minutes: their outcomes are in the slow test)
SLOW_DEVELOPMENT = {"S7 0.05", "S7 0.1"}


def report(record_property, key, value):
    record_property(key, value)
    print(f"{key}: {value}")


def verdict(data):
    result = cases.solve(data)
    return (any(d.code == "W-RICHARDS-RESOLUTION" for d in result.doc.diagnostics),
            bool(result.resolution.get("applicable")), result)


def judge(group, built):
    outcomes = {}
    for key, data in built.items():
        warned, judged, result = verdict(data)
        stored = STORED[group][key]
        assert (warned, judged) == (stored["warned"], stored["judged"]), key
        error = stored.get("error")
        if error is not None and error > 0.10:
            assert warned, key                                                    # (a)
        if error is not None and error < 0.05:
            assert not warned, key                                                # (b)
        outcomes[key] = {"warned": warned, "judged": judged, "error": error,
                         "changes": result.resolution.get("changes")}
    return outcomes


def test_th1_the_development_cases(record_property):
    built = {k: v for k, v in cases.development_cases().items() if k not in SLOW_DEVELOPMENT}
    outcomes = judge("development", built)
    assert all(not o["judged"] for k, o in outcomes.items() if k.startswith("S6"))
    report(record_property, "th1", outcomes)


def test_th2_the_held_out_cases(record_property):
    outcomes = judge("held_out", cases.HELD_OUT)
    assert not outcomes["H3"]["judged"]                                           # (c)
    assert "reference_refused" in STORED["held_out"]["H4"] and outcomes["H4"]["warned"]
    report(record_property, "th2", outcomes)


def test_th3_a_transient_flux_run_is_not_judged():
    sys.path.insert(0, str(HERE))
    import test_richards2d_resolution as t
    data = t.column("silt", -5, 10, 4)
    entry = data["physics"]["column"]
    entry.pop("prescribed_pressure_head")
    entry["inward_volumetric_flux"] = {"top": "0.03 m/day"}
    result = cases.solve(data)
    assert result.resolution["applicable"] is False
    assert result.resolution["reason"].startswith("not judged: the infiltrated amount is fixed by the given flux")
    assert "instead, compare the depth of the front on three meshes" in result.resolution["reason"]   # the review
    assert [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-FRONT-NOT-JUDGED"]
