# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The held-out gates of the step-check registration (galerkin.richards ``step_check``): SC1, SC2, SC3, SC5, SC7 and
the effectivity at 6 and 24 steps, on the 92 held-out cases and the six off-generator cases (richards_step_cases).

The run of record (richards_step_heldout, four processes, after the code was frozen) is stored in
richards_step_heldout_records.json. The default test scores the stored records and checks the gate table that the
galerkin Richards page gives; a gate that failed is recorded there as registered, not met, with its numbers, and
the bounds are not changed after the run. The slow tests run each case again and compare it with its stored record
(the timings, which depend on the machine, are not compared).
"""
import json
from pathlib import Path

import pytest

import richards_step_heldout as heldout

RECORDS = Path(__file__).with_name("richards_step_heldout_records.json")
#: the relative tolerance of a recomputed estimate or error against the stored one (BLAS kernels differ in rounding)
TOLERANCE = 1e-6


def stored():
    data = json.loads(RECORDS.read_text(encoding="utf-8"))
    return data["records"], data["half_steps"]


def _close(a, b):
    if isinstance(a, float) and isinstance(b, float):
        return abs(a - b) <= TOLERANCE * max(abs(a), abs(b)) + 1e-12
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_close(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_close(x, y) for x, y in zip(a, b))
    return a == b


#: the keys of a record that depend on the machine, not on the numbers
TIMED = ("seconds", "seconds_including_references", "cost", "warnings")


def comparable(record):
    return {k: v for k, v in record.items() if k not in TIMED}


def test_the_stored_run_gives_the_page_table():
    records, half = stored()
    assert len([r for r in records if r["set"] == "held-out"]) == 92
    assert len([r for r in records if r["set"] == "off-generator"]) == 6
    table = heldout.score(records, half)
    print(json.dumps(table, indent=1, default=str))
    # SC1: no miss; 5 bad quantities at 6 steps, so the same cases at 3 steps join them (11 in all)
    assert table["SC1"] == {"run_misses": 0, "quantity_misses": 0, "bad_quantities": 5, "bad_runs": 5,
                            "with_half_steps": {"run_misses": 0, "quantity_misses": 0, "bad_quantities": 11,
                                                "bad_runs": 10}}, table["SC1"]
    # SC2: 8 of 47 good runs (17 %, bound 20 %) and 15 of 288 good quantities (5.2 %, bound 5 %): registered, not met
    assert table["SC2"] == {"good_runs": 47, "false_alarm_runs": 8, "good_quantities": 288,
                            "false_alarm_quantities": 15, "good_quantities_below_1_percent": 233,
                            "false_alarms_below_1_percent": 9}, table["SC2"]
    sc3 = table["SC3"]
    assert (sc3["warned"], sc3["judged_runs"], sc3["judged_quantities"], sc3["above_5_percent"], sc3["not_judged"]) \
        == (31, 31, 138, [], {}), sc3
    assert table["SC5"]["runs"] == 83 and round(table["SC5"]["median"], 2) == 2.63 \
        and round(table["SC5"]["largest"], 1) == 22.2, table["SC5"]
    assert [(r["case"], r["status"], r["misses"], r["false_alarms"]) for r in table["SC7"]] == [
        ("air-entry clay", "ok", 0, 0), ("evaporation", "ok", 0, 0), ("falling level", "ok", 0, 0),
        ("unstructured", "ok", 0, 0), ("tilted", "ok", 0, 0), ("rain table", "ok", 0, 2)], table["SC7"]
    eff = table["effectivity"]
    assert (eff["6"]["count"], round(eff["6"]["min"], 2), round(eff["6"]["median"], 2)) == (13, 0.46, 0.82), eff
    assert (eff["24"]["count"], round(eff["24"]["min"], 2), round(eff["24"]["median"], 2)) == (4, 0.75, 0.94), eff
    assert len(table["not_judged_runs"]) == 9, table["not_judged_runs"]
    assert heldout.passes(table) == {"SC1": True, "SC2": False, "SC3": True, "SC5": True, "SC7": True}


def _entries():
    return [pytest.param(e, id=f"{e[0]}-{e[1]}-{e[2]}") for e in heldout.all_cases()]


@pytest.mark.slow
@pytest.mark.parametrize("entry", _entries())
def test_a_case_gives_its_stored_record(entry):
    records, half = stored()
    want = next(r for r in records if r["set"] == entry[0] and r["case"] == entry[1])
    got = json.loads(json.dumps(heldout.record(entry), default=str))
    assert _close(comparable(got), comparable(want)), (got, want)
    halves = [r for r in half if r["case"] == entry[1]] if entry[0] == "held-out" else []
    for h in halves:
        n = len(entry[4]["time"]) - 1
        again = json.loads(json.dumps(dict(heldout.record(entry, steps=n // 2), half_steps=True), default=str))
        assert _close(comparable(again), comparable(h)), (again, h)

