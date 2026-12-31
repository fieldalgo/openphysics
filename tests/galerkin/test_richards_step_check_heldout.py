# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The held-out gates of the step-check registration (galerkin.richards ``step_check``): SC1, SC2, SC3, SC5, SC7 and
the effectivity at 6 and 24 steps, on the 92 held-out cases and the six off-generator cases (richards_step_cases).

The run of record (richards_step_heldout, four processes, after the code was frozen) is stored in
richards_step_heldout_records.json. The default test scores the stored records and checks the gate table that the
galerkin Richards page gives; a gate that failed is recorded there as registered, not met, with its numbers, and
the bounds are not changed after the run. The slow tests run 14 representative cases again and compare each with its
stored record (the timings, which depend on the machine, are not compared); CI reruns only those.
"""
import json

import pytest

import richards_step_heldout as heldout
import richards_step_sn1 as sn1
from galerkin import richards

#: the cases CI runs again (each under 3 minutes, about 2.5 minutes in all on the run of record), one or more of
#: each kind: bad runs (held-out 23, 30, 85), bad only on half the steps (16), good runs (5, 61), false alarms (28,
#: 73, 86), refused (24), the effectivity cases (0, 81), the rain table and the evaporation (off-generator 5, 1),
#: and two-soil, column, ponding and seepage. No not-judged case runs in under 3 minutes (held-out 10 takes 8);
#: the default tests ST3 and ST5 cover that rule. All 98: ``python tests/galerkin/richards_step_heldout.py check``.
CI = ({("held-out", k) for k in (0, 5, 16, 23, 24, 28, 30, 61, 73, 81, 85, 86)}
      | {("off-generator", 1), ("off-generator", 5)})


def test_the_stored_run_gives_the_page_table():
    records, half = heldout.stored()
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


def test_the_amendment_on_the_stored_run_sn2():
    records, half = heldout.stored()
    t = heldout.amended_score(records, half, heldout.amended())
    print(json.dumps(t, indent=1))
    # SC1 still holds: every bad quantity (6 and 3 steps) is warned or said not judged; none is missed
    assert (t["bad_warned"], t["bad_not_judged"], t["bad_missed"]) == (11, 0, 0), t
    # SC3: no advice withdrawn (the warning first): the advised reruns are those of the record
    assert t["advice_withdrawn"] == [], t
    # (the 3-step runs, fewer than 4 steps, are not judged unless they warn)
    assert t["changed_runs"] == 73 and t["good_runs_not_judged"] == 37, t
    assert (t["good_quantities_not_judged"], t["good_quantities"]) == (132, 570), t
    # SC2 on the runs and quantities still judged at 6 steps
    assert (t["sc2_good_runs"], t["sc2_false_alarm_runs"], t["sc2_good_quantities"],
            t["sc2_false_alarm_quantities"]) == (39, 8, 212, 15), t
    # every run the first rule warned is still warned
    reports = heldout.amended()
    for half, group in ((False, records), (True, half)):
        for o in group:
            n = reports.get((o["set"], o["case"], half))
            if n is None or o.get("status") != "ok" or n.get("status") == "refused":
                continue
            if o["largest_estimate"] is not None and o["largest_estimate"] > 0.03:
                assert n["largest_estimate"] > 0.03, (o["case"], half)


def test_the_new_runs_sn1_with_the_first_share():
    # the record of SN1, judged with STEP_CHECK_SAME_SHARE 0.05 (since replaced by 0.4): every bad quantity not judged,
    # and so were 90 of 94 good quantities
    data = json.loads(sn1.RECORDS.read_text(encoding="utf-8"))
    assert len(data["scan"]) == 400 and [r["candidate"] for r in data["judged"]] == sn1.kept(data["scan"])
    t = sn1.score(data["judged"])
    print(json.dumps(t, indent=1, default=str))
    assert t["runs"] == 40 and t["silent"] == [] and t["unsettled_above_5_percent_silent"] == [], t
    assert (t["bad_quantities"], t["bad_not_judged"], t["bad_warned"]) == (4, 4, 0), t
    assert (t["good_quantities"], t["good_not_judged"], t["good_warned"]) == (94, 90, 0), t


def test_the_new_runs_sn1c():
    data = json.loads(sn1.RECORDS.read_text(encoding="utf-8"))
    assert len(data["scan_c"]) == 300 and [r["candidate"] for r in data["judged_c"]] == sn1.kept(data["scan_c"])
    at = {share: sn1.score_c(data["judged_c"], share) for share in (0.4, 0.05)}
    print(json.dumps(at, indent=1, default=str))
    for t in at.values():
        assert t["runs"] == 40 and t["silent"] == [], t
        assert (t["bad_quantities"], t["bad_not_judged"], t["bad_in_warned_runs"]) == (2, 1, 1), t
        assert (t["runs_within_1_percent"], t["false_alarms_within_1_percent"]) == (15, 2), t
        assert (t["good_quantities"], t["good_warned"]) == (100, 7), t
    assert at[0.4]["good_not_judged"] == 38 and at[0.05]["good_not_judged"] == 85
    assert [c for c, _q, _e in at[0.4]["unsettled_above_5_percent_silent"]] == [41]
    assert at[0.05]["unsettled_above_5_percent_silent"] == []


def test_the_new_runs_sn1d():
    # the final shape (the warning first, share 0.05, fewer than 4 steps not judged) on 40 new runs
    data = json.loads(sn1.RECORDS.read_text(encoding="utf-8"))
    assert len(data["scan_d"]) == 300 and [r["candidate"] for r in data["judged_d"]] == sn1.kept(data["scan_d"])
    t = sn1.score_c(data["judged_d"], 0.05)
    print(json.dumps(t, indent=1, default=str))
    assert t["runs"] == 40 and t["silent"] == [] and t["unsettled_above_5_percent_silent"] == [], t
    assert (t["bad_quantities"], t["good_quantities"], t["good_not_judged"], t["good_warned"]) == (0, 98, 86, 3), t
    assert (t["runs_within_1_percent"], t["false_alarms_within_1_percent"]) == (6, 1), t


def test_the_final_rule_over_the_stored_new_runs():
    # SN1 and SN1b (raw), SN1c and SN1d recounted under the final rule: none silent; every run the first rule warned
    # with a quantity more than 5 % off still warns
    data = json.loads(sn1.RECORDS.read_text(encoding="utf-8"))
    for key, within in (("judged_ab_raw", (13, 1)), ("judged_c", (15, 2)), ("judged_d", (6, 1))):
        t = sn1.score_c(data[key], richards.STEP_CHECK_SAME_SHARE)
        assert t["silent"] == [], (key, t)
        assert (t["runs_within_1_percent"], t["false_alarms_within_1_percent"]) == within, (key, t)
        for r in data[key]:
            raw = [x["estimate"] for x in r["quantities"].values() if isinstance(x["estimate"], (int, float))]
            if raw and max(raw) > richards.STEP_CHECK_LIMIT and any(x["class"] == "bad" for x in r["quantities"].values()):
                assert sn1.verdicts(r, richards.STEP_CHECK_SAME_SHARE)[1], (key, r["candidate"])


def test_the_new_runs_sn1b_with_the_second_share():
    # the record of SN1b, judged with STEP_CHECK_SAME_SHARE 0.4 and without the warning first (both since replaced)
    data = json.loads(sn1.RECORDS.read_text(encoding="utf-8"))
    assert [r["candidate"] for r in data["judged_b"]] == sn1.kept(data["scan"], skip=40)
    t = sn1.score(data["judged_b"])
    print(json.dumps(t, indent=1, default=str))
    assert t["runs"] == 40 and t["silent"] == [], t
    assert (t["bad_quantities"], t["bad_not_judged"], t["bad_warned"]) == (3, 0, 3), t
    assert (t["good_quantities"], t["good_not_judged"], t["good_warned"]) == (94, 43, 3), t
    # reported apart: a quantity more than 5 % off against a reference that is not settled, silent
    assert [c for c, _q, _e in t["unsettled_above_5_percent_silent"]] == [309], t


#: the SN1c runs with a bad quantity and the one silent at 0.4 against an unsettled reference, rerun in CI against
#: their raw records (which do not depend on STEP_CHECK_SAME_SHARE)
SN1C_CI = (41, 49, 117)
#: of these, the run whose steps are halved at places that rounding decides: with the kernels of a processor with and
#: without AVX-512 its 12 steps take 39 and 38 substeps and its 48 steps 81 and 87, and the heads at some instants
#: differ by up to 0.03 m, whatever the solver's tolerances (1e-8 m or 1e-11 m). The fractions differ by at most 1.4e-5
HALVED_BY_ROUNDING = (117,)


@pytest.mark.slow
@pytest.mark.parametrize("candidate", SN1C_CI)
def test_an_sn1c_run_gives_its_record(candidate):
    data = json.loads(sn1.RECORDS.read_text(encoding="utf-8"))
    want = next(r for r in data["judged_c"] if r["candidate"] == candidate)
    entry = sn1.cases.sn1_candidates(300, sn1.SEED_C)[candidate]
    got = json.loads(json.dumps(sn1.judge_raw(candidate, entry), default=str))
    if candidate not in HALVED_BY_ROUNDING:
        assert heldout.close(got, want), (got, want)
        return
    # the verdicts and the classes to the letter, the fractions to 1e-4 (the limits are 0.01, 0.03 and 0.05)
    assert sn1.verdicts(got, richards.STEP_CHECK_SAME_SHARE) == sn1.verdicts(want, richards.STEP_CHECK_SAME_SHARE)
    assert {k: got[k] for k in ("alike", "steps", "family", "not_judged")} == {
        k: want[k] for k in ("alike", "steps", "family", "not_judged")}
    assert got["quantities"].keys() == want["quantities"].keys()
    for name, w in want["quantities"].items():
        g = got["quantities"][name]
        assert g.keys() == w.keys() and g["class"] == w["class"], (name, g, w)
        for key, value in w.items():
            if isinstance(value, float):
                assert abs(g[key] - value) < 1e-4, (name, key, g[key], value)
            else:
                assert g[key] == value, (name, key, g[key], value)


def _entries():
    return [pytest.param(e, id=f"{e[0]}-{e[1]}-{e[2]}") for e in heldout.all_cases() if (e[0], e[1]) in CI]


@pytest.mark.slow
@pytest.mark.parametrize("entry", _entries())
def test_a_case_gives_its_stored_record(entry):
    differ = heldout.recheck(entry)
    assert not differ, differ
