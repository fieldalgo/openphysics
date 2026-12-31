# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate SN1 of the step check's amendment after review (registered before the code): on new runs in which the run at
the asked-for steps halved some, not all, intervals as far as the check, no quantity more than 5 % off is left with
neither the warning nor "not judged".

The candidates are richards_step_cases.sn1_candidates (seed 20261233), taken in order; the first 40 whose run has
0 < intervals_halved_as_far_by_the_run < n are judged. A quantity's error is that of the returned (halved) run against
16 times the asked-for steps, admitted by 8 times at a fifth of the class limit, for every quantity, judged or not.

    python tests/galerkin/richards_step_sn1.py scan <part> <parts> <out.jsonl>    # which candidates are partial
    python tests/galerkin/richards_step_sn1.py judge <part> <parts> <scan files...> --out <out.jsonl>
    python tests/galerkin/richards_step_sn1.py score <judge files...>
"""
import json
import sys
from pathlib import Path

import numpy as np

from galerkin import richards
from galerkin.richards import RichardsConvergenceError, solve_richards

import richards_step_cases as cases

KEEP, BAD, GOOD = 40, 0.05, 0.02
RECORDS = Path(__file__).with_name("richards_step_sn1_records.json")


def scan(k, entry):
    family, mesh, kw = entry
    try:
        r = solve_richards(mesh, step_check=True, **kw)
    except RichardsConvergenceError as exc:
        return {"candidate": k, "family": family, "status": "refused", "reason": str(exc)}
    c = r.step_check
    return {"candidate": k, "family": family, "status": "ok", "steps": c["steps_asked"],
            "alike": c["intervals_halved_as_far_by_the_run"], "not_judged": c["not_judged"]}


def kept(scans, skip=0):
    """The first KEEP candidates, in order, after the first `skip`, whose run halved some, not all, intervals as far as
    the check (SN1: skip 0, with S = 0.05; SN1b: skip 40, with S = 0.4, on runs not judged before)."""
    partial = sorted(s["candidate"] for s in scans
                     if s["status"] == "ok" and s["alike"] is not None and 0 < s["alike"] < s["steps"])
    return partial[skip:skip + KEEP]


def judge(k, entry):
    family, mesh, kw = entry
    n = len(kw["time"]) - 1
    r = solve_richards(mesh, step_check=True, **kw)
    c = r.step_check
    q = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], r)
    r16, r8 = cases.series(mesh, kw, 16 * n), cases.series(mesh, kw, 8 * n)
    rows = {}
    for name, v in q.items():
        e = c["estimates"].get(name)
        if r16 is None or r8 is None or name not in r16:
            rows[name] = {"class": "no reference", "error": None, "estimate": e}
            continue
        R = r16[name]
        change = float(np.max(np.abs(R - R[0])))
        if change == 0.0:
            rows[name] = {"class": "no change", "error": None, "estimate": e}
            continue
        err = float(np.max(np.abs(np.asarray(v)[0::2] - R))) / change
        settle = float(np.max(np.abs(r8[name] - R))) / change
        cls = "bad" if err > BAD else "good" if err < GOOD else "between"
        if cls != "between" and settle > (0.01 if cls == "bad" else 0.004):
            cls = "no verdict"
        rows[name] = {"class": cls, "error": err, "settle": settle, "estimate": e,
                      "share": c["same_step_shares"].get(name)}
    return {"candidate": k, "family": family, "steps": n, "alike": c["intervals_halved_as_far_by_the_run"],
            "largest_estimate": c["largest_estimate"], "not_judged": c["not_judged"], "quantities": rows}


def silent(rec):
    """Quantities more than 5 % off (settled reference) with neither the warning nor "not judged"."""
    warned = rec["largest_estimate"] is not None and rec["largest_estimate"] > richards.STEP_CHECK_LIMIT
    return [name for name, v in rec["quantities"].items()
            if v["class"] == "bad" and not isinstance(v["estimate"], str) and not warned]


def score(records):
    t = {"runs": len(records), "bad_quantities": 0, "silent": [], "bad_warned": 0, "bad_not_judged": 0,
         "good_quantities": 0, "good_not_judged": 0, "good_warned": 0, "unsettled_above_5_percent_silent": []}
    for r in records:
        warned = r["largest_estimate"] is not None and r["largest_estimate"] > richards.STEP_CHECK_LIMIT
        for name, v in r["quantities"].items():
            unjudged = isinstance(v["estimate"], str) or v["estimate"] is None
            if v["class"] == "bad":
                t["bad_quantities"] += 1
                t["bad_not_judged"] += unjudged
                t["bad_warned"] += (not unjudged) and warned
            elif v["class"] == "good":
                t["good_quantities"] += 1
                t["good_not_judged"] += unjudged
                t["good_warned"] += (not unjudged) and v["estimate"] > richards.STEP_CHECK_LIMIT
            elif v["error"] is not None and v["error"] > BAD and not unjudged and not warned:
                t["unsettled_above_5_percent_silent"].append((r["candidate"], name, v["error"]))
        t["silent"] += [(r["candidate"], name, r["quantities"][name]["error"]) for name in silent(r)]
    return t


def _main(argv):
    if argv[0] == "scan":
        part, parts, path = int(argv[1]), int(argv[2]), argv[3]
        first, last = (int(argv[4]), int(argv[5])) if len(argv) > 5 else (0, 300)
        with open(path, "w", encoding="utf-8") as f:
            for k, entry in enumerate(cases.sn1_candidates(last)):
                if k >= first and k % parts == part:
                    f.write(json.dumps(scan(k, entry)) + "\n")
                    f.flush()
    elif argv[0] == "judge":
        part, parts = int(argv[1]), int(argv[2])
        i = argv.index("--out")
        skip = int(argv[argv.index("--skip") + 1]) if "--skip" in argv else 0
        files = [a for a in argv[3:i] if a != "--skip" and not a.isdigit()]
        scans = [json.loads(line) for p in files for line in open(p, encoding="utf-8")]
        count = max(s["candidate"] for s in scans) + 1
        assert len(scans) == count, (len(scans), count)
        chosen = kept(scans, skip)
        assert len(chosen) == KEEP, len(chosen)
        entries = cases.sn1_candidates(count)
        with open(argv[i + 1], "w", encoding="utf-8") as f:
            for j, k in enumerate(chosen):
                if j % parts == part:
                    f.write(json.dumps(judge(k, entries[k]), default=str) + "\n")
                    f.flush()
    elif argv[0] == "score":
        records = [json.loads(line) for p in argv[1:] for line in open(p, encoding="utf-8")]
        print(json.dumps(score(records), indent=1, default=str))




# SN1c (the second amendment after review, registered before its code): the warning first, and STEP_CHECK_SAME_SHARE
# chosen between 0.4 and 0.05 by a rule fixed beforehand, on new runs (seed 20261234). Each run is judged once with the
# share and step-count rules switched off, so that its raw estimates and shares give the verdicts at either value.
SEED_C = 20261234


def judge_raw(k, entry):
    """judge() with every quantity above its floor estimated (the share and step-count rules off)."""
    saved = richards.STEP_CHECK_SAME_SHARE, richards.STEP_CHECK_MIN_STEPS
    richards.STEP_CHECK_SAME_SHARE, richards.STEP_CHECK_MIN_STEPS = float("inf"), 0
    try:
        return judge(k, entry)
    finally:
        richards.STEP_CHECK_SAME_SHARE, richards.STEP_CHECK_MIN_STEPS = saved


def verdicts(rec, share):
    """{quantity: "warned" | "not judged" | "judged"} and whether the run warns, under the warning-first rule at
    `share`, from a judge_raw record."""
    lim = richards.STEP_CHECK_LIMIT
    raw = {q: v["estimate"] for q, v in rec["quantities"].items()}
    out = {}
    for q, e in raw.items():
        if isinstance(e, str) or e is None:
            out[q] = "not judged"
        elif e > lim:
            out[q] = "warned"
        elif rec["quantities"][q]["share"] > share or rec["steps"] < richards.STEP_CHECK_MIN_STEPS:
            out[q] = "not judged"
        else:
            out[q] = "judged"
    return out, any(v == "warned" for v in out.values())


def score_c(records, share):
    t = {"share": share, "runs": len(records), "bad_quantities": 0, "silent": [], "bad_not_judged": 0,
         "bad_in_warned_runs": 0, "good_quantities": 0, "good_not_judged": 0, "good_warned": 0,
         "unsettled_above_5_percent_silent": [], "runs_within_1_percent": 0, "false_alarms_within_1_percent": 0}
    for r in records:
        v, warned = verdicts(r, share)
        rows = r["quantities"]
        errs = [x["error"] for x in rows.values() if x["error"] is not None and x["class"] != "no verdict"]
        if errs and max(errs) < 0.01:
            t["runs_within_1_percent"] += 1
            t["false_alarms_within_1_percent"] += warned
        for q, x in rows.items():
            if x["class"] == "bad":
                t["bad_quantities"] += 1
                if v[q] == "not judged":
                    t["bad_not_judged"] += 1
                elif warned:
                    t["bad_in_warned_runs"] += 1
                else:
                    t["silent"].append((r["candidate"], q, x["error"]))
            elif x["class"] == "good":
                t["good_quantities"] += 1
                t["good_not_judged"] += v[q] == "not judged"
                t["good_warned"] += v[q] == "warned"
            elif (x["error"] is not None and x["error"] > BAD and v[q] != "not judged" and not warned):
                t["unsettled_above_5_percent_silent"].append((r["candidate"], q, x["error"]))
    return t


#: SN1d, the last shape's 40 new runs (the warning first, STEP_CHECK_SAME_SHARE 0.05, fewer than 4 steps not judged)
SEED_D = 20261235


def _main_c(argv, seed=SEED_C):
    if argv[0] == "scan":
        part, parts, path = int(argv[1]), int(argv[2]), argv[3]
        with open(path, "w", encoding="utf-8") as f:
            for k, entry in enumerate(cases.sn1_candidates(300, seed)):
                if k % parts == part:
                    f.write(json.dumps(scan(k, entry)) + "\n")
                    f.flush()
    elif argv[0] == "judge":
        part, parts = int(argv[1]), int(argv[2])
        i = argv.index("--out")
        scans = [json.loads(line) for p in argv[3:i] for line in open(p, encoding="utf-8")]
        assert len(scans) == 300, len(scans)
        chosen = kept(scans)
        assert len(chosen) == KEEP, len(chosen)
        entries = cases.sn1_candidates(300, seed)
        with open(argv[i + 1], "w", encoding="utf-8") as f:
            for j, k in enumerate(chosen):
                if j % parts == part:
                    f.write(json.dumps(judge_raw(k, entries[k]), default=str) + "\n")
                    f.flush()
    elif argv[0] == "score":
        records = [json.loads(line) for p in argv[1:] for line in open(p, encoding="utf-8")]
        for share in (0.4, 0.05):
            print(json.dumps(score_c(records, share), default=str))


if __name__ == "__main__":
    if sys.argv[1] == "c":
        _main_c(sys.argv[2:])
    elif sys.argv[1] == "d":
        _main_c(sys.argv[2:], SEED_D)
    else:
        _main(sys.argv[1:])
