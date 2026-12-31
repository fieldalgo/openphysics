# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The held-out run of the step-check registration (galerkin.richards ``step_check``): records and scoring.

``record`` runs one case: the check at the asked-for steps (SC1, SC2), the same run without the check (SC5), the
advised rerun (SC3), and for the effectivity cases the check at 6 and 24 steps against 384 steps. ``score`` turns the
records into the gate table. ``python tests/galerkin/richards_step_heldout.py <part> <parts> <out.jsonl>`` runs one
part of the cases into a file (``half <part> <parts> <out.jsonl>`` the same cases on half the steps) and
``python tests/galerkin/richards_step_heldout.py score <files>`` prints the table, so the cases can run in parallel
processes. The run of record is stored in richards_step_heldout_records.json; test_richards_step_check_heldout.py
scores it. The amendment after review (the share rule and runs of one or two steps) changes the reports, not the
returned runs; its reports on every case are stored in richards_step_heldout_amended.json and scored by
amended_score (SN2). The slow tests rerun the check on 14 representative cases and compare the reports with the
stored amended ones (CI reruns only those); ``python tests/galerkin/richards_step_heldout.py check [<part> <parts>]``
does so for every case and exits 1 if one differs.

Bounds, as registered: SC1 no miss (a warned run is one whose largest estimate exceeds STEP_CHECK_LIMIT; a miss is a
bad quantity, error above 5 %, on a run that is not warned, or a bad quantity whose own estimate is at most the limit);
SC2 false alarms at most 20 % of good runs and 5 % of good quantities; SC3 every judged quantity of the advised rerun
below 5 %; SC5 the median cost at most 3.5; SC7 the six off-generator cases give estimates or a reason. If the
held-out bad quantities number fewer than 10, SC1 is judged again together with the same cases at half the asked-for
steps; still fewer than 10 is recorded as weak evidence.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

from galerkin import richards
from galerkin.richards import RichardsConvergenceError, solve_richards

import richards_step_cases as cases

LIMIT, BAD, GOOD = richards.STEP_CHECK_LIMIT, 0.05, 0.02
#: the effectivity cases: every ninth held-out case, ten in all
EFFECTIVITY = tuple(range(0, 90, 9))
REFERENCE_STEPS = 384


RECORDS = Path(__file__).with_name("richards_step_heldout_records.json")
#: the relative tolerance of a recomputed estimate or error against the stored one (BLAS kernels differ in rounding)
TOLERANCE = 1e-6
#: the keys of a record that depend on the machine, not on the numbers
TIMED = ("seconds", "seconds_including_references", "cost", "warnings")


def stored():
    """(records, half-steps records) of the run of record."""
    data = json.loads(RECORDS.read_text(encoding="utf-8"))
    return data["records"], data["half_steps"]


def close(a, b):
    if isinstance(a, float) and isinstance(b, float):
        return abs(a - b) <= TOLERANCE * max(abs(a), abs(b)) + 1e-12
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    return a == b


def comparable(record):
    return {k: v for k, v in record.items() if k not in TIMED}


AMENDED = Path(__file__).with_name("richards_step_heldout_amended.json")
#: the report keys stored for the amendment after review
REPORT = ("estimates", "largest_estimate", "advised_steps", "not_judged", "alike", "shares")


def amended():
    """{(set, case, half): report} of the step check under the amendment after review (SN2)."""
    data = json.loads(AMENDED.read_text(encoding="utf-8"))
    return {(r["set"], r["case"], r["half"]): r for r in data["reports"]}


def report(mesh, kw):
    """The step check's report on one case, in the stored form (or refused)."""
    try:
        c = solve_richards(mesh, step_check=True, **kw).step_check
    except RichardsConvergenceError:
        return {"status": "refused"}
    return json.loads(json.dumps({"estimates": dict(c["estimates"]), "largest_estimate": c["largest_estimate"],
                                  "advised_steps": c["advised_steps"], "not_judged": c["not_judged"],
                                  "alike": c["intervals_halved_as_far_by_the_run"],
                                  "shares": dict(c["same_step_shares"])}))


def recheck(entry):
    """[] if the case's step-check reports (asked-for steps, and half of them for a held-out case) equal the stored
    amended ones, else the differing pairs. The returned runs are those of the run of record, whose errors against
    the references are stored; this reruns the check, not the references."""
    stored_reports = amended()
    which, k, _family, mesh, kw = entry
    out = []
    jobs = [(False, kw)]
    if which == "held-out":
        jobs.append((True, dict(kw, time=cases.grid(kw, (len(kw["time"]) - 1) // 2))))
    for half, args in jobs:
        want = stored_reports[(which, k, half)]
        want = {"status": "refused"} if want.get("status") == "refused" else {key: want[key] for key in REPORT}
        got = report(mesh, args)
        if not close(got, want):
            out.append((half, got, want))
    return out


def amended_score(records, half_records, reports):
    """SN2: the stored run scored under the amended reports (the stored errors hold: the returned runs are
    unchanged). A quantity without a verdict because of the share rule is counted apart."""
    lim = richards.STEP_CHECK_LIMIT
    t = {"changed_runs": 0, "bad_warned": 0, "bad_not_judged": 0, "bad_missed": 0, "good_runs_not_judged": 0,
         "good_quantities_not_judged": 0, "good_quantities": 0, "sc2_good_runs": 0, "sc2_false_alarm_runs": 0,
         "sc2_good_quantities": 0, "sc2_false_alarm_quantities": 0, "advice_withdrawn": []}
    for half, group in ((False, records), (True, half_records)):
        for o in group:
            if o["set"] != "held-out" and half:
                continue
            n = reports[(o["set"], o["case"], half)]
            if o.get("status") != "ok" or n.get("status") == "refused" or o.get("not_judged"):
                continue
            before = o["largest_estimate"] is not None and o["largest_estimate"] > lim
            after = n["largest_estimate"] is not None and n["largest_estimate"] > lim
            shared = [q for q, e in n["estimates"].items() if isinstance(e, str) and "own steps" in e]
            t["changed_runs"] += bool(shared or n["not_judged"] != o.get("not_judged") or before != after)
            q = o.get("quantities") or {}
            judged = [v["class"] for v in q.values() if v["class"] in ("good", "bad", "between")]
            good_run = bool(judged) and all(c == "good" for c in judged)
            t["good_runs_not_judged"] += good_run and n["not_judged"] is not None
            if not half and o["set"] == "held-out":
                if o.get("advised_steps") is not None and n["advised_steps"] is None:
                    t["advice_withdrawn"].append(o["case"])
                if good_run and n["not_judged"] is None:
                    t["sc2_good_runs"] += 1
                    t["sc2_false_alarm_runs"] += after
            for name, v in q.items():
                e = n["estimates"].get(name)
                if v["class"] == "bad":
                    key = "bad_not_judged" if isinstance(e, str) else "bad_warned" if after else "bad_missed"
                    t[key] += 1
                elif v["class"] == "good":
                    t["good_quantities"] += 1
                    t["good_quantities_not_judged"] += name in shared
                    if not half and o["set"] == "held-out" and not isinstance(e, str):
                        t["sc2_good_quantities"] += 1
                        t["sc2_false_alarm_quantities"] += e > lim
    return t


def all_cases():
    """(set, index, family, mesh, kw): the held-out set, then the six off-generator cases."""
    out = [("held-out", k, f, m, kw) for k, (f, m, kw) in enumerate(cases.held_out())]
    out += [("off-generator", k, f, m, kw) for k, (f, m, kw) in enumerate(cases.off_generator())]
    return out


def _rows(scored):
    return {k: {"class": c, "error": e, "estimate": est} for k, (c, e, est) in scored.items()}


def _judge(mesh, kw):
    t0 = time.perf_counter()
    checked, scored, used = cases.judged(mesh, kw)
    seconds = time.perf_counter() - t0
    if checked is None:
        return {"status": "refused", "reason": scored["refused"]}, None
    c = checked.step_check
    return {"status": "ok", "reference": used, "largest_estimate": c["largest_estimate"],
            "advised_steps": c["advised_steps"], "not_judged": c["not_judged"], "warnings": list(checked.warnings),
            "quantities": _rows(scored) if isinstance(scored, dict) and "refused" not in scored else {},
            "seconds_including_references": seconds}, checked


def _cost(mesh, kw):
    """Wall time with the check over without, one thread."""
    t0 = time.perf_counter()
    try:
        solve_richards(mesh, **kw)
    except RichardsConvergenceError:
        return None
    off = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solve_richards(mesh, step_check=True, **kw)
    except RichardsConvergenceError:
        return None
    on = time.perf_counter() - t0
    return {"off_seconds": off, "on_seconds": on, "ratio": on / off}


def _against(mesh, kw, steps, ref, admit):
    """The check at `steps`, its returned run against `ref` (instants of the asked-for grid): {quantity: (error,
    estimate)} for quantities above the floor whose reference is admitted."""
    n = len(kw["time"]) - 1
    try:
        r = solve_richards(mesh, step_check=True, **dict(kw, time=cases.grid(kw, steps)))
    except RichardsConvergenceError as exc:
        return {"refused": str(exc)}
    q = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], r)
    out = {}
    for name, v in q.items():
        e = r.step_check["estimates"].get(name)
        if name not in ref or isinstance(e, str) or e is None:
            continue
        R = ref[name]
        change = float(np.max(np.abs(R - R[0])))
        got = np.asarray(v)[::2 * steps // n]
        err = float(np.max(np.abs(got - R))) / change
        admitted = admit is not None and name in admit and float(np.max(np.abs(admit[name] - R))) / change <= 0.01
        out[name] = {"error": err, "estimate": e, "admitted": admitted}
    return out


def record(entry, steps=None):
    """One case's record; `steps` replaces the asked-for steps (the half-steps rerun of the power rule)."""
    which, k, family, mesh, kw = entry
    if steps is not None:
        kw = dict(kw, time=cases.grid(kw, steps))
    rec = {"set": which, "case": k, "family": family, "steps": len(kw["time"]) - 1}
    t0 = time.perf_counter()
    main, checked = _judge(mesh, kw)
    rec.update(main)
    if steps is None and checked is not None:
        rec["cost"] = _cost(mesh, kw)
        n = len(kw["time"]) - 1
        advised = checked.step_check["advised_steps"]
        need_ref = (advised is not None and which == "held-out") or (which == "held-out" and k in EFFECTIVITY)
        ref = cases.series(mesh, kw, REFERENCE_STEPS) if need_ref else None
        admit = cases.series(mesh, kw, REFERENCE_STEPS // 2) if need_ref else None
        if advised is not None and which == "held-out":
            # the advice in steps of the asked-for run, rounded up to a multiple of its steps so the asked-for instants
            # lie on the grid; judged when twice that is at most 384 steps
            rounded = int(np.ceil(advised / n) * n)
            rec["advised_rounded"] = rounded
            if ref is None:
                rec["advised_run"] = "reference refused"
            elif 2 * rounded > REFERENCE_STEPS:
                rec["advised_run"] = "beyond 384 steps"
            else:
                rec["advised_run"] = _against(mesh, kw, rounded, ref, admit)
        if which == "held-out" and k in EFFECTIVITY:
            rec["effectivity"] = ("reference refused" if ref is None else
                                  {str(s): _against(mesh, kw, s, ref, admit) for s in (6, 24)})
    rec["seconds"] = time.perf_counter() - t0
    return rec


def _runs(records):
    """Per run: (warned, bad quantities, good quantities) of the judged runs."""
    out = []
    for r in records:
        if r.get("status") != "ok" or r.get("not_judged"):
            continue
        q = r["quantities"]
        bad = [n for n, v in q.items() if v["class"] == "bad"]
        good = [n for n, v in q.items() if v["class"] == "good"]
        warned = r["largest_estimate"] is not None and r["largest_estimate"] > LIMIT
        out.append((r, warned, bad, good))
    return out


def misses(records):
    """(run misses, quantity misses, bad quantities, bad runs)."""
    run_miss = qty_miss = bad_q = bad_runs = 0
    for r, warned, bad, _good in _runs(records):
        bad_q += len(bad)
        if bad:
            bad_runs += 1
            run_miss += not warned
        qty_miss += sum(1 for n in bad if not r["quantities"][n]["estimate"] > LIMIT)
    return run_miss, qty_miss, bad_q, bad_runs


def score(records, half=()):
    """The gate table, from the held-out and off-generator records and the half-steps records (power rule)."""
    held = [r for r in records if r["set"] == "held-out"]
    off = [r for r in records if r["set"] == "off-generator"]
    t = {}
    run_miss, qty_miss, bad_q, bad_runs = misses(held)
    t["SC1"] = {"run_misses": run_miss, "quantity_misses": qty_miss, "bad_quantities": bad_q, "bad_runs": bad_runs}
    if bad_q < 10:
        if half:
            hm = misses(half)
            t["SC1"]["with_half_steps"] = {"run_misses": run_miss + hm[0], "quantity_misses": qty_miss + hm[1],
                                           "bad_quantities": bad_q + hm[2], "bad_runs": bad_runs + hm[3]}
            if bad_q + hm[2] < 10:
                t["SC1"]["evidence"] = "weak"
        else:
            t["SC1"]["half_steps_needed"] = True
    good_runs = alarm_runs = good_q = alarm_q = alarm_q_below_1 = good_q_below_1 = 0
    for r, warned, bad, good in _runs(held):
        if good and not bad and all(v["class"] in ("good", "no verdict") for v in r["quantities"].values()):
            good_runs += 1
            alarm_runs += warned
        for n in good:
            v = r["quantities"][n]
            good_q += 1
            alarm_q += v["estimate"] > LIMIT
            if v["error"] < 0.01:
                good_q_below_1 += 1
                alarm_q_below_1 += v["estimate"] > LIMIT
    t["SC2"] = {"good_runs": good_runs, "false_alarm_runs": alarm_runs, "good_quantities": good_q,
                "false_alarm_quantities": alarm_q, "good_quantities_below_1_percent": good_q_below_1,
                "false_alarms_below_1_percent": alarm_q_below_1}
    sc3 = {"warned": 0, "judged_runs": 0, "judged_quantities": 0, "above_5_percent": [], "not_judged": {}}
    for r in held:
        if "advised_run" not in r:
            continue
        sc3["warned"] += 1
        a = r["advised_run"]
        if isinstance(a, str) or "refused" in a:
            sc3["not_judged"][f"{r['family']} {r['case']}"] = a if isinstance(a, str) else a["refused"]
            continue
        judged = {n: v for n, v in a.items() if v["admitted"]}
        sc3["judged_runs"] += bool(judged)
        sc3["judged_quantities"] += len(judged)
        sc3["above_5_percent"] += [(r["case"], n, v["error"]) for n, v in judged.items() if v["error"] >= BAD]
    t["SC3"] = sc3
    ratios = sorted(r["cost"]["ratio"] for r in held if r.get("cost"))
    t["SC5"] = {"runs": len(ratios), "median": float(np.median(ratios)) if ratios else None,
                "largest": ratios[-1] if ratios else None}
    t["SC7"] = [{"case": r["family"], "status": r.get("status"), "largest_estimate": r.get("largest_estimate"),
                 "not_judged": r.get("not_judged"), "reason": r.get("reason"),
                 "misses": sum(1 for v in r.get("quantities", {}).values()
                               if v["class"] == "bad" and not v["estimate"] > LIMIT),
                 "false_alarms": sum(1 for v in r.get("quantities", {}).values()
                                     if v["class"] == "good" and v["estimate"] > LIMIT),
                 "quantities": r.get("quantities")} for r in off]
    eff = {"6": [], "24": []}
    for r in held:
        e = r.get("effectivity")
        if not isinstance(e, dict):
            continue
        for s in ("6", "24"):
            for v in e[s].values() if isinstance(e[s], dict) and "refused" not in e[s] else ():
                if v["admitted"] and v["error"] > 0.005:
                    eff[s].append(v["estimate"] / v["error"])
    t["effectivity"] = {s: ({"count": len(v), "min": min(v), "p10": float(np.percentile(v, 10)),
                             "median": float(np.median(v)), "max": max(v)} if v else {"count": 0})
                        for s, v in eff.items()}
    t["not_judged_runs"] = [(r["family"], r["case"], r.get("not_judged") or r.get("reason")) for r in held
                            if r.get("status") != "ok" or r.get("not_judged")]
    return t


def passes(t):
    """{gate: bool} by the registered bounds."""
    sc1 = t["SC1"].get("with_half_steps", t["SC1"])
    sc2 = t["SC2"]
    return {"SC1": sc1["run_misses"] == 0 and sc1["quantity_misses"] == 0,
            "SC2": sc2["false_alarm_runs"] <= 0.20 * sc2["good_runs"]
            and sc2["false_alarm_quantities"] <= 0.05 * sc2["good_quantities"],
            "SC3": not t["SC3"]["above_5_percent"],
            "SC5": t["SC5"]["median"] is not None and t["SC5"]["median"] <= 3.5,
            "SC7": all(r["status"] == "refused" and r["reason"] or r["largest_estimate"] is not None
                       or r["not_judged"] for r in t["SC7"])}


def _main(argv):
    if argv[0] == "score":
        records = [json.loads(line) for path in argv[1:] for line in open(path, encoding="utf-8")]
        half = [r for r in records if r.get("half_steps")]
        t = score([r for r in records if not r.get("half_steps")], half)
        print(json.dumps(t, indent=1, default=str))
        print(json.dumps(passes(t)))
        return
    if argv[0] == "check":
        # every case (or one part of them) again against its stored record: the run CI leaves out
        part, parts = (int(argv[1]), int(argv[2])) if len(argv) > 2 else (0, 1)
        wrong = 0
        for i, entry in enumerate(all_cases()):
            if i % parts == part:
                differ = recheck(entry)
                wrong += bool(differ)
                print(entry[0], entry[1], entry[2], "differs" if differ else "as stored", flush=True)
        sys.exit(1 if wrong else 0)
    if argv[0] == "half":
        part, parts, path = int(argv[1]), int(argv[2]), argv[3]
        with open(path, "w", encoding="utf-8") as f:
            for i, entry in enumerate(e for e in all_cases() if e[0] == "held-out"):
                if i % parts == part:
                    n = len(entry[4]["time"]) - 1
                    f.write(json.dumps(dict(record(entry, steps=n // 2), half_steps=True), default=str) + "\n")
                    f.flush()
        return
    part, parts, path = int(argv[0]), int(argv[1]), argv[2]
    with open(path, "w", encoding="utf-8") as f:
        for i, entry in enumerate(all_cases()):
            if i % parts == part:
                f.write(json.dumps(record(entry), default=str) + "\n")
                f.flush()


if __name__ == "__main__":
    _main(sys.argv[1:])
