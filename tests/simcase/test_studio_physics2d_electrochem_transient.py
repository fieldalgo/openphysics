# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D electrochemistry page: the run in time (registered 2026-12-23, before any code; thresholds fixed then).

The page shows what the engine reports about a transient run's first step, and keeps its rows at every solved time.

- E1: the rows, values and balance at every solved time; the fields at the kept instants (``steps.fields_at``), and at
  a time without fields an empty map that says so. The record estimate and the bound count the fields at the kept
  instants and the rows at every time.
- E2: the first step's reports as value rows of the first solved state: "First time step" (the restart and the first
  attempt's words) and "First step checked against two half steps"; the rounding floor rows per row and per porous
  electrode.
- E3: the warnings at their rows, in the kind's words and at the kind's paths; a warning about the first step also at
  that state.
- E4: the refusals of the first step (E-SOLVE-STOPPED with the engine's reason), at the kind's row, with the next step;
  nothing recorded.
- E5: a late refusal of a transient run does not land on an edited or another document.

Checks: N1 (the route's record against simcase.run on the same document: every number the page shows at every solved
time to six significant digits, the rows that pass through zero against the scale of their own terms, 1e-6; the
fields at the kept instants; ``result_sha256``), N2 (rows at every time with fewer kept instants, under a bound lowered
in process), W, R and the node tests of the shell. The cases are the registration's 1-7; case 3 and its kin are the
step-halving study's accelerating cell (tests/simcase/test_electrochemistry_start_review.py).

Case 5 (the accelerating cell at U = 3.9 V, one 10 s step) is refused with the reason "negative-concentration": found
when this was built, pinned here as the registration asks.
"""
from __future__ import annotations

import copy
import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import test_studio_physics2d_electrochem as E  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.electrochemistry2d import NEXT_STEPS, RESTARTED_HALVES, RESTARTED_NEGATIVE  # noqa: E402
from simcase.studio import physics2d_electrochem as A, physics2d_runs  # noqa: E402
from test_electrochemistry_start_review import accelerating  # noqa: E402

client = E.client          # the module's server
page, route, f32, sha, six, solved_states = E.page, E.route, E.f32, E.sha, E._six, E.solved_states
#: the kind's next step of each stop reason, taken from the kind (not retyped)
NEXT_HALVES, NEXT_NEGATIVE, NEXT_ROUNDING = (NEXT_STEPS[k]
                                             for k in ("step-halving", "negative-concentration", "rounding"))
#: the kind's words of a refused restart, after the first attempt's bracket
SAID_HALVES, SAID_NEGATIVE = (w.split("{first}); ", 1)[1].strip() for w in (RESTARTED_HALVES, RESTARTED_NEGATIVE))


def shipped():
    return E.example("electrochemistry_porous_transient")


def far():
    return E._two_electrodes("3.9 V", "3.6 V", "100 S/m", False)


def stiff():
    return E._two_electrodes("3.9 V", "3.6 V", "1e6 S/m", True)


def a2():
    """The step-halving study's A2 case: the accelerating cell at U - 0.4 V over [0, 0.001, 10 s]: the 1 ms first step
    is not checked, the 10 s second step is (longer than twice the first)."""
    doc = accelerating(0.0, collector=-0.4, total=1.0)
    doc["study"]["time"]["values"] = [0, 0.001, 10.0]
    return doc


def peak_at_first():
    """Review E1 (post hoc): case 3's 5 s first step, then 199 steps of 1 s: 201 instants, more than the 101 whose
    fields the record keeps. c(M) is largest at instant 1 (the first step converged to the anodic state; the steps
    after it return), the instant the evenly spaced choice of 101 left out."""
    doc = accelerating(0.0, collector=-0.4, total=5.0)
    doc["study"]["time"]["values"] = [0.0, 5.0] + [5.0 + k for k in range(1, 200)]
    return doc


def long_run():
    """The shipped transient with 200 study times (0 to 1.99 s): more times than the 101 instants whose fields the
    record keeps."""
    doc = shipped()
    doc["study"]["time"]["values"] = [k * 0.01 for k in range(200)]
    return doc


CASES = {
    "1 shipped": shipped,
    "2 far cell": far,
    "3 accelerating, 5 s": lambda: accelerating(0.0, collector=-0.4, total=5.0),
    "4 accelerating, U - 0.2 V, 1 s": lambda: accelerating(0.0, collector=-0.2, total=1.0),
    "6 stiff solid": stiff,
    "7 long run": long_run,
}
_SOLVED = {}


def solved(client, name):
    """(doc, status, record, simcase.run's result) of a registered case, once per module."""
    if name not in _SOLVED:
        doc = CASES[name]()
        status, record, _ = route(client, doc)
        _SOLVED[name] = (doc, status, record, run(Document.from_dict(doc), verbose=False))
    return _SOLVED[name]


def number(text):
    return float(text.split(" ")[0])


def _entry(result):
    return next(iter(result.doc.si["physics"].values()))


def overpotential_scales(result, k):
    """The largest |φ₁ − φ − U| over each electrode at state k (porous: its region's nodes; boundary: its edges' nodes,
    with the electrode's potential for φ₁)."""
    a, e = result.arrays(), _entry(result)
    phi = np.asarray(a["electric_potential"], dtype=np.float64)
    phi = phi[k] if phi.ndim == 2 else phi
    out = {}
    names = list(result.mesh.region_names)
    tris, reg = np.asarray(a["triangles"]), np.asarray(a["triangle_regions"])
    for region, pe in (e.get("porous_electrodes") or {}).items():
        phi1 = np.asarray(a["electrode_potential"], dtype=np.float64)
        phi1 = phi1[k] if phi1.ndim == 2 else phi1
        nodes = np.unique(tris[reg == names.index(region)].ravel())
        u = float(pe["reaction"].get("equilibrium_potential") or 0.0)
        out[region] = float(np.max(np.abs(phi1[nodes] - phi[nodes] - u)))
    for tag, el in (e.get("electrodes") or {}).items():
        nodes = np.unique(np.asarray(result.mesh.boundary_edges[tag]).ravel())
        u = float(el.get("equilibrium_potential") or 0.0)
        out[tag] = float(np.max(np.abs(float(el["electrode_potential"]) - phi[nodes] - u)))
    return out


#: the rows judged against the scale of their own terms (registration, added at approval, point 1), by column key or
#: value label
BY_SCALE_COLUMNS = ("current", "total", "overpotential", "rate_")
BY_SCALE_VALUES = ("Relative charge balance", "Relative balance of ", "Faradaic current per depth of ",
                   "Largest overpotential of ", "Minimum concentration of ")


def agree(got, want, scale=None):
    """N1's rule for one number of the record against the summary's: to six significant digits, or, for a row that
    can pass through zero (``scale`` given), within 1e-6 of the scale of its own terms."""
    if scale is None:
        return six(got) == six(want)
    return abs(got - want) <= 1e-6 * scale


def check_n1(doc, status, record, result):
    """N1 at every solved time: every number of the record that the page shows agrees with the summary's (``agree``),
    and the page shows the record's number (six significant digits; the balance line three, the shell's rule).
    Returns the rows judged by scale ({kind: count})."""
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(result.arrays().items())}
    s, a = result.summary(), result.arrays()
    states = solved_states(s)
    transient = "steps" in s
    shown = page({"action": "every", "record": record})
    assert len(shown) == len(states)
    rows = record["steps"]["boundary_rows"] if transient else [record["boundary"]["rows"]]
    values = record["steps"]["values"] if transient else [record["values"]]
    balances = record["steps"]["balance"] if transient else [record["balance"]]
    species = s.get("species") or []
    by_scale = {}

    def judged(kind):
        by_scale[kind] = by_scale.get(kind, 0) + 1

    for k, state in enumerate(states):
        got = shown[k]
        if state is None:
            assert got["balance"] == "" and got["values"][0] == ["State", A.INITIAL_NOTE]
            continue
        currents = [v["value"] for v in state["inward_current_per_depth"].values()]
        i_scale = max(abs(v) for v in currents)
        eta = overpotential_scales(result, k if transient else 0)
        head = got["boundary"]["head"]
        columns = record["boundary"]["columns"]
        for r, cells in zip(rows[k], got["boundary"]["rows"]):
            assert cells[0] == r["name"]
            for col, text in zip(columns, cells[1:]):
                key = col["key"]
                if key == "condition":
                    assert text == r["condition"]
                    continue
                want = {"current": (state["inward_current_per_depth"].get(r["name"]) or {}).get("value"),
                        "total": ((state.get("inward_current") or {}).get(r["name"]) or {}).get("value"),
                        "overpotential": ((state.get("maximum_overpotential") or {}).get(r["name"]) or {}).get("value")}.get(key)
                if key.startswith("rate_"):
                    sp = key[len("rate_"):]
                    want = ((state.get("inward_species_rate_per_depth") or {}).get(r["name"], {}).get(sp) or {}).get("value")
                if want is None:
                    assert r[key] is None, (k, r["name"], key)
                    assert text == "—"
                    continue
                scale = {"current": i_scale, "total": i_scale * (result.depth or 1.0), "overpotential": eta.get(r["name"])}.get(key)
                if key.startswith("rate_"):
                    sp = key[len("rate_"):]
                    scale = max(abs(v[sp]["value"]) for v in state["inward_species_rate_per_depth"].values())
                judged(f"boundary {key.split('_')[0]}")
                assert scale is not None, (key, r["name"])
                assert agree(r[key], want, scale), (k, r["name"], key, r[key], want, scale)
                assert text == six(r[key]), (k, r["name"], key, text)
        b, line = balances[k], got["balance"]
        assert b["what"] == "charge" and b["unit"] == "A/m"
        judged("balance sum")
        judged("balance ratio")
        assert agree(b["sum"], float(sum(currents)), i_scale), (b, currents)
        assert agree(b["ratio"], state["relative_charge_balance"]["value"], 1.0), b   # |ΣI| / max|I|: terms of at most 1
        assert line == f"inward currents sum to {six(b['sum'], 3)} A/m; relative charge balance {six(b['ratio'], 3)}", line
        shown_values = dict(got["values"])
        want_values = {label: value for label, value, _u in A._values(
            state, s, _entry(result), species, f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles",
            first=k == 1 and transient)}
        assert [label for label, _v, _u in values[k]] == list(want_values), k
        for label, value, unit in values[k]:
            text = shown_values[label]
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                assert text == str(value) and value == want_values[label]
                continue
            if label.startswith(BY_SCALE_VALUES):
                if label == "Relative charge balance" or label.startswith("Relative balance of "):
                    scale = 1.0
                elif label.startswith("Faradaic current per depth of "):
                    scale = max([i_scale] + [abs(v["value"]) for v in state["faradaic_current_per_depth"].values()])
                elif label.startswith("Largest overpotential of "):
                    scale = eta[label[len("Largest overpotential of "):]]
                else:
                    sp = label[len("Minimum concentration of "):]
                    scale = max(abs(state["minimum_concentration"][sp]["value"]),
                                abs(state["maximum_concentration"][sp]["value"]))
                judged(label.split(" of ")[0])
                assert agree(value, want_values[label], scale), (k, label, value, scale)
            else:
                assert agree(value, want_values[label]), (k, label, value)
            assert text == (f"{six(value)} {unit}" if unit else six(value)), (k, label, text, value)
    if transient:                       # the fields at the kept instants are the arrays in float32
        kept = record["steps"].get("fields_at", list(range(len(states))))
        for f in record["fields"]:
            key = f["name"]
            data = (np.asarray(a["concentration"])[:, species.index(key.split("_", 1)[1]), :] if key.startswith("concentration_")
                    else np.array(a[key], dtype=np.float64))
            data = np.where(np.isfinite(data), data, 0.0)
            assert len(record["steps"]["fields"][key]) == len(kept)
            for j, k in enumerate(kept):
                assert np.array_equal(f32(record["steps"]["fields"][key][j]), data[k].astype(np.float32)), (key, k)
        h = record["history"]
        for series in h["series"]:
            assert series["values"] == [st["inward_current_per_depth"][series["name"]]["value"] for st in s["steps"]]
    return by_scale


# --------------------------------------------------------------------------- N1, E1, E2

@pytest.mark.parametrize("name", list(CASES))
def test_n1_the_record_is_simcase_runs_at_every_solved_time(client, name):
    doc, status, record, result = solved(client, name)
    check_n1(doc, status, record, result)
    assert page({"action": "check", "record": record}) == {"ok": True}


def test_e1_a_run_whose_fields_fit_at_every_time_has_no_fields_at(client):
    _doc, _status, record, result = solved(client, "1 shipped")
    states = len(result.arrays()["time"])
    assert "fields_at" not in record["steps"] and record["time"]["values"] == [float(t) for t in result.arrays()["time"]]
    assert all(len(v) == states for v in record["steps"]["fields"].values())
    assert page({"action": "tables", "record": record, "instant": 2})["kept"] == ""


def test_n2_the_long_run_keeps_rows_at_every_time_and_fields_at_101(client):
    """Case 7: 200 times, the fields at 101 evenly spaced instants; every time has its rows, values and balance (N1
    above), and a time without fields says so and draws nothing."""
    _doc, _status, record, result = solved(client, "7 long run")
    kept = record["steps"]["fields_at"]
    assert kept == A.kept_of(200, 101) and len(record["time"]["values"]) == 200
    assert len(kept) == 101 and kept[:2] == [0, 1] and kept[-1] == 199    # the start, the first solved and the last
    assert len(record["steps"]["boundary_rows"]) == len(record["steps"]["values"]) == len(record["steps"]["balance"]) == 200
    dropped = next(k for k in range(200) if k not in kept)
    _check_dropped(record, dropped, 101, 200)
    size = len(physics2d_runs.text_of(record))
    m, e = result.mesh, _entry(result)
    estimate = A.record_bytes(len(m.nodes), len(m.triangles), A.field_count(e), 200, len(A.tagged(e)), len(kept))
    assert size <= estimate <= 1.6 * size, (size, estimate)


def _check_dropped(record, dropped, n, m):
    every = page({"action": "every", "record": record})
    assert [k for k, x in enumerate(every) if not x["absent"]] == record["steps"]["fields_at"]
    assert every[dropped]["note"] == "the fields of this instant were not kept"
    got = page({"action": "tables", "record": record, "instant": dropped})
    assert got["kept"] == f"fields kept at {n} of {m} instants; the rows and values have every instant"
    assert got["values"][0][0] != "State" and len(got["boundary"]["rows"]) == len(record["boundary"]["rows"])
    assert got["balance"].startswith("inward currents sum to ")
    painted = page({"action": "paint", "record": record, "instant": dropped, "field": "electric_potential",
                    "width": 16, "height": 8})
    assert all(v is None for v in painted["sample"])              # an empty map
    probe = page({"action": "probe", "record": record, "instant": dropped, "field": "electric_potential",
                  "points": [[0.0005, 0.0001]]})
    assert probe[0].startswith("the fields of this instant were not kept ("), probe


def test_n2_fields_kept_at_fewer_instants_under_a_lowered_bound(client, monkeypatch):
    """N2 with the bound lowered in process (as on the acoustics page): the shipped run (5 times) recorded under a
    bound that holds its fields at 3 of them keeps its rows, values and balance at every time, equal to the summary's;
    the record fits its estimate."""
    _doc, _status, _record, result = solved(client, "1 shipped")
    m, e = result.mesh, _entry(result)
    args = (len(m.nodes), len(m.triangles), A.field_count(e), 5, len(A.tagged(e)))
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", A.record_bytes(*args, 3))
    rec = {"result": physics2d_runs.RECORD, "run": "p2d-test", "adapter": A.ID, "kind": "electrochemistry.tertiary2d",
           "document": shipped(), "seconds": 0.0, **A.record(result), "result_sha256": A.digests(result)}
    assert rec["steps"]["fields_at"] == [0, 1, 4] and len(rec["steps"]["fields"]["electric_potential"]) == 3
    assert len(physics2d_runs.text_of(rec)) <= A.record_bytes(*args, 3)
    assert page({"action": "check", "record": rec}) == {"ok": True}
    check_n1(shipped(), {"status": "done"}, rec, result)
    _check_dropped(rec, 2, 3, 5)
    monkeypatch.setattr(physics2d_runs, "RECORD_BYTES", A.record_bytes(*args, 1) - 1)
    doc = Document.from_dict(shipped())
    doc.validate()
    refusal = A.bound(doc, A.mesh(doc))
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "study.time" and "one instant's fields" in refusal["detail"]


def test_e1_the_first_solved_instant_is_kept_and_the_range_over_the_kept_instants_reaches_its_peak():
    """Review E1 (post hoc): 201 instants, 101 kept. c(M) is largest at instant 1, which the evenly spaced choice
    (every second instant) left out, so the colour range over the kept instants stopped short of it. The record keeps
    instants 0, 1 and 200 now, the range reaches the largest value of the run, and its line says "over the 101 kept
    instants". Built from simcase.run's result, as the lowered-bound test is (the route gives the same record: N1)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = run(Document.from_dict(peak_at_first()), verbose=False)
    rec = {"result": physics2d_runs.RECORD, "run": "p2d-test", "adapter": A.ID, "kind": "electrochemistry.tertiary2d",
           "document": peak_at_first(), "seconds": 0.0, **A.record(result), "result_sha256": A.digests(result)}
    kept = rec["steps"]["fields_at"]
    assert len(rec["time"]["values"]) == 201 and len(kept) == 101 and kept[:2] == [0, 1] and kept[-1] == 200
    c = np.asarray(result.arrays()["concentration"])[:, result.summary()["species"].index("M"), :].astype(np.float32)
    peaks = c.max(axis=1)
    assert int(np.argmax(peaks)) == 1                                   # the run's largest c(M) is at instant 1
    old = [round(i * 200 / 100) for i in range(101)]                    # the choice before: every second instant
    assert 1 not in old and float(peaks[old].max()) < float(peaks[1])
    bars = {b["name"]: b for b in page({"action": "tables", "record": rec, "instant": 200})["bars"]}
    m = bars["concentration_M"]
    assert m["max"] == float(peaks[1]) and m["min"] == float(c[kept].min())
    assert m["rangeNote"] == f"Colour range over the 101 kept instants: {six(m['min'])} to {six(m['max'])} mol/m³"
    # c(M)'s peak differs from the old range's top in the seventh digit; P's least value and φ's largest, both at
    # instant 1 too, are far off it (measured: P -0.008404 against -0.005210 mol/m³, φ 7.68 against 0.311 mV)
    p = np.asarray(result.arrays()["concentration"])[:, result.summary()["species"].index("P"), :].astype(np.float32)
    assert int(np.argmin(p.min(axis=1))) == 1 and bars["concentration_P"]["min"] == float(p[1].min())
    assert float(p[old].min()) - float(p[1].min()) > 0.3 * abs(float(p[1].min()))    # the old range missed 38% of it
    phi = np.asarray(result.arrays()["electric_potential"], dtype=np.float64)[1:].astype(np.float32)
    assert bars["electric_potential"]["max"] == float(phi.max()) == float(phi[0].max())


def _values_at(record, k):
    return dict(page({"action": "every", "record": record})[k]["values"])


def test_e2_the_far_cell_shows_its_restart_with_the_first_attempt_and_its_halving_at_t1(client):
    _doc, _status, record, result = solved(client, "2 far cell")
    s = result.summary()
    assert s["first_step_restarted"] is True and s["first_step_halved"] is True
    assert s["first_attempt"] == "Factor is exactly singular"
    every = page({"action": "every", "record": record})
    first = dict(every[1]["values"])
    assert first["First time step"] == A.RESTARTED_NOTE + "; the first attempt: Factor is exactly singular"
    assert first["First step checked against two half steps"] == "yes"
    assert s["halved_steps"] == [1] and first[A.JUDGED_ROW] == "step 1 (to t = 0.25 s)"
    for k in (2, 3):
        later = dict(every[k]["values"])
        assert "First time step" not in later and "First step checked against two half steps" not in later


def test_e2_the_shipped_run_shows_no_restart_and_no_halving(client):
    _doc, _status, record, result = solved(client, "1 shipped")
    s = result.summary()
    assert s["first_step_restarted"] is False and s["first_step_halved"] is False
    first = _values_at(record, 1)
    assert "First time step" not in first and first["First step checked against two half steps"] == "no"
    assert first[A.JUDGED_ROW] == "none" and s["halved_steps"] == []


def test_e2_the_rounding_floor_rows_per_row_and_per_porous_electrode(client):
    _doc, _status, record, result = solved(client, "6 stiff solid")
    s = result.summary()
    labels = [label for label, _v, _u in record["values"] if label.startswith("Rounding floor over scale")]
    assert labels == [f"Rounding floor over scale, {A.excess_label(k)}" for k in s["rounding_floor_excess"]]
    assert labels == ["Rounding floor over scale, electrolyte current rows",
                      "Rounding floor over scale, solid (electrode) current rows",
                      "Rounding floor over scale, solid (electrode) current rows of electrode",
                      "Rounding floor over scale, solid (electrode) current rows of left_electrode"]


def test_e2_a_summary_without_the_first_step_keys_shows_the_page_as_before():
    state = E.TOY_STATE
    plain = A._values(state, {"distribution": "secondary"}, {"porous_electrodes": {}}, [], "9 nodes", first=True)
    assert [r[0] for r in plain] == ["Distribution", "Mesh", "Newton iterations", "Final relative residual",
                                     "Relative charge balance"]
    rows = A._values(state, {"distribution": "secondary", "first_step_restarted": True, "first_attempt": "",
                             "first_step_halved": False}, {"porous_electrodes": {}}, [], "9 nodes", first=True)
    assert rows[len(plain):] == [["First time step", A.RESTARTED_NOTE, None],
                                 ["First step checked against two half steps", "no", None],
                                 [A.RULE_ROW, A.JUDGING_RULE, None]]
    listed = A._values(state, {"distribution": "secondary", "first_step_halved": True, "halved_steps": [1, 3],
                               "steps": [{"time": {"value": t, "unit": "s"}} for t in (0.5, 1.0, 3.0)]},
                       {"porous_electrodes": {}}, [], "9 nodes", first=True)
    assert listed[len(plain):] == [["First step checked against two half steps", "yes", None],
                                   [A.JUDGED_ROW, "step 1 (to t = 0.5 s), step 3 (to t = 3 s)", None],
                                   [A.RULE_ROW, A.JUDGING_RULE, None]]


def test_e2_the_judging_rule_is_the_engines():
    """The rule beside the first step's rows names the engine's two constants as they are (HALVING_FALL = 0.5: "half";
    HALVING_GROWTH = 2: "twice")."""
    import galerkin.electrochemistry as ec
    assert (ec.HALVING_FALL, ec.HALVING_GROWTH) == (0.5, 2.0)
    assert "more than half of its largest initial value" in A.JUDGING_RULE
    assert "longer than twice the reference step" in A.JUDGING_RULE and "exactly twice is not checked" in A.JUDGING_RULE
    assert A.JUDGING_RULE.endswith("a step with more than one solution among them is not detected")


def test_e2_the_page_lists_the_checked_steps_a2(client):
    """A2 through the route: the summary's halved_steps is [2], and t1's values list step 2 (to t = 10 s) beside the
    first step's rows; the first step itself was not checked."""
    status, record, _ = route(client, a2())
    assert status["status"] == "done", status
    first = _values_at(record, 1)
    assert first["First step checked against two half steps"] == "no"
    assert first[A.JUDGED_ROW] == "step 2 (to t = 10 s)" and first[A.RULE_ROW] == A.JUDGING_RULE
    assert A.JUDGED_ROW not in _values_at(record, 2)


# --------------------------------------------------------------------------- W, E3

def _warning(record, code):
    (w,) = [w for w in record["warnings"] if w["code"] == code]
    return w


def _row(doc, path):
    return page({"action": "paths", "doc": doc, "paths": [path]})[0]


def test_w_the_restart_note_at_the_physics_entry_and_at_its_state(client):
    doc, _status, record, _result = solved(client, "2 far cell")
    w = _warning(record, "I-FIRST-STEP-RESTARTED")
    assert w["path"] == "physics.cell" and w["instant"] == 1 and _row(doc, w["path"]) == "type"
    every = page({"action": "every", "record": record})
    assert [x["code"] for x in every[1]["here"]] == ["I-FIRST-STEP-RESTARTED"]
    assert all(not every[k]["here"] for k in (0, 2, 3))                 # listed at its state only, and in the run's
    assert "I-FIRST-STEP-RESTARTED" in [x["code"] for x in page({"action": "tables", "record": record, "instant": 3})["warnings"]]


def test_w_the_halves_disagree_at_the_porous_electrode(client):
    doc, _status, record, result = solved(client, "3 accelerating, 5 s")
    w = _warning(record, "W-STEP-HALVES-DISAGREE")
    assert w["path"] == "physics.cell.porous_electrodes.electrode" and w["instant"] == 1
    assert _row(doc, w["path"]) == "porous_electrode.electrode"
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-STEP-HALVES-DISAGREE"]
    assert w["message"] == found.message                               # the kind's words, as simcase.run gives them
    assert "W-STEP-HALVES-DISAGREE" in [x["code"] for x in page({"action": "every", "record": record})[1]["here"]]


def test_w_the_halves_of_a_boundary_electrode_at_the_entry():
    """The kind gives a boundary electrode's disagreement at the physics entry (no document of the registered cases
    reaches it: a toy path through the page)."""
    doc = E.example("electrochemistry_secondary_cell")
    assert _row(doc, "physics.cell") == "type"


def test_w_a_negative_concentration_with_the_step_advice_at_its_species(client):
    doc, _status, record, _result = solved(client, "4 accelerating, U - 0.2 V, 1 s")
    w = _warning(record, "W-NEGATIVE-CONCENTRATION")
    assert w["path"] == "physics.cell.species.P" and _row(doc, w["path"]) == "species.P"
    assert w["message"].endswith("; or the time step may have several solutions: take smaller steps")
    assert "instant" not in w


def test_w_the_rounding_warning_at_its_electrode_not_refused(client):
    doc, status, record, _result = solved(client, "6 stiff solid")
    assert status["status"] == "done"
    w = _warning(record, "W-ROUNDING-RESOLUTION")
    assert w["path"] == "physics.cell.porous_electrodes.electrode" and _row(doc, w["path"]) == "porous_electrode.electrode"


# --------------------------------------------------------------------------- R, E4, E5

def _refused(client, doc, reason_words, next_step, monkeypatch=None, stop=None):
    if stop:
        monkeypatch.setitem(physics2d_runs.ADAPTERS, "electrochem2d", "studio_physics2d_electrochem_inject")
        monkeypatch.setenv("OPENPHYSICS_TEST_EC_STOP", stop)
    status, record, _ = route(client, doc)
    assert status["status"] == "failed" and record is None, status
    error = status["error"]
    assert error["code"] == "E-SOLVE-STOPPED" and error["path"] == "physics.cell", error
    assert reason_words in error["detail"] and error["detail"].endswith(next_step), error["detail"]
    shown = page({"action": "refused", "doc": doc, "error": error})
    assert shown["selection"] == "type" and shown["records"] == 0, shown            # the kind's row: the entry
    assert shown["refusal"]["detail"] == error["detail"] and shown["refusal"]["detail"].endswith(next_step)
    assert shown["status"] == error["detail"]
    return error


def test_r_a_restarted_step_its_halves_do_not_reproduce_is_refused(client):
    """Case 3: the accelerating cell at U - 0.4 V, one 10 s step: "step-halving"."""
    _refused(client, accelerating(0.0, collector=-0.4, total=10.0), SAID_HALVES, NEXT_HALVES)


def test_r_case_5_is_refused_for_its_negative_concentration(client):
    """Case 5: the accelerating cell at U = 3.9 V, one 10 s step. Pinned: the reason is "negative-concentration" (the
    restart reaches P at -3.844 mol/m^3 before the halving check is asked)."""
    error = _refused(client, accelerating(3.9), SAID_NEGATIVE, NEXT_NEGATIVE)
    assert "the restarted first step reached a negative concentration of P (-3.844 mol/m^3)" in error["detail"]
    assert "half steps" not in error["detail"]


def test_r_the_rounding_stop_injected_at_the_solve(client, monkeypatch):
    """No document reaches the rounding stop of a driven transient cell; the kind's test injects the engine's stop at
    the solve, and so does this one (in the run's child process)."""
    _refused(client, shipped(), "the rounding floor of 'electrode''s current rows is 1.5e+10", NEXT_ROUNDING,
             monkeypatch, "rounding")


def test_r_a_plain_stop_from_both_starts(client, monkeypatch):
    """The far cell with Newton limited to one iteration (the kind's T3 limit, injected in the child): it stops from
    the initial state and again from the zero-overpotential start."""
    error = _refused(client, far(), "and again from the zero-overpotential start", "approach the wanted value over "
                     "several runs", monkeypatch, "both-starts")
    assert "The first step stopped from the initial state (each porous solid at 0 V: Factor is exactly singular)" in error["detail"]


@pytest.fixture(scope="module")
def halving_refusal(client):
    _status, _record, _ = route(client, accelerating(0.0, collector=-0.4, total=10.0))
    return _status["error"]


def test_e5_a_transient_refusal_after_an_edit_does_not_land(halving_refusal):
    doc = accelerating(0.0, collector=-0.4, total=10.0)
    got = page({"action": "late_refusal", "doc": doc, "row": "porous_electrode.electrode",
                "values": {"Exchange current density": "2 A/m^2"}, "path": halving_refusal["path"],
                "detail": halving_refusal["detail"], "code": halving_refusal["code"]})
    assert got["refusal"] is None and got["selectionKept"], got
    assert not any(text.endswith(" ⚠") for _key, _label, text in got["rows"]), got["rows"]
    assert got["status"].startswith("The run of this document before your last edit was refused: "), got
    assert got["ran"] == 2 and got["records"] == 1, got


def test_e5_a_transient_refusal_after_another_document_opened_does_not_land(halving_refusal):
    got = page({"action": "late_open", "doc": accelerating(0.0, collector=-0.4, total=10.0), "other": shipped(),
                "error": halving_refusal})
    assert got["refusal"] is None and got["selectionKept"] and got["records"] == 0, got
    assert got["document"] == shipped()["name"]
    assert got["status"] == "A run of an earlier document finished; its result was not kept.", got
