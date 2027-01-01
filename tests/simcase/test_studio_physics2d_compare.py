# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two runs compared on Studio's 2D pages (workspace-physics2d-compare.mjs): one component for every 2D adapter.

Registered before the implementation (K1-K5 here; K6 is the browser script, K7 the time):
- K1 itself: a run against itself gives differences that are exactly zero, in the rows, the boundary table and the
  difference field; its value rows given in another order still pair by label (zero again).
- K2 difference field: on the flow past a post (P2 velocity, P1 pressure) and conjugate heat (P0 heat flux), at the
  nodes (every value of the field's array: vertices, edge midpoints, triangles) the difference equals this test's
  own b - a of the two records' arrays, and at the cut line's sample positions it equals this test's own evaluation
  of b - a with the field's shape functions within 1e-12 of the difference's size.
- K3 an independent reference: Stokes flow past the post with the inlet velocity doubled is linear, so every
  boundary flow rate of b is twice a's (1e-9 relative, the value rows are float64) and the difference field equals
  a's field. Registered at 1e-9 for the field as well; not met: the records keep fields in float32, so b - a of two
  float32 arrays differs from a's float32 array by float32 rounding (checked post hoc at that bound, 2^-23 of
  |a| + |b|). A nonlinear case, Navier-Stokes in the lid-driven cavity with the lid speed doubled: the difference is
  this test's b - a of the two records and is not a's field (it is no scaling).
- K4 other meshes: a finer element size, or the same counts with moved nodes, gives no difference field and says
  why; on a cut line each run's curve is that record's own cut line, byte for byte.
- K5 kinds and rows: runs of two adapters are not compared, with words; a row or boundary in one run only, or with
  other units, has blank cells (never zero); a percent is blank where |a| is below 1e-12 of the largest |value| of
  that quantity in run a (no "1e9 %"); a run out of date is named in the comparison.
- K8 sound fields (written after the cut line of a difference record was seen to read tens of dB): |p|, the
  phase and the level on the cut line of b - a are the difference of the two runs' own cuts; twice the drive gives
  20 log10(2) dB and no phase.
"""
from __future__ import annotations

import copy
import json
import subprocess

import numpy as np
import pytest

from test_studio_physics2d_cutline import Conn, FILES, arrays, c, expected, field_arrays, pr

RUNNER = c.HERE / "studio_compare_runner.mjs"
ROUNDING = 1e-12


def example(adapter, name):
    return copy.deepcopy(next(x["document"] for x in json.loads((c.STATIC / FILES[adapter]).read_text(encoding="utf-8"))
                              if x["name"] == name))


_SOLVED = {}


def solve(adapter, doc):
    key = (adapter, json.dumps(doc, sort_keys=True))
    if key not in _SOLVED:
        conn = Conn()
        pr.child(pr.ADAPTERS[adapter], copy.deepcopy(doc), conn)
        kind, body = conn.messages[-1]
        assert kind == "done", body
        _SOLVED[key] = {**body["record"], "adapter": adapter, "document": doc}
    return _SOLVED[key]


def compare(records, *pairs):
    done = subprocess.run([c.node_exe(), str(RUNNER), c.STATIC.as_uri() + "/"],
                          input=json.dumps({"records": records, "pairs": list(pairs)}), capture_output=True, text=True,
                          encoding="utf-8")
    assert done.returncode == 0, done.stdout + done.stderr
    out = json.loads(done.stdout)
    for o in out:
        assert "error" not in o, o
    return out


def post(inlet="1 mm/s", size=None):
    doc = example("flow2d", "flow_channel_post")
    doc["physics"][next(iter(doc["physics"]))]["prescribed_velocity"]["left"][0] = inlet
    if size:
        doc["mesh"]["element_size"] = size
    return solve("flow2d", doc)


def chip(source="1e7 W/m^3"):
    doc = example("conjugate2d", "conjugate_chip_channel")
    doc["physics"]["cooling"]["heat_source_density"]["chip"] = source
    return solve("conjugate2d", doc)


def lid(speed="0.1 m/s"):
    doc = example("flow2d", "flow_lid_cavity")
    doc["physics"][next(iter(doc["physics"]))]["prescribed_velocity"]["top"][0] = speed
    return solve("flow2d", doc)


def own_difference(ra, rb):
    """This test's b - a of the two records' arrays (float64 from their float32), field by field."""
    fa, fb = field_arrays(ra), field_arrays(rb)
    return {k: (fa[k][0], fb[k][1] - fa[k][1], fa[k][2], fa[k][3]) for k in fa if k in fb}


def check_samples(ra, diff, cut):
    """K2 at the samples: each value of the difference record's cut line is this test's shape-function value of b - a."""
    xy, tri, edge_of = arrays(ra)
    sizes = {k: np.max(np.abs(v)) if v.size else 0.0 for k, (_o, v, _c, _k) in diff.items()}
    checked = 0
    for r in cut["rows"]:
        p = np.array([r["x"], r["y"]])
        for name, value in r["values"].items():
            want = expected(diff, name, r["triangle"], p, xy, tri, edge_of)
            assert abs(value - want) <= 1e-12 * max(sizes[name], np.finfo(float).tiny), (name, value, want)
            checked += 1
    return checked


def all_cells(comparison):
    """Every difference of the comparison: the value rows' and the boundary cells'."""
    out = list(comparison["values"])
    for r in (comparison["boundaries"] or {"rows": []})["rows"]:
        out.extend(r["cells"].values())
    return out


LINE = [[0.0, 0.0013], [0.02, 0.0031]]
CHIP_LINE = [[0.0075, 0.0], [0.0075, 0.003]]


def test_k1_a_run_against_itself_is_zero_everywhere():
    a = post()
    shuffled = copy.deepcopy(a)
    shuffled["values"] = list(reversed(shuffled["values"]))
    one, two = compare([a, copy.deepcopy(a), shuffled], {"a": 0, "b": 1, "cut": LINE}, {"a": 0, "b": 2})
    for o in (one, two):
        cmp_ = o["comparison"]
        assert cmp_["ok"] and cmp_["mesh"]["same"]
        cells = all_cells(cmp_)
        numbers = [d for d in cells if isinstance(d["a"], (int, float)) and not isinstance(d["a"], bool)]
        assert numbers and all(d["diff"] == 0 for d in numbers), cells
        assert all(d["a"] == d["b"] and d["diff"] is None for d in cells if isinstance(d["a"], str))
        assert all(d["percent"] in (0, None) for d in cells)
        assert all(r.get("note") in (None, "") for r in cmp_["values"])
    assert all(np.all(np.asarray(f["values"]) == 0) for f in one["arrays"]["fields"].values())
    assert np.all(np.asarray(one["arrays"]["vector"]) == 0)
    assert one["diffCut"]["rows"] and all(v == 0 for r in one["diffCut"]["rows"] for v in r["values"].values())


@pytest.mark.parametrize("case", ["flow", "conjugate"])
def test_k2_difference_field_at_the_nodes_and_at_the_samples(case):
    if case == "flow":
        ra, rb, line = post(), post("2 mm/s"), LINE
    else:
        ra, rb, line = chip(), chip("2e7 W/m^3"), CHIP_LINE
    (o,) = compare([ra, rb], {"a": 0, "b": 1, "cut": line})
    assert o["comparison"]["mesh"]["same"]
    mine = own_difference(ra, rb)
    got = o["arrays"]["fields"]
    assert set(got) == {k for k in mine if ":" not in k}
    for name, f in got.items():
        assert np.array_equal(np.asarray(f["values"]), mine[name][1]), name     # every value: at the nodes
        assert f["title"].startswith("Δ ")
    vector = next((k for k in mine if k.endswith(":x")), None)
    if vector:
        assert np.array_equal(np.asarray(o["arrays"]["vector"]), mine[vector][1])
    orders = {f["order"] for f in o["diffCut"]["fields"]}
    assert ("p2" in orders) if case == "flow" else ("p0" in orders)
    assert check_samples(ra, mine, o["diffCut"]) > 500


def test_k3_linear_stokes_doubles_and_its_difference_is_the_first_run():
    ra, rb = post(), post("2 mm/s")
    (o,) = compare([ra, rb], {"a": 0, "b": 1})
    rows = o["comparison"]["boundaries"]["rows"]
    rate = next(c_ for c_ in o["comparison"]["boundaries"]["columns"] if "flow" in c_["title"].lower())
    big = max(abs(r["cells"][rate["key"]]["a"]) for r in rows)
    for r in rows:
        d = r["cells"][rate["key"]]
        assert abs(d["b"] - 2 * d["a"]) <= 1e-9 * big, (r["name"], d)
        assert abs(d["diff"] - d["a"]) <= 1e-9 * big, (r["name"], d)
    fa = field_arrays(ra)
    for name, f in o["arrays"]["fields"].items():
        a = fa[name][1]
        b = field_arrays(rb)[name][1]
        # registered at 1e-9, not met (float32 records); post hoc: within float32 rounding of |a| + |b|
        assert np.all(np.abs(np.asarray(f["values"]) - a) <= 2.0 ** -23 * (np.abs(a) + np.abs(b)) + 1e-30), name


def test_k3_nonlinear_navier_stokes_difference_comes_from_the_two_records():
    ra, rb = lid(), lid("0.2 m/s")
    (o,) = compare([ra, rb], {"a": 0, "b": 1})
    mine = own_difference(ra, rb)
    v = np.asarray(o["arrays"]["vector"])
    assert np.array_equal(v, mine[next(k for k in mine if k.endswith(":x"))][1])
    a = field_arrays(ra)[next(k for k in mine if k.endswith(":x"))][1]
    # not a scaling of run a: the lid at twice the speed changes the flow's shape
    assert np.max(np.abs(v - a)) > 1e-2 * np.max(np.abs(a))


def test_k4_other_meshes_give_no_difference_field_and_each_runs_own_cut():
    ra, rc = post(), post(size="0.4 mm")
    moved = copy.deepcopy(ra)
    xy = arrays(ra)[0].copy()
    xy[len(xy) // 2] += 1e-6
    import base64
    moved["mesh"]["nodes"] = base64.b64encode(xy.astype("<f8").tobytes()).decode("ascii")
    finer, shifted = compare([ra, rc, moved], {"a": 0, "b": 1, "cut": LINE}, {"a": 0, "b": 2, "cut": LINE})
    for o, words in ((finer, "nodes"), (shifted, "positions")):
        cmp_ = o["comparison"]
        assert cmp_["ok"] and not cmp_["mesh"]["same"] and words in cmp_["mesh"]["why"], cmp_["mesh"]
        assert o["arrays"] is None and "diffCut" not in o
        assert json.dumps(o["pair"]["a"], sort_keys=True) == json.dumps(o["own"][0], sort_keys=True)
        assert json.dumps(o["pair"]["b"], sort_keys=True) == json.dumps(o["own"][1], sort_keys=True)
    assert finer["pair"]["a"]["rows"] != finer["pair"]["b"]["rows"]


def test_k5_kinds_rows_in_one_run_units_percent_and_out_of_date():
    ra, rb, other = post(), post("2 mm/s"), chip()
    edited = copy.deepcopy(rb)
    label, value, unit = edited["values"][0][:3]
    edited["values"][0] = [label, value, "other unit"]
    edited["values"].append(["Only in b", 1.5, "m"])
    dropped = edited["boundary"]["rows"].pop()
    kinds, rows = compare([ra, other, edited], {"a": 0, "b": 1, "names": ["Run 1", "Run 2"]},
                          {"a": 0, "b": 2, "names": ["Run 1", "Run 3"], "stale": [True, False]})
    assert not kinds["comparison"]["ok"] and "Run 1" in kinds["comparison"]["reason"] \
        and "different kinds" in kinds["comparison"]["reason"]
    cmp_ = rows["comparison"]
    by = {r["label"]: r for r in cmp_["values"]}
    assert by[label]["note"] == "units" and by[label]["diff"] is None and by[label]["percent"] is None
    assert by["Only in b"]["note"] == "only_b" and by["Only in b"]["a"] is None and by["Only in b"]["diff"] is None
    i = list(by).index("Only in b")
    assert rows["cells"][i][0] == "" and rows["cells"][i][2] == "" and rows["cells"][i][3] == ""
    gone = next(r for r in cmp_["boundaries"]["rows"] if r["name"] == dropped["name"])
    assert gone["note"] == "only_a" and all(d["b"] is None and d["diff"] is None for d in gone["cells"].values())
    # the percent: blank where |a| is below the rounding level of its quantity, and never huge
    for r in cmp_["boundaries"]["rows"]:
        for key, d in r["cells"].items():
            col = [abs(x["cells"][key]["a"]) for x in cmp_["boundaries"]["rows"] if x["cells"][key]["a"] is not None]
            if d["a"] is not None and abs(d["a"]) < ROUNDING * max(col):
                assert d["percent"] is None, (r["name"], key, d)
            if d["percent"] is not None:
                assert abs(d["percent"]) < 1e6, (r["name"], key, d)
    walls = [r for r in cmp_["boundaries"]["rows"] if r["name"] in ("top", "bottom", "outer")]
    assert walls and any(d["percent"] is None for r in walls for d in r["cells"].values())
    assert cmp_["stale"] == ["Run 1"]


def duct(impedance=None, drive=None):
    """The shipped lined duct (a complex acoustic pressure over frequency), its far end or its drive changed."""
    doc = example("acoustics2d", "porous_lined_duct")
    entry = doc["physics"][next(iter(doc["physics"]))]
    doc["mesh"]["element_size"] = "10 mm"
    if impedance:
        entry["specific_acoustic_impedance"]["right"] = impedance
    if drive:
        entry["prescribed_acoustic_pressure"]["left"] = drive
    return solve("acoustics2d", doc)


@pytest.mark.parametrize("instant", [0, 3])
def test_k8_the_cut_of_a_sound_fields_difference_is_the_difference_of_the_two_cuts(instant):
    """|p|, the phase and the level are of one complex pressure: each run's is rebuilt and read, then subtracted. Without
    this rule the cut line rebuilds a pressure from the differences: |p| loses its sign and the level reads tens of dB."""
    ra, rb = duct(), duct("700 Pa s/m")
    x = arrays(ra)[0]
    line = [[float(x[:, 0].min()), 0.4 * float(x[:, 1].max())], [float(x[:, 0].max()), 0.6 * float(x[:, 1].max())]]
    (o,) = compare([ra, rb], {"a": 0, "b": 1, "instant": instant, "cut": line})
    rows = list(zip(o["diffCut"]["rows"], *(one["rows"] for one in o["own"]), strict=True))
    assert len(rows) > 100 and o["comparison"]["fieldsLeft"] == []
    signs, turned = set(), 0
    for d, a, b in rows:
        assert (d["s"], d["triangle"]) == (a["s"], a["triangle"]) == (b["s"], b["triangle"])
        for name in ("acoustic_pressure_magnitude", "sound_pressure_level"):
            assert d["values"][name] == b["values"][name] - a["values"][name], name
        signs.add(np.sign(d["values"]["acoustic_pressure_magnitude"]))
        turn = b["values"]["acoustic_pressure_phase"] - a["values"]["acoustic_pressure_phase"]
        shown = d["values"]["acoustic_pressure_phase"]
        assert -180 < shown <= 180 and abs((shown - turn + 180) % 360 - 180) < 1e-9
        turned += abs(turn) > 180
    assert -1 in signs
    phase = np.asarray(o["arrays"]["fields"]["acoustic_pressure_phase"]["values"])
    assert np.nanmax(np.abs(phase)) <= 180


def test_k8_twice_the_drive_is_six_decibels_and_no_phase_everywhere_on_the_cut():
    """An independent reference: the equations are linear, so b - a is a's own |p|, 20 log10(2) dB and 0 degrees."""
    ra, rb = duct(drive="1 Pa"), duct(drive="2 Pa")
    x = arrays(ra)[0]
    line = [[float(x[:, 0].min()), 0.01], [float(x[:, 0].max()), 0.01]]
    (o,) = compare([ra, rb], {"a": 0, "b": 1, "cut": line})
    for d, a in zip(o["diffCut"]["rows"], o["own"][0]["rows"], strict=True):
        assert d["values"]["sound_pressure_level"] == pytest.approx(20 * np.log10(2), abs=1e-5)
        assert d["values"]["acoustic_pressure_phase"] == pytest.approx(0, abs=1e-4)
        assert d["values"]["acoustic_pressure_magnitude"] == pytest.approx(a["values"]["acoustic_pressure_magnitude"], rel=1e-5)
