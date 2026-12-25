# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-step check of the phase-change kinds (``simcase.phase_time_check``): the reading (H5) and its parts.

- The summary's ``time_step_check`` gives its fields, and a warned run names the advised steps.
- ``time_step_check: false`` gives no second solve and ``I-TIME-STEP-CHECK-OFF``.
- Each no-verdict reason gives ``I-TIME-STEP-NO-VERDICT`` with that reason: one step, nothing changed phase in either
  solve, a largest change below 1 % of the melting regions, a changed region fewer than 25 cells deep.
- ``accept`` in the physics entry acknowledges ``W-TIME-STEP``: ``run --strict`` exits 0 with it and 3 without.
- The joined and split time grids, the held end value of a split step, and which lists need split steps.
- Nothing changed is read from both solves, not from the run alone.

The calibration and held-out cases of the check are run outside the test suite; their tables are in the check's
page (docs/packages/simcase/thermal_phase_change3d.md, "The time-step check").
"""
from __future__ import annotations

import copy
import json

import numpy as np
import pytest

from simcase import Document, run
from simcase import phase_time_check as ptc

K3 = {"solid": {"thermal_conductivity": "0.1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"},
      "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"},
      "volumetric_latent_heat": "1e7 J/m^3", "melting_temperature": "273.15 K"}
FIELDS = {"method", "split_reason", "steps", "second_steps", "largest_changed_volume", "estimate", "estimate_time", "depth_in_cells",
          "limit", "verdict", "reason", "advised_steps", "table", "cost", "seconds", "limits"}


def strip(n=256, steps=4, t_end=1500.0, wall=288.15, start=263.15, mushy=True, **extra):
    """A 0.1 m x 2 mm strip of the K3 material, melted from the left (case 10 of the check's cases)."""
    pc = copy.deepcopy(K3)
    if mushy:
        del pc["melting_temperature"]
        pc["solidus_temperature"], pc["liquidus_temperature"] = "272.15 K", "274.15 K"
    times = [t_end * k / steps for k in range(steps + 1)]
    return {"openphysics": "0.3", "name": "strip",
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 0.002}},
            "materials": {"pcm": {"source": "made up for the test (not a material)", "phase_change": pc}},
            "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": f"{start} K",
                               "prescribed_temperature": {"left": {"unit": "K",
                                                                   "values": [start] + [wall] * steps}}, **extra}},
            "mesh": {"subdivision_count": [n, 1]},
            "study": {"type": "transient", "time": {"unit": "s", "values": times}},
            "results": {"save_fields": False, "plots": False}}


def uneven(**extra):
    """The strip with 21 equal steps to 150 s and one to 1500 s (amendment 1, A6): the joined pair of the last two
    steps would be almost the long step, so every step is split."""
    data = strip(**extra)
    times = [150.0 * k / 21 for k in range(22)] + [1500.0]
    data["study"]["time"]["values"] = times
    wall = data["physics"]["pc"]["prescribed_temperature"]["left"]["values"]
    data["physics"]["pc"]["prescribed_temperature"]["left"]["values"] = [wall[0]] + [wall[-1]] * (len(times) - 1)
    return data


def molten_early():
    """A 0.02 m strip with a 300 K wall, molten through before its first compared time (times 0, 2000, 4000, 40000
    and 76000 s, joined in pairs): its estimate is small, but too little of the change is compared to call it a pass
    (A2)."""
    data = strip(mushy=False)
    data["geometry"]["domain"]["xmax"] = 0.02
    times = [0.0, 2000.0, 4000.0, 40000.0, 76000.0]
    data["study"]["time"]["values"] = times
    data["physics"]["pc"]["prescribed_temperature"]["left"]["values"] = [263.15] + [300.0] * 4
    return data


def test_a2_a_large_estimate_warns_however_few_times_are_compared():
    # four uniform steps compare three times, one of them inside 5-95 % of M: the estimate above 2 % still warns
    result = run(Document.from_dict(strip(steps=4)), verbose=False)
    check = result.summary()["time_step_check"]
    assert check["verdict"] == "warning" and check["estimate"] > ptc.LIMIT
    assert len(codes(result, "W-TIME-STEP")) == 1 and not codes(result, "I-TIME-STEP-NO-VERDICT")
    print(f"A2 strip N=4: e {check['estimate']:.4g}")


def bar(n=128, steps=4, t_end=1100.0, **extra):
    """A 0.1 m bar of the K3 material, one cell across, melted from z0 (case 1 of the check's cases)."""
    h = 0.1 / n
    times = [t_end * k / steps for k in range(steps + 1)]
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": h, "ymin": 0, "ymax": h, "zmin": 0, "zmax": 0.1},
            "background": {"material": None},
            "features": [{"name": "bar", "type": "layers", "z0": 0,
                          "layers": [{"name": "bar", "thickness": 0.1, "material": "pcm"}]}]}
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"pcm": {"source": "made up for the test (not a material)", "phase_change": K3}},
            "physics": {"pc": {"type": "thermal.phase_change3d", "initial_temperature": "263.15 K",
                               "prescribed_temperature": {"z0": {"unit": "K",
                                                                 "values": [263.15] + [283.15] * steps}}, **extra}},
            "study": {"type": "transient", "time": {"unit": "s", "values": times}}, "mesh": {"element_size": f"{h} m"}}


def codes(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


_RUNS = {}


def warned():
    if "warned" not in _RUNS:
        _RUNS["warned"] = run(Document.from_dict(uneven()), verbose=False)
    return _RUNS["warned"]


def test_h5_a6_uneven_steps_are_split_and_the_summary_gives_the_fields_and_the_warning_names_the_steps():
    result = warned()
    check = result.summary()["time_step_check"]
    assert set(check) == FIELDS
    assert check["method"] == "split" and check["split_reason"] == "uneven"
    assert check["steps"] == 22 and check["second_steps"] == 44
    assert check["verdict"] == "warning" and check["estimate"] > ptc.LIMIT
    assert check["depth_in_cells"] >= ptc.DEPTH_FLOOR
    assert len(check["table"]) == 23 and check["table"][-1]["time"] == 1500.0
    assert set(check["cost"]) == {"first", "second", "ratio", "measure"}
    warning = codes(result, "W-TIME-STEP")
    assert len(warning) == 1 and warning[0].path == "study.time"
    assert f"About {check['advised_steps']} uniform steps" in warning[0].message
    assert "time error alone, on this mesh" in warning[0].message
    assert "as neighbouring steps differ by more than 1.5 times" in warning[0].message
    print(f"H5 strip 21 + 1 steps: e {check['estimate']:.4g}, D {check['depth_in_cells']:.4g}, advised {check['advised_steps']}")


def test_h5_the_3d_kind_gives_the_check_in_its_summary():
    result = run(Document.from_dict(bar(steps=16)), verbose=False)
    check = result.summary()["time_step_check"]
    assert set(check) == FIELDS and check["method"] == "joined"
    assert check["verdict"] in ("pass", "warning")
    print(f"H5 bar n=128 N=16: e {check['estimate']:.4g}, D {check['depth_in_cells']:.4g}, {check['verdict']}")


def test_h5_time_step_check_false_gives_no_second_solve_and_its_note(monkeypatch):
    import galerkin.phase_change as engine
    calls = []
    real = engine.solve_phase_change_heat

    def counted(*args, **kwargs):
        calls.append(len(kwargs["time"]))
        return real(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_phase_change_heat", counted)
    result = run(Document.from_dict(uneven(time_step_check=False)), verbose=False)
    assert calls == [23]
    assert result.summary()["time_step_check"] == {"verdict": "off"}
    note = codes(result, "I-TIME-STEP-CHECK-OFF")
    assert len(note) == 1 and note[0].path == "physics.pc.time_step_check"
    assert not codes(result, "W-TIME-STEP") and not codes(result, "I-TIME-STEP-NO-VERDICT")
    calls.clear()
    run(Document.from_dict(uneven()), verbose=False)
    assert calls == [23, 45]
    calls.clear()
    run(Document.from_dict(strip(steps=16)), verbose=False)
    assert calls == [17, 9]


@pytest.mark.parametrize("case,data,reason", [
    ("one step", lambda: strip(steps=1), "one step only"),
    ("nothing changed", lambda: strip(wall=268.15), "nothing changed phase in either solve"),
    ("below 1 %", lambda: strip(t_end=0.5), "is below 1% of the melting regions' area"),
    ("D < 25", lambda: uneven(n=32), "cells deep (D < 25)"),
    ("A2 too few compared times", lambda: molten_early(), "0 of the 3 compared study times have a changed area"),
])
def test_h5_each_no_verdict_reason_gives_its_note(case, data, reason):
    result = run(Document.from_dict(data()), verbose=False)
    notes = codes(result, "I-TIME-STEP-NO-VERDICT")
    check = result.summary()["time_step_check"]
    assert len(notes) == 1 and notes[0].path == "study.time"
    assert reason in notes[0].message and check["verdict"] == "none" and reason in check["reason"]
    assert not codes(result, "W-TIME-STEP")
    print(f"H5 {case}: {notes[0].message}")


def test_h5_accept_acknowledges_the_warning_and_run_strict_exits_0_with_it_and_3_without(tmp_path):
    from simcase.cli import main
    # the strip also gives W-PHASE-STEP; both documents acknowledge it, so only W-TIME-STEP differs
    step = {"W-PHASE-STEP": "the steps are judged by the second solve here"}
    plain = tmp_path / "plain.json"
    plain.write_text(json.dumps(uneven(accept=step)))
    accepted = tmp_path / "accepted.json"
    accepted.write_text(json.dumps(uneven(accept={**step, "W-TIME-STEP": "a coarse first look; refined later"})))
    assert main(["run", "--strict", str(plain), "-o", str(tmp_path / "out_plain")]) == 3
    assert main(["run", "--strict", str(accepted), "-o", str(tmp_path / "out_accepted")]) == 0
    result = run(Document.from_dict(json.loads(accepted.read_text())), verbose=False)
    assert all(d.acknowledged for d in codes(result, "W-TIME-STEP"))


def test_the_joined_and_split_grids_and_the_held_end_value():
    assert ptc.joined_indices(5).tolist() == [0, 2, 4]
    assert ptc.joined_indices(6).tolist() == [0, 2, 4, 5]
    assert ptc.split_times([0.0, 1.0, 3.0]).tolist() == [0.0, 0.5, 1.0, 2.0, 3.0]
    table = {0.0: 10.0, 1.0: 20.0, 3.0: 30.0}
    held = ptc.split_prescribed({7: lambda t: table[float(t)], 8: 5.0}, [0.0, 1.0, 3.0])
    assert [held[7](t) for t in (0.0, 0.5, 1.0, 2.0, 3.0)] == [10.0, 20.0, 20.0, 30.0, 30.0]
    assert held[8] == 5.0
    times = [0.0, 1.0, 2.0, 3.0, 4.0]
    step = {"prescribed_temperature": {"x0": [263.15, 283.15, 283.15, 283.15, 283.15]}}
    ramp = {"prescribed_temperature": {"x0": [263.15, 268.15, 273.15, 278.15, 283.15]}}
    assert not ptc.has_changing_list(step, times)
    assert ptc.has_changing_list(ramp, times)
    assert not ptc.has_changing_list({"prescribed_temperature": {"x0": 283.15}}, times)
    # amendment 1, A1: an odd number of steps, or a joined pair more than 1.5 apart, is split
    assert ptc.split_reason(step, times) is None
    assert ptc.split_reason(ramp, times) == "list"
    assert ptc.split_reason({}, [0.0, 1.0, 2.0, 3.0]) == "odd"
    assert ptc.split_reason({}, [0.0, 1.0, 2.6, 3.6, 5.2]) == "uneven"
    assert ptc.split_reason({}, [0.0, 1.0, 2.5, 3.5, 5.0]) is None


def test_nothing_changed_is_read_from_both_solves():
    edges = np.array([[0, 1], [1, 2]])
    still = np.zeros((3, 3))
    moved = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]])
    check, notes = ptc.judge(times=[0.0, 1.0, 2.0], first_fraction=still, second_fraction=moved[[0, 2]],
                             common_first=np.array([0, 2]), common_second=np.array([0, 1]), weights=np.ones(3),
                             melting=np.ones(3, dtype=bool), edges=edges, split=False, region_volume=3.0,
                             first_cost=1, second_cost=1, seconds=0.0, unit=("volume", "m^3"))
    assert check["reason"] != "nothing changed phase in either solve"
    assert check["largest_changed_volume"] == 2.0


def test_the_depth_counts_one_layer_of_front_nodes():
    # a 1D chain of 11 nodes whose front moves one node per time: 10 crossed, one front node at a time
    f = np.array([[1.0 if i < k else 0.0 for i in range(11)] for k in range(11)])
    edges = np.array([[i, i + 1] for i in range(10)])
    assert ptc.front_depth(f, np.ones(11, dtype=bool), edges) == 10.0
    # a wide melting range: the partly molten zone is three nodes wide, the f = 0.5 front still one node
    g = np.clip(np.array([[(k - i) / 3.0 + 0.5 for i in range(11)] for k in range(11)]), 0.0, 1.0)
    assert ptc.front_depth(g, np.ones(11, dtype=bool), edges) == pytest.approx(10.0, abs=1.0)


def test_the_log_says_the_extra_time_before_the_second_solve(capsys):
    result = run(Document.from_dict(uneven()), verbose=True)
    out = capsys.readouterr().out
    line = next(x for x in result.log if x.startswith("time-step check:"))
    assert "every step split in two (44 steps) follows; it adds about 2 x this run's solve time" in line
    assert line in out
    assert out.index(line) < out.index("the changed area")


def test_one_of_many_runs_skips_the_check_unless_the_document_asks():
    from simcase.optimization import _run_point
    summary = _run_point(uneven())
    assert summary["time_step_check"] == {"verdict": "off"}
    assert summary["physics_name"] == "pc"
    with ptc.many_runs():
        skipped = run(Document.from_dict(uneven()), verbose=False)
        asked = run(Document.from_dict(uneven(time_step_check=True)), verbose=False)
    note = codes(skipped, "I-TIME-STEP-CHECK-OFF")
    assert len(note) == 1 and "one of many runs" in note[0].message and "time_step_check: true" in note[0].message
    assert asked.summary()["time_step_check"]["verdict"] == "warning"
    assert run(Document.from_dict(uneven()), verbose=False).summary()["time_step_check"]["verdict"] == "warning"


def test_the_advised_steps_and_the_split_factor():
    # early in the span the estimate falls about as 1/sqrt(N): N (e / 2 %)^2; later about as 1/N: N e / 2 %
    assert ptc.advised_steps(8, 0.04, at=100.0, t0=0.0, t_end=1000.0) == 32
    assert ptc.advised_steps(8, 0.04, at=600.0, t0=0.0, t_end=1000.0) == 16
    edges = np.array([[0, 1]])
    first = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]])
    second = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 0.0], [1.0, 0.5], [1.0, 0.75]])
    check, _notes = ptc.judge(times=[0.0, 1.0, 2.0], first_fraction=first, second_fraction=second,
                              common_first=np.arange(3), common_second=np.array([0, 2, 4]), weights=np.ones(2),
                              melting=np.ones(2, dtype=bool), edges=edges, split=True, region_volume=2.0,
                              first_cost=1, second_cost=2, seconds=0.0, unit=("volume", "m^3"))
    assert [row["difference"] for row in check["table"]] == [0.0, 0.0, 0.5]


def test_a7_a_no_verdict_note_names_an_estimate_above_the_limit():
    # the uneven strip at 32 cells is too few cells deep for a verdict, but its two solves differ by about 6 %
    result = run(Document.from_dict(uneven(n=32)), verbose=False)
    note = codes(result, "I-TIME-STEP-NO-VERDICT")
    check = result.summary()["time_step_check"]
    assert len(note) == 1 and check["verdict"] == "none" and check["estimate"] > ptc.LIMIT
    assert "cells deep (D < 25)" in note[0].message
    assert f"the two solves differ by an estimated {check['estimate']:.3g} of the largest changed area" in note[0].message
    assert "so do not trust the steps" in note[0].message and note[0].message.endswith(check["reason"])
    # below the limit the note names no estimate
    quiet = run(Document.from_dict(molten_early()), verbose=False)
    assert "differ by an estimated" not in codes(quiet, "I-TIME-STEP-NO-VERDICT")[0].message
    print(f"A7: {note[0].message}")
