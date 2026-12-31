# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: the opt-in step check (``physics.<n>.step_check: true``), registered before the code.

The engine's gates are in tests/galerkin/test_richards_step_check.py. These tests cover the kind: the info code
on an unchecked transient run, the warning and the summary on a checked one, --strict and accept, and the
refusals (a steady study, a solute block, a value that is not a boolean).
"""
import contextlib
import copy
import io
import json
import pathlib

import pytest

from simcase import Document, DocumentError, run

ROOT = pathlib.Path(__file__).resolve().parents[2]
SILT = {"type": "van_genuchten_mualem", "residual_water_content": 0.034, "saturated_water_content": 0.46,
        "van_genuchten_alpha": "1.6 1/m", "van_genuchten_exponent": 1.37,
        "saturated_hydraulic_conductivity": "0.06 m/day", "pore_connectivity": 0.5}


def column(steps, check=True, hours=4.0, cells=20):
    """A silt column from -3 m, h = 0 on top, free drainage, ``hours`` in ``steps`` equal steps."""
    entry = {"soil_model": dict(SILT), "gravity_direction": [0, -1], "initial_pressure_head": "-3 m",
             "prescribed_pressure_head": {"top": "0 m"}, "free_drainage": ["bottom"]}
    if check is not None:
        entry["step_check"] = check
    end = hours * 3600.0
    return {"openphysics": "0.3", "name": "silt column", "geometry": {"length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 2}},
            "materials": {}, "physics": {"column": {"type": "flow.richards2d", **entry}},
            "mesh": {"subdivision_count": [1, cells]},
            "study": {"type": "transient", "time": {"unit": "s", "values": [end * k / steps for k in range(steps + 1)]}},
            "results": {"save_fields": False, "plots": False}}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def codes(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


def _cli(*args):
    from simcase.cli import main
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


def test_off_says_the_step_error_is_not_judged():
    r = solved(column(3, check=None))
    info = codes(r, "I-RICHARDS-STEP-NOT-JUDGED")
    assert [d.path for d in info] == ["physics.column"], info
    assert "step_check: true" in info[0].message and "three times" in info[0].message
    assert not codes(r, "W-RICHARDS-STEP-ERROR")
    assert "step_check" not in r.summary()
    # false is the same as absent
    off = solved(column(3, check=False))
    assert [d.path for d in codes(off, "I-RICHARDS-STEP-NOT-JUDGED")] == ["physics.column"]
    assert "step_check" not in off.summary() and len(off.solved.time) == 4


def test_on_warns_on_coarse_steps_and_reports_the_estimate():
    r = solved(column(3))
    warned = codes(r, "W-RICHARDS-STEP-ERROR")
    assert [d.path for d in warned] == ["physics.column.step_check"], r.doc.diagnostics
    assert "estimated time-step error" in warned[0].message and "steps in place of 3" in warned[0].message
    # beside the warning, the quantity without a verdict is named (the bottom outflow, under its floor)
    info = codes(r, "I-RICHARDS-STEP-NOT-JUDGED")
    assert [d.path for d in info] == ["physics.column.step_check"] and "cumulative inflow [bottom]" in info[0].message
    s = r.summary()["step_check"]
    assert s["steps_asked"] == 3 and s["steps_solved"] == 6 and s["limit"] == 0.03
    assert s["largest_estimate"] > 0.03 and s["advised_steps"] > 3
    assert "without step_check" in s["note"]
    # the returned run is the halved one: its times carry the midpoints
    assert len(r.solved.time) == 7
    assert s["intervals_halved_as_far_by_the_run"] == 0 and set(s["same_step_shares"]) == set(s["estimates"])


def test_on_is_quiet_on_fine_steps():
    r = solved(column(34))
    assert not codes(r, "W-RICHARDS-STEP-ERROR"), r.doc.diagnostics
    s = r.summary()["step_check"]
    assert s["largest_estimate"] <= 0.03 and s["advised_steps"] is None


@pytest.mark.parametrize("accepted", [False, True])
def test_strict_and_accept(accepted, tmp_path):
    data = column(3)
    # the coarse column also warns on its front's resolution; that warning is acknowledged in both runs
    data["physics"]["column"]["accept"] = {"W-RICHARDS-FRONT-RESOLUTION": "a coarse sketch"}
    if accepted:
        data["physics"]["column"]["accept"]["W-RICHARDS-STEP-ERROR"] = "a coarse sketch"
    path = tmp_path / "column.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code, _out, err = _cli("run", path, "--strict", "--out", tmp_path / "out")
    assert code == (0 if accepted else 3), err
    assert accepted or "W-RICHARDS-STEP-ERROR" in err, err


def test_quantities_without_a_verdict_are_named_and_two_steps_are_not_judged():
    r = solved(column(2))
    info = codes(r, "I-RICHARDS-STEP-NOT-JUDGED")
    assert [d.path for d in info] == ["physics.column.step_check"] and "at least 3 steps" in info[0].message
    assert not codes(r, "W-RICHARDS-STEP-ERROR")
    assert r.summary()["step_check"]["not_judged"].startswith("2 asked-for step(s)")


def test_refusals():
    steady = column(3)
    steady["study"] = {"type": "single"}
    with pytest.raises(DocumentError) as info:
        solved(steady)
    assert info.value.path == "physics.column.step_check", (info.value.code, info.value.path)
    salt = json.loads((ROOT / "examples" / "simcase" / "richards_column_salt.json").read_text(encoding="utf-8"))
    name = next(iter(salt["physics"]))
    salt["physics"][name]["step_check"] = True
    with pytest.raises(DocumentError) as info:
        solved(salt)
    assert info.value.code == "E-CONTRACT" and info.value.path == f"physics.{name}.step_check", \
        (info.value.code, info.value.path)
    with pytest.raises(DocumentError) as info:
        solved(column(3, check="yes"))
    assert info.value.path == "physics.column.step_check", (info.value.code, info.value.path)
