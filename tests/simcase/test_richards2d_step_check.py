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


def column(steps, check=True, hours=4.0, cells=20, h0=-3.0):
    """A silt column from -3 m, h = 0 on top, free drainage, ``hours`` in ``steps`` equal steps."""
    entry = {"soil_model": dict(SILT), "gravity_direction": [0, -1], "initial_pressure_head": f"{h0} m",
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


def test_fewer_than_four_steps_are_not_judged_unless_they_warn():
    r = solved(column(2, h0=-0.2, hours=1.0))
    info = codes(r, "I-RICHARDS-STEP-NOT-JUDGED")
    assert [d.path for d in info] == ["physics.column.step_check"] and "fewer than 4 steps" in info[0].message
    assert not codes(r, "W-RICHARDS-STEP-ERROR")
    assert r.summary()["step_check"]["not_judged"].startswith("2 asked-for step(s)")
    assert codes(solved(column(2, h0=-5)), "W-RICHARDS-STEP-ERROR")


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


def vg(theta_r, theta_s, alpha, n, ks):
    return {"type": "van_genuchten_mualem", "residual_water_content": theta_r, "saturated_water_content": theta_s,
            "van_genuchten_alpha": f"{alpha} 1/m", "van_genuchten_exponent": n,
            "saturated_hydraulic_conductivity": f"{ks} m/s", "pore_connectivity": 0.5}


def layered_column():
    """Silt loam over sand (Carsel and Parrish), 0.5 m, 0.0125 m wide and high cells, h = 0 on top, free drainage,
    from -2.17 m, 24 h in 6 steps: the run at the asked-for steps halves some steps as far as the check, and the
    sand's stored water, with a share of its change in those steps above STEP_CHECK_SAME_SHARE, is estimated above
    3 %."""
    return {"openphysics": "0.3", "name": "silt loam over sand",
            "geometry": {"version": 1, "components": {"col": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 0.0125, "ymin": 0, "ymax": 0.5}, "background": {"material": "sand"},
                "features": [{"name": "upper", "type": "rect", "x": 0, "y": 0.25, "w": 0.0125, "h": 0.25,
                              "material": "siltloam"}]}}},
            "materials": {"siltloam": {"soil_model": vg(0.067, 0.45, 2.0, 1.41, 1.25e-6)},
                          "sand": {"soil_model": vg(0.045, 0.43, 14.5, 2.68, 8.25e-5)}},
            "physics": {"col": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                "initial_pressure_head": "-2.169589787019061 m", "prescribed_pressure_head": {"top": "0 m"},
                                "free_drainage": ["bottom"], "step_halvings": 8, "step_check": True}},
            "mesh": {"element_size": "0.0125 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [14400.0 * k for k in range(7)]}},
            "results": {"save_fields": False, "plots": False}}


def test_the_warning_comes_first_whatever_the_share(tmp_path):
    from galerkin.richards import STEP_CHECK_SAME_SHARE
    r = solved(layered_column())
    s = r.summary()["step_check"]
    big = [k for k, e in s["estimates"].items() if not isinstance(e, str) and e > 0.03]
    assert big and all(s["same_step_shares"][k] > STEP_CHECK_SAME_SHARE for k in big), s
    assert [d.path for d in codes(r, "W-RICHARDS-STEP-ERROR")] == ["physics.col.step_check"]
    path = tmp_path / "col.json"
    path.write_text(json.dumps(layered_column()), encoding="utf-8")
    code, _out, err = _cli("run", path, "--strict", "--out", tmp_path / "out")
    assert code == 3 and "W-RICHARDS-STEP-ERROR" in err, err
