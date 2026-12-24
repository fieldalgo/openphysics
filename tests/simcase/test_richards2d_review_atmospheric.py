# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: what the steps of the atmospheric boundary and the water level do not see (post hoc, review of
the atmospheric boundary; added after the review found silent wrong answers, no bound of the registration changed).

- AK12: a rain table whose part above the soil's saturated conductivity that a step's mean hides is above 1 % of
  its total (after the re-check; first a peak well above the step's mean) raises W-RICHARDS-STEP-PEAK at the table,
  naming the step, the peak, the mean and the table times to add; with study times at those times it is silent and
  the storm runs off. --strict exits 3, and 0 when accepted.
- AK13: a table R - E that changes sign inside a step raises W-RICHARDS-SIGN-CHANGE at the name (the summary line
  stays); a water-level table whose peak falls inside a step raises W-RICHARDS-STEP-PEAK at the level (F1).
- AK14: resolution_check compares the inflow through a ponding atmospheric name (B2), and the evaporated amount of a
  name held at its critical head; I-RICHARDS-FRONT-NOT-JUDGED stays when the front was not compared.
- AK15: the evaporation limit on thick surface elements (B3): W-RICHARDS-EVAPORATION-RESOLUTION above 10 % by the
  measured rule, I-RICHARDS-EVAPORATION-RESOLUTION with the size below it; the estimate against the refined runs.
- AK16: a water level that starts away from the initial state is I-RICHARDS-LEVEL-START (F3).
- AK17, AK18: the re-check's rules, registered before the code (the hidden part of a step's mean; evaporation that a
  thick surface element supplies while a resolved surface would be limited), on the registered cases C1-C9 and
  E1-E9 (richards2d_recheck_cases.py) against their stored references. Registered, not met: C6 and C9, a rain below
  the surface soil's K_s on a body that fills (silent at errors of 14.5 % and 15.4 %).
- AK19: the split route checks a region document's tables against its soils as run does.
- AK22 (post hoc, review R1): the runoff on a mesh coarse at the surface. Four 1 m columns from -3 m with free
  drainage (clay loam 15 mm/h for 2 h on 0.1 and 0.05 m elements, sandy loam 90 mm/h for 0.5 h and loam 40 mm/h for
  1 h on 0.05 m) run off 28 to 51 % less than the reviewer's one-dimensional finite-volume reference (19.80, 11.27,
  18.61 mm). Without resolution_check each raises W-RICHARDS-RUNOFF-NOT-JUDGED (no I-RICHARDS-ATMOSPHERIC-LIMIT);
  with it each raises W-RICHARDS-RESOLUTION on the runoff; on 0.00625 m elements resolution_check is silent and the
  runoff is within 3 % of the reference.
"""
import copy
import json
import sys
from pathlib import Path

import pytest

from simcase import Document, run, richards2d

LOAM = {"type": "van_genuchten_mualem", "residual_water_content": 0.078, "saturated_water_content": 0.43,
        "van_genuchten_alpha": "3.6 1/m", "van_genuchten_exponent": 1.56,
        "saturated_hydraulic_conductivity": "0.2496 m/day", "pore_connectivity": 0.5}
WIDTH = 0.05
STORM = {"waveform": "table", "time": {"unit": "h", "values": [0, 12, 12.01, 12.99, 13]},
         "values": {"unit": "mm/h", "values": [0, 0, 60, 60, 0]}}


def report(record_property, key, value):
    record_property(key, value)
    print(f"{key}: {value}")


def column(times_h, top=None, cells=10, check=False, **entry):
    """The review's loam column, [0, 0.05] x [0, 1 m] from -1 m, free drainage at the bottom, an atmospheric top."""
    physics = {"soil_model": dict(LOAM), "gravity_direction": [0, -1], "initial_pressure_head": "-1 m",
               "atmospheric_boundary": {"top": dict(top or {"rainfall_rate": copy.deepcopy(STORM)})},
               "free_drainage": ["bottom"], **entry}
    if check:
        physics["resolution_check"] = True
    return {"openphysics": "0.3", "name": "A loam column", "geometry": {"length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": WIDTH, "ymin": 0, "ymax": 1.0}},
            "materials": {}, "physics": {"column": {"type": "flow.richards2d", **physics}},
            "mesh": {"subdivision_count": [1, cells]},
            "study": {"type": "transient", "time": {"unit": "h", "values": list(times_h)}},
            "results": {"save_fields": False, "plots": False}}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def found(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


def runoff_mm(result):
    return float(result.solved.cumulative_runoff_per_depth["top"][-1]) / WIDTH * 1000


# -- AK12 ------------------------------------------------------------------------------------------------------------

def test_ak12_a_storm_inside_a_step_is_warned_and_seen_with_its_times(record_property):
    daily = solved(column([0, 24]))
    warned = found(daily, "W-RICHARDS-STEP-PEAK")
    assert [d.path for d in warned] == ["physics.column.atmospheric_boundary.top.rainfall_rate"]
    text = warned[0].message
    assert "at step 1 (0 to 86400 s)" in text and "1.667e-05 m/s" in text and "6.875e-07 m/s" in text
    assert "2.889e-06 m/s" in text and "(43200, 43236, 46764, 46800 s)" in text
    # the advised study times (and the day's end): the storm runs off, and nothing is warned
    advised = solved(column([0, 12, 12.01, 12.99, 13, 24]))
    assert not found(advised, "W-RICHARDS-STEP-PEAK")
    assert runoff_mm(daily) == 0.0 and runoff_mm(advised) > 10.0
    # a rain below the soil's conductivity at its peak is not warned, whatever the step
    gentle = copy.deepcopy(STORM)
    gentle["values"]["values"] = [0, 0, 5, 5, 0]
    assert not found(solved(column([0, 24], {"rainfall_rate": gentle})), "W-RICHARDS-STEP-PEAK")
    report(record_property, "ak12", {"runoff_daily_mm": runoff_mm(daily), "runoff_advised_mm": runoff_mm(advised)})


def _cli(*args):
    import contextlib
    import io
    from simcase.cli import main
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


@pytest.mark.parametrize("accepted", [False, True])
def test_ak12_strict_refuses_the_step_peak_unless_accepted(accepted, tmp_path):
    data = column([0, 24])
    if accepted:
        data["physics"]["column"]["accept"] = {"W-RICHARDS-STEP-PEAK": "only the daily total is read"}
    path = tmp_path / "storm.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code, _out, err = _cli("run", path, "--strict", "--out", tmp_path / "out")
    assert code == (0 if accepted else 3), err
    assert ("W-RICHARDS-STEP-PEAK" in err) == (not accepted)


# -- AK13 ------------------------------------------------------------------------------------------------------------

def test_ak13_a_sign_change_inside_a_step_is_a_warning_and_a_level_peak_too():
    rain = {"waveform": "table", "time": {"unit": "h", "values": [0, 1, 1.01]},
            "values": {"unit": "mm/h", "values": [2, 2, 0]}}
    evaporation = {"waveform": "table", "time": {"unit": "h", "values": [0, 1, 1.01]},
                   "values": {"unit": "mm/h", "values": [0, 0, 0.3]}}
    r = solved(column([0, 2], {"rainfall_rate": rain, "potential_outward_volumetric_flux": evaporation}))
    warned = found(r, "W-RICHARDS-SIGN-CHANGE")
    assert [d.path for d in warned] == ["physics.column.atmospheric_boundary.top"]
    assert "(first step 1, 0 to 7200 s)" in warned[0].message and "(3600, 3636 s)" in warned[0].message
    assert r.sign_change_note() in r.result_lines()
    assert not found(solved(column([0, 1, 1.01, 2], {"rainfall_rate": rain,
                                                       "potential_outward_volumetric_flux": evaporation})),
                     "W-RICHARDS-SIGN-CHANGE")
    # F1: a level that rises to 0.6 m and falls back inside one step is read at the step ends only
    level = {"waveform": "table", "time": {"unit": "h", "values": [0, 1, 1.5, 2]},
             "values": {"unit": "m", "values": [0.1, 0.1, 0.6, 0.1]}}
    data = column([0, 4], {"potential_outward_volumetric_flux": "0 mm/h"}, water_level_elevation={"left": level},
                  initial_water_table=["0 m", "0.1 m"])
    data["physics"]["column"].pop("initial_pressure_head")
    r = solved(data)
    warned = found(r, "W-RICHARDS-STEP-PEAK")
    assert [d.path for d in warned] == ["physics.column.water_level_elevation.left"]
    assert "by 0.5 m" in warned[0].message and "(3600, 5400, 7200 s)" in warned[0].message


# -- AK14 ------------------------------------------------------------------------------------------------------------

EVAPORATION = {"potential_outward_volumetric_flux": "6 mm/day", "critical_pressure_head": "-150 m"}


def test_ak14_the_resolution_check_compares_a_ponding_surface_and_the_evaporated_amount(record_property):
    storm = solved(column([0, 12] + [12 + 0.25 * k for k in range(1, 9)], check=True))
    r = storm.resolution
    # post hoc (review R1): the runoff of the ponding name is compared too
    assert r["applicable"] is True and r["compared"] == ["the infiltrated amount", "the runoff of 'top'"]
    assert r["relative_change"] > 0
    assert storm.atmospheric_limits()["top"]["ponded_steps"] > 0
    assert not found(storm, "I-RICHARDS-FRONT-NOT-JUDGED") and storm.summary()["front_resolution_judged"] is True
    dry = solved(column([24.0 * k for k in range(6)], EVAPORATION, check=True))
    d = dry.resolution
    assert d["applicable"] is True and d["compared"] == ["the evaporated amount"]
    assert d["evaporated_relative_change"] > 0.05
    assert [x.path for x in found(dry, "W-RICHARDS-RESOLUTION")] == ["physics.column.resolution_check"]
    assert "the evaporated amount changes by" in found(dry, "W-RICHARDS-RESOLUTION")[0].message
    # a prescribed inflow is still not applicable, and the front is then still not judged
    forced = column([0, 1, 2], {"potential_outward_volumetric_flux": "0 mm/h"}, check=True,
                    inward_volumetric_flux={"left": "1e-7 m/s"})
    f = solved(forced)
    assert f.resolution["applicable"] is False and found(f, "I-RICHARDS-FRONT-NOT-JUDGED")
    report(record_property, "ak14", {"storm": r, "evaporation": d})


# -- AK15 ------------------------------------------------------------------------------------------------------------

def evaporated_mm(result):
    return richards2d.evaporated(result.solved, False, ["top"]) / WIDTH * 1000


def test_ak15_the_evaporation_limit_on_thick_surface_elements(record_property):
    days = [24.0 * k for k in range(11)]
    coarse, fine = solved(column(days, EVAPORATION, cells=10)), solved(column(days, EVAPORATION, cells=400))
    w = found(coarse, "W-RICHARDS-EVAPORATION-RESOLUTION")
    assert [x.path for x in w] == ["physics.column.atmospheric_boundary.top"]
    assert "surface elements up to 0.1 m high" in w[0].message and "refine the elements at that surface" in w[0].message
    # the review's case on its four meshes (0.1 to 0.01 m): warned on each; the true excess there is +157 % to +19 %
    for cells in (20, 50, 100):
        assert found(solved(column(days, EVAPORATION, cells=cells)), "W-RICHARDS-EVAPORATION-RESOLUTION"), cells
    assert not found(coarse, "I-RICHARDS-EVAPORATION-RESOLUTION")
    i = found(fine, "I-RICHARDS-EVAPORATION-RESOLUTION")
    assert [x.path for x in i] == ["physics.column.atmospheric_boundary.top"]
    assert not found(fine, "W-RICHARDS-EVAPORATION-RESOLUTION")
    # the rule on this held-out case (daily steps; the rule was measured with hourly ones): the excess of each run
    # against a run on 0.000625 m elements, extrapolated at first order from 0.00125 m, is in the measured range of
    # times the estimate
    r1600, r800 = (evaporated_mm(solved(column(days, EVAPORATION, cells=n))) for n in (1600, 800))
    reference = 2 * r1600 - r800
    low, high = richards2d.EVAPORATION_RULE_RANGE
    ratios = {}
    for name, result in (("0.1 m", coarse), ("0.0025 m", fine)):
        estimate = result.evaporation_excess()["top"]["estimated_excess"] / WIDTH * 1000
        ratios[name] = (evaporated_mm(result) - reference) / estimate
    report(record_property, "ak15", {"reference_mm": reference, "coarse_mm": evaporated_mm(coarse),
                                     "fine_mm": evaporated_mm(fine), "true_over_estimate": ratios})
    assert all(low <= q <= high for q in ratios.values()), ratios


# -- AK16 ------------------------------------------------------------------------------------------------------------

def test_ak16_a_level_that_starts_away_from_the_initial_state_is_said():
    data = column([0, 1], {"potential_outward_volumetric_flux": "0 mm/h"}, water_level_elevation={"left": "0.3 m"})
    r = solved(data)
    info = found(r, "I-RICHARDS-LEVEL-START")
    assert [x.path for x in info] == ["physics.column.water_level_elevation.left"]
    assert "(0.3 m)" in info[0].message and "up to 1.3 m" in info[0].message
    data = column([0, 1], {"potential_outward_volumetric_flux": "0 mm/h"}, water_level_elevation={"left": "0.3 m"},
                  initial_water_table=["0 m", "0.3 m"])
    data["physics"]["column"].pop("initial_pressure_head")
    assert not found(solved(data), "I-RICHARDS-LEVEL-START")


# -- AK17, AK18: the re-check's registered rules and cases (registered before the code) ------------------------------

RECHECK = json.loads((Path(__file__).resolve().parent / "richards2d_recheck_references.json").read_text())
#: registered, not met: a rain below the surface soil's K_s on a body that fills during the step (C9 predicted, C6 not)
HIDDEN_NOT_MET = {"C6", "C9"}


def recheck_cases():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import richards2d_recheck_cases
    return richards2d_recheck_cases


def test_ak17_the_hidden_part_of_a_step_on_the_registered_cases(record_property):
    cases = recheck_cases()
    outcomes = {}
    for key, data in cases.hidden_cases().items():
        warned = bool(found(solved(data), "W-RICHARDS-STEP-PEAK"))
        stored = RECHECK["hidden"][key]
        assert warned == stored["warned"], key                                    # the stored run's outcome
        error = stored.get("e")
        differs = error > 0.01 if error is not None else stored["ponding_coarse"] != stored["ponding_fine"]
        outcomes[key] = {"warned": warned, "e": error}
        if key in HIDDEN_NOT_MET:
            assert differs and not warned, key                                    # registered, not met
        elif differs:
            assert warned, key                                                    # (a)
    assert not outcomes["C3"]["warned"]                                           # (b)
    report(record_property, "ak17", {"outcomes": outcomes, "registered_not_met": sorted(HIDDEN_NOT_MET)})


def test_ak18_evaporation_on_thick_surface_elements_on_the_registered_cases(record_property):
    cases = recheck_cases()
    outcomes, false = {}, []
    for key, data in cases.evaporation_cases().items():
        codes = {d.code for d in solved(data).doc.diagnostics}
        warned = "W-RICHARDS-EVAPORATION-RESOLUTION" in codes
        stored = RECHECK["evaporation"][key]
        assert warned == stored["warned"], key
        if stored["e"] > 0.10:
            assert warned, key                                                    # (a)
        if warned and abs(stored["e"]) < 0.02:
            false.append(key)
        outcomes[key] = {"warned": warned, "e": stored["e"]}
    assert len(false) <= 2, false                                                 # (b)
    report(record_property, "ak18", {"outcomes": outcomes, "false_warnings": false})


def test_ak19_the_split_route_checks_a_region_document_s_tables_as_run_does():
    """The split route of Studio (richards2d_mesh, solve_richards2d) checks the tables against the region soils as
    run does: C10, rain over loam and clay loam, raises the same diagnostics."""
    from simcase.richards2d import richards2d_mesh, solve_richards2d
    data = recheck_cases().hidden_cases()["C10"]
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    split = solve_richards2d(doc, richards2d_mesh(doc))
    whole = solved(data)
    assert [(d.code, d.path, d.message) for d in split.doc.diagnostics] == \
        [(d.code, d.path, d.message) for d in whole.doc.diagnostics]
    assert found(split, "W-RICHARDS-STEP-PEAK")


RUNOFF_CASES = {  # (soil, rain mm/h, hours, coarse cells over 1 m, reference runoff mm)
    "clayloam-0.1": ("clayloam", 15, 2.0, 10, 19.80), "clayloam-0.05": ("clayloam", 15, 2.0, 20, 19.80),
    "sandyloam-0.05": ("sandyloam", 90, 0.5, 20, 11.27), "loam-0.05": ("loam", 40, 1.0, 20, 18.61)}


def runoff_column(key, cells=None, check=False):
    soil, rate, hours, coarse, _ref = RUNOFF_CASES[key]
    times = [round(k / 60, 10) for k in range(int(round(hours * 60)) + 1)]
    data = recheck_cases().column(key, times, {"rainfall_rate": f"{rate} mm/h"}, cells=cells or coarse, h0="-3 m",
                                  bottom="drain", soil_name=soil)
    if check:
        data["physics"]["col"]["resolution_check"] = True
    return data


def column_runoff_mm(result):
    return float(result.solved.cumulative_runoff_per_depth["top"][-1]) / 0.05 * 1000


@pytest.mark.parametrize("key", sorted(RUNOFF_CASES))
def test_ak22_the_runoff_on_a_mesh_coarse_at_the_surface_is_judged(key, record_property):
    ref = RUNOFF_CASES[key][4]
    plain = solved(runoff_column(key))
    low = 1 - column_runoff_mm(plain) / ref
    assert low > 0.2, low                                                         # the review's finding
    warned = found(plain, "W-RICHARDS-RUNOFF-NOT-JUDGED")
    assert [d.path for d in warned] == ["physics.col.atmospheric_boundary.top"]
    assert "resolution_check: true" in warned[0].message and "surface elements smaller" in warned[0].message
    assert not found(plain, "I-RICHARDS-ATMOSPHERIC-LIMIT")
    checked = solved(runoff_column(key, check=True))
    assert not found(checked, "W-RICHARDS-RUNOFF-NOT-JUDGED") and found(checked, "I-RICHARDS-ATMOSPHERIC-LIMIT")
    w = found(checked, "W-RICHARDS-RESOLUTION")
    assert w and "the runoff of 'top'" in w[0].message, checked.resolution
    change = checked.resolution["runoff"]["top"]["relative_change"]
    assert change > 0.05
    fine = solved(runoff_column(key, cells=160, check=True))
    fine_change = fine.resolution["runoff"]["top"]["relative_change"]
    fine_error = column_runoff_mm(fine) / ref - 1
    assert not found(fine, "W-RICHARDS-RESOLUTION"), fine.resolution
    assert abs(fine_error) < 0.03, fine_error
    report(record_property, f"ak22[{key}]", {"coarse_low": round(low, 4), "coarse_change": round(change, 4),
                                             "fine_change": round(fine_change, 4), "fine_error": round(fine_error, 4)})


def test_ak21_the_stall_beside_clay_loam_names_air_entry_head():
    """The engine's air-entry hint at saturation (registered before the code, D1): C10's 6 min run on 0.1 m elements
    is refused after its halvings with Newton stopped at saturation in clay loam (n 1.31), and the refusal names
    air_entry_head; with air_entry_head -0.02 m the same run converges (measured, not run here)."""
    from simcase import DocumentError
    data = recheck_cases().hidden_cases()["C10"]
    data["mesh"]["element_size"] = "0.1 m"
    data["study"]["time"] = {"unit": "h", "values": recheck_cases().fine_times([0, 24], [0, 13, 13.01], 0.1)}
    with pytest.raises(DocumentError) as info:
        solved(data)
    text = str(info.value)
    assert "within 0.05 m of saturation" in text and "van_genuchten_exponent 1.31 < 2" in text
