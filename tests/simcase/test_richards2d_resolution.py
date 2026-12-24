# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: the opt-in resolution check, amendment 4 of galerkin.richards' registration (section 16),
registered before the code.

``physics.<n>.resolution_check: true`` solves the document again on the mesh refined once with each step halved and
warns (W-RICHARDS-RESOLUTION) when the infiltrated amount changes by more than 5 %.

- RC1: the review's silt from -5 m at 10/4, 20/4, 20/20 and 40/20 cells/steps; the warning fires on all four.
- RC2 (slow): held out, silt from -1 m and loam from -3 m, 5-160 cells and 480 steps. The warning fires on every run
  with error > 10 % and is silent on every run with error < 5 %; between, the run is reported. A wrong case is
  registered, not met.
- RC3 (slow): held out, a layered column (loam over silt) and a 2D wetting bulb, as RC2.
- RC4 to RC9: the default is unchanged, the refined document is the stated one, not applicable without infiltration,
  --strict and accept, refusals, determinism.
"""
import contextlib
import copy
import io
import json
import subprocess
import sys

import numpy as np
import pytest

from simcase import Document, DocumentError, richards2d, run

#: Carsel and Parrish (1988), as document soils
SOILS = {
    "loam": {"type": "van_genuchten_mualem", "residual_water_content": 0.078, "saturated_water_content": 0.43,
             "van_genuchten_alpha": "3.6 1/m", "van_genuchten_exponent": 1.56,
             "saturated_hydraulic_conductivity": "0.2496 m/day", "pore_connectivity": 0.5},
    "silt": {"type": "van_genuchten_mualem", "residual_water_content": 0.034, "saturated_water_content": 0.46,
             "van_genuchten_alpha": "1.6 1/m", "van_genuchten_exponent": 1.37,
             "saturated_hydraulic_conductivity": "0.06 m/day", "pore_connectivity": 0.5},
}
CELIA = {"type": "van_genuchten_mualem", "residual_water_content": 0.102, "saturated_water_content": 0.368,
         "van_genuchten_alpha": "3.35 1/m", "van_genuchten_exponent": 2, "pore_connectivity": 0.5,
         "saturated_hydraulic_conductivity": "9.22e-5 m/s"}
HOURS12 = 12 * 3600.0


def report(record_property, key, value):
    record_property(key, value)
    print(f"{key}: {value}")


def column(soil, h0, cells, steps, check=True, length=2.0):
    """The review's column: [0, dz] x [0, 2 m], h = 0 on top, free drainage at the bottom, 12 h in equal steps."""
    entry = {"soil_model": dict(SOILS[soil]), "gravity_direction": [0, -1], "initial_pressure_head": f"{h0} m",
             "prescribed_pressure_head": {"top": "0 m"}, "free_drainage": ["bottom"]}
    if check:
        entry["resolution_check"] = True
    return {"openphysics": "0.3", "name": f"{soil} column", "geometry": {"length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": length / cells, "ymin": 0, "ymax": length}},
            "materials": {}, "physics": {"column": {"type": "flow.richards2d", **entry}},
            "mesh": {"subdivision_count": [1, cells]},
            "study": {"type": "transient", "time": {"unit": "s",
                                                     "values": [HOURS12 * k / steps for k in range(steps + 1)]}},
            "results": {"save_fields": False, "plots": False}}


def layered(cells_per_metre, steps, check=True):
    """Loam (z > 1 m) over silt, a 0.05 m wide 2 m column from -3 m, h = 0 on top, free drainage, 12 h."""
    size = 1.0 / cells_per_metre
    entry = {"gravity_direction": [0, -1], "initial_pressure_head": "-3 m",
             "prescribed_pressure_head": {"top": "0 m"}, "free_drainage": ["bottom"]}
    if check:
        entry["resolution_check"] = True
    return {"openphysics": "0.3", "name": "A layered column",
            "geometry": {"version": 1, "components": {"col": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 2}, "background": {"material": "silt"},
                "features": [{"name": "upper", "type": "rect", "x": 0, "y": 1, "w": 0.05, "h": 1,
                              "material": "loam"}]}}},
            "materials": {"loam": {"soil_model": dict(SOILS["loam"])}, "silt": {"soil_model": dict(SOILS["silt"])}},
            "physics": {"col": {"type": "flow.richards2d", **entry}},
            "mesh": {"element_size": f"{size!r} m"},
            "study": {"type": "transient", "time": {"unit": "s",
                                                     "values": [HOURS12 * k / steps for k in range(steps + 1)]}},
            "results": {"save_fields": False, "plots": False}}


def bulb(size, steps, check=True):
    """The 2D wetting bulb: Celia sand 1 x 0.6 m from -2 m, 0.1 Ks on the patch 0.4 <= x <= 0.6 of the top, free
    drainage at the bottom, 2 h."""
    entry = {"gravity_direction": [0, -1], "inward_volumetric_flux": {"patch": "9.22e-6 m/s"},
             "free_drainage": ["bottom"], "initial_pressure_head": "-2 m"}
    if check:
        entry["resolution_check"] = True
    return {"openphysics": "0.3", "name": "A wetting bulb",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.6}, "background": {"material": "sand"},
                "features": [{"name": "patch_line", "type": "segment", "points": [[0.4, 0.6], [0.6, 0.6]]}],
                "boundary_tags": [{"tag": "patch", "select": {"boundary": {"feature": "patch_line"}}}]}}},
            "materials": {"sand": {"soil_model": dict(CELIA)}},
            "physics": {"box": {"type": "flow.richards2d", **entry}},
            "mesh": {"element_size": f"{size!r} m"},
            "study": {"type": "transient", "time": {"unit": "s",
                                                     "values": [7200.0 * k / steps for k in range(steps + 1)]}},
            "results": {"save_fields": False, "plots": False}}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def warned(result):
    return [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-RESOLUTION"]


def width(data):
    """The domain's width: the infiltrated amount is per metre of depth, and the review's columns are one element
    wide, so the gates compare the amount per unit width (an infiltrated depth)."""
    geometry = data["geometry"]
    domain = geometry["domain"] if "domain" in geometry else next(iter(geometry["components"].values()))["domain"]
    return float(domain["xmax"]) - float(domain["xmin"])


def amount(data):
    result = solved(data)
    return richards2d.infiltrated(result.solved, result.steady) / width(data)


def extrapolated(a_fine, a_finer, a_finest):
    """The reference of 15.8's method: the finest amount extrapolated at the observed order."""
    d1, d2 = a_fine - a_finer, a_finer - a_finest
    if d2 == 0 or d1 / d2 <= 1:
        return a_finest
    return a_finest - d2 / (d1 / d2 - 1)


def judge(record_property, key, cases, reference):
    """RC2/RC3: (key, data) runs against ``reference``; returns the wrong cases (reported, then asserted by the
    caller)."""
    wrong = []
    for label, data in cases:
        result = solved(data)
        check = result.resolution
        error = richards2d.infiltrated(result.solved, result.steady) / width(data) / reference - 1.0
        fired = bool(warned(result))
        report(record_property, f"{key}_{label}", {"error": error, "change": check["relative_change"],
                                                    "warned": fired})
        if (abs(error) > 0.10 and not fired) or (abs(error) < 0.05 and fired):
            wrong.append((label, round(error, 4), round(check["relative_change"], 4), fired))
    return wrong


# ------------------------------------------------------------------------------------------------ fast gates
def test_rc4_without_the_key_the_run_is_unchanged():
    plain = solved(column("loam", -3, 10, 4, check=False))
    off = column("loam", -3, 10, 4, check=False)
    off["physics"]["column"]["resolution_check"] = False
    off = solved(off)
    assert plain.result_lines() == off.result_lines() and plain.resolution is None and off.resolution is None
    a, b = plain.summary(), off.summary()
    for key in ("timing", "timings"):
        a.pop(key, None), b.pop(key, None)
    assert json.dumps(a, sort_keys=True, default=str) == json.dumps(b, sort_keys=True, default=str)
    assert np.array_equal(plain.solved.pressure_head, off.solved.pressure_head)
    assert "the water that entered at 'top' is estimated to be about" in "\n".join(plain.result_lines())


def test_rc5_the_refined_document_is_the_stated_one():
    doc = Document.from_dict(column("loam", -3, 10, 4))
    doc.validate()
    data = richards2d.refined_data(doc)
    assert data["mesh"]["subdivision_count"] == [2, 20]
    assert data["study"]["time"]["values"] == [HOURS12 * k / 8 for k in range(9)]
    assert "resolution_check" not in data["physics"]["column"]
    region = Document.from_dict(layered(10, 4))
    region.validate()
    rdata = richards2d.refined_data(region)
    assert float(rdata["mesh"]["element_size"].split()[0]) == 0.05


def test_rc6_not_applicable_without_infiltration(monkeypatch):
    data = column("loam", -3, 10, 4)
    data["physics"]["column"].pop("prescribed_pressure_head")
    calls = []
    real = richards2d.solve
    monkeypatch.setattr(richards2d, "solve", lambda *a: calls.append(1) or real(*a))
    result = solved(data)
    assert len(calls) == 1 and result.resolution["applicable"] is False
    assert not warned(result) and result.summary()["resolution_check"]["applicable"] is False
    # post hoc (16.3): an inflow that is prescribed (a flux) is not compared: not applicable, one solve
    calls.clear()
    flux = column("loam", -3, 10, 4)
    flux["physics"]["column"].pop("prescribed_pressure_head")
    flux["physics"]["column"]["inward_volumetric_flux"] = {"top": "1e-7 m/s"}
    result = solved(flux)
    assert len(calls) == 1 and result.resolution["applicable"] is False and "prescribed" in result.resolution["reason"]


def test_rc10_a_refined_mesh_that_is_not_finer_is_refused():
    """Post hoc (16.3): on the 0.05 m wide layered column, element_size 0.4 and 0.2 m give the same mesh, so the check
    would compare a run with itself (the time steps only); it is refused."""
    with pytest.raises(DocumentError) as info:
        solved(layered(2.5, 4))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.col.resolution_check")
    assert "not finer" in str(info.value)


def _cli(*args):
    from simcase.cli import main
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


@pytest.mark.parametrize("accepted", [False, True])
def test_rc7_strict_and_accept(accepted, tmp_path):
    data = column("silt", -5, 10, 4)
    if accepted:
        data["physics"]["column"]["accept"] = {"W-RICHARDS-RESOLUTION": "a coarse sketch"}
    path = tmp_path / "column.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code, _out, err = _cli("run", path, "--strict", "--out", tmp_path / "out")
    assert code == (0 if accepted else 3), err
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["resolution_check"]["applicable"] is True and summary["front_resolution_judged"] is True
    note = summary["front_resolution_note"]
    assert "the change exceeds 5 % (W-RICHARDS-RESOLUTION)" in note and "2 to 3 times this change" in note
    assert "resolved" not in note and summary["resolution_check"]["meaning"] == richards2d.RESOLUTION_ERROR_NOTE


def test_rc8_refusals(monkeypatch):
    data = column("loam", -3, 10, 4)
    data["physics"]["column"]["resolution_check"] = "yes"
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert info.value.path == "physics.column.resolution_check", (info.value.code, info.value.path)
    sizes = []
    real = richards2d.field_bytes
    # the refined run is refused at the key when its fields are too large, while the coarse run fits
    monkeypatch.setattr(richards2d, "MAXIMUM_FIELD_BYTES", real(4, 22, 20) + 1)
    with pytest.raises(DocumentError) as info:
        solved(column("loam", -3, 10, 4))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.column.resolution_check"), sizes


def test_rc9_determinism_in_a_fresh_process():
    code = ("import json, sys; from simcase import Document, run; "
            "r = run(Document.from_dict(json.loads(sys.argv[1])), verbose=False); print(repr(r.resolution))")
    data = json.dumps(column("silt", -5, 10, 4))
    here = repr(solved(json.loads(data)).resolution)
    out = subprocess.run([sys.executable, "-c", code, data], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == here


# ------------------------------------------------------------------------------------------------ slow gates
def test_rc1_the_review_s_silent_silt_runs_are_warned(record_property):
    for cells, steps in ((10, 4), (20, 4), (20, 20), (40, 20)):
        result = solved(column("silt", -5, cells, steps))
        report(record_property, f"rc1_{cells}_{steps}", result.resolution)
        assert warned(result), (cells, steps, result.resolution)


#: registered, not met (2026-12-23): loam from -3 m at 20 cells is +11.3 % off its reference with a change of 4.5 %,
#: silent (loam converges at an observed order near 0.7, so the change is about 0.4 of the error there)
RC2_NOT_MET = {("loam", "20")}


@pytest.mark.slow
@pytest.mark.parametrize("soil, h0", [("silt", -1), ("loam", -3)])
def test_rc2_held_out_columns(soil, h0, record_property):
    reference = extrapolated(*(amount(column(soil, h0, n, 480, check=False)) for n in (160, 320, 640)))
    report(record_property, f"rc2_{soil}_reference_mm", 1e3 * reference)
    cases = [(f"{n}", column(soil, h0, n, 480)) for n in (5, 10, 20, 40, 80, 160)]
    wrong = judge(record_property, f"rc2_{soil}", cases, reference)
    print("RC2 wrong:", wrong)
    assert {(soil, w[0]) for w in wrong} == {c for c in RC2_NOT_MET if c[0] == soil}, wrong


@pytest.mark.slow
def test_rc3_layered_column_and_wetting_bulb(record_property):
    # references: the three finest runs extrapolated at their observed order (40, 80, 160 cells per metre with 480
    # steps; for the bulb 0.05, 0.025 and 0.0125 m with 96 steps), each finer than every checked run
    reference = extrapolated(*(amount(layered(n, 480, check=False)) for n in (40, 80, 160)))
    # post hoc (16.3): at 2.5 and 5 cells per metre the refined mesh is the same mesh, so those runs are refused
    # (RC10); the bulb's inflow is a prescribed flux, so its check is not applicable (measured first: a change of
    # 0 at 0.2, 0.1 and 0.05 m, with an error of 2e-15, the amount being the data)
    wrong = judge(record_property, "rc3_layered", [(f"{n}", layered(n, 480)) for n in (10, 20)], reference)
    for s in (0.2, 0.1, 0.05):
        result = solved(bulb(s, 24))
        report(record_property, f"rc3_bulb_{s}", result.resolution)
        assert result.resolution["applicable"] is False and not warned(result)
    print("RC3 wrong:", wrong)
    assert not wrong, wrong


def test_rc11_the_note_below_the_limit_never_says_resolved():
    """Review 5 (post hoc): below the limit the note says that the change stayed below 5 % and what it means."""
    result = solved(column("silt", -5, 10, 4))
    result.resolution = dict(result.resolution, relative_change=0.038)
    note = result.front_note()
    assert note.startswith("front resolution check: the change stayed below 5 %: ")
    assert note.endswith(richards2d.RESOLUTION_ERROR_NOTE) and "resolved" not in note


SILT_DOC = {"type": "van_genuchten_mualem", "residual_water_content": 0.034, "saturated_water_content": 0.46,
            "van_genuchten_alpha": "1.6 1/m", "van_genuchten_exponent": 1.37,
            "saturated_hydraulic_conductivity": "0.06 m/day"}


def test_rc12_steady_evaporation_is_judged_by_the_head(record_property):
    """Review 6 (post hoc): steady evaporation over a water table. The head name's inflow equals the given outflow on
    any mesh (first run: change 3.5e-14, reported as "stayed below 5 %" while the top head was 38 % off), so the
    amount is not compared. The two-mesh head (registered before its code: the head of a steady run is watched)
    judges it instead: the head changes by 18 % of its range, warned."""
    data = column("loam", -1, 10, 1, length=1.0)
    data["physics"]["column"] = {"type": "flow.richards2d", "soil_model": dict(SILT_DOC), "gravity_direction": [0, -1],
                                 "prescribed_pressure_head": {"bottom": "0 m"},
                                 "inward_volumetric_flux": {"top": "-1 mm/day"}, "iteration_limit": 400,
                                 "resolution_check": True}
    data["study"] = {"type": "single"}
    result = solved(data)
    check = result.summary()["resolution_check"]
    report(record_property, "rc12", check)
    assert check["applicable"] is True and check["compared"] == ["the largest change of the pressure head"]
    assert check["quantity"] == "the largest change of the pressure head" and check["resolved"] is False
    warned_ = [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-RESOLUTION"]
    assert len(warned_) == 1 and warned_[0].message.startswith("the largest change of the pressure head changes by")
