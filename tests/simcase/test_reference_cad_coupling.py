# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 7b cases CA1 and C3F: the stored independent 3D references, read from their records.

The records (reference_values/skfem/cad_coupling_series_assembly.json and cad_coupling_three_fields.json,
written by studies/cad_coupling_reference_values.py) hold contract version 14's Picard loop written
independently in scikit-fem 12.0.2 (BSD-3-Clause): P1 tetrahedra on scikit-fem's own structured mesh, per
backward Euler interval electric, Joule heat, heat (with the thermoelastic heat and rho c_eps for C3F) and,
for C3F, the elastic solve of the held body. No reference tool is imported here.

This module checks each record against the closed forms the corpus registers (backward Euler's recursion of
R1, the current sigma(T) A dV / L, the held body's stress and stored heat) and owns the comparison of a product
run with a record (compare_run), which the stage 7b runner (test_cad_coupling_runner.py) calls.
"""
import json
from pathlib import Path

import cad_coupling_oracle as O
import numpy as np
import pytest
from reference_loader import load_reference

HERE = Path(__file__).resolve().parent
CA1 = load_reference(HERE / "reference_values" / "skfem" / "cad_coupling_series_assembly.json")
C3F = load_reference(HERE / "reference_values" / "skfem" / "cad_coupling_three_fields.json")
RECORDS = {"CA1": CA1, "C3F": C3F}
CORPUS = json.loads((HERE / "cad_coupling_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}


def r1_params(cid):
    inputs = RECORDS[cid].record["inputs"]
    box = inputs["geometry_m"]["box"]
    rho_c = inputs["rho_c_J_per_m3_K"]
    if cid == "C3F":
        el = inputs["elastic"]
        rho_c = O.strain_capacity({"E": el["E"], "nu": el["nu"], "alpha": el["alpha"], "T0": el["T_ref"],
                                   "rho_c": rho_c})
    return {"sigma0": 1e5, "gamma": 0.01, "dV": inputs["volts"], "L": box[0], "A": box[1] * box[2],
            "rho_c": rho_c, "vol": box[0] * box[1] * box[2], "T0": 300.0, "t": inputs["time"]["end_s"]}


@pytest.mark.parametrize("cid", ["CA1", "C3F"])
def test_record_provenance(cid):
    record = RECORDS[cid].record
    assert record["consumers"] == ["tests/simcase/test_reference_cad_coupling.py"]
    assert [(r["tool"], r["version"], r["license"]) for r in record["references"]] == \
        [("scikit-fem", "12.0.2", "BSD-3-Clause")]
    assert all(r["independence"]["product_loaded"] is False for r in record["references"])
    assert record["generator"]["path"] == "studies/cad_coupling_reference_values.py"
    assert record["generator"]["command"].endswith(f"--case {cid} --write OUTPUT_DIR")
    assert record["inputs"]["sigma_table"] == CORPUS["tables"]["sigma_up"]
    assert record["reference_self_check"][0] == "two runs in one process: bit for bit identical"


def test_inputs_are_the_cases():
    """The records' inputs are CA1's and C3F's: the volts, the time grid and the coupling tolerance."""
    for cid in ("CA1", "C3F"):
        inputs = RECORDS[cid].record["inputs"]
        (run,) = [s for s in CASES[cid]["steps"] if s["op"] == "run"]
        study = run["study"] if cid == "CA1" else run["also_studies"][0]
        assert inputs["time"] == {"end_s": study["time"]["end_s"], "steps": study["time"]["steps"]}
        assert inputs["coupling"]["tolerance_k"] == study["coupling"]["tolerance_k"]
        volts = [s["volts"] for s in CASES[cid]["steps"] if s["op"] == "set_condition" and s["kind"] == "potential"]
        assert inputs["volts"] == max(volts) and min(volts) == 0.0
    el = RECORDS["C3F"].record["inputs"]["elastic"]
    syn = CORPUS["materials"]["synthetic"]
    assert (el["E"], el["nu"], el["alpha"]) == (syn["young_modulus"], syn["poisson_ratio"], syn["thermal_expansion"])
    assert RECORDS["C3F"].record["inputs"]["rho_c_J_per_m3_K"] == syn["density"] * syn["specific_heat"]


@pytest.mark.parametrize("cid", ["CA1", "C3F"])
def test_the_3d_loop_matches_r1(cid):
    """A uniform temperature: the 3D loop equals backward Euler's recursion of R1 within 1e-8 K at every
    interval (the loop stops at 1e-9 K), is uniform within 1e-9 K, and its current is sigma(T) A dV / L."""
    a, p = RECORDS[cid].arrays, r1_params(cid)
    steps = len(a["time_s"])
    for n in range(steps):
        want = O.uniform_joule_be_temperature({**p, "t": a["time_s"][n], "steps": n + 1})
        assert abs(a["T_mean"][n] - want) <= 1e-8, (n, a["T_mean"][n], want)
    assert np.max(a["T_max"] - a["T_min"]) <= 1e-9
    for n in range(steps):
        i = O.uniform_joule_current({**p, "T": a["T_mean"][n]})
        assert a["current_A"][n] == pytest.approx(i, rel=1e-9)
        assert a["power_W"][n] == pytest.approx(i * p["dV"], rel=1e-9)
    assert np.all(a["iterations"] >= 2) and np.all(a["temperature_change_K"] <= 1e-9)
    assert np.all(a["conductivity_change_rel"] <= 1e-8)
    assert a["stored_J"][-1] == pytest.approx(p["rho_c"] * p["vol"] * (a["T_mean"][-1] - 300.0), rel=1e-9)


def test_the_held_body():
    """C3F: every face held, so tr eps = 0: no thermoelastic heat, displacement at rounding, and the stress
    trace -3 beta theta (beta = E alpha / (1 - 2 nu))."""
    a = C3F.arrays
    el = C3F.record["inputs"]["elastic"]
    beta = O.beta({"E": el["E"], "nu": el["nu"], "alpha": el["alpha"]})
    assert np.max(np.abs(a["thermoelastic_W"])) <= 1e-12
    assert np.max(a["u_max_m"]) <= 1e-15
    np.testing.assert_allclose(a["stress_trace_mean_Pa"], -3 * beta * (a["T_mean"] - el["T_ref"]), rtol=1e-9)


def compare_run(cid, temperature_k, current_a):
    """A product run of CA1 or C3F against its record at the end time: the temperature within 1e-6 K (the
    case's own tolerance against R1) and the current within 1e-8 relative. Returns the differences."""
    a = RECORDS[cid].arrays
    dt, di = temperature_k - a["T_mean"][-1], current_a / a["current_A"][-1] - 1
    assert abs(dt) <= 1e-6 and abs(di) <= 1e-8, (cid, dt, di)
    return dt, di


def test_compare_run_accepts_the_record_itself():
    for cid, rec in RECORDS.items():
        assert compare_run(cid, rec.arrays["T_mean"][-1], rec.arrays["current_A"][-1]) == (0.0, 0.0)
