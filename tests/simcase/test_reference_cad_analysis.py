# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 4 case X1: the stored independent reference, read from its record.

The record (reference_values/skfem/cad_plate_offset_hole.json, written by
studies/cad_analysis_reference_values.py) holds an independent mesh and solve: the ``gmsh``
executable run as a separate process, its .msh read by gmshio, and scikit-fem 12.0.2
(BSD-3-Clause) quadratic elements at h = 2, 1 and 0.5 mm, extrapolated by the registered
Richardson rule. No reference tool is imported here.

Case X1 of cad_analysis_cases.json: a 40 x 20 x 6 mm plate with a through hole of diameter 8 mm
at (12, 8) mm, k = 15 W/(m K), 300 K on x = 0, 350 K on the hole wall, convection h = 200
W/(m^2 K) to 290 K on z = 6 mm. This module checks the record and its threshold rule,
tau = max(3 e_R, tau_design) with tau_design three times the P1 error at h = 1 mm rounded up to one
significant figure. compare_run is the comparison of a product run with the record, at h = 1 mm
within tau; the stage 4 runner (test_cad_analysis_runner.py, case X1) runs the case and calls it.
"""
import json
import math
from pathlib import Path

import numpy as np
import pytest
from reference_loader import load_reference

HERE = Path(__file__).resolve().parent
RECORD = load_reference(HERE / "reference_values" / "skfem" / "cad_plate_offset_hole.json")
RECORD_PATH = HERE / "reference_values" / "skfem" / "cad_plate_offset_hole.json"
CORPUS = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))
NAMES = ["Q_wall", "Q_left", "Q_end", "T_mean_right"]


def up_one_figure(x):
    e = math.floor(math.log10(x))
    return math.ceil(round(x / 10 ** e, 9)) * 10 ** e


def test_the_corpus_case_names_this_record():
    case = next(c for c in CORPUS["cases"] if c["id"] == "X1")
    step = next(s for s in case["steps"] if s["op"] == "heat")
    ref = next(i for i in step["expect"] if i["quantity"] == "reference")
    assert ref["record"] == "tests/simcase/reference_values/skfem/cad_plate_offset_hole.json"
    assert ref["names"] == NAMES


def test_record_provenance():
    record = RECORD.record
    assert record["consumers"] == ["tests/simcase/test_reference_cad_analysis.py"]
    assert {r["tool"]: r["license"] for r in record["references"]} == {"gmsh": "GPL-2.0-or-later",
                                                                       "scikit-fem": "BSD-3-Clause"}
    assert all(r["independence"]["product_loaded"] is False for r in record["references"])
    assert record["inputs"]["thermal_conductivity_W_per_m_K"] == 15
    assert record["inputs"]["levels_h_mm"] == [2.0, 1.0, 0.5]


@pytest.mark.parametrize("i,name", list(enumerate(NAMES)))
def test_the_threshold_rule(i, name):
    """tau, recomputed from the record's own numbers."""
    arrays, design = RECORD.arrays, RECORD.record["inputs"]["tau_design"][name]
    assert design["tau_design"] == pytest.approx(up_one_figure(3 * design["p1_error"]), rel=1e-12)
    assert arrays["tau"][i] == pytest.approx(max(3 * arrays["e_R"][i], design["tau_design"]), rel=1e-12)
    assert arrays[f"{name}_reference"].shape == (1,)


def test_the_rates_balance_at_every_level():
    levels = np.stack([RECORD.arrays[n] for n in ("Q_wall", "Q_left", "Q_end")])
    assert np.all(np.abs(levels.sum(axis=0)) <= 1e-9 * np.abs(levels).max(axis=0))


def compare_run(measured):
    """A product run of X1 against the record: each named quantity within tau times its scale (|q*|,
    or |q* - 300 K| for the mean temperature), tau = max(3 e_R, tau_design) from the record.
    Returns (name, measured, q*, relative error, tau) for each; raises AssertionError on a miss."""
    rows = []
    for name, got in measured.items():
        i = NAMES.index(name)
        want, tau = float(RECORD.arrays[f"{name}_reference"][0]), float(RECORD.arrays["tau"][i])
        scale = {"|q*|": abs(want), "|q* - 300 K|": abs(want - 300)}[RECORD.record["inputs"]["tau_design"][name]["scale"]]
        relative = abs(got - want) / scale
        assert relative <= tau, (name, got, want, relative, tau)
        rows.append((name, got, want, relative, tau))
    return rows


def test_compare_run_holds_its_threshold():
    """compare_run passes a run at the reference and refuses one just outside tau, for each name."""
    at = {n: float(RECORD.arrays[f"{n}_reference"][0]) for n in NAMES}
    assert [r[3] for r in compare_run(at)] == [0.0] * len(NAMES)
    for i, name in enumerate(NAMES):
        scale = abs(at[name]) if name != "T_mean_right" else abs(at[name] - 300)
        outside = dict(at, **{name: at[name] + 1.01 * float(RECORD.arrays["tau"][i]) * scale})
        with pytest.raises(AssertionError):
            compare_run(outside)
