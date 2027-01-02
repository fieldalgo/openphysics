# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The falling magnet (em.moving_conductor3d), from its stored record: the criteria that were met, recomputed.

The record holds the kind's drag at L1 (one solve took 9-13 minutes and 8.7 GB when it was made; about a minute and 2.8 GB since), so no test solves it. Registered
and not met, and therefore not asserted here: M1 (the field in the pipe wall), M3 (the predicted speed against the
measured one: -21.4 % at n = 1) and M8 (the drag against a closed form: +3.4, +5.3, +7.0 %). M2 (mesh convergence) was
not decidable: the finest mesh did not fit in memory.
"""
from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
RECORD = json.loads((Path(__file__).with_name("moving_conductor3d_falling_magnet_record.json")).read_text("utf-8"))
EXAMPLE = ROOT / "examples" / "simcase" / "moving_conductor3d_falling_magnet.json"
PAGE = ROOT / "docs/packages/simcase/em_moving_conductor3d.md"
PAGE_KO = ROOT / "docs/locales/ko/pages/packages/simcase/em_moving_conductor3d.md"
_spec = importlib.util.spec_from_file_location("falling_magnet_fall", ROOT / "examples" / "simcase"
                                               / "moving_conductor3d_falling_magnet_fall.py")
FALL = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(FALL)
MASS, G = RECORD["inputs"]["mass_kg_per_magnet"], RECORD["inputs"]["g"]


def test_the_example_holds_the_records_numbers():
    inputs = RECORD["inputs"]
    assert (FALL.MASS, FALL.G, FALL.PIPE_LENGTH) == (MASS, G, inputs["pipe_length_m"])
    assert FALL.STORED == {r["n"]: (inputs["T_measured_s"][str(r["n"])], tuple(r["speeds"]), tuple(r["drags"]))
                           for r in RECORD["M7"]}


def test_m5_the_drag_is_linear_in_the_speed():
    (n1,) = [r for r in RECORD["M7"] if r["n"] == 1]
    F = dict(zip(n1["speeds"], n1["drags"]))
    v = RECORD["inputs"]["v_measured_m_per_s"]["1"]
    q = F[2 * v] / F[v] - 2
    assert abs(q) <= 1e-3                                   # the registered gate
    assert q == pytest.approx(RECORD["M5"]["linearity"], abs=1e-12)


def _worst_against_exact(n, k_exact_factor=1.0):
    """The largest relative difference in v and z between the integrated fall with the linear drag k = F(v_exp)/v_exp
    and the exact solution (built with k times k_exact_factor)."""
    (row,) = [r for r in RECORD["M7"] if r["n"] == n]
    speeds = row["speeds"]
    k = row["drags"][2] / speeds[2]
    f = FALL.fall(n * MASS, speeds, [k * v for v in speeds], RECORD["inputs"]["pipe_length_m"], G)
    worst = 0.0
    for t, (v, z) in f["samples"].items():
        ve, ze = FALL.linear_exact(k * k_exact_factor, n * MASS, t, G)
        worst = max(worst, abs(v / ve - 1), abs(z / ze - 1))
    return worst


@pytest.mark.parametrize("n", [1, 2, 3])
def test_m7_the_fall_with_the_linear_drag_against_the_exact_solution(n):
    assert _worst_against_exact(n) <= 1e-6                  # the registered gate


@pytest.mark.parametrize("n", [1, 2, 3])
def test_m7_control_a_drag_1e_5_off_breaks_the_gate(n):
    assert _worst_against_exact(n, k_exact_factor=1 + 1e-5) > 1e-6


@pytest.mark.parametrize("n", [1, 2, 3])
def test_the_fall_time_with_the_stored_drags_is_the_recorded_one(n):
    """Reported, not a criterion: T_pred from the kind's four drags (the page's table)."""
    (row,) = [r for r in RECORD["M7"] if r["n"] == n]
    f = FALL.fall(n * MASS, row["speeds"], row["drags"], RECORD["inputs"]["pipe_length_m"], G)
    assert f["T"] == pytest.approx(row["T_pred"], rel=1e-8)


def test_m6_the_pages_ratio_is_the_records():
    # Not a validation. M6 is met as registered (+9.0 % against a 10 % gate) only through an error of the model: the
    # box's side faces, 6 mm outside the pipe, add more drag at n = 2 than at n = 1. The closed form of the free
    # magnet gives v(2)/v(1) = 0.9596, +10.9 % against the measured 0.865, outside the gate.
    ratio = RECORD["M6"]["ratio_2_1"]
    for page in (PAGE, PAGE_KO):
        assert re.search(rf"\b{ratio:.3f}\b", page.read_text("utf-8")), page


def test_the_example_validates_and_meshes_to_the_recorded_size():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    from simcase import Document
    from simcase.em_moving_conductor3d import build_moving_conductor3d_mesh
    import numpy as np
    doc = Document.load(EXAMPLE)
    doc.validate()
    built = build_moving_conductor3d_mesh(doc)
    tets = np.sort(np.asarray(built.mesh.tets), axis=1)
    edges = np.unique(np.concatenate([tets[:, [i, j]] for i in range(4) for j in range(i + 1, 4)]), axis=0)
    (n1,) = [r for r in RECORD["M3"] if r["n"] == 1]
    # Within 1 %: the record's mesh is of 2026-12-24, before meshloom changed where it puts points; the present one
    # gives 171161 and 203006 for the record's 171407 and 203295.
    assert (int(built.mesh.num_tets), len(edges)) == pytest.approx((n1["tets"], n1["edges"]), rel=0.01)
