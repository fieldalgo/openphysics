# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The expected wall time of a Studio CAD run (cad_limits.time_s, cad_document_v12.md sections 8 and 15): every
measured run at or below its line, the step term from runs of 40 and 100 steps, and the sum over the solves of
a Joule or thermo-structural run."""
import json
from pathlib import Path

import pytest

from simcase.studio import cad_limits

HERE = Path(__file__).parent / "data"
BASE = json.loads((HERE / "cad_memory_calibration.json").read_text())["runs"]
MORE = json.loads((HERE / "cad_time_calibration.json").read_text())["runs"]
PARTS = json.loads((HERE / "cad_time_public_parts.json").read_text())
#: the solves of the base runs' kinds (the cantilevers are structural runs)
SOLVES = {"steady_heat": ["steady_heat"], "transient_heat": ["transient_heat"], "electric": ["electric"],
          "structural": ["structural"], "cantilever": ["structural"]}


def model(run):
    solves = run.get("solves") or SOLVES[run["kind"]]
    steps = run.get("steps", cad_limits.CALIBRATED_STEPS if "transient_heat" in solves else 0)
    return cad_limits.time_s(solves, run["tetrahedra"], steps)


@pytest.mark.parametrize("run", BASE + MORE, ids=lambda r: f"{r['fixture']}-{r['h']}-{r['kind']}-{r.get('steps', '')}")
def test_every_measured_run_is_at_or_below_its_line(run):
    assert run["seconds"] <= model(run), (run, model(run))


def test_the_measurements_cover_the_step_term_and_the_coupled_runs():
    steps = {(r["fixture"], r["steps"]) for r in MORE if r["kind"] == "transient_heat"}
    assert steps == {(f, s) for f in ("plate", "bimetal", "beam") for s in (40, 100)}
    assert {r["kind"] for r in MORE} >= {"joule", "joule_transient", "thermo_structural", "thermo_transient"}


def test_the_step_term_is_the_largest_measured_increase_rounded_up():
    ten = {r["fixture"]: r for r in BASE if r["kind"] == "transient_heat" and r["h"] == 1.0}
    rates = [(r["seconds"] - ten[r["fixture"]]["seconds"]) / (r["tetrahedra"] / 1000 * (r["steps"] - 10))
             for r in MORE if r["kind"] == "transient_heat"]
    assert max(rates) <= cad_limits.TIME_STEP_SLOPE < max(rates) + 0.001


def test_the_time_sums_the_solves_and_counts_only_steps_beyond_ten():
    assert cad_limits.time_s(["electric", "steady_heat"], 1000) == pytest.approx(2.2 + 0.281 + 0.298)
    ten = cad_limits.time_s(["transient_heat"], 2000, 10)
    assert cad_limits.time_s(["transient_heat"], 2000, 5) == ten
    assert cad_limits.time_s(["transient_heat"], 2000, 110) == pytest.approx(ten + 0.001 * 2 * 100)
    assert cad_limits.time_s(["steady_heat"], 2000, 110) == cad_limits.time_s(["steady_heat"], 2000)


def test_the_public_parts_are_at_or_below_their_lines():
    assert [r for r in PARTS["runs"] if r["seconds"] > cad_limits.time_s([r["solve"]], r["tetrahedra"])] == []
    assert all(r["peak_mb"] <= cad_limits.memory_mb([r["solve"]], r["tetrahedra"], 0) for r in PARTS["runs"])
    for solve in ("steady_heat", "structural"):               # the slope is the largest measured, rounded up
        need = max((r["seconds"] - cad_limits.TIME_BASE_S) / r["tetrahedra"] * 1000 for r in PARTS["runs"]
                   if r["solve"] == solve and r["tetrahedra"] > 5000)
        assert need <= cad_limits.TIME_SLOPES[solve] < need + 0.001


def test_no_public_part_takes_longer_than_expected_or_is_warned_of_the_time_limit():
    """The expected time from the count before meshing times ``TIME_FACTOR``: every part took less."""
    counted = [r for r in PARTS["runs"] if "count" in r]
    expected = [cad_limits.expected_time_s([r["solve"]], r["count"], once=True) for r in counted]
    assert len(counted) == 56 and cad_limits.TIME_FACTOR == 1.2
    assert max(r["seconds"] / e for r, e in zip(counted, expected)) < 1 and max(expected) < 220
    # a coupled loop or several meshes: the count's own factor
    assert cad_limits.expected_time_s(["structural"], 1000) == cad_limits.time_s(["structural"], 1860)
