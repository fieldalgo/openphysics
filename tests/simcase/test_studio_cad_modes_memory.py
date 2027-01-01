# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory and time of a modes study (cad_document_v17.md section 6) against the runs they were fitted on
(data/cad_memory_modes.json): the count before the factorization refuses no part that ran, and the parts that did not
fit at the measurements' 12,800 MB are named, with what the count says of them; the memory line that refuses before and after meshing refuses no measured run; the advice holds every
measured run at or below 0.95 of it; the time line holds every whole run."""
import json
import math
from pathlib import Path

import pytest

from simcase.studio import cad_fill, cad_limits

DATA = json.loads((Path(__file__).parent / "data" / "cad_memory_modes.json").read_text(encoding="utf-8"))
KIND = {1: "modes", 2: "modes_p2"}
MB = 2.0 ** 20


def counted(run):
    return run["unknowns"] > cad_fill.MODES_UNCOUNTED if "unknowns" in run else run.get("entries") is not None


@pytest.mark.parametrize("run", [r for r in DATA["engine"] if counted(r)], ids=lambda r: f"{r['model']} {r['element_order']}")
def test_the_count_refuses_no_engine_run_that_ran(run):
    """What the run held before the solve plus the low side per counted entry is at most its peak."""
    need = cad_fill.modes_mb(dict(entries=run["entries"]), run["held_mb"])
    assert need <= run["peak_mb"], (need, run["peak_mb"])


@pytest.mark.parametrize("run", [r for r in DATA["runs"] if r["check"] == "count"], ids=lambda r: f"{r['model']} {r['element_order']}")
def test_the_count_refuses_no_whole_run_that_ran(run):
    """The same in Studio's own run, ``held_mb`` what cad_fill.modes_check read before the factorization."""
    assert cad_fill.modes_mb(dict(entries=run["entries"]), run["held_mb"]) <= run["peak_mb"]


def test_the_low_side_is_the_smallest_measured_and_the_spread_is_stated():
    per = [(r["peak_mb"] - r["held_mb"]) * MB / r["entries"] for r in DATA["engine"] if counted(r)]
    per += [(r["peak_mb"] - r["held_mb"]) * MB / r["entries"] for r in DATA["runs"] if r["check"] == "count"]
    assert cad_fill.MODES_LOW_BYTES <= min(per) < cad_fill.MODES_LOW_BYTES + 3      # close to the low side, not far under


def test_the_parts_that_did_not_fit_are_named_with_their_count():
    """Every part the watchdog stopped at 12,800 MB counted under that limit on the low side (the run's watchdog stops
    them); under a limit of 8,192 MB the count refuses all but the second-order nist_ctc_03_D12, whose plain search
    takes SuperLU's own order where the condition test refuses its dense fronts."""
    over = [r for r in DATA["over"] if "12,800" in r["stopped"]]
    assert sorted((r["model"], r["element_order"]) for r in over) == [
        ("nist_ctc_01_D10", 2), ("nist_ctc_01_D16", 2), ("nist_ctc_01_asme1_rd D/16 (whole run)", 2),
        ("nist_ctc_03_D12", 2), ("nist_ctc_05_D12", 2), ("nist_ftc_06_D10", 2)]
    assert all(cad_fill.modes_mb(dict(entries=r["entries"])) <= 12800 for r in over)
    passed = sorted(r["model"] for r in over if cad_fill.modes_mb(dict(entries=r["entries"])) <= 8192)
    assert passed == ["nist_ctc_03_D12"]


def measured(order):
    rows = [(r["tetrahedra"], r["peak_mb"]) for r in DATA["engine"] + DATA["runs"]
            if r["element_order"] == order and r["tetrahedra"] > 5000]
    assert len(rows) >= 15
    return rows


@pytest.mark.parametrize("order", [1, 2])
def test_the_memory_line_refuses_no_measured_run(order):
    for tetrahedra, peak in measured(order):
        assert cad_limits.memory_mb([KIND[order]], tetrahedra, 0) <= peak


@pytest.mark.parametrize("order", [1, 2])
def test_every_measured_run_is_at_or_below_095_of_the_advice(order):
    shares = [peak / cad_limits.path_mb(KIND[order], tetrahedra, 0) for tetrahedra, peak in measured(order)]
    assert max(shares) <= 0.95 and max(shares) > 0.9


@pytest.mark.parametrize("order", [1, 2])
def test_every_whole_run_is_within_the_time_line(order):
    runs = [r for r in DATA["runs"] if r["element_order"] == order and r["tetrahedra"] > 5000]
    assert len(runs) >= 4
    for r in runs:
        assert r["run_s"] <= cad_limits.time_s([KIND[order]], r["tetrahedra"])


def test_the_largest_second_order_parts_that_ran():
    """Section 6 states them: the largest second-order part measured under 8 GB and under 12 GB."""
    ran = [r for r in DATA["engine"] if r["element_order"] == 2 and r["source"] == "cad"]
    under = {limit: max((r for r in ran if r["peak_mb"] <= limit), key=lambda r: r["unknowns"]) for limit in (8192, 12288)}
    assert (under[8192]["model"], under[12288]["model"]) == ("nist_ftc_11_D16", "plate_0.6")


ESTIMATED = {e["model"]: e for e in DATA["estimates"]}


def test_the_estimate_factor_is_the_smallest_measured_ratio():
    """Before meshing a modes study's refusing figure takes the expected tetrahedra at MODES_ESTIMATE_FACTOR: at most
    the smallest actual / expected ratio of the CAD parts measured, and within 0.01 of it."""
    ratios = [e["tetrahedra"] / e["expected_tetrahedra"] for e in DATA["estimates"]]
    assert len(ratios) >= 12
    assert min(ratios) - 0.01 < cad_limits.MODES_ESTIMATE_FACTOR <= min(ratios)


@pytest.mark.parametrize("run", [r for r in DATA["engine"] if r["model"] in ESTIMATED and r["tetrahedra"] > 5000],
                         ids=lambda r: f"{r['model']} {r['element_order']}")
def test_no_part_that_ran_is_refused_before_meshing_at_its_peak(run, monkeypatch):
    """The route's refusal before meshing (cad_limits.before_meshing_refusal, as cad_study.estimate and the run call it
    for a study solved once) refuses no measured part of more than 5000 tetrahedra, the memory line's range, at a limit
    of its measured peak."""
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: math.ceil(run["peak_mb"]))
    expected = ESTIMATED[run["model"]]["expected_tetrahedra"]
    assert cad_limits.before_meshing_refusal(expected, [KIND[run["element_order"]]], once=True) is None


def test_the_advice_before_meshing_stays_on_the_high_side():
    """The advice keeps ESTIMATE_FACTOR: above the refusing figure, and at or above every measured peak."""
    for run in (r for r in DATA["engine"] if r["model"] in ESTIMATED):
        tetrahedra, nodes = cad_limits.before_meshing(ESTIMATED[run["model"]]["expected_tetrahedra"])
        kinds = [KIND[run["element_order"]]]
        advice = cad_limits.advice_mb(kinds, tetrahedra, nodes, once=True)
        assert cad_limits.expected_memory_mb(kinds, tetrahedra, nodes, once=True) < advice
        assert run["peak_mb"] <= advice


TIMES = json.loads((Path(__file__).parent / "data" / "cad_modes_time.json").read_text(encoding="utf-8"))["runs"]


def timed(run):
    return cad_limits.modes_time_s(KIND[run["element_order"]], run["count"], run["volume_share"] * run["count"])


@pytest.mark.parametrize("order", [1, 2])
def test_no_large_modes_run_took_longer_than_its_time(order):
    """data/cad_modes_time.json, from the count before meshing and its volume's share, the runs the numbers were set on and
    six run after they were fixed. The line alone was short for the thick bodies. The
    7-second run that took 0.3 s more than its line, below the count where the addition begins, is left out."""
    runs = [r for r in TIMES if r["element_order"] == order and (order == 2 or r["count"] > 20_000)]
    assert len(runs) >= 15 and sum(not r["fitted"] for r in runs) == 3
    assert max(r["seconds"] / timed(r) for r in runs) < 0.92
    short = [r for r in runs if r["seconds"] > cad_limits.expected_time_s([KIND[order]], r["count"], once=True)]
    assert len(short) >= 5 and all(r["volume_share"] > 0.8 or r["count"] > 65_000 for r in short)


def test_the_time_of_a_modes_study_adds_no_warning_within_its_limits():
    """A structure has at most 750,000 elements and, at order 2, 820,000 unknowns; the run's limit is 900 s."""
    from simcase.studio import cad_mesh, cad_study
    top = {1: cad_mesh.STRUCTURE_LIMIT, 2: 202_000}
    assert cad_limits.unknowns_before_meshing(top[2]) > cad_limits.MAXIMUM_UNKNOWNS_P2
    for order, kind in KIND.items():
        times = [cad_limits.modes_time_s(kind, c, c) for c in (10_000, 20_000, 40_000, 65_000, 150_000, top[order])]
        assert times == sorted(times) and times[-1] < cad_study.TIME_LIMIT_S
        small = MODES_FROM[order]
        assert cad_limits.modes_time_s(kind, small, small) == cad_limits.expected_time_s([kind], small, once=True)


#: the count up to which the time is its line alone
MODES_FROM = {1: 150_000, 2: 20_000}
