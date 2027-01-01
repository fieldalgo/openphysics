"""The time line of a structural study with pairs in contact (cad_document_v17.md section 11.10), against its
measurements (data/cad_time_contact.json): every measured run is under its line, the line holds the measured trend up
to the study time limit, and the estimate before meshing takes it for a contact pair only."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_limits, cad_study

DATA = json.loads((Path(__file__).parent / "data" / "cad_time_contact.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("run", DATA["runs"], ids=lambda r: f"{r['model'][:12]} h={r['h_mm']}")
def test_every_measured_contact_run_is_under_its_line(run):
    kind = "structural" if run["element_order"] == 1 else "structural_p2"
    assert run["run_s"] <= cad_limits.time_s([kind], run["tetrahedra"], contact=True)


def test_at_order_2_the_line_is_over_the_slower_route_at_each_measured_size():
    """Before meshing the route of an order 2 contact solve (the factor, or the iteration without it) is not known,
    so the line is above the slower of the two at each size, and above the order 2 structure's without contact."""
    runs = [r for r in DATA["runs"] if r["element_order"] == 2]
    assert {r["route"] for r in runs} == {"factor", "iteration"}
    for tets in {r["tetrahedra"] for r in runs}:
        slower = max(r["run_s"] for r in runs if r["tetrahedra"] == tets)
        assert slower <= cad_limits.time_s(["structural_p2"], tets, contact=True)
    assert cad_limits.TIME_SLOPE_CONTACT_P2 > max(cad_limits.TIME_SLOPES_P2["structural_p2"], cad_limits.TIME_SLOPE_P2_AMG)


def test_the_line_holds_the_measured_trend_up_to_the_time_limit():
    """The slowest model's runs over 5,000 tetrahedra follow time - base ~ T^k; where that trend reaches the study time
    limit, the line is at or above it, so a run the trend puts over the limit is warned of."""
    runs = [r for r in DATA["runs"] if r["tetrahedra"] > 5000 and r["model"].startswith("two blocks")
            and r["element_order"] == 1]
    t = np.array([r["tetrahedra"] for r in runs], dtype=float)
    s = np.array([r["run_s"] for r in runs]) - cad_limits.TIME_BASE_S
    k, c = np.polyfit(np.log(t), np.log(s), 1)
    reach = math.exp((math.log(cad_study.TIME_LIMIT_S - cad_limits.TIME_BASE_S) - c) / k)
    assert 1.2 < k < 1.6
    assert cad_limits.time_s(["structural"], reach, contact=True) >= cad_study.TIME_LIMIT_S
    assert cad_limits.TIME_SLOPE_CONTACT > cad_limits.TIME_SLOPES["structural"]


def test_only_a_structure_in_contact_takes_a_contact_line():
    plain = cad_limits.time_s(["structural"], 100_000)
    assert cad_limits.time_s(["structural"], 100_000, contact=True) > plain
    assert cad_limits.time_s(["steady_heat"], 100_000, contact=True) == cad_limits.time_s(["steady_heat"], 100_000)
    order2 = cad_limits.time_s(["structural_p2"], 100_000, contact=True)
    assert order2 == pytest.approx(cad_limits.TIME_BASE_S + cad_limits.TIME_SLOPE_CONTACT_P2 * 100)


def test_the_order_2_contact_line_stands_with_pyamg_or_without(monkeypatch):
    from simcase.studio import cad_structure_p2
    lines = set()
    for route in ("amg", "diagonal"):
        monkeypatch.setattr(cad_structure_p2, "preconditioner", lambda route=route: route)
        lines.add(cad_limits.time_s(["structural_p2"], 50_000, contact=True))
    assert len(lines) == 1


def test_the_estimate_takes_the_contact_line_for_a_pair_in_contact(native):
    import test_studio_cad_v17_contact as T
    times = {}
    for state in ("contact", "separated"):
        doc = T.document([{"bodies": T.PAIR, "state": state}], studies=[T.STRUCTURAL])
        out = cad_study.estimate(doc, study="study91", h_mm=1.0)
        assert out.get("ok"), out
        times[state] = out["time_s"], out["tetrahedra"]
    (contact, tets), (separated, same) = times["contact"], times["separated"]
    assert tets == same and contact > separated
    ratio = (contact - cad_limits.TIME_BASE_S) / (separated - cad_limits.TIME_BASE_S)
    assert ratio == pytest.approx(cad_limits.TIME_SLOPE_CONTACT / cad_limits.TIME_SLOPES["structural"], rel=0.02)


@pytest.fixture
def native():
    import cad_worker
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
