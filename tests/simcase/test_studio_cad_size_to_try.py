# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A size to try and the counts behind two more limit refusals (cad_document_v16.md sections 21 and 21.2).

The count route, for a count over the limit, counts larger sizes afresh and names the first whose count times the
margin is within the limit; asked again at that size, the route answers within it. Where curved surfaces or small
features set the count, no size is named but a larger curve tolerance, counted too, whose sampled faces a run accepts. The mesher's own cap after meshing and the memory refusal carry the
elements refusal's counts.

The search's logic is tested with a stand-in count; the counts themselves need the CAD worker and the compiled
mesher, and without them those tests are skipped, not passed.
"""
import copy
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cad_enclosure_docs as D  # noqa: E402
import cad_worker  # noqa: E402

from simcase.studio import cad_limits, cad_mesh  # noqa: E402

MARGIN = 1.86


def found(h, estimate, volume, limit=600000, **more):
    return dict(ok=True, estimate=estimate, limit=limit, h_mm=h, tetrahedra=estimate, volume_tetrahedra=volume, **more)


def stand_in(monkeypatch, answer):
    asked = []

    def count(doc, h, tol):
        asked.append((h, tol))
        return answer(h)
    monkeypatch.setattr(cad_mesh, "_count", count)
    return asked


def test_two_digits_up():
    assert [cad_mesh._two_digits_up(x) for x in (6.59, 8.25, 2.0, 0.0123, 147.2, 9.99)] == [6.6, 8.3, 2.0, 0.013, 150.0,
                                                                                           10.0]


def test_the_first_size_is_where_the_count_would_meet_the_limit_at_the_margin(monkeypatch):
    # 1,050,000 at 2 mm, taken as 1 / h³: 600,000 / 1.86 at h = 2 (1,050,000 x 1.86 / 600,000)^(1/3) = 2.965
    first = 2 * (1050000 * MARGIN / 600000) ** (1 / 3)
    asked = stand_in(monkeypatch, lambda h: found(h, 300000, 200000))
    got = cad_mesh.size_to_try({}, found(2.0, 1050000, 1000000), 0.2, MARGIN)
    assert math.isclose(first, 2.965, rel_tol=1e-3) and asked == [(3.0, 0.2)]
    assert got == {"suggested_h_mm": 3.0, "suggested_estimate": 300000}


def test_a_size_that_does_not_fit_is_followed_by_a_larger_one(monkeypatch):
    # a thin plate: its walls, not its volume, set the count, which falls slower than 1 / h³
    asked = stand_in(monkeypatch, lambda h: found(h, 400000 if h < 4 else 250000, 30000))
    got = cad_mesh.size_to_try({}, found(2.0, 1050000, 84000, graded_share=0.007), None, MARGIN)
    assert [h for h, _ in asked] == [3.0, 3.8, 4.8]
    assert got == {"suggested_h_mm": 4.8, "suggested_estimate": 250000}


def test_no_size_where_curved_surfaces_set_the_count_or_none_fits(monkeypatch):
    asked = stand_in(monkeypatch, lambda h: found(h, 400000, 1000))
    # curved surfaces set the count (section 21: at least twice the volume term, a share of at least 0.2)
    assert cad_mesh.size_to_try({}, found(46.8, 630405, 1077, graded_share=0.59), 0.1, MARGIN) == {} and asked == []
    assert (cad_mesh.FEATURE_BOUND, cad_mesh.CURVED_SHARE) == (2, 0.2)
    assert cad_mesh.size_to_try({}, found(2.0, 1050000, 1000000), None, MARGIN) == {}
    assert len(asked) == cad_mesh.SIZE_TRIES == 3
    # a refusal at a size tried ends the search
    stand_in(monkeypatch, lambda h: dict(ok=False, code="CAD_MESH_SIZE"))
    assert cad_mesh.size_to_try({}, found(2.0, 1050000, 1000000), None, MARGIN) == {}


def test_no_size_is_started_after_the_search_time(monkeypatch):
    # the route's own count took 10 s and each size takes 15 s: the first size starts at 10 s, the second would start
    # at 25 s, after SEARCH_S, so it is not counted
    now = [10.0]

    def answer(h):
        now[0] += 15.0
        return found(h, 400000, 100000)
    asked = stand_in(monkeypatch, answer)
    got = cad_mesh.size_to_try({}, found(2.0, 1050000, 1000000), None, MARGIN, started=0.0, clock=lambda: now[0])
    assert got == {} and [h for h, _ in asked] == [3.0] and cad_mesh.SEARCH_S == 20.0
    # a first count that already took longer than SEARCH_S: no size is started
    asked.clear()
    now[0] = 25.0
    assert cad_mesh.size_to_try({}, found(2.0, 1050000, 1000000), None, MARGIN, started=0.0, clock=lambda: now[0]) == {}
    assert asked == []


def test_the_rule_is_the_screens():
    # beside the module that is imported, so that an installed package's own file is the one read
    text = (Path(cad_mesh.__file__).parent / "static" / "workspace-cad-ko.mjs").read_text(encoding="utf-8")
    assert f"export const FEATURE_BOUND = {cad_mesh.FEATURE_BOUND};" in text
    assert f"export const TOLERANCE_SHARE = {cad_mesh.CURVED_SHARE};" in text


def test_the_route_adds_a_size_only_over_the_limit(monkeypatch):
    stand_in(monkeypatch, lambda h: found(h, 1050000, 1000000) if h == 2.0 else found(h, 300000, 200000))
    over = cad_mesh.count({}, 2.0)
    assert over["suggested_h_mm"] == 3.0 and over["suggested_estimate"] == 300000
    stand_in(monkeypatch, lambda h: found(h, 500000, 400000))
    assert "suggested_h_mm" not in cad_mesh.count({}, 2.0)


def test_a_structure_size_is_compared_with_the_structure_limit(monkeypatch):
    # section 24: a structure run's limit, 600,000, not the count's own 900,000; 2 (700,000 x 1.86 / 600,000)^(1/3)
    # = 2.589, so 2.6 first, where 330,000 x 1.86 = 613,800 fits 900,000 but not 600,000, then 3.3
    asked = stand_in(monkeypatch, lambda h: found(h, 330000 if h < 3 else 300000, 200000, limit=900000))
    got = cad_mesh.size_to_try({}, found(2.0, 700000, 600000, limit=900000), None, MARGIN, limit=600000)
    assert [h for h, _ in asked] == [2.6, 3.3] and got == {"suggested_h_mm": 3.3, "suggested_estimate": 300000}
    # the count's own limit took the first size
    asked.clear()
    got = cad_mesh.size_to_try({}, found(2.0, 1000000, 900000, limit=900000), None, MARGIN)
    assert got == {"suggested_h_mm": asked[0][0], "suggested_estimate": 330000}


def counted(h, estimate=1200000, limit=900000):
    """A stand-in count that goes as 1 / h³ from ``estimate`` at 2 mm, with section 24's limits."""
    return dict(found(h, math.ceil(estimate * (2 / h) ** 3), 1000000, limit=limit), structure_limit=600000)


def test_the_route_names_a_size_for_each_limit_the_count_is_over(monkeypatch):
    # over both: the heat and electric runs' size (900,000 at the margin) and a larger one for a structure (600,000)
    stand_in(monkeypatch, counted)
    over = cad_mesh.count({}, 2.0)
    assert (over["suggested_h_mm"], over["suggested_structure_h_mm"]) == (2.8, 3.1)
    assert over["suggested_estimate"] * MARGIN <= 900000 and over["suggested_structure_estimate"] * MARGIN <= 600000
    assert over["suggested_structure_estimate"] == counted(3.1)["estimate"]
    # over a structure's limit only: a heat run's count fits, a structure's size is named alone
    stand_in(monkeypatch, lambda h: counted(h, 700000))
    over = cad_mesh.count({}, 2.0)
    assert "suggested_h_mm" not in over and over["suggested_structure_h_mm"] == 2.6
    # within both: no size
    stand_in(monkeypatch, lambda h: counted(h, 500000))
    assert not any(k.startswith("suggested") for k in cad_mesh.count({}, 2.0))


def test_the_two_searches_share_the_time_and_one_size_is_named_once(monkeypatch):
    stand_in(monkeypatch, counted)
    calls = []

    def search(doc, found_, tol, margin, started=None, clock=None, limit=None):
        calls.append((started, limit, margin))
        return {"suggested_h_mm": 4.0, "suggested_estimate": 100000}
    monkeypatch.setattr(cad_mesh, "size_to_try", search)
    over = cad_mesh.count({}, 2.0)
    # one start for both searches, the same margin, the structure's limit for the second
    assert len(calls) == 2 and calls[0][0] == calls[1][0] is not None
    assert [c[1] for c in calls] == [None, 600000] and {c[2] for c in calls} == {cad_limits.ESTIMATE_FACTOR}
    # the same size for both is given once, as the heat and electric runs'
    assert over["suggested_h_mm"] == 4.0 and "suggested_structure_h_mm" not in over
    assert "suggested_structure_estimate" not in over


def test_the_mesher_cap_gains_the_counts(monkeypatch):
    prepared = {"settings": {"h_mm": 4.0}}
    monkeypatch.setattr(cad_mesh, "_counts_key", lambda p: "k")
    monkeypatch.setattr(cad_mesh, "_counted", lambda key: dict(estimate=480000.2, volume=1000.0, whole=True,
                                                               graded_share=0.7123))
    cap = dict(ok=False, code="CAD_MESH_LIMIT", refused="The tetrahedron count exceeds the Studio limit.", params={})
    got = cad_mesh.after_meshing_counts(cap, prepared, 480000.2)
    assert got["params"] == dict(reason="elements", after_meshing=True, estimate=480001,
                                 limit=cad_mesh.HEAT_ELECTRIC_LIMIT, tetrahedra=480001, volume_tetrahedra=1000,
                                 whole=True, h_mm=4.0, curve_tolerance_mm=0.1, graded_share=0.712)
    assert got["code"] == "CAD_MESH_LIMIT" and got["refused"] == cap["refused"]
    # other answers, a cap that has its params, and counts no longer kept are returned as they are
    for other in (dict(ok=True), dict(ok=False, code="CAD_MESH_QUALITY", params={}),
                  dict(ok=False, code="CAD_MESH_LIMIT", params={"reason": "elements"})):
        assert cad_mesh.after_meshing_counts(other, prepared, 1.0) is other
    monkeypatch.setattr(cad_mesh, "_counted", lambda key: {})
    assert cad_mesh.after_meshing_counts(cap, prepared, 1.0) is cap


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    cad_mesh._counts.clear()
    yield
    cad_mesh._counts.clear()


def flat_plate():
    """A flat 600 x 600 x 1 mm plate: its count at h 3 mm is set by its thin walls, not its curved surfaces."""
    return dict(D.doc([D.rect("s1", "XY", 0, 0, 600, 600, "A"), D.ext("e2", "s1", "body3", "new", 1.0)]),
                version=7, materials=[], bodies=[], interfaces=[], files=[])


def test_the_size_to_try_asked_again_is_within_the_limit(native, monkeypatch):
    # a limit under the plate's count at 3 mm, whatever the count's own terms give it
    # the search's stop by the clock has its own test above: on a busy machine it would leave no size to ask again
    monkeypatch.setattr(cad_mesh, "SEARCH_S", math.inf)
    within = cad_mesh.count(flat_plate(), 3.0)
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", math.floor(within["estimate"] * 0.8))
    cad_mesh._counts.clear()
    over = cad_mesh.count(flat_plate(), 3.0)
    assert over["ok"] and over["estimate"] > over["limit"] and over["graded_share"] < 0.2
    h = over["suggested_h_mm"]
    assert h > 3.0 and h == cad_mesh._two_digits_up(h)
    again = cad_mesh.count(flat_plate(), h)
    assert again["ok"] and again["estimate"] == over["suggested_estimate"]
    assert again["estimate"] * cad_limits.ESTIMATE_FACTOR <= again["limit"] and "suggested_h_mm" not in again


def test_the_structure_size_asked_again_clears_a_structure_runs_limit(native, monkeypatch):
    # a structure run's limit under the plate's count at 3 mm, a heat run's well above it: only a structure size; the
    # search's clock is left out here (test_no_size_is_started_after_the_search_time covers it), so a slow machine's
    # counts still reach a size
    monkeypatch.setattr(cad_mesh, "SEARCH_S", math.inf)
    within = cad_mesh.count(flat_plate(), 3.0)
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", math.floor(within["estimate"] * 0.8))
    cad_mesh._counts.clear()
    over = cad_mesh.count(flat_plate(), 3.0)
    assert over["ok"] and over["estimate"] <= over["limit"] and over["estimate"] > over["structure_limit"]
    assert "suggested_h_mm" not in over
    h = over["suggested_structure_h_mm"]
    assert h > 3.0 and h == cad_mesh._two_digits_up(h)
    again = cad_mesh.count(flat_plate(), h)
    # the before-meshing test (the count within 600,000 here) and the mesh test, at the margin, as for a heat size
    assert again["ok"] and again["estimate"] == over["suggested_structure_estimate"]
    assert again["estimate"] * cad_limits.ESTIMATE_FACTOR <= again["structure_limit"]
    assert not any(k.startswith("suggested") for k in again)


def test_no_size_where_curved_surfaces_set_the_count(native, monkeypatch):
    doc = dict(D.CASES["sphere_in_sphere"](), version=7, materials=[], bodies=[], interfaces=[], files=[])
    within = cad_mesh.count(copy.deepcopy(doc), 4.0)
    assert within["graded_share"] >= 0.5 and within["tetrahedra"] >= 2 * within["volume_tetrahedra"]
    # a limit under the curved surfaces' part of the count: no larger size leaves room for it
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT",
                        math.floor((within["tetrahedra"] - within["volume_tetrahedra"]) * cad_limits.ESTIMATE_FACTOR / 2))
    cad_mesh._counts.clear()
    over = cad_mesh.count(copy.deepcopy(doc), 4.0)
    assert over["estimate"] > over["limit"] and "suggested_h_mm" not in over


def test_the_memory_refusal_carries_the_counts(native, monkeypatch):
    doc = dict(D.CASES["box_in_box"](), version=7, materials=[], bodies=[], interfaces=[], files=[])
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), 2.0, 0.2)
    assert refusal is None
    estimate, _ = cad_mesh.limits_before_meshing(prepared)
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 100)
    _, refusal = cad_mesh.limits_before_meshing(prepared, (cad_limits.solve_kinds(None), 0))
    p = refusal["params"]
    assert refusal["code"] == "CAD_MESH_LIMIT" and p["reason"] == "memory" and p["limit"] == 100
    assert p["tetrahedra"] == math.ceil(estimate) and p["volume_tetrahedra"] <= p["tetrahedra"]
    assert p["whole"] is True and p["h_mm"] == 2.0 and p["curve_tolerance_mm"] == 0.2 and "graded_share" in p
    # the memory estimate in MB stays the refusal's own
    assert p["estimate"] > 100


CURVED = dict(graded_share=0.46, curve_tolerance_mm=0.1)


def sound_counts(monkeypatch, answer, took=None):
    """A stand-in for a tolerance's own count: ``answer(tolerance)``, None where a face's triangles are too flat."""
    asked = []

    def count(doc, h, tolerance):
        asked.append(tolerance)
        if took is not None:
            took[0] += 15.0
        return answer(tolerance)
    monkeypatch.setattr(cad_mesh, "_count_sound", count)
    return asked


def tolerance(found_, limit, tried=None, **more):
    return cad_mesh.tolerance_to_try({}, found_, MARGIN, limit, {} if tried is None else tried, **more)


def test_the_first_tolerance_is_where_the_count_would_meet_the_limit_at_the_margin(monkeypatch):
    # 0.1 (983,717 x 1.86 / 600,000)^(1 / 0.85) = 0.3713
    first = 0.1 * (983717 * MARGIN / 600000) ** (1 / 0.85)
    asked = sound_counts(monkeypatch, lambda t: 305016)
    got = tolerance(found(58.4, 983717, 1123, **CURVED), 600000)
    assert math.isclose(first, 0.3713, rel_tol=1e-3) and asked == [0.38]
    assert got == {"curve_tolerance_mm": 0.38, "tolerance_estimate": 305016}


def test_a_flat_tolerance_is_never_named_and_one_between_is_counted(monkeypatch):
    # as NIST CTC-04: from 0.21 mm on one face is sampled flatter than 15 degrees, and no sound tolerance fits at the margin
    counts = {0.15: 428638, 0.18: 344092}
    asked = sound_counts(monkeypatch, lambda t: None if t >= 0.21 else counts[t])
    got = tolerance(found(46.8, 596921, 810, **CURVED), 600000)
    assert asked == [0.21, 0.15, 0.18]                                     # 0.1 and 0.21, then 0.15 and 0.21: their geometric mean
    assert got == {"curve_tolerance_mm": 0.18, "tolerance_estimate": 344092}     # within the limit itself, not at the margin
    assert 344092 * MARGIN > 600000
    # every tolerance flat: nothing is named
    asked.clear()
    monkeypatch.setattr(cad_mesh, "_count_sound", lambda doc, h, t: None)
    assert tolerance(found(46.8, 596921, 810, **CURVED), 600000) == {}


def test_no_tolerance_over_the_limit_past_the_size_or_where_it_would_not_help(monkeypatch):
    asked = sound_counts(monkeypatch, lambda t: 700000)
    assert tolerance(found(46.8, 900000, 810, **CURVED), 600000) == {} and len(asked) == cad_mesh.SIZE_TRIES
    # at most the target size
    asked = sound_counts(monkeypatch, lambda t: 300000)
    assert tolerance(found(0.2, 900000, 810, **CURVED), 600000) == {"curve_tolerance_mm": 0.2, "tolerance_estimate": 300000}
    asked.clear()
    # thin walls or the size set the count, or it fits at the margin already
    assert tolerance(found(46.8, 900000, 810, graded_share=0.05, curve_tolerance_mm=0.1), 600000) == {}
    assert tolerance(found(46.8, 900000, 800000, **CURVED), 600000) == {}
    assert tolerance(found(46.8, 300000, 810, **CURVED), 600000) == {} and asked == []


def test_no_tolerance_is_started_after_the_search_time(monkeypatch):
    now = [10.0]
    asked = sound_counts(monkeypatch, lambda t: 500000, took=now)
    got = tolerance(found(46.8, 900000, 810, **CURVED), 600000, started=0.0, clock=lambda: now[0])
    assert len(asked) == 1 and got["tolerance_estimate"] == 500000          # the first started at 10 s, a second would at 25 s
    now[0], tried = 25.0, {}
    asked.clear()
    assert tolerance(found(46.8, 900000, 810, **CURVED), 600000, tried, started=0.0, clock=lambda: now[0]) == {} == tried
    assert asked == []


def test_the_route_names_a_tolerance_for_each_limit_and_counts_each_once(monkeypatch):
    # over both limits: 0.24 mm for heat and electric runs (900,000 at the margin) and 0.38 for a structure
    counts = {0.24: 451714, 0.38: 305016}
    asked = sound_counts(monkeypatch, counts.__getitem__)
    first = dict(found(58.4, 983717, 1123, limit=900000, **CURVED), structure_limit=600000)
    monkeypatch.setattr(cad_mesh, "_count", lambda doc, h, t: dict(first))
    got = cad_mesh.count({}, 58.4)
    assert asked == [0.24, 0.38]
    assert (got["suggested_curve_tolerance_mm"], got["suggested_tolerance_estimate"]) == (0.24, 451714)
    assert (got["suggested_structure_curve_tolerance_mm"], got["suggested_structure_tolerance_estimate"]) == (0.38, 305016)
    # one tolerance for both is given once
    first.update(estimate=1600000, tetrahedra=1600000)
    asked.clear()
    monkeypatch.setattr(cad_mesh, "_count_sound", lambda doc, h, t: asked.append(t) or 200000)
    first.update(limit=600000)
    got = cad_mesh.count({}, 58.4)
    assert len(asked) == 1 and "suggested_structure_curve_tolerance_mm" not in got


def test_the_tolerance_named_is_counted_the_same_when_asked_again(native):
    """A 60 x 40 x 5 mm plate with thirty holes of 1 mm: the holes set the count at 8 mm. The count at the margin is brought
    over the limit by lowering the limits, not by a large model."""
    from test_studio_cad_curved import plate
    doc, _ = plate([(3 + 6 * i, 4 + 8 * j, 1, "through") for i in range(10) for j in range(5)], [], [])
    first = cad_mesh._count(doc, 8.0, 0.02)
    assert first["ok"] and first["tetrahedra"] >= 2 * first["volume_tetrahedra"] and first["graded_share"] >= 0.2, first
    limit = math.ceil(first["estimate"] * 1.2)                             # within the limit, over it at the margin
    got = cad_mesh.tolerance_to_try(doc, first, MARGIN, limit, {}, started=0.0, clock=lambda: 0.0)
    assert got and got["curve_tolerance_mm"] > 0.02, (first, got)
    again = cad_mesh._count(doc, 8.0, got["curve_tolerance_mm"])
    assert again["estimate"] == got["tolerance_estimate"] <= limit and again["estimate"] < first["estimate"]
