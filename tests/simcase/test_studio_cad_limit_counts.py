# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What CAD_MESH_LIMIT ``elements`` adds (cad_document_v16.md section 21): the counts behind the estimate, whether
the count is whole (it stops once it passes the limit), and the run's target size and curve tolerance. The code and
the present keys are unchanged, and other limit refusals gain nothing.

The counts and the refusal need the CAD worker and the compiled mesher; without them those tests are skipped, not
passed.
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


def test_the_resolved_tolerance_is_the_workers_default_or_the_runs():
    assert cad_mesh.resolved_curve_tolerance({"h_mm": 2.0}) == 0.1
    assert cad_mesh.resolved_curve_tolerance({"h_mm": 0.05}) == 0.05
    assert cad_mesh.resolved_curve_tolerance({"h_mm": 2.0, "curve_tolerance_mm": 0.3}) == 0.3


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    cad_mesh._counts.clear()
    yield
    cad_mesh._counts.clear()


def mesh_route_limit(monkeypatch, limit):
    """The mesh route's limit (cad_document_v16.md section 24, a heat or electric run's) set to ``limit``, and the
    estimate compared with the limit itself, as these tests of section 21's keys were written: the factor of 1.5
    before meshing is section 24's own test's."""
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", limit)
    monkeypatch.setattr(cad_mesh, "BEFORE_MESHING_ALLOWANCE", 1.0)


def prepared_of(case, h, tol=None):
    doc = dict(D.CASES[case](), version=7, materials=[], bodies=[], interfaces=[], files=[])
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, tol)
    assert refusal is None, refusal
    return prepared


def test_the_count_says_whether_it_is_whole(native):
    prepared = prepared_of("cylinder_in_box", 2.0)
    plc = cad_mesh._plc_of(prepared)
    sizes = cad_mesh.SizeField(prepared["doc"], plc, 2.0)
    whole = cad_mesh.count_tetrahedra(plc, sizes)
    assert whole["whole"] and whole["estimate"] == cad_mesh.estimate_tetrahedra(plc, sizes)
    assert whole["volume"] == cad_mesh.volume_tetrahedra(plc, sizes)
    assert whole["fixed"] + whole["graded"] >= whole["estimate"] - 1e-9 * whole["estimate"]
    stopped = cad_mesh.count_tetrahedra(plc, sizes, limit=whole["volume"] / 2)
    assert not stopped["whole"] and stopped["fixed"] is None and stopped["estimate"] <= whole["estimate"]
    assert stopped["graded"] == whole["graded"]
    parts = {}
    assert cad_mesh.estimate_tetrahedra(plc, sizes, math.inf, parts) == whole["estimate"] and parts == whole


def test_the_refusal_keeps_its_keys_and_adds_the_counts(native, monkeypatch):
    prepared = prepared_of("box_in_box", 2.0)
    estimate, _ = cad_mesh.limits_before_meshing(prepared)
    limit = math.floor(estimate * 0.6)
    mesh_route_limit(monkeypatch, limit)
    cad_mesh._counts.clear()
    _, refusal = cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0, 0.2))
    assert refusal["code"] == "CAD_MESH_LIMIT"
    p = refusal["params"]
    assert set(p) == {"reason", "estimate", "limit", "tetrahedra", "volume_tetrahedra", "whole", "h_mm",
                      "curve_tolerance_mm", "graded_share"}
    assert p["reason"] == "elements" and p["limit"] == limit
    assert p["estimate"] == math.ceil(estimate) == p["tetrahedra"] and p["whole"] is True
    assert p["volume_tetrahedra"] <= p["tetrahedra"]
    assert p["h_mm"] == 2.0 and p["curve_tolerance_mm"] == 0.2


def test_a_count_that_stopped_is_flagged(native, monkeypatch):
    prepared = prepared_of("box_in_box", 2.0)
    plc = cad_mesh._plc_of(prepared)
    volume = cad_mesh.volume_tetrahedra(plc, cad_mesh.SizeField(prepared["doc"], plc, 2.0))
    monkeypatch.setattr(cad_mesh, "COUNT_STOP", math.floor(volume / 2))
    mesh_route_limit(monkeypatch, math.floor(volume / 2))
    _, refusal = cad_mesh.limits_before_meshing(prepared)
    p = refusal["params"]
    sizes = cad_mesh.SizeField(prepared["doc"], plc, 2.0)
    counted = volume + sum(cad_mesh.surface_tetrahedra(plc, b, 2.0) for b in plc.bodies)     # stopped before the rest
    assert p["whole"] is False and p["tetrahedra"] == math.ceil(counted) and p["volume_tetrahedra"] == math.ceil(volume)
    assert counted <= cad_mesh.estimate_tetrahedra(plc, sizes, math.inf)
    assert p["curve_tolerance_mm"] == 0.1


def test_the_memory_refusal_gains_the_counts_and_nothing_else(native, monkeypatch):
    # section 21.4: the memory refusal carries the elements refusal's counts beside its own MB estimate and limit
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 100)
    _, refusal = cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0), (cad_limits.solve_kinds(None), 0))
    assert refusal["params"]["reason"] == "memory" and refusal["params"]["limit"] == 100
    assert set(refusal["params"]) == {"reason", "estimate", "limit", "tetrahedra", "volume_tetrahedra", "whole", "h_mm",
                                      "curve_tolerance_mm", "graded_share"}


def flat_plate(side=600):
    """A flat side x side x 1 mm plate: no curved face, and its count at h 3 mm is the thin walls'."""
    return dict(D.doc([D.rect("s1", "XY", 0, 0, side, side, "A"), D.ext("e2", "s1", "body3", "new", 1.0)]),
                version=7, materials=[], bodies=[], interfaces=[], files=[])


def test_a_flat_thin_plate_is_set_by_its_thin_walls_not_its_surfaces(native, monkeypatch):
    # the limit is lowered to between the counts at 3 and 6 mm: at 600,000 the worker's own cap on the boundary's
    # triangles (300,000) comes first on a flat sheet
    mesh_route_limit(monkeypatch, 150_000)
    monkeypatch.setattr(cad_mesh, "COUNT_STOP", 150_000)
    prepared, refusal = cad_mesh.prepare(flat_plate(), 3.0, None)
    assert refusal is None, refusal
    _, refusal = cad_mesh.limits_before_meshing(prepared)
    p = refusal["params"]
    # far over the volume term, but the curved surfaces' share is small: a larger size, not the tolerance, lowers it
    assert p["reason"] == "elements" and p["tetrahedra"] >= 2 * p["volume_tetrahedra"]
    assert p["graded_share"] < 0.2
    cad_mesh._counts.clear()
    prepared, _ = cad_mesh.prepare(flat_plate(), 6.0, None)
    estimate, refusal = cad_mesh.limits_before_meshing(prepared)
    assert refusal is None and estimate <= cad_mesh.DEFAULT_ELEMENT_COUNT_LIMIT


def test_a_flat_sheet_counts_one_prism_per_pair_of_triangles(native):
    """A sheet thinner than the size, whose faces the worker samples into locked triangles: 3 tetrahedra for the 2 surface
    triangles of a prism, beside the volume and edge terms. The 600 mm plate at 3 mm was refused at a count of 688,276."""
    prepared, _ = cad_mesh.prepare(flat_plate(), 6.0, None)
    plc = cad_mesh._plc_of(prepared)
    whole = cad_mesh.count_tetrahedra(plc, cad_mesh.SizeField(prepared["doc"], plc, 6.0))
    locked = sum(len(plc.triangles[i]) for i in plc.locked)
    assert whole["whole"] and locked > 10_000
    edges = cad_mesh.TETRAHEDRA_PER_SURFACE * 4 * 600.0 * 1.0 / 6.0 ** 2
    volume = cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * 600.0 ** 2 / 6.0 ** 3
    assert whole["estimate"] == pytest.approx(1.5 * locked + volume + edges, rel=0.03)
    fine, _ = cad_mesh.prepare(flat_plate(), 3.0, None)
    estimate, refusal = cad_mesh.limits_before_meshing(fine)
    assert refusal is None and estimate < cad_mesh.DEFAULT_ELEMENT_COUNT_LIMIT


def test_a_plate_as_thick_as_the_size_counts_its_surfaces(native):
    prepared, _ = cad_mesh.prepare(flat_plate(100), 1.0, None)
    plc = cad_mesh._plc_of(prepared)
    whole = cad_mesh.count_tetrahedra(plc, cad_mesh.SizeField(prepared["doc"], plc, 1.0))
    assert not plc.locked
    assert whole["estimate"] == pytest.approx(cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * 100 ** 2
                                              + cad_mesh.TETRAHEDRA_PER_SURFACE * (2 * 100 ** 2 + 400), rel=1e-6)


def test_curved_small_features_have_a_large_share(native, monkeypatch):
    prepared = prepared_of("sphere_in_sphere", 4.0)
    estimate, _ = cad_mesh.limits_before_meshing(prepared)
    mesh_route_limit(monkeypatch, math.floor(estimate * 0.8))
    cad_mesh._counts.clear()
    _, refusal = cad_mesh.limits_before_meshing(prepared_of("sphere_in_sphere", 4.0))
    p = refusal["params"]
    assert p["whole"] is True and p["tetrahedra"] >= 2 * p["volume_tetrahedra"] and p["graded_share"] >= 0.5


def test_the_share_is_counted_where_the_count_stops(native):
    prepared = prepared_of("sphere_in_sphere", 4.0)
    plc = cad_mesh._plc_of(prepared)
    sizes = cad_mesh.SizeField(prepared["doc"], plc, 4.0)
    whole = cad_mesh.count_tetrahedra(plc, sizes)
    stopped = cad_mesh.count_tetrahedra(plc, sizes, limit=whole["volume"] / 2)
    assert stopped["graded"] == whole["graded"] > 0
    assert stopped["graded_share"] == pytest.approx(whole["graded"] / (stopped["estimate"] + whole["graded"]))
    assert whole["graded_share"] == pytest.approx(whole["graded"] / whole["estimate"])
def test_the_count_route_counts_without_meshing(native, monkeypatch):
    doc = dict(D.CASES["box_in_box"](), version=7, materials=[], bodies=[], interfaces=[], files=[])
    meshed = []
    monkeypatch.setattr(cad_mesh, "mesh", lambda *a, **k: meshed.append(a) or pytest.fail("count meshed"))
    within = cad_mesh.count(copy.deepcopy(doc), 2.0)
    assert within["ok"] and within["whole"] is True and within["margin"] == cad_limits.ESTIMATE_FACTOR == 1.86
    assert within["limit"] == cad_mesh.HEAT_ELECTRIC_LIMIT and within["estimate"] == within["tetrahedra"]
    assert within["h_mm"] == 2.0 and within["curve_tolerance_mm"] == 0.1
    expected, _ = cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0))
    assert within["estimate"] == math.ceil(expected)
    # over the limit: the same keys, as counted; the route still answers ok, the screen says it would be refused
    mesh_route_limit(monkeypatch, math.floor(expected / 2))
    cad_mesh._counts.clear()
    over = cad_mesh.count(copy.deepcopy(doc), 2.0, 0.2)
    assert over["ok"] and over["estimate"] > over["limit"] == math.floor(expected / 2) and over["curve_tolerance_mm"] == 0.2
    # section 21.4: over the limit the reply may add a size to try, and nothing else
    assert set(within) <= set(over) and set(over) - set(within) <= {"suggested_h_mm", "suggested_estimate"}
    assert not meshed
    # a refusal before the count is the route's answer
    assert cad_mesh.count(copy.deepcopy(doc), -1.0)["code"] == "CAD_MESH_SIZE"


def test_the_count_route_counts_again_when_the_kept_counts_are_gone(native, monkeypatch):
    doc = dict(D.CASES["box_in_box"](), version=7, materials=[], bodies=[], interfaces=[], files=[])
    kept = cad_mesh.count(copy.deepcopy(doc), 2.0)
    cad_mesh._counts.clear()
    monkeypatch.setattr(cad_mesh, "_counted", lambda key: {})          # pushed out by other requests between the reads
    again = cad_mesh.count(copy.deepcopy(doc), 2.0)
    assert again == kept


@pytest.mark.parametrize("stopped", [False, True])
def test_a_count_over_the_limit_is_kept_as_one_within_it(native, monkeypatch, stopped):
    """The same request answers from the kept counts, with the refusal of the first time, also where the count stopped
    part way, and so do the larger sizes the count route tries for one that fits."""
    doc = dict(D.CASES["box_in_box"](), version=7, materials=[], bodies=[], interfaces=[], files=[])
    expected = {h: cad_mesh.count(copy.deepcopy(doc), h)["estimate"] for h in (2.0, 2.5, 3.0)}
    cad_mesh._counts.clear()
    limit = math.floor(expected[3.0] / 2)
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", limit)
    if stopped:
        monkeypatch.setattr(cad_mesh, "COUNT_STOP", limit)
    real, calls = cad_mesh.count_tetrahedra, []
    monkeypatch.setattr(cad_mesh, "count_tetrahedra", lambda *a: calls.append(1) or real(*a))
    first = {h: (cad_mesh.count(copy.deepcopy(doc), h), cad_mesh.limits_before_meshing(prepared_of("box_in_box", h)))
             for h in expected}
    counted = len(calls)
    assert counted > 3                                                  # the three sizes and those the search tried
    again = {h: (cad_mesh.count(copy.deepcopy(doc), h), cad_mesh.limits_before_meshing(prepared_of("box_in_box", h)))
             for h in expected}
    assert len(calls) == counted and again == first
    for h, (count, (estimate, refusal)) in first.items():
        assert estimate is None and refusal["params"]["reason"] == "elements" and count["whole"] is not stopped
        assert count["estimate"] == refusal["params"]["estimate"] > limit
        assert stopped or count["estimate"] == expected[h]


def test_a_count_that_stopped_does_not_answer_for_one_that_goes_further(native, monkeypatch):
    whole, _ = cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0))
    cad_mesh._counts.clear()
    with monkeypatch.context() as low:
        low.setattr(cad_mesh, "COUNT_STOP", math.floor(whole / 10))
        low.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", math.floor(whole / 10))
        assert cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0))[1]["params"]["whole"] is False
    assert cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0)) == (whole, None)
