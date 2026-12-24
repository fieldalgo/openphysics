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
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", limit)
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
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", math.floor(volume / 2))
    _, refusal = cad_mesh.limits_before_meshing(prepared)
    p = refusal["params"]
    assert p["whole"] is False and p["tetrahedra"] == math.ceil(volume) == p["volume_tetrahedra"]
    assert p["curve_tolerance_mm"] == 0.1


def test_the_memory_refusal_gains_the_counts_and_nothing_else(native, monkeypatch):
    # section 21.3: the memory refusal carries the elements refusal's counts beside its own MB estimate and limit
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 100)
    _, refusal = cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0), (cad_limits.solve_kinds(None), 0))
    assert refusal["params"]["reason"] == "memory" and refusal["params"]["limit"] == 100
    assert set(refusal["params"]) == {"reason", "estimate", "limit", "tetrahedra", "volume_tetrahedra", "whole", "h_mm",
                                      "curve_tolerance_mm", "graded_share"}


def flat_plate():
    """A flat 600 x 600 x 1 mm plate: no curved face, and its count at h 3 mm is the thin walls'."""
    return dict(D.doc([D.rect("s1", "XY", 0, 0, 600, 600, "A"), D.ext("e2", "s1", "body3", "new", 1.0)]),
                version=7, materials=[], bodies=[], interfaces=[], files=[])


def test_a_flat_thin_plate_is_set_by_its_thin_walls_not_its_surfaces(native):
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


def test_curved_small_features_have_a_large_share(native, monkeypatch):
    prepared = prepared_of("sphere_in_sphere", 4.0)
    estimate, _ = cad_mesh.limits_before_meshing(prepared)
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", math.floor(estimate * 0.8))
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
    assert within["limit"] == cad_mesh.DEFAULT_ELEMENT_COUNT_LIMIT and within["estimate"] == within["tetrahedra"]
    assert within["h_mm"] == 2.0 and within["curve_tolerance_mm"] == 0.1
    expected, _ = cad_mesh.limits_before_meshing(prepared_of("box_in_box", 2.0))
    assert within["estimate"] == math.ceil(expected)
    # over the limit: the same keys, as counted; the route still answers ok, the screen says it would be refused
    monkeypatch.setattr(cad_mesh, "DEFAULT_ELEMENT_COUNT_LIMIT", math.floor(expected / 2))
    cad_mesh._counts.clear()
    over = cad_mesh.count(copy.deepcopy(doc), 2.0, 0.2)
    assert over["ok"] and over["estimate"] > over["limit"] == math.floor(expected / 2) and over["curve_tolerance_mm"] == 0.2
    # section 21.3: over the limit the reply may add a size to try, and nothing else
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
