# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D mesh estimate and the built sizes under a distance grading (stage 5; meshloom route).

With a grading the estimate is T = 6.3 integral(dV / s^3), s = min(h_r, 1.2 lfs, c f_g): f_g is the
grading with its slope capped at g (``refinement_distance`` replaced by max(refinement_distance,
|far - near| / g)), c = 1.06 and g = 0.33 (``mesh3d_grading.FIELD_SIZE_FACTOR``,
``FIELD_SLOPE_CAP``). They were fitted jointly on a calibration set of 21 cases and frozen before
anything below was measured; the history, including the one-constant form that failed its stop
criterion, is in ``studies/mesh3d_estimate_grading_calibration.py``.

Pre-registered (decided 2026-11-29). Bands and documents were fixed before measuring.

- K (PR: K1; the study runs K1-K5): the calibration-check set, not measured before the freeze.
  built / estimate in [0.67, 1.5]. Measured 0.828, 0.964, 0.919, 1.086 (Linux, 2026-11-29), and
  K5, a grading beside a region of another size, 1.036 (20,673 / 19,960; 2026-12-01, the first base
  whose estimate has the term beside a finer region).
- D4(b), built / estimate in [0.67, 1.5] on Studio card 1 with one grading added (the shipped card is
  not changed; the control is added here):
  - Blind 1 (main): via, near 1 um, far 40 um, distance 200 um. Its built count, 86,406, was known
    from the design study's prototype; its estimate had never been computed.
  - Blind 2 (main): ``SiO2``, near 3 um, far 40 um, distance 150 um. Never built or estimated before.
  - NON-BLIND (PR): via, near 2 um and near 1.5 um (far 40, distance 200). Their estimates at c = 1
    without a cap were seen by mistake before the freeze (39,185 and 54,676); they are recorded
    checks, not blind ones.
  A miss on a blind case is a recorded failure, not a reason to refit.
- D4(a), the built size on the card-1 variant with near 1.5 um: the mean edge length of the
  tetrahedra whose centroid lies within twice the target size of a point, over the target
  min(h_r, f_g) there, in [0.64, 1.92], at the via centre and 50 and 150 um below it on its axis.
  The band is meshloom's own graded gate (docs/packages/meshloom/overview.md: edge length over the
  size at the edge midpoint, divided by 1.281, in [0.5, 1.5]), not a number from these meshes.
- D6, minimum of two gradings and a region size: one document, three points; at each the smallest of
  the three candidate sizes is at most 1 / 3.5 of the next, so the band [0.64, 1.92] tells which
  size the mesh follows. Requested slopes are at most 0.2, below g, so D4(a) and D6 do not depend on
  the fitted g.
- D4(c): a graded document whose estimate is over its limit is refused with ``E-MESH-ESTIMATE``
  before meshing. D4(d): with the grading's term forced to zero the estimate under-counts, and
  ``E-MESH-COUNT`` still refuses after meshing.
- Guards (decided 2026-11-29, after the independent review showed that a document whose
  grading was dropped passed every band, since its estimate dropped with it): K1, the two non-blind
  and the two blind D4(b) checks also assert built >= 3 x the built count of the same document without
  its controls. The multiple was chosen knowing the counts (86,406 against 6,774, and so on): a
  guard, not a measurement. M1 keeps the mutation in the suite: with the gradings forced to an empty
  list at the hand-off, each of those checks fails on its guard.
- ``I-THIN-LAYER`` is unchanged. It measures the built mesh (the median, over a region's
  tetrahedra, of their extent across it), so a layer refined only near a graded selection can lose
  its warning while most of its area still has one element through it; the case here records that.
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import build_mesh3d, estimate_mesh3d, mesh3d_grading  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
CARD1 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
UM = 1e-6
BAND = (0.67, 1.5)
EDGE_BAND = (0.64, 1.92)                # 1.281 x [0.5, 1.5], meshloom's V8 graded gate


def test_the_constants_are_the_frozen_ones():
    assert (mesh3d_grading.FIELD_SIZE_FACTOR, mesh3d_grading.FIELD_SLOPE_CAP) == (1.06, 0.33)


def cube(features, controls, *, edge=200, size="40 um", limit=3_000_000):
    comp = {"dimension": "3d", "length_unit": "um",
            "domain": {"xmin": 0, "xmax": edge, "ymin": 0, "ymax": edge, "zmin": 0, "zmax": edge},
            "background": {"material": "m"}, "features": features}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}},
            "mesh": {"element_size": size, "element_count_limit": limit, "controls": controls}}


def box(name, lo, hi, **kw):
    return {"name": name, "type": "box", "xmin": lo, "xmax": hi, "ymin": lo, "ymax": hi, "zmin": lo, "zmax": hi,
            "material": "m", **kw}


def grading(select, near, far, distance):
    return {"select": select, "near": f"{near} um", "far": f"{far} um", "refinement_distance": f"{distance} um"}


def card1(select, near, far, distance):
    d = json.loads(CARD1.read_text(encoding="utf-8"))
    d["mesh"]["controls"] = [grading(select, near, far, distance)]
    return d


def ratio(document):
    estimate = estimate_mesh3d(document).tetrahedra
    result = build_mesh3d(document)
    built = len(result.mesh.tets)
    print(f"estimate {estimate}, built {built}, built / estimate {built / estimate:.3f}")
    return built / estimate, result


def refined(document, result):
    """The guard: the built mesh has at least 3 x the tetrahedra of the same document without its
    controls. A grading that is dropped anywhere on the way to the mesher fails here."""
    plain = copy.deepcopy(document)
    plain["mesh"]["controls"] = []
    built, ungraded = len(result.mesh.tets), len(build_mesh3d(plain).mesh.tets)
    assert built >= 3 * ungraded, f"not refined: built {built}, ungraded {ungraded}"


def edge_over_size(mesh, point_um, target_um):
    """The mean edge length of the tetrahedra whose centroid lies within twice the target of the point,
    over the target."""
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.tets)]
    near = np.linalg.norm(corners.mean(axis=1) - np.asarray(point_um, dtype=float) * UM, axis=1) <= 2 * target_um * UM
    assert near.any(), point_um
    c = corners[near]
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    return float(np.mean([np.linalg.norm(c[:, a] - c[:, b], axis=1) for a, b in pairs])) / (target_um * UM)


# ----------------------------------------------------------------------------- K


def test_k1_a_steep_grading_is_counted_with_the_capped_slope():
    """K1: the requested slope is 0.95; the estimate counts 0.33."""
    k1 = cube([box("b", 190, 210)], [grading({"feature": "b"}, 3, 60, 60)], edge=400, size="60 um")
    r, result = ratio(k1)
    refined(k1, result)
    assert BAND[0] <= r <= BAND[1], r
    # a shorter distance than (far - near) / g changes nothing in the estimate
    k2 = cube([box("b", 190, 210)], [grading({"feature": "b"}, 3, 60, 150)], edge=400, size="60 um")
    assert estimate_mesh3d(k1).tetrahedra == estimate_mesh3d(k2).tetrahedra


def test_the_estimate_is_reproducible_and_grows_as_the_grading_refines():
    def estimate(near):
        return estimate_mesh3d(cube([box("b", 90, 110)], [grading("b", near, 40, 200)])).tetrahedra
    assert estimate(4) == estimate(4)
    assert estimate(8) < estimate(4) < estimate(2)
    plain = estimate_mesh3d(cube([box("b", 90, 110)], [])).tetrahedra
    # a grading that is nowhere below the region size adds nothing
    assert estimate_mesh3d(cube([box("b", 90, 110)], [grading("b", 40, 60, 200)])).tetrahedra == plain


# ----------------------------------------------------------------------------- D4(c), D4(d)


SMALL = cube([box("b", 90, 110)], [grading("b", 4, 40, 200)])


def test_d4c_a_graded_document_over_its_limit_is_refused_before_meshing(monkeypatch):
    estimate = estimate_mesh3d(SMALL).tetrahedra
    over = copy.deepcopy(SMALL)
    over["mesh"]["element_count_limit"] = estimate - 1
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, **k: pytest.fail("meshed"))
    for call in (build_mesh3d, estimate_mesh3d):
        with pytest.raises(GeometryError) as err:
            call(over)
        assert err.value.code == "E-MESH-ESTIMATE" and err.value.path == "mesh.element_count_limit"
        assert f"about {estimate} tetrahedra" in str(err.value)


def test_d4d_an_under_counting_estimate_is_still_refused_after_meshing(monkeypatch):
    built = len(build_mesh3d(SMALL).mesh.tets)
    monkeypatch.setattr(mesh3d_grading, "excess", lambda *a, **k: 0.0)
    blind = estimate_mesh3d(SMALL).tetrahedra                   # the estimate without the grading's term
    assert blind < built // 2
    under = copy.deepcopy(SMALL)
    under["mesh"]["element_count_limit"] = built - 1
    with pytest.raises(GeometryError) as err:
        build_mesh3d(under)
    assert err.value.code == "E-MESH-COUNT"
    assert f"the mesh has {built} tetrahedra, over the limit of {built - 1}" in str(err.value)


# ----------------------------------------------------------------------------- D6


def test_d6_two_gradings_and_a_region_size_combine_by_minimum():
    """Candidates (um) at the three points: region size, grading from a, grading from b.
    a's centre: 40, 4, 40; b's centre: 40, 40, 5; r's centre: 4, 40, 40 (r is over 200 um from both)."""
    features = [box("a", 40, 60), box("b", 340, 360), box("r", 190, 210, element_size="4 um")]
    document = cube(features, [grading("a", 4, 40, 200), grading("b", 5, 40, 200)], edge=400)
    mesh = build_mesh3d(document).mesh
    for point, candidates in (((50, 50, 50), (40, 4, 40)), ((350, 350, 350), (40, 40, 5)),
                              ((200, 200, 200), (4, 40, 40))):
        ordered = sorted(candidates)
        assert ordered[0] * 3.5 <= ordered[1]
        got = edge_over_size(mesh, point, ordered[0])
        print(f"D6 {point}: candidates {candidates}, edge / smallest {got:.3f}")
        assert EDGE_BAND[0] <= got <= EDGE_BAND[1], (point, got)
    # the candidates above are what the engine hands to the mesher
    from simcase import geometry_engine3d as engine
    handed = engine._prepare(document)[2]
    points = np.array([(50, 50, 50), (350, 350, 350), (200, 200, 200)], dtype=float) * UM
    assert np.allclose(handed.h_field(points), np.array([4, 5, 40]) * UM, rtol=1e-12, atol=0)
    assert handed.h == pytest.approx({"a": 40 * UM, "b": 40 * UM, "r": 4 * UM, "background": 40 * UM}, rel=1e-12)


# ----------------------------------------------------------------------------- D4(a), D4(b) on card 1


def thin_layer(result):
    return [d.message for d in result.diagnostics if d.code == "I-THIN-LAYER"]


@pytest.mark.parametrize("near", [2, 1.5])
def test_d4b_non_blind_card1_graded_from_its_via(near):
    """NON-BLIND: these two estimates were seen at c = 1, uncapped, before the constants were frozen."""
    document = card1({"feature": "via"}, near, 40, 200)
    r, result = ratio(document)
    refined(document, result)
    assert BAND[0] <= r <= BAND[1], r
    if near == 1.5:
        # D4(a): the via centre, then 50 and 150 um below the via on its axis (distance 50 and 150 um)
        for point, target in (((100, 100, 505), 1.5), ((100, 100, 450), 1.5 + 38.5 * 50 / 200),
                              ((100, 100, 350), 1.5 + 38.5 * 150 / 200)):
            got = edge_over_size(result.mesh, point, target)
            print(f"D4(a) {point}: target {target:.3f} um, edge / target {got:.3f}")
            assert EDGE_BAND[0] <= got <= EDGE_BAND[1], (point, got)
        # the limit recorded in the module docstring: the ungraded card reports 'SiO2' and 'via' (one
        # element through each); graded from the via, the oxide's many small tetrahedra near it move the
        # median and the 'SiO2' report is lost, though away from the via the oxide is meshed as before
        assert thin_layer(result) == []


# ----------------------------------------------------------------------------- M1


def dropped(monkeypatch):
    """The mutation: every grading is lost at the hand-off (the estimate and the mesher get none)."""
    monkeypatch.setattr(mesh3d_grading, "resolve", lambda cx, comp, entries: [])


def test_m1_with_the_gradings_dropped_the_guarded_checks_fail(monkeypatch):
    dropped(monkeypatch)
    checks = [test_k1_a_steep_grading_is_counted_with_the_capped_slope,
              lambda: test_d4b_non_blind_card1_graded_from_its_via(2),
              lambda: test_d4b_non_blind_card1_graded_from_its_via(1.5)]
    if FULL:
        checks += [test_d4b_blind_1_card1_graded_from_its_via_at_1_um, test_d4b_blind_2_card1_graded_from_its_oxide]
    for check in checks:
        with pytest.raises(AssertionError, match="not refined: built"):
            check()


def test_m1_the_mutation_alone_passes_the_bands(monkeypatch):
    """Why the guard exists: with the gradings dropped, the estimate drops with the mesh and
    built / estimate stays in its band."""
    dropped(monkeypatch)
    r, _ = ratio(card1({"feature": "via"}, 2, 40, 200))
    assert BAND[0] <= r <= BAND[1], r


# ----------------------------------------------------------------------------- C1: near > far


def coarse_near(distance, far=10):
    """A 200 um cube at 40 um with a centred 20 um box; the grading is coarse on the box and fine
    (``far``) everywhere farther than ``distance`` from it."""
    return cube([box("b", 90, 110)], [grading("b", 40, far, distance)])


def test_c1_the_cap_of_a_grading_that_is_fine_far_away_is_anchored_at_its_distance():
    """With near > far the fine end is at ``refinement_distance``: the counted size is
    min(near, far + g (D - d)) inside the distance and far beyond it. A grading with near <= far is
    counted as before, bit for bit."""
    g = mesh3d_grading.FIELD_SLOPE_CAP
    blocks = np.array([[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]])
    steep = mesh3d_grading.Grading(40.0, 10.0, 20.0, blocks, "p")          # slope 1.5
    points = np.array([[1.0 + d, 0.5, 0.5] for d in (0.0, 5.0, 19.0, 20.0, 80.0)])
    counted = mesh3d_grading.size_at(points, mesh3d_grading.capped([steep]))
    assert np.allclose(counted, [10 + g * 20, 10 + g * 15, 10 + g * 1, 10.0, 10.0], rtol=1e-14)
    gentle = mesh3d_grading.Grading(12.0, 10.0, 20.0, blocks, "p")         # slope 0.1: as written
    assert mesh3d_grading.capped([gentle]) == [gentle]
    for near, far, distance in ((3.0, 60.0, 60.0), (3.0, 60.0, 400.0), (5.0, 5.0, 7.0)):
        rising = mesh3d_grading.Grading(near, far, distance, blocks, "p")
        (out,) = mesh3d_grading.capped([rising])
        assert (out.near, out.far, out.distance) == (near, far, max(distance, abs(far - near) / g))


def test_c1_non_blind_a_coarse_selection_in_a_fine_body():
    """NON-BLIND: the review built this document (41,492 tetrahedra) and gave both estimates (23,848
    with the cap at the wrong end, 41,670 with no cap) before the model was corrected."""
    r, _ = ratio(coarse_near(20))
    assert BAND[0] <= r <= BAND[1], r


def test_c1_blind_a_longer_distance():
    """Blind: fixed with the model, before it was built or estimated."""
    r, _ = ratio(coarse_near(60))
    assert BAND[0] <= r <= BAND[1], r


if FULL:
    def test_d4b_blind_1_card1_graded_from_its_via_at_1_um():
        document = card1({"feature": "via"}, 1, 40, 200)
        r, result = ratio(document)
        refined(document, result)
        assert BAND[0] <= r <= BAND[1], r

    def test_d4b_blind_2_card1_graded_from_its_oxide():
        document = card1("SiO2", 3, 40, 150)
        r, result = ratio(document)
        refined(document, result)
        assert BAND[0] <= r <= BAND[1], r
        print("I-THIN-LAYER with the oxide graded:", thin_layer(result))

    def test_c1_blind_a_finer_far_size():
        """Blind: fixed with the model, before it was built or estimated."""
        r, _ = ratio(coarse_near(20, far=5))
        assert BAND[0] <= r <= BAND[1], r
