# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The mesher sees every distance grading of a ``3d`` component, wherever the selection sits.

Found by the independent review of this series: a steep grading on a small selection was dropped
by the mesher with no message. meshloom samples the size field on an octree and splits a cell only
when its edge exceeds the smallest of nine samples (its eight corners and its centre;
``packages/meshloom/src/meshloom/_core.py``, ``SIZE_CELL = 1.0`` and
``split = (length > SIZE_CELL * np.minimum(corners.min(axis=1), centre)) & ...``). A small selection
with a steep ramp can lie between the samples of a cell whose samples all read ``far``: card 1
graded from its via with near 1, far 40, refinement_distance 4 um came back as the ungraded mesh.

The fix is in simcase: the function handed to meshloom is the grading with its slope capped at
``mesh3d_grading.HANDED_SLOPE_CAP`` = 1 on the fine side (``refinement_distance`` replaced by
max(distance, (far - near) / 1) when far > near). In a cell of edge l that holds a point of the
selection some sample lies within 0.559 l of that point (the farthest a point of a cube is from its
eight corners and centre), so that sample reads at most near + 0.559 l, and the cell is split
whenever l > 2.27 near. Every ancestor cell is larger, so the octree always descends to cells of at
most 2.27 near around the selection.

Pre-registered (coordinator decisions 2026-11-29, before any mesh was built with the fix):

- V0, the rule the argument needs, pinned on meshloom's octree itself: a constant size c in a cube of
  edge 4 c gives 1 + 8 + 64 cells (a cell is split while its edge exceeds the size, not when equal);
  a size that is small only strictly inside a cell, away from its nine samples, is not seen.
- V1: card 1 graded from its via with 1 / 40 / d um for d = 4, 6, 20: each mesh differs from the
  ungraded card's; the three are identical to each other (the same handed function); built >= 3 x the
  ungraded count.
- V2: the reviewer's pair, a 5 um box in a 200 um cube at 40 um graded 0.5 / 40 / 5, centred at
  (100, 100, 100) and at (112.5, 106.25, 100): mean edge length of the tetrahedra inside the box
  <= 1.92 x near; built / estimate in 0.67-1.5.
- V3: 20 seeded placements (seed 0) of a cubic box of edge 4-10 um, at least 20 um inside a 200 um
  cube at 40 um, graded near = edge / 8, far 40, requested slope drawn from 2, 5, 10, 40: in EVERY
  placement the mean edge inside the box <= 1.92 x near, built / estimate in 0.67-1.5 and
  built >= 3 x the ungraded count. Four placements run on pull requests, all 20 on the main tier.
- V4: for V1-V3's documents the smallest size meshloom's octree holds is <= 1.0001 x near.
- V5: a grading with a requested slope of at most 1 is handed over unchanged: for the registered
  documents the handed function equals the document's own grading bit for bit at 20,000 seeded
  points (so their octrees and meshes are unchanged; their mesh digests before and after the fix are
  in the commit that made it).
- V6, the limit of the argument: a selection thinner than about two ``near`` is not refused; the
  octree still reaches cells of at most 2.27 near around it, so the size found inside it is at most
  about that. Pinned on a 1 um plate graded with near 2 um.
- N1, the note (coordinator decision 2026-11-29): a grading that is handed over with a longer
  distance says so, ``I-MESH-GRADING-CAPPED`` (info) at ``mesh.controls[i]``, once per such entry, from
  ``build_mesh3d`` and from ``estimate_mesh3d``: "mesh.controls[0]: the grading asks the size to go from
  1 um to 40 um over 4 um, 9.75 times faster than the distance; it is meshed as if refinement_distance
  were 39 um. A refinement_distance below 39 um gives the same mesh". The length in it is
  max(refinement_distance, far - near), recomputed here from the document, and the same document
  written with that ``refinement_distance`` gives the bit-identical mesh and no note. A slope of at
  most 1, and a grading with near >= far, give no note.

A miss in V2 or V3 is recorded as failed, not tuned.
"""
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from meshloom import _core as octree_module  # noqa: E402
from simcase import build_mesh3d, estimate_mesh3d, mesh3d_grading  # noqa: E402
from simcase import geometry_engine3d as engine  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
CARD1 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
UM = 1e-6
BAND = (0.67, 1.5)
EDGE = 1.92


def cube(box, near, far, distance, *, edge=200, size="40 um"):
    """A box (lo, hi) of the background's material in a cube, graded from the box."""
    lo, hi = box
    feature = {"name": "b", "type": "box", "xmin": lo[0], "xmax": hi[0], "ymin": lo[1], "ymax": hi[1],
               "zmin": lo[2], "zmax": hi[2], "material": "m"}
    comp = {"dimension": "3d", "length_unit": "um",
            "domain": {"xmin": 0, "xmax": edge, "ymin": 0, "ymax": edge, "zmin": 0, "zmax": edge},
            "background": {"material": "m"}, "features": [feature]}
    control = {"select": {"feature": "b"}, "near": f"{near} um", "far": f"{far} um",
               "refinement_distance": f"{distance} um"}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}},
            "mesh": {"element_size": size, "element_count_limit": 3_000_000, "controls": [control]}}


def centred(centre, edge):
    half = edge / 2
    return tuple(c - half for c in centre), tuple(c + half for c in centre)


def card1(distance=None, near=1):
    doc = json.loads(CARD1.read_text(encoding="utf-8"))
    if distance is not None:
        doc["mesh"]["controls"] = [{"select": {"feature": "via"}, "near": f"{near} um", "far": "40 um",
                                    "refinement_distance": f"{distance} um"}]
    return doc


def ungraded(doc):
    plain = json.loads(json.dumps(doc))
    plain["mesh"].pop("controls", None)
    return plain


def digest(mesh) -> str:
    sha = hashlib.sha256()
    for array, kind in ((mesh.nodes, "<f8"), (mesh.tets, "<i8")):
        sha.update(np.ascontiguousarray(np.asarray(array), dtype=kind).tobytes())
    return sha.hexdigest()


def smallest_sampled(doc) -> float:
    """The smallest size meshloom's octree holds for the document's handed field (metres)."""
    _cx, _comp, handoff, _info = engine._prepare(doc)
    points = np.array([[engine._metres(c) for c in p] for p in handoff.points], dtype=np.float64)
    (_cube, _child, corner), _largest = octree_module._size_field(handoff.h_field, points)
    return float(np.frombuffer(corner, dtype="<f8").min())


def edge_inside(mesh, lo, hi) -> float:
    """The mean edge length (m) of the tetrahedra whose centroid lies in the box [lo, hi] (um)."""
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.tets)]
    centre = corners.mean(axis=1)
    inside = np.all((centre >= np.array(lo) * UM) & (centre <= np.array(hi) * UM), axis=1)
    assert inside.any()
    c = corners[inside]
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    return float(np.mean([np.linalg.norm(c[:, a] - c[:, b], axis=1) for a, b in pairs]))


def checked(doc, box, near, label):
    """V2 / V3's three criteria and V4 for one document; returns the built count."""
    estimate = estimate_mesh3d(doc).tetrahedra
    mesh = build_mesh3d(doc).mesh
    plain = len(build_mesh3d(ungraded(doc)).mesh.tets)
    built = len(mesh.tets)
    edge = edge_inside(mesh, *box) / (near * UM)
    sampled = smallest_sampled(doc) / (near * UM)
    print(f"{label}: estimate {estimate}, built {built} (ungraded {plain}), built / estimate {built / estimate:.3f}, "
          f"mean edge inside / near {edge:.3f}, smallest sampled / near {sampled:.4f}")
    assert sampled <= 1.0001, (label, sampled)                              # V4
    assert edge <= EDGE, (label, edge)
    assert BAND[0] <= built / estimate <= BAND[1], (label, built / estimate)
    return built, plain


# ----------------------------------------------------------------------------- V0


def test_v0_the_octree_splits_a_cell_while_its_edge_exceeds_its_smallest_sample():
    corners = np.array([[0.0, 0.0, 0.0], [4.0, 4.0, 4.0]])
    (_cube, child, corner), largest = octree_module._size_field(lambda p: np.full(len(p), 1.0), corners)
    assert len(np.frombuffer(child, dtype="<i8")) == 1 + 8 + 64 and largest == 1.0
    # a size that is small only strictly inside the root cell, away from its corners and centre, is not seen:
    # the blindness the handed slope cap removes

    def spike(p):
        return np.where(np.linalg.norm(p - np.array([1.3, 0.9, 1.1]), axis=1) < 0.2, 0.01, 5.0)
    (_cube, child, corner), _largest = octree_module._size_field(spike, corners)
    assert len(np.frombuffer(child, dtype="<i8")) == 1 and np.frombuffer(corner, dtype="<f8").min() == 5.0
    assert octree_module.SIZE_CELL == 1.0


# ----------------------------------------------------------------------------- V1


def test_v1_card1_graded_steeply_from_its_via_is_refined_and_the_same_for_every_short_distance():
    plain = build_mesh3d(card1()).mesh
    meshes = {d: build_mesh3d(card1(d)).mesh for d in (4, 6, 20)}
    digests = {d: digest(m) for d, m in meshes.items()}
    print("V1 ungraded", len(plain.tets), digest(plain)[:16],
          {d: (len(m.tets), digests[d][:16]) for d, m in meshes.items()})
    assert len(set(digests.values())) == 1, digests
    assert digests[4] != digest(plain)
    assert len(meshes[4].tets) >= 3 * len(plain.tets)
    for d in (4, 6, 20):
        assert smallest_sampled(card1(d)) <= 1.0001 * UM                      # V4


# ----------------------------------------------------------------------------- V2


@pytest.mark.parametrize("centre", [(100, 100, 100), (112.5, 106.25, 100)])
def test_v2_a_small_box_is_refined_wherever_it_sits(centre):
    box = centred(centre, 5)
    built, plain = checked(cube(box, 0.5, 40, 5), box, 0.5, f"V2 centre {centre}")
    assert built >= 3 * plain


# ----------------------------------------------------------------------------- V3


def placements(count=20, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(count):
        edge = float(np.round(rng.uniform(4, 10), 3))
        centre = tuple(float(np.round(v, 3)) for v in rng.uniform(20 + edge / 2, 180 - edge / 2, 3))
        slope = float(rng.choice([2, 5, 10, 40]))
        out.append((centre, edge, slope))
    return out


@pytest.mark.parametrize("index", range(20 if FULL else 4))
def test_v3_seeded_small_selections_at_steep_slopes(index):
    centre, edge, slope = placements()[index]
    near = edge / 8
    box = centred(centre, edge)
    doc = cube(box, near, 40, (40 - near) / slope)
    built, plain = checked(doc, box, near, f"V3 #{index} centre {centre} edge {edge} slope {slope:g}")
    assert built >= 3 * plain, (built, plain)


# ----------------------------------------------------------------------------- V5


def test_v5_a_slope_of_at_most_one_is_handed_over_unchanged():
    rng = np.random.default_rng(5)
    documents = [card1(200, near) for near in (2, 1.5, 1)]
    documents += [cube(centred((100, 100, 100), 20), near, far, distance)
                  for near, far, distance in ((1, 40, 50), (2, 40, 100), (4, 40, 200), (1, 20, 50), (4, 20, 200))]
    documents.append(cube(centred((200, 200, 200), 20), 3, 60, 60, edge=400, size="60 um"))       # K1, slope 0.95
    for doc in documents:
        cx, comp, handoff, _info = engine._prepare(doc)
        gradings = mesh3d_grading.resolve(cx, comp, engine._mesh_options(doc, comp)["gradings"])
        assert all((g.far - g.near) / g.distance <= 1 for g in gradings)
        assert [g.distance for g in mesh3d_grading.handed(gradings)] == [g.distance for g in gradings]
        domain = comp.domain
        lo = np.array([engine._metres(domain[k]) for k in ("xmin", "ymin", "zmin")])
        hi = np.array([engine._metres(domain[k]) for k in ("xmax", "ymax", "zmax")])
        points = lo + (hi - lo) * rng.random((20_000, 3))
        assert np.array_equal(handoff.h_field(points), mesh3d_grading.size_at(points, gradings))


def test_a_slope_above_one_is_handed_over_as_slope_one():
    doc = cube(centred((100, 100, 100), 20), 1, 40, 4)
    cx, comp, handoff, _info = engine._prepare(doc)
    (g,) = mesh3d_grading.resolve(cx, comp, engine._mesh_options(doc, comp)["gradings"])
    (h,) = mesh3d_grading.handed([g])
    assert g.distance == 4 * UM and h.distance == pytest.approx(39 * UM, rel=1e-12)
    assert (h.near, h.far) == (g.near, g.far)
    points = np.array([[100, 100, 100], [100, 100, 115], [100, 100, 149.5], [100, 100, 190]], dtype=float) * UM
    want = np.array([1, 1 + 5, 1 + 39, 40], dtype=float) * UM          # 0, 5 and 39.5 um from the box; beyond
    want[2] = 40 * UM
    assert np.allclose(handoff.h_field(points), want, rtol=1e-12, atol=0)
    # near > far is left as the document's own: the fine region is everywhere beyond the distance
    down = cube(centred((100, 100, 100), 20), 40, 10, 4)
    cx, comp, _handoff, _info = engine._prepare(down)
    (g,) = mesh3d_grading.resolve(cx, comp, engine._mesh_options(down, comp)["gradings"])
    assert mesh3d_grading.handed([g])[0].distance == g.distance


# ----------------------------------------------------------------------------- V6


def test_v6_a_selection_thinner_than_two_near_is_taken_and_reached_within_the_bound():
    plate = ((90, 90, 99.5), (110, 110, 100.5))                 # 1 um thick, graded with near 2 um
    doc = cube(plate, 2, 40, 10)
    mesh = build_mesh3d(doc).mesh                               # not refused
    sampled = smallest_sampled(doc) / (2 * UM)
    print(f"V6 plate 1 um thick, near 2 um: built {len(mesh.tets)}, smallest sampled / near {sampled:.3f}")
    assert sampled <= 2.27 + 1e-9


# ----------------------------------------------------------------------------- N1

NOTE = "I-MESH-GRADING-CAPPED"


def notes(result):
    return [d for d in result.diagnostics if d.code == NOTE]


def said(i, near, far, distance):
    """The note's words for entry i, the lengths in um; the handed distance is recomputed here."""
    number = lambda x: f"{x:.12g}"                                   # noqa: E731
    as_if = number(max(distance, far - near))
    return (f"mesh.controls[{i}]: the grading asks the size to go from {number(near)} um to {number(far)} um over "
            f"{number(distance)} um, {(far - near) / distance:.3g} times faster than the distance; it is meshed as if "
            f"refinement_distance were {as_if} um. A refinement_distance below {as_if} um gives the same mesh"), as_if


def test_n1_the_words_of_the_registered_case():
    words, as_if = said(0, 1, 40, 4)
    assert as_if == "39" and words == (
        "mesh.controls[0]: the grading asks the size to go from 1 um to 40 um over 4 um, 9.75 times faster than "
        "the distance; it is meshed as if refinement_distance were 39 um. A refinement_distance below 39 um gives "
        "the same mesh")


@pytest.mark.parametrize("near, far, distance", [(1, 40, 4), (0.75, 37.3, 5.5), (2, 40, 30)])
def test_n1_a_capped_grading_says_so_and_the_distance_it_names_gives_the_same_mesh(near, far, distance):
    box = centred((112.5, 106.25, 100), 6)
    doc = cube(box, near, far, distance)
    words, as_if = said(0, near, far, distance)
    built, estimate = build_mesh3d(doc), estimate_mesh3d(doc)
    for result in (built, estimate):
        (note,) = notes(result)
        assert (note.severity, note.path, note.message) == ("info", "mesh.controls[0]", words)
    stated = cube(box, near, far, float(as_if))
    again = build_mesh3d(stated)
    assert digest(again.mesh) == digest(built.mesh)
    assert notes(again) == [] and notes(estimate_mesh3d(stated)) == []
    assert estimate_mesh3d(stated).tetrahedra == estimate.tetrahedra


def test_n1_no_note_for_a_slope_of_at_most_one_or_a_grading_that_is_fine_far_away():
    box = centred((100, 100, 100), 20)
    for near, far, distance in ((1, 40, 39), (4, 40, 200), (40, 10, 4), (5, 5, 1)):
        doc = cube(box, near, far, distance, size="40 um")
        assert notes(estimate_mesh3d(doc)) == [], (near, far, distance)
    assert notes(build_mesh3d(cube(box, 4, 40, 36))) == []
    assert notes(build_mesh3d(card1())) == [] and notes(estimate_mesh3d(card1())) == []


def test_n1_once_per_capped_entry_at_its_own_index():
    doc = card1(200, 4)                                              # slope 0.18: no note
    doc["mesh"]["controls"].append({"select": "SiO2", "element_size": "20 um"})
    doc["mesh"]["controls"].append({"select": {"feature": "via"}, "near": "2 um", "far": "40 um",
                                    "refinement_distance": "4 um"})
    doc["mesh"]["controls"].append({"select": {"feature": "via"}, "near": "3 um", "far": "40 um",
                                    "refinement_distance": "10 um"})
    found = notes(estimate_mesh3d(doc))
    assert [(d.path, d.message) for d in found] == [("mesh.controls[2]", said(2, 2, 40, 4)[0]),
                                                    ("mesh.controls[3]", said(3, 3, 40, 10)[0])]
    assert [(d.path, d.message) for d in notes(build_mesh3d(doc))] == [(d.path, d.message) for d in found]


def test_n1_the_code_is_registered_as_info():
    from physmat import units
    entry = units.DIAGNOSTIC_CODES[NOTE]
    assert entry["severity"] == "info" and entry["en"] == (
        "A 3d distance grading asks the element size to change faster than the distance from the selection; it is "
        "meshed with the size changing as fast as the distance.") and entry["ko"]
