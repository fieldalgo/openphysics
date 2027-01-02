"""The crossing warning by depth (registration XW, 2026-12-24, version 2 and its review): an edge with no formed pair
at either end that passes through the other body (or, for self-contact, another part of its own) between the nodes
is named when a point of its chord lies deeper than DEPTH of the reference length below the surface.

XW1 X plates, XW2 bars and XW3(c) the review's correct runs; XW2 and most of XW3(c) are slow: tools/shards/added
lists them, so pull requests leave them out and main runs them. XW3(a) and (b), XW5 and XW6 are measured over the
pair and self-contact suites, and recorded on the page with the criteria not met."""


import tracemalloc

import numpy as np
import pytest

import explicit_crossing_cases as xc
from galerkin import _contact_search as cs, _pair_contact as pcm
from galerkin.mesh3d import Mesh3D, box_mesh



@pytest.mark.parametrize("mode", ["pair", "self"])
@pytest.mark.parametrize("cells", [1, 2, 4])
@pytest.mark.parametrize("offset", [0.25, 0.5, 0.75])
def test_xw1_x_plates_crossing_between_their_nodes_warn(mode, cells, offset):
    r = xc.x_plates(cells, offset, mode)
    assert r["warned"] and r["first"] <= 1e-4 + 0.002


@pytest.mark.parametrize("mode", ["pair", "self"])
@pytest.mark.parametrize("cells", [1, 2, 4])
def test_xw1_at_offset_zero_the_plates_pair_and_stay_silent(mode, cells):
    # at offset 0 a node line of each plate lies on the other's face, its nodes pair and hold: the true overlap stays
    # small, so the silence is right (corrected 2027-01-02: the 1.4 to 1.8 mm recorded before was the upper plate's
    # lowest node beside the lower plate, inside nothing)
    r = xc.x_plates(cells, 0.0, mode)
    assert not r["warned"] and r["overlap"] < 2e-4 and r["passed_anywhere"] > 1e-3


def test_xw1_the_true_overlap_sees_plates_that_pass_with_contact_off():
    r = xc.x_plates(2, 0.0, "none")
    assert r["overlap"] > 1.9e-3


@pytest.mark.parametrize("mode", ["pair", "self"])
@pytest.mark.parametrize("rotation", ["none", "corner"])
def test_xw3c_drops_stay_silent(mode, rotation):
    assert not xc.drop(rotation, mode)["warned"]


@pytest.mark.parametrize("mode", ["pair", "self"])
def test_xw2_a_bar_driven_into_a_block_is_stopped_by_contact(mode):
    # registered, not met as a test of the warning (the page): contact stops the bar in all 20 placements, so
    # nothing passes and the silence is right
    for seed in range(20):
        r = xc.bar_through_block(seed, mode)
        assert r is not None and not r["warned"] and r["passed"] < 0

@pytest.mark.parametrize("mode", ["pair", "self"])
def test_xw2_post_hoc_a_bar_standing_through_a_block_warns(mode):
    for seed in range(20):
        r = xc.bar_across_block(seed, mode)
        assert r is not None and r["warned"]

@pytest.mark.parametrize("mode", ["pair", "self"])
def test_xw3c_the_reviews_correct_runs_stay_silent(mode):
    for a, b in ((3, 15), (4, 24)):
        for below in (False, True):
            assert not xc.coarse_fine(a, b, below, mode)["warned"]
    for rotation in xc.DROPS:
        assert not xc.drop(rotation, mode)["warned"]
    for i in range(len(xc.SLIDES)):
        assert not xc.slide(i, mode)["warned"]

def test_xw3c_three_sheets_stay_silent():
    assert not xc.sheets()["warned"]

def test_xw3c_the_bent_corner_warns_where_a_finer_run_shows_a_passage():
    coarse = xc.bent_corner(12)
    fine = xc.bent_corner(24, record=True)
    assert coarse["warned"]
    assert fine["deepest"] > 0.25*fine["reference"]      # decided before the run: then the warning is right


@pytest.mark.parametrize("mode, expected", [("pair", [0, 8]), ("self", [8, 8])])
def test_an_edge_whose_end_lies_inside_the_block_counts(mode, expected):
    # from the review: a chord from one crossing to an end inside the body; left out, this case gives no crossing
    assert xc.bar_end_in_block(mode) == expected


def _one_long_edge(mode):
    """A bar of fine cells pushed into a block of fine cells, and the bar's edges with one across the whole block: every edge
    is near every face then, as on a mesh much finer in one place. Returns the check at that state."""
    block, bar = box_mesh(0.02, 0.02, 0.02, 20, 20, 20), box_mesh(0.002, 0.002, 0.02, 3, 3, 24)
    mesh, offs = xc.join((block, (0, 0, 0), "k"), (bar, (0.0061, 0.0072, 0.01008), "b"))
    a, b = xc._skins(mesh, offs)
    pairs, own = ({("a", "b"): 0.0}, None) if mode == "pair" else ({}, {"a": (np.concatenate([a, b]), 0.0)})
    contact = pcm.PairContact(Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"a": a, "b": b}), np.ones(mesh.num_nodes), pairs, 1.0, 1.0, own)
    edges = pcm._Tag(b, mesh.num_nodes).edges
    x = mesh.nodes
    corners = [int(np.argmin(np.linalg.norm(x[:offs[1]] - at, axis=1))) for at in (0.0, 0.02)]
    return lambda: contact._deep_crossings(x, np.vstack([edges, corners]), "a", mode == "self")


@pytest.mark.parametrize("mode", ["pair", "self"])
def test_many_edges_near_many_faces_cost_time_and_not_memory(mode, monkeypatch):
    # millions of pairs of an edge and a face, whose one table took 0.57 GB (0.76 GB for self-contact). The count and the
    # margin are the same whatever the size of a piece
    check = _one_long_edge(mode)
    tracemalloc.start()
    try:
        found = check()
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert found[0] > 0 and peak < 0.25e9
    for pairs, candidates in ((10**9, 10**9), (5000, 70_000)):
        monkeypatch.setattr(pcm, "PAIRS", pairs)
        monkeypatch.setattr(cs, "CANDIDATES", candidates)
        assert check() == found


def test_closest_points_and_depths_are_the_same_bits_in_pieces(monkeypatch):
    rng = np.random.default_rng(5)
    corners = rng.uniform(-1, 1, (4, 3000, 3))
    mesh, _ = xc.join((box_mesh(1.0, 1.0, 1.0, 4, 4, 4), (0, 0, 0), "a"), (box_mesh(1.0, 1.0, 1.0, 3, 3, 3), (0.31, 0.27, 0.45), "b"))
    labels = np.repeat([0, 1], [125, 64])

    def both():
        overlap = pcm.UndeclaredOverlap(mesh, labels)
        references = overlap._references(mesh.nodes)
        return [*pcm.closest_points(*corners), *(part for b in (0, 1) for part in overlap._depths(
            mesh.nodes, b, overlap.nodes[1 - b], references[b]))]
    whole = both()
    assert min(len(whole[2]), len(whole[5])) > 5                          # nodes of each inside the other
    monkeypatch.setattr(pcm, "PAIRS", 400)
    for got, want in zip(both(), whole, strict=True):
        np.testing.assert_array_equal(got, want)
