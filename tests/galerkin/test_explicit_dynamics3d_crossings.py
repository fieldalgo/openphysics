"""The crossing warning by depth (registration XW, 2026-12-24, version 2 and its review): an edge with no formed pair
at either end that passes through the other body (or, for self-contact, another part of its own) between the nodes
is named when a point of its chord lies deeper than DEPTH of the reference length below the surface.

XW1 X plates, XW2 bars and XW3(c) the review's correct runs; XW2 and most of XW3(c) are slow: tools/shards/added
lists them, so pull requests leave them out and main runs them. XW3(a) and (b), XW5 and XW6 are measured over the
pair and self-contact suites, and recorded on the page with the criteria not met."""


import pytest

import explicit_crossing_cases as xc



@pytest.mark.parametrize("mode", ["pair", "self"])
@pytest.mark.parametrize("cells", [1, 2, 4])
@pytest.mark.parametrize("offset", [0.25, 0.5, 0.75])
def test_xw1_x_plates_crossing_between_their_nodes_warn(mode, cells, offset):
    r = xc.x_plates(cells, offset, mode)
    assert r["warned"] and r["first"] <= 1e-4 + 0.002


@pytest.mark.parametrize("mode", ["pair", "self"])
@pytest.mark.parametrize("cells", [1, 2, 4])
def test_xw1_at_offset_zero_the_plates_pair_and_stay_silent(mode, cells):
    # registered, not met (the page): at offset 0 a node line of each plate lies on the other's face, its nodes
    # pair and the edges at them are not checked; the plates go 1.4 to 1.8 mm into each other carried by pairs
    r = xc.x_plates(cells, 0.0, mode)
    assert not r["warned"] and 1e-3 < r["passed"] < 2e-3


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

