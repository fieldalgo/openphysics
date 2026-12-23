"""D17: a block tipping off a table's edge, the default (no rim hold) against a rigid block on a fixed edge (slow).

Registered after the review of the rim hold (2026-12-23): D17a is the review's cube (post hoc), D17b a held-out 2:1
block at 0.5 m/s. The page has both tables (25 and 12.5 mm cells) and the runs with the hold of amendment 3, which is
not in the engine; this test runs the coarse table, which decides D17 as the fine one does.
"""

import pytest

import explicit_pair_contact_cases as cases


@pytest.mark.slow
@pytest.mark.parametrize("case", ["a", "b"])
def test_d17_the_block_tips_over_the_edge_like_a_rigid_block(case):
    r = cases.tipping(case, 0.025)
    assert r["gate"], (r["theta"], r["theta_rigid"])
    assert r["energy"] <= 1e-3
    assert not r["warnings"]
