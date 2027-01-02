# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc (2027-01-02): what the RANS-SA result did not tell.

1. The y+ warning named one measurement (c_f 6.5 % high at y+ 21) at every y+; at nu = 2e-9 on the flat plate
   meshes (largest first-vertex y+ 71, 48, 36) c_f more than doubled with each halving of the mesh. Its text now
   says what was measured nearest to the y+ it found, and where nothing was measured. When it warns is unchanged.
"""
import pytest

import galerkin.rans as gr

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")


def test_the_y_plus_warning_says_what_was_measured_nearest():
    assert gr.WALL_Y_PLUS_LIMIT == 5.0                                   # when it warns is as before
    low, between, above_21, far = (gr._y_plus_measured(v) for v in (8.0, 15.0, 25.0, 50.0))
    assert "within 1.4 %" in low and "up to y+ 11.3" in low and "nothing" not in low
    assert "6.5 % high at y+ 21" in between and "nothing was measured between them" in between
    assert "nothing was measured between y+ 21 and 36" in above_21 and "more than doubled" in above_21
    assert "more than doubled each time the mesh was halved" in far and "not usable" in far
    assert "6.5 %" not in far

