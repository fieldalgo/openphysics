# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc (2027-01-02): two things the RANS-SA result did not tell.

1. The y+ warning named one measurement (c_f 6.5 % high at y+ 21) at every y+; at nu = 2e-9 on the flat plate
   meshes (largest first-vertex y+ 71, 48, 36) c_f more than doubled with each halving of the mesh. Its text now
   says what was measured nearest to the y+ it found, and where nothing was measured. When it warns is unchanged.
2. Negative nt (the model's negative branch, mu_t = 0 there) was not reported; the result now has their number and
   the smallest nt / nu. The answer's arrays are unchanged.
"""
import warnings

import numpy as np
import pytest

import galerkin.rans as gr
from galerkin.mesh import rectangle_mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")


def test_the_y_plus_warning_says_what_was_measured_nearest():
    assert gr.WALL_Y_PLUS_LIMIT == 5.0                                   # when it warns is as before
    low, between, above_21, far = (gr._y_plus_measured(v) for v in (8.0, 15.0, 25.0, 50.0))
    assert "within 1.4 %" in low and "up to y+ 11.3" in low and "nothing" not in low
    assert "6.5 % high at y+ 21" in between and "nothing was measured between them" in between
    assert "nothing was measured between y+ 21 and 36" in above_21 and "more than doubled" in above_21
    assert "more than doubled each time the mesh was halved" in far and "not usable" in far
    assert all("turbulent flat plate" in t for t in (low, between, above_21, far)) and "turbulent boundary layer" in far
    assert "6.5 %" not in far


def test_a_result_reports_its_negative_working_variable():
    mesh = rectangle_mesh(4.0, 1.0, 16, 8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = solve_rans_spalart_allmaras_2d(
            mesh, mass_density=1.0, dynamic_viscosity=1e-4, wall_tags=("bottom", "top"),
            prescribed_velocity={"left": lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)},
            prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 3e-4 * 4 * y * (1 - y)},
            initial_velocity=(1.0, 0.0))
    nt = r.spalart_allmaras_working_variable
    assert isinstance(r.negative_working_variable_count, int)
    assert r.negative_working_variable_count == int(np.sum(nt < 0))
    assert r.working_variable_min_over_nu == float(np.min(nt) / 1e-4)
    assert r.UNITS["negative_working_variable_count"] == "1" and r.UNITS["working_variable_min_over_nu"] == "1"
