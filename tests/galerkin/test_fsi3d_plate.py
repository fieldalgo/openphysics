# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d: Richter's elastic plate in a duct at level L1 (slow; about 20 minutes on one thread).

Registered before any coupled 3D run (2026-12-23, with amendments 1 and 2); the half domain z <= 0, "direct" flow
solves (about 28,500 unknowns). Reference: the verification study's extrapolated drag 1.3325 N at the corrected
peak 0.2 m/s.
- B-inflow: with the peak 0.2 m/s the drag is within 10 % of 1.3325 N; with the printed 0.3 m/s it is more than
  40 % off.
- F1 <= 1e-13, F2 <= 1e-9, F3 <= 1e-10, F4 <= 1e-8 at the converged L1 state; each fluid interface node loads the solid node at the same
  place (amendment 3).
- R: with E x 1e4 and E x 1e6, max |d| E agrees within 1 %; at E x 1e6 the coupled interface force equals the
  force of solve_navier_stokes_3d around the undeformed plate within 1e-5 relative.
B at L2 (the 5 % gate and the fall from L1 to L2) and B-soft are runs of the study outside the test suite.
"""
import numpy as np
import pytest

import fsi3d_cases as c3

pytestmark = pytest.mark.slow
REFERENCE = c3.RICHTER_REFERENCE["drag"]


@pytest.fixture(scope="module")
def l1():
    return c3.run_plate(1)[0]


@pytest.fixture(scope="module")
def rigid():
    stiff = {scale: c3.run_plate(1, youngs=c3.RICHTER_YOUNGS * scale)[0] for scale in (1e4, 1e6)}
    return stiff, c3.rigid_plate_force(1)


def test_b_inflow_corrected_peak_agrees(l1, record_property):
    error = abs(l1["drag"] / REFERENCE - 1)
    record_property("drag", l1["drag"])
    record_property("relative_error", error)
    assert error <= 0.10, error


def test_b_inflow_printed_peak_does_not(record_property):
    drag = c3.run_plate(1, peak=0.3)[0]["drag"]
    error = abs(drag / REFERENCE - 1)
    record_property("drag", drag)
    record_property("relative_error", error)
    assert error > 0.40, error


@pytest.mark.parametrize("check,limit", [("F1", 1e-13), ("F2_interface", 1e-9), ("F2_reactions", 1e-9),
                                         ("F3", 1e-10), ("F4", 1e-8), ("node_gap", 0.0)])
def test_f_and_t_at_l1(l1, check, limit, record_property):
    value = l1["checks"][check]
    record_property(check, value)
    assert value <= limit, (check, value)


def test_r_stiff_plates_respond_linearly(rigid, record_property):
    stiff, _force = rigid
    product = {s: stiff[s]["max_displacement"] * c3.RICHTER_YOUNGS * s for s in stiff}
    spread = abs(product[1e6] / product[1e4] - 1)
    record_property("relative_spread", spread)
    assert spread <= 1e-2, spread


def test_r_the_stiffest_plate_feels_the_rigid_flow(rigid, record_property):
    stiff, force = rigid
    coupled = np.asarray(stiff[1e6]["force"])
    error = float(np.linalg.norm(coupled - force) / np.linalg.norm(force))
    record_property("relative_error", error)
    assert error <= 1e-5, error
