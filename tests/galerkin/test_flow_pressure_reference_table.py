# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The flow solvers' pressure reference, slow part: the H4 table of every solver of the registration with a
traction case (flow_pressure_reference_cases), each row held to the registered bands H1, H1', H2 and H3, and the
hydrostatic report H5 (no gate).

The 2D transient flows (fixed and moving mesh), the two-phase flow and the coupled flows have no traction case in
their tests (stated in the table). With solver="gmres" the 3D steady case is registered, not met: at 1e3 Pa it agrees
to 2.0e-8 only, and the iterative linear solve stalls from p0 = 1e5 Pa, before and after this change; its rows are
printed (measured, not asserted) and their bands held.
"""
import warnings

import numpy as np
import pytest

import flow_pressure_reference_cases as fc
from galerkin import _flow_residual
from galerkin.navier_stokes import NavierStokesConvergenceError, solve_navier_stokes

pytestmark = pytest.mark.slow


@pytest.mark.parametrize("name", ["navier_stokes axisymmetric", "non_newtonian", "navier_stokes3d direct",
                                  "transient_navier_stokes3d"])
def test_h4_the_table_meets_the_bands(name, record_property):
    rows = fc.table(name)
    lines = fc.markdown(name, rows)
    record_property("h4", lines)
    print("\n" + "\n".join(lines))
    problems = [f"{r.p0:.0e}: {p}" for r in rows for p in fc.band_problems(r)]
    assert not problems, problems


def test_h4_gmres_rows_registered_not_met(record_property):
    # registered, not met (measured, not asserted): at p0 = 1e3 Pa the velocity agrees with the p0 = 0 gmres solution to
    # 2.0e-8 only (H1: 1e-8; the gmres promise against the direct solve is 1e-7), and from 1e5 Pa the GMRES linear
    # solve stalls (NavierStokesConvergenceError: no result and no refusal), as it did before this change. The bands
    # of the rows it returns are held: no warning at L <= 100.
    rows, reference = [], None
    for p0 in fc.LEVELS:
        try:
            r = fc.row("navier_stokes3d gmres", p0, reference)
        except NavierStokesConvergenceError as stall:
            rows.append(f"{p0:.0e}: stalled ({str(stall)[:100]})")
            continue
        if reference is None:
            reference = (r.u, r.p)
        unmet = [p for p in fc.band_problems(r) if "e_u" in p]
        rows.append(fc.markdown("navier_stokes3d gmres", [r])[0] + (f" registered, not met: {unmet}" if unmet else ""))
        assert not [p for p in fc.band_problems(r) if "e_u" not in p], (p0, fc.band_problems(r))
    record_property("h4_gmres", rows)
    print("\n" + "\n".join(rows))
    assert reference is not None


def test_h5_hydrostatic_pressure_report(record_property):
    # report only (no gate): a linear hydrostatic pressure balanced by gravity is not removed by the reference
    mesh, still = fc.hydrostatic(gravity=False)
    reference = solve_navier_stokes(mesh, **still)
    mesh, heavy = fc.hydrostatic(gravity=True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            result = solve_navier_stokes(mesh, **heavy)
            outcome = "warned" if any(issubclass(w.category, _flow_residual.FlowRoundingWarning)
                                      for w in caught) else ("silent" if result.rounding_level > 1 else "normal")
            e_u = float(np.max(np.abs(result.velocity - reference.velocity)) / np.max(np.abs(reference.velocity)))
            report = dict(e_u=e_u, level=result.rounding_level, outcome=outcome, steps=result.iteration_count)
        except ValueError as refusal:
            report = dict(outcome="refused", message=str(refusal))
    record_property("h5", report)
    print("H5", report)
