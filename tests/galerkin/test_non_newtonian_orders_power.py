# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G4 of the non-Newtonian flow registration, case 'power_n1.5': convergence orders on the manufactured solution of
non_newtonian_mms (velocity L2 >= 2.8, velocity H1 >= 1.8, pressure L2 >= 1.8 on the last two pairs of 8, 16, 32, 64).
One case per file to keep each file under the suite's per-file time limit."""
from non_newtonian_mms import check_orders


def test_g4_manufactured_orders(record_property):
    check_orders('power_n1.5', record_property)


def test_g4_start_from_the_solver_default(monkeypatch, record_property):
    """Post hoc: the order tests start Newton from the exact interpolant (cost only). Here the Carreau case at
    n = 16 is solved from the solver's own start, and both starts reach the same solution at a tight tolerance."""
    import numpy as np
    import galerkin.non_newtonian as nn
    import non_newtonian_mms as mms
    monkeypatch.setattr(nn, "_TOLERANCE", 1e-15)
    law, mu, rho = mms.CASES["carreau"]
    _p, u_default, _pr, history = mms.solve(16, law, mu, rho, start_from_exact=False)
    _p, u_exact, _pr, _h = mms.solve(16, law, mu, rho, start_from_exact=True)
    d = float(np.max(np.abs(u_default - u_exact)) / np.max(np.abs(u_exact)))
    record_property("difference", d)
    print("default start", len(history), "steps, difference", d)
    assert len(history) > 0 and d <= 1e-11
