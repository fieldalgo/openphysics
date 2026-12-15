# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes with solver="gmres": the V1 convergence orders measured again (K1 c), manufactured case;
the Beltrami case is in test_navier_stokes3d_krylov_orders_beltrami.py.

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md): with solver="gmres" the
finest-pair orders at n = 2, 4, 8 meet 2.8 / 1.8 / 1.8 and differ from the direct solver's by at most 0.01.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t

pytest.importorskip("pyamg")


def _orders(solve, rho, **kwargs):
    errs = []
    for n in (2, 4, 8):
        result, exact = solve(n, rho, **kwargs)
        (eu, eg, ep), (nu, ng, np_) = t.cases.errors(result, *exact)
        errs.append((eu/nu, eg/ng, ep/np_))
    errs = np.array(errs)
    return np.array([t.cases.orders(errs[:, k])[-1] for k in range(3)])


def test_k1c_gmres_orders_match_direct_manufactured(record_property):
    case, solver, rho = "m", t.solve_m, 20.0
    gm = _orders(solver, rho, solver="gmres")
    direct = _orders(solver, rho)
    record_property(f"k1c_{case}", {"gmres": gm.tolist(), "direct": direct.tolist()})
    assert gm[0] >= 2.8 and gm[1] >= 1.8 and gm[2] >= 1.8, gm
    assert np.max(np.abs(gm - direct)) <= 0.01, (gm, direct)
