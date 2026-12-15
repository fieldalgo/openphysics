# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the P2 to P1 two-level velocity preconditioner: the V1 orders
measured again (K1'), manufactured case; gates as in test_navier_stokes3d_fgmres_orders.py.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from test_navier_stokes3d_krylov_orders import _orders

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _p_multigrid(monkeypatch):
    """The P2 to P1 two-level velocity preconditioner with flexible GMRES (the method these rows were registered
    for after the inner-solve method missed the mesh-independence gate)."""
    monkeypatch.setitem(kr.INJECT, "method", "p_multigrid")


def test_k1prime_pmg_orders_match_direct_manufactured(record_property):
    solve, rho = t.solve_m, 20.0
    gm = _orders(solve, rho, solver="gmres")
    direct = _orders(solve, rho)
    record_property("k1p_pmg_orders_manufactured", {"gmres": gm.tolist(), "direct": direct.tolist()})
    assert gm[0] >= 2.8 and gm[1] >= 1.8 and gm[2] >= 1.8, gm
    assert np.max(np.abs(gm - direct)) <= 0.01, (gm, direct)
