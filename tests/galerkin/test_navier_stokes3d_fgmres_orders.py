# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the inner velocity solve: the V1 orders measured again (K1'),
manufactured case. Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md): the finest-pair
orders at n = 2, 4, 8 meet 2.8 / 1.8 / 1.8 and differ from the direct solver's by at most 0.01.
"""
import numpy as np
import pytest

from galerkin import _navier_stokes3d_krylov as kr
import test_navier_stokes3d as t
from test_navier_stokes3d_krylov_orders import _orders

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _inner_velocity_solve(monkeypatch):
    """The inner velocity solve with flexible GMRES (the method these rows were registered for)."""
    monkeypatch.setitem(kr.INJECT, "method", "inner")


def test_k1prime_orders_match_direct_manufactured(record_property):
    solve, rho = t.solve_m, 20.0
    gm = _orders(solve, rho, solver="gmres")
    direct = _orders(solve, rho)
    record_property("k1p_orders_manufactured", {"gmres": gm.tolist(), "direct": direct.tolist()})
    assert gm[0] >= 2.8 and gm[1] >= 1.8 and gm[2] >= 1.8, gm
    assert np.max(np.abs(gm - direct)) <= 0.01, (gm, direct)
