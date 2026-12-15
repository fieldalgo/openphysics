# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the inner velocity solve and flexible GMRES: accuracy against the
direct solve (K1'), with the gates of the earlier K1: final normalized residual <= 1e-10 and velocity and pressure
within 1e-7 of the direct solution on six cases. Registered before any code or result
(docs/packages/galerkin/navier_stokes3d.md).
"""
import numpy as np
import pytest

from galerkin import _navier_stokes3d_krylov as kr
from test_navier_stokes3d_krylov import _cases

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _inner_velocity_solve(monkeypatch):
    """The inner velocity solve with flexible GMRES (the method these rows were registered for)."""
    monkeypatch.setitem(kr.INJECT, "method", "inner")


def test_k1prime_gmres_matches_direct(record_property):
    out = {}
    for name, (gm, direct) in _cases(solver="gmres").items():
        velocity = float(np.max(np.abs(gm.velocity - direct.velocity))/np.max(np.abs(direct.velocity)))
        pressure = float(np.max(np.abs(gm.pressure - direct.pressure))/np.max(np.abs(direct.pressure)))
        final = gm.newton_residuals[-1] if gm.newton_residuals else 0.0
        out[name] = {"velocity": velocity, "pressure": pressure, "final_residual": final}
    record_property("k1p", out)
    assert all(v["final_residual"] <= 1e-10 for v in out.values()), out
    assert all(v["velocity"] <= 1e-7 and v["pressure"] <= 1e-7 for v in out.values()), out
