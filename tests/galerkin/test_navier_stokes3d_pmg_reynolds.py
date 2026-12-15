# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the P2 to P1 two-level velocity preconditioner: the K4' Schur
check at Re 400 (gates and ladder of test_navier_stokes3d_fgmres_reynolds.py), n = 8 here and n = 16 only with
OPENPHYSICS_NS3D_HEAVY=1.
"""
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from test_navier_stokes3d_fgmres_reynolds import _check

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _p_multigrid(monkeypatch):
    """The P2 to P1 two-level velocity preconditioner with flexible GMRES (the method these rows were registered
    for after the inner-solve method missed the mesh-independence gate)."""
    monkeypatch.setitem(kr.INJECT, "method", "p_multigrid")


def test_k4prime_pmg_n8(record_property):
    _check(8, record_property)


if t.HEAVY:
    def test_k4prime_pmg_n16(record_property):
        _check(16, record_property)
