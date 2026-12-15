# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the P2 to P1 two-level velocity preconditioner: accuracy against
the direct solve (K1'), the gates of test_navier_stokes3d_fgmres_accuracy.py.
"""
import pytest

from galerkin import _navier_stokes3d_krylov as kr
from test_navier_stokes3d_fgmres_accuracy import test_k1prime_gmres_matches_direct as _k1prime

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _p_multigrid(monkeypatch):
    """The P2 to P1 two-level velocity preconditioner with flexible GMRES (the method these rows were registered
    for after the inner-solve method missed the mesh-independence gate)."""
    monkeypatch.setitem(kr.INJECT, "method", "p_multigrid")


def test_k1prime_pmg_matches_direct(record_property):
    _k1prime(record_property)
