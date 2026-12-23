# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: what the arc-length path says about its branch and its cost.

- The engine counts its factorizations of the tangent (LU of K, LDLᵀ of its symmetric part): a deterministic cost.
"""
import numpy as np
import pytest
import scipy.linalg as la

from galerkin import _frame3d_nonlinear as nl
from galerkin.frame3d import solve_frame_3d_nonlinear
from test_frame3d_nonlinear_control import shallow_arch


def _arch_path(**arc):
    nodes, members, held, force, crown = shallow_arch(chords=8)
    return solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                    arc_length={"max_steps": 12, **arc})


def test_the_engine_counts_its_factorizations_of_the_tangent(monkeypatch):
    calls = []
    lu, ldl = la.lu_factor, la.ldl
    monkeypatch.setattr(nl.la, "lu_factor", lambda *a, **k: calls.append("lu") or lu(*a, **k))
    monkeypatch.setattr(nl.la, "ldl", lambda *a, **k: calls.append("ldl") or ldl(*a, **k))
    before = nl.factorization_count()
    _arch_path()
    first = nl.factorization_count() - before
    assert first == len(calls) > 0 and {"lu", "ldl"} <= set(calls)
    before = nl.factorization_count()
    _arch_path()
    assert nl.factorization_count() - before == first                  # deterministic

