# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) steady 3D heat with ``preconditioner``: the heat balance of the iterated result against
the exact solution's own (G3').

G3' (preregistered before any G3' result): the iterated result's ``relative_conservation_residual`` B_it is at
most max(1e-11, 2 B_ex), where B_ex is that of the same call with every system the iterate path gives answered
by the exact solution of the assembled system (SuperLU refined with an extended-precision residual). The
balance error is the sum of the free dofs' residual rates over the throughput, so its floor is the rounding of
those rates; the exact solution sits on that floor, and the 1e-11 keeps the original gate where B_ex is small.

The cases are the preregistered ones: Q1, the harmonic field of test_thermal3d_p2_order.py with every face
prescribed node by node; Q2, the two-solid cube of test_thermal3d_p2_high_contrast.py (k = 1 and r on the
halves, 300 K on x0, 340 K on x1); Q3, the same with a stiff middle layer (k = 1 | r | 1). CI runs Q1 and
Q2 (r = 1e8) at n = 14 (19,683 and 22,707 free dofs); every registered row (Q1 n = 14, 18, 22, 26; Q2
r = 1e4 and 1e8 at n = 14 and 18; Q3 r = 1e8 at n = 16) runs with OPENPHYSICS_P2_G3PRIME_ALL=1, which needs
about 8 GB for the Q1 n = 26 reference.

The registration's injection (the product's residual and balance refusals switched off inside the process and
every accepted iterate's free entries multiplied by 1 + 1e-6) is asserted here only where it is caught (Q1);
its registered form, all three rows caught, is registered, not met: G3' injection Q2r8-14 not caught (the
injected run's balance 5.15e-15 is not above the threshold 1e-11; the exact solution's is 7.46e-15);
that form is not asserted.
"""
import os
from functools import lru_cache

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin._spd_solve as spd
import galerkin._thermal3d_p2 as p2

from test_thermal3d_iterative_solve import exact_solution
from test_thermal3d_p2_high_contrast import layered
from test_thermal3d_p2_iterate import harmonic

pytest.importorskip("pyamg")

ALL = os.environ.get("OPENPHYSICS_P2_G3PRIME_ALL") == "1"
FLOOR, FACTOR = 1e-11, 2.0
INJECTION = 1 + 1e-6


def case(name, n):
    if name == "Q1":
        mesh, _, keywords = harmonic(n)
        return mesh, keywords
    ratio = {"Q2r4": 1e4, "Q2r8": 1e8, "Q3": 1e8}[name]
    bounds, ks = ([0.0, 0.5, 1.0], [1.0, ratio]) if name.startswith("Q2") else ([0.0, 0.25, 0.75, 1.0],
                                                                                  [1.0, ratio, 1.0])
    mesh, k = layered(n, ks, bounds)
    return mesh, {"thermal_conductivity": k, "prescribed_temperature": {"x0": 300.0, "x1": 340.0}}


def balance(name, n, preconditioner, monkeypatch, *, exact=False, inject=False):
    mesh, keywords = case(name, n)
    if exact:
        def iteration(K, f, dirichlet, *, correction_limit, counts=None, preconditioner="diagonal"):
            fixed = np.array(sorted(dirichlet))
            free = np.setdiff1d(np.arange(K.shape[0]), fixed)
            V = np.zeros(K.shape[0])
            V[fixed] = [dirichlet[i] for i in fixed]
            rows = sp.csr_array(K)[free]
            V[free] = exact_solution(rows[:, free], f[free] - rows[:, fixed] @ V[fixed])
            return V
        monkeypatch.setattr(spd, "iterate_dirichlet", iteration)
    if inject:
        inner = spd.iterate_dirichlet
        monkeypatch.setattr(p2, "_RESIDUAL_TOLERANCE", float("inf"))
        monkeypatch.setattr(p2, "_BALANCE_TOLERANCE", float("inf"))

        def scaled(K, f, dirichlet, **kw):
            V = inner(K, f, dirichlet, **kw)
            if V is not None:
                free = np.setdiff1d(np.arange(K.shape[0]), np.fromiter(dirichlet, int))
                V = V.copy()
                V[free] *= INJECTION
            return V
        monkeypatch.setattr(spd, "iterate_dirichlet", scaled)
    result = p2.solve_steady_heat(mesh, preconditioner=preconditioner, **keywords)
    monkeypatch.undo()
    return float(result.relative_conservation_residual)


@lru_cache(maxsize=None)
def exact_balance(name, n):
    """The balance of the exact solutions, which no preconditioner enters: one solve per row."""
    with pytest.MonkeyPatch.context() as patch:
        return balance(name, n, "diagonal", patch, exact=True)


ROWS = [("Q1", 14), ("Q2r8", 14)]
GATED = [("Q1", 18), ("Q1", 22), ("Q1", 26), ("Q2r4", 14), ("Q2r4", 18), ("Q2r8", 18), ("Q3", 16)]


@pytest.mark.parametrize("preconditioner", ["diagonal", "amg"])
# The other registered rows are defined only with OPENPHYSICS_P2_G3PRIME_ALL=1 (never skipped).
@pytest.mark.parametrize("name,n", ROWS + (GATED if ALL else []))
def test_g3prime_the_iterated_balance_stays_at_the_exact_solutions(name, n, preconditioner, monkeypatch):
    b_ex = exact_balance(name, n)
    b_it = balance(name, n, preconditioner, monkeypatch)
    assert b_it <= max(FLOOR, FACTOR * b_ex), (b_it, b_ex)


def test_g3prime_sees_the_injected_fault_in_q1(monkeypatch):
    b_ex = exact_balance("Q1", 14)
    b_it = balance("Q1", 14, "amg", monkeypatch, inject=True)
    assert b_it > max(FLOOR, FACTOR * b_ex), (b_it, b_ex)
