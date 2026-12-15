# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the P2 to P1 two-level velocity preconditioner and flexible GMRES:
the K2' mesh-independence rows (gates it(8)/it(4) <= 1.3, it(16)/it(8) <= 1.2 on the fixed-tolerance Jacobian
measure of test_navier_stokes3d_fgmres.py), its discrimination check (without the coarse correction the gate must
break for at least one case) and, with OPENPHYSICS_NS3D_HEAVY=1 only, the n = 16 and size rows (K5'). Registered
before any result for this method (docs/packages/galerkin/navier_stokes3d.md).
"""
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import navier_stokes3d as ns3d
from test_navier_stokes3d_fgmres import _ratios

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _p_multigrid(monkeypatch):
    """The P2 to P1 two-level velocity preconditioner with flexible GMRES (the method these rows were registered
    for after the inner-solve method missed the mesh-independence gate)."""
    monkeypatch.setitem(kr.INJECT, "method", "p_multigrid")


@pytest.mark.parametrize("case", ["m", "b"])
def test_k2prime_pmg_iterations_from_n4_to_n8(case, record_property):
    it = _ratios(case, (4, 8), record_property, f"k2p_pmg_{case}")
    assert it[8]/it[4] <= 1.3, it


def test_k2prime_pmg_smoothing_only_breaks_the_gate(record_property, monkeypatch):
    monkeypatch.setitem(kr.INJECT, "coarse", False)
    ratios = {}
    for case in ("m", "b"):
        it = _ratios(case, (4, 8), record_property, f"k2p_pmg_discrimination_{case}")
        ratios[case] = it[8]/it[4]
    record_property("k2p_pmg_discrimination_ratios", ratios)
    assert max(ratios.values()) > 1.3, ratios


if t.HEAVY:
    @pytest.mark.parametrize("case", ["m", "b"])
    def test_k2prime_pmg_iterations_to_n16(case, record_property):
        it = _ratios(case, (4, 8, 16), record_property, f"k2p_pmg_{case}_n16")
        assert it[8]/it[4] <= 1.3 and it[16]/it[8] <= 1.2, it

    @pytest.mark.parametrize("n", [16, 24])
    def test_k5prime_pmg_size_time_and_accuracy(n, record_property):
        import time
        t0 = time.perf_counter()
        result, exact = t.solve_m(n, 20.0, solver="gmres")
        counts = list(ns3d.LAST["gmres_iterations"])
        (eu, eg, ep), (nu, ng, np_) = t.cases.errors(result, *exact)
        record_property(f"k5p_pmg_n{n}", {
            "unknowns": 3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes,
            "seconds": time.perf_counter() - t0, "iterations": counts,
            "start_iterations": ns3d.LAST["gmres_start_iterations"], "nonlinear_steps": result.iteration_count,
            "errors": (eu/nu, eg/ng, ep/np_)})
        assert result.newton_residuals[-1] <= 1e-10
