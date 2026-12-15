# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres": the P2 to P1 two-level velocity preconditioner (block Gauss-Seidel, the
P1 vertex coarse correction with one smoothed-aggregation V-cycle, block Gauss-Seidel) with flexible GMRES, as a test
hook (_navier_stokes3d_krylov.INJECT["method"] = "p_multigrid"), tried after the inner-solve variant of
test_navier_stokes3d_fgmres.py missed the mesh-independence gate. The measures and gates are that file's (K1', K2',
K4', K5'); the discrimination check here drops the coarse correction. The rows beyond K2' at n = 4, 8 and its
discrimination are defined only when OPENPHYSICS_NS3D_HEAVY=1.

First-run verdicts (2026-12-15), kept: K2' registered, not met: it(8)/it(4) = 30/23 = 1.304 (manufactured, gate 1.3)
and 35/32 = 1.09 (Beltrami); it(16)/it(8) = 49/30 = 1.63 and 65/35 = 1.86 (gate 1.2). Discrimination met (smoothing
only: 1.74 and 1.83). K1' met (1.1e-9 at most; orders within 9e-9). K4' met at n = 8 (Re 400: 46 against 146, 0.32);
at n = 16 registered, not met (Re 400: 76 against 144, 0.528; Re 200 63 against 79, Re 300 69 against 107). K5' met:
n = 16 2.2 GiB, 2.7 min; n = 24 7.2 GiB, 12.6 min. Since K2' is not met the variant stays a hook and the K2' and
K4' n = 16 rows report.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import navier_stokes3d as ns3d
from test_navier_stokes3d_fgmres import _check, _ratios, k1prime, k1prime_orders

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _p_multigrid(monkeypatch):
    """The P2 to P1 two-level velocity preconditioner with flexible GMRES."""
    monkeypatch.setitem(kr.INJECT, "method", "p_multigrid")


@pytest.mark.parametrize("case", ["m", "b"])
def test_k2prime_pmg_iterations_from_n4_to_n8_reported(case, record_property):
    # Registered gate it(8)/it(4) <= 1.3 for both cases: not met (the manufactured case, 1.304); reported.
    it = _ratios(case, (4, 8), record_property, f"k2p_pmg_{case}")
    record_property(f"k2p_pmg_{case}_ratio", it[8]/it[4])
    assert it[8]/it[4] <= 1.3, it                              # as registered; fails for "m" (not for landing)


def test_k2prime_pmg_smoothing_only_breaks_the_gate(record_property, monkeypatch):
    # Discrimination: without the coarse correction the gate it(8)/it(4) <= 1.3 must break for at least one case.
    monkeypatch.setitem(kr.INJECT, "coarse", False)
    ratios = {}
    for case in ("m", "b"):
        it = _ratios(case, (4, 8), record_property, f"k2p_pmg_discrimination_{case}")
        ratios[case] = it[8]/it[4]
    record_property("k2p_pmg_discrimination_ratios", ratios)
    assert max(ratios.values()) > 1.3, ratios


if t.HEAVY:
    @pytest.mark.parametrize("case", ["m", "b"])
    def test_k2prime_pmg_iterations_to_n16_reported(case, record_property):
        # Registered gates it(8)/it(4) <= 1.3 and it(16)/it(8) <= 1.2: not met; reported.
        it = _ratios(case, (4, 8, 16), record_property, f"k2p_pmg_{case}_n16")
        record_property(f"k2p_pmg_{case}_n16_ratios", (it[8]/it[4], it[16]/it[8]))
        assert it[8]/it[4] <= 1.3 and it[16]/it[8] <= 1.2, it  # as registered; fails (not for landing)

    def test_k1prime_pmg(record_property):
        out = k1prime(record_property, "k1p_pmg")
        assert all(v["final_residual"] <= 1e-10 and v["velocity"] <= 1e-7 and v["pressure"] <= 1e-7
                   for v in out.values()), out

    @pytest.mark.parametrize("case", ["m", "b"])
    def test_k1prime_pmg_orders(case, record_property):
        gm, direct = k1prime_orders(case, record_property, f"k1p_pmg_orders_{case}")
        assert gm[0] >= 2.8 and gm[1] >= 1.8 and gm[2] >= 1.8 and np.max(np.abs(gm - direct)) <= 0.01, (gm, direct)

    def test_k4prime_pmg_n8(record_property):
        _check(8, record_property)

    def test_k4prime_pmg_n16_reported(record_property):
        # Registered gate at Re 400: not met at n = 16 (0.528 against 0.5); reported.
        _check(16, record_property)                            # as registered; fails (not for landing)

    @pytest.mark.parametrize("n", [16, 24])
    def test_k5prime_pmg_size_time_and_accuracy(n, record_property):
        # Registered: n = 16 <= 3.0 GiB and <= 20 min, n = 24 <= 8 GiB and <= 120 min (the per-row child wrapper
        # measures memory and time); errors and iteration counts are recorded here.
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
