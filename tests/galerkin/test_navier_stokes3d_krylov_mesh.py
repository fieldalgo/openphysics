# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes with solver="gmres" and the LSC Schur complement: mesh independence of the GMRES
iteration counts (K2) and, with OPENPHYSICS_NS3D_HEAVY=1 only, the size, time and accuracy rows (K5).

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md): the mean GMRES iterations per
linear solve (Picard and Newton, the Stokes start excluded) must satisfy it(8)/it(4) <= 1.5 and, in the heavy rows,
it(16)/it(8) <= 1.3, for the manufactured case at rho = 20 and the Beltrami case at rho = 10. Registered, not met
(first run, 2026-12-15): it(8)/it(4) = 84.8/46.0 = 1.84 (M) and 67.0/40.25 = 1.66 (B); it(16)/it(8) = 124.75/84.8 =
1.47 (M) and 124.3/67.0 = 1.86 (B). These rows therefore record the counts and ratios without asserting the gate;
the counts and the docs keep the registered gate and the measured numbers.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import navier_stokes3d as ns3d

pytest.importorskip("pyamg")

SOLVERS = {"m": (t.solve_m, 20.0), "b": (t.solve_b, 10.0)}


def mean_iterations(case, n):
    solver, rho = SOLVERS[case]
    result, exact = solver(n, rho, solver="gmres")
    counts = list(ns3d.LAST["gmres_iterations"])
    return float(np.mean(counts)), counts, result, exact


def _ratios(case, levels, record_property, label):
    rows = {n: mean_iterations(case, n)[:2] for n in levels}
    record_property(label, rows)
    return {n: rows[n][0] for n in levels}


@pytest.mark.parametrize("case", ["m", "b"])
def test_k2_iterations_from_n4_to_n8_reported(case, record_property):
    # Registered gate it(8)/it(4) <= 1.5: not met (see the module docstring); reported.
    it = _ratios(case, (4, 8), record_property, f"k2_{case}")
    record_property(f"k2_{case}_ratio", it[8]/it[4])
    assert it[8]/it[4] <= 1.5, it                       # as registered; fails (not for landing)


if t.HEAVY:
    @pytest.mark.parametrize("case", ["m", "b"])
    def test_k2_iterations_to_n16_reported(case, record_property):
        # Registered gates it(8)/it(4) <= 1.5 and it(16)/it(8) <= 1.3: not met; reported.
        it = _ratios(case, (4, 8, 16), record_property, f"k2_{case}_n16")
        record_property(f"k2_{case}_n16_ratios", (it[8]/it[4], it[16]/it[8]))
        assert it[8]/it[4] <= 1.5 and it[16]/it[8] <= 1.3, it      # as registered; fails (not for landing)

    @pytest.mark.parametrize("n", [4, 8, 16, 24])
    def test_k5_size_time_and_accuracy(n, record_property):
        # Registered: n = 16 peak RSS <= 3.0 GiB and wall time <= 20 min, n = 24 <= 8 GiB and <= 120 min (measured
        # by the per-row child-process wrapper); the errors and iteration counts are recorded here.
        import resource
        import time
        t0 = time.perf_counter()
        mean, counts, result, exact = mean_iterations("m", n)
        (eu, eg, ep), (nu, ng, np_) = t.cases.errors(result, *exact)
        record_property(f"k5_n{n}", {
            "unknowns": 3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes,
            "seconds": time.perf_counter() - t0, "mean_iterations": mean, "iterations": counts,
            "start_iterations": ns3d.LAST["gmres_start_iterations"], "nonlinear_steps": result.iteration_count,
            "errors": (eu/nu, eg/ng, ep/np_), "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024})
