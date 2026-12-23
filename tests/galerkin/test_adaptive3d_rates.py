# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive3d: efficiency index (default) and rates (heavy rows) on the edge and peak problems.

Pre-registered (before any result; docs/packages/galerkin/adaptive3d.md), theta 0.5, node_count_limit 2e5:
- default: the edge problem E, node_count_limit 1e4: eta / ||grad(u - T_h)|| in [0.5, 20] for N >= 1000.
- B: slope of log ||e|| against log N over the solves with N >= N_end / 30 (at least 4) <= -0.30 for E and
  P (optimal -1/3). B-E': the uniform E sequence (three bisection sweeps per step from cell 0.5 until
  N >= 2e5) has slope in [-0.26, -0.18] (theory -2/9). Registered, not decidable as run: that sequence ends at
  N = 815425 and its window holds 2 meshes (registered: at least 4); the slope over them is -0.225, reported.
- I: eta / ||e|| in [0.5, 20] for N >= 1000 and max/min over the fit window <= 2.
- C0: at the last solve, the 8-point rule (and three red levels on E) changes ||e|| by <= 1e-3.
Measured (Linux, one thread): B E -0.342, P -0.347; I E 3.62-3.82, P 5.42-5.62, spread <= 1.03; C0 <= 1.5e-4; met.
The heavy rows are defined only when OPENPHYSICS_GALERKIN_ADAPTIVE3D_HEAVY=1.
"""
import os

import numpy as np
import pytest

from adaptive3d_cases import PROBLEMS, energy_error, fit_slope, initial_mesh, run, window

HEAVY = os.environ.get("OPENPHYSICS_GALERKIN_ADAPTIVE3D_HEAVY") == "1"


def test_edge_efficiency_index_small():
    rows = []
    run("E", node_count_limit=10_000, record=rows)
    indices = [r["eta"] / r["error"] for r in rows if r["N"] >= 1000]
    assert len(indices) >= 2
    assert all(0.5 <= i <= 20.0 for i in indices), indices


if HEAVY:
    @pytest.mark.parametrize("name", ["E", "P"])
    def test_rates_efficiency_and_integration_heavy(name, record_property):
        rows = []
        result, _ = run(name, record=rows)
        fit = window(rows)
        assert len(fit) >= 4
        slope = fit_slope([r["N"] for r in fit], [r["error"] for r in fit])
        indices = [r["eta"] / r["error"] for r in rows if r["N"] >= 1000]
        spread = max(r["eta"] / r["error"] for r in fit) / min(r["eta"] / r["error"] for r in fit)
        record_property(f"adaptive3d_{name}", f"slope {slope:.4f} I {min(indices):.3f}-{max(indices):.3f} "
                                              f"spread {spread:.3f}")
        assert slope <= -0.30, slope
        assert all(0.5 <= i <= 20.0 for i in indices), indices
        assert spread <= 2.0, spread
        fine, _ = energy_error(PROBLEMS[name], result.mesh.nodes, result.mesh.tets, result.temperature, n=8, levels=3)
        assert abs(fine - rows[-1]["error"]) / fine <= 1e-3

    def test_uniform_edge_slope_heavy(record_property):
        from galerkin import adaptive3d
        from adaptive3d_cases import data_for
        state = adaptive3d.KuhnBisection(initial_mesh("E"))
        data = data_for("E")
        rows = []
        while True:
            # a bisected mesh is no longer a Kuhn mesh, so it is solved through the module's own solve
            mesh = state.mesh()
            k = np.ones(len(mesh.tets))
            T, _, _, _ = adaptive3d._solve(mesh, k, data["heat_source_density"], data["prescribed_temperature"],
                                           "diagonal")
            error, _ = energy_error(PROBLEMS["E"], mesh.nodes, mesh.tets, T)
            rows.append({"N": len(mesh.nodes), "error": error})
            if rows[-1]["N"] >= 200_000:
                break
            for _ in range(3):
                state.refine(np.arange(len(state.tets)))
        fit = window(rows)
        two = fit_slope([r["N"] for r in fit], [r["error"] for r in fit])
        record_property("adaptive3d_uniform_E", f"{len(fit)} meshes in the window, slope over them {two:.4f}")
        # registered, not decidable: the rule (N >= 2e5) ends at N = 815425 and the window N >= N_end/30 holds 2
        # meshes, fewer than the registered 4; the slope over them (-0.225) is reported, not asserted
        if len(fit) >= 4:
            assert -0.26 <= two <= -0.18, two
