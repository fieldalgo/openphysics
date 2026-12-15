# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive on the NIST benchmarks: efficiency index (default) and rates (heavy rows).

Pre-registered (before any result; docs/packages/galerkin/adaptive2d.md), on the reentrant corner L, the peak P
and the wave front W of adaptive2d_cases, theta 0.5, node_count_limit 1e5 (P1) / 4e4 (P2):
- default: L, P1, node_count_limit 5e3: the efficiency index I = eta / ||grad(u - T_h)|| is in [0.5, 10] for
  every solve with at least 1000 unknowns.
- B: the least-squares slope of log ||e|| against log N over the solves with N >= N_end / 30 (at least 4) is
  <= -0.45 for P1; B2: <= -0.90 for P2. B-L': the uniform L sequence (size 0.25 * 2^-j until N >= 1e5) has
  slope in [-0.40, -0.28].
- I: P1 in [0.5, 10], P2 in [0.5, 20] for N >= 1000; max / min over the fit window <= 2.
- C0: at the last P1 solve, the 8 x 8 rule with 12 corner levels changes ||e|| by <= 1e-3 relative.
Measured on Linux (one thread): B -0.515 / -0.514 / -0.501, B2 -1.116 / -1.052 / -1.018, B-L' -0.318, I P1
3.45-5.81, P2 6.45-10.04, C0 <= 5.2e-7; all met.
Registered, not decidable (not asserted): B-P and B-W, the adaptive error at N_end <= 0.5 (P) / 0.8 (W) times the
uniform error interpolated there. The adaptive runs end at N 188312 and 144183, beyond the last uniform mesh
(131585), and the registered rule does not extrapolate. Reported post hoc: at N = 131585 the ratios are 0.119
and 0.520.
The heavy rows are defined only when OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1 (minutes each, about 1.5-2.6 GB).
"""
import os

import pytest

from adaptive2d_cases import PROBLEMS, energy_error, fit_slope, run, uniform, window

HEAVY = os.environ.get("OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY") == "1"
NODE_LIMIT = {1: 100_000, 2: 40_000}


def test_lshape_p1_efficiency_index_small():
    rows = []
    run("L", node_count_limit=5_000, record=rows)
    indices = [r["eta"] / r["error"] for r in rows if r["N"] >= 1000]
    assert len(indices) >= 2
    assert all(0.5 <= i <= 10.0 for i in indices), indices


if HEAVY:
    @pytest.mark.parametrize("order", [1, 2])
    @pytest.mark.parametrize("name", ["L", "P", "W"])
    def test_rates_efficiency_and_integration_heavy(name, order, record_property):
        rows = []
        result, _ = run(name, order=order, node_count_limit=NODE_LIMIT[order], record=rows)
        fit = window(rows)
        assert len(fit) >= 4
        slope = fit_slope([r["N"] for r in fit], [r["error"] for r in fit])
        indices = [r["eta"] / r["error"] for r in rows if r["N"] >= 1000]
        spread = max(r["eta"] / r["error"] for r in fit) / min(r["eta"] / r["error"] for r in fit)
        record_property(f"adaptive_{name}_p{order}", f"slope {slope:.4f} I {min(indices):.3f}-{max(indices):.3f}")
        assert slope <= (-0.45 if order == 1 else -0.90), slope
        assert all(0.5 <= i <= (10.0 if order == 1 else 20.0) for i in indices), indices
        assert spread <= 2.0, spread
        if order == 1:
            fine, _ = energy_error(PROBLEMS[name], result.mesh.nodes, result.mesh.triangles, result.temperature,
                                   None, n=8, levels=12)
            assert abs(fine - rows[-1]["error"]) / fine <= 1e-3

    def test_uniform_lshape_slope_heavy():
        rows = uniform("L")
        fit = [r for r in rows if r["N"] >= rows[-1]["N"] / 30]
        assert -0.40 <= fit_slope([r["N"] for r in fit], [r["error"] for r in fit]) <= -0.28

    @pytest.mark.parametrize("name,bound", [("P", 0.5), ("W", 0.8)])
    def test_adaptive_against_uniform_reported_heavy(name, bound, record_property):
        """Registered, not decidable: reported, not asserted (see the module docstring)."""
        import numpy as np
        rows = []
        run(name, record=rows)
        uni = uniform(name)
        un, ue = np.array([r["N"] for r in uni], float), np.array([r["error"] for r in uni])
        an, ae = np.array([r["N"] for r in rows], float), np.array([r["error"] for r in rows])
        at = float(np.exp(np.interp(np.log(un[-1]), np.log(an), np.log(ae))))
        record_property(f"adaptive_uniform_ratio_{name}",
                        f"N_end {int(an[-1])} beyond uniform {int(un[-1])}: ratio at {int(un[-1])} = {at / ue[-1]:.3f} "
                        f"(registered bound {bound}, not decidable)")
