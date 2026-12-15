# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive on the NIST benchmarks: efficiency index (default) and rates (heavy rows).

Pre-registered (before any result; docs/packages/galerkin/adaptive2d.md):
- default: the L-shaped reentrant corner, P1, node_count_limit 5e3: the efficiency index
  I = eta / ||grad(u - T_h)|| is in [0.5, 10] for every solve with at least 1000 unknowns.
The heavy rows (rates B and B2, efficiency I, integration check C0, scikit-fem X3) are defined only
when OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1.
"""
from adaptive2d_cases import run


def test_lshape_p1_efficiency_index_small():
    rows = []
    run("L", node_count_limit=5_000, record=rows)
    indices = [r["eta"] / r["error"] for r in rows if r["N"] >= 1000]
    assert len(indices) >= 2
    assert all(0.5 <= i <= 10.0 for i in indices), indices
