# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin's MMA update against stored NLopt 2.11.0 LD_MMA values (registered criteria M1, M2 and M7).

The record ``nlopt_mma_references.json`` holds NLopt's results, from a generator run in its own environment
(NLopt's compiled library is LGPL-2.1-or-later, so it is not installed here):
- M1: Svanberg's cantilever optimum; every design variable of galerkin._mma within 1e-3.
- M2: the convex bar (Q3's setup, 20 x 5 x 5, p = 1): compliance within 1e-3 and the 20-station density
  profile within 2e-2 (max).
- M7: the nonconvex Q6 cantilever (24 x 8 x 4, p = 3): compliance within 3e-2 of NLopt's after 600
  evaluations (informative: the two methods may stop at different local optima).
"""
from pathlib import Path

import numpy as np

import crosscheck
from reference_loader import load_reference
from test_topology_optimization_mma import MMA, bar_run, svanberg
from test_topology_optimization3d import cantilever, volumes
from galerkin.topology_optimization3d import optimize_compliance_3d

HERE = Path(__file__).parent / "reference_values" / "nlopt"


def test_m1_m2_m7_against_stored_nlopt():
    ref = load_reference(HERE / "nlopt_mma_references.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_nlopt_topology_mma.py"]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        x, f, g, _ = svanberg()
        mesh, bar = bar_run(20)
        cmesh, bc = cantilever()
        cant = optimize_compliance_3d(cmesh, prescribed_displacement=bc, **MMA)
    design = float(np.max(np.abs(x - np.asarray(ref.arrays["svanberg_x"]))))
    objective = abs(f - float(np.asarray(ref.arrays["svanberg_objective"])[0]))
    c = mesh.nodes[mesh.tets].mean(axis=1)
    v = volumes(mesh)
    stations = np.clip((c[:, 0]/0.1).astype(int), 0, 19)
    profile = np.bincount(stations, weights=v*bar.filtered_density, minlength=20)/np.bincount(
        stations, weights=v, minlength=20)
    bar_c = abs(bar.compliance[-1]/float(np.asarray(ref.arrays["bar_compliance"])[0]) - 1)
    bar_profile = float(np.max(np.abs(profile - np.asarray(ref.arrays["bar_density_profile"]))))
    cant_c = abs(cant.compliance[-1]/float(np.asarray(ref.arrays["cantilever_compliance"])[0]) - 1)
    print(f"M1 design {design:.2e}, objective {objective:.2e}; M2 compliance {bar_c:.2e}, profile {bar_profile:.2e}; "
          f"M7 compliance {cant_c:.2e}")
    assert design <= 1e-3                                                                   # M1
    assert bar_c <= 1e-3 and bar_profile <= 2e-2                                            # M2
    assert cant_c <= 3e-2                                                                   # M7
    out = crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin._mma.minimize; galerkin.topology_optimization3d.optimize_compliance_3d(method='mma')",
        discretization=dict(kind="P1 tetrahedra, box_mesh 20 x 5 x 5 and 24 x 8 x 4"),
        tool="nlopt", tool_discretization=ref.record["references"][0]["discretization"],
        matched=ref.record["matched"], not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable("Svanberg design", "1", "largest difference", design, gate=1e-3),
                     crosscheck.observable("bar compliance", "1", "relative difference", bar_c, gate=1e-3),
                     crosscheck.observable("bar density profile", "1", "largest difference", bar_profile, gate=2e-2),
                     crosscheck.observable("cantilever compliance", "1", "relative difference", cant_c, gate=3e-2)],
        analytical_acceptance="tests/galerkin/test_topology_optimization_mma.py",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
