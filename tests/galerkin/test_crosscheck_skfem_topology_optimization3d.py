# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.topology_optimization3d against stored scikit-fem 12.0.2 values (registered criterion Q4).

The record ``topology_optimization3d_fixed_density.json`` holds scikit-fem's compliance and element
sensitivities dC/drho_e for a fixed density field rho_e = 0.5 + 0.3 sin(2 pi x/3) cos(pi y) cos(2 pi z) on a
3 m x 1 m x 0.5 m cantilever (Kuhn box of 24 x 8 x 4 cubes, E_0 = 200e9 Pa, nu = 0.3, SIMP p = 3,
E_min = 1e-9 E_0, clamped on x = 0, traction (0, -1e6, 0) Pa on x = 3), from scikit-fem's own P1-tetrahedron
assembly, facet load and element energies. Q4: compliance within 1e-10 and sensitivities within 1e-9 of the
largest. The generator was written after the engine (registered: before) but imports nothing from it.
"""
import hashlib
from pathlib import Path

import numpy as np

import crosscheck
from reference_loader import load_reference
from galerkin.mesh3d import box_mesh
from galerkin.topology_optimization3d import evaluate_compliance_3d

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def test_q4_compliance_and_sensitivities_against_stored_skfem():
    ref = load_reference(HERE / "topology_optimization3d_fixed_density.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_topology_optimization3d.py"]
    mesh = box_mesh(3.0, 1.0, 0.5, 24, 8, 4)
    assert ref.record["inputs"]["mesh"]["tetrahedra"] == mesh.tets.shape[0]
    # the record's mesh hash: per tetrahedron its 4 vertices sorted, rows sorted, float64 C-order bytes
    rows = sorted(tuple(np.array(sorted(map(tuple, mesh.nodes[t]))).ravel()) for t in mesh.tets)
    digest = hashlib.sha256(np.ascontiguousarray(rows, dtype=np.float64).tobytes()).hexdigest()
    assert digest == ref.record["inputs"]["mesh"]["canonical_hash"]
    c = mesh.nodes[mesh.tets].mean(axis=1)
    rho = 0.5 + 0.3*np.sin(2*np.pi*c[:, 0]/3.0)*np.cos(np.pi*c[:, 1])*np.cos(2*np.pi*c[:, 2])
    bc = {(int(n), k): 0.0 for n in mesh.boundary["x0"] for k in range(3)}
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        ev = evaluate_compliance_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=bc,
                                    traction={"x1": (0.0, -1e6, 0.0)}, design_density=rho, filter_radius=1e-6,
                                    penalization_exponent=3.0, minimum_stiffness_ratio=1e-9)
    assert np.array_equal(ev.filtered_density, rho)
    compliance = float(np.asarray(ref.arrays["compliance"])[0])
    sens = np.asarray(ref.arrays["compliance_sensitivity"])
    dc = abs(ev.compliance/compliance - 1)
    ds = np.max(np.abs(ev.compliance_sensitivity - sens))/np.max(np.abs(sens))
    assert dc <= 1e-10, dc
    assert ds <= 1e-9, ds
    out = crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.topology_optimization3d.evaluate_compliance_3d (unfiltered design)",
        discretization=dict(kind="P1 tetrahedra, box_mesh(3, 1, 0.5, 24, 8, 4)"),
        tool="scikit-fem", tool_discretization=ref.record["references"][0]["discretization"],
        matched=ref.record["matched"], not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable("compliance", "1", "relative difference", dc, gate=1e-10),
                     crosscheck.observable("element sensitivity", "1", "largest difference over max |value|", ds,
                                           gate=1e-9)],
        analytical_acceptance="tests/galerkin/test_topology_optimization3d.py",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
