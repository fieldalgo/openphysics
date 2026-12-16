# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.topology_optimization against stored scikit-fem 12.0.2 values (registered criterion T6, met).

The record ``topology_optimization_fixed_density.json`` holds scikit-fem's compliance and element sensitivities
dC/drho_e for a fixed density field rho_e = 0.5 + 0.4 sin(2 pi x_c/3) cos(pi y_c) on the half MBB beam
(rectangle_mesh(3, 1, 60, 20), plane stress, E_0 = 200e9 Pa, nu = 0.3, SIMP p = 3, E_min = 1e-9 E_0), computed
with scikit-fem's own P1 assembly and element energies before the galerkin engine existed. T6: compliance within
1e-10 and sensitivities within 1e-9 of the largest (measured 5.1e-12 and 1.6e-11). The record's heat part
belongs to the second stage and is not compared here yet.
"""
from pathlib import Path

import numpy as np

import crosscheck
from reference_loader import load_reference
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.topology_optimization import evaluate_compliance

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def test_t6_elastic_compliance_and_sensitivities_against_stored_skfem():
    ref = load_reference(HERE / "topology_optimization_fixed_density.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_topology_optimization.py"]
    m = rectangle_mesh(3.0, 1.0, 60, 20)
    x, y = m.nodes[:, 0], m.nodes[:, 1]
    top = m.boundary_edges["top"]
    edges = dict(m.boundary_edges)
    edges["load"] = top[(x[top[:, 0]] <= 0.1 + 1e-12) & (x[top[:, 1]] <= 0.1 + 1e-12)]
    mesh = Mesh(m.nodes, m.triangles, m.boundary, edges)
    bc = {(int(n), 0): 0.0 for n in np.flatnonzero(np.abs(x) <= 1e-12)}
    bc[(int(np.flatnonzero((np.abs(x - 3.0) <= 1e-12) & (np.abs(y) <= 1e-12))[0]), 1)] = 0.0
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    rho = 0.5 + 0.4*np.sin(2*np.pi*c[:, 0]/3.0)*np.cos(np.pi*c[:, 1])
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        ev = evaluate_compliance(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="stress",
                                 prescribed_displacement=bc, traction={"load": (0.0, -1e6)}, design_density=rho,
                                 filter_radius=1e-6, penalization_exponent=3.0, minimum_stiffness_ratio=1e-9)
    assert np.array_equal(ev.filtered_density, rho)
    compliance = float(np.asarray(ref.arrays["elastic_compliance_per_depth"])[0])
    sens = np.asarray(ref.arrays["elastic_sensitivity_per_depth"])
    dc = abs(ev.compliance_per_depth/compliance - 1)
    ds = np.max(np.abs(ev.compliance_sensitivity_per_depth - sens))/np.max(np.abs(sens))
    assert dc <= 1e-10, dc
    assert ds <= 1e-9, ds
    out = crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.topology_optimization.evaluate_compliance (unfiltered design)",
        discretization=dict(kind="P1 triangles, rectangle_mesh(3, 1, 60, 20)"),
        tool="scikit-fem", tool_discretization=ref.record["references"][0]["discretization"],
        matched=ref.record["matched"], not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable("compliance", "1", "relative difference", dc, gate=1e-10),
                     crosscheck.observable("element sensitivity", "1", "largest difference over max |value|", ds,
                                           gate=1e-9)],
        analytical_acceptance="tests/galerkin/test_topology_optimization.py",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
