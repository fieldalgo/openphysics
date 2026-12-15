# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive against stored scikit-fem 12.0.2 values of its ex22 example (adaptive P1 Poisson).

The record ``adaptive2d_ex22.json`` holds scikit-fem's own adaptive sequence on its L-shaped domain
(Q = 1, T = 0 on the boundary, max marking, red refinement): the meshes, solutions and both parts of the
residual estimator of its first six iterations, and J* (the limit of the integral of T_h) extrapolated
from a run to about 2e5 unknowns. Generated blind, before any galerkin value. Pre-registered criteria:
- X1: galerkin's P1 solve on each stored mesh gives max |T_h - u_skfem| <= 1e-10 max |u_skfem|;
- X2: on the same meshes with u_skfem, the edge part of galerkin's eta_K^2 equals scikit-fem's eta_E and
  the element part times 2|K| / h_K^2 equals scikit-fem's eta_K (scikit-fem's h is sqrt(2|K|), galerkin's
  the longest edge), each with max |difference| <= 1e-10 max value.
- X3 (heavy, OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1): galerkin's own adaptive P1 sequence on the same problem
  (meshine remeshing, node_count_limit 1e5): ||e||^2 = J* - J_h by Galerkin orthogonality. On the solves with
  J* - J_h >= 20 times the stored uncertainty of J*, the slope of log ||e|| against log N over N >= N_end / 30 is
  <= -0.45 and eta / ||e|| is in [0.5, 10]. Measured -0.508 and 4.87-5.30 (10 solves): met.
"""
import os

import numpy as np

import crosscheck
from reference_loader import load_reference
from galerkin import adaptive
from galerkin.adaptive import solve_steady_heat_adaptive
from galerkin.mesh import Mesh
from pathlib import Path

HEAVY = os.environ.get("OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY") == "1"

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
ITERATIONS = 6


def record():
    return load_reference(HERE / "adaptive2d_ex22.json")


def mesh_of(ref, i):
    nodes = np.asarray(ref.arrays[f"it{i}_p"])
    triangles = np.asarray(ref.arrays[f"it{i}_t"]).astype(int)
    pairs = np.sort(np.vstack([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(pairs, axis=0, return_counts=True)
    outer = unique[counts == 1]
    return Mesh(nodes, triangles, {"outer": np.unique(outer)}, {"outer": outer})


def estimator_parts(mesh, temperature):
    space = adaptive._Space(mesh, 1)
    k = np.ones(len(mesh.triangles))
    q_values = np.ones((len(mesh.triangles), 36))
    _, _, prescribed_edges = adaptive._prescribed_dofs(space, {"outer": 0.0})
    element, edge, _, _ = adaptive._estimate(space, k, temperature, q_values, prescribed_edges)
    return element * 2.0 * space.area / space.diameter ** 2, edge


def test_x1_x2_stored_skfem_ex22():
    ref = record()
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_adaptive2d.py"]
    stopwatch = crosscheck.Stopwatch()
    x1 = x2k = x2e = 0.0
    for i in range(ITERATIONS):
        mesh = mesh_of(ref, i)
        u = np.asarray(ref.arrays[f"it{i}_u"])
        with stopwatch("openphysics"):
            result = solve_steady_heat_adaptive(lambda size_fn: mesh, thermal_conductivity=1.0,
                                                prescribed_temperature={"outer": 0.0}, heat_source_density=1.0,
                                                iteration_limit=1)
            interior, edge = estimator_parts(mesh, u)
        d1 = np.max(np.abs(result.temperature - u)) / np.max(np.abs(u))
        eta_k, eta_e = np.asarray(ref.arrays[f"it{i}_eta_K"]), np.asarray(ref.arrays[f"it{i}_eta_E"])
        dk = np.max(np.abs(interior - eta_k)) / np.max(eta_k)
        de = np.max(np.abs(edge - eta_e)) / np.max(eta_e)
        assert d1 <= 1e-10, (i, d1)
        assert dk <= 1e-10, (i, dk)
        assert de <= 1e-10, (i, de)
        x1, x2k, x2e = max(x1, d1), max(x2k, dk), max(x2e, de)
    out = crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.adaptive.solve_steady_heat_adaptive (one solve on each stored mesh) and its estimator",
        discretization=dict(kind="P1 on the six stored scikit-fem meshes", iterations=ITERATIONS),
        tool="scikit-fem", tool_discretization=ref.record["references"][0]["discretization"],
        matched=ref.record["matched"], not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable("temperature", "1", "largest difference over max |u|", x1, gate=1e-10),
                     crosscheck.observable("element part of eta^2", "1", "largest difference over max value", x2k,
                                           gate=1e-10),
                     crosscheck.observable("edge part of eta^2", "1", "largest difference over max value", x2e,
                                           gate=1e-10)],
        analytical_acceptance="tests/galerkin/test_adaptive2d.py and test_adaptive2d_rates.py",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)


if HEAVY:
    def test_x3_adaptive_sequence_against_stored_j_star_heavy():
        from adaptive2d_cases import fit_slope, run
        ref = record()
        j_star = float(np.asarray(ref.arrays["J_star"])[0])
        uncertainty = float(np.asarray(ref.arrays["J_star_uncertainty"])[0])
        rows = []
        run("S", record=rows)
        usable = []
        for row in rows:
            r = row["result"]
            p = r.mesh.nodes[r.mesh.triangles]
            area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                                - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
            gap = j_star - float(np.sum(area * r.temperature[r.mesh.triangles].mean(axis=1)))
            if gap >= 20 * uncertainty:
                grad = np.einsum("ma,mad->md", r.temperature[r.mesh.triangles], _gradients(p))
                eta = r.relative_error_estimate * float(np.sqrt(np.sum(area * np.sum(grad ** 2, axis=1))))
                usable.append((row["N"], np.sqrt(gap), eta))
        fit = [u for u in usable if u[0] >= usable[-1][0] / 30]
        assert len(fit) >= 4
        assert fit_slope([u[0] for u in fit], [u[1] for u in fit]) <= -0.45
        assert all(0.5 <= u[2] / u[1] <= 10.0 for u in usable)


def _gradients(p):
    """Constant gradients of the P1 barycentric functions of triangles p (M, 3, 2): (M, 3, 2)."""
    area2 = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    b = np.stack([p[:, 1, 1] - p[:, 2, 1], p[:, 2, 1] - p[:, 0, 1], p[:, 0, 1] - p[:, 1, 1]], axis=1)
    c = np.stack([p[:, 2, 0] - p[:, 1, 0], p[:, 0, 0] - p[:, 2, 0], p[:, 1, 0] - p[:, 0, 0]], axis=1)
    return np.stack([b, c], axis=-1) / area2[:, None, None]
