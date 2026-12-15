# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive3d against stored scikit-fem 12.0.2 values on the Fichera domain.

The record ``adaptive3d_fichera.json`` (generated blind, before any galerkin value, in its own environment)
holds, for Q = 1 and T = 0 on (-1,1)^3 minus [0,1]^3: the uniform Kuhn meshes with cells 0.5 and 0.25 built
from the registered rule, scikit-fem's P1 solution (SuperLU) and its residual-estimator parts there; and
scikit-fem's own adaptive sequence (longest-edge bisection, Doerfler theta 0.5) with J* extrapolated by
J_h = J* - C N^(-2/3) over its last 5 solves. Pre-registered criteria:
- the stored meshes are galerkin.adaptive3d.kuhn_mesh's (same tetrahedra as vertex-coordinate sets, bitwise);
- X1: galerkin's P1 solve on them gives max |T_h - u_skfem| <= 1e-8 max |u_skfem|;
- X2: with u_skfem, galerkin's per-element h_K^2 ||Q||_K^2 / k and per-interior-face ||[[grad u . n]]||_F^2
  equal scikit-fem's to 1e-10 of the largest value.
X3 (the heavy row, OPENPHYSICS_GALERKIN_ADAPTIVE3D_HEAVY=1): galerkin's adaptive sequence on the same problem,
||e||^2 = J* - J_h on the solves where J* - J_h >= 20 times the stored uncertainty of J*: slope of log ||e||
against log N over N >= N_end / 30 (at least 4 solves) <= -0.30 and eta / ||e|| in [0.5, 20]. Measured -0.335 and
5.88-6.69 (15 of 20 solves usable): met. Reported: scikit-fem's own sequence built the same meshes as galerkin's
(its longest-edge bisection chose the same edges on these Kuhn meshes), so J_h agrees to about 1e-12.
"""
import os
from pathlib import Path

import numpy as np
import pytest

import crosscheck
from reference_loader import load_reference
from adaptive3d_cases import fit_slope, initial_mesh, run, window
from galerkin import adaptive3d
from galerkin.adaptive3d import solve_steady_heat_adaptive_3d

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
HEAVY = os.environ.get("OPENPHYSICS_GALERKIN_ADAPTIVE3D_HEAVY") == "1"
CELLS = {"h2": 0.5, "h4": 0.25}


def record():
    return load_reference(HERE / "adaptive3d_fichera.json")


def _tetset(nodes, tets):
    return sorted(tuple(sorted(map(tuple, nodes[t]))) for t in tets)


def _face_keys(faces):
    f = np.sort(np.asarray(faces, dtype=np.int64), axis=1)
    return [tuple(r) for r in f]


def test_x1_x2_stored_skfem_fichera():
    ref = record()
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_adaptive3d.py"]
    stopwatch = crosscheck.Stopwatch()
    worst = {"x1": 0.0, "element": 0.0, "face": 0.0}
    for tag, cell in CELLS.items():
        nodes = np.asarray(ref.arrays[f"{tag}_p"])
        tets = np.asarray(ref.arrays[f"{tag}_t"]).astype(np.int64)
        mesh = initial_mesh("F", cell)
        assert _tetset(mesh.nodes, mesh.tets) == _tetset(nodes, tets), tag
        u_skfem = np.asarray(ref.arrays[f"{tag}_u"])
        # galerkin's nodes in the stored order: map by coordinates (both sets are equal, checked above)
        order = {tuple(x): i for i, x in enumerate(mesh.nodes)}
        to_ours = np.array([order[tuple(x)] for x in nodes])
        with stopwatch("openphysics"):
            result = solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=1.0,
                                                   prescribed_temperature={"outer": 0.0}, heat_source_density=1.0,
                                                   iteration_limit=1)
        x1 = np.max(np.abs(result.temperature[to_ours] - u_skfem)) / np.max(np.abs(u_skfem))
        # X2 on galerkin's mesh with u_skfem moved to galerkin's node order
        u = np.empty(len(nodes))
        u[to_ours] = u_skfem
        grads, volume = adaptive3d._gradients(mesh.nodes, mesh.tets)
        k = np.ones(len(mesh.tets))
        element, _, jump2, faces, _, _ = adaptive3d._estimate(mesh, k, u, grads, volume, volume, ["outer"])
        stored_element = np.asarray(ref.arrays[f"{tag}_element_term"])
        ours_by_tet = {tuple(sorted(map(tuple, mesh.nodes[t]))): e for t, e in zip(mesh.tets, element)}
        theirs = np.array([ours_by_tet[tuple(sorted(map(tuple, nodes[t])))] for t in tets])
        de = np.max(np.abs(theirs - stored_element)) / np.max(stored_element)
        stored_faces = np.asarray(ref.arrays[f"{tag}_faces"]).astype(np.int64)
        stored_jump = np.asarray(ref.arrays[f"{tag}_face_jump2"])
        ours_by_face = dict(zip(_face_keys(faces), jump2))
        mapped = np.sort(to_ours[stored_faces], axis=1)
        ours = np.array([ours_by_face[tuple(r)] for r in mapped])
        df = np.max(np.abs(ours - stored_jump)) / np.max(stored_jump)
        assert x1 <= 1e-8, (tag, x1)
        assert de <= 1e-10, (tag, de)
        assert df <= 1e-10, (tag, df)
        worst = {"x1": max(worst["x1"], x1), "element": max(worst["element"], de), "face": max(worst["face"], df)}
    out = crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.adaptive3d.solve_steady_heat_adaptive_3d (one solve per stored mesh) and its estimator",
        discretization=dict(kind="P1 on the stored uniform Kuhn meshes", cells=list(CELLS.values())),
        tool="scikit-fem", tool_discretization=ref.record["references"][0]["discretization"],
        matched=ref.record["matched"], not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable("temperature", "1", "largest difference over max |u|", worst["x1"], gate=1e-8),
                     crosscheck.observable("element term", "1", "largest difference over max", worst["element"],
                                           gate=1e-10),
                     crosscheck.observable("face jump integral", "1", "largest difference over max", worst["face"],
                                           gate=1e-10)],
        analytical_acceptance="tests/galerkin/test_adaptive3d.py and test_adaptive3d_rates.py",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)


if HEAVY:
    def test_x3_adaptive_fichera_against_stored_j_star_heavy(record_property):
        ref = record()
        j_star = float(np.asarray(ref.arrays["J_star"])[0])
        unc = float(np.asarray(ref.arrays["J_star_uncertainty"])[0])
        rows = []
        run("F", record=rows)
        usable = [dict(r, error=np.sqrt(j_star - r["J"])) for r in rows if j_star - r["J"] >= 20 * unc]
        record_property("adaptive3d_x3", f"usable {len(usable)} of {len(rows)}")
        fit = window(usable) if usable else []
        if len(fit) < 4:
            pytest.fail(f"X3 not decidable: {len(fit)} usable solves in the window (registered: at least 4)")
        assert fit_slope([r["N"] for r in fit], [r["error"] for r in fit]) <= -0.30
        assert all(0.5 <= r["eta"] / r["error"] <= 20.0 for r in usable)
