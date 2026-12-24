# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive_elasticity3d: patches, invariances, the re-entrant edge, determinism and refusals.

Registered before any result (docs/packages/galerkin/adaptive_elasticity3d.md): A patch (relative estimate
<= 1e-10, displacement <= 1e-12), V invariances (indicators to 1e-10), D determinism; for the edge problem to 2e5
nodes (OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1) the adaptive slope <= -0.30 against the nodes, the uniform slope in
[-0.22, -0.14], the estimate over the true error in [0.5, 20] for N >= 1000 and max/min <= 2 in the fit window.
"""
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import adaptive_elasticity3d_cases as cases
from galerkin.adaptive import STOP_REASONS
from galerkin.adaptive3d import MeshNotKuhnError
from galerkin.adaptive_elasticity3d import _estimate, solve_elasticity_adaptive_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh

HEAVY = os.environ.get("OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY") == "1"


def two_layers():
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 3, 3)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh.region_names = ["a", "b"]
    return mesh


def test_a_uniform_strain_patch():
    H = np.array([[1e-3, 4e-4, -3e-4], [-2e-4, 7e-4, 1e-4], [5e-4, 2e-4, -6e-4]])
    result = solve_elasticity_adaptive_3d(
        box_mesh(1.0, 2.0, 1.0, 3, 6, 3), youngs_modulus=2e11, poisson_ratio=0.3, iteration_limit=1,
        prescribed_displacement={(f"{axis}{end}", c): (lambda p, c=c: p @ H[c])
                                 for axis in "xyz" for end in (0, 1) for c in range(3)})
    exact = result.mesh.nodes @ H.T
    assert result.relative_error_estimate <= 1e-10
    assert np.max(np.abs(result.displacement - exact)) <= 1e-12*np.max(np.abs(exact))


def test_a_two_layer_patch():
    S, E1, E2 = 3e6, 2e11, 7e10
    result = solve_elasticity_adaptive_3d(
        two_layers(), youngs_modulus={"a": E1, "b": E2}, poisson_ratio=0.0, iteration_limit=1,
        prescribed_displacement={("x0", c): 0.0 for c in range(3)}, traction={"x1": (S, 0.0, 0.0)})
    x = result.mesh.nodes[:, 0]
    ux = np.where(x <= 0.5, S*x/E1, S*0.5/E1 + S*(x - 0.5)/E2)
    assert result.relative_error_estimate <= 1e-10
    assert np.max(np.abs(result.displacement - np.column_stack([ux, 0*x, 0*x]))) <= 1e-12*np.max(ux)


def _indicators(mesh, turn=np.eye(3), scale=1.0):
    """eta_K^2 of a loaded two-material cube turned by ``turn`` (solve and estimator; no Kuhn mesh needed)."""
    moved = Mesh3D(mesh.nodes @ turn.T, mesh.tets, mesh.boundary, regions=mesh.regions, region_names=mesh.region_names,
                   tagged_faces=mesh.tagged_faces)
    young = {"a": scale, "b": 50*scale}
    held = {(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces["x0"]) for c in range(3)}
    traction = {"x1": tuple(scale*turn @ [0.3, -0.2, 0.1]), "y1": lambda p, n: -0.4*scale*(1 + (p @ turn)[:, :1])*n}
    body = tuple(scale*turn @ [1.0, -0.5, 0.25])
    solved = solve_elasticity_3d(moved, youngs_modulus=young, poisson_ratio=0.3, prescribed_displacement=held,
                                 traction=traction, body_force_density=body)
    modulus = np.where(mesh.regions == 0, scale, 50*scale)
    return sum(_estimate(moved, solved.stress, modulus, np.asarray(0.3), {("x0", c): 0 for c in range(3)}, traction,
                         body))


def test_v_scaling_and_rotation():
    mesh = two_layers()
    a, b = np.deg2rad(30.0), np.deg2rad(50.0)
    turn = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]]) @ \
        np.array([[1, 0, 0], [0, np.cos(b), -np.sin(b)], [0, np.sin(b), np.cos(b)]])
    base = _indicators(mesh)
    assert np.max(np.abs(_indicators(mesh, scale=1e9)/1e9 - base)) <= 1e-10*np.max(base)
    assert np.max(np.abs(_indicators(mesh, turn=turn) - base)) <= 1e-10*np.max(base)


def _digest(limit):
    kept, h = [], hashlib.sha256()
    rows = cases.run(limit, keep=kept)
    assert len(rows) >= 5
    for r in kept:
        for array in (r.mesh.nodes, r.mesh.tets, r.displacement, r.error_indicator_share):
            array = np.ascontiguousarray(array)
            h.update(array.dtype.str.encode() + repr(array.shape).encode() + array.tobytes())
    return h.hexdigest()


def test_d_determinism_in_process_and_subprocess():
    here = Path(__file__).resolve().parent
    code = (f"import sys; sys.path[:0] = {[str(here), str(here.parent / '_support')]!r}\n"
            "import test_adaptive_elasticity3d as t; print(t._digest(1500))")
    child = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert _digest(1500) == _digest(1500) == child.stdout.strip().splitlines()[-1]


def test_short_edge_run():
    seen = []
    result = solve_elasticity_adaptive_3d(cases.edge_mesh(), relative_tolerance=1e-6, node_count_limit=1500,
                                          on_iteration=seen.append, **cases.data())
    assert result.reason == STOP_REASONS[1] and seen[-1] is result and len(seen) >= 4
    errors = [cases.energy_error(r) for r in seen]
    assert errors[-1] < 0.6*errors[0]
    assert result.history[-1].degree_of_freedom_count == 3*len(result.mesh.nodes) == result.displacement.size
    # the smallest tetrahedra are at the edge x = y = 0
    small = np.argsort(cases.volumes(result))[:10]
    centre = result.mesh.nodes[result.mesh.tets[small]].mean(axis=1)
    assert np.max(np.hypot(centre[:, 0], centre[:, 1])) <= 0.25


def test_refusals():
    good = cases.data()
    mesh = cases.edge_mesh()
    held = good["prescribed_displacement"]
    for change, error, match in (
            ({"prescribed_displacement": {(0, 0): 0.0}}, ValueError, "exterior face tag, component"),
            ({"prescribed_displacement": {("outer", 3): 0.0}}, ValueError, "exterior face tag, component"),
            ({"prescribed_displacement": {("nowhere", 0): 0.0}}, ValueError, "nowhere"),
            ({"prescribed_displacement": {**held, ("ends", 2): 1.0}}, ValueError, "second, different"),
            ({"traction": {"nowhere": (0.0, 1.0, 0.0)}}, ValueError, "nowhere"),
            ({"youngs_modulus": "steel"}, TypeError, "youngs_modulus"),
            ({"preconditioner": "ilu"}, ValueError, "preconditioner"),
            ({"marking_fraction": 0.0}, ValueError, "marking_fraction")):
        with pytest.raises(error, match=match):
            solve_elasticity_adaptive_3d(mesh, **{**good, **change})
    turned = Mesh3D(mesh.nodes @ np.array([[0.8, -0.6, 0], [0.6, 0.8, 0], [0, 0, 1]]).T, mesh.tets,
                    tagged_faces=mesh.tagged_faces)
    with pytest.raises(MeshNotKuhnError):
        solve_elasticity_adaptive_3d(turned, **good)
    with pytest.raises(ValueError, match="Mesh3D"):
        solve_elasticity_adaptive_3d(None, **good)


if HEAVY:                                                # the registered long run
    def test_b_edge_rates_and_index(record_property):
        adaptive, uniform = cases.run(200_000, preconditioner="amg"), cases.run(200_000, uniform=True, preconditioner="amg")
        slopes = {name: cases.fit_slope([r["N"] for r in cases.window(rows)], [r["error"] for r in cases.window(rows)])
                  for name, rows in (("adaptive", adaptive), ("uniform", uniform))}
        record_property("summary", slopes)
        record_property("rows", {"adaptive": adaptive, "uniform": uniform})
        assert slopes["adaptive"] <= -0.30 and -0.22 <= slopes["uniform"] <= -0.14, slopes
        for rows in (adaptive, uniform):
            assert all(0.5 <= r["index"] <= 20 for r in rows if r["N"] >= 1000)
            index = [r["index"] for r in cases.window(rows)]
            assert max(index) <= 2*min(index), index
