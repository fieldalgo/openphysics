# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive_elasticity: patches, invariances, contrast, short convergence, determinism and refusals.

Criteria registered before any result (docs/packages/galerkin/adaptive_elasticity.md): A patch (relative estimate
<= 1e-10, displacement <= 1e-12), M contrast (the index at contrast 1e2, 1e4, 1e6 within a factor 2 of contrast
1), V invariances (indicators unchanged to 1e-10), D determinism. The rates (B), index (I) and stress
concentration (S) at the registered sizes are in test_adaptive_elasticity_rates.py.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import adaptive_elasticity_cases as cases
import adaptive_elasticity_exact as exact
from galerkin.adaptive import STOP_REASONS
from galerkin.adaptive_elasticity import solve_elasticity_adaptive
from galerkin.mesh import Mesh

PLANES = ("strain", "stress")


def fixed(mesh):
    return lambda size_fn: mesh


def indicators(result):
    """eta_K^2 of each triangle."""
    return result.error_indicator_share*(result.relative_error_estimate*cases.energy_norm(result))**2


def test_closed_forms_check_themselves():
    assert max(max(row) for row in exact.self_check().values()) <= 1e-7


@pytest.mark.parametrize("plane", PLANES)
def test_a_uniform_strain_patch(plane):
    H = np.array([[1e-3, 4e-4], [-2e-4, 7e-4]])
    result = solve_elasticity_adaptive(
        cases.mesher_for("L"), youngs_modulus=2e11, poisson_ratio=0.3, plane=plane, iteration_limit=1,
        prescribed_displacement={(tag, c): (lambda p, c=c: p @ H[c]) for tag in ("outer", "corner") for c in (0, 1)})
    exact_u = result.mesh.nodes @ H.T
    assert result.relative_error_estimate <= 1e-10
    assert np.max(np.abs(result.displacement - exact_u)) <= 1e-12*np.max(np.abs(exact_u))


@pytest.mark.parametrize("plane", PLANES)
def test_a_two_layer_patch(plane):
    # sigma_xx = S through both layers with nu = 0: u_x = S x/E1, then S (1/2)/E1 + S (x - 1/2)/E2.
    S, E1, E2 = 3e6, 2e11, 7e10
    result = solve_elasticity_adaptive(
        cases.mesher_for("J"), youngs_modulus={"left": E1, "right": E2}, poisson_ratio=0.0, plane=plane,
        iteration_limit=1, prescribed_displacement={("clamped", 0): 0.0, ("clamped", 1): 0.0},
        traction={"loaded": lambda p, n: np.column_stack([S*n[:, 0], 0*n[:, 0]])})
    x = result.mesh.nodes[:, 0]
    ux = np.where(x <= 0.5, S*x/E1, S*0.5/E1 + S*(x - 0.5)/E2)
    assert result.relative_error_estimate <= 1e-10
    assert np.max(np.abs(result.displacement - np.column_stack([ux, 0*x]))) <= 1e-12*np.max(ux)
    assert np.allclose(result.stress, [[S, 0.0, 0.0]], atol=1e-9*S)


def test_m_index_does_not_depend_on_the_stiffness_contrast(record_property):
    index = {}
    for contrast in (1.0, 1e2, 1e4, 1e6):
        index[contrast] = [row["index"] for row in cases.run("J", 1000, contrast=contrast, uniform=True)]
    record_property("index", index)
    for contrast, values in index.items():
        ratio = np.array(values)/np.array(index[1.0])
        assert np.all((ratio >= 0.5) & (ratio <= 2.0)), (contrast, ratio)


def _solve_j(mesh, turn=np.eye(2), scale=1.0, plane="strain", nu=0.3, young=None):
    field = exact.StiffnessJump(50.0, 0.3, "strain")
    back = lambda p: p @ turn                                                                # noqa: E731
    moved = Mesh(mesh.nodes @ turn.T, mesh.triangles, mesh.boundary, mesh.boundary_edges, regions=mesh.regions,
                 region_names=mesh.region_names)
    young = {"left": 1.0, "right": 50.0} if young is None else young
    return solve_elasticity_adaptive(
        fixed(moved), youngs_modulus={k: scale*v for k, v in young.items()}, poisson_ratio=nu, plane=plane,
        iteration_limit=1, body_force_density=lambda p: scale*field.body(back(p)) @ turn.T,
        prescribed_displacement={("clamped", c): (lambda p, c=c: (field.u(back(p)) @ turn.T)[:, c]) for c in (0, 1)},
        traction={"loaded": lambda p, n: scale*exact.traction(field, back(p), back(n)) @ turn.T})


def test_v_scaling_rotation_and_plane_equivalence():
    from galerkin.interop import from_mesher
    mesh = from_mesher(cases.mesher_for("J")(None))
    base = _solve_j(mesh)
    a = np.deg2rad(30.0)
    turn = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    same = {"scaled": (_solve_j(mesh, scale=1e9), 1e9), "turned": (_solve_j(mesh, turn=turn), 1.0),
            "plane stress": (_solve_j(mesh, plane="stress", nu=0.3/0.7,
                                      young={"left": 1/(1 - 0.09), "right": 50/(1 - 0.09)}), 1.0)}
    for name, (other, unit) in same.items():
        assert np.max(np.abs(indicators(other)/unit - indicators(base))) <= 1e-10*np.max(indicators(base)), name
        assert abs(other.relative_error_estimate/base.relative_error_estimate - 1) <= 1e-10, name


def _digest(results):
    h = hashlib.sha256()
    for r in results:
        for array in (r.mesh.nodes, r.mesh.triangles, r.displacement, r.error_indicator_share):
            array = np.ascontiguousarray(array)
            h.update(array.dtype.str.encode() + repr(array.shape).encode() + array.tobytes())
    return h.hexdigest()


def _corner_digest():
    kept = []
    rows = cases.run("L", 10_000, keep=kept)
    assert len(rows) >= 5
    return _digest(kept)


def test_d_determinism_in_process_and_subprocess():
    here = Path(__file__).resolve().parent
    code = (f"import sys; sys.path[:0] = {[str(here), str(here.parent / '_support')]!r}\n"
            "import test_adaptive_elasticity as t; print(t._corner_digest())")
    child = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert _corner_digest() == _corner_digest() == child.stdout.strip().splitlines()[-1]


def test_short_corner_run_and_history():
    seen = []
    field = cases.field_of("L")
    result = solve_elasticity_adaptive(cases.mesher_for("L"), relative_tolerance=0.35, on_iteration=seen.append,
                                       **cases.data_for("L", field))
    assert result.reason == STOP_REASONS[0] and result.relative_error_estimate <= 0.35
    assert seen[-1] is result and [r.reason for r in seen[:-1]] == [None]*(len(seen) - 1) and len(seen) >= 3
    assert result.history[-1].degree_of_freedom_count == 2*len(result.mesh.nodes) == result.displacement.size
    assert result.history[-1].marked_element_count == 0 and np.isclose(result.error_indicator_share.sum(), 1.0)
    # the smallest triangle is near the corner (the first mesh has size 0.25)
    p = result.mesh.nodes[np.asarray(result.mesh.triangles)]
    size = np.max(np.linalg.norm(p - p[:, [1, 2, 0]], axis=2), axis=1)
    assert np.linalg.norm(p[np.argmin(size)].mean(axis=0)) <= 0.1
    capped = solve_elasticity_adaptive(cases.mesher_for("L"), relative_tolerance=1e-6, iteration_limit=2,
                                       **cases.data_for("L", field))
    assert capped.reason == STOP_REASONS[2] and len(capped.history) == 2


def test_refusals():
    field = cases.field_of("R")
    good = cases.data_for("R", field)
    mesher = cases.mesher_for("R")
    for change, error, match in (
            ({"prescribed_displacement": {(0, 0): 0.0}}, ValueError, "boundary edge tag, component"),
            ({"prescribed_displacement": {("left", 2): 0.0}}, ValueError, "boundary edge tag, component"),
            ({"prescribed_displacement": {("nowhere", 0): 0.0}}, ValueError, "nowhere"),
            ({"prescribed_displacement": {}}, ValueError, "prescribed_displacement"),
            ({"traction": {"nowhere": (0.0, 1.0)}}, ValueError, "nowhere"),
            ({"youngs_modulus": "steel"}, TypeError, "youngs_modulus"),
            ({"poisson_ratio": 0.5}, ValueError, "poisson_ratio"),
            ({"plane": "axisymmetric"}, ValueError, "plane"),
            ({"marking_fraction": 1.5}, ValueError, "marking_fraction"),
            ({"relative_tolerance": 0.0}, ValueError, "relative_tolerance"),
            ({"on_iteration": 3}, ValueError, "on_iteration")):
        with pytest.raises(error, match=match):
            solve_elasticity_adaptive(mesher, **{**good, **change})
    with pytest.raises(ValueError, match="mesher must be"):
        solve_elasticity_adaptive(None, **good)
    with pytest.raises(TypeError):
        solve_elasticity_adaptive(mesher, element_order=2, **good)
