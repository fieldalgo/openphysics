# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive3d: patch test, refinement invariants, determinism, Kuhn meshes and refusals.

Pre-registered criteria (before any result; summarized in docs/packages/galerkin/adaptive3d.md):
- A (patch): T = 1 + 2x - 3y + 4z on box_mesh(1,1,1,2,2,2), one solve: eta / ||grad T_h|| <= 1e-10 and the
  largest nodal |T_h - T| <= 1e-12 max|T|.
- Q (invariants, every mesh of the runs here): Mesh3D.validate() reports nothing; no mesh edge has its
  midpoint as a node (no hanging node); the volumes sum to the domain's to 1e-14 relative; each bisection
  halves its parent; every tetrahedron's shape signature (sorted edge lengths over the longest, to 1e-12) is
  one of a single Kuhn tetrahedron's descendants under repeated bisection (computed here independently).
- E (determinism): the Fichera problem, node_count_limit 3e4: two runs in this process and one in a fresh
  subprocess give the same SHA-256 over every solve's nodes, tetrahedra, temperature and indicator shares.
Registered, not met (not asserted): U, "three bisection sweeps of box_mesh(n) give box_mesh(2n)'s
tetrahedra". They give the same nodes and tetrahedra congruent to box_mesh(2n)'s, arranged as the reflected
Kuhn triangulation, not box_mesh's (the expectation of the registration was wrong, not the refinement).
"""
import dataclasses
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import api_scan
from adaptive3d_cases import initial_mesh, run
from galerkin import adaptive3d
from galerkin.adaptive import AdaptiveIteration, STOP_REASONS
from galerkin.adaptive3d import (AdaptiveSteadyHeat3DResult, MeshNotKuhnError, kuhn_mesh,
                                 solve_steady_heat_adaptive_3d)
from galerkin.mesh3d import Mesh3D, box_mesh

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def test_a_linear_patch():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    exact = lambda p: 1.0 + 2.0 * p[:, 0] - 3.0 * p[:, 1] + 4.0 * p[:, 2]
    result = solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=1.0,
                                           prescribed_temperature={t: exact for t in mesh.tagged_faces},
                                           iteration_limit=1)
    assert result.relative_error_estimate <= 1e-10
    assert np.max(np.abs(result.temperature - exact(result.mesh.nodes))) <= 1e-12 * np.max(np.abs(exact(mesh.nodes)))
    assert np.allclose(result.heat_flux, [[-2.0, 3.0, -4.0]], atol=1e-12)


def _signature(points):
    lengths = np.sort([np.linalg.norm(points[a] - points[b]) for a, b in EDGES])
    return tuple(np.round(lengths / lengths[-1], 12))


def kuhn_signatures(levels=9):
    """Signatures of a Kuhn tetrahedron and its descendants under Maubach bisection, written out here."""
    start = (np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]]), 3)
    seen, layer = set(), [start]
    for _ in range(levels):
        nxt = []
        for V, d in layer:
            seen.add(_signature(V))
            z = 0.5 * (V[0] + V[d])
            first = V.copy()
            first[d] = z
            second = np.vstack([V[1:d + 1], z, V[d + 1:]])
            tag = 3 if d == 1 else d - 1
            nxt += [(first, tag), (second, tag)]
        layer = nxt[:64]                      # the shapes repeat; a bounded sample of each level is enough
    return seen


KUHN = kuhn_signatures()


def check_invariants(result, domain_volume):
    mesh = result.mesh
    assert mesh.validate() == []
    nodes, tets = mesh.nodes, mesh.tets
    pairs = np.unique(np.sort(np.concatenate([tets[:, [a, b]] for a, b in EDGES]), axis=1), axis=0)
    midpoints = 0.5 * (nodes[pairs[:, 0]] + nodes[pairs[:, 1]])
    node_set = {tuple(x) for x in nodes}
    assert not any(tuple(x) in node_set for x in midpoints), "hanging node"
    volume = mesh.volumes()
    assert abs(volume.sum() - domain_volume) <= 1e-14 * domain_volume
    signatures = {_signature(nodes[t]) for t in tets}
    assert signatures <= KUHN, signatures - KUHN
    return signatures


@pytest.mark.parametrize("name,limit,volume", [("E", 8_000, 3.0), ("P", 8_000, 1.0)])
def test_q_invariants_on_every_mesh(name, limit, volume):
    rows = []
    result, _ = run(name, node_count_limit=limit, record=rows)
    assert result.reason == STOP_REASONS[1] and len(rows) >= 5
    shapes = set()
    for row in rows:
        shapes |= check_invariants(row["result"], volume)
    assert len(shapes) <= len(KUHN)


def test_two_regions_layered_patch_and_source():
    # k = 1 | 4 with T prescribed on x = 0 and 1: piecewise linear, flux continuous. A source per region balances.
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 2, 2)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh.region_names = ["a", "b"]
    exact = lambda p: np.where(p[:, 0] <= 0.5, p[:, 0], 0.5 + (p[:, 0] - 0.5) / 4.0)
    k = {"a": 1.0, "b": 4.0}
    result = solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=k, iteration_limit=1,
                                           prescribed_temperature={"x0": exact, "x1": exact})
    assert result.relative_error_estimate <= 1e-10
    assert np.max(np.abs(result.temperature - exact(result.mesh.nodes))) <= 1e-12
    heated = [solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=k, prescribed_temperature={"x0": 0.0},
                                            heat_source_density=source, iteration_limit=3)
              for source in ({"a": 2.0, "b": 5.0}, lambda p: np.where(p[:, 0] < 0.5, 2.0, 5.0))]
    assert len(heated[0].history) == 3 and heated[0].mesh.regions is not None
    assert np.allclose(heated[0].temperature, heated[1].temperature, rtol=1e-12, atol=0)


def test_q_each_bisection_halves_its_parent():
    state = adaptive3d.KuhnBisection(box_mesh(1.0, 1.0, 1.0, 1, 1, 1))
    tets_before = state.tets.copy()
    p = state.coordinates()
    volume = lambda q, t: np.abs(np.linalg.det(q[t[:, 1:]] - q[t[:, :1]])) / 6.0
    parent = volume(p, tets_before)
    state._bisect(np.array([0]))                       # one bisection, no closure
    p = state.coordinates()
    children = volume(p, state.tets[[0, -1]])
    assert np.allclose(children, parent[0] / 2, rtol=0, atol=1e-16)


def _digest(rows):
    h = hashlib.sha256()
    for row in rows:
        r = row["result"]
        for a in (r.mesh.nodes, r.mesh.tets, r.temperature, r.error_indicator_share):
            a = np.ascontiguousarray(a)
            h.update(a.dtype.str.encode() + repr(a.shape).encode() + a.tobytes())
    return h.hexdigest()


_CHILD = """
import sys
sys.path[:0] = {paths!r}
from adaptive3d_cases import run
import test_adaptive3d
rows = []
run("F", node_count_limit=30000, record=rows)
print(test_adaptive3d._digest(rows))
"""


def test_e_determinism_in_process_and_subprocess():
    digests = []
    for _ in range(2):
        rows = []
        result, _ = run("F", node_count_limit=30_000, record=rows)
        assert result.reason == STOP_REASONS[1] and len(rows) >= 5
        digests.append(_digest(rows))
    here = str(Path(__file__).resolve().parent)
    support = str(Path(__file__).resolve().parent.parent / "_support")
    child = subprocess.run([sys.executable, "-c", _CHILD.format(paths=[here, support])], capture_output=True,
                           text=True, check=True)
    digests.append(child.stdout.strip().splitlines()[-1])
    assert digests[0] == digests[1] == digests[2], digests


def test_kuhn_mesh_is_box_mesh_on_a_full_grid():
    ours = kuhn_mesh(np.array([(i, j, k) for i in range(2) for j in range(2) for k in range(2)]), element_size=0.5)
    box = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    key = lambda m: sorted(tuple(sorted(map(tuple, m.nodes[t]))) for t in m.tets)
    assert key(ours) == key(box)
    assert ours.validate() == [] and set(ours.tagged_faces) == {"outer"}


def test_history_and_result_surface():
    seen = []
    result = solve_steady_heat_adaptive_3d(initial_mesh("F"), thermal_conductivity=1.0,
                                           prescribed_temperature={"outer": 0.0}, heat_source_density=1.0,
                                           relative_tolerance=0.5, on_iteration=seen.append)
    assert result.reason == STOP_REASONS[0] and seen[-1] is result and len(seen) >= 2
    assert all(r.reason is None for r in seen[:-1])
    assert all(isinstance(h, AdaptiveIteration) for h in result.history)
    assert result.history[0].mesh_wall_time == 0.0
    assert np.isclose(result.error_indicator_share.sum(), 1.0)
    rules = api_scan.load_rules()
    registry = []
    for f in dataclasses.fields(AdaptiveSteadyHeat3DResult):
        if api_scan.structural_entry(f.name, AdaptiveSteadyHeat3DResult.__module__, rules) is None:
            assert "result" in rules.registry[f.name][0], f.name
            registry.append(f.name)
    assert set(AdaptiveSteadyHeat3DResult.UNITS) == set(registry)


def _non_kuhn():
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    nodes = mesh.nodes.copy()
    nodes[np.argmax(nodes.sum(axis=1) == 1.5)] += [0.01, 0.0, 0.0]
    moved = Mesh3D(nodes, mesh.tets, mesh.boundary, regions=mesh.regions, region_names=mesh.region_names)
    moved.tagged_faces = mesh.tagged_faces
    return moved


def _arguments(**changes):
    arguments = dict(mesh=initial_mesh("F"), thermal_conductivity=1.0, prescribed_temperature={"outer": 0.0},
                     heat_source_density=1.0, iteration_limit=1)
    arguments.update(changes)
    return arguments


@pytest.mark.parametrize("changes,error,match", [
    (dict(mesh=None), ValueError, "galerkin.Mesh3D"),
    (dict(thermal_conductivity="1 W/(m K)"), TypeError, "SI numbers only"),
    (dict(prescribed_temperature={"outer": "300 K"}), TypeError, "SI numbers only"),
    (dict(prescribed_temperature={}), ValueError, "at least one exterior face tag"),
    (dict(prescribed_temperature={"x0": 0.0}), ValueError, "no exterior face tag 'x0'"),
    (dict(marking_fraction=1.5), ValueError, r"marking_fraction must be in \(0, 1\]"),
    (dict(node_count_limit=0), ValueError, "node_count_limit"),
    (dict(preconditioner="ilu"), ValueError, "preconditioner"),
    (dict(on_iteration=3), ValueError, "on_iteration"),
    (dict(heat_source_density=lambda p: np.ones(2)), ValueError, "heat_source_density callback"),
])
def test_refusals(changes, error, match):
    with pytest.raises(error, match=match):
        solve_steady_heat_adaptive_3d(**_arguments(**changes))


def test_non_kuhn_mesh_is_refused_by_name():
    with pytest.raises(MeshNotKuhnError, match="is not a Kuhn path"):
        solve_steady_heat_adaptive_3d(_non_kuhn(), thermal_conductivity=1.0,
                                      prescribed_temperature={"x0": 0.0}, iteration_limit=1)


@pytest.mark.parametrize("cells,match", [(np.zeros((0, 3), int), "non-empty"), (np.ones((2, 2), int), r"\(C, 3\)"),
                                         (np.ones((2, 3)) * 0.5, "integer")])
def test_kuhn_mesh_refusals(cells, match):
    with pytest.raises(ValueError, match=match):
        kuhn_mesh(cells, element_size=0.5)


def _two_region_bar():
    """box_mesh(2, 1, 1), 'left' for x < 1 and 'right' for x > 1."""
    mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 1.0).astype(int)
    mesh.region_names = ["left", "right"]
    return mesh


def test_a_two_conductivity_bar_is_the_series_resistance():
    """300 K to 400 K across 1 m of k = 2 and 1 m of k = 6: q = 100 / (1/2 + 1/6) = 150 W/m^2, and the
    interface at 300 + 150/2 = 375 K. Linear on each side, so P1 gives it to rounding."""
    result = solve_steady_heat_adaptive_3d(_two_region_bar(), thermal_conductivity={"right": 6.0, "left": 2.0},
                                           prescribed_temperature={"x0": 300.0, "x1": 400.0})
    x = result.mesh.nodes[:, 0]
    np.testing.assert_allclose(result.temperature, np.interp(x, [0.0, 1.0, 2.0], [300.0, 375.0, 400.0]), rtol=1e-12)
    np.testing.assert_allclose(result.heat_flux, np.tile([-150.0, 0.0, 0.0], (len(result.mesh.tets), 1)), atol=1e-9)


def test_region_maps_follow_the_bisections():
    """Q = 30 W/m^3 on the left (k = 2) only, both ends at 0. With q = 30 x + c on the left and 30 + c on
    the right, 0 = (15 + c)/2 + (30 + c)/6 gives c = -18.75: T = 9.375 x - 7.5 x^2 for x < 1 and
    1.875 (2 - x) beyond."""
    errors = []

    def record(result):
        x = result.mesh.nodes[:, 0]
        exact = np.where(x < 1.0, 9.375 * x - 7.5 * x ** 2, 1.875 * (2.0 - x))
        errors.append(np.max(np.abs(result.temperature - exact)))
    result = solve_steady_heat_adaptive_3d(_two_region_bar(), thermal_conductivity={"left": 2.0, "right": 6.0},
                                           prescribed_temperature={"x0": 0.0, "x1": 0.0},
                                           heat_source_density={"left": 30.0, "right": 0.0},
                                           relative_tolerance=1e-9, node_count_limit=3000, on_iteration=record)
    left = result.mesh.nodes[result.mesh.tets].mean(axis=1)[:, 0] < 1.0
    assert len(result.history) >= 4 and np.array_equal(np.asarray(result.mesh.regions) == 0, left)
    assert result.error_indicator_share[left].sum() > 0.9                     # the source is there
    assert errors[-1] < 0.25 * errors[0] and errors[-1] < 0.05


def test_a_uniform_region_map_is_the_scalar():
    common = dict(prescribed_temperature={"x0": 0.0}, relative_tolerance=1e-9, iteration_limit=4)
    a = solve_steady_heat_adaptive_3d(_two_region_bar(), thermal_conductivity=2.0, heat_source_density=3.0, **common)
    b = solve_steady_heat_adaptive_3d(_two_region_bar(), thermal_conductivity={"left": 2.0, "right": 2.0},
                                      heat_source_density={"left": 3.0, "right": 3.0}, **common)
    assert np.array_equal(a.mesh.tets, b.mesh.tets) and np.array_equal(a.temperature, b.temperature)


@pytest.mark.parametrize("changes,match", [
    (dict(thermal_conductivity={"left": 2.0}), r"missing \['right'\]"),
    (dict(thermal_conductivity={"left": 2.0, "right": 0.0}), "thermal_conductivity must be > 0 in every region"),
    (dict(heat_source_density={"left": 2.0, "other": 0.0}), r"missing \['right'\], unknown \['other'\]"),
])
def test_region_map_refusals(changes, match):
    with pytest.raises(ValueError, match=match):
        solve_steady_heat_adaptive_3d(**_arguments(mesh=_two_region_bar(), prescribed_temperature={"x0": 0.0},
                                                   **changes))


def test_the_symmetric_factor_refines_the_same_mesh_as_the_default_one(monkeypatch):
    """An unsymmetric union of cells, so that no two tetrahedra tie in the marking."""
    from scipy.sparse.linalg import splu

    from galerkin import adaptive3d
    mesh = adaptive3d.kuhn_mesh([(0, 0, 0), (1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1)], element_size=0.01)
    run = []
    for factor in (adaptive3d.spd_splu, splu):
        monkeypatch.setattr(adaptive3d, "spd_splu", factor)
        run.append(adaptive3d.solve_steady_heat_adaptive_3d(
            mesh, thermal_conductivity=3.0, prescribed_temperature={"outer": lambda p: 300.0 + 2e3 * p[:, 0]},
            heat_source_density=lambda p: 1e8 * np.exp(-((p - [0.004, 0.003, 0.006]) ** 2).sum(axis=1) / 1e-5),
            relative_tolerance=1e-6, node_count_limit=700))
    new, old = run
    assert len(new.history) > 3 and np.array_equal(new.mesh.tets, old.mesh.tets)
    assert np.max(np.abs(new.temperature - old.temperature)) <= 1e-12 * np.max(old.temperature)
