# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive: patch tests, determinism, the result surface and refusals.

Pre-registered criteria (before any result; summarized in docs/packages/galerkin/adaptive2d.md):
- A (patch): A1 T = 1 + 2x - 3y with P1, A2 two layers k = 1 | 4 with insulated top and bottom and P1,
  A3 T = x^2 + y^2 (Q = -4) with P2, one solve each: eta / ||k^1/2 grad T_h|| <= 1e-10 and the largest
  nodal |T_h - T| <= 1e-12 max|T|.
- E (determinism): the L-shaped corner problem, P1, node_count_limit 2e4: two runs in this process and
  one in a fresh subprocess give the same SHA-256 over every iteration's nodes, triangles, temperature
  and error indicator shares.
"""
import dataclasses
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import api_scan
from adaptive2d_cases import mesher_for, run
from galerkin.adaptive import AdaptiveIteration, AdaptiveSteadyHeatResult, STOP_REASONS, solve_steady_heat_adaptive


def _square(regions=False):
    from meshine import Domain, box_sides, generate
    names = box_sides(0.0, 1.0, 0.0, 1.0)

    def mesher(size_fn):
        domain = Domain(size=0.125)
        if regions:
            domain.add_region("left", [(0, 0), (0.5, 0), (0.5, 1), (0, 1)])
            domain.add_region("right", [(0.5, 0), (1, 0), (1, 1), (0.5, 1)])
        else:
            domain.add_region("body", [(0, 0), (1, 0), (1, 1), (0, 1)])
        return generate(domain, names, size_fn=size_fn)
    return mesher


def _patch(order, exact, tags, **data):
    result = solve_steady_heat_adaptive(_square("thermal_conductivity" in data and isinstance(
        data["thermal_conductivity"], dict)), prescribed_temperature={t: exact for t in tags},
        element_order=order, iteration_limit=1, **data)
    nodes = result.mesh.nodes
    if order == 2:
        nodes = np.vstack([nodes, nodes[result.edges].mean(axis=1)])
    error = np.max(np.abs(result.temperature - exact(nodes)))
    return result, error, np.max(np.abs(exact(nodes)))


def test_a1_linear_patch_p1():
    exact = lambda p: 1.0 + 2.0 * p[:, 0] - 3.0 * p[:, 1]
    result, error, scale = _patch(1, exact, ("left", "right", "bottom", "top"), thermal_conductivity=1.0)
    assert result.relative_error_estimate <= 1e-10
    assert error <= 1e-12 * scale


def test_a2_layered_patch_p1():
    exact = lambda p: np.where(p[:, 0] <= 0.5, p[:, 0], 0.5 + (p[:, 0] - 0.5) / 4.0)
    result, error, scale = _patch(1, exact, ("left", "right"), thermal_conductivity={"left": 1.0, "right": 4.0})
    assert result.relative_error_estimate <= 1e-10
    assert error <= 1e-12 * scale
    # the flux is k dT/dx = 1 in both layers, to the left
    assert np.allclose(result.heat_flux, [[-1.0, 0.0]], atol=1e-12)


def test_a3_quadratic_patch_p2():
    exact = lambda p: p[:, 0] ** 2 + p[:, 1] ** 2
    result, error, scale = _patch(2, exact, ("left", "right", "bottom", "top"), thermal_conductivity=1.0,
                                  heat_source_density=-4.0)
    assert result.relative_error_estimate <= 1e-10
    assert error <= 1e-12 * scale
    assert result.edges.shape[1] == 2 and len(result.temperature) == len(result.mesh.nodes) + len(result.edges)


def _digest(rows):
    h = hashlib.sha256()
    for row in rows:
        r = row["result"]
        for a in (r.mesh.nodes, r.mesh.triangles, r.temperature, r.error_indicator_share):
            a = np.ascontiguousarray(a)
            h.update(a.dtype.str.encode() + repr(a.shape).encode() + a.tobytes())
    return h.hexdigest()


_CHILD = """
import sys
sys.path[:0] = {paths!r}
from adaptive2d_cases import run
import test_adaptive2d
rows = []
run("L", node_count_limit=20000, record=rows)
print(test_adaptive2d._digest(rows))
"""


def test_e_determinism_in_process_and_subprocess():
    digests = []
    for _ in range(2):
        rows = []
        result, _ = run("L", node_count_limit=20_000, record=rows)
        assert result.reason == STOP_REASONS[1] and len(rows) >= 5
        digests.append(_digest(rows))
    here = str(Path(__file__).resolve().parent)
    support = str(Path(__file__).resolve().parent.parent / "_support")
    child = subprocess.run([sys.executable, "-c", _CHILD.format(paths=[here, support])], capture_output=True,
                           text=True, check=True)
    digests.append(child.stdout.strip().splitlines()[-1])
    assert digests[0] == digests[1] == digests[2], digests


def test_history_and_stop_reasons():
    seen = []
    result = solve_steady_heat_adaptive(mesher_for("L"), thermal_conductivity=1.0,
                                        prescribed_temperature={"outer": 0.0}, heat_source_density=1.0,
                                        relative_tolerance=0.2, on_iteration=seen.append)
    assert result.reason == STOP_REASONS[0] and result.relative_error_estimate <= 0.2
    assert seen[-1] is result and all(r.reason is None for r in seen[:-1])
    assert len(result.history) == len(seen) >= 2
    assert all(isinstance(h, AdaptiveIteration) for h in result.history)
    assert result.history[-1].marked_element_count == 0 and all(h.marked_element_count > 0 for h in result.history[:-1])
    assert [h.relative_error_estimate for h in result.history] == [r.relative_error_estimate for r in seen]
    assert np.isclose(result.error_indicator_share.sum(), 1.0)
    limited = solve_steady_heat_adaptive(mesher_for("L"), thermal_conductivity=1.0,
                                         prescribed_temperature={"outer": 0.0}, heat_source_density=1.0,
                                         relative_tolerance=1e-6, iteration_limit=3)
    assert limited.reason == STOP_REASONS[2] and len(limited.history) == 3
    capped = solve_steady_heat_adaptive(mesher_for("L"), thermal_conductivity=1.0,
                                        prescribed_temperature={"outer": 0.0}, heat_source_density=1.0,
                                        relative_tolerance=1e-6, node_count_limit=500)
    assert capped.reason == STOP_REASONS[1] and capped.history[-1].mesh_node_count >= 500
    assert all(h.mesh_node_count < 500 for h in capped.history[:-1])


@pytest.mark.parametrize("cls,structural", [(AdaptiveSteadyHeatResult, {"mesh", "edges", "history", "reason"}),
                                            (AdaptiveIteration, set())])
def test_result_fields_are_registry_or_structural_names(cls, structural):
    rules = api_scan.load_rules()
    registry = []
    for f in dataclasses.fields(cls):
        entry = api_scan.structural_entry(f.name, cls.__module__, rules)
        if entry is None:
            assert "result" in rules.registry[f.name][0], f.name
            registry.append(f.name)
    assert {f.name for f in dataclasses.fields(cls)} - set(registry) == structural
    assert set(cls.UNITS) == set(registry)
    assert all(unit == rules.registry[name][1] for name, unit in cls.UNITS.items())


def _arguments(**changes):
    arguments = dict(mesher=mesher_for("L"), thermal_conductivity=1.0, prescribed_temperature={"outer": 0.0},
                     heat_source_density=1.0, iteration_limit=1)
    arguments.update(changes)
    return arguments


@pytest.mark.parametrize("changes,error,match", [
    (dict(thermal_conductivity="1 W/(m K)"), TypeError, "SI numbers only"),
    (dict(prescribed_temperature={"outer": "300 K"}), TypeError, "SI numbers only"),
    (dict(marking_fraction="0.5"), TypeError, "SI numbers only"),
    (dict(mesher=None), ValueError, "mesher must be a callable"),
    (dict(mesher=lambda size_fn: 3), TypeError, "nodes"),
    (dict(prescribed_temperature={}), ValueError, "at least one boundary edge tag"),
    (dict(prescribed_temperature={"left": 0.0}), ValueError, "no boundary edge tag 'left'"),
    (dict(prescribed_temperature={"outer": np.nan}), ValueError, "finite number"),
    (dict(element_order=3), ValueError, "element_order must be 1 or 2"),
    (dict(element_order=True), ValueError, "element_order must be 1 or 2"),
    (dict(marking_fraction=0.0), ValueError, "marking_fraction"),
    (dict(marking_fraction=1.5), ValueError, r"marking_fraction must be in \(0, 1\]"),
    (dict(relative_tolerance=-1.0), ValueError, "relative_tolerance"),
    (dict(node_count_limit=0), ValueError, "node_count_limit"),
    (dict(iteration_limit=2.5), ValueError, "iteration_limit"),
    (dict(thermal_conductivity=-1.0), ValueError, "thermal_conductivity"),
    (dict(heat_source_density=lambda p: np.ones(3)), ValueError, "heat_source_density callback"),
    (dict(on_iteration=5), ValueError, "on_iteration must be None or a callable"),
])
def test_refusals(changes, error, match):
    with pytest.raises(error, match=match):
        solve_steady_heat_adaptive(**_arguments(**changes))
