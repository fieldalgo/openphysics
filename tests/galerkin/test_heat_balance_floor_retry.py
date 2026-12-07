# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A balance that only the rounding floor accepts still leads to the retry that follows it.

Registered 2026-12-07 before the code (openphysics-lab notes/heat-balance-rounding-floor-2026-12-07,
registration R2). A heat-balance refusal can lead to another solve in the same call: in galerkin.thermal3d the
second solve from re-estimated references (T1) and the direct solve after the conjugate-gradient result (T2), and
in galerkin._thermal3d_p2 the second solve from estimated region temperatures (T3). These triggers keep the
relative test 1e-10 * sum|rates|; the floor 4 eps * sum(nodal scale) applies only to a decision that ends the call.
Checked on high-contrast cases (k ratio 1e8) whose first solve the relative test refuses and the floor accepts:
the first decision is "floor", another solve follows, and the last decision is "relative" (accepted as before).
"""
import numpy as np
import pytest

import galerkin._thermal3d_p2 as p2
import galerkin.thermal3d as thermal3d
from galerkin import box_mesh
from galerkin._heat_balance import FloorOnlyAcceptance, balance_decision
from galerkin.kernels import dirichlet_from_faces


def layered(n, conductivities, bounds):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    names = [f"layer{i}" for i in range(len(conductivities))]
    mesh.region_names = names
    mesh.regions = np.searchsorted(bounds[1:-1], mesh.nodes[mesh.tets, 0].mean(axis=1))
    return mesh, dict(zip(names, conductivities))


def spy(monkeypatch, module):
    decisions = []

    def recorded(*args):
        decisions.append(balance_decision(*args))
        return decisions[-1]

    monkeypatch.setattr(module, "balance_decision", recorded)
    return decisions


@pytest.mark.parametrize("args, decision", [
    ((1e-10, 1.0, 1e-10, 0.0), "relative"), ((2e-10, 1.0, 2e-10, 0.0), None),
    ((2e-10, 1.0, 2e-10, 1e6), "floor"), ((np.nan, 1.0, 0.0, 0.0), None), ((0.0, np.inf, 0.0, 0.0), None),
])
def test_the_decision(args, decision):
    assert balance_decision(*args) == decision


def test_a_floor_only_acceptance_is_the_refusal_it_was():
    exc = FloorOnlyAcceptance("result")
    assert isinstance(exc, ValueError) and exc.result == "result"
    assert str(exc) == "heat solve failed the normalized heat balance tolerance"


def test_t1_the_second_solve_still_follows(monkeypatch):
    decisions = spy(monkeypatch, thermal3d)
    mesh, k = layered(4, [1.0, 1e8, 1.0], [0.0, 0.25, 0.75, 1.0])
    thermal3d.solve_steady_heat_3d(mesh, thermal_conductivity=k,
                                   prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0}))
    assert decisions[0] == "floor" and len(decisions) >= 2 and decisions[-1] == "relative"


def test_t2_the_direct_solve_still_follows(monkeypatch):
    decisions = spy(monkeypatch, thermal3d)
    mesh, k = layered(22, [1.0, 1e8, 1.0], [0.0, 5 / 22, 17 / 22, 1.0])
    fixed = dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0})
    assert mesh.num_nodes - len(fixed) > 10_000
    thermal3d.solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=fixed)
    assert decisions[0] == "floor" and len(decisions) >= 2 and decisions[-1] == "relative"


def test_t3_the_second_quadratic_solve_still_follows(monkeypatch):
    decisions = spy(monkeypatch, p2)
    mesh, k = layered(4, [1.0, 1e8, 1.0], [0.0, 0.25, 0.75, 1.0])
    heat = p2.solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature={"x0": 300.0, "x1": 340.0})
    assert decisions[0] == "floor" and len(decisions) == 2 and decisions[-1] == "relative"
    x = heat.space.nodes[:, 0]
    Q = 40.0 / (0.5 + 0.5 / 1e8)
    T = np.select([x <= 0.25, x <= 0.75], [300.0 + Q * x, 300.0 + 0.25 * Q + Q * (x - 0.25) / 1e8],
                  340.0 - Q * (1 - x))
    assert np.max(np.abs(heat.full_temperature - T)) <= 1e-10 * 40.0
