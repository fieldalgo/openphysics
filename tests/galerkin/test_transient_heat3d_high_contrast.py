# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient 3D heat across two solids whose conductivities differ by up to 1e8.

The two-solid cube of test_thermal3d_high_contrast.py (k = 1 and r on the halves of a 1 m cube,
300 K on x0 and 340 K on x1, other faces insulated), volumetric heat capacity 1 J/(m^3 K), steps of
1e6 s: each step multiplies a departure from steady state by about 1e-6, so a few steps reach the
series solution Q = 40 / (0.5 + 0.5/r) W, T* = 300 + Q x and 340 - Q (1 - x)/r, which is in the P1
space.

Before: one reference temperature (the first node's initial value) held the stiff half as a 40 K
increment and the reactions came from K u, with no heat-balance gate: from T* itself the hot-face
reaction was 4.9e-7 (4 elements per edge) and 2.7e-7 (8) of Q off at r = 1e8, and 1.7e-10 at
r = 1e4 (8), accepted without a refusal. Then each region of equal conductivity had its own fixed
reference (its first prescribed value, else the mean of its initial temperature) and the terms between
regions entered the load.

Held by convection (h = 1e2 or 1e8 with ambients 300 K and 340 K in place of the end temperatures;
Q = 40 / (2/h + 0.5 + 0.5/r)): with a fixed reference at the mean of its initial temperature, a half
started at 300 K inside kept a 40 K drift from it, and the last hot-face rate was 5.2e-7 and 5.4e-7
of Q off at r = 1e8 (4 elements), 7.2e-8 and 1.1e-7 (8), and 1.8e-10 to 2.3e-9 at r = 1e4 (8). Now a
region without a prescribed value moves its reference to its conductance-weighted mean temperature
before each interval.

Short steps (geometric times from 1e-3 to 1e3 s, 13 intervals, from 300 K inside, held by convection):
with only the following references, an interval whose increment is a large share of the stiff half's
40 K rise rounded as eps |K| |dT|: up to 1.3e-8 (4 elements) and 3.3e-8 (8) of the throughput at
r = 1e8, h = 1e2, and the first step 8.6e-10 (an increment that moves a stiff region uniformly
conducts nothing, but K dT computed from the nodal values does not cancel). Now each interval splits
the increment into its conductance-weighted mean on every region without a prescribed value, which
conducts only through the regions' neighbours, and the remainder, and refines the solve once; every
step balances to below 1.2e-11. A hidden heat sink of the stiffness diagonal is now
checkable: the conductance's rows must sum to zero to 64 eps of their size, or the solve is refused
(before, a sink of 1e-6 to 1e-10 of the diagonal on these convection-held solids was accepted).

Checks (the steady criteria): nodal temperature <= 1e-10 x 40 K and each face reaction within
1e-10 Q of +Q and -Q at every step from T*, and at the last step from a start away from it (300 K
inside); every step's heat rates balance the stored heat to 1e-10 of their throughput, the first
step from the cold start included. That step warms the stiff half by about 40 K: computed as
K s0 + K dT it kept their rounding, about eps |K| |dT| (at r = 1e8, 1.2e-7 and 1.6e-7 of the
throughput with 4 and 8 elements with both ends prescribed, up to 3.2e-9 held by convection), and it
was left out of the check. Since 2026-12-07 an interval whose increment form rounds above 1e-12 of
its heat rates is refined once in total form, (M/dt + K) x1 = f + M x0/dt relative to the
references of its end state, and the first step balances to below 1.2e-14 (the later steps were
5e-8 to 2.5e-7 before the following references and are below 1e-14).
"""

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin._thermal3d as internal
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.transient_heat3d import solve_transient_heat_3d

TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q
SHORT = np.concatenate(([0.0], np.geomspace(1e-3, 1e3, 13)))     # s


def two_solids(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    mesh.region_names = ["left", "right"]
    mesh.regions = (mesh.nodes[mesh.tets, 0].mean(axis=1) > 0.5).astype(int)
    return mesh


@pytest.mark.parametrize("start", ["steady", "cold inside"])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_two_solids_reach_and_keep_the_series_resistance(n, ratio, start):
    mesh = two_solids(n)
    fixed = dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0})
    x = mesh.nodes[:, 0]
    Q = 40.0 / (0.5 + 0.5 / ratio)
    T = np.where(x <= 0.5, 300.0 + Q * x, 340.0 - Q * (1 - x) / ratio)
    initial = T.copy() if start == "steady" else np.full(mesh.num_nodes, 300.0)
    for node, value in fixed.items():
        initial[node] = value
    result = solve_transient_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio},
                                     volumetric_heat_capacity=1.0, time=np.linspace(0.0, 6e6, 7),
                                     initial_temperature=initial, prescribed_temperature=fixed)
    hot = result.reaction_heat_rate[:, mesh.boundary["x1"]].sum(axis=1)
    cold = result.reaction_heat_rate[:, mesh.boundary["x0"]].sum(axis=1)
    checked = slice(None) if start == "steady" else slice(-1, None)
    assert np.max(np.abs(result.temperature[1:][checked] - T)) <= TEMPERATURE
    assert np.all(hot[checked] > 0) and np.all(cold[checked] < 0)
    assert np.max(np.abs(hot[checked] - Q)) <= RATE * Q and np.max(np.abs(cold[checked] + Q)) <= RATE * Q
    rates = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.heat_storage_rate)
    imbalance = np.abs(sum(rate.sum(axis=1) for rate in rates))
    throughput = sum(np.abs(rate).sum(axis=1) for rate in rates)
    assert np.all(imbalance <= 1e-10 * throughput)


@pytest.mark.parametrize("start", ["steady", "cold inside"])
@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_two_solids_held_by_convection_reach_and_keep_the_series_resistance(n, ratio, h, start):
    mesh = two_solids(n)
    Q, T = convective_series(mesh, ratio, h)
    result = held_by_convection(mesh, ratio, h, T if start == "steady" else np.full(mesh.num_nodes, 300.0))
    check_convective(mesh, result, Q, T, start)


def convective_series(mesh, ratio, h):
    x = mesh.nodes[:, 0]
    Q = 40.0 / (2.0 / h + 0.5 + 0.5 / ratio)
    return Q, np.where(x <= 0.5, 300.0 + Q / h + Q * x, 340.0 - Q / h - Q * (1 - x) / ratio)


def held_by_convection(mesh, ratio, h, initial, time=np.linspace(0.0, 6e6, 7)):
    return solve_transient_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio},
                                   volumetric_heat_capacity=1.0, time=time, initial_temperature=initial,
                                   prescribed_temperature={}, convection={"x0": (h, 300.0), "x1": (h, 340.0)})


def check_convective(mesh, result, Q, T, start):
    hot = -result.outward_convective_heat_rate[:, mesh.boundary["x1"]].sum(axis=1)
    cold = -result.outward_convective_heat_rate[:, mesh.boundary["x0"]].sum(axis=1)
    checked = slice(None) if start == "steady" else slice(-1, None)
    assert np.max(np.abs(result.temperature[1:][checked] - T)) <= TEMPERATURE
    assert np.all(hot[checked] > 0) and np.all(cold[checked] < 0)
    assert np.max(np.abs(hot[checked] - Q)) <= RATE * Q and np.max(np.abs(cold[checked] + Q)) <= RATE * Q
    rates = (result.generated_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.heat_storage_rate)
    imbalance = np.abs(sum(rate.sum(axis=1) for rate in rates))
    throughput = sum(np.abs(rate).sum(axis=1) for rate in rates)
    assert np.all(imbalance <= 1e-10 * throughput)


@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_short_steps_balance_every_interval(n, ratio, h):
    mesh = two_solids(n)
    Q, T = convective_series(mesh, ratio, h)
    result = held_by_convection(mesh, ratio, h, np.full(mesh.num_nodes, 300.0), SHORT)
    check_convective(mesh, result, Q, T, "cold inside")


@pytest.mark.parametrize("size", [1e-6, 1e-8, 1e-10])
@pytest.mark.parametrize("ratio", [1.0, 1e8])
def test_a_hidden_heat_sink_is_refused(monkeypatch, ratio, size):
    assemble = internal._assemble_stiffness_3d

    def leaky(mesh, k):
        stiffness = assemble(mesh, k).tocsr()
        return stiffness + sp.diags(size * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(internal, "_assemble_stiffness_3d", leaky)
    mesh = two_solids(4)
    with pytest.raises(ValueError, match="heat balance"):
        held_by_convection(mesh, ratio, 1e2, convective_series(mesh, ratio, 1e2)[1])
