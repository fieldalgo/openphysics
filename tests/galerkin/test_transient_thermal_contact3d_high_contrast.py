# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient 3D heat across a thermal contact between solids whose conductivities differ by up to 1e8.

The two bodies of test_thermal_contact3d_high_contrast.py (k = 1 on 0 < x < 0.5 and k = r on
0.5 < x < 1 of a 1 m cube, meshed apart and joined on x = 0.5 by a contact conductance h, 300 K on
x0 and 340 K on x1, other faces insulated) with volumetric heat capacity 1 J/(m^3 K) and steps of
1e6 s, as in test_transient_heat3d_high_contrast.py: a few steps reach the series solution
Q = 40 / (0.5 + 1/h + 0.5/r) W, T* = 300 + Q x on the left body and 340 - Q (1 - x) / r on the
right one, which is in the P1 space.

Before: with thermal contact each solid kept one reference temperature (its first node's initial
value). Started at 300 K inside, the stiff body was held as a 40 K rise and at r = 1e8 the last hot-face
reaction was 3.1e-7 (4 elements per edge, h = 1e2) to 2.1e-7 (8, h = 1e8) of Q off, with later steps
unbalanced by up to 2.3e-7 of the throughput; the per-solid contact balance allows eps |K| |u| and
accepted them. r = 1e4 with 8 elements was 1.6e-10 off. Now each region of equal conductivity has its
own reference inside its solid, as without contact.

Checks (the criteria of test_transient_heat3d_high_contrast.py, with the contact heat rate): nodal
temperature <= 1e-10 x 40 K; each face reaction and the contact rate out of the left body within
1e-10 Q of their series values at every step from T*, and at the last step from 300 K inside; every
step's heat rates balance to 1e-10 of their throughput, except the first step from 300 K inside,
which is limited by its own rounding (eps |K| |dT|, up to 2.2e-7 at r = 1e8, as before). A hidden
heat sink of 1e-6 of the stiffness diagonal is still refused by the contact heat balance.
"""

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin._thermal3d as internal
from galerkin.transient_heat3d import solve_transient_heat_3d
from test_thermal_contact3d_high_contrast import CONTACT, bodies, ends

TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q


def series(mesh, ratio, h):
    Q = 40.0 / (0.5 + 1.0 / h + 0.5 / ratio)
    x = mesh.nodes[:, 0]
    T = 340.0 - Q * (1 - x) / ratio
    left = np.unique(mesh.tets[mesh.regions == 0])
    T[left] = 300.0 + Q * x[left]
    return Q, T


def solve(mesh, ratio, h, initial):
    fixed = ends(mesh)
    initial = initial.copy()
    for node, value in fixed.items():
        initial[node] = value
    return solve_transient_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio},
                                   volumetric_heat_capacity=1.0, time=np.linspace(0.0, 6e6, 7),
                                   initial_temperature=initial, prescribed_temperature=fixed,
                                   thermal_contact_conductance={CONTACT: h})


@pytest.mark.parametrize("start", ["steady", "cold inside"])
@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_two_solids_in_contact_reach_and_keep_the_series_resistance(n, ratio, h, start):
    mesh = bodies(n)
    Q, T = series(mesh, ratio, h)
    result = solve(mesh, ratio, h, T if start == "steady" else np.full(mesh.num_nodes, 300.0))
    hot = result.reaction_heat_rate[:, mesh.boundary["right_x1"]].sum(axis=1)
    cold = result.reaction_heat_rate[:, mesh.boundary["left_x0"]].sum(axis=1)
    leaving_left = result.contact_heat_rate[:, mesh.boundary["left_x1"]].sum(axis=1)   # positive out of it
    checked = slice(None) if start == "steady" else slice(-1, None)
    assert np.max(np.abs(result.temperature[1:][checked] - T)) <= TEMPERATURE
    assert np.all(hot[checked] > 0) and np.all(cold[checked] < 0)
    assert np.max(np.abs(hot[checked] - Q)) <= RATE * Q and np.max(np.abs(cold[checked] + Q)) <= RATE * Q
    assert np.max(np.abs(leaving_left[checked] + Q)) <= RATE * Q
    rates = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.heat_storage_rate)
    imbalance = np.abs(sum(rate.sum(axis=1) for rate in rates))
    throughput = sum(np.abs(rate).sum(axis=1) for rate in rates)
    balanced = slice(None) if start == "steady" else slice(1, None)
    assert np.all(imbalance[balanced] <= 1e-10 * throughput[balanced])


def test_a_hidden_heat_sink_is_still_refused_with_contact(monkeypatch):
    assemble = internal._assemble_stiffness_3d

    def leaky(mesh, k):
        stiffness = assemble(mesh, k).tocsr()
        return stiffness + sp.diags(1e-6 * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(internal, "_assemble_stiffness_3d", leaky)
    mesh = bodies(4)
    _, T = series(mesh, 1e8, 1e2)
    with pytest.raises(ValueError, match="heat balance"):
        solve(mesh, 1e8, 1e2, T)
