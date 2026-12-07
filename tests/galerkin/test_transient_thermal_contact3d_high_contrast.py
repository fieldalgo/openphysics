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

Held by convection: either body, or both, with convection (h_a = 1e2 or 1e8, the same ambient)
in place of its prescribed end temperature; the series resistance gains 1/h_a per convective end.
Before: a body without a prescribed temperature kept the ambient of its convection as its reference
for the whole run, and the stiff body sat Q/h_a below it (0.77 K at h_a = 1e2): from T* the hot-face
rate was up to 9.5e-9 of Q off at r = 1e8, h_a = 1e2. Started at 300 K inside, r = 1e8 was refused
on the first interval by the jump compatibility or the per-solid balance in 10 of the 48 cases at
that ratio (the bordered contact system's LU leaves a residual of the large conductance rows' size
on the jump rows), and 3 accepted ones were up to 7.4e-9 of Q off; 21 of the 144 cases failed in
all. Now such a region's reference follows its conductance-weighted mean temperature from interval
to interval, and the interval system with contact takes one refinement solve.

Short steps (geometric times from 1e-3 to 1e3 s, 13 intervals, from 300 K inside, h_a = 1e2 with
h = 1e2 or 1e8, or h_a = 1e8 with h = 1e2): with only the following references an interval rounded
as eps |K| |dT|, up to 3.8e-8 of the throughput at r = 1e8 (8 elements) on the later steps and
7.8e-10 on the first. Now the interval increment is split into the conductance-weighted mean of each
region without a prescribed value and the remainder, and the refinement takes its residual from the
capacity rows of the bordered system with the conduction of that split (the full interval matrix
rounds as eps |K| |dT| itself). Every step balanced to below 1.4e-11, except the first when the hot
end is prescribed: its nodes jump 40 K above their neighbours, and that step's own rounding
(eps |K| |dT|) was 1.1e-10 to 1.4e-9 at r = 1e8. Since 2026-12-07 such an interval is refined once
in total form (galerkin's transient solve, when its increment form rounds above 1e-12 of its heat
rates), and every step balances to below 1.1e-13, the first included.

Checks (the criteria of test_transient_heat3d_high_contrast.py, with the contact heat rate): nodal
temperature <= 1e-10 x 40 K; each face's heat rate (reaction or convection) and the contact rate out
of the left body within 1e-10 Q of their series values at every step from T*, and at the last step
from 300 K inside; every step's heat rates balance to 1e-10 of their throughput, the first step
from 300 K inside included (it was left out while it kept its own rounding, eps |K| |dT|: up to
2.2e-7 at r = 1e8 with both ends prescribed and 3.3e-7 held by convection; 1.4e-14 since the total
form of 2026-12-07). A hidden heat sink of 1e-6 of the stiffness diagonal is still refused by the contact
heat balance, with prescribed ends and with convection only.
"""

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin._thermal3d as internal
from galerkin.transient_heat3d import solve_transient_heat_3d
from test_thermal_contact3d_high_contrast import CONTACT, bodies, ends

TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q


PRESCRIBED = ("prescribed", "prescribed")


def series(mesh, ratio, h, held=PRESCRIBED, h_a=None):
    cold, hot = (1.0 / h_a if end == "convection" else 0.0 for end in held)
    Q = 40.0 / (cold + 0.5 + 1.0 / h + 0.5 / ratio + hot)
    x = mesh.nodes[:, 0]
    T = 340.0 - Q * hot - Q * (1 - x) / ratio
    left = np.unique(mesh.tets[mesh.regions == 0])
    T[left] = 300.0 + Q * cold + Q * x[left]
    return Q, T


def solve(mesh, ratio, h, initial, held=PRESCRIBED, h_a=None, time=np.linspace(0.0, 6e6, 7)):
    fixed = {node: value for node, value in ends(mesh).items()
             if held[int(mesh.nodes[node, 0] > 0.5)] == "prescribed"}
    convection = {tag: (h_a, value) for tag, value, end in (("left_x0", 300.0, held[0]), ("right_x1", 340.0, held[1]))
                  if end == "convection"}
    initial = initial.copy()
    for node, value in fixed.items():
        initial[node] = value
    return solve_transient_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio},
                                   volumetric_heat_capacity=1.0, time=time,
                                   initial_temperature=initial, prescribed_temperature=fixed,
                                   convection=convection, thermal_contact_conductance={CONTACT: h})


def face_rate(result, mesh, tag):
    """Heat rate into the body through one end: its reaction plus its convection."""
    nodes = mesh.boundary[tag]
    return (result.reaction_heat_rate[:, nodes] - result.outward_convective_heat_rate[:, nodes]).sum(axis=1)


def check(mesh, result, Q, T, start):
    hot, cold = face_rate(result, mesh, "right_x1"), face_rate(result, mesh, "left_x0")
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
    assert np.all(imbalance <= 1e-10 * throughput)


@pytest.mark.parametrize("start", ["steady", "cold inside"])
@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_two_solids_in_contact_reach_and_keep_the_series_resistance(n, ratio, h, start):
    mesh = bodies(n)
    Q, T = series(mesh, ratio, h)
    result = solve(mesh, ratio, h, T if start == "steady" else np.full(mesh.num_nodes, 300.0))
    check(mesh, result, Q, T, start)


@pytest.mark.parametrize("start", ["steady", "cold inside"])
@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
@pytest.mark.parametrize("h_a", [1e2, 1e8])
@pytest.mark.parametrize("held", [("convection", "convection"), ("prescribed", "convection"),
                                  ("convection", "prescribed")])
def test_solids_held_by_convection_reach_and_keep_the_series_resistance(held, h_a, n, ratio, h, start):
    mesh = bodies(n)
    Q, T = series(mesh, ratio, h, held, h_a)
    result = solve(mesh, ratio, h, T if start == "steady" else np.full(mesh.num_nodes, 300.0), held, h_a)
    check(mesh, result, Q, T, start)


@pytest.mark.parametrize("h,h_a", [(1e2, 1e2), (1e8, 1e2), (1e2, 1e8)])
@pytest.mark.parametrize("ratio", [1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
@pytest.mark.parametrize("held", [("convection", "convection"), ("prescribed", "convection"),
                                  ("convection", "prescribed")])
def test_short_steps_balance_every_interval(held, n, ratio, h, h_a):
    mesh = bodies(n)
    Q, T = series(mesh, ratio, h, held, h_a)
    result = solve(mesh, ratio, h, np.full(mesh.num_nodes, 300.0), held, h_a,
                   np.concatenate(([0.0], np.geomspace(1e-3, 1e3, 13))))
    check(mesh, result, Q, T, "cold inside")


@pytest.mark.parametrize("held", [PRESCRIBED, ("convection", "convection")])
def test_a_hidden_heat_sink_is_still_refused_with_contact(monkeypatch, held):
    assemble = internal._assemble_stiffness_3d

    def leaky(mesh, k):
        stiffness = assemble(mesh, k).tocsr()
        return stiffness + sp.diags(1e-6 * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(internal, "_assemble_stiffness_3d", leaky)
    mesh = bodies(4)
    _, T = series(mesh, 1e8, 1e2, held, 1e2)
    with pytest.raises(ValueError, match="heat balance"):
        solve(mesh, 1e8, 1e2, T, held, 1e2)
