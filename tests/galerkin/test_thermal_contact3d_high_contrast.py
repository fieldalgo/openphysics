# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat across a thermal contact between solids whose conductivities differ by up to 1e8.

Two bodies meshed apart, k = 1 W/(m K) on 0 < x < 0.5 and k = r on 0.5 < x < 1 of a 1 m cube,
joined on x = 0.5 by a contact conductance h, 300 K on x0 and 340 K on x1, other faces insulated.
The series resistance gives Q = 40 / (0.5 + 1/h + 0.5/r) W, T* = 300 + Q x on the left body and
340 - Q (1 - x) / r on the right one; both are in the P1 space, so every error is rounding.

Before: each strongly linked contact region had one reference, and the contact solve carried the
common temperature of coincident traces on the lower-numbered (here the soft) side. At r = 1e8 the
solve was refused at the heat balance for h = 1e2 and 1e8 with 4 and 8 elements per edge (reactions
up to 3.9e-7 of Q when not gated, and 8.4e-7 K at h = 1e2); r = 1e4 with 8 elements was accepted with
a hot-face reaction 1.6e-10 of Q off. Now each region of equal conductivity has its own reference
(strongly linked traces share the stiffer side's), and the stiffest node of a coincident set carries
the common temperature.

Checks (the criteria of test_thermal3d_high_contrast.py): nodal temperature <= 1e-10 x 40 K; each
face reaction and the contact heat rate within 1e-10 Q of their series values with the hot face
positive; their sum within 1e-10 x 2Q; element flux within 1e-8 Q; the balance gate. A hidden sink of
1e-6 of the stiffness diagonal is still refused.

Ends held by convection h_a (1e2 or 1e8 W/(m2 K)) to 300 K and 340 K instead, on one end or both:
the series resistance gains 1/h_a per convective end. Before, 27 of these 72 cases failed: 24 were
refused at the heat balance (every h_a = 1e8 case with a convective end on a body of conductivity
1, or of either body when the convective end is the cold one, and r = 1e8 with h = 1e2 at h_a =
1e2), and with the cold end fixed at h_a = 1e2, r >= 1e4 and 8 elements, the face rates were up to
1.7e-10 of Q off (element flux 1.6e-9). A region at the reference of a convective end cannot carry
both the solid and that end. Now a solve whose rounding bound reaches 1e-12 of the heat rates, or that
is refused with a finite temperature, is repeated once with the convection-dominated nodes in regions
of their own and every region without a prescribed value at its conductance-weighted mean
temperature; all 72 meet the criteria.
"""

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin.thermal3d as thermal3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

CONTACT = ("left_x1", "right_x0")
TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q
FLUX = 1e-8                         # relative to Q


def bodies(n):
    left = box_mesh(0.5, 1.0, 1.0, n // 2, n, n)
    right = box_mesh(0.5, 1.0, 1.0, n // 2, n, n)
    nodes = right.nodes.copy()
    nodes[:, 0] += 0.5
    shift = left.num_nodes
    faces = {"left_" + tag: tris for tag, tris in left.tagged_faces.items()}
    faces.update({"right_" + tag: tris + shift for tag, tris in right.tagged_faces.items()})
    return Mesh3D(np.vstack([left.nodes, nodes]), np.vstack([left.tets, right.tets + shift]),
                  regions=np.repeat([0, 1], [left.num_tets, right.num_tets]), region_names=["left", "right"],
                  tagged_faces=faces)


def ends(mesh):
    fixed = {int(node): 300.0 for node in mesh.boundary["left_x0"]}
    fixed.update({int(node): 340.0 for node in mesh.boundary["right_x1"]})
    return fixed


@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_two_solids_in_contact_match_the_series_resistance(n, ratio, h):
    mesh = bodies(n)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio},
                                prescribed_temperature=ends(mesh), thermal_contact_conductance={CONTACT: h})
    Q = 40.0 / (0.5 + 1.0 / h + 0.5 / ratio)
    x = mesh.nodes[:, 0]
    T = 340.0 - Q * (1 - x) / ratio
    left = np.unique(mesh.tets[mesh.regions == 0])
    T[left] = 300.0 + Q * x[left]
    assert np.max(np.abs(heat.temperature - T)) <= TEMPERATURE
    hot = heat.reaction_heat_rate[mesh.boundary["right_x1"]].sum()
    cold = heat.reaction_heat_rate[mesh.boundary["left_x0"]].sum()
    leaving_left = heat.contact_heat_rate[mesh.boundary["left_x1"]].sum()      # positive out of that side
    assert hot > 0 > cold
    assert abs(hot - Q) <= RATE * Q and abs(cold + Q) <= RATE * Q
    assert abs(leaving_left + Q) <= RATE * Q
    assert abs(hot + cold) <= RATE * 2 * Q
    assert np.max(np.abs(heat.heat_flux[:, 0] + Q)) <= FLUX * Q
    assert heat.relative_conservation_residual <= 1e-10


def held(mesh, ends, h_a):
    fixed, convection = {}, {}
    for end, tag, ambient in zip(ends, ("left_x0", "right_x1"), (300.0, 340.0)):
        if end == "fixed":
            fixed.update({int(node): ambient for node in mesh.boundary[tag]})
        else:
            convection[tag] = (h_a, ambient)
    return fixed, convection


@pytest.mark.parametrize("h", [1e2, 1e8])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
@pytest.mark.parametrize("h_a", [1e2, 1e8])
@pytest.mark.parametrize("ends", [("convection", "convection"), ("fixed", "convection"), ("convection", "fixed")])
def test_two_solids_in_contact_held_by_convection_match_the_series_resistance(ends, h_a, n, ratio, h):
    mesh = bodies(n)
    fixed, convection = held(mesh, ends, h_a)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio}, prescribed_temperature=fixed,
                                convection=convection, thermal_contact_conductance={CONTACT: h})
    cold, hot = (1.0 / h_a if end == "convection" else 0.0 for end in ends)
    Q = 40.0 / (cold + 0.5 + 1.0 / h + 0.5 / ratio + hot)
    x = mesh.nodes[:, 0]
    T = 340.0 - Q * hot - Q * (1 - x) / ratio
    left = np.unique(mesh.tets[mesh.regions == 0])
    T[left] = 300.0 + Q * cold + Q * x[left]
    assert np.max(np.abs(heat.temperature - T)) <= TEMPERATURE

    def into_body(tag):       # reaction where held, the convective heat rate into the body where convective
        nodes = mesh.boundary[tag]
        return (heat.reaction_heat_rate[nodes] - heat.outward_convective_heat_rate[nodes]).sum()

    hot_rate, cold_rate = into_body("right_x1"), into_body("left_x0")
    leaving_left = heat.contact_heat_rate[mesh.boundary["left_x1"]].sum()
    assert hot_rate > 0 > cold_rate
    assert abs(hot_rate - Q) <= RATE * Q and abs(cold_rate + Q) <= RATE * Q
    assert abs(leaving_left + Q) <= RATE * Q
    assert abs(hot_rate + cold_rate) <= RATE * 2 * Q
    assert np.max(np.abs(heat.heat_flux[:, 0] + Q)) <= FLUX * Q
    assert heat.relative_conservation_residual <= 1e-10


def test_a_non_conservative_contact_system_is_still_refused(monkeypatch):
    assemble = thermal3d._assemble_stiffness_3d

    def leaky(mesh, k):
        stiffness = assemble(mesh, k).tocsr()
        return stiffness + sp.diags(1e-6 * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(thermal3d, "_assemble_stiffness_3d", leaky)
    mesh = bodies(4)
    with pytest.raises(ValueError, match="heat balance"):
        solve_steady_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": 1e8},
                             prescribed_temperature=ends(mesh), thermal_contact_conductance={CONTACT: 1e2})
