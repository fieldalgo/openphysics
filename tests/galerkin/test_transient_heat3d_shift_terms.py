# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_heat3d.uniform_shift_terms: the three sums of the system a transient 3D solve
integrates (free capacity 1^T M_FF 1, free convection 1^T H_FF 1, free-to-fixed conduction -1^T K_FD 1).

- They equal the sums over the matrices the solve itself receives (captured in one solve): bit for bit on the
  2 x 1 x 1 box here, where every sum is an exact integer; to rounding on other meshes, since the solve sums
  K + R and orders the fixed nodes as the prescribed dictionary does (36 distorted boxes with an unsorted
  dictionary, 2026-12-01: the fixed coupling within 2 units in the last place, the other two equal).
- Convection and fixed coupling are exactly 0.0 without convection or without a prescribed node.
- On one tetrahedron without prescribed nodes the free capacity is C V, and on the unit box C times its
  volume (independent check: the consistent P1 capacity matrix sums to C V per tetrahedron).
"""
import numpy as np
import pytest

import galerkin._thermal3d as internal
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_heat3d import solve_transient_heat_3d, uniform_shift_terms


def _inputs():
    box = box_mesh(2, 1, 1, 2, 1, 1)
    right = box.nodes[box.tets, 0].mean(axis=1) > 1
    mesh = Mesh3D(box.nodes, box.tets, regions=right.astype(int), region_names=["left", "right"],
                  tagged_faces=box.tagged_faces)
    x0 = np.unique(mesh.tagged_faces["x0"])
    return mesh, dict(thermal_conductivity={"left": 1., "right": 7.}, volumetric_heat_capacity={"left": 3., "right": 6.},
                      prescribed_temperature={int(n): 300. for n in x0}, convection={"x1": (20., 290.)})


@pytest.mark.parametrize("keep", [("prescribed_temperature",), ("convection",), ("prescribed_temperature", "convection"),
                                  ("prescribed_temperature", "convection on y0")])
def test_the_sums_are_those_of_the_matrices_the_solve_integrates(monkeypatch, keep):
    """Per-region conductivity and capacity throughout; with a fixed face, with convection, and with both. In the
    last case the convection face y0 shares the edge x = 0 with the fixed face x0, so a convection sum taken
    over every node, not over the free nodes, differs."""
    mesh, inputs = _inputs()
    if "convection on y0" in keep:
        inputs["convection"] = {"y0": (20., 290.)}
        keep = keep + ("convection",)
    for key in ("prescribed_temperature", "convection"):
        if key not in keep:
            inputs.pop(key)
    captured = []
    original = internal._integrate

    def capture(mesh_, times, steps, initial, reference, free, fixed, mass, stiffness, robin, *a, **k):
        captured.append((np.asarray(free), np.asarray(fixed), mass, stiffness, robin))
        return original(mesh_, times, steps, initial, reference, free, fixed, mass, stiffness, robin, *a, **k)
    monkeypatch.setattr(internal, "_integrate", capture)
    solve_transient_heat_3d(mesh, time=np.array([0., 1., 3.]), initial_temperature=np.full(mesh.num_nodes, 300.),
                            **inputs)
    (free, fixed, mass, stiffness, robin), = captured
    conductance = stiffness - robin
    expected = (float(mass[free][:, free].sum()), float(robin[free][:, free].sum()),
                -float(conductance[free][:, fixed].sum()))
    got = uniform_shift_terms(mesh, **inputs)
    assert got == expected
    if "convection on y0" in keep:
        assert float(robin.sum()) != expected[1]           # the free-node restriction matters here
    assert got[0] > 0
    assert (got[1] > 0) == ("convection" in keep) and (got[2] > 0) == ("prescribed_temperature" in keep)


def test_without_convection_or_prescribed_nodes_the_other_two_are_exactly_zero():
    mesh, inputs = _inputs()
    capacity, convection, coupling = uniform_shift_terms(mesh, thermal_conductivity=inputs["thermal_conductivity"],
                                                         volumetric_heat_capacity=inputs["volumetric_heat_capacity"])
    assert (convection, coupling) == (0.0, 0.0)
    assert capacity == pytest.approx(3. * 1. + 6. * 1., rel=1e-14)   # C V of the two unit cubes


def test_one_tetrahedron_has_the_capacity_c_v():
    nodes = np.vstack((np.zeros(3), np.eye(3)))
    mesh = Mesh3D(nodes, [[0, 1, 2, 3]])
    capacity, convection, coupling = uniform_shift_terms(mesh, thermal_conductivity=2.,
                                                         volumetric_heat_capacity=12.)
    assert capacity == pytest.approx(12. / 6., rel=1e-15) and (convection, coupling) == (0.0, 0.0)


def test_a_zero_coefficient_convection_adds_nothing():
    mesh, inputs = _inputs()
    inputs["convection"] = {"x1": (0., 290.)}
    assert uniform_shift_terms(mesh, **inputs)[1] == 0.0
