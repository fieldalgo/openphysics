# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The liquid fraction of an isothermal change is read from the enthalpy, not from the rounded temperature.

A node one unit in the last place above the top of an isothermal plateau has a temperature that rounds to the melting
temperature itself. Its liquid fraction must be 1 (and 0 just below the bottom), as the enthalpy says: before the
repair it was 0, because off the plateau f was set by T > T_m (found by the 3D document kind's closed-form K2 check,
an insulated box melted by a uniform source to exactly the latent heat).
"""
import numpy as np

from galerkin._phase_change_regions import NodeLaw, RegionLaw
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.phase_change3d import solve_phase_change_heat_3d
from galerkin.phase_change import solve_phase_change_heat, solve_phase_change_heat_regions

TM = 273.15
WATER = {"thermal_conductivity": 0.55, "volumetric_heat_capacity": 4e6, "volumetric_latent_heat": 3e8,
         "solidus_temperature": TM, "liquidus_temperature": TM}


def _node_law():
    law = RegionLaw("water", WATER, 0.0)
    return law, NodeLaw([law], np.ones((1, 4)))


def test_a_node_just_above_the_plateau_is_liquid_and_just_below_is_solid():
    law, node = _node_law()
    bottom, top = node.Hlo[0, 0], node.Hhi[0, 0]
    H = np.array([np.nextafter(top, np.inf), np.nextafter(bottom, -np.inf), top, 0.5 * (bottom + top)])
    T, _ = node.temperature(H)
    assert T[0] == TM and T[1] == TM                 # both round to the melting temperature itself
    f = node.fractions(H, T)[0]
    assert f.tolist() == [1.0, 0.0, 1.0, 0.5]


#: a large capacity, so that a few ulp of enthalpy past the plateau move T by less than half an ulp of T_m
DENSE = dict(WATER, volumetric_heat_capacity=1e9)


def _insulated(n_extra_ulp=2):
    """An insulated body melted by a uniform source in one step from 1 mK below T_m to a few ulp past the plateau."""
    H0 = -1e9 * 1e-3
    top = 3e8
    for _ in range(n_extra_ulp):
        top = np.nextafter(top, np.inf)
    return dict(time=np.array([0.0, 1.0]), prescribed_temperature={}, heat_source_density=top - H0)


def _check(result):
    H, T, f = result.volumetric_enthalpy[-1], result.temperature[-1], result.liquid_fraction[-1]
    assert np.any((H > 3e8) & (T == TM)), "the case must put a node past the plateau at T_m exactly"
    expected = np.where(H >= 3e8, 1.0, np.where(H <= 0.0, 0.0, H / 3e8))
    assert np.array_equal(f, expected), (H - 3e8, T - TM, f)


def test_the_2d_solvers_report_the_fraction_of_the_enthalpy():
    mesh = rectangle_mesh(0.01, 0.01, 2, 2)
    common = dict(_insulated(), initial_temperature=np.full(mesh.num_nodes, TM - 1e-3))
    one = solve_phase_change_heat(mesh, thermal_conductivity=0.55, volumetric_heat_capacity=1e9,
                                  volumetric_latent_heat=3e8, solidus_temperature=TM, liquidus_temperature=TM,
                                  **common)
    _check(one)
    tagged = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                  regions=np.zeros(len(mesh.triangles), dtype=int), region_names=["domain"])
    _check(solve_phase_change_heat_regions(tagged, regions={"domain": DENSE}, **common))


def test_the_3d_solver_reports_the_fraction_of_the_enthalpy():
    mesh = box_mesh(0.01, 0.01, 0.01, 2, 2, 2)
    _check(solve_phase_change_heat_3d(mesh, regions={"domain": DENSE},
                                      initial_temperature=np.full(mesh.num_nodes, TM - 1e-3), **_insulated()))
