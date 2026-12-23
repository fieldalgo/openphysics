# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Faults found by the independent review of the turbulent heat module (2026-12-23), with the cases that showed them.

1. The added conductivity c_p mu_t / Pr_t was the quadratic interpolant of nodal values >= 0, which undershoots
   where mu_t rises steeply: the total conductivity went negative inside elements and the temperature left its
   bounds. Below 0 it is now cut, value and gradient.
2. The wall heat flux was not in the result, and the values near an open end of a heated wall, which oscillate,
   were not marked.
3. A dynamic_viscosity other than the flow's was accepted and changed the Stanton number.
4. The Prandtl warning spoke of liquid metals for Pr = 7.
5. Refusals about the flow named "the prescribed_velocity result", an argument this function does not have.
"""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

import galerkin._electrostatics_p2 as p2
import galerkin.turbulent_heat as th
from galerkin.mesh import rectangle_mesh
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.turbulent_heat import END_CELLS, solve_turbulent_heat_2d

pytestmark = [pytest.mark.filterwarnings("ignore::galerkin.turbulent_heat.TurbulentHeatExperimentalWarning"),
              pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")]

MU, CP, K, RHO = 1.8e-5, 1005.0, 0.025, 1.2


def _step_flow(mesh, ratio):
    """No velocity; mu_t = ratio mu above y = 0.6 at the P2 nodes, 0 below: the vertices of the row at 0.625 carry
    it while the midpoints below them do not, so the quadratic interpolant undershoots."""
    space = p2.space(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    c = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
    return SimpleNamespace(mesh=mesh, edges=space.edges, velocity=np.zeros((len(c), 2)),
                           eddy_viscosity=np.where(c[:, 1] > 0.6, ratio * MU, 0.0))


@pytest.mark.parametrize("ratio", [30, 100, 300])
def test_1_a_steep_eddy_viscosity_keeps_the_temperature_in_its_bounds(ratio):
    mesh = rectangle_mesh(1.0, 1.0, 8, 8)
    r = solve_turbulent_heat_2d(mesh, flow=_step_flow(mesh, ratio), thermal_conductivity=K,
                                volumetric_heat_capacity=RHO * CP, specific_heat_capacity=CP, dynamic_viscosity=MU,
                                prescribed_temperature={"bottom": 0.0, "top": 1.0}, element_order=2)
    T = np.asarray(r.temperature)
    assert -1e-9 <= T.min() and T.max() <= 1 + 1e-9          # without the cut: up to 1.59 (ratio 30)


@pytest.fixture(scope="module")
def channel():
    """A laminar air channel (4 m x 1 m, Poiseuille inflow, natural outlet) solved by galerkin.rans."""
    mesh = rectangle_mesh(4.0, 1.0, 16, 8)
    flow = solve_rans_spalart_allmaras_2d(
        mesh, mass_density=RHO, dynamic_viscosity=MU, wall_tags=("bottom", "top"),
        prescribed_velocity={"left": lambda x, y: np.stack([0.06 * y * (1 - y), 0 * y], axis=-1)},
        prescribed_spalart_allmaras_working_variable={"left": 0.0}, initial_velocity=(0.01, 0.0))
    return mesh, flow


def _heat(channel, order=2, mu=MU, k=K):
    mesh, flow = channel
    return solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=k, volumetric_heat_capacity=RHO * CP,
                                   specific_heat_capacity=CP, dynamic_viscosity=mu,
                                   prescribed_temperature={"top": 0.0, "bottom": 1.0}, element_order=order)


@pytest.mark.parametrize("order", [1, 2])
def test_2_the_wall_heat_flux_is_in_the_result_and_its_open_end_is_marked(channel, order):
    r = _heat(channel, order)
    q, points, near = r.wall_heat_flux["bottom"], r.wall_heat_flux_points["bottom"], r.wall_heat_flux_near_an_end["bottom"]
    assert q.shape == near.shape == points.shape[:1]
    # the bottom wall meets the natural "left" and "right" at both ends: both are open
    cell = 4.0 / 16
    assert np.all(near == ((points[:, 0] <= END_CELLS * cell + 1e-9) | (points[:, 0] >= 4.0 - END_CELLS * cell - 1e-9)))
    assert not r.wall_heat_flux_near_an_end["top"].all()
    # the flux balances the reactions: int q ds over the wall equals their sum
    reaction = np.asarray(r.reaction_heat_rate_per_depth)
    total = float(np.sum(reaction[np.unique(_wall_dofs(channel[0], order))]))
    integral = _integral(channel[0], q, points, order)
    assert integral == pytest.approx(total, rel=1e-10)
    assert np.all(q > 0)                                     # the hot wall heats the fluid


def _wall_dofs(mesh, order):
    edges = np.asarray(mesh.boundary_edges["bottom"], dtype=int).reshape(-1, 2)
    if order == 1:
        return edges.ravel()
    space = p2.space(mesh)
    mids = [space.edge_dof[(min(a, b), max(a, b))] for a, b in edges.tolist()]
    return np.concatenate([edges.ravel(), mids])


def _integral(mesh, q, points, order):
    """int q ds along the bottom wall with q the P1 or P2 interpolant of the values at the points."""
    x = points[:, 0]
    o = np.argsort(x)
    x, q = x[o], q[o]
    if order == 1:
        return float(np.trapezoid(q, x))
    a, m, b = x[0:-1:2], q[1::2], x[2::2]
    return float(np.sum((b - a) / 6 * (q[0:-1:2] + 4 * m + q[2::2])))


def test_3_a_viscosity_other_than_the_flows_is_refused(channel):
    with pytest.raises(ValueError, match="is not the flow's"):
        _heat(channel, mu=10 * MU, k=10 * K)                  # the same Pr: only the wall shear tells
    _heat(channel)                                            # the flow's own viscosity runs


@pytest.mark.parametrize("k,word,other", [(50.0, "liquid metals", "water"), (0.0026, "water or oils", "liquid metals")])
def test_4_the_prandtl_warning_names_the_right_fluids(k, word, other):
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_turbulent_heat_2d(mesh, flow=_step_flow(mesh, 1.0), thermal_conductivity=k,
                                volumetric_heat_capacity=RHO * CP, specific_heat_capacity=CP, dynamic_viscosity=MU,
                                prescribed_temperature={"left": 300.0})
    text = " ".join(str(w.message) for w in caught if w.category is th.TurbulentHeatPrandtlWarning)
    assert word in text and other not in text


def test_5_refusals_name_the_flow():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    other = rectangle_mesh(1.0, 1.0, 3, 3)
    flow = _step_flow(other, 1.0)
    with pytest.raises(ValueError, match="^flow's mesh is not a sub-mesh"):
        solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=RHO * CP,
                                specific_heat_capacity=CP, dynamic_viscosity=MU, prescribed_temperature={"left": 0.0})
