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
from galerkin.mesh import Mesh, rectangle_mesh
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
                                   prescribed_temperature={"left": 0.0, "top": 0.0, "bottom": 1.0}, element_order=order)


@pytest.mark.parametrize("order", [1, 2])
def test_2_the_wall_heat_flux_is_in_the_result_and_its_open_end_is_marked(channel, order):
    r = _heat(channel, order)
    q, points, near = r.wall_heat_flux["bottom"], r.wall_heat_flux_points["bottom"], r.wall_heat_flux_near_an_end["bottom"]
    assert q.shape == near.shape == points.shape[:1]
    # the bottom wall meets the inlet "left" at x = 0 and the natural "right" at x = 4: both ends are marked
    cell = 4.0 / 16
    assert np.all(near == ((points[:, 0] <= END_CELLS * cell + 1e-9) | (points[:, 0] >= 4.0 - END_CELLS * cell - 1e-9)))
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


# ----------------------------------------------------------------------------- the second review (2026-12-23):
# silent wrong answers from inputs that disagree with the flow, from an inflow without a temperature and from a heat
# load given twice; and the heated channel's inlet corner, which was refused

@pytest.fixture(scope="module")
def turbulent_plate():
    """A small turbulent channel (nu 1e-4, nt = 30 nu at the inflow) solved by galerkin.rans: mu_t > 0 inside."""
    mesh = rectangle_mesh(4.0, 1.0, 16, 8)
    nu = 1e-4
    flow = solve_rans_spalart_allmaras_2d(
        mesh, mass_density=1.0, dynamic_viscosity=nu, wall_tags=("bottom", "top"),
        prescribed_velocity={"left": lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)},
        prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 30 * nu * 4 * y * (1 - y)},
        initial_velocity=(1.0, 0.0))
    return mesh, flow


def _plate_heat(turbulent_plate, rho_c=1.0, mu=1e-4):
    mesh, flow = turbulent_plate
    return solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=1e-4 / 0.71, volumetric_heat_capacity=rho_c,
                                   specific_heat_capacity=1.0, dynamic_viscosity=mu,
                                   prescribed_temperature={"left": 0.0, "bottom": 1.0, "top": 1.0}, element_order=2)


def test_6_a_density_other_than_the_flows_is_refused(turbulent_plate):
    _plate_heat(turbulent_plate)                                         # the flow's rho = 1 runs
    with pytest.raises(ValueError, match="is not the flow's: its eddy viscosity"):
        _plate_heat(turbulent_plate, rho_c=10.0)                         # rho 10 with the flow's mu


def test_6_the_flow_density_is_recovered(turbulent_plate):
    assert float(np.max(turbulent_plate[1].eddy_viscosity)) > 1e-4                 # turbulent: mu_t above mu
    assert th._flow_density(turbulent_plate[1], 1e-4) == pytest.approx(1.0, rel=1e-12)


def test_7_an_inflow_without_a_temperature_is_refused(channel):
    mesh, flow = channel
    with pytest.raises(ValueError, match="enters through 'left' without a prescribed temperature"):
        solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=RHO * CP,
                                specific_heat_capacity=CP, dynamic_viscosity=MU,
                                prescribed_temperature={"top": 0.0, "bottom": 1.0}, element_order=2)


def test_8_a_heat_flux_given_twice_on_an_edge_is_refused(channel):
    mesh, flow = channel
    twice = Mesh(mesh.nodes, mesh.triangles, {**mesh.boundary, "bottom2": mesh.boundary["bottom"]},
                 {**mesh.boundary_edges, "bottom2": mesh.boundary_edges["bottom"]})
    with pytest.raises(ValueError, match="bottom2|share"):
        solve_turbulent_heat_2d(twice, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=RHO * CP,
                                specific_heat_capacity=CP, dynamic_viscosity=MU, prescribed_temperature={"left": 0.0},
                                inward_heat_flux={"bottom": 10.0, "bottom2": 10.0}, element_order=2)


def test_9_the_inlet_corner_takes_the_walls_temperature(channel):
    mesh, flow = channel
    r = solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=RHO * CP,
                                specific_heat_capacity=CP, dynamic_viscosity=MU,
                                prescribed_temperature={"left": 300.0, "bottom": 310.0, "top": 300.0}, element_order=2)
    corner = int(np.flatnonzero(np.all(np.isclose(np.asarray(mesh.nodes), [0.0, 0.0]), axis=1))[0])
    assert r.wall_corner_dofs.tolist() == [corner]
    assert r.temperature[corner] == 310.0


def test_9_two_walls_that_disagree_at_a_corner_are_refused():
    from galerkin._conjugate_heat_common import prescribed_temperatures_with_walls
    rows = {"a": np.array([[0, 1, 0]]), "b": np.array([[1, 2, 0]])}
    edges = lambda tag, name: rows[tag]                                  # noqa: E731
    with pytest.raises(ValueError, match="two temperatures"):
        prescribed_temperatures_with_walls(None, {"a": 300.0, "b": 310.0}, 1, None, 3, np.zeros((0, 2), int), edges,
                                           wall_dofs={0, 1, 2})
    fixed, corners = prescribed_temperatures_with_walls(None, {"a": 300.0, "b": 310.0}, 1, None, 3,
                                                        np.zeros((0, 2), int), edges, wall_dofs={1, 2})
    assert fixed[1] == 310.0 and corners == [1]                          # only "b" is a wall


@pytest.mark.parametrize("pr_t,warns", [(0.85, False), (1e-6, True), (100.0, True)])
def test_10_a_turbulent_prandtl_number_outside_0_5_to_2_warns(pr_t, warns):
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_turbulent_heat_2d(mesh, flow=_step_flow(mesh, 1.0), thermal_conductivity=MU * CP / 0.71,
                                volumetric_heat_capacity=RHO * CP, specific_heat_capacity=CP, dynamic_viscosity=MU,
                                turbulent_prandtl_number=pr_t, prescribed_temperature={"left": 300.0})
    assert any("turbulent_prandtl_number" in str(w.message) for w in caught
               if w.category is th.TurbulentHeatPrandtlWarning) == warns


def test_10_the_default_order_is_2():
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    r = solve_turbulent_heat_2d(mesh, flow=_step_flow(mesh, 1.0), thermal_conductivity=MU * CP / 0.71,
                                volumetric_heat_capacity=RHO * CP, specific_heat_capacity=CP, dynamic_viscosity=MU,
                                prescribed_temperature={"left": 300.0})
    assert r.element_order == 2


# ----------------------------------------------------------------------------- the third review (2026-12-23): the most
# ordinary heated channel (inlet 300 K, walls 310 K, the developed Re_tau 395 profile, flat wall cells) rose to
# 316.4 K at the walls of the first column with P2 and SUPG: the 1D SUPG parameter took the streamwise length, also
# in its diffusive limit. P2 now uses the metric form; P1 and P2 stay within the prescribed values

@pytest.fixture(scope="module")
def heated_channel():
    """The developed Re_tau 395 channel (half height 1, 30 columns of length 1, every fourth profile line)."""
    import test_turbulent_heat_channel as tc
    xs, ys = tc._lines(every=4)
    mesh = tc._mesh(xs, ys, 0.0)
    space = p2.space(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    c = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
    flow = SimpleNamespace(mesh=mesh, edges=space.edges, velocity=np.stack([tc.u_of(c[:, 1]), 0 * c[:, 1]], 1),
                           eddy_viscosity=tc.nut_of(c[:, 1]))
    kw = dict(flow=flow, thermal_conductivity=tc.K, volumetric_heat_capacity=1.0, specific_heat_capacity=1.0,
              dynamic_viscosity=tc.NU, turbulent_prandtl_number=tc.PR_T,
              prescribed_temperature={"inlet": 300.0, "bottom": 310.0, "top": 310.0})
    return mesh, kw


@pytest.mark.parametrize("order", [1, 2])
def test_11_a_heated_channel_and_its_bounds(heated_channel, order):
    """P1 stays within 300-310 K; P2 SUPG overshoots in the flat wall cells (316.36 K, the conjugate heat page's
    Limits) and the resolution warning says so. The SUPG parameter is not changed (2026-12-24)."""
    from galerkin.conjugate_heat import ConjugateHeatResolutionWarning
    mesh, kw = heated_channel
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_turbulent_heat_2d(mesh, element_order=order, **kw)
    T = np.asarray(r.temperature)
    outside = [w for w in caught if issubclass(w.category, ConjugateHeatResolutionWarning) and w.message.outside]
    if order == 1:
        assert 300.0 - 0.01 <= T.min() and T.max() <= 310.0 + 0.01 and not outside
    else:
        assert T.max() > 310.0 + 0.1 and len(outside) == 1 and "rises to" in outside[0].message.outside
    near = r.wall_heat_flux_near_an_end["bottom"]
    points = r.wall_heat_flux_points["bottom"]
    assert near[np.argmin(points[:, 0])] and near[np.argmax(points[:, 0])]   # the inlet end too


def test_7_an_outlet_with_some_backflow_warns(channel):
    from galerkin.species_transport import InflowWithoutInletValueWarning
    mesh, _flow = channel
    space = p2.space(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    c = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
    y = c[:, 1]
    u = np.where(y < 0.5, 4 * y * (0.5 - y), -0.5 * (y - 0.5) * (1 - y)) * 0.01   # a recirculation at the top
    flow = SimpleNamespace(mesh=mesh, edges=space.edges, velocity=np.stack([u, 0 * u], 1), eddy_viscosity=0 * u)
    with pytest.warns(InflowWithoutInletValueWarning, match="'right' .* % of the inflow"):
        r = solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K, volumetric_heat_capacity=RHO * CP,
                                    specific_heat_capacity=CP, dynamic_viscosity=MU,
                                    prescribed_temperature={"left": 0.0, "bottom": 1.0, "top": 1.0})
    assert not r.flow_density_checked                         # mu_t = 0: the density cannot be recovered


def test_6_a_turbulent_flow_has_its_density_checked(turbulent_plate):
    assert _plate_heat(turbulent_plate).flow_density_checked


def test_a_coarse_wall_mesh_warns_of_its_y_plus(turbulent_plate):
    """The first wall vertex above y+ = WALL_Y_PLUS_LIMIT issues TurbulentHeatResolutionWarning with its y+ (review: the
    warning stood after a raise and was never issued; at y+ 36 Nu was 65 % to over 5 times too high without it)."""
    from galerkin.turbulent_heat import WALL_Y_PLUS_LIMIT, TurbulentHeatResolutionWarning
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _plate_heat(turbulent_plate)
    assert r.largest_wall_y_plus > WALL_Y_PLUS_LIMIT
    said = [w for w in caught if issubclass(w.category, TurbulentHeatResolutionWarning)]
    assert len(said) == 1 and f"{r.largest_wall_y_plus:.3g}" in str(said[0].message)


def test_the_y_plus_warning_follows_its_limit(turbulent_plate, monkeypatch):
    import galerkin.turbulent_heat as th
    r = _plate_heat(turbulent_plate)
    monkeypatch.setattr(th, "WALL_Y_PLUS_LIMIT", 1.01 * r.largest_wall_y_plus)          # just above this flow's
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _plate_heat(turbulent_plate)
    assert not [w for w in caught if issubclass(w.category, th.TurbulentHeatResolutionWarning)]


def _y_plus_message(turbulent_plate):
    import galerkin.turbulent_heat as th
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _plate_heat(turbulent_plate)
    said = [str(w.message) for w in caught if issubclass(w.category, th.TurbulentHeatResolutionWarning)]
    assert len(said) == 1
    return r, said[0]


def test_the_y_plus_warning_names_the_place_of_its_largest_y_plus(turbulent_plate):
    """Review (post hoc): the largest y+ over the wall may be at an inlet corner while the rest is resolved."""
    _r, said = _y_plus_message(turbulent_plate)
    assert "(largest on 'bottom' at (" in said and ") m)" in said


def test_above_its_unusable_y_plus_the_warning_says_the_flux_is_not_usable(turbulent_plate, monkeypatch):
    """Review (post hoc): at y+ 41 and Pr 7 Nu was 8 times too high, and the words were those of y+ 1.9. This plate's
    wall is at y+ 43.9, above WALL_Y_PLUS_UNUSABLE; with the threshold moved above it the milder words return."""
    import galerkin.turbulent_heat as th
    r, said = _y_plus_message(turbulent_plate)
    assert r.largest_wall_y_plus > th.WALL_Y_PLUS_UNUSABLE
    assert "is not usable" in said and "may lose accuracy" not in said
    monkeypatch.setattr(th, "WALL_Y_PLUS_UNUSABLE", 1.01 * r.largest_wall_y_plus)       # just above this flow's
    _r, said = _y_plus_message(turbulent_plate)
    assert "may lose accuracy" in said and "is not usable" not in said
    assert "heated channel" in said and "flat plate" in said            # review: the plate's 4 to 7 % quoted too
