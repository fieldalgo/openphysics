"""galerkin.mhd and galerkin.mhd3d against registered gates (lab study openphysics-galerkin-inductionless-mhd, stage 2).

The study's script ran every registered case; the finest manufactured meshes, the long channel and the full 3D duct are
recorded there and in the documentation, or marked slow here.
"""
import warnings

import mhd_cases as cases
import numpy as np
import pytest
from scipy.sparse import csc_array

from galerkin import _mhd_common as common
from galerkin import mhd, mhd3d
from galerkin._mhd_layers import impermeable
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.mhd import MhdConvergenceError, MhdLayerWarning, solve_mhd_flow
from galerkin.mhd3d import solve_mhd_flow_3d
from galerkin.mhd_duct import rectangular_duct_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes import solve_stokes
from refsol.mhd_duct import hartmann_channel, mhd_duct

WALLS = {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}


def orders(coarse, fine):
    return np.log2(np.array(coarse)/fine)


def wall_lines(ha, refinements=0):
    mesh = rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=ha, field_axis="y", refinements=refinements)
    return np.unique(np.round(mesh.nodes[:, 1], 14))


def quiet(solver, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", MhdLayerWarning)
        return solver(*args, **kwargs)


def lid(x, y):
    return np.stack([16*x**2*(1-x)**2, 0*x], axis=-1)


CAVITY = {"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0), "top": lid}


# -- F1 -----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("normal", [False, True])
def test_f1_orders_in_the_plane(normal):
    u, p, j = orders(cases.manufactured_plane(8, normal), cases.manufactured_plane(16, normal))
    assert u >= 2.7 and p >= 1.8 and j >= 1.8


def test_f1_orders_in_3d():
    """With the prescribed potential interpolated at the face corners the velocity fell to second order."""
    u, p, j = orders(cases.manufactured_cube(2), cases.manufactured_cube(4))
    assert u >= 2.7 and p >= 1.8 and j >= 1.8


# -- F2, F4 -------------------------------------------------------------------------------------------------------

def channel(ha, closed, refinements=1, **extra):
    """The relative error of the velocity and the result, driven by the exact tractions at both ends."""
    profile, slope = cases.hartmann(ha, closed)
    mesh = cases.grid(np.linspace(0, 1, 3), wall_lines(ha, refinements))
    traction = {"left": lambda x, y: np.stack([1+0*y, -slope(y)], axis=-1),
                "right": lambda x, y: np.stack([0*y, slope(y)], axis=-1)}
    arguments = dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0, prescribed_velocity=WALLS,
                     magnetic_flux_density=(0.0, float(ha), 0.0), traction=traction,
                     spanwise_electric_field=0.0 if closed else None)
    flow = quiet(solve_mhd_flow, mesh, **{**arguments, **extra})
    y = np.concatenate([mesh.nodes, mesh.nodes[flow.edges].mean(axis=1)])[:, 1]
    gap = flow.velocity-np.column_stack([profile(y), 0*y])
    return np.abs(gap).max()/profile(0.0), flow


@pytest.mark.parametrize("ha", [10, 100])
@pytest.mark.parametrize("closed", [False, True])
def test_f2_hartmann_flow(ha, closed):
    """The registered mesh misses the gate of 1e-3 (1.2e-3 to 1.6e-3, recorded as not met); refined once it holds."""
    error, flow = channel(ha, closed)
    assert error <= 1e-3 and flow.power_imbalance <= 1e-8
    assert channel(ha, closed, 0)[0] <= 1.7e-3
    current = flow.mesh.areas()@flow.current_density
    assert np.all(current[:2] == 0)
    if closed:
        assert flow.spanwise_electric_field == 0 and current[2] > 0            # B along +y, flow along +x: J along +z
        assert flow.inward_electric_power_per_depth == 0
    else:
        mean = flow.volumetric_flow_rate_per_depth["right"]/2
        assert flow.spanwise_electric_field == pytest.approx(-mean*ha, rel=1e-9)
        assert abs(current[2]) <= 1e-9*flow.mesh.areas()@abs(flow.current_density[:, 2])


def test_the_exact_channel_is_that_of_refsol():
    y = np.linspace(-1, 1, 21)
    for closed, wall in ((False, 0.0), (True, np.inf)):
        exact = hartmann_channel(position=y, length=2.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                                 magnetic_flux_density=30.0, pressure_gradient=1.0, wall_sheet_conductance=wall)
        np.testing.assert_allclose(cases.hartmann(30, closed)[0](y), exact.axial_velocity, atol=1e-15)


# -- F3, F5 -------------------------------------------------------------------------------------------------------

def conserved(solution):
    """Largest net current of a cell and jump of the normal current, over sigma max|u| max|B| times the largest face."""
    electric, field, (u, _p, trace, _history) = solution[-4], solution[-3], solution[-1]
    outward = electric.outward(electric.current(u, trace))
    d = electric.dimension
    speed = np.linalg.norm(u.reshape(d, -1), axis=0).max() if d == 2 else np.linalg.norm(u.reshape(-1, 3), axis=1).max()
    scale = electric.conductivity.max()*speed*abs(field).max()*np.linalg.norm(electric.area_normal, axis=2).max()
    jump = np.bincount(electric.trace_dofs.ravel(), outward.ravel(), electric.trace_size)
    for electrode in electric.electrodes:
        jump[electric.face_dofs(electrode.faces)] = 0
    return np.abs(outward.sum(axis=(1, 2))).max()/scale, np.abs(jump).max()/scale


def test_f3_f5_a_uniform_field_normal_to_an_insulated_plane_does_nothing():
    gaps = []
    for n in (8, 16):
        mesh = cases.square(n)
        arguments = dict(mass_density=1.0, prescribed_velocity=CAVITY)
        on, off = (cases.solve2(mesh, magnetic_flux_density=(0.0, 0.0, b), **arguments) for b in (20.0, 0.0))
        assert max(conserved(on)) <= 1e-10
        gaps.append(np.abs(on[-1][0]-off[-1][0]).max())
    assert np.log2(gaps[0]/gaps[1]) >= 1.8 and gaps[1] < 1e-4


def test_f5_the_spurious_velocity_at_high_hartmann_numbers_is_the_documented_one():
    mesh = cases.square(8)
    plain = cases.solve2(mesh, magnetic_flux_density=(0.0, 0.0, 0.0), prescribed_velocity=CAVITY)[-1][0]
    for ha, expected in ((200, 3.7e-3), (1000, 8.4e-3), (5000, 1.48e-2)):
        flow = cases.solve2(mesh, magnetic_flux_density=(0.0, 0.0, float(ha)), prescribed_velocity=CAVITY)[-1][0]
        assert np.abs(flow-plain).max() == pytest.approx(expected, rel=2e-2)


def test_f3_f4_f8_a_cavity_in_3d():
    mesh = cases.cube(2)
    walls = {**dict.fromkeys(cases.FACES, (0.0, 0.0, 0.0)),
             "z1": lambda p: np.column_stack([256*np.prod((p[:, :2]*(1-p[:, :2]))**2, axis=1), 0*p[:, 0], 0*p[:, 0]])}
    arguments = dict(mass_density=50.0, dynamic_viscosity=1.0, prescribed_velocity=walls)
    assert max(conserved(cases.solve3(mesh, magnetic_flux_density=(3.0, 4.0, 12.0), **arguments))) <= 1e-10
    flow = quiet(solve_mhd_flow_3d, mesh, electrical_conductivity=1.0, magnetic_flux_density=(3.0, 4.0, 12.0),
                 **arguments)
    assert flow.power_imbalance <= 1e-8 and flow.charge_imbalance <= 1e-10 and flow.joule_power > 0
    volumes = mesh.volumes()
    assert abs(volumes@flow.electric_potential) <= 1e-9*(volumes@abs(flow.electric_potential))
    plain = solve_navier_stokes_3d(mesh, **arguments)
    for sigma, field in ((1.0, (0.0, 0.0, 0.0)), (0.0, (3.0, 4.0, 12.0))):
        same = quiet(solve_mhd_flow_3d, mesh, electrical_conductivity=sigma, magnetic_flux_density=field, **arguments)
        np.testing.assert_allclose(same.velocity, plain.velocity, atol=1e-9)
        np.testing.assert_allclose(same.pressure, plain.pressure, atol=1e-9*np.abs(plain.pressure).max())


def test_f8_without_field_current_or_inertia_the_flow_is_the_plain_one():
    mesh = cases.square(10)
    inert = solve_navier_stokes(mesh, mass_density=50.0, dynamic_viscosity=1.0, prescribed_velocity=CAVITY)
    slow = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=CAVITY)
    for density, sigma, field, plain in ((0.0, 1.0, (0.0,)*3, slow), (50.0, 1.0, (0.0,)*3, inert),
                                         (50.0, 0.0, (0.0, 9.0, 0.0), inert), (50.0, 0.0, (0.0, 0.0, 9.0), inert)):
        flow = quiet(solve_mhd_flow, mesh, mass_density=density, dynamic_viscosity=1.0, electrical_conductivity=sigma,
                     magnetic_flux_density=field, prescribed_velocity=CAVITY)
        np.testing.assert_allclose(flow.velocity, plain.velocity, atol=1e-9)
        np.testing.assert_allclose(flow.pressure, plain.pressure, atol=1e-9*np.abs(plain.pressure).max())


# -- F6, F7, F9 ---------------------------------------------------------------------------------------------------

def duct_gradient(perfect, cells, along):
    """The pressure gradient in the middle half of a 3D duct with the exact profile of gradient 1 at both ends."""
    s = np.tanh(1.8*np.linspace(-1, 1, cells+1))/np.tanh(1.8)
    box = box_mesh(float(along), float(cells), float(cells), along, cells, cells)
    index = np.round(box.nodes).astype(int)
    nodes = np.column_stack([4*index[:, 0]/along, s[index[:, 1]], s[index[:, 2]]])
    mesh = cases.split_corners(Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces), cases.FACES)

    def profile(p):
        exact = mhd_duct(np.clip(p[:, 1:], -1, 1), length=(2.0, 2.0), dynamic_viscosity=1.0,
                         electrical_conductivity=1.0, magnetic_flux_density=20.0, pressure_gradient=1.0,
                         terms=2000, wall_sheet_conductance=(np.inf if perfect else 0.0, 0.0)).axial_velocity
        return np.column_stack([np.where(np.abs(p[:, 1:]).max(axis=1) < 1-1e-12, exact, 0.0), 0*exact, 0*exact])

    flow = quiet(solve_mhd_flow_3d, mesh, mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                 magnetic_flux_density=(0.0, 0.0, 20.0), floating_electrodes=(("z0",), ("z1",)) if perfect else (),
                 prescribed_velocity={**dict.fromkeys(cases.FACES, (0.0, 0.0, 0.0)), "x0": profile, "x1": profile})
    weight = np.zeros(cells+1)
    weight[:-1] += np.diff(s)/2
    weight[1:] += np.diff(s)/2
    grid = np.outer(weight, weight)[index[:, 1], index[:, 2]]/4
    mean = [np.sum((grid*flow.pressure[:len(index)])[index[:, 0] == k]) for k in (along//4, 3*along//4)]
    return (mean[0]-mean[1])/2, flow


def test_f6_a_3d_duct_with_perfect_hartmann_walls():
    gradient, flow = duct_gradient(True, 5, 4)
    assert abs(gradient-1) <= 2e-2
    assert flow.power_imbalance <= 1e-8 and flow.charge_imbalance <= 1e-10
    assert all(abs(i) <= 1e-10 for i in flow.reaction_current.values())


@pytest.mark.slow
@pytest.mark.parametrize("perfect", [False, True])
def test_f6_the_registered_3d_ducts(perfect):
    gradient, flow = duct_gradient(perfect, 8, 8)
    assert abs(gradient-1) <= 2e-2 and flow.power_imbalance <= 1e-8 and flow.charge_imbalance <= 1e-10


def parabola(x, y):
    return np.stack([1.5*(1-y**2), 0*y], axis=-1)


def falling_field(x, y):
    return np.stack([0*x, 50*(1-0.5*np.tanh(x-4)), 0*x], axis=-1)


def falling(cells=16):
    """F7: N = 100, a field that falls along the channel."""
    mesh = cases.flip_corners(cases.grid(np.linspace(0, 8, cells+1), wall_lines(75)))
    return mesh, dict(mass_density=25.0, magnetic_flux_density=falling_field,
                      prescribed_velocity={"left": parabola, **WALLS})


def test_f7_few_steps_at_a_large_interaction_parameter():
    mesh, arguments = falling()
    flow = quiet(solve_mhd_flow, mesh, dynamic_viscosity=1.0, electrical_conductivity=1.0, **arguments)
    assert flow.iteration_count <= 12 and flow.newton_residuals[-1] <= 1e-10 and flow.power_imbalance <= 1e-8
    again = quiet(solve_mhd_flow, mesh, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                  initial_velocity=flow.velocity, **arguments)
    assert again.iteration_count <= 2
    np.testing.assert_allclose(again.velocity, flow.velocity, atol=1e-9)


@pytest.mark.slow
def test_f9_a_parabola_develops_into_hartmann_flow():
    profile, slope = cases.hartmann(20, False)
    x, w = np.polynomial.legendre.leggauss(60)
    mean = w@profile(x)/2
    mesh = cases.flip_corners(cases.grid(np.linspace(0, 20, 41), wall_lines(20)))
    flow = solve_mhd_flow(mesh, mass_density=100.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                          magnetic_flux_density=(0.0, 20.0, 0.0), prescribed_velocity={"left": parabola, **WALLS},
                          traction={"right": lambda x, y: np.stack([0*y, slope(y)/mean], axis=-1)})
    on = np.abs(mesh.nodes[:, 0]-16) < 1e-9
    y = mesh.nodes[on, 1]
    assert np.abs(flow.velocity[:len(on)][on, 0]*mean-profile(y)).max() <= 5e-3*profile(0.0)


# -- injected faults ----------------------------------------------------------------------------------------------

def wrong(monkeypatch, name, change, module=mhd):
    """Apply ``change`` to every electric part of kind ``name`` after it is built."""
    kind = getattr(common, name)

    class Wrong(kind):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            change(self)
    monkeypatch.setattr(module, name, Wrong)


def reverse_ohm(e):
    e.uu, e.tu, e.emf = -e.uu, -e.tu, -e.emf


def reverse_force(e):
    e.uu, e.ut, e.load_u = -e.uu, -e.ut, -e.load_u


def reverse_both(e):
    reverse_ohm(e)
    reverse_force(e)


def force_without_conductivity(e):
    e.uu, e.ut = e.uu/7, e.ut/7


@pytest.mark.parametrize("change", [reverse_ohm, reverse_force, force_without_conductivity])
def test_a_wrong_coupling_is_caught(monkeypatch, change):                                    # 1, 2, 3
    """In the channel with a conductivity of 7, at Hartmann number 10, by F2 and the balance F4."""
    arguments = dict(electrical_conductivity=7.0, magnetic_flux_density=(0.0, 10/np.sqrt(7), 0.0))
    good, flow = channel(10, False, **arguments)
    assert good <= 1e-3 and flow.power_imbalance <= 1e-8
    wrong(monkeypatch, "SpanwiseField", change)
    try:
        error, flow = channel(10, False, **arguments)
    except (ValueError, MhdConvergenceError):
        return
    assert not error <= 1e-3 and not flow.power_imbalance <= 1e-8


@pytest.mark.parametrize("change", [reverse_ohm, reverse_force, reverse_both])
@pytest.mark.parametrize("space", [False, True])
def test_a_wrong_sign_with_a_potential_is_caught(monkeypatch, change, space):
    """In the plane with a normal field and in 3D by F1: the error of the velocity, pressure or current does not fall.

    F3, F4 and F6 do not see both signs reversed together, which is the field reversed; F1 has a prescribed potential
    and a source in Ohm's law.
    """
    wrong(monkeypatch, "PotentialTrace", change, mhd3d if space else mhd)
    errors = ((cases.manufactured_cube(2), cases.manufactured_cube(3)) if space else
              (cases.manufactured_plane(8, True), cases.manufactured_plane(16, True)))
    u, p, j = np.log(np.array(errors[0])/errors[1])/np.log(1.5 if space else 2)
    assert not u >= 2.7 and not p >= 1.8


def test_both_signs_reversed_change_the_sign_of_the_spanwise_field(monkeypatch):
    """The flow and the power are then right; only the sign that F2 asserts for the spanwise field sees it."""
    good = channel(10, False)[1]
    wrong(monkeypatch, "SpanwiseField", reverse_both)
    error, bad = channel(10, False)
    assert error <= 1e-3 and bad.power_imbalance <= 1e-8
    assert bad.spanwise_electric_field == pytest.approx(-good.spanwise_electric_field, rel=1e-9)
    assert good.spanwise_electric_field < 0


def test_a_current_without_the_potential_is_caught(monkeypatch):                             # 10
    def change(e):
        e.current = lambda u, trace: type(e).current(e, u, 0*trace)
    assert max(conserved(cases.solve2(cases.square(8), magnetic_flux_density=(0.0, 0.0, 20.0),
                                      prescribed_velocity=CAVITY))) <= 1e-10
    wrong(monkeypatch, "PotentialTrace", change)
    assert max(conserved(cases.solve2(cases.square(8), magnetic_flux_density=(0.0, 0.0, 20.0),
                                      prescribed_velocity=CAVITY))) > 1e-10


def test_a_wrong_face_orientation_is_caught(monkeypatch):                                    # 11
    table = common.face_table

    def broken(cells):
        faces = table(cells)
        swapped = faces.cell_faces.copy()
        swapped[::7, [0, 1]] = swapped[::7, [1, 0]]                    # the current leaves through the wrong face
        return common.FaceTable(faces.vertices, swapped, faces.exterior, faces.owner, faces.lookup)
    monkeypatch.setattr(mhd, "face_table", broken)
    try:
        errors = cases.manufactured_plane(8, True), cases.manufactured_plane(16, True)
    except (ValueError, MhdConvergenceError):
        return
    assert not orders(*errors)[2] >= 1.8


def test_a_lagged_current_does_not_converge():                                               # 12
    """F7 with the force of the last step's current: twelve steps end farther from the solution than they began."""
    mesh, arguments = falling()
    problem, flow, electric, _field, _layers, (u, _p, _trace, _history) = cases.solve2(mesh, **arguments)
    still = common.SpanwiseField(
        conductivity=np.zeros(len(electric.dofs)), cross=np.zeros((*electric.weights.shape, 2)), electric_field=0.0,
        basis=problem.p2_values, weights=problem.weights, size=electric.size,
        dofs=electric.dofs.reshape(len(electric.dofs), 6, 2))
    slow = common.FlowSystem(flow.viscous, flow.divergence, flow.load, flow.values, flow.free, flow.mean, flow.enclosed,
                             None, None)
    step, gaps = flow.values, []
    for _ in range(12):
        trace = -(electric.tu@step)/electric.tt.toarray()[0, 0]
        load = flow.load-electric.uu@step-electric.ut@trace
        slow = common.FlowSystem(slow.viscous, slow.divergence, load, slow.values, slow.free, slow.mean, slow.enclosed,
                                 None, None)
        step = common.solve_coupled(slow, still)[0]
        gaps.append(np.abs(step-u).max())
    assert gaps[-1] > 1e3*gaps[0]


def test_a_spanwise_field_forced_to_zero_is_caught(monkeypatch):                             # 13
    def change(e):
        e.index = np.array([-1])
    wrong(monkeypatch, "SpanwiseField", change)
    assert channel(10, False)[0] > 1e-3


# -- other uses, warnings and refusals ----------------------------------------------------------------------------

def test_electrodes_drive_a_pump_and_the_power_balances():
    mesh = cases.grid(np.linspace(0, 4, 17), np.linspace(-1, 1, 13))
    ends = {"left": (0.0, 0.0), "right": (0.0, 0.0)}
    flow = solve_mhd_flow(mesh, mass_density=1.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                          magnetic_flux_density=(0.0, 0.0, 3.0), prescribed_velocity=WALLS, traction=ends,
                          prescribed_electric_potential={"bottom": 2.0, "top": 0.0})
    current = flow.reaction_current_per_depth
    assert current["bottom"] > 0 and current["top"] == pytest.approx(-current["bottom"], rel=1e-9)
    assert flow.volumetric_flow_rate_per_depth["right"] > 0            # J along +y crossed with B along +z drives +x
    assert flow.inward_electric_power_per_depth == pytest.approx(2*current["bottom"], rel=1e-9)
    assert flow.power_imbalance <= 1e-8
    floating = solve_mhd_flow(mesh, mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                              magnetic_flux_density=(0.0, 0.0, 3.0), prescribed_velocity=WALLS,
                              traction={"left": (1.0, 0.0)}, floating_electrodes=(("bottom",), ("top",)))
    assert all(abs(i) < 1e-10 for i in floating.reaction_current_per_depth.values())


def test_the_layer_warning_names_still_and_moving_walls():
    mesh = cases.square(6)
    with pytest.warns(MhdLayerWarning) as seen:
        solve_mhd_flow(mesh, mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                       magnetic_flux_density=(0.0, 200.0, 0.0), prescribed_velocity=CAVITY)
    assert {(w.message.layer, w.message.tag) for w in seen} == {("hartmann", "bottom"), ("hartmann", "top"),
                                                                ("side", "left"), ("side", "right")}
    with warnings.catch_warnings():
        warnings.simplefilter("error", MhdLayerWarning)
        solve_mhd_flow(mesh, mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                       magnetic_flux_density=(0.0, 0.0, 200.0), prescribed_velocity=CAVITY)


def test_a_moving_wall_with_a_coarse_layer_warns():
    """Couette flow at Ha 200 without a spanwise field: the flow rate is 1/200, all of it in the layer at the lid."""
    fine = np.expm1(5*np.linspace(0, 1, 25))/np.expm1(5)
    for y, wall, exact in ((fine, "top", False), (1-fine[::-1], "bottom", True)):
        with pytest.warns(MhdLayerWarning) as seen:
            flow = solve_mhd_flow(cases.grid(np.linspace(0, 1, 3), y), **BASE, magnetic_flux_density=(0.0, 200.0, 0.0),
                                  spanwise_electric_field=0.0, traction={"left": (0.0, 0.0), "right": (0.0, 0.0)},
                                  prescribed_velocity={"bottom": (0.0, 0.0), "top": (1.0, 0.0)})
        assert [(w.message.layer, w.message.tag) for w in seen] == [("hartmann", wall)]
        assert "not checked" in str(seen[0].message)                   # the coarse layer at the bottom carries nothing
        assert (abs(flow.volumetric_flow_rate_per_depth["right"]*200-1) <= 1e-3) == exact


def test_a_normal_field_that_varies_warns():
    """Its walls have a layer (mu/(sigma G^2))^(1/4) where the lines of equal field cross them, G = |grad Bz|, and
    (H sqrt(mu/sigma)/G)^(1/3) along them: here 0.1 and 0.01^(1/3), on cells of 0.25 and 0.5."""
    mesh = cases.flip_corners(cases.grid(np.linspace(0, 4, 9), np.linspace(-1, 1, 9)))
    flow = quiet(solve_mhd_flow, mesh, **BASE, prescribed_velocity=dict.fromkeys(cases.SIDES, (0.0, 0.0)),
                 magnetic_flux_density=lambda x, y: np.stack([0*x, 0*x, 100*x], axis=-1))
    along = 0.01**(1/3)/0.5
    assert not flow.hartmann_layer_cells
    assert flow.side_layer_cells == pytest.approx({"bottom": 0.4, "top": 0.4, "left": along, "right": along}, rel=1e-9)

    def magnet(x, y):
        return np.stack([0*x, 0*x, 500*(1-np.tanh((x-4)/0.5))], axis=-1)
    with pytest.warns(MhdLayerWarning) as seen:                        # three times the flow rate 6.04e-5
        flow = solve_mhd_flow(cases.grid(np.linspace(0, 8, 17), np.linspace(-1, 1, 9)), **BASE,
                              magnetic_flux_density=magnet, prescribed_velocity=WALLS,
                              traction={"left": (1.0, 0.0), "right": (0.0, 0.0)})
    assert {w.message.tag for w in seen} == {"bottom", "top"}
    assert flow.volumetric_flow_rate_per_depth["right"] > 2*6.04e-5
    with warnings.catch_warnings():                                    # uniform up to rounding: no layer
        warnings.simplefilter("error", MhdLayerWarning)
        flow = solve_mhd_flow(
            cases.square(4), **BASE, prescribed_velocity=CAVITY,
            magnetic_flux_density=lambda x, y: np.stack([0*x, 0*x, 1e4*(1+3e-16*np.sign(np.sin(99*x+y)))], axis=-1))
    assert not flow.side_layer_cells


def test_the_warning_carries_the_thickness_of_the_layer():
    """By hand for sqrt(mu/sigma) = 2 in the unit square: 2/B, sqrt(2/(2 B)), and for the normal field sqrt(2/G) and
    (2/(2 G))^(1/3); on a wall where they differ, that of the face with the fewest cells."""
    runs = [((0.0, 200.0, 0.0), {("hartmann", "bottom"): 0.01, ("side", "left"): 0.005**0.5}),
            (lambda x, y: np.stack([0*x, 100*(1+x), 0*x], axis=-1), {("hartmann", "bottom"): 2/(100*(1+11/12))}),
            (lambda x, y: np.stack([0*x, 0*x, 800*x], axis=-1),
             {("side", "bottom"): 0.05, ("side", "left"): 0.00125**(1/3)})]
    for field, expected in runs:
        with pytest.warns(MhdLayerWarning) as seen:
            solve_mhd_flow(cases.square(6), **{**BASE, "dynamic_viscosity": 4.0}, magnetic_flux_density=field,
                           prescribed_velocity=CAVITY)
        found = {(w.message.layer, w.message.tag): w.message.thickness for w in seen}
        assert {key: found[key] for key in expected} == pytest.approx(expected, rel=1e-9)
    assert MhdLayerWarning("text").thickness is None


@pytest.mark.parametrize("angle, hartmann, side", [
    (90, {"y0": 0.02, "y1": 0.02}, {"x0": 0.02**0.5/4, "x1": 0.02**0.5/4, "z0": 0.02**0.5/0.5, "z1": 0.02**0.5/0.5}),
    (45, {"y0": 0.02*2**0.5, "y1": 0.02*2**0.5, "x0": 0.02*2**0.5/4, "x1": 0.02*2**0.5/4},
     {"z0": (0.02*2**0.5)**0.5/0.5, "z1": (0.02*2**0.5)**0.5/0.5})])
def test_layer_counts_in_3d_by_hand(angle, hartmann, side):
    """A box of 20 x 2 x 2 with cells of 4 x 1 x 0.5 and sqrt(mu/sigma)/B = 0.02, with a sliding lid at z1.

    Half a field line is 1 long, and 2^0.5 at 45 degrees; half the extent of the box along that field is 7.8.
    """
    mesh = cases.split_corners(box_mesh(20.0, 2.0, 2.0, 5, 2, 4), cases.FACES)
    walls = {**dict.fromkeys(cases.FACES, (0.0, 0.0, 0.0)),
             "z1": lambda p: np.column_stack([np.prod(p[:, :2]*([20.0, 2.0]-p[:, :2]), axis=1), 0*p[:, 0], 0*p[:, 0]])}
    field = 50*np.array([np.cos(np.radians(angle)) if angle != 90 else 0.0, np.sin(np.radians(angle)), 0.0])
    with pytest.warns(MhdLayerWarning) as seen:
        flow = solve_mhd_flow_3d(mesh, **BASE, magnetic_flux_density=field, prescribed_velocity=walls)
    assert flow.hartmann_layer_cells == pytest.approx(hartmann, rel=1e-9)
    assert flow.side_layer_cells == pytest.approx(side, rel=1e-9)
    thickness = {w.message.tag: w.message.thickness for w in seen}
    assert set(thickness) == set(cases.FACES) and thickness["z1"] == pytest.approx(side["z1"]/2, rel=1e-9)


def test_a_developed_flow_along_the_field_does_not_warn():
    """No current flows and no layer exists; the smallest part of the field across the walls brings the warning back."""
    mesh = cases.flip_corners(cases.grid(np.linspace(0, 20, 9), np.linspace(-1, 1, 9)))
    arguments = dict(BASE, prescribed_velocity={**WALLS, "left": lambda x, y: np.stack([1-y**2, 0*y], axis=-1)},
                     traction={"right": lambda x, y: np.stack([0*y, -2*y], axis=-1)})
    with warnings.catch_warnings():
        warnings.simplefilter("error", MhdLayerWarning)
        flow = solve_mhd_flow(mesh, magnetic_flux_density=(1000.0, 0.0, 0.0), **arguments)
    assert flow.side_layer_cells["top"] < 2                                           # the count is still there
    with pytest.warns(MhdLayerWarning):
        solve_mhd_flow(mesh, magnetic_flux_density=(1000.0, 1e-3, 0.0), **arguments)


def test_a_failed_solve_says_whether_rounding_or_the_flow_rate_stopped_it(monkeypatch):
    arguments = dict(dynamic_viscosity=1.0, electrical_conductivity=1.0, magnetic_flux_density=(0.0, 0.0, 20.0),
                     prescribed_velocity=CAVITY)
    with pytest.raises(MhdConvergenceError, match="lower flow rate through initial_velocity") as failed:
        solve_mhd_flow(cases.square(4), mass_density=1e6, **arguments)
    assert "rounding" not in str(failed.value)
    solve = common._Coupled.solve

    def rough(self, matrix, load):                                     # a solve with nine digits, as at 50 T in SI
        u, *rest = solve(self, matrix, load)
        u[self.flow.free] *= 1+1e-9*np.sin(np.arange(len(self.flow.free)))
        return u, *rest
    monkeypatch.setattr(common._Coupled, "solve", rough)
    for density in (0.0, 1.0):
        with pytest.raises(MhdConvergenceError, match="direct solve .* rounding") as failed:
            solve_mhd_flow(cases.square(4), mass_density=density, **arguments)
        assert "initial_velocity" not in str(failed.value) and failed.value.history[-1] > 1e-12


def test_which_faces_are_walls():
    normal = np.array([0.6, 0.8])
    along, node = np.array([-0.8, 0.6]), np.ones((3, 1))
    faces = {"at rest": 0*node*along, "sliding": node*along, "sliding, rounded": node*(along+1e-7*normal),
             "rotating polygon": node*along+np.array([[-0.1], [0.1], [0.0]])*normal,
             "inlet": node*normal, "inlet at a corner": np.array([[0.0], [1.0], [0.7]])*normal,
             "slow oblique inlet": node*(along+1e-3*normal)}
    walls = impermeable(np.array(list(faces.values())), np.tile(normal, (len(faces), 1)))
    assert dict(zip(faces, walls.tolist())) == {name: "inlet" not in name for name in faces}


BASE = dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0)


def test_a_part_of_the_field_at_rounding_level_is_not_used():
    mesh = cases.square(6)
    for clean, noisy in (((0.0, 0.0, 3.0), (2e-12, 0.0, 3.0)), ((0.0, 3.0, 0.0), (0.0, 3.0, 2e-12))):
        plain, same = (quiet(solve_mhd_flow, mesh, **BASE, magnetic_flux_density=b, prescribed_velocity=CAVITY)
                       for b in (clean, noisy))
        assert np.array_equal(plain.velocity, same.velocity)
        assert np.array_equal(plain.current_density, same.current_density)
        assert plain.hartmann_layer_cells == same.hartmann_layer_cells
        assert plain.side_layer_cells == same.side_layer_cells


@pytest.mark.parametrize("change, message", [
    (dict(magnetic_flux_density=(1.0, 0.0, 1.0)), "out of the plane"),
    (dict(magnetic_flux_density=(1e-11, 0.0, 1.0)), "out of the plane"),
    (dict(magnetic_flux_density=(1.0, 0.0)), r"\(Bx, By, Bz\)"),
    (dict(magnetic_flux_density=(0.0, 0.0, 1.0), spanwise_electric_field=1.0), "belong to"),
    (dict(magnetic_flux_density=(1.0, 0.0, 0.0), floating_electrodes=(("left",),)), "belong to"),
    (dict(electrical_conductivity=-1.0), ">= 0"), (dict(initial_velocity=np.zeros((3, 2))), "initial_velocity"),
    (dict(prescribed_electric_potential={"lid": 1.0}), "unknown"), (dict(floating_electrodes=("left",)), "tuple"),
    (dict(electrical_conductivity=0.0, prescribed_electric_potential={"lid": 1.0}), "unknown"),
    (dict(electrical_conductivity=0.0, floating_electrodes=(("lid",),)), "unknown"),
    (dict(prescribed_electric_potential={"left": 1.0}, floating_electrodes=(("left",),)), "share a face"),
    (dict(prescribed_velocity={**CAVITY, "top": lambda x, y: np.stack([0*x, x*(1-x)], axis=-1)}), "zero net flux"),
])
def test_refusals_in_the_plane(change, message):
    arguments = {**BASE, "magnetic_flux_density": (0.0, 0.0, 1.0), "prescribed_velocity": CAVITY, **change}
    with pytest.raises(ValueError, match=message):
        quiet(solve_mhd_flow, cases.square(4), **arguments)


@pytest.mark.parametrize("change, message", [
    (dict(magnetic_flux_density=(1.0, 0.0)), "Bx, By, Bz"), (dict(floating_electrodes=(("lid",),)), "unknown"),
    (dict(electrical_conductivity=0.0, prescribed_electric_potential={"lid": 1.0}), "unknown"),
    (dict(electrical_conductivity=-1.0), "> 0"), (dict(initial_velocity=np.zeros((3, 3))), "initial_velocity")])
def test_refusals_in_3d(change, message):
    arguments = {**BASE, "magnetic_flux_density": (0.0, 0.0, 1.0),
                 "prescribed_velocity": dict.fromkeys(cases.FACES, (0.0, 0.0, 0.0)), **change}
    with pytest.raises(ValueError, match=message):
        quiet(solve_mhd_flow_3d, cases.cube(2), **arguments)
    with pytest.raises(ValueError, match="direct-solve limit"):
        solve_mhd_flow_3d(box_mesh(1.0, 1.0, 1.0, 14, 14, 14), **BASE, magnetic_flux_density=(0.0, 0.0, 1.0))


# -- the factorization --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("closed, field", [
    (True, (0.0, 0.0, 20.0)), (True, (0.0, 20.0, 0.0)), (False, (0.0, 20.0, 0.0))])
def test_dense_rows_stay_out_of_the_factorization_and_change_nothing(monkeypatch, closed, field):
    """The pressure's mean and the free spanwise field couple to everything: factored, they fill the whole matrix."""
    systems, factored = [], []
    bordered, factorize = common._bordered, common.splu
    monkeypatch.setattr(common, "_bordered", lambda system, *a: systems.append((system, bordered(system, *a)))
                        or systems[-1][1])
    monkeypatch.setattr(common, "splu", lambda matrix: factored.append(matrix) or factorize(matrix))
    ends = {} if closed else dict(traction={"left": (3.0, 0.0), "right": (0.0, 0.0)})
    walls = CAVITY if closed else {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    quiet(solve_mhd_flow, cases.square(12), mass_density=1.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
          magnetic_flux_density=field, prescribed_velocity=walls, **ends)
    system, solve = systems[-1]
    assert max(np.diff(m.indptr).max() for m in factored) < 80 < np.diff(system.tocsc().indptr).max()
    right = np.random.default_rng(1).normal(size=system.shape[0])
    x = solve(right)
    exact = factorize(system.tocsc()).solve(right)
    assert np.abs(x-exact).max() <= 1e-9*np.abs(exact).max()


def test_a_singular_spanwise_field_is_refused_by_the_elimination():
    inner, column = np.diag([2.0, 3.0, 5.0, 7.0]), np.array([0.1, 0.7, 0.3, 0.9])
    for extra in (0.0, 1e-3):
        corner = column@np.linalg.solve(inner, column)+extra
        system = csc_array(np.block([[inner, column[:, None]], [column[None], np.array([[corner]])]]))
        if extra:
            right = np.arange(1.0, 6.0)
            np.testing.assert_allclose(system@common._bordered(system, None, None, True)(right), right, rtol=1e-9)
        else:
            with pytest.raises(ValueError, match="singular"):
                common._bordered(system, None, None, True)
