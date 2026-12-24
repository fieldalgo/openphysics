"""galerkin.mhd_duct against registered references (lab study openphysics-galerkin-inductionless-mhd, stage 1).

The gates' names are those of the registration. The study's script ran every registered case; the slow ones (refined
meshes above Hartmann number 500, about 25 s each) are recorded there and in the documentation, not repeated here.
"""
import warnings

import numpy as np
import pytest

import galerkin.mhd_duct as mhd
from galerkin import _mhd_duct_common as common
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mhd_duct import MhdLayerWarning, rectangular_duct_mesh, solve_mhd_duct
from refsol.mhd_duct import mhd_duct
from refsol.stokes3d import rectangular_duct

INF = np.inf
SIDES = ("bottom", "top", "left", "right")
UNIT = dict(dynamic_viscosity=1.0, electrical_conductivity=1.0, pressure_gradient=1.0)
FOUR_WALLS = (0.02, 0.2, 0.05, 0.5)


def solve(mesh, ha, c, field=None, **extra):
    """c: conductance ratios of (bottom, top, left, right); infinity is a floating perfect conductor."""
    perfect = [t for t, v in zip(SIDES, c) if np.isinf(v)]
    groups = (tuple(perfect),) if len(perfect) == 4 else tuple((t,) for t in perfect)
    return solve_mhd_duct(mesh, magnetic_flux_density=(0.0, float(ha)) if field is None else field,
                          wall_sheet_conductance={t: v for t, v in zip(SIDES, c) if np.isfinite(v)},
                          floating_electrodes=groups, **{**UNIT, **extra})


def graded(ha, refinements=0):
    return rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=ha, field_axis="y", refinements=refinements)


def uniform(nx, ny=None):
    mesh = rectangle_mesh(2.0, 2.0, nx, ny or nx)
    return Mesh(mesh.nodes-1, mesh.triangles, mesh.boundary, mesh.boundary_edges)


def series(ha, hartmann, side, points=((0.0, 0.0),)):
    return mhd_duct(points, length=(2.0, 2.0), magnetic_flux_density=ha, wall_sheet_conductance=(hartmann, side),
                    **UNIT)


def error(value, exact):
    return abs(value/exact-1)


def balance(flow):
    return error(flow.pressure_gradient*flow.volumetric_flow_rate+flow.inward_electric_power_per_depth,
                 flow.viscous_dissipation_per_depth+flow.joule_power_per_depth+flow.wall_joule_power_per_depth)


def net_current(flow):
    p, e, area = flow.mesh.nodes, flow.wall_edges, flow.mesh.areas()
    total = area@flow.current_density+flow.wall_sheet_current_density@(p[e[:, 1]]-p[e[:, 0]])
    return np.abs(total).max()/(area@np.hypot(*flow.current_density.T))


def potential_difference(flow):
    p = flow.mesh.nodes
    return np.subtract(*(flow.electric_potential[np.argmin(np.hypot(p[:, 0]-x, p[:, 1]))] for x in (1.0, -1.0)))


@pytest.mark.parametrize("ha, c", [pytest.param(500, 0.0, marks=pytest.mark.slow), (15000, 0.01)])
def test_a1_a8_a11_a12_a14_flow_rate_of_the_published_ducts(ha, c):
    with warnings.catch_warnings():
        warnings.simplefilter("error", MhdLayerWarning)
        flow = solve(graded(ha), ha, (c, c, 0, 0), mass_density=1.0)
    exact = series(ha, c, 0.0).volumetric_flow_rate
    assert error(flow.volumetric_flow_rate, exact) <= 1e-3
    assert error(flow.friction_factor()*flow.reynolds_number(), 32/exact) <= 1e-3
    assert balance(flow) <= 1e-9 and net_current(flow) <= 1e-9
    assert flow.hartmann_number == pytest.approx(ha, rel=1e-9)


@pytest.mark.slow
def test_a2_a6_refined_mesh_with_the_side_jets():
    flow = solve(graded(500, 1), 500, (0.01, 0.01, 0, 0))
    assert error(flow.volumetric_flow_rate, series(500, 0.01, 0.0).volumetric_flow_rate) <= 1e-4
    p, w = flow.mesh.nodes, flow.axial_velocity[:len(flow.mesh.nodes)]
    for axis in (0, 1):
        line = np.abs(p[:, axis]) < 1e-12
        exact = series(500, 0.01, 0.0, p[line]).axial_velocity
        assert np.abs(w[line]-exact).max() <= 1e-3*w.max()
    assert w.max() > 2*w[np.argmin(np.hypot(*p.T))]            # the jets are really there


@pytest.mark.slow
@pytest.mark.parametrize("ha, c, exact", [
    (20, (INF,)*4, None),
    # no series: Chebyshev collocation of the induced-field form, 48 points a side
    (20, (0.1,)*4, 6.630169e-2), (20, (0, 0, 0.1, 0.1), 1.520161e-1)])
def test_a4_a5_conducting_walls_on_the_refined_mesh(ha, c, exact):
    flow = solve(graded(ha, 1), ha, c)
    exact = exact or series(ha, c[0], c[2]).volumetric_flow_rate
    assert error(flow.volumetric_flow_rate, exact) <= 1e-4
    scale = flow.mesh.areas()@np.hypot(*flow.current_density.T)
    assert all(abs(i) <= 1e-9*scale for i in flow.reaction_current_per_depth.values())


@pytest.mark.slow
def test_a7_a9_order_and_bound_of_the_flow_rate():
    exact = series(20, 0.1, 0.0).volumetric_flow_rate
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", MhdLayerWarning)
        flow = [solve(uniform(n), 20, (0.1, 0.1, 0, 0)).volumetric_flow_rate for n in (20, 40, 80)]
    missing = exact-np.array(flow)
    assert np.all(missing > 0) and np.all(np.diff(flow) > 0)
    assert np.log2(missing[1]/missing[2]) >= 3.7


def test_a10_a14_no_field_and_a_rotated_duct():
    flow = solve(graded(1.0, 1), 0.0, (0,)*4, mass_density=1.0)
    exact = rectangular_duct([(0, 0)], length=(2.0, 2.0), dynamic_viscosity=1.0, pressure_gradient=1.0)
    assert error(flow.volumetric_flow_rate, exact.volumetric_flow_rate) <= 1e-6
    assert flow.friction_factor()*flow.reynolds_number() == pytest.approx(56.908, rel=1e-5)
    assert flow.hartmann_number == 0 and not flow.hartmann_layer_cells and not flow.side_layer_cells

    mesh, angle = graded(50), np.pi/6
    turn = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    one = solve(mesh, 50, FOUR_WALLS)
    two = solve(Mesh(mesh.nodes@turn.T, mesh.triangles, mesh.boundary, mesh.boundary_edges), 50, FOUR_WALLS,
                field=turn@[0.0, 50.0])
    for name in ("axial_velocity", "electric_potential"):
        a, b = getattr(one, name), getattr(two, name)
        assert np.abs(a-b).max() <= 1e-9*np.ptp(a), name


def four_wall_currents(flow):
    middle = flow.mesh.nodes[flow.wall_edges].mean(axis=1)
    out = []
    for tag in SIDES:
        rows = np.flatnonzero([t == tag for t in flow.wall_tags])
        near = rows[np.argsort(np.abs(middle[rows, 0 if tag in ("bottom", "top") else 1]))[:2]]
        out.append(flow.wall_sheet_current_density[near].mean())
    return np.array(out)


# finite differences of the induced-field form with Richardson extrapolation, equal to collocation in 8 digits
FOUR_WALL_FLOW, FOUR_WALL_CURRENTS = 6.584508e-2, np.array([0.00684438, -0.05809045, -0.00214603, -0.01190588])


@pytest.mark.slow
def test_a13_four_different_walls():
    flow = solve(graded(20, 1), 20, FOUR_WALLS)
    assert error(flow.volumetric_flow_rate, FOUR_WALL_FLOW) <= 1e-4
    assert np.abs(four_wall_currents(flow)-FOUR_WALL_CURRENTS).max() <= 2e-3*np.abs(FOUR_WALL_CURRENTS).max()
    assert net_current(flow) <= 1e-9


@pytest.mark.parametrize("c", [(0.01, 0.0), (INF, 0.1)])
def test_a15_the_sign_of_the_potential(c):
    walls = (c[0], c[0], c[1], c[1])
    flow, back = solve(graded(50), 50, walls), solve(graded(50), -50, walls)
    exact = series(50, *c).potential_difference
    assert exact < 0 and error(potential_difference(flow), exact) <= 1e-3
    assert np.abs(flow.axial_velocity-back.axial_velocity).max() <= 1e-9*flow.axial_velocity.max()
    assert np.abs(flow.electric_potential+back.electric_potential).max() <= 1e-9*np.ptp(flow.electric_potential)


def warned(mesh, ha, **extra):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        solve(mesh, ha, (0,)*4, **extra)
    return sorted((w.message.layer, w.message.tag) for w in seen if isinstance(w.message, MhdLayerWarning)), seen


def test_a12_the_layer_warning_on_both_sides_of_its_limits():
    wide, fine = uniform(40, 20), uniform(20, 200)              # cells 0.1 thick along, then across the field
    assert warned(wide, 10/0.98)[0] == [("hartmann", "bottom"), ("hartmann", "top")]
    assert warned(wide, 10/1.02)[0] == []
    assert warned(fine, 100/1.96**2)[0] == [("side", "left"), ("side", "right")]
    assert warned(fine, 100/2.04**2)[0] == []
    found, seen = warned(uniform(20), 500)
    assert len(found) == 4
    assert "'bottom' has 0.02 cells across its Hartmann layer, fewer than 1" in str(seen[0].message)


def _layered(first, cells, jump, growth):
    """Coordinates over [-1, 1]: ``cells`` wall cells of size ``first``, then one ``jump`` times larger, then growth."""
    widths, size = [first]*cells, first*jump
    while sum(widths) < 1:
        size = min(size, 0.1)
        widths.append(size)
        size *= growth
    widths = np.array(widths)
    widths[cells:] *= (1-widths[:cells].sum())/widths[cells:].sum()
    x = np.concatenate([[0.0], np.cumsum(widths)])
    x[-1] = 1.0
    return np.concatenate([x-1, (1-x)[-2::-1]])


@pytest.mark.parametrize("layer, first, cells, jump, growth, warns", [
    ("hartmann", 0.95, 1, 1.4, 1.4, False), ("hartmann", 0.95, 1, 1e3, 1.0, True),          # the wall cell passes
    ("hartmann", 0.5, 3, 1e3, 1.0, True), ("hartmann", 0.5, 1, 4.0, 1.4, True),
    ("side", 0.48, 1, 1.4, 1.4, False), ("side", 0.25, 1, 2.6, 1.4, True),
    ("side", 0.05, 5, 1e3, 1.0, True)])
def test_the_layer_warning_looks_through_the_layer(layer, first, cells, jump, growth, warns):
    """Ha 1000 with c = 0.05 (side) or insulating walls: a silent mesh is within 1 %, a jump to coarse cells warns."""
    ha, c = 1000, 0.05 if layer == "side" else 0.0
    thickness = {"hartmann": 1/ha, "side": ha**-0.5}
    lines = {"hartmann": _layered(0.5/ha, 10, 1.4, 1.4), "side": _layered(0.125*ha**-0.5, 40, 1.4, 1.4)}
    lines[layer] = _layered(first*thickness[layer], cells, jump, growth)
    x, y = lines["side"], lines["hartmann"]
    mesh = rectangle_mesh(1.0, 1.0, len(x)-1, len(y)-1)
    mesh = Mesh(np.column_stack([np.tile(x, len(y)), np.repeat(y, len(x))]), mesh.triangles, mesh.boundary,
                mesh.boundary_edges)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        flow = solve(mesh, ha, (c, c, 0, 0))
    found = {w.message.layer for w in seen if isinstance(w.message, MhdLayerWarning)}
    assert found == ({layer} if warns else set())
    if not warns:
        assert error(flow.volumetric_flow_rate, series(ha, c, 0.0).volumetric_flow_rate) < 1e-2


# -- injected faults ----------------------------------------------------------------------------------------------

LITHIUM = dict(dynamic_viscosity=4e-4, electrical_conductivity=3e6)
HALF, HA, RATIO = 0.05, 20, 0.05


def lithium(tags=("bottom", "top"), field_scale=1.0, conductance_scale=1.0, floating=None):
    """A dimensional Hunt duct, and what the registered checks say: the names of those that fail."""
    mu, sigma = LITHIUM["dynamic_viscosity"], LITHIUM["electrical_conductivity"]
    b = HA/HALF*np.sqrt(mu/sigma)
    sheet = RATIO*sigma*HALF
    electric = dict(wall_sheet_conductance=dict.fromkeys(tags, sheet*conductance_scale))
    walls = (sheet, 0.0)
    if floating is not None:
        electric, walls = dict(floating_electrodes=floating), (INF, 0.0)
    flow = solve_mhd_duct(
        rectangular_duct_mesh(width=2*HALF, height=2*HALF, hartmann_number=HA, field_axis="y"),
        magnetic_flux_density=(0.0, b*field_scale), pressure_gradient=2.0, mass_density=500.0, **electric, **LITHIUM)
    exact = mhd_duct([(0.0, 0.0)], length=(2*HALF, 2*HALF), magnetic_flux_density=b, pressure_gradient=2.0,
                     wall_sheet_conductance=walls, **LITHIUM)
    p = flow.mesh.nodes
    volts = np.subtract(*(flow.electric_potential[np.argmin(np.hypot(p[:, 0]-x, p[:, 1]))] for x in (HALF, -HALF)))
    checks = {"A1": error(flow.volumetric_flow_rate, exact.volumetric_flow_rate) <= 1e-3, "A8": balance(flow) <= 1e-9,
              "A11": net_current(flow) <= 1e-9, "A15": error(volts, exact.potential_difference) <= 1e-3}
    return {name for name, passed in checks.items() if not passed}


def test_the_checks_pass_without_a_fault():
    assert lithium() == set()
    # A11's sum has no term for the current inside a perfect conductor
    assert lithium(floating=(("bottom",), ("top",))) == {"A11"}


def faulty(monkeypatch, emf=1.0, arm=1.0):
    class Faulty(common.ElementFields):
        def __init__(self, *arguments):
            super().__init__(*arguments)
            self.emf, self.arm = emf*self.emf, arm*self.arm
    monkeypatch.setattr(mhd, "ElementFields", Faulty)


@pytest.mark.parametrize("emf, arm, caught", [
    (-1.0, 1.0, {"A1"}),                                          # 1. u x B reversed in Ohm's law only
    (1.0, -1.0, {"A1"}),                                          # 2. the force reversed
    (1.0, 1/LITHIUM["electrical_conductivity"], {"A1"}),          # 3. sigma missing in the force
])
def test_a_wrong_coupling_is_caught(monkeypatch, emf, arm, caught):
    faulty(monkeypatch, emf, arm)
    with np.errstate(all="ignore"):
        assert caught <= lithium()


def test_both_signs_reversed_is_caught_by_the_potential_alone(monkeypatch):           # 15
    faulty(monkeypatch, -1.0, -1.0)
    assert lithium() == {"A15"}


@pytest.mark.parametrize("fault", [
    dict(conductance_scale=1/(3e6*HALF)),                         # 4. the ratio read as the conductance
    dict(conductance_scale=RATIO),                                # 4. the ratio applied twice
    dict(tags=("left", "right")),                                 # 5. the side walls conduct instead
    dict(field_scale=2.0),                                        # 7. the full width in the Hartmann number
    dict(field_scale=1e-3),                                       # 8. mT read as T
    dict(floating=()),                                            # 9. floating perfect walls left insulating
])
def test_a_wrong_input_is_caught(fault):
    assert "A1" in lithium(**fault)


def test_a_wall_that_leaks_instead_of_conducting_along_itself_is_caught(monkeypatch):  # 6
    mass = np.array([[4.0, -1.0, 2.0], [-1.0, 4.0, 2.0], [2.0, 2.0, 16.0]])/30
    monkeypatch.setattr(common, "_EDGE_STIFFNESS", mass)
    assert "A1" in lithium()


def test_a_current_without_the_potential_is_caught(monkeypatch):                       # 10
    def current(self, velocity, potential, conductivity):
        return conductivity[:, None, None]*(velocity[self.cells]@self.basis.T)[..., None]*self.emf
    monkeypatch.setattr(mhd, "REFINEMENT_STEPS", 0)
    monkeypatch.setattr(common.ElementFields, "current", current)
    assert {"A8", "A11"} <= lithium()


def test_exchanged_opposite_walls_are_caught():                                        # 14
    bottom, top, left, right = FOUR_WALLS
    flow = solve(graded(20), 20, (top, bottom, left, right))
    assert np.abs(four_wall_currents(flow)-FOUR_WALL_CURRENTS).max() > 2e-3*np.abs(FOUR_WALL_CURRENTS).max()


# -- other uses and refusals --------------------------------------------------------------------------------------

def test_a_quarter_duct_with_symmetry_planes_equals_the_whole():
    c, ha = 0.05, 20
    whole = solve(uniform(40), ha, (c, c, 0, 0), mass_density=1.0)
    quarter = solve_mhd_duct(rectangle_mesh(1.0, 1.0, 20, 20), magnetic_flux_density=(0.0, 20.0), mass_density=1.0,
                             wall_sheet_conductance={"top": c}, prescribed_electric_potential={"left": 0.0},
                             velocity_symmetry=("left", "bottom"), **UNIT)
    # the two triangulations split the cells of three quarters along the other diagonal
    assert 4*quarter.volumetric_flow_rate == pytest.approx(whole.volumetric_flow_rate, rel=1e-3)
    assert quarter.hydraulic_diameter == pytest.approx(whole.hydraulic_diameter)
    for section in (whole, quarter):
        assert section.hartmann_number == pytest.approx(ha, rel=1e-12)
    assert quarter.friction_factor() == pytest.approx(whole.friction_factor(), rel=1e-3)
    assert quarter.reynolds_number() == pytest.approx(whole.reynolds_number(), rel=1e-3)


def half_duct(**change):
    """The right half of a duct in a field along y: "left" is a symmetry side along the field."""
    arguments = dict(magnetic_flux_density=(0.0, 20.0), velocity_symmetry=("left",),
                     wall_sheet_conductance={"top": 0.05, "bottom": 0.05}, **UNIT)
    return solve_mhd_duct(rectangle_mesh(1.0, 2.0, 8, 16), **{**arguments, **change})


def test_the_potential_of_a_symmetry_side_follows_from_the_field():
    given, found = half_duct(prescribed_electric_potential={"left": 0.0}), half_duct()
    assert np.array_equal(given.axial_velocity, found.axial_velocity)
    assert np.array_equal(given.electric_potential, found.electric_potential)
    assert dict(given.reaction_current_per_depth) == dict(found.reaction_current_per_depth)
    floating = half_duct(floating_electrodes=(("left",),))
    np.testing.assert_allclose(floating.axial_velocity, given.axial_velocity, atol=1e-9*given.axial_velocity.max())


def test_a_turned_section_has_the_same_symmetry_sides():
    c, s = np.cos(0.4), np.sin(0.4)
    turn = np.array([[c, -s], [s, c]])
    mesh = rectangle_mesh(1.0, 2.0, 8, 16)
    turned = Mesh(mesh.nodes@turn.T, mesh.triangles, mesh.boundary, mesh.boundary_edges)
    flow = solve_mhd_duct(turned, magnetic_flux_density=tuple(turn@[0.0, 20.0]), velocity_symmetry=("left",),
                          wall_sheet_conductance={"top": 0.05, "bottom": 0.05}, **UNIT)
    assert flow.volumetric_flow_rate == pytest.approx(half_duct().volumetric_flow_rate, rel=1e-9)


@pytest.mark.parametrize("change, message", [
    (dict(velocity_symmetry=("bottom",), wall_sheet_conductance=None, prescribed_electric_potential={"bottom": 0.0}),
     "which the field crosses"),
    (dict(velocity_symmetry=("bottom",), wall_sheet_conductance=None, floating_electrodes=(("bottom", "top"),)),
     "which the field crosses"),
    (dict(magnetic_flux_density=(1.0, 20.0)), "part through and a part along"),
    (dict(magnetic_flux_density=lambda x, y: np.stack([y-1, 20+0*x], axis=-1)), "part through and a part along"),
    (dict(velocity_symmetry=("left", "right")), "other such sides exist"),
    (dict(prescribed_electric_potential={"right": 1.0}), "other potentials are prescribed"),
    (dict(wall_sheet_conductance=None, floating_electrodes=(("top",),)), "an electrode touches it"),
    (dict(wall_sheet_conductance={"left": 0.1}), "which is no wall")])
def test_conditions_that_contradict_a_symmetry_side_are_refused(change, message):
    with pytest.raises(ValueError, match=message):
        half_duct(**change)


def test_no_field_on_a_symmetry_side_leaves_its_condition_open():
    with pytest.warns(UserWarning, match="is zero on the velocity_symmetry side 'left'"):
        half_duct(magnetic_flux_density=lambda x, y: np.stack([0*x, 20*x], axis=-1))


def test_an_electromagnetic_pump_balances_its_supplied_power():
    flow = solve_mhd_duct(graded(20), magnetic_flux_density=(0.0, 20.0),
                          prescribed_electric_potential={"left": 0.0, "right": -1.0},
                          **{**UNIT, "pressure_gradient": 0.0})
    current = flow.reaction_current_per_depth
    assert current["left"] == pytest.approx(-current["right"], rel=1e-9) and current["left"] > 0
    assert flow.volumetric_flow_rate > 0                       # J along +x crossed with B along +y drives +z
    assert flow.inward_electric_power_per_depth > 0 and balance(flow) <= 1e-9


def test_a_given_flow_rate_and_regions():
    mesh = uniform(20)
    one = solve(mesh, 5, (0,)*4)
    mesh.regions = (mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] > 0).astype(int)
    mesh.region_names = ["a", "b"]
    two = solve(mesh, 5, (0,)*4, field=lambda x, y: np.stack([0*x, 0*x+5], axis=-1), pressure_gradient=None,
                volumetric_flow_rate=one.volumetric_flow_rate, dynamic_viscosity={"a": 1.0, "b": 1.0},
                electrical_conductivity={"a": 1.0, "b": 1.0})
    assert two.pressure_gradient == pytest.approx(1.0, rel=1e-10)
    np.testing.assert_allclose(two.axial_velocity, one.axial_velocity, atol=1e-10)
    assert two.pressure_drop(length=3.0) == pytest.approx(3.0, rel=1e-10)
    assert 0 < one.charge_imbalance < 0.2


@pytest.mark.parametrize("change, message", [
    (dict(pressure_gradient=None), "exactly one"), (dict(volumetric_flow_rate=1.0), "exactly one"),
    (dict(magnetic_flux_density=(0.0, 0.0, 1.0)), r"\(Bx, By\)"), (dict(dynamic_viscosity=0.0), "> 0"),
    (dict(wall_sheet_conductance={"top": -1.0}), ">= 0"), (dict(wall_sheet_conductance={"lid": 1.0}), "unknown"),
    (dict(wall_sheet_conductance={"top": 1.0}, prescribed_electric_potential={"top": 1.0}), "two electrical"),
    (dict(prescribed_electric_potential={"top": 1.0, "left": 0.0}), "touches another"),
    (dict(floating_electrodes=(("top",), ("left",))), "touches another"), (dict(floating_electrodes=((),)), "empty"),
    (dict(floating_electrodes=("top",)), "tuple"), (dict(velocity_symmetry=SIDES), "no wall"),
])
def test_refusals(change, message):
    with pytest.raises(ValueError, match=message):
        solve_mhd_duct(uniform(4), **{**UNIT, "magnetic_flux_density": (0.0, 1.0), **change})


def test_results_that_need_the_density_refuse_without_it():
    flow = solve(uniform(4), 1.0, (0,)*4)
    for call in (flow.friction_factor, flow.reynolds_number):
        with pytest.raises(ValueError, match="needs mass_density"):
            call()


@pytest.mark.parametrize("change", [dict(width=0.0), dict(field_axis="z"), dict(refinements=-1),
                                    dict(hartmann_number=0)])
def test_mesh_refusals(change):
    with pytest.raises(ValueError):
        rectangular_duct_mesh(**{**dict(width=1.0, height=1.0, hartmann_number=10, field_axis="x"), **change})
