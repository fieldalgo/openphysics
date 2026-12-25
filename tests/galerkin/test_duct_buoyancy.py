# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin.duct_buoyancy`` against closed solutions between plates and a spectral solution of the square duct. The
names B1 to B16 are the registered checks (docs/packages/galerkin/duct_buoyancy.md#validation); the larger ones ran by
hand."""
import warnings

import numpy as np
import pytest

from galerkin.duct_buoyancy import (CriticalHeatingError, NearCriticalHeatingWarning, OwnHeatWarning,
                                    SymmetricOnlyWarning, solve_buoyant_mhd_duct)
from galerkin.duct_heat import solve_duct_heat
from galerkin.mesh import Mesh
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

UNIT = dict(dynamic_viscosity=1.0, electrical_conductivity=1.0, mass_density=1.0, isobaric_expansion_coefficient=1.0,
            thermal_conductivity=1.0, volumetric_heat_capacity=1.0)


def tensor(x, y):
    nx, ny = len(x), len(y)
    i = np.arange(nx*ny).reshape(ny, nx)
    a, b, c, d = (q.ravel() for q in (i[:-1, :-1], i[:-1, 1:], i[1:, 1:], i[1:, :-1]))
    sides = {"left": i[:, 0], "right": i[:, -1], "bottom": i[0], "top": i[-1]}
    return Mesh(np.column_stack([np.tile(x, ny), np.repeat(y, nx)]),
                np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])]), sides,
                {tag: np.column_stack([line[:-1], line[1:]]) for tag, line in sides.items()})


def section(kind, ha):
    """(mesh, symmetry sides, floating sides): the half distance of the plates and of the square's sides is 1."""
    graded = rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=max(ha, 5.0), field_axis="y")
    x, y = (np.unique(graded.nodes[:, k]) for k in (0, 1))
    half = [np.append(0.0, v[v > 1e-12]) for v in (x, y)]
    apart = (("left",), ("right",)) if ha else ()
    if kind == "plates":
        return tensor(np.linspace(0, 0.1, 3), y), ("left", "right"), apart
    if kind == "half plates":
        return tensor(np.linspace(0, 0.1, 3), half[1]), ("left", "right", "bottom"), apart
    if kind == "quarter":
        return tensor(*half), ("left", "bottom"), ()
    return (tensor(half[0], y), ("left",), ()) if kind == "half" else (tensor(x, y), (), ())


def solve(kind, ha, parameter, named=SymmetricOnlyWarning, **change):
    """``parameter`` L = rho g beta q a^3/(k mu U) with the mean velocity U = 1, > 0 for heated flow upwards."""
    mesh, symmetry, floating = section(kind, ha)
    heated = [side for side in ("left", "right", "bottom", "top") if side not in symmetry]
    width, height = np.ptp(np.asarray(mesh.nodes), axis=0)
    given = dict(magnetic_flux_density=(0.0, ha), volumetric_flow_rate=width*height, velocity_symmetry=symmetry,
                 axial_gravitational_acceleration=-float(parameter), inward_heat_flux=dict.fromkeys(heated, 1.0),
                 floating_electrodes=floating, **UNIT)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_buoyant_mhd_duct(mesh, **{**given, **change})
    return result, [w.message for w in caught if isinstance(w.message, named)]


def numbers(result):
    """(Nusselt number, velocity on the axis over the mean)."""
    middle = np.argmin(np.sum(np.asarray(result.flow.mesh.nodes)**2, axis=1))
    return result.heat.nusselt_number, result.flow.axial_velocity[middle]/result.flow.mean_axial_velocity


@pytest.mark.parametrize("kind, ha, parameter, nusselt, axis", [
    ("plates", 10, 1e3, 16.897438, 0.363498), ("plates", 10, -156.079, 8.8914816, 1.3688097),
    ("plates", 20, 1e4, 28.014189, 0.079902), ("plates", 20, -550.201, 9.3612535, 1.3033501),
    ("plates", 0, 100, 11.5051892, 0.7274511), ("plates", 0, -15.6426, 7.6224795, 1.6902948),
    ("half plates", 0, -118.861, 3.1384130, 4.2931704), ("plates", 100, 1e5, 24.286218, 0.276692)])
def test_b1_b11_b12_between_plates_against_the_closed_solution(kind, ha, parameter, nusselt, axis):
    result, _seen = solve(kind, ha, parameter)
    assert numbers(result) == (pytest.approx(nusselt, rel=2e-3), pytest.approx(axis, rel=5e-3))


@pytest.mark.parametrize("kind, ha, parameter, nusselt, axis", [
    ("square", 0, 1000, 10.69604, -0.1830715), ("square", 0, -11.062, 2.778489, 2.454785),
    ("quarter", 20, 1000, 8.900398, 0.207866), ("quarter", 20, -21.711, 3.915690, 1.472872),
    ("quarter", 100, 1000, 7.283994, 0.562517), ("quarter", 100, -318.7, 2.688858, 2.220597)])
def test_b8_b15_the_square_duct_against_the_spectral_solution(kind, ha, parameter, nusselt, axis):
    result, _seen = solve(kind, ha, parameter)
    assert numbers(result) == (pytest.approx(nusselt, rel=1e-2), pytest.approx(axis, rel=1e-2))
    assert max(result.relative_force_balance, result.heat.relative_energy_balance) <= 1e-9
    flow = result.flow
    assert flow.pressure_gradient*flow.volumetric_flow_rate == pytest.approx(flow.viscous_dissipation_per_depth+flow.joule_power_per_depth, rel=1e-9)


@pytest.mark.parametrize("kind, ha, own, whole", [
    ("plates", 0, -31.2852, -31.2852), ("plates", 10, -312.159, -312.159), ("half plates", 10, -1338.27, -312.159),
    ("half plates", 20, -4483.29, -1100.40), ("square", 0, -22.12411, -22.12411), ("quarter", 0, -132.994, -22.12411),
    ("half", 20, -215.836, -43.42188), ("quarter", 20, -215.836, -43.42188), ("quarter", 100, -637.477, -151.5636)])
def test_b2_b13_where_the_developed_flow_stops_being_unique(kind, ha, own, whole):
    """Of the whole duct the modes that are odd across it, which a half or a quarter does not hold."""
    result, _seen = solve(kind, ha, 0.1*own)
    assert 0.1*own/result.critical_heating_share == pytest.approx(own, rel=1e-3)
    assert 0.1*own/result.whole_critical_heating_share == pytest.approx(whole, rel=1e-3)


@pytest.mark.parametrize("kind, critical, whole", [("square", -22.12411, None), ("half", -22.12411, None),
                                                   ("quarter", -132.994, -22.12411)])
def test_b14_too_much_heating_is_refused_with_what_is_admissible(kind, critical, whole):
    """Without a field the first mode is a pair, odd about one side each: a half holds one of them, a quarter none."""
    with pytest.raises(CriticalHeatingError, match="turns over from side to side") as refused:
        solve(kind, 0, 1.02*critical)
    limit = whole or critical
    assert refused.value.share == pytest.approx(1.02*critical/limit, rel=1e-3)
    less = float(str(refused.value).split("Give less than ")[1].split()[0])
    result, seen = solve(kind, 0, 1.02*critical*less*0.999)             # a half once said 4 times too much here
    assert 0.997 < result.whole_critical_heating_share < 1 and seen == []
    result, seen = solve(kind, 0, 0.99*critical)
    assert 0.98 < result.critical_heating_share < 1 and bool(seen) == (whole is not None)
    if whole is not None:
        result, (message,) = solve(kind, 0, 100)[0], solve(kind, 0, 2*whole)[1]
        assert message.share == pytest.approx(2, rel=1e-3) and "not the one that occurs" in str(message)
        assert result.critical_heating_share == result.whole_critical_heating_share == 0


@pytest.mark.parametrize("kind, share, heated", [
    ("plates", 0.3, {"top": 2.0}), ("plates", 0.45, {"top": 2.0}), ("plates", 0.7, {"top": 2.0}),
    ("plates", 0.9, {"top": 2.0}),
    ("plates", 0.98, {"top": 1.0, "bottom": 1.0}), ("half plates", 0.9, {"top": 1.0})])
def test_near_the_critical_heating_an_unevenness_is_enlarged_and_named(kind, share, heated):
    """Found by a review: one heated wall gave 1,140 K at 0.9 of the critical heating without a word."""
    critical = 312.159                                                          # of the whole width, Ha 10
    result, seen = solve(kind, 10, -share*critical, NearCriticalHeatingWarning, inward_heat_flux=heated)
    assert result.whole_critical_heating_share == pytest.approx(share, rel=1e-3)
    assert [w.share for w in seen] == ([result.whole_critical_heating_share] if share > 0.5 else [])
    if share > 0.5:
        assert f"about {1/(1-result.whole_critical_heating_share):.3g} times" in str(seen[0])
    if heated == {"top": 2.0}:                             # the uneven part, half the difference of the walls
        def uneven(one):
            return (one.heat.wall_temperature_rise["top"]-one.heat.wall_temperature_rise["bottom"])/2
        without = solve(kind, 10, 0.0, inward_heat_flux=heated)[0]
        # the part of it that has the shape of the critical flow, three quarters at the walls, grows as 1/(1 - share)
        assert (uneven(result)/uneven(without)-1)*(1-share)/share == pytest.approx(0.75, abs=0.03)
        assert solve(kind, 10, share*critical, NearCriticalHeatingWarning, inward_heat_flux=heated)[1] == []  # helps


def test_one_wall_heated_and_one_cooled_count_with_their_sizes():
    """The liquid does not warm along the duct and nothing is amplified; the balances once divided by the net heat."""
    result, seen = solve("plates", 10, -100.0, NearCriticalHeatingWarning, inward_heat_flux={"top": 1.0, "bottom": -1.0})
    assert seen == [] and result.critical_heating_share == 0 and result.heat.nusselt_number is None
    assert result.heat.relative_energy_balance < 1e-10
    own = result.flow.joule_power_per_depth+result.flow.viscous_dissipation_per_depth
    assert result.own_heat_share == pytest.approx(own/0.2, rel=1e-9)
    y, n = np.asarray(result.flow.mesh.nodes)[:, 1], len(result.flow.mesh.nodes)
    assert result.heat.temperature_rise[:n]-result.heat.temperature_rise[:n].mean() == pytest.approx(y-y.mean(), abs=1e-9)


def test_b16_without_gravity_it_is_the_forced_flow():
    mesh, *_rest = section("square", 20)
    heat = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, inward_heat_flux={"left": 1.0, "top": 2.0})
    result, _seen = solve("square", 20, 0, **heat)
    flow = solve_mhd_duct(mesh, dynamic_viscosity=1.0, electrical_conductivity=1.0, magnetic_flux_density=(0.0, 20.0),
                          volumetric_flow_rate=4.0)
    assert np.allclose(result.flow.axial_velocity, flow.axial_velocity, rtol=0, atol=1e-10)
    plain = solve_duct_heat(flow, joule_heating=False, viscous_heating=False, **heat)
    assert np.allclose(result.heat.temperature_rise, plain.temperature_rise, rtol=0, atol=1e-10)
    assert result.flow.pressure_gradient == pytest.approx(flow.pressure_gradient, rel=1e-12)


@pytest.mark.parametrize("ha, parameter, gradient", [(0, 100, 8.75706), (10, 1e3, 68.8418), (20, -550.201, 39.4997)])
def test_the_pressure_gradient_is_counted_from_the_weight_at_the_bulk_temperature(ha, parameter, gradient):
    """-v'(1) - L mean(theta) of the closed solution; from another temperature every other check here still passes."""
    assert solve("plates", ha, parameter)[0].flow.pressure_gradient == pytest.approx(gradient, rel=2e-4)


def test_solid_walls_conduct_and_do_not_float():
    """A square with solid walls at its sides, heated outside: the wall does not feel the weight, the balances close."""
    x = np.unique(np.concatenate([np.linspace(-1, 1, 21), [-1.2, -1.1, 1.1, 1.2]]))
    mesh = tensor(x, np.linspace(-1, 1, 21))
    wall = np.abs(np.asarray(mesh.nodes)[np.asarray(mesh.triangles)].mean(axis=1)[:, 0]) > 1
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, wall.astype(int), ["liquid", "wall"])
    result = solve_buoyant_mhd_duct(mesh, **{
        **UNIT, "electrical_conductivity": {"liquid": 1.0, "wall": 0.5}, "volumetric_heat_capacity": {"liquid": 1.0},
        "thermal_conductivity": {"liquid": 1.0, "wall": 3.0}, "magnetic_flux_density": (0.0, 5.0)},
        solid_regions=("wall",), volumetric_flow_rate=4.0, axial_gravitational_acceleration=-50.0,
        inward_heat_flux={"left": 1.0, "right": 1.0})
    assert max(result.relative_force_balance, result.heat.relative_energy_balance) <= 1e-9
    flow = result.flow
    lost = flow.viscous_dissipation_per_depth+flow.joule_power_per_depth+flow.wall_joule_power_per_depth
    assert flow.pressure_gradient*flow.volumetric_flow_rate == pytest.approx(lost, rel=1e-9)
    assert np.all(flow.axial_velocity[np.unique(np.asarray(mesh.triangles)[wall])] == 0)


def test_turning_the_duct_upside_down_or_cooling_it_changes_the_sign():
    """Heated upwards = cooled downwards; and a duct with z pointing down is the same duct."""
    up = solve("square", 5, 30)[0]
    down = solve("square", 5, -30, volumetric_flow_rate=-4.0)[0]
    assert np.allclose(down.flow.axial_velocity, -up.flow.axial_velocity, rtol=0, atol=1e-9)
    cooled = solve("square", 5, -30, inward_heat_flux=dict.fromkeys(("left", "right", "bottom", "top"), -1.0))[0]
    assert np.allclose(cooled.flow.axial_velocity, up.flow.axial_velocity, rtol=0, atol=1e-9)


def test_walls_of_one_temperature_volume_heat_and_electrodes():
    """The mean temperature of a wall group is one; the balance closes with every kind of heat and with a source."""
    result, _seen = solve("square", 5, 200, inward_heat_flux={"top": 1.0}, heat_source_density=0.5,
                          axially_uniform_heat={("left", "right"): 2.0}, wall_sheet_conductance={"bottom": 0.3},
                          prescribed_electric_potential={"left": 0.0, "right": 1.0})
    edges = result.heat.mesh.boundary_edges
    rise = result.heat.temperature_rise[np.unique(np.concatenate([edges["left"], edges["right"]]))]
    assert np.ptp(rise) <= 1e-9*np.ptp(result.heat.temperature_rise)
    assert sum(result.heat.heat_rate_per_depth.values()) == pytest.approx(2+2+0.5*4)
    assert max(result.relative_force_balance, result.heat.relative_energy_balance) <= 1e-9
    flow = result.flow
    given = flow.pressure_gradient*flow.volumetric_flow_rate+flow.inward_electric_power_per_depth
    assert given == pytest.approx(flow.viscous_dissipation_per_depth+flow.joule_power_per_depth
                                  + flow.wall_joule_power_per_depth, rel=1e-9)


def test_the_flows_own_heat_is_named_where_it_is_not_small():
    with pytest.warns(OwnHeatWarning) as caught:
        solve_buoyant_mhd_duct(section("square", 5)[0], **{
            **UNIT, "magnetic_flux_density": (0.0, 5.0), "volumetric_flow_rate": 4.0,
            "axial_gravitational_acceleration": 0.0, "inward_heat_flux": {"left": 1.0}})
    assert caught[0].message.share > 0.05


@pytest.mark.parametrize("change, message", [
    (dict(volumetric_flow_rate=0.0), "must not be 0"), (dict(isobaric_expansion_coefficient=-1.0), "must be >= 0"),
    (dict(mass_density=0.0), "mass_density"), (dict(axial_gravitational_acceleration=np.inf), "axial_grav"),
    (dict(inward_heat_flux={"lid": 1.0}), "unknown boundary edge tag"),
    (dict(magnetic_flux_density=(0.0, 1.0, 1.0)), "Bx, By")])
def test_bad_input_is_refused(change, message):
    with pytest.raises(ValueError, match=message):
        solve("square", 5, 1, **change)


def test_text_is_refused():
    with pytest.raises(TypeError, match="mass_density"):
        solve("square", 5, 1, mass_density="1 kg/m^3")
