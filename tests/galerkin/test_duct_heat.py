# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.duct_heat and the heat of a liquid-metal flow, against registered gates H1 to H11.

Lab study openphysics-mhd-heat. The values of ``SECTIONS`` are its spectral reference's (own error at most 1.5e-4); the
plates' values follow from Nu = 4/int F^2, F the integral of the velocity from the middle.
"""
import functools
import warnings

import numpy as np
import pytest

from galerkin import _p2_geometry as p2
from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.duct_heat import solve_duct_heat
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mhd import solve_mhd_flow
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

STILL, WALLS = (0.0, 0.0), ("left", "right", "bottom", "top")
UNIT = dict(dynamic_viscosity=1.0, electrical_conductivity=1.0)
ONE = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0)
COLD = dict(joule_heating=False, viscous_heating=False, **ONE)                      # the heat of the walls alone


def quiet(solve, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return solve(*args, **kwargs)


def tensor(x, y, region=None, mirror=lambda cx, cy: cx*cy > 0):
    """Two triangles in each box of the lines, the diagonals mirrored; ``region``(cx, cy) is True in "wall"."""
    nx, ny = len(x), len(y)
    grid = np.arange(nx*ny).reshape(ny, nx)
    a, b, c, d = (q.ravel() for q in (grid[:-1, :-1], grid[:-1, 1:], grid[1:, 1:], grid[1:, :-1]))
    cx, cy = np.tile((x[1:]+x[:-1])/2, ny-1), np.repeat((y[1:]+y[:-1])/2, nx-1)
    f = mirror(cx, cy)[:, None]
    triangles = np.concatenate([
        np.where(f, np.column_stack([a, b, d]), np.column_stack([a, b, c])),
        np.where(f, np.column_stack([b, c, d]), np.column_stack([a, c, d]))])
    borders = dict(zip(WALLS, (grid[:, 0], grid[:, -1], grid[0], grid[-1]), strict=True))
    names = {} if region is None else dict(regions=np.tile(region(cx, cy), 2).astype(int),
                                           region_names=["liquid", "wall"])
    return Mesh(np.column_stack([np.tile(x, ny), np.repeat(y, nx)]), triangles, borders,
                {tag: np.column_stack([s[:-1], s[1:]]) for tag, s in borders.items()}, **names)


def lines(first):
    """From -1 to 1, cells growing by 1.3 from ``first`` at most at both ends."""
    count = 4
    while 0.3/(1.3**count-1) > first:
        count += 1
    places = np.concatenate([[0.0], np.cumsum(1.3**np.arange(count))])
    return np.unique(np.round(np.concatenate([places/places[-1]-1, 1-places/places[-1]]), 14))


def integral(f, end=1.0):
    """int_0^end f."""
    t, w = np.polynomial.legendre.leggauss(120)
    return float(end/2*w@f(end*(1+t)/2))


def hartmann(ha):
    """The velocity over its mean and its integral from the middle, at y in half widths."""
    d = np.cosh(ha)-np.sinh(ha)/ha
    return (lambda y: (np.cosh(ha)-np.cosh(ha*y))/d), (lambda y: (y*np.cosh(ha)-np.sinh(ha*y)/ha)/d)


BETWEEN = dict(velocity_symmetry=("left", "right"), floating_electrodes=(("left",), ("right",)),
               volumetric_flow_rate=2.0)


@functools.lru_cache
def plates(ha, c=0.0):
    sheets = {"top": c, "bottom": c} if c else None
    return quiet(solve_mhd_duct, tensor(np.linspace(-0.5, 0.5, 3), lines(0.5/ha)), magnetic_flux_density=(0.0, ha),
                 wall_sheet_conductance=sheets, **BETWEEN, **UNIT)


@functools.lru_cache
def square(ha, c=0.0):
    return quiet(solve_mhd_duct, rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=max(ha, 3.0),
                                                       field_axis="y"),
                 magnetic_flux_density=(0.0, ha), volumetric_flow_rate=4.0,
                 wall_sheet_conductance={"top": c, "bottom": c} if c else None, **UNIT)


def measure(mesh):
    _gradient, area, _bary, weights, _points = p2.affine_geometry(mesh)
    return area[:, None]*weights


# -- H1: the flow's own heat --------------------------------------------------------------------------------------

@pytest.mark.parametrize("field, electrode", [((3.0, 8.0, 0.0), None), ((0.0, 0.0, 8.0), {"right": 1.0})])
def test_h1_the_heat_of_a_plane_flow_integrates_to_its_powers(field, electrode):
    mesh = rectangle_mesh(2.0, 1.0, 12, 8)
    flow = quiet(solve_mhd_flow, mesh, mass_density=1.0, magnetic_flux_density=field,
                 traction={"left": (1.0, 0.0), "right": STILL}, prescribed_velocity={"top": STILL, "bottom": STILL},
                 wall_sheet_conductance={"bottom": 0.3}, prescribed_electric_potential=electrode, **UNIT)
    weights = measure(mesh)
    joule, viscous = flow.heat_source_density(viscous=False), flow.heat_source_density(joule=False)
    assert np.sum(weights*joule) == pytest.approx(flow.joule_power_per_depth, rel=1e-12)
    assert np.sum(weights*viscous) == pytest.approx(flow.viscous_dissipation_per_depth, rel=1e-12)
    assert np.array_equal(flow.heat_source_density(), joule+viscous)
    assert 2.0*flow.heat_record.walls["bottom"] == pytest.approx(flow.wall_joule_power_per_depth, rel=1e-12)


def test_h1_h9_the_heat_of_a_duct_is_the_power_that_drives_it():
    flow = quiet(solve_mhd_duct, rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=20.0, field_axis="y"),
                 magnetic_flux_density=(5.0, 19.0), pressure_gradient=1.0,
                 wall_sheet_conductance={"top": 0.1, "left": 0.2}, **UNIT)
    weights = measure(flow.mesh)
    joule = flow.heat_source_density(viscous=False)
    assert np.sum(weights*joule) == pytest.approx(flow.joule_power_per_depth, rel=1e-12)
    result = solve_duct_heat(flow, inward_heat_flux={"top": 1e-3}, axially_uniform_heat={"bottom": 2e-3},
                             heat_source_density=1e-3, **ONE)
    rates = result.heat_rate_per_depth
    assert rates["thin walls"] == pytest.approx(flow.wall_joule_power_per_depth, rel=1e-12)
    power = flow.pressure_gradient*flow.volumetric_flow_rate+flow.inward_electric_power_per_depth
    assert rates["joule"]+rates["viscous"]+rates["thin walls"] == pytest.approx(power, rel=1e-10)
    assert rates["walls"] == pytest.approx(4e-3, rel=1e-12) and rates["source"] == pytest.approx(4e-3, rel=1e-12)
    assert result.axial_temperature_gradient*flow.volumetric_flow_rate == pytest.approx(sum(rates.values()), rel=1e-12)
    assert result.relative_energy_balance <= 1e-10


# -- H2, H3, H8: between plates -----------------------------------------------------------------------------------

@pytest.mark.parametrize("ha", [10.0, 20.0, 50.0, 100.0])
def test_h2_the_nusselt_number_between_plates(ha):
    flow, (_v, f) = plates(ha), hartmann(ha)
    result = solve_duct_heat(flow, inward_heat_flux={"top": 1.0, "bottom": 1.0}, **COLD)
    drop = integral(lambda y: f(y)**2)
    assert result.nusselt_number*4/flow.hydraulic_diameter == pytest.approx(4/drop, rel=1e-3)
    assert result.wall_nusselt_number["top"] == pytest.approx(result.nusselt_number, rel=1e-9)
    y = np.asarray(flow.mesh.nodes)[:, 1]
    exact = np.array([drop-integral(f)+integral(f, abs(place)) for place in y])
    assert np.abs(result.temperature_rise[:len(y)]-exact).max() <= 2e-3*drop


@pytest.mark.parametrize("c", [0.0, 0.1])
def test_h3_the_flows_own_heat_between_plates(c):
    ha = 20.0
    (v, f), d, electric = hartmann(ha), np.cosh(ha)-np.sinh(ha)/ha, 1/(1+c)

    def heat(y):
        return (ha*(v(y)-electric))**2+(ha*np.sinh(ha*y)/d)**2
    gain = 1+integral(heat)+c*(ha*electric)**2
    drop = integral(lambda y: f(y)*(gain*f(y)-np.array([integral(heat, place) for place in y])))
    result = solve_duct_heat(plates(ha, c), inward_heat_flux={"top": 1.0, "bottom": 1.0}, **ONE)
    assert result.axial_temperature_gradient == pytest.approx(gain, rel=2e-3)
    assert result.wall_temperature_rise["top"] == pytest.approx(drop, rel=2e-3)


def test_h8_solid_walls_conduct_and_heat():
    """Walls 0.2 thick, half as good for current and three times for heat, the top heated outside."""
    ha, thick, sigma, k, flux = 20.0, 0.2, 0.5, 3.0, 1000.0
    y = np.concatenate([[-1-thick, -1-thick/2], lines(0.5/ha), [1+thick/2, 1+thick]])
    mesh = tensor(np.linspace(-0.5, 0.5, 3), y, region=lambda cx, cy: abs(cy) > 1)
    flow = quiet(solve_mhd_duct, mesh, dynamic_viscosity={"liquid": 1.0},
                 electrical_conductivity={"liquid": 1.0, "wall": sigma}, magnetic_flux_density=(0.0, ha),
                 solid_regions=("wall",), **BETWEEN)
    result = solve_duct_heat(flow, thermal_conductivity={"liquid": 1.0, "wall": k},
                             volumetric_heat_capacity={"liquid": 1.0}, inward_heat_flux={"top": flux})
    (v, f), d, electric = hartmann(ha), np.cosh(ha)-np.sinh(ha)/ha, ha/(1+sigma*thick)
    wall = sigma*electric**2                                                                # W/m^3 in the walls

    def heat(y):
        return (ha*v(y)-electric)**2+(ha*np.sinh(ha*y)/d)**2
    gain = (flux+2*wall*thick+2*integral(heat))/2

    def slope(y):                                                        # the odd part of k dT/dy; the even is flux/2
        return gain*f(y)-np.array([integral(heat, place) for place in y])
    even = integral(lambda y: slope(y)*(1-(1-f(y))))                          # wall over bulk, as int slope int_0^y v
    top, bottom = flux/2+even, -flux/2+even
    outer = {"top": top+(flux*thick+wall*thick**2/2)/k, "bottom": bottom+wall*thick**2/2/k}
    for tag, exact in outer.items():
        assert result.wall_temperature_rise[tag] == pytest.approx(exact, abs=2e-3*outer["top"])
    assert result.wall_temperature_rise["interface with wall"] == pytest.approx(even, abs=2e-3*outer["top"])
    assert result.axial_temperature_gradient == pytest.approx(gain, rel=2e-3)
    assert result.wall_nusselt_number == {}                                          # no exterior wall of the liquid


# -- H4 to H6, H10: sections --------------------------------------------------------------------------------------

def test_h4_order_three_with_two_conductivities():
    errors = []
    for cells in (6, 12):
        line = np.linspace(-1.0, 1.0, 2*cells+1)
        mesh = tensor(line, line, region=lambda cx, cy: cx > 0)
        flow = quiet(solve_mhd_duct, mesh, magnetic_flux_density=(0.0, 3.0), pressure_gradient=1.0, **UNIT)

        def minus_laplacian(p):
            x, y = np.pi*p[:, 0]/2, np.pi*p[:, 1]
            return np.pi**2*np.sin(x)*(0.25*(1+0.5*np.cos(y))+0.5*np.cos(y))
        result = solve_duct_heat(flow, thermal_conductivity={"liquid": 1.0, "wall": 3.0}, volumetric_heat_capacity=1.0,
                                 heat_source_density=minus_laplacian, joule_heating=False, viscous_heating=False)
        _g, _area, bary, _w, points = p2.affine_geometry(mesh)
        x, y = points[..., 0], points[..., 1]
        weights, dofs, basis = measure(mesh), p2.space(mesh).cells, p2.basis(bary)
        exact = np.sin(np.pi*x/2)/np.where(x > 0, 3.0, 1.0)*(1+0.5*np.cos(np.pi*y))
        carried = weights*(flow.axial_velocity[dofs]@basis.T)
        exact -= np.sum(carried*exact)/np.sum(carried)
        errors.append(np.sqrt(np.sum(weights*(result.temperature_rise[dofs]@basis.T-exact)**2)))
    assert np.log2(errors[0]/errors[1]) >= 2.8


#: (Ha, c of the walls across the field): Nu with one wall temperature, Nu with a uniform flux
SECTIONS = {(0.0, 0.0): (3.6079507, 3.0873818), (20.0, 0.0): (5.0630642, 4.2206587),
            (20.0, 0.1): (5.5318065, 4.6203094), (100.0, 0.0): (6.0615511, 5.0577294),
            (100.0, 0.1): (8.2560426, 6.4641891)}


@pytest.mark.parametrize("case", SECTIONS)
def test_h5_the_square_duct_against_the_spectral_reference(case):
    flow, (one, uniform) = square(*case), SECTIONS[case]
    result = solve_duct_heat(flow, axially_uniform_heat={WALLS: 8.0}, **COLD)
    assert result.nusselt_number == pytest.approx(one, rel=5e-3)
    assert np.ptp(list(result.wall_temperature_rise.values())) <= 1e-12*result.wall_temperature_rise["top"]
    result = solve_duct_heat(flow, inward_heat_flux=dict.fromkeys(WALLS, 1.0), **COLD)
    assert result.nusselt_number == pytest.approx(uniform, rel=5e-3)


def test_h6_an_oblique_field_and_one_heated_wall():
    angle, line = np.pi/6, lines(1/60)
    flow = quiet(solve_mhd_duct, tensor(2*line, line), magnetic_flux_density=(30*np.sin(angle), 30*np.cos(angle)),
                 volumetric_flow_rate=8.0, **UNIT)
    result = solve_duct_heat(flow, inward_heat_flux={"top": 1.0}, **COLD)
    assert result.wall_nusselt_number == {"top": pytest.approx(3.8630188, rel=1e-2)}


def test_h10_a_quarter_stands_for_the_full_section_and_the_flow_may_turn_round():
    line = lines(1/40)
    given = dict(magnetic_flux_density=(0.0, 20.0), **UNIT)
    sheets = {"top": 0.1, "bottom": 0.1}
    full, back = (quiet(solve_mhd_duct, tensor(line, line), pressure_gradient=drive, wall_sheet_conductance=sheets,
                        **given) for drive in (1.0, -1.0))
    part = quiet(solve_mhd_duct, tensor(line[line >= 0], line[line >= 0]), pressure_gradient=1.0,
                 wall_sheet_conductance={"top": 0.1}, velocity_symmetry=("left", "bottom"), **given)
    a, b = (solve_duct_heat(flow, inward_heat_flux=dict.fromkeys(WALLS, 1e-2), **ONE) for flow in (full, back))
    c = solve_duct_heat(part, inward_heat_flux={"top": 1e-2, "right": 1e-2}, **ONE)
    for name in ("axial_temperature_gradient", "nusselt_number", "maximum_temperature_rise"):
        assert getattr(c, name) == pytest.approx(getattr(a, name), rel=1e-9)
    assert b.axial_temperature_gradient == pytest.approx(-a.axial_temperature_gradient, rel=1e-9)
    np.testing.assert_allclose(b.temperature_rise, a.temperature_rise, atol=1e-9*a.maximum_temperature_rise)


# -- H7: the plane solvers ----------------------------------------------------------------------------------------

def test_h7_a_channel_develops_the_nusselt_number_of_the_plates():
    ha, length, peclet = 20.0, 24.0, 10.0
    mesh = tensor(np.linspace(0, length, 97), lines(0.5/ha),
                  mirror=lambda cx, cy: np.where(cx < length/2, cy < 0, cy > 0))
    flow = quiet(solve_mhd_flow, mesh, mass_density=0.0, magnetic_flux_density=(0.0, ha, 0.0),
                 prescribed_velocity={"top": STILL, "bottom": STILL}, traction={"left": (1.0, 0.0), "right": STILL},
                 spanwise_electric_field=0.0, **UNIT)
    mean = flow.volumetric_flow_rate_per_depth["right"]/2
    heat = solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=peclet/mean,
                                prescribed_velocity=flow, prescribed_temperature={"left": 0.0},
                                inward_heat_flux={"top": 1.0, "bottom": 1.0}, element_order=2)
    nodes = np.asarray(mesh.nodes)
    points = np.concatenate([nodes, nodes[heat.edges].mean(axis=1)])
    t, w = np.polynomial.legendre.leggauss(4)
    t = (1+t)/2
    shapes = np.stack([(1-t)*(1-2*t), 4*t*(1-t), t*(2*t-1)])

    def bulk_and_wall(x):
        on = np.flatnonzero(abs(points[:, 0]-x) < 1e-9)
        on = on[np.argsort(points[on, 1])]
        y, rise = points[on, 1], heat.temperature[on]
        u, value = (np.stack([q[:-2:2], q[1:-1:2], q[2::2]], axis=1)@shapes for q in (flow.velocity[on, 0], rise))
        size = (y[2::2]-y[:-2:2])/2
        return size@((u*value)@w)/(size@(u@w)), (rise[0]+rise[-1])/2
    _v, f = hartmann(ha)
    (early, _), (late, wall) = bulk_and_wall(12.0), bulk_and_wall(20.0)
    assert 4/(wall-late) == pytest.approx(4/integral(lambda y: f(y)**2), rel=5e-3)
    assert (late-early)/8 == pytest.approx(1/peclet, rel=2e-3)


def test_a_flow_heats_its_own_plane():
    mesh = rectangle_mesh(2.0, 1.0, 12, 8)
    flow = quiet(solve_mhd_flow, mesh, mass_density=1.0, magnetic_flux_density=(0.0, 8.0, 0.0),
                 traction={"left": (1.0, 0.0), "right": STILL}, prescribed_velocity={"top": STILL, "bottom": STILL},
                 **UNIT)
    source = flow.heat_source_density()
    heat = solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=flow,
                                prescribed_temperature={"left": 0.0}, heat_source_density=source, element_order=2,
                                stabilization="none")
    power = flow.joule_power_per_depth+flow.viscous_dissipation_per_depth
    assert heat.generated_heat_rate_per_depth.sum() == pytest.approx(power, rel=1e-12)
    for wrong in (source[:-1], source[:, :3], source*np.nan):
        with pytest.raises(ValueError, match="one value per triangle and quadrature point"):
            solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=flow,
                                 prescribed_temperature={"left": 0.0}, heat_source_density=wrong)


# -- input --------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("change, message", [
    (dict(inward_heat_flux={"lid": 1.0}), "unknown boundary edge tag 'lid'"),
    (dict(inward_heat_flux={"left": 1.0}), "'left' is a symmetry side"),
    (dict(inward_heat_flux={"top": 1.0}, axially_uniform_heat={"top": 1.0}), "two thermal conditions"),
    (dict(axially_uniform_heat={("top", 3): 1.0}), "a tuple of them"),
    (dict(inward_heat_flux=1.0), "must map boundary edge tags"),
    (dict(inward_heat_flux={"top": np.inf}), "finite"),
    (dict(thermal_conductivity=0.0), "thermal_conductivity"),
    (dict(volumetric_heat_capacity=0.0), "volumetric_heat_capacity"),
    (dict(joule_heating=1), "joule_heating must be True or False")])
def test_bad_input_is_refused(change, message):
    with pytest.raises(ValueError, match=message):
        solve_duct_heat(plates(10.0), **{**ONE, **change})


def test_groups_that_touch_and_flows_that_carry_nothing_are_refused():
    with pytest.raises(ValueError, match="touches another group"):
        solve_duct_heat(square(20.0), axially_uniform_heat={"top": 1.0, "left": 1.0}, **ONE)
    still = quiet(solve_mhd_duct, square(20.0).mesh, magnetic_flux_density=(0.0, 20.0), volumetric_flow_rate=0.0,
                  **UNIT)
    with pytest.raises(ValueError, match="no net flow rate"):
        solve_duct_heat(still, inward_heat_flux={"top": 1.0}, **ONE)
    with pytest.raises(TypeError, match="MhdDuctResult"):
        solve_duct_heat(1.0, **ONE)
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_duct_heat(still, thermal_conductivity="1 W/(m K)", volumetric_heat_capacity=1.0)


# -- what a review found: the field, overlapping tags, means along a wall -----------------------------------------

def test_the_heat_is_that_of_the_field_at_the_solve():
    """An array changed afterwards, or a callback over a variable that moved on, once gave the heat of another field."""
    duct = rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=5.0, field_axis="y")
    given, strength = np.array([0.0, 5.0]), [5.0]
    flows = [quiet(solve_mhd_duct, duct, magnetic_flux_density=field, pressure_gradient=1.0, **UNIT)
             for field in (given, lambda x, y: np.stack([0*x, 0*x+strength[0]], axis=-1))]
    plane, field = rectangle_mesh(2.0, 1.0, 12, 8), np.array([0.0, 5.0, 0.0])
    open_ends = dict(mass_density=0.0, traction={"left": (1.0, 0.0), "right": STILL},
                     prescribed_velocity={"top": STILL, "bottom": STILL}, **UNIT)
    planar = [quiet(solve_mhd_flow, plane, magnetic_flux_density=b, **open_ends)
              for b in (field, lambda x, y: np.stack([0*x, 0*x+strength[0], 0*x], axis=-1))]
    given[:], strength[0], field[:] = (0.0, 40.0), 40.0, (0.0, 40.0, 0.0)
    for flow in (*flows, *planar):
        joule = np.sum(measure(flow.mesh)*flow.heat_source_density(viscous=False))
        assert joule == pytest.approx(flow.joule_power_per_depth, rel=1e-12)
    for flow in flows:
        assert solve_duct_heat(flow, **ONE).heat_rate_per_depth["joule"] == pytest.approx(flow.joule_power_per_depth,
                                                                                         rel=1e-12)


def test_the_properties_are_those_at_the_solve():
    conductivity, viscosity = np.array(1.0), np.array(1.0)
    flow = quiet(solve_mhd_duct, square(0.0).mesh, magnetic_flux_density=(0.0, 3.0), pressure_gradient=1.0,
                 dynamic_viscosity=viscosity, electrical_conductivity=conductivity)
    conductivity[...], viscosity[...] = 7.0, 7.0
    total = np.sum(measure(flow.mesh)*flow.heat_source_density())
    assert total == pytest.approx(flow.joule_power_per_depth+flow.viscous_dissipation_per_depth, rel=1e-12)


def with_heater(first):
    """The square of ``square(0)`` with a tag "heater" on the right half of the top, listed before or after "top"."""
    mesh = square(0.0).mesh
    top = np.asarray(mesh.boundary_edges["top"])
    part = {"heater": top[np.asarray(mesh.nodes)[top][:, :, 0].mean(axis=1) > 0]}
    edges = {**part, **mesh.boundary_edges} if first else {**mesh.boundary_edges, **part}
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, edges)


@pytest.mark.parametrize("first", [True, False])
@pytest.mark.parametrize("sheet", [None, {"heater": 0.1}])
def test_a_tag_keeps_the_edges_it_shares_with_another(first, sheet):
    flow = quiet(solve_mhd_duct, with_heater(first), magnetic_flux_density=(0.0, 3.0), volumetric_flow_rate=4.0,
                 wall_sheet_conductance=sheet, **UNIT)
    whole = solve_duct_heat(flow, inward_heat_flux={"top": 1.0}, **COLD)
    assert whole.heat_rate_per_depth["walls"] == pytest.approx(2.0, rel=1e-12)
    part = solve_duct_heat(flow, inward_heat_flux={"heater": 1.0}, **COLD)
    assert part.heat_rate_per_depth["walls"] == pytest.approx(1.0, rel=1e-12)
    x, y = np.asarray(flow.mesh.nodes).T
    points = np.concatenate([np.column_stack([x, y]), flow.mesh.nodes[flow.edges].mean(axis=1)])
    on = np.flatnonzero(abs(points[:, 1]-1) < 1e-12)
    on = on[np.argsort(points[on, 0])]
    place, rise = points[on, 0], part.temperature_rise[on]
    pieces = (place[2::2]-place[:-2:2])*(rise[:-2:2]+4*rise[1:-1:2]+rise[2::2])/6
    assert part.wall_temperature_rise["top"] == pytest.approx(pieces.sum()/2, rel=1e-12)
    half = place[1:-1:2] > 0
    assert part.wall_temperature_rise["heater"] == pytest.approx(pieces[half].sum(), rel=1e-12)
    with pytest.raises(ValueError, match="share an edge"):
        solve_duct_heat(flow, inward_heat_flux={"top": 1.0, "heater": 1.0}, **COLD)


def test_a_wall_beside_liquid_and_solid_counts_every_edge_once():
    y = np.concatenate([lines(1/40), [1.25, 1.5]])
    mesh = tensor(np.linspace(-1.0, 1.0, 9), y, region=lambda cx, cy: cy > 1)
    flow = quiet(solve_mhd_duct, mesh, dynamic_viscosity={"liquid": 1.0}, electrical_conductivity=1.0,
                 magnetic_flux_density=(0.0, 5.0), volumetric_flow_rate=4.0, solid_regions=("wall",))
    result = solve_duct_heat(flow, inward_heat_flux={"top": 1.0}, thermal_conductivity={"liquid": 1.0, "wall": 3.0},
                             volumetric_heat_capacity={"liquid": 1.0, "wall": 0.0})             # not used, so 0 will do
    points = np.concatenate([mesh.nodes, mesh.nodes[flow.edges].mean(axis=1)])
    on = np.flatnonzero(abs(points[:, 0]+1) < 1e-12)
    on = on[np.argsort(points[on, 1])]
    place, rise = points[on, 1], result.temperature_rise[on]
    mean = np.sum((place[2::2]-place[:-2:2])*(rise[:-2:2]+4*rise[1:-1:2]+rise[2::2]))/6/2.5
    assert result.wall_temperature_rise["left"] == pytest.approx(mean, rel=1e-12)
    assert "interface with wall" in result.wall_temperature_rise


def test_the_flows_own_array_is_a_source_of_the_duct_too():
    flow = quiet(solve_mhd_duct, square(0.0).mesh, magnetic_flux_density=(0.0, 3.0), pressure_gradient=1.0, **UNIT)
    own = solve_duct_heat(flow, **ONE)
    given = solve_duct_heat(flow, heat_source_density=flow.heat_source_density(), **COLD)
    np.testing.assert_allclose(given.temperature_rise, own.temperature_rise, atol=1e-12*own.maximum_temperature_rise)
    assert given.nusselt_number is None and own.nusselt_number is None                     # no heat through the walls
    with pytest.raises(ValueError, match="one value per triangle and quadrature point"):
        solve_duct_heat(flow, heat_source_density=np.ones((len(flow.mesh.triangles), 12)), **ONE)


def test_no_nusselt_number_where_the_heats_of_the_walls_cancel():
    result = solve_duct_heat(square(0.0), inward_heat_flux={"left": 1.0, "right": -1.0}, **COLD)
    assert result.nusselt_number is None and result.wall_nusselt_number["left"] > 0


def test_the_refusals_say_what_is_wrong():
    mesh = square(0.0).mesh
    inner = np.asarray(mesh.triangles)[len(mesh.triangles)//2][None, :2]
    tagged = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, "inside": inner})
    flow = quiet(solve_mhd_duct, tagged, magnetic_flux_density=(0.0, 3.0), volumetric_flow_rate=4.0, **UNIT)
    with pytest.raises(ValueError, match="'inside' must hold exterior edges only"):
        solve_duct_heat(flow, inward_heat_flux={"inside": 1.0}, **ONE)
    with pytest.raises(ValueError, match="MhdFlowResult"):
        solve_conjugate_heat(mesh, prescribed_velocity=flow, prescribed_temperature={"left": 0.0}, **ONE)


def test_a_group_may_name_an_edge_twice():
    """A part of a wall adds nothing to a group that has the whole wall: one temperature, the same heat."""
    flow = quiet(solve_mhd_duct, with_heater(True), magnetic_flux_density=(0.0, 3.0), volumetric_flow_rate=4.0, **UNIT)
    one = solve_duct_heat(flow, axially_uniform_heat={"top": 2.0}, **COLD)
    both = solve_duct_heat(flow, axially_uniform_heat={("top", "heater"): 2.0}, **COLD)
    assert np.array_equal(both.temperature_rise, one.temperature_rise)
    assert both.wall_nusselt_number == {"top": one.wall_nusselt_number["top"],
                                        "heater": one.wall_nusselt_number["top"]}
    with pytest.raises(ValueError, match="'top' stands twice in one group"):
        solve_duct_heat(flow, axially_uniform_heat={("top", "top"): 2.0}, **COLD)


@pytest.mark.parametrize("flags", [dict(joule="no"), dict(viscous=0), dict(joule=None)])
def test_a_flag_of_the_flows_heat_is_true_or_false(flags):
    with pytest.raises(ValueError, match="must be True or False"):
        square(0.0).heat_source_density(**flags)
