"""Solid walls and curved thin walls in galerkin.mhd_duct: gates W5 to W10 of the conducting-wall registration.

The finest pipe (128 sides) and the refined thick walls were judged by the study's script, or are marked slow here.
"""
import math
import warnings

import numpy as np
import pytest

from galerkin.mesh import Mesh, disk_mesh, rectangle_mesh
from galerkin.mhd_duct import MhdLayerWarning, rectangular_duct_mesh, solve_mhd_duct
from refsol.mhd_duct import mhd_duct_with_thick_walls, mhd_pipe

HA = 20.0
FIELD = dict(dynamic_viscosity=1.0, pressure_gradient=1.0, magnetic_flux_density=(0.0, HA))
SIDES = ("bottom", "top", "left", "right")


def graded(refinements=0):
    return rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=HA, field_axis="y", refinements=refinements)


def grid(x, y):
    mesh = rectangle_mesh(1.0, 1.0, len(x)-1, len(y)-1)
    return Mesh(np.column_stack([np.tile(x, len(y)), np.repeat(y, len(x))]), mesh.triangles, mesh.boundary,
                mesh.boundary_edges)


def walled(thickness, refinements=0):
    """The graded square of liquid between two solid Hartmann walls."""
    x, y = (np.unique(np.round(graded(refinements).nodes[:, k], 14)) for k in (0, 1))
    wall = np.linspace(0, thickness, 6*2**refinements+1)[1:]
    mesh = grid(x, np.concatenate([-1-wall[::-1], y, 1+wall]))
    mesh.regions = (np.abs(mesh.nodes[mesh.triangles].mean(axis=1)[:, 1]) > 1).astype(int)
    mesh.region_names = ["liquid", "wall"]
    return mesh


def solve_walled(thickness, refinements=0, conductivity=None, solid=("wall",), mesh=None, **extra):
    sigma = {"liquid": 1.0, "wall": 0.1/thickness if conductivity is None else conductivity}
    return solve_mhd_duct(mesh or walled(thickness, refinements), electrical_conductivity=sigma, solid_regions=solid,
                          **{**FIELD, **extra})


def series(thickness):
    return mhd_duct_with_thick_walls([(0.0, 0.0)], length=(2.0, 2.0), thickness=thickness, dynamic_viscosity=1.0,
                                     electrical_conductivity=(1.0, 0.1/thickness), magnetic_flux_density=HA,
                                     pressure_gradient=1.0)


def balance(flow):
    return abs(flow.pressure_gradient*flow.volumetric_flow_rate
               / (flow.viscous_dissipation_per_depth+flow.joule_power_per_depth+flow.wall_joule_power_per_depth)-1)


def net_current(flow):
    p, e, area = flow.mesh.nodes, flow.wall_edges, flow.mesh.areas()
    total = area@flow.current_density+flow.wall_sheet_current_density@(p[e[:, 1]]-p[e[:, 0]])
    return np.abs(total).max()/(area@np.hypot(*flow.current_density.T))


def test_w7_w9_w10_a_wall_resolved_in_the_mesh():
    with warnings.catch_warnings():
        warnings.simplefilter("error", MhdLayerWarning)
        flow = solve_walled(0.1)
    assert flow.volumetric_flow_rate == pytest.approx(series(0.1).volumetric_flow_rate, rel=1e-4)
    assert balance(flow) <= 1e-8 and net_current(flow) <= 1e-9
    # geometry, mean velocity and Hartmann number are those of the liquid, a square of side 2
    assert flow.hydraulic_diameter == pytest.approx(2.0) and flow.hartmann_number == pytest.approx(HA)
    assert flow.mean_axial_velocity == pytest.approx(flow.volumetric_flow_rate/4)
    y = np.concatenate([flow.mesh.nodes, flow.mesh.nodes[flow.edges].mean(axis=1)])[:, 1]
    assert np.all(flow.axial_velocity[np.abs(y) >= 1-1e-12] == 0)
    # the power splits into liquid and wall
    wall = flow.mesh.regions == 1
    mean = flow.mesh.areas()*np.sum(flow.current_density**2, axis=1)
    assert flow.wall_joule_power_per_depth == pytest.approx(mean[wall].sum(), rel=2e-2)
    assert flow.joule_power_per_depth > mean[~wall].sum()            # the power of a mean is less than the mean power
    assert set(flow.hartmann_layer_cells) == {"interface with wall"} and set(flow.side_layer_cells) == {"left", "right"}


@pytest.mark.slow
def test_w7_w8_thick_walls_approach_the_thin_one():
    thin = solve_mhd_duct(graded(1), electrical_conductivity=1.0, wall_sheet_conductance={"bottom": 0.1, "top": 0.1},
                          **FIELD).volumetric_flow_rate
    gaps = []
    for thickness in (0.2, 0.1, 0.05):
        flow = solve_walled(thickness, 1).volumetric_flow_rate
        assert flow == pytest.approx(series(thickness).volumetric_flow_rate, rel=1e-4)
        gaps.append(flow-thin)
    assert np.all(np.log2(np.array(gaps[:-1])/gaps[1:]) >= 1.8)


@pytest.mark.parametrize("tags, groups", [
    (("bottom", "top"), (("bottom",), ("top",))), pytest.param(SIDES, (SIDES,), marks=pytest.mark.slow)])
def test_w5_the_limits_of_the_conductance(tags, groups):
    mesh, fluid = graded(), dict(electrical_conductivity=1.0, **FIELD)
    perfect = solve_mhd_duct(mesh, floating_electrodes=groups, **fluid)
    for ratio, other in ((1e-8, solve_mhd_duct(mesh, **fluid)), (1e8, perfect), (1e14, perfect)):
        flow = solve_mhd_duct(mesh, wall_sheet_conductance=dict.fromkeys(tags, ratio), **fluid)
        assert np.abs(flow.axial_velocity-other.axial_velocity).max() <= 1e-6*other.axial_velocity.max()
        assert balance(flow) <= 1e-8 and net_current(flow) <= 1e-9


def pipe(sides):
    """A polygon with rings graded to the wall for Hartmann number 20; both directions halve together."""
    lines = np.unique(np.round(graded().nodes[:, 1], 14))
    rings = lines[lines >= -1e-12]
    for _ in range(int(math.log2(sides/32))):
        rings = np.insert(rings, np.arange(1, len(rings)), (rings[1:]+rings[:-1])/2)
    mesh = disk_mesh(rings[1:], 1, sides)
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)


@pytest.mark.parametrize("ratio", [pytest.param(0.0, marks=pytest.mark.slow), 0.1, 1.0])
def test_w6_a_pipe_with_a_thin_wall(ratio):
    exact = mhd_pipe([(0.0, 0.0)], radius=1.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                     pressure_gradient=1.0, magnetic_flux_density=HA, wall_sheet_conductance=ratio).volumetric_flow_rate
    errors = []
    for sides in (32, 64):
        flow = solve_mhd_duct(pipe(sides), electrical_conductivity=1.0, wall_sheet_conductance={"outer": ratio},
                              **FIELD)
        errors.append(1-flow.volumetric_flow_rate/exact)
        assert balance(flow) <= 1e-8 and net_current(flow) <= 1e-9
    # the polygon's missing area dominates: 128 sides give 4.8e-4 to 6.7e-4 (gate 2e-3)
    assert 0 < errors[1] < 3e-3 and np.log2(errors[0]/errors[1]) >= 1.8


@pytest.mark.parametrize("fault", [dict(solid=()), dict(conductivity=1.0)])                   # injections 9 and 10
def test_a_moving_or_misread_solid_is_caught(fault):
    flow = solve_walled(0.05, **fault)
    assert abs(flow.volumetric_flow_rate/series(0.05).volumetric_flow_rate-1) > 1e-2


def test_the_layer_warning_looks_at_the_liquid_side_of_an_interface():
    mesh = grid(np.linspace(-1, 1, 41), np.concatenate([np.linspace(-1.2, -1, 41), np.linspace(-1, 1, 11)[1:]]))
    mesh.regions = (mesh.nodes[mesh.triangles].mean(axis=1)[:, 1] < -1).astype(int)
    mesh.region_names = ["liquid", "wall"]
    with pytest.warns(MhdLayerWarning) as seen:
        solve_walled(0.2, mesh=mesh)
    assert {w.message.tag for w in seen} == {"interface with wall", "top"}


def test_a_symmetry_plane_a_viscosity_table_and_two_coupled_ducts():
    whole = solve_walled(0.1)
    mesh = walled(0.1)
    right = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] > 0
    kept, inverse = np.unique(mesh.triangles[right], return_inverse=True)
    index = np.full(mesh.num_nodes, -1)
    index[kept] = np.arange(len(kept))
    sides = {tag: index[e][np.all(index[e] >= 0, axis=1)] for tag, e in mesh.boundary_edges.items() if tag != "left"}
    line = np.flatnonzero(np.abs(mesh.nodes[kept, 0]) < 1e-12)
    sides["middle"] = np.column_stack([line[:-1], line[1:]])
    half = Mesh(mesh.nodes[kept], inverse.reshape(-1, 3), {}, sides, mesh.regions[right], mesh.region_names)
    flow = solve_walled(0.1, mesh=half, dynamic_viscosity={"liquid": 1.0}, velocity_symmetry=("middle",),
                        prescribed_electric_potential={"middle": 0.0})
    assert 2*flow.volumetric_flow_rate == pytest.approx(whole.volumetric_flow_rate, rel=1e-4)
    assert flow.hydraulic_diameter == pytest.approx(2.0)

    # two liquids with one conducting wall between them: the currents of both close through it
    y = np.linspace(-1, 1, 41)
    pair = grid(np.linspace(0, 1, 11), np.concatenate([y-1.1, [0.0], y+1.1]))
    height = pair.nodes[pair.triangles].mean(axis=1)[:, 1]
    pair.regions, pair.region_names = (np.abs(height) < 0.1).astype(int), ["liquid", "wall"]
    both = solve_walled(0.2, mesh=pair, conductivity=1.0)
    assert both.volumetric_flow_rate > 0 and balance(both) <= 1e-8 and net_current(both) <= 1e-9
    assert both.hydraulic_diameter == pytest.approx(4*4/12)


@pytest.mark.parametrize("change, message", [
    (dict(solid="wall"), "tuple of mesh region names"), (dict(solid=("lid",)), "not one of"),
    (dict(solid=("wall", "liquid")), "no liquid")])
def test_refusals_of_solid_regions(change, message):
    with pytest.raises(ValueError, match=message):
        solve_walled(0.1, **change)
    with pytest.raises(ValueError, match="named regions"):
        solve_mhd_duct(graded(), electrical_conductivity=1.0, solid_regions=("wall",), **FIELD)
