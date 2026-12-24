# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin.buoyant_flow`` with a uniform magnetic field in the plane. The names B3 to B9 are the registered checks
(docs/packages/galerkin/buoyant_flow.md#a-magnetic-field-in-the-plane); the values of ``CAVITY`` are those of a
scikit-fem solution of the lab, with its own error below 1e-3."""
import warnings

import numpy as np
import pytest

from galerkin import buoyant_flow
from galerkin.buoyant_flow import solve_buoyant_flow
from galerkin.mesh import Mesh
from galerkin.mhd import MhdLayerWarning, solve_mhd_flow

WALLS = ("left", "right", "bottom", "top")


def tensor(x, y):
    """Named region "liquid"; the diagonals alternate, so that no corner triangle has its three vertices on walls."""
    nx, ny = len(x), len(y)
    i = np.arange(nx*ny).reshape(ny, nx)
    a, b, c, d = (q.ravel() for q in (i[:-1, :-1], i[:-1, 1:], i[1:, 1:], i[1:, :-1]))
    even = ((np.arange(ny-1)[:, None]+np.arange(nx-1)) % 2 == 0).ravel()[:, None]
    triangles = np.concatenate([np.where(even, np.column_stack([a, b, c]), np.column_stack([a, b, d])),
                                np.where(even, np.column_stack([a, c, d]), np.column_stack([b, c, d]))])
    sides = dict(zip(WALLS, (i[:, 0], i[:, -1], i[0], i[-1]), strict=True))
    return Mesh(np.column_stack([np.tile(x, ny), np.repeat(y, nx)]), triangles, sides,
                {tag: np.column_stack([line[:-1], line[1:]]) for tag, line in sides.items()},
                np.zeros(len(triangles), dtype=int), ["liquid"])


def cavity_mesh(cells):
    """An even number of cells a side, graded to the walls, with the diagonals cutting off every corner."""
    s = np.linspace(-1, 1, cells+1)
    x = 0.5+0.5*np.tanh(2*s)/np.tanh(2)
    x[0], x[cells//2], x[-1] = 0, 0.5, 1
    return tensor(x, x)


def cavity(mesh, rayleigh, prandtl, hartmann=None, angle=0.0, **change):
    """A square cavity hot on the left, in units of its width and the thermal diffusivity; ``angle`` from y to x."""
    field = {} if hartmann is None else dict(electrical_conductivity=prandtl, magnetic_flux_density=(
        hartmann*np.sin(angle), hartmann*np.cos(angle)))
    given = dict(fluid_regions="liquid", mass_density=1.0, dynamic_viscosity=prandtl, volumetric_heat_capacity=1.0,
                 isobaric_expansion_coefficient=1.0, reference_temperature=0.0, thermal_conductivity=1.0,
                 gravitational_acceleration=(0.0, -rayleigh*prandtl), stabilization="none",
                 prescribed_velocity=dict.fromkeys(WALLS, (0.0, 0.0)),
                 prescribed_temperature={"left": 0.5, "right": -0.5})
    return solve_buoyant_flow(mesh, **{**given, **field, **change})


def nusselt(result):
    mesh = result.fluid_mesh
    place = {tuple(sorted(e)): k+len(mesh.nodes) for k, e in enumerate(np.asarray(result.velocity_edges).tolist())}
    hot = np.asarray(mesh.boundary_edges["left"]).tolist()
    dofs = np.unique([*sum(hot, []), *(place[tuple(sorted(e))] for e in hot)])
    return float(np.asarray(result.heat.reaction_heat_rate_per_depth)[dofs].sum())


#: (Pr, Ra, Ha, angle of the field from the vertical, Nu, largest vertical speed at mid-height)
CAVITY = [(0.71, 1e5, 100.0, 0.0, 1.24454, 10.1418), (0.02, 1e5, 50.0, np.pi/2, 2.08779, 17.6320),
          (0.05, 3e5, 40.0, np.pi/6, 4.08615, 60.9957)]


@pytest.mark.parametrize("prandtl, rayleigh, hartmann, angle, heat, speed", CAVITY)
def test_b4_b5_the_side_heated_cavity(prandtl, rayleigh, hartmann, angle, heat, speed):
    result = cavity(cavity_mesh(24), rayleigh, prandtl, hartmann, angle)
    nodes = result.fluid_mesh.nodes
    middle = np.abs(np.concatenate([nodes, nodes[np.asarray(result.velocity_edges)].mean(axis=1)])[:, 1]-0.5) < 1e-12
    assert nusselt(result) == pytest.approx(heat, rel=5e-3)
    assert np.abs(result.velocity[middle, 1]).max() == pytest.approx(speed, rel=2e-2)
    largest = hartmann*np.hypot(*result.velocity.T).max()
    assert abs(result.spanwise_electric_field[0]) <= 1e-10*largest                    # B9: a closed cavity
    assert result.joule_power_per_depth > 0


@pytest.mark.parametrize("hartmann", [10.0, 50.0])
def test_b3_a_tall_slot_against_the_closed_solution(hartmann):
    """Conduction dominates (Ra 10): u = U_b (x - sinh(Ha x)/sinh Ha)/Ha^2 between side-heated walls at x = -1 and 1."""
    def from_wall(half, first, largest):
        sizes = [first]
        while sum(sizes) < half:
            sizes.append(min(1.4*sizes[-1], largest))
        return np.concatenate([[0.0], np.cumsum(sizes)*half/sum(sizes)])
    across, along = from_wall(1.0, 0.5/hartmann, 0.2), from_wall(6.0, 0.25/np.sqrt(hartmann), 0.5)
    x = np.concatenate([across-1, (1-across)[-2::-1]])
    y = np.concatenate([along-6, (6-along)[-2::-1]])
    result = cavity(tensor(x, y), 10.0, 1.0, hartmann, np.pi/2)
    nodes = result.fluid_mesh.nodes
    row = np.flatnonzero(np.abs(nodes[:, 1]) < 1e-12)
    x = nodes[row, 0]
    exact = -10*0.5*(x-np.sinh(hartmann*x)/np.sinh(hartmann))/hartmann**2                       # T = -x/2
    assert np.abs(result.velocity[row, 1]-exact).max() <= 5e-3*np.abs(exact).max()


def test_b6_a_field_of_zero_changes_nothing():
    mesh = cavity_mesh(12)
    field, plain = cavity(mesh, 1e4, 0.71, 0.0), cavity(mesh, 1e4, 0.71)
    assert np.abs(field.velocity-plain.velocity).max() <= 1e-9*np.abs(plain.velocity).max()
    assert plain.spanwise_electric_field == () and plain.joule_power_per_depth == 0


def channel(**change):
    """Liquid enters a channel on the left and leaves on the right; the field crosses it."""
    y = np.unique(np.concatenate([np.linspace(0, 1, 9), [0.01, 0.03, 0.07, 0.93, 0.97, 0.99]]))
    mesh = tensor(np.linspace(0, 3, 13), y)
    still = dict.fromkeys(("bottom", "top"), (0.0, 0.0))
    inlet = {**still, "left": lambda x, y: np.stack([6*y*(1-y), 0*y], axis=-1)}
    return mesh, inlet, dict(magnetic_flux_density=(0.0, 20.0), electrical_conductivity=1.0, **change)


@pytest.mark.parametrize("spanwise", [None, 0.0, -5.0])
def test_the_spanwise_field_of_a_channel_is_that_of_the_mhd_solver(spanwise):
    """Without E the channel would brake as between perfect conductors. The same channel without expansion."""
    mesh, inlet, field = channel(spanwise_electric_field=spanwise)
    plain = solve_mhd_flow(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=inlet,
                           **{**field, "magnetic_flux_density": (0.0, 20.0, 0.0)})
    result = solve_buoyant_flow(
        mesh, fluid_regions="liquid", mass_density=1.0, dynamic_viscosity=1.0, volumetric_heat_capacity=1.0,
        isobaric_expansion_coefficient=0.0, reference_temperature=0.0, gravitational_acceleration=(0.0, -9.81),
        thermal_conductivity=1.0, prescribed_velocity=inlet, prescribed_temperature={"left": 1.0},
        stabilization="none", **field)
    assert result.spanwise_electric_field[0] == pytest.approx(plain.spanwise_electric_field, rel=1e-8, abs=1e-8)
    assert np.abs(result.velocity-plain.velocity).max() <= 1e-8*np.abs(plain.velocity).max()
    assert result.joule_power_per_depth == pytest.approx(plain.joule_power_per_depth, rel=1e-8)


@pytest.mark.parametrize("spanwise", [None, 2.0])
def test_b7_the_jacobian_against_differences(spanwise):
    mesh, inlet, field = channel()
    system, state, _limit = buoyant_flow._prepared(
        mesh, "liquid", 1.0, 0.7, 1.0, 1.0, 0.0, np.array([0.0, -7e3]), 1.0, None, inlet, None, {"left": 0.5},
        {"top": 1.0}, None, None, None, "none", None, None, 30, (np.array([5.0, 20.0]), 0.7, spanwise))
    random = np.random.default_rng(1)
    u, pressure, extra, temperature = state
    u[system.free_u] += random.normal(size=len(system.free_u))
    temperature[system.free_t] += random.normal(size=len(system.free_t))
    _norm, _vector, jacobian = system.residual(u, pressure, extra, temperature, 1.0, jacobian=True)
    count = len(system.free_u)+len(system.free_p)+len(system.free_t)
    step, h = random.normal(size=count), 1e-4
    ends = [system.residual(*system.update(u, pressure, extra, temperature, sign*h*step), 1.0)[1] for sign in (1, -1)]
    difference = (ends[0]-ends[1])/(2*h)
    assert np.abs(jacobian@step-difference).max() <= 1e-6*np.abs(difference).max()
    solved = system.factor(jacobian).solve(step)
    assert np.abs(jacobian@solved-step).max() <= 1e-7


def test_two_cavities_have_a_field_each():
    """A solid wall between them, a through-flow in neither: both spanwise fields are zero, the flows independent."""
    x = np.linspace(0, 2.2, 23)
    mesh = tensor(x, np.linspace(0, 1, 11))
    centre = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)].mean(axis=1)[:, 0]
    region = np.where(centre < 1, 0, np.where(centre < 1.2, 1, 2))
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, region, ["one", "wall", "two"])
    result = cavity(mesh, 1e3, 0.71, 10.0, fluid_regions=("one", "two"))
    assert len(result.spanwise_electric_field) == 2 and max(map(abs, result.spanwise_electric_field)) <= 1e-9


def test_a_mesh_without_layers_is_named():
    with pytest.warns(MhdLayerWarning, match="Hartmann layer"):
        cavity(cavity_mesh(8), 1e3, 0.71, 200.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cavity(cavity_mesh(8), 1e3, 0.71)


@pytest.mark.parametrize("change, message", [
    (dict(magnetic_flux_density=(0.0, 0.0, 1.0)), "normal to it is not covered"),
    (dict(electrical_conductivity=None), "together"), (dict(electrical_conductivity=-1.0), "electrical_conductivity"),
    (dict(magnetic_flux_density=lambda x, y: x), "must be uniform"),
    (dict(magnetic_flux_density=None, electrical_conductivity=None, spanwise_electric_field=1.0), "needs"),
    (dict(prandtl_number=0.7, thermal_conductivity=None), "temperature law")])
def test_bad_input_is_refused(change, message):
    with pytest.raises(ValueError, match=message):
        cavity(cavity_mesh(4), 1e3, 0.71, 1.0, **change)
