# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A load, flux or electrode given under two tags that hold the same edge is refused; it used to be applied twice without a word."""
import numpy as np
import pytest

from galerkin.electrochemistry import (ElectrodeReaction, ElectrolyteBulk, Species, solve_secondary_current_distribution,
                                       solve_tertiary_current_distribution)
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.poroelasticity import solve_poroelasticity
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
from galerkin.stokes import solve_stokes
from galerkin.transient_navier_stokes import solve_transient_navier_stokes

BASE = rectangle_mesh(1.0, 1.0, 4, 4)
RIGHT = BASE.boundary_edges["right"]
#: "all" holds the edges of "right" the other way round, "part" two of the four, "low" and "high" one half each
MESH = Mesh(BASE.nodes, BASE.triangles, BASE.boundary, {
    **BASE.boundary_edges, "all": RIGHT[:, ::-1], "part": RIGHT[1:3], "low": RIGHT[:2], "high": RIGHT[2:]})


def darcy(**flux):
    return solve_darcy(MESH, permeability=1e-12, dynamic_viscosity=1e-3, prescribed_pore_pressure={"left": 0.0}, inward_volumetric_flux=flux)


def transient_darcy(**flux):
    return solve_transient_darcy(MESH, permeability=1e-12, dynamic_viscosity=1e-3, storage_coefficient=1e-9, time=[0.0, 1.0],
                                 initial_pore_pressure=0.0, prescribed_pore_pressure={"left": 0.0}, inward_volumetric_flux=flux)


def porous(held=None, **traction):
    return solve_poroelasticity(MESH, youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=1e-9, permeability=1e-12,
                                dynamic_viscosity=1e-3, time=[0.0, 1.0], prescribed_displacement=held or {("left", 0): 0.0, ("left", 1): 0.0},
                                prescribed_pore_pressure={"left": 0.0}, traction={k: (v, 0.0) for k, v in traction.items()})


def flow(solve, **traction):
    more = {} if solve is solve_stokes else {"mass_density": 1.0}
    if solve is solve_transient_navier_stokes:
        more |= {"time": np.array([0.0, 0.1]), "initial_velocity": lambda x, y: np.zeros(np.shape(x) + (2,))}
    return solve(MESH, dynamic_viscosity=1.0, prescribed_velocity={"bottom": (0.0, 0.0)}, traction={k: (v, 0.0) for k, v in traction.items()}, **more)


def cell(name, **tags):
    data = {"electrodes": {t: ElectrodeReaction(electrode_potential=0.01 * v, exchange_current_density=1.0) for t, v in tags.items()},
            "inward_current_density": dict(tags)}[name]
    return solve_secondary_current_distribution(MESH, electrical_conductivity=1.0, temperature=300.0, prescribed_electric_potential={"left": 0.0},
                                                **{name: data})


def species(**tags):
    a, b = (Species(name=n, charge_number=z, diffusion_coefficient=1e-9) for n, z in (("A", 1), ("B", -1)))
    return solve_tertiary_current_distribution(MESH, species=[a, b], temperature=300.0, inward_species_flux={t: {"A": 1e-6 * v} for t, v in tags.items()},
                                               bulk={"left": ElectrolyteBulk(concentration={"A": 1.0, "B": 1.0}, electric_potential=0.0)})


CASES = {
    "darcy": (darcy, "inward_volumetric_flux"), "transient darcy": (transient_darcy, "inward_volumetric_flux"), "poroelasticity": (porous, "traction"),
    "stokes": (lambda **t: flow(solve_stokes, **t), "traction"), "navier-stokes": (lambda **t: flow(solve_navier_stokes, **t), "traction"),
    "transient navier-stokes": (lambda **t: flow(solve_transient_navier_stokes, **t), "traction"),
    "electrodes": (lambda **t: cell("electrodes", **t), "electrodes"),
    "inward current": (lambda **t: cell("inward_current_density", **t), "inward_current_density"),
    "species flux": (species, "inward_species_flux of 'A'")}


@pytest.mark.parametrize("case", CASES)
def test_a_load_under_two_tags_on_one_edge_is_refused(case):
    solve, name = CASES[case]
    for other, count in (("all", "4 mesh edges"), ("part", "2 mesh edges")):
        with pytest.raises(ValueError, match=rf"^{name}: tags 'right' and '{other}' share {count}, such as the one of nodes \(\d+, \d+\)"):
            solve(**{"right": 1.0, other: 1.0})
    solve(low=1.0, high=1.0)                                                               # two tags that share a node only


def test_two_halves_equal_the_side():
    whole, halves = darcy(right=1e-6), darcy(low=1e-6, high=1e-6)
    np.testing.assert_allclose(halves.pore_pressure, whole.pore_pressure, rtol=1e-12)


def test_a_flux_on_an_edge_of_prescribed_pressure():
    with pytest.raises(ValueError, match="inward_volumetric_flux tag 'part' and prescribed_pore_pressure tag 'right' share 2 mesh edges"):
        solve_darcy(MESH, permeability=1e-12, dynamic_viscosity=1e-3, prescribed_pore_pressure={"right": 0.0}, inward_volumetric_flux={"part": 1.0})


def test_a_traction_on_an_edge_of_prescribed_displacement():
    """By component, as for one tag that is in both."""
    held = {("left", 0): 0.0, ("left", 1): 0.0, ("part", 0): 0.0}
    with pytest.raises(ValueError, match="traction tag 'right' and prescribed_displacement component 0 tag 'part' share 2 mesh edges"):
        porous(held, right=1.0)
    porous({**held, ("part", 1): 0.0} | {("part", 0): 0.0}, low=0.0)
    porous({("left", 0): 0.0, ("left", 1): 0.0, ("part", 1): 0.0}, right=1.0)


def test_a_traction_on_an_edge_of_prescribed_velocity():
    for solve in (solve_stokes, solve_navier_stokes, solve_transient_navier_stokes):
        with pytest.raises(ValueError, match="traction tag 'bottom' and prescribed_velocity tag 'bottom' share 4 mesh edges.*no effect"):
            flow(solve, bottom=1.0)
    with pytest.raises(ValueError, match="traction tag 'part' and prescribed_velocity tag 'right' share 2 mesh edges"):
        solve_stokes(MESH, dynamic_viscosity=1.0, prescribed_velocity={"right": (0.0, 0.0)}, traction={"part": (1.0, 0.0)})


def test_data_on_an_edge_of_prescribed_electrolyte_potential():
    more = dict(electrical_conductivity=1.0, temperature=300.0)
    kinetics = ElectrodeReaction(electrode_potential=0.1, exchange_current_density=1.0)
    for name, value in (("electrodes", kinetics), ("inward_current_density", 1.0)):
        with pytest.raises(ValueError, match=f"{name} tag 'part' and prescribed_electric_potential tag 'right' share 2 mesh edges.*no effect"):
            solve_secondary_current_distribution(MESH, prescribed_electric_potential={"right": 0.0}, **{name: {"part": value}}, **more)
    with pytest.raises(ValueError, match="prescribed_electric_potential: tags 'right' and 'all' share 4 mesh edges.*split"):
        solve_secondary_current_distribution(MESH, prescribed_electric_potential={"right": 0.0, "all": 1.0, "left": 0.0}, **more)
    with pytest.raises(ValueError, match="inward_species_flux tag 'left' and bulk tag 'left' share 4 mesh edges"):
        species(left=1.0)


def heat(order=1, held=None, **loads):
    from galerkin.conjugate_heat import solve_conjugate_heat
    return solve_conjugate_heat(MESH, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=(0.0, 0.0), element_order=order,
                                prescribed_temperature=held or {"left": 300.0}, **loads)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name, value", [("inward_heat_flux", 5.0), ("convection", (5.0, 310.0))])
def test_heat_loads_of_the_conjugate_solver(name, value, order):
    with pytest.raises(ValueError, match=f"{name}: tags 'right' and 'part' share 2 mesh edges.*applied twice"):
        heat(order, **{name: {"right": value, "part": value}})
    with pytest.raises(ValueError, match=f"{name} tag 'part' and prescribed_temperature tag 'right' share 2 mesh edges.*no effect"):
        heat(order, {"right": 300.0}, **{name: {"part": value}})
    both = heat(order, inward_heat_flux={"right": 5.0}, convection={"right": (5.0, 310.0)})                      # a flux and a convection add
    assert np.max(both.temperature) == pytest.approx(300 + (5 + 5 * 10) / (1 + 5), rel=1e-12)
    halves = heat(order, **{name: {"low": value, "high": value}})
    np.testing.assert_allclose(halves.temperature, heat(order, **{name: {"right": value}}).temperature, rtol=1e-13)


def test_temperatures_given_by_dof_take_every_load():
    """An evaluation of the heat rates at a known temperature: the load is booked, though it moves nothing."""
    held = {i: 300.0 for i in range(len(MESH.nodes))}
    assert heat(1, held, inward_heat_flux={"right": 1.0}).temperature == pytest.approx(300.0)


def test_a_heat_load_on_a_face_of_prescribed_temperature_3d():
    from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
    from galerkin.mesh3d import box_mesh
    more = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=(0.0, 0.0, 0.0), prescribed_temperature={"x0": 300.0})
    box = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    for order in (1, 2):
        with pytest.raises(ValueError, match="tag 'x0' is in both convection and prescribed_temperature.*no effect"):
            solve_conjugate_heat_3d(box, convection={"x0": (1.0, 310.0)}, element_order=order, **more)
        solve_conjugate_heat_3d(box, inward_heat_flux={"y0": 1.0}, element_order=order, **more)


def test_two_tags_for_one_current_collector():
    from galerkin.electrochemistry import PorousElectrode
    mesh = Mesh(MESH.nodes, MESH.triangles, MESH.boundary, MESH.boundary_edges, np.zeros(len(MESH.triangles), dtype=int), ["porous"])
    electrode = PorousElectrode(specific_interfacial_area=1e5, electrical_conductivity=100.0,
                                reaction=ElectrodeReaction(exchange_current_density=1.0))
    with pytest.raises(ValueError, match="prescribed_electrode_potential: tags 'right' and 'part' share 2 mesh edges.*split"):
        solve_secondary_current_distribution(mesh, electrical_conductivity=1.0, temperature=300.0, porous_regions={"porous": electrode},
                                             prescribed_electric_potential={"left": 0.0}, prescribed_electrode_potential={"right": 0.1, "part": 0.1})


def held_species(concentration, bulk=None, **flux):
    a = Species(name="A", charge_number=1, diffusion_coefficient=1e-9)
    return solve_tertiary_current_distribution(
        MESH, species=[a], temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0,
        bulk={"left": ElectrolyteBulk(concentration={"A": 10.0}, electric_potential=0.0), **(bulk or {})},
        prescribed_concentration={tag: {"A": value} for tag, value in concentration.items()},
        inward_species_flux={tag: {"A": value} for tag, value in flux.items()})


def test_a_species_flux_on_an_edge_of_prescribed_concentration():
    for held, loaded in (("right", "part"), ("part", "all"), ("right", "right")):
        with pytest.raises(ValueError, match="inward_species_flux of 'A'.*prescribed_concentration.*would have no effect there"):
            held_species({held: 5.0}, **{loaded: 1e-6})
    held_species({"low": 5.0}, high=1e-6)                                    # they meet in one node only


def test_two_concentrations_of_a_species_on_one_edge():
    for given in ({"right": 5.0, "part": 6.0}, {"part": 6.0, "right": 5.0}):
        with pytest.raises(ValueError, match="give them different concentrations of 'A'"):
            held_species(given)
    with pytest.raises(ValueError, match="give them different concentrations of 'A'"):
        held_species({"part": 6.0}, bulk={"right": ElectrolyteBulk(concentration={"A": 5.0})})
    twice, once = held_species({"right": 5.0, "part": 5.0}), held_species({"right": 5.0})
    assert np.array_equal(twice.concentration["A"], once.concentration["A"])
