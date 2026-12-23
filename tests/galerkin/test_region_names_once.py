# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A region name stands for one region of a 2D mesh, whatever its number of parts.

A mesh could list a name twice, and the functions below then gave the material, the current or the magnet to the first part only. Mesh now
refuses that; the layered generators make layers of one name one region. Every function is checked on such a mesh with a number that counts
all parts."""
import copy
import pickle

import numpy as np
import pytest

from galerkin.mesh import Mesh, disk_mesh, layered_annulus_mesh, layered_rectangle_mesh

EDGES = ("left", "right", "top", "bottom")
ZERO = dict.fromkeys(EDGES, 0.0)


def strips(*names, width=1.0, height=1.0, n=4):
    """Strips of ``width`` side by side."""
    return layered_rectangle_mesh([width * (i + 1) for i in range(len(names))], height, n, n, region_names=names)


def area(mesh, name):
    return float(mesh.areas()[mesh.regions == mesh.region_names.index(name)].sum())


def test_mesh_refuses_a_repeated_name():
    base = strips("a", "b", "c")
    with pytest.raises(ValueError, match="'a' more than once.*same number in regions"):
        Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, base.regions, ["a", "b", "a"])
    with pytest.raises(ValueError, match="more than once"):
        base.region_names = ["a", "b", "b"]
    assert base.region_names == ["a", "b", "c"]
    base.region_names = ("p", "q", "r")
    assert base.region_names == ["p", "q", "r"]
    base.region_names = None
    assert base.region_names is None


def test_a_pickled_or_copied_mesh():
    """A mesh pickled before the check holds region_names as a plain attribute: it reads, and a repeated name in it is refused then."""
    mesh = strips("a", "b", "c")
    for again in (copy.copy(mesh), copy.deepcopy(mesh), pickle.loads(pickle.dumps(mesh))):
        assert again.region_names == ["a", "b", "c"]
        np.testing.assert_array_equal(again.regions, mesh.regions)
    assert mesh.__getstate__()["region_names"] == ["a", "b", "c"]                                          # the layout of an old pickle
    old = Mesh.__new__(Mesh)
    with pytest.raises(ValueError, match="'a' more than once"):
        old.__setstate__({**vars(mesh), "region_names": ["a", "b", "a"]})


def test_a_change_in_place_is_not_seen():
    """Known limit: the list is the caller's to change, and only building or assigning checks it."""
    mesh = strips("a", "b", "c")
    mesh.region_names[2] = "a"
    assert mesh.region_names == ["a", "b", "a"]
    with pytest.raises(ValueError, match="more than once"):
        mesh.region_names = mesh.region_names


@pytest.mark.parametrize("make", [
    lambda names: layered_rectangle_mesh([1.0, 3.0, 6.0], 1.0, 2, 2, region_names=names),
    lambda names: layered_annulus_mesh(1.0, [2.0, 3.0, 5.0], 2, 12, region_names=names),
    lambda names: disk_mesh((1.0, 2.0, 3.0), 2, 12, region_names=names)])
def test_layers_of_one_name_are_one_region(make):
    apart, joined = make(["a", "b", "c"]), make(["a", "b", "a"])
    assert joined.region_names == ["a", "b"]
    np.testing.assert_array_equal(joined.regions, np.array([0, 1, 0])[apart.regions])
    np.testing.assert_array_equal(joined.triangles, apart.triangles)
    assert area(joined, "a") == pytest.approx(area(apart, "a") + area(apart, "c"))


def test_magnetostatics_conductor_material_and_magnet():
    from galerkin.magnetostatics import FrohlichBH, solve_magnetostatics
    mesh = strips("air", "wire", "air", "wire", "air", width=0.01, height=0.02)
    r = solve_magnetostatics(mesh, relative_permeability=1.0, conductors={"c": ("wire", 10.0)}, prescribed_magnetic_vector_potential=ZERO)
    inside = mesh.regions == mesh.region_names.index("wire")
    assert np.all(r.current_density[inside] == pytest.approx(10.0 / 4e-4)) and np.all(r.current_density[~inside] == 0)

    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    first, second = (x > 0.01) & (x < 0.02), (x > 0.03) & (x < 0.04)
    r = solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, prescribed_magnetic_vector_potential=ZERO,
                             permanent_magnet={"wire": ((0.0, 1.0), 1.05)})
    field = np.asarray(r.magnetic_flux_density)[:, 1]
    assert field[first].mean() == pytest.approx(field[second].mean(), rel=0.05) and field[first].mean() > 0.1             # was 0 in the second

    coil = strips("air", "iron", "coil", "iron", "air", width=0.01, height=0.02)
    r = solve_magnetostatics(coil, relative_permeability={"air": 1.0, "coil": 1.0}, conductors={"c": ("coil", 1000.0)},
                             prescribed_magnetic_vector_potential=ZERO, magnetic_material={"iron": FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)})
    assert min(np.asarray(r.relative_permeability)[first].min(), np.asarray(r.relative_permeability)[second].min()) > 2


def test_winding_covers_both_parts():
    from galerkin.circuit_eddy_current import _winding_densities
    mesh = strips("air", "wire", "air", "wire", "air")
    density = _winding_densities(mesh, {"w": {"wire": 10}}, mesh.areas(), np.zeros(len(mesh.triangles), dtype=bool))["w"]
    assert np.sum(density * mesh.areas()) == pytest.approx(10) and np.max(density) == pytest.approx(5)


def test_core_loss():
    from galerkin.core_loss import SteinmetzLoss, core_loss_total, sinusoidal_core_loss
    mesh = strips("a", "b", "a")
    law = SteinmetzLoss(reference_core_loss_density=1e4, reference_frequency=50.0, reference_magnetic_flux_density=1.0,
                        frequency_exponent=1.4, flux_density_exponent=2.2)
    loss = sinusoidal_core_loss(magnetic_flux_density=np.tile([1.0, 0.0], (len(mesh.triangles), 1)), frequency=50.0, loss={"a": law}, mesh=mesh)
    assert np.sum(loss.core_loss_density * mesh.areas()) == pytest.approx(2e4)
    assert core_loss_total(mesh, core_loss_density=np.ones(len(mesh.triangles)), regions=["a"]) == pytest.approx(2.0)


def test_submeshes_and_the_cohesive_split():
    from galerkin import conjugate_heat, fsi
    from galerkin.cohesive_zone2d import split_mesh_at_interface
    mesh = strips("a", "b", "a")
    assert conjugate_heat.region_submesh(mesh, "a").areas().sum() == pytest.approx(2)
    assert fsi.region_submesh(mesh, "a")[0].areas().sum() == pytest.approx(2)
    split = split_mesh_at_interface(mesh, lower_region="a", upper_region="b")
    split = split[0] if isinstance(split, tuple) else split
    assert getattr(split, "mesh", split).num_nodes == mesh.num_nodes + 10                                                 # two lines of five nodes


def test_mode_confinement_of_two_cores():
    from galerkin.waveguide import mode_confinement_factor, solve_waveguide_modes
    mesh = layered_rectangle_mesh([1e-6, 1.3e-6, 1.5e-6, 1.8e-6, 2.8e-6], 1e-6, [6, 4, 3, 4, 6], 8, region_names=["clad", "core", "clad", "core", "clad"])
    modes = solve_waveguide_modes(mesh, relative_permittivity=mesh.by_region({"clad": 2.1, "core": 12.0}), vacuum_wavelength=1.55e-6,
                                  target_effective_index=3.0, search_mode_count=2)
    core = mode_confinement_factor(modes, 0, "core")
    assert core + mode_confinement_factor(modes, 0, "clad") == pytest.approx(1) and core > 0.6


def test_reduced_basis():
    from galerkin.reduced_basis import AffineSteadyHeat, _free_solution
    mesh = strips("a", "b", "a")
    left = {int(i): 0.0 for i in mesh.boundary["left"]}
    problem = AffineSteadyHeat(mesh, thermal_conductivity={"a": (1.0, 2.0), "b": 3.0}, prescribed_temperature=left, heat_source_density=5.0)
    # -(k T')' = 5 on 0 < x < 3 with k = 1.5, 3, 1.5 and no flux at x = 3: T(3) = int 5 (3 - x)/k dx
    assert np.max(_free_solution(problem, np.array([1.5]))) == pytest.approx(5 * (2.5 / 1.5 + 1.5 / 3 + 0.5 / 1.5), rel=5e-3)


def test_porous_regions_and_insulators():
    from types import SimpleNamespace

    from galerkin.electrochemistry import PorousMedium, _porous_regions
    from galerkin.semiconductor import solve_drift_diffusion
    mesh = strips("medium", "free", "medium")
    found = _porous_regions(SimpleNamespace(mesh=mesh), {"medium": PorousMedium()}, ("A",), ("A",), "tertiary")
    assert len(found["medium"][0]) == 2 * 32

    # two oxides over a silicon bar: no carriers in either
    base = layered_rectangle_mesh([1e-7, 2e-7, 3e-7, 4e-7], 4e-8, 10, 4, region_names=["end", "left", "right", "end"])
    centre = base.nodes[base.triangles].mean(axis=1)
    oxide = (centre[:, 1] > 2e-8) & np.isin(base.regions, [1, 2]) & (np.abs(centre[:, 0] - 2e-7) > 2e-8)
    regions = np.where(oxide, 1, 0)
    mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions, ["silicon", "oxide"])
    r = solve_drift_diffusion(mesh, relative_permittivity={"silicon": 11.7, "oxide": 3.9}, temperature=300.0, intrinsic_carrier_concentration=1e16,
                              electron_mobility=0.1, hole_mobility=0.05, ohmic_contacts={"left": 0.0, "right": 0.0}, donor_concentration=1e22,
                              insulator_regions="oxide")
    only_oxide = np.setdiff1d(np.unique(mesh.triangles[oxide]), np.unique(mesh.triangles[~oxide]))
    n = np.asarray(r.results[-1].electron_concentration)[only_oxide]
    assert np.all(np.isnan(n) | (n == 0)) and len(only_oxide) > 10


def test_a_list_of_values_has_one_for_every_region():
    """Three layers of two names are two regions: a value per layer was read as a value per region, the third dropped."""
    mesh = strips("a", "b", "a")
    assert np.array_equal(mesh.by_region([1.0, 2.0]), mesh.by_region({"a": 1.0, "b": 2.0}))
    for values, got in (([1.0, 2.0, 3.0], "got 3"), ([1.0], "got 1"), (2.0, "got a single number")):
        with pytest.raises(ValueError, match=rf"2 regions \['a', 'b'\], {got}.*one name are one region"):
            mesh.by_region(values)
    assert strips("a", "b", "c").by_region([1.0, 2.0, 3.0]).max() == 3.0
    unnamed = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions)
    assert unnamed.by_region([1.0, 2.0, 3.0]).max() == 2.0                                          # without names the count is not known
    with pytest.raises(ValueError, match="region id 1 has no entry among 1"):
        unnamed.by_region([1.0])


def test_the_3d_meshes_refuse_a_list_that_is_too_long():
    from galerkin.hexahedra import HexMesh3D, box_hex_mesh
    from galerkin.mesh3d import Mesh3D, box_mesh
    base = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    tets = Mesh3D(base.nodes, base.tets, base.boundary, regions=[0, 0, 0, 1, 1, 1], region_names=["a", "b"])
    block = box_hex_mesh([0.0, 1.0, 2.0], [0.0, 1.0], [0.0, 1.0])
    hexes = HexMesh3D(block.nodes, block.hexes, regions=[0, 1], region_names=["a", "b"])
    for mesh in (tets, hexes):
        assert sorted(set(mesh.by_region([1.0, 2.0]))) == [1.0, 2.0]
        with pytest.raises(ValueError, match="got 3"):
            mesh.by_region([1.0, 2.0, 3.0])


def untagged():
    """Ten strips of regions "a" and "b" with four triangles in no region (number -1), as read_msh gives them for an unnamed surface."""
    mesh = strips("a", "b", "a")
    mesh.regions[:4] = -1
    return mesh


def test_a_triangle_without_a_region_gets_no_value():
    """The number -1 took the value of the last region without a word."""
    from galerkin.electrostatics import solve_electrostatics
    from galerkin.magnetostatics import solve_magnetostatics
    from galerkin.reduced_basis import AffineSteadyHeat
    mesh = untagged()
    edges, table = {"left": 0.0}, {"a": 1.0, "b": 2.0}
    for call in (lambda: mesh.by_region([1.0, 2.0]), lambda: mesh.by_region(table),
                 lambda: solve_magnetostatics(mesh, relative_permeability=table, prescribed_magnetic_vector_potential=edges),
                 lambda: solve_magnetostatics(mesh, relative_permeability=1.0, current_density=table, prescribed_magnetic_vector_potential=edges),
                 lambda: AffineSteadyHeat(mesh, thermal_conductivity={"a": (1.0, 2.0), "b": 3.0},
                                          prescribed_temperature={int(i): 0.0 for i in mesh.boundary["left"]})):
        with pytest.raises(ValueError, match=r"4 of \d+ (cells|triangles) belong to no region.*physical group"):
            call()
    with pytest.raises(ValueError, match="outside mesh.region_names"):
        solve_electrostatics(mesh, relative_permittivity=table, conductors=edges)
    solve_magnetostatics(mesh, relative_permeability=1.0, conductors={"wire": ("b", 1.0)}, prescribed_magnetic_vector_potential=edges)      # by name


def test_an_object_made_without_init_has_no_region_names():
    empty = Mesh.__new__(Mesh)
    assert not hasattr(empty, "region_names")


def test_other_solvers_name_the_triangles_without_a_region():
    from galerkin.conjugate_heat import region_submesh
    from galerkin.fsi import region_submesh as fsi_submesh
    from galerkin.semiconductor import solve_drift_diffusion
    from galerkin.thermal import solve_steady_heat, ThermalConductivityModel
    from galerkin.weak_form import FunctionSpace, Source, assemble_vector
    mesh, table = untagged(), {"a": 1.0, "b": 1000.0}
    law = ThermalConductivityModel(lambda t: 1 + 0 * t, (0.0, 1000.0))
    for call in (lambda: assemble_vector(FunctionSpace(mesh), Source(coefficient=table)),
                 lambda: solve_steady_heat(mesh, thermal_conductivity={"a": law, "b": 1.0},
                                           prescribed_temperature={int(i): 300.0 for i in mesh.boundary["left"]}),
                 lambda: region_submesh(mesh, "a", "interface"), lambda: fsi_submesh(mesh, "a"),
                 lambda: solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=300.0, intrinsic_carrier_concentration=1e16,
                                               electron_mobility=0.1, hole_mobility=0.05, ohmic_contacts={"left": 0.0}, donor_concentration=1e22,
                                               insulator_regions="b")):
        with pytest.raises(ValueError, match=r"4 of \d+ (cells|triangles) belong to no region"):
            call()


def test_species_and_films_name_the_triangles_without_a_region():
    from galerkin.species_transport import DilutedSpecies, solve_species_transport
    from galerkin.thin_film import solve_liquid_film
    mesh, table = untagged(), {"a": 1e-4, "b": 2e-4}
    for call in (lambda: solve_species_transport(mesh, species=[DilutedSpecies(name="A", diffusion_coefficient=table)],
                                                 prescribed_concentration={"left": {"A": 1.0}}, inward_species_flux={"right": {"A": 1.0}}),
                 lambda: solve_liquid_film(mesh, gap=table, dynamic_viscosity=0.1, wall_velocity=((1.0, 0.0), (0.0, 0.0)),
                                           prescribed_pressure={"left": 0.0}, cavitation="none")):
        with pytest.raises(ValueError, match="4 of 96 triangles belong to no region"):
            call()
