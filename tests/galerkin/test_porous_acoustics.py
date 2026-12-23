# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous absorbers: the gates P1 to P15 registered before the code was written (P11, a comparison with measured spectra,
is report-only and lives in studies/porous_foam_spectra.py).

References (tests/_support/porous_reference.py): the papers' formulas written separately, transfer matrices, Biot's
equations with a soft frame, and the thermoviscous solve of a real pore.
"""
from pathlib import Path
import re
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from porous_reference import (MM, Foam, corner_block, extruded, layered_box, layered_mesh, miki, plain,  # noqa: E402
                              refined, soft_frame_impedance, stack_impedance)
from thermoviscous_cases import Duct  # noqa: E402
from thermoviscous_reference import Air, errors_of, low_reduced_frequency  # noqa: E402
from galerkin import _p2_geometry as p2  # noqa: E402
from galerkin.acoustics3d import NarrowDuct, PMLBox, solve_acoustic_pressure_3d  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard, PorousMaterialWarning, frame_resonance_frequency  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR = Air()
FOAM = Foam()
DENSE = Foam(phi=0.95, sigma=1e5, turn=1.5, viscous=40e-6, thermal=80e-6)
LIMP = FOAM.with_(frame=11.958)
PLAIN = Foam(phi=1.0, sigma=1e-9, turn=1.0, viscous=1e7, thermal=1e7)


def material(foam, air=AIR):
    return JohnsonChampouxAllard(**foam.arguments(air))


def fluid(model, air):
    return model.effective_fluid(frequency=air.frequency, mass_density=air.rho, speed_of_sound=air.c)


def off(got, expected):
    return max(abs(a / b - 1) for a, b in zip(got, expected))


# -- P1 to P5: the materials ------------------------------------------------------------------------------------

@pytest.mark.parametrize("frequency", [10.0, 250.0, 1000.0, 4000.0, 10000.0])
def test_p1_the_papers_formulas(frequency):
    air = AIR.at(frequency=frequency)
    for foam in (FOAM, DENSE, FOAM.with_(heat=3e-9), LIMP):
        assert off(fluid(material(foam), air), foam.fluid(air)) <= 1e-12
    for sigma in (frequency / 0.011, frequency / 0.1, frequency / 0.99):
        assert off(fluid(DelanyBazleyMiki(airflow_resistivity=sigma), air), miki(sigma, air)) <= 1e-12


def test_p2_low_and_high_frequency_limits():
    for foam in (FOAM, DENSE, FOAM.with_(heat=3e-9)):
        slow, fast = AIR.at(frequency=0.01), AIR.at(frequency=1e7)
        rho, bulk = fluid(material(foam), slow)
        assert slow.omega * rho.imag == pytest.approx(foam.sigma, rel=1e-3)
        assert abs(bulk / (AIR.rho * AIR.c ** 2 / AIR.gamma / foam.phi) - 1) <= 1e-3
        rho, _ = fluid(material(foam), fast)
        assert abs(rho / (foam.turn * AIR.rho / foam.phi * (1 + (1 + 1j) * fast.delta_v / foam.viscous)) - 1) <= 1e-3


@pytest.mark.parametrize("frequency", [100.0, 1000.0, 10000.0])
def test_p3_circular_pores(frequency):
    """Known errors of the model, 5.0e-2 and 1.2e-2 at most: it interpolates between the limits of a pore."""
    air, radius = AIR.at(frequency=frequency), 2e-4
    pore = Foam(phi=1.0, sigma=8 * AIR.eta / radius ** 2, turn=1.0, viscous=radius, thermal=radius)
    k, zc = low_reduced_frequency("circle", radius, air)
    rho, bulk = fluid(material(pore), air)
    assert abs(rho / (zc * k / air.omega) - 1) <= 6e-2 and abs(bulk / (zc * air.omega / k) - 1) <= 2e-2


def test_p4_limp_frame():
    rigid = fluid(material(FOAM), AIR)[0]
    assert abs(fluid(material(LIMP), AIR)[0] / LIMP.fluid(AIR)[0] - 1) <= 1e-12
    assert abs(fluid(material(FOAM.with_(frame=1e7)), AIR)[0] / rigid - 1) <= 1e-3             # too heavy to move
    tight = LIMP.with_(sigma=1e10)                                                         # frame and air locked together
    assert abs(fluid(material(tight), AIR)[0] / (tight.frame + tight.phi * AIR.rho) - 1) <= 1e-3


@pytest.mark.parametrize("frequency", [250.0, 1000.0])
def test_p4_a_soft_frame_approaches_the_limp_one(frequency):
    """The three-equation form with a frame stiffness E as a boundary-value problem: 1e-3 for a small E."""
    air = AIR.at(frequency=frequency)
    limp = material(LIMP).surface_impedance(frequency=frequency, mass_density=air.rho, speed_of_sound=air.c, thickness=24 * MM)
    errors = [abs(soft_frame_impedance(LIMP, modulus * (1 - 0.1j), 24 * MM, air) / limp - 1) for modulus in (100.0, 1.0, 1e-2)]
    print(errors)
    assert errors[0] > errors[1] > errors[2] and errors[2] <= 1e-3


@pytest.mark.filterwarnings("ignore::galerkin.porous_acoustics.PorousMaterialWarning")
def test_p5_passive_signs():
    rng = np.random.default_rng(20261223)
    draw = lambda low, high: float(np.exp(rng.uniform(np.log(low), np.log(high))))
    for _ in range(1000):
        lengths = sorted((draw(5e-6, 5e-4), draw(5e-6, 5e-4)))
        foam = Foam(rng.uniform(0.2, 1.0), draw(1e3, 1e6), rng.uniform(1.0, 4.0), *lengths,
                    None if rng.uniform() < 0.5 else draw(1e-11, 1e-7), None if rng.uniform() < 0.5 else draw(1.0, 1e3))
        rho, bulk = fluid(material(foam), AIR.at(frequency=draw(10.0, 1e4)))
        assert rho.imag >= 0 and bulk.imag <= 0


# -- P6 to P10: the solves --------------------------------------------------------------------------------------

def bar(layers, air, cell=3 * MM, width=10 * MM, rows=2, quadratic=True, **more):
    """(p / v at the driven face, that pressure, the result) of a 3D bar driven at 1 mm/s on x0, rigid elsewhere;
    ``layers`` {name: (Foam or None, thickness)}."""
    mesh = layered_box({n: d for n, (_m, d) in layers.items()}, cell, width, rows, quadratic)
    result = solve_acoustic_pressure_3d(
        mesh, frequency=air.frequency, mass_density=air.rho, speed_of_sound=air.c, outward_normal_velocity={"x0": -1e-3},
        porous_regions={n: material(m) for n, (m, _d) in layers.items() if m is not None}, **more)
    p = result.acoustic_pressure[mesh.nodes[:, 0] == 0].mean()
    return p / 1e-3, p, result


def strip(layers, air, coordinates="cartesian", cell=3 * MM, height=6 * MM):
    """The same of a 2D strip or a cylinder driven at ``bottom``; the walls are lossless."""
    mesh = layered_mesh({n: d for n, (_m, d) in layers.items()}, cell, height, 2)
    result = solve_boundary_layer_acoustics(
        mesh, **air.arguments(True), outward_normal_velocity={"bottom": -1e-3}, coordinate_system=coordinates,
        porous_regions={n: material(m) for n, (m, _d) in layers.items() if m is not None},
        slip_walls=("top", *(t for t in mesh.boundary_edges if t.startswith("right") or t == "left" and coordinates[0] == "c")))
    p = result.acoustic_pressure[:len(mesh.nodes)][mesh.nodes[:, 1] == 0].mean()
    return p / 1e-3, p, result


def stack(layers, air):
    return stack_impedance([(*(plain(air) if m is None else m.fluid(air)), d) for m, d in layers.values()], air)


SINGLE = {"foam": ({"layer": (FOAM, 24 * MM)}, 1000.0), "dense": ({"layer": (DENSE, 30 * MM)}, 500.0)}
STACKS = {"foam-air-dense": {"one": (FOAM, 20 * MM), "gap": (None, 30 * MM), "two": (DENSE, 15 * MM)},
          "limp": {"layer": (LIMP, 24 * MM)}}


@pytest.mark.parametrize("name", SINGLE)
def test_p6_rigid_backed_layer_in_3d(name):
    layers, frequency = SINGLE[name]
    air = AIR.at(frequency=frequency)
    error = abs(bar(layers, air)[0] / stack(layers, air) - 1)
    print(name, error)
    assert error <= 1e-3


@pytest.mark.filterwarnings("ignore::galerkin.porous_acoustics.PorousMaterialWarning")
def test_p6_order_of_linear_elements():
    layers = {"layer": (FOAM, 24 * MM)}
    exact = stack(layers, AIR)
    errors = [abs(bar(layers, AIR, cell=24 * MM / n, width=6 * MM, rows=n // 4, quadratic=False)[0] / exact - 1)
              for n in (8, 16, 32)]
    orders = np.log2(np.array(errors[:-1]) / errors[1:])
    print(errors, orders)
    assert orders[-1] >= 1.8


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
@pytest.mark.parametrize("name", SINGLE)
def test_p7_rigid_backed_layer_in_2d(name, coordinates):
    layers, frequency = SINGLE[name]
    air = AIR.at(frequency=frequency)
    error = abs(strip(layers, air, coordinates)[0] / stack(layers, air) - 1)
    print(name, coordinates, error)
    assert error <= 1e-3


@pytest.mark.parametrize("name", STACKS)
def test_p8_stacks_against_transfer_matrices(name):
    layers, air = STACKS[name], AIR.at(frequency=800.0)
    cell = 2.5 * MM if name != "limp" else 3 * MM
    exact = stack(layers, air)
    errors = [abs(solve(layers, air, cell=cell)[0] / exact - 1) for solve in (bar, strip)]
    print(name, errors)
    assert max(errors) <= 1e-3


def block_solution(mesh, named=True):
    walls = [t for t in mesh.boundary_edges if t not in ("left", "right:air")]
    walls = walls if named else [t for t in walls if not t.endswith(":foam")]
    return solve_boundary_layer_acoustics(
        mesh, **AIR.at(frequency=2000.0).arguments(True), prescribed_acoustic_pressure={"left": 1.0},
        specific_acoustic_impedance={"right:air": AIR.rho * AIR.c}, slip_walls=walls, porous_regions={"foam": material(FOAM)})


def test_p9_a_corner_block_in_2d_and_3d():
    mesh = corner_block()
    result = block_solution(mesh)
    p, points = result.acoustic_pressure, np.concatenate([mesh.nodes, mesh.nodes[result.edges].mean(axis=1)])
    grad, area, bary, weights, _ = p2.affine_geometry(mesh)
    cells = p2.space(mesh).cells
    norm = lambda f: np.sqrt(np.einsum("t,q,tq->", area, weights, np.abs(f[cells] @ p2.basis(bary).T) ** 2))

    solid = extruded(mesh, 4 * MM)
    q = solve_acoustic_pressure_3d(
        solid, frequency=2000.0, mass_density=AIR.rho, speed_of_sound=AIR.c, prescribed_acoustic_pressure={"left": 1.0},
        specific_acoustic_impedance={"right:air": AIR.rho * AIR.c}, porous_regions={"foam": material(FOAM)})
    key = lambda x: tuple(np.round(x / 1e-7).astype(int).tolist())
    floor = {key(x[:2]): v for x, v in zip(solid.nodes, q.acoustic_pressure) if abs(x[2]) < 1e-9}
    across = norm(p - np.array([floor[key(x)] for x in points])) / norm(p)
    fine, edges = refined(mesh)
    assert np.array_equal(edges, result.edges)
    halved = norm(p - block_solution(fine).acoustic_pressure[:len(points)]) / norm(p)
    print(across, halved)
    assert across <= 1e-3 and halved <= 1e-3
    assert q.porous_dissipation / (4 * MM) == pytest.approx(result.porous_dissipation_per_depth, rel=1e-3)


def test_p10_the_powers_of_the_corner_block():
    for named in (True, False):                          # a wall beside the foam is rigid without a layer, named or not
        r = block_solution(corner_block(), named)
        parts = (r.porous_dissipation_per_depth + r.viscous_dissipation_per_depth + r.thermal_dissipation_per_depth
                 + r.impedance_absorbed_power_per_depth)
        assert r.porous_dissipation_per_depth > 0 and r.viscous_dissipation_per_depth == 0 == r.thermal_dissipation_per_depth
        assert r.acoustic_input_power_per_depth == pytest.approx(parts, rel=1e-10)


@pytest.mark.parametrize("solve,area", [(bar, (10 * MM) ** 2), (strip, 6 * MM)])
def test_p10_absorbed_over_incident_power(solve, area):
    """Foam behind 30 mm of lossless air: 1 - |R|^2 of the transfer matrices."""
    layers, zc = {"gap": (None, 30 * MM), "layer": (FOAM, 24 * MM)}, AIR.rho * AIR.c
    _, p, result = solve(layers, AIR)
    lost = result.porous_dissipation if solve is bar else result.porous_dissipation_per_depth
    incident = area * abs((p + zc * 1e-3) / 2) ** 2 / (2 * zc)
    z = stack(layers, AIR)
    expected = 1 - abs((z - zc) / (z + zc)) ** 2
    print(lost / incident, expected)
    assert lost / incident == pytest.approx(expected, rel=1e-3)


# -- P12, P13, P15 ----------------------------------------------------------------------------------------------

def test_p12_without_porous_regions_nothing_changes():
    box, flat = layered_box({"a": 10 * MM}, 5 * MM, 5 * MM, 1), layered_mesh({"a": 9 * MM}, 3 * MM, 3 * MM, 1)
    base = dict(frequency=1000.0, mass_density=AIR.rho, speed_of_sound=AIR.c, outward_normal_velocity={"x0": 1e-3})
    layer = dict(**AIR.arguments(True), outward_normal_velocity={"bottom": 1e-3})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for solve, mesh, case in ((solve_acoustic_pressure_3d, box, base), (solve_boundary_layer_acoustics, flat, layer)):
            without, none = solve(mesh, **case), solve(mesh, porous_regions=None, **case)
            assert without.acoustic_pressure.tobytes() == none.acoustic_pressure.tobytes()
            lost = getattr(without, "porous_dissipation" if solve is solve_acoustic_pressure_3d else "porous_dissipation_per_depth")
            assert lost == 0.0


def test_p13_material_refusals_and_warnings():
    good = FOAM.arguments(AIR)
    for change, words in (({"porosity": 0.0}, "porosity"), ({"porosity": 1.01}, "at most 1"), ({"tortuosity": 0.99}, "at least 1"),
                          ({"airflow_resistivity": -1.0}, "airflow_resistivity"), ({"dynamic_viscosity": 0.0}, "dynamic_viscosity"),
                          ({"viscous_characteristic_length": 0.0}, "viscous_characteristic_length"),
                          ({"thermal_characteristic_length": -1e-4}, "thermal_characteristic_length"),
                          ({"static_thermal_permeability": 0.0}, "static_thermal_permeability"),
                          ({"frame_mass_density": 0.0}, "frame_mass_density"), ({"ambient_temperature": 20.0}, "Celsius")):
        with pytest.raises(ValueError, match=words):
            JohnsonChampouxAllard(**{**good, **change})
    with pytest.raises(ValueError, match="ratio of specific heats"):
        material(FOAM).effective_fluid(frequency=1000.0, mass_density=998.0, speed_of_sound=1482.0)
    with pytest.warns(PorousMaterialWarning, match="above thermal_characteristic_length"):
        JohnsonChampouxAllard(**{**good, "viscous_characteristic_length": 2e-4})
    with pytest.raises(ValueError, match="airflow_resistivity"):
        DelanyBazleyMiki(airflow_resistivity=0.0)
    fit = DelanyBazleyMiki(airflow_resistivity=1e4)
    with pytest.raises(ValueError, match="negative real part"):
        fluid(fit, AIR.at(frequency=65.07))
    assert miki(1e4, AIR.at(frequency=65.09))[0].real > 0 > miki(1e4, AIR.at(frequency=65.07))[0].real
    for frequency in (65.09, 1.1e4):
        with pytest.warns(PorousMaterialWarning, match="range of the Delany-Bazley-Miki fit"):
            fluid(fit, AIR.at(frequency=frequency))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fluid(fit, AIR.at(frequency=101.0)), fluid(fit, AIR.at(frequency=9.9e3))


def test_p13_solver_refusals():
    mesh = layered_box({"air": 5 * MM, "foam": 5 * MM}, 5 * MM, 5 * MM, 1, quadratic=False)
    case = dict(frequency=1000.0, mass_density=AIR.rho, speed_of_sound=AIR.c, outward_normal_velocity={"x0": 1e-3})
    porous = {"foam": material(FOAM)}
    duct = NarrowDuct(cross_section="circle", radius=2e-4, dynamic_viscosity=AIR.eta, thermal_conductivity=AIR.kappa,
                      specific_heat_capacity=AIR.cp, ambient_temperature=AIR.t0)
    pml = PMLBox(lower_corner_position=(0, 0, 0), upper_corner_position=(5 * MM, 5 * MM, 5 * MM), pml_thickness={"x1": 5 * MM},
                 pml_absorption_rate={"x1": 1.0})
    for more, words in ((dict(porous_regions=porous, pml=pml), "pml"), (dict(porous_regions=porous, solver="gmres"), "direct"),
                        (dict(porous_regions=porous, narrow_regions={"foam": duct}), "narrow_regions"),
                        (dict(porous_regions={"wool": material(FOAM)}), "unknown region 'wool'"),
                        (dict(porous_regions={"foam": 18709.0}), "must be a DelanyBazleyMiki")):
        with pytest.raises(ValueError, match=words):
            solve_acoustic_pressure_3d(mesh, **case, **more)
    flat = layered_mesh({"air": 3 * MM, "foam": 3 * MM}, 3 * MM, 3 * MM, 1)
    for given, words in (({"wool": material(FOAM)}, "unknown region 'wool'"), ({"foam": duct}, "must be a DelanyBazleyMiki"),
                         ([material(FOAM)], "must map region names")):
        with pytest.raises(ValueError, match=words):
            solve_boundary_layer_acoustics(flat, **AIR.arguments(True), outward_normal_velocity={"bottom": 1.0}, porous_regions=given)


@pytest.mark.parametrize("quadratic,limit", [(True, 1.0), (False, 0.3)])
def test_p13_the_mesh_warning_uses_the_wavelength_in_the_material(quadratic, limit):
    """|k| of the foam at 1 kHz is 34.3 1/m, that of air 18.3: a cell between the two limits warns, and names the size."""
    rho, bulk = FOAM.fluid(AIR)
    k = abs(AIR.omega * np.sqrt(rho / bulk))
    for step, warns in ((1.05 * limit / k, True), (0.95 * limit / k, False)):
        cell = step / np.sqrt(3)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            bar({"foam": (FOAM, 2 * cell)}, AIR, cell=cell, width=cell, rows=1, quadratic=quadratic)
        found = [str(w.message) for w in caught if issubclass(w.category, PorousMaterialWarning) and "longest edge" in str(w.message)]
        assert len(found) == warns
        if warns:
            assert "'foam'" in found[0] and f"at most {limit / k:.3g} m there" in found[0]


def test_every_region_of_a_repeated_name_is_filled():
    """Foam, air, foam of 20 mm each, the foams under one name: only the first of a 3D mesh was filled, without a word."""
    layers = {"foam": (FOAM, 20 * MM), "gap": (None, 20 * MM), "foam 2": (FOAM, 20 * MM)}
    exact = stack(layers, AIR)
    box = layered_box({n: d for n, (_m, d) in layers.items()}, 2 * MM, 6 * MM, 2)
    box.linear_mesh.region_names[2] = "foam"
    flat = layered_mesh({n: d for n, (_m, d) in layers.items()}, 2 * MM, 6 * MM, 2)
    flat = Mesh(flat.nodes, flat.triangles, {}, flat.boundary_edges, flat.regions % 2, ["foam", "gap"])           # a 2D mesh has a name once
    p = solve_acoustic_pressure_3d(box, frequency=1000.0, mass_density=AIR.rho, speed_of_sound=AIR.c, porous_regions={"foam": material(FOAM)},
                                   outward_normal_velocity={"x0": -1e-3}).acoustic_pressure[box.nodes[:, 0] == 0].mean()
    q = solve_boundary_layer_acoustics(flat, **AIR.arguments(True), outward_normal_velocity={"bottom": -1e-3},
                                       slip_walls=[t for t in flat.boundary_edges if t != "bottom"],
                                       porous_regions={"foam": material(FOAM)})
    assert abs(p / 1e-3 / exact - 1) <= 1e-4
    assert abs(q.acoustic_pressure[:len(flat.nodes)][flat.nodes[:, 1] == 0].mean() / 1e-3 / exact - 1) <= 1e-4


def test_unit_mistakes_warn():
    """Each moves the absorption of 24 mm of foam at 1 kHz from 0.465, to 0.11 at worst and to 0.39 at best."""
    good = FOAM.arguments(AIR)
    for change in ({"airflow_resistivity": 18.709}, {"viscous_characteristic_length": 70.93, "thermal_characteristic_length": 159.07},
                   {"dynamic_viscosity": 18.14}, {"thermal_conductivity": 25.87}, {"specific_heat_capacity": 1.006},
                   {"static_thermal_permeability": 3.16e3}, {"static_thermal_permeability": 1e-20},
                   {"thermal_characteristic_length": 0.159}):
        with pytest.warns(PorousMaterialWarning, match="check the units"):
            JohnsonChampouxAllard(**{**good, **change})
    with pytest.warns(PorousMaterialWarning, match="frame_mass_density, 0.012 kg/m"):
        fluid(material(FOAM.with_(frame=0.011958)), AIR)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        helium = Air(rho=0.166, c=1007.0, eta=1.96e-5, kappa=0.151, cp=5193.0)
        assert material(FOAM.with_(heat=3.16e-9), helium).static_thermal_permeability == 3.16e-9
        for foam in (FOAM, DENSE, LIMP, FOAM.with_(heat=3.16e-9), Foam(turn=1.0, phi=1.0, sigma=8 * AIR.eta / 1e-8, viscous=1e-4, thermal=1e-4)):
            fluid(material(foam), AIR)


def test_a_thin_gap_to_an_absorber_warns_as_one_to_a_slip_wall():
    """0.2 mm of air between a no-slip wall (``left``) and a wall-high sheet of foam, or a slip wall."""
    from thermoviscous_meshes import grid_mesh
    def messages(gap, foam):
        x = np.concatenate([np.linspace(0, gap, 3), gap + np.linspace(0, 5 * MM, 6)[1:]]) if foam else np.linspace(0, gap, 3)
        plainly = grid_mesh(x, np.linspace(0, 10 * MM, 11))
        mesh = Mesh(plainly.nodes, plainly.triangles, {}, plainly.boundary_edges,
                    (plainly.nodes[plainly.triangles].mean(axis=1)[:, 0] > gap).astype(int), ["gap", "sheet"])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solve_boundary_layer_acoustics(mesh, **AIR.arguments(True), prescribed_acoustic_pressure={"bottom": 1.0},
                                           slip_walls=("top", "right"), porous_regions={"sheet": material(FOAM)} if foam else None)
        return [str(w.message) for w in caught if "distance between walls" in str(w.message)]

    for gap, warned in ((0.2 * MM, 1), (2 * MM, 0)):
        assert messages(gap, True) == messages(gap, False) and len(messages(gap, True)) == warned


def test_an_empty_region_another_gas_and_the_line_of_a_warning():
    flat = layered_mesh({"air": 6 * MM, "foam": 6 * MM}, 3 * MM, 3 * MM, 1)
    empty = Mesh(flat.nodes, flat.triangles, {}, flat.boundary_edges, flat.regions, ["air", "foam", "felt"])
    case = dict(**AIR.arguments(True), outward_normal_velocity={"bottom": 1e-3}, slip_walls=[t for t in flat.boundary_edges if t != "bottom"])
    with pytest.warns(PorousMaterialWarning, match="'felt' has no elements") as caught:
        solve_boundary_layer_acoustics(empty, **case, porous_regions={"felt": material(FOAM)})
    assert {w.filename for w in caught} == {__file__}
    warm = JohnsonChampouxAllard(**{**FOAM.arguments(AIR), "ambient_temperature": 313.15})
    with pytest.warns(PorousMaterialWarning, match="made with ambient_temperature=313.15 and the solve has 293.15") as caught:
        solve_boundary_layer_acoustics(flat, **case, porous_regions={"foam": warm})
    assert {w.filename for w in caught} == {__file__}


@pytest.mark.filterwarnings("ignore::galerkin.porous_acoustics.PorousMaterialWarning")
def frames(call):
    """The parts of the warnings about frames that ``call`` raises: the argument and "wall" or "sheet"."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        call()
    found = [str(w.message) for w in caught if issubclass(w.category, PorousMaterialWarning) and ("vibrates" in str(w.message) or "is a mass" in str(w.message))]
    assert all("'foam'" in m for m in found)
    return [(m.split(":")[0], "sheet" if "is a mass" in m else "wall") for m in found]


def test_a_frame_that_a_wall_or_a_sheet_would_move():
    """In 2D and 3D, on a rigid and a limp frame: warned where the foam is driven or carries a mass, silent elsewhere."""
    layers = {"air": 12 * MM, "foam": 24 * MM}
    mesh = layered_mesh(layers, 3 * MM, 6 * MM, 2)
    n, tri = mesh.nodes, np.asarray(mesh.triangles)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    tags = {**mesh.boundary_edges, **{name: edges[np.isclose(n[edges][:, :, 1], y).all(axis=1)] for name, y in (("face", 12 * MM), ("inside", 6 * MM))}}
    mesh = type(mesh)(n, tri, {}, tags, mesh.regions, mesh.region_names)
    slip = [t for t in tags if t not in ("bottom", "top", "face", "inside")]
    for foam in (FOAM, LIMP):
        def solve(foam=foam, **more):
            walls = [t for t in ("bottom", "top") if t not in more["outward_normal_velocity"]]
            return solve_boundary_layer_acoustics(mesh, **AIR.arguments(True), slip_walls=slip + walls, porous_regions={"foam": material(foam)}, **more)
        air = {"bottom": 1e-3}
        assert frames(lambda: solve(outward_normal_velocity=air)) == []
        assert frames(lambda: solve(outward_normal_velocity={"bottom": 1e-3, "top": 0.0})) == []
        assert frames(lambda: solve(outward_normal_velocity={"top": 1e-3j})) == [("outward_normal_velocity['top']", "wall")]
        mass = -1j * AIR.omega * 0.5
        for tag, z, count in (("face", mass, 1), ("face", mass + abs(mass) / 9.99, 0), ("face", mass + abs(mass) / 10.01, 1), ("face", 400.0, 0),
                              ("face", -mass, 0), ("inside", mass, 0)):
            assert frames(lambda: solve(outward_normal_velocity=air, interior_impedances={tag: z})) == [(f"interior_impedances['{tag}']", "sheet")] * count
        for quadratic in (True, False):
            box = layered_box({"air": 12 * MM, "foam": 24 * MM}, 3 * MM, 6 * MM, 2, quadratic)
            for drive, count in (({"x0": 1e-3}, 0), ({"x1": 1e-3}, 1), ({"x0": 1e-3, "x1": 0.0}, 0)):
                assert len(frames(lambda: solve_acoustic_pressure_3d(box, frequency=AIR.frequency, mass_density=AIR.rho, speed_of_sound=AIR.c,
                                                                     outward_normal_velocity=drive, porous_regions={"foam": material(foam)}))) == count


def test_the_resonance_of_a_frame():
    """20 mm of the materials B and C of Doutres and others (Acta Polytechnica 48(3), 2008), which ring near 200 and 1000 Hz on a
    vibrating wall."""
    assert frame_resonance_frequency(thickness=0.02, frame_mass_density=58.0, frame_youngs_modulus=17e3, poisson_ratio=0.0) == pytest.approx(
        np.sqrt(17e3 / 58) / 0.08, rel=1e-12)
    assert frame_resonance_frequency(thickness=0.02, frame_mass_density=46.0, frame_youngs_modulus=214e3, poisson_ratio=0.3) == pytest.approx(989, abs=1)
    good = dict(thickness=0.02, frame_mass_density=46.0, frame_youngs_modulus=214e3, poisson_ratio=0.3)
    for change in ({"thickness": 0.0}, {"frame_mass_density": -1.0}, {"frame_youngs_modulus": 0.0}, {"poisson_ratio": 0.5}, {"poisson_ratio": -1.0}, {"poisson_ratio": np.nan}):
        with pytest.raises(ValueError, match=list(change)[0]):
            frame_resonance_frequency(**{**good, **change})


def test_p15_a_material_that_is_air():
    assert off(fluid(material(PLAIN), AIR), plain(AIR)) <= 1e-10
    for solve in (bar, strip):
        case = lambda foam: solve({"a": (None, 12 * MM), "b": (foam, 12 * MM)}, AIR)[2].acoustic_pressure
        filled, empty = case(PLAIN), case(None)
        assert np.abs(filled - empty).max() <= 1e-9 * np.abs(empty).max()


# -- P14: the thermoviscous solve of a pore ---------------------------------------------------------------------

@pytest.mark.parametrize("shape,ratio,whole,loss", [
    ("circle", 0.3, 5e-3, 5e-3), ("circle", 3, 5e-2, 6e-2), ("circle", 30, 5e-3, 6e-2),
    ("slit", 0.3, 5e-3, 5e-3), ("slit", 3, 5e-2, 6e-2), ("slit", 30, 5e-3, 4e-2)])
def test_p14_a_tube_and_a_slit_solved_in_full(shape, ratio, whole, loss):
    """The material reduced to one pore against ``solve_thermoviscous_acoustics``. The widths are the model's own error,
    up to 3 % in K and 5 % in Im K at these sizes."""
    a = ratio * AIR.delta_v
    k, zc = Duct(shape, a, AIR).solve().extract()
    pore = (Foam(1.0, 8 * AIR.eta / a ** 2, 1.0, a, a, a ** 2 / 8) if shape == "circle" else
            Foam(1.0, 3 * AIR.eta / a ** 2, 1.0, 2 * a, 2 * a, a ** 2 / 3))
    rho, bulk = fluid(material(pore), AIR)
    of_k, of_loss = errors_of(AIR.omega * np.sqrt(rho / bulk), k)
    of_z = abs(np.sqrt(rho * bulk) / zc - 1)
    print(shape, ratio, of_k, of_z, of_loss)
    assert of_k <= whole and of_z <= whole and of_loss <= loss


@pytest.mark.parametrize("page", ["docs/packages/galerkin/porous_acoustics.md",
                                  "docs/locales/ko/pages/packages/galerkin/porous_acoustics.md"])
def test_the_documented_example_runs(page, capsys):
    text = (Path(__file__).resolve().parents[2] / page).read_text(encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(re.search(r"```python\n(.*?)```", text, re.S).group(1), {})
    assert re.findall(r"0\.\d{4}", capsys.readouterr().out) == ["0.4651", "0.4410"]
