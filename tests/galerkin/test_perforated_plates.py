# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Perforated plates and interior impedances in 2D: the gates B1 to B10 registered before the code was written, and one run
of the study behind the end factors (studies/perforated_plate_ends.py).

References: the plate's formula written separately, transfer matrices, mode matching of a lined duct with a plate
(tests/_support/lined_duct_reference.py) and the full thermoviscous solve of one hole (perforated_plate_cell.py)."""
from pathlib import Path
import re
import sys
import warnings

import mpmath as mp
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from lined_duct_reference import LinedDuct  # noqa: E402
from foam_behind_hole import plate_impedance  # noqa: E402
from perforated_plate_cell import Cell  # noqa: E402
from porous_reference import MM, Foam, layered_mesh, plain, refined, stack_impedance, with_regions  # noqa: E402
from thermoviscous_meshes import grid_mesh  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
from galerkin import _p2_geometry as p2  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.perforated_plates import (FOK, PerforatedPlate, PerforatedPlateWarning,  # noqa: E402
                                        computed_sharp_edge_end_mass_factor, computed_sharp_edge_end_resistance_factor,
                                        contact_impedance, hole_wavelength)
from galerkin.porous_acoustics import JohnsonChampouxAllard  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR, FOAM = Air(), Foam()
ZC = AIR.rho * AIR.c
SIZES = dict(hole_diameter=0.8e-3, plate_thickness=0.8e-3, open_area_ratio=0.02, dynamic_viscosity=AIR.eta)
PLATE = PerforatedPlate(**SIZES, end_resistance_factor=computed_sharp_edge_end_resistance_factor,
                        end_mass_factor=computed_sharp_edge_end_mass_factor)


def of(plate, air):
    return plate.transfer_impedance(frequency=air.frequency, mass_density=air.rho)


def material(foam=FOAM):
    return JohnsonChampouxAllard(**foam.arguments(AIR))


def add_tag(mesh, name, on):
    """``mesh`` with the interior edges whose two ends satisfy ``on`` (N,) bool tagged ``name``."""
    tri = np.asarray(mesh.triangles)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    return Mesh(mesh.nodes, tri, {}, {**mesh.boundary_edges, name: edges[on[edges].all(axis=1)]}, mesh.regions, mesh.region_names)


# -- B1 the plate ------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("frequency", [20.0, 500.0, 8000.0])
def test_b1_the_formula(frequency):
    """In exp(+j omega t) with 40 digits, conjugated."""
    air = AIR.at(frequency=frequency)
    for d, h, share, beta, mass in ((3e-4, 5e-4, 0.01, 4.0, None), (3e-3, 1e-3, 0.05, 1.0, 0.9)):
        with mp.workdps(40):
            j, w = mp.mpc(0, 1), 2 * mp.pi * mp.mpf(frequency)
            eta, rho, dd, hh, phi = (mp.mpf(v) for v in (air.eta, air.rho, d, h, share))
            k = mp.sqrt(-j * w * rho / eta) * dd / 2
            hole = j * w * rho * hh / (1 - 2 / k * mp.besselj(1, k) / mp.besselj(0, k))
            coefficients = {1: "-1.40925", 3: "0.33818", 5: "0.06793", 6: "-0.02287", 7: "0.03015", 8: "-0.01641", 9: "0.01729",
                            10: "-0.01248", 11: "0.01205", 12: "-0.00985"}
            psi = 1 + sum(mp.mpf(c) * mp.sqrt(phi) ** n for n, c in coefficients.items())
            end = mp.mpf("0.85") * psi if mass is None else mp.mpf(mass)
            exact = complex(mp.conj((hole + beta * mp.sqrt(2 * eta * w * rho) / 2 + j * w * rho * end * dd) / phi))
        plate = PerforatedPlate(hole_diameter=d, plate_thickness=h, open_area_ratio=share, dynamic_viscosity=air.eta,
                                end_resistance_factor=beta, end_mass_factor=mass)
        assert abs(of(plate, air) / exact - 1) <= 1e-12
        assert exact.real > 0 > exact.imag


def test_b8_the_resolved_cell():
    """Friction and mass of the ends from a plate two diameters thick, used for one a diameter thick: a hole in its cell of
    gas solved in full. The literature's end mass is printed: 10 % off at x = 3."""
    for x in (3.0, 10.0):
        thick, cell = Cell(x, 2.0).solve(), Cell(x, 1.0).solve()
        plate = lambda beta, mass: of(PerforatedPlate(hole_diameter=cell.d, plate_thickness=cell.h, open_area_ratio=0.01,
                                                      dynamic_viscosity=cell.air.eta, end_resistance_factor=beta, end_mass_factor=mass),
                                      cell.air) / cell.impedance - 1
        run = abs(plate(thick.beta, thick.end_mass))
        formula = abs(plate(computed_sharp_edge_end_resistance_factor, computed_sharp_edge_end_mass_factor))
        print(f"x {x:g}: factors of the thick plate {run:.2e}, formulas {formula:.2e}, literature mass {abs(plate(thick.beta, None)):.2e}")
        assert run <= 5e-2 and formula <= 5e-2


def test_the_interaction_of_the_holes():
    """The series behind the end mass, against its coefficients computed from potential flow through an opening in a wall across
    a round tube (Fourier-Bessel sum turned into a contour integral, 25 digits), not copied from a paper. B1 cannot see a wrong
    digit there: its formula was written with the digits of the same source."""
    computed = (1, -1.40925241, 0, 0.338182682, 0, 0.0679327253, -0.0228735053, 0.0301466506, -0.0164097652, 0.0172856114,
                -0.0124820961, 0.0120505767, -0.0098524203)
    assert np.abs(np.subtract(FOK, computed)).max() <= 5.01e-6


def test_the_study_in_slow_flow():
    """A1: the friction of both ends is 6 pi eta / d when the flow is steady (Sampson)."""
    assert Cell(0.1, 2.0).solve().steady == pytest.approx(6 * np.pi, rel=5e-2)


# -- B2 to B4 across the whole duct --------------------------------------------------------------------------------

def strip(layers, plates, air, coordinates="cartesian", cell=3 * MM, height=6 * MM, drive=None, end=None):
    """(p / v at the driven end ``bottom``, the result) of a strip or cylinder of ``layers`` {name: (Foam or None, thickness)}
    with ``plates`` {name of the layer above: Z}; rigid at the top unless ``end`` gives an impedance."""
    mesh = layered_mesh({n: d for n, (_m, d) in layers.items()}, cell, height, 2)
    level, tags = 0.0, {}
    for name, (_m, d) in layers.items():
        if name in plates:
            mesh = add_tag(mesh, "under " + name, np.isclose(mesh.nodes[:, 1], level, atol=1e-9))
            tags["under " + name] = plates[name]
        level += d
    walls = [t for t in mesh.boundary_edges if t.startswith("right") or t == "left" and coordinates[0] == "c"]
    foams = {n: material(m) for n, (m, _d) in layers.items() if m is not None}
    result = solve_boundary_layer_acoustics(
        mesh, **air.arguments(True), **(drive or dict(outward_normal_velocity={"bottom": -1e-3})), coordinate_system=coordinates,
        slip_walls=walls + ([] if end else ["top"]), specific_acoustic_impedance={"top": end} if end else None,
        porous_regions=foams or None, interior_impedances=tags or None)
    nodes = result.mesh.nodes
    return result.acoustic_pressure[:len(nodes)][nodes[:, 1] == 0].mean() / 1e-3, result


def stack(layers, plates, air):
    """The transfer matrices from the rigid end up."""
    z = None
    for name in reversed(layers):
        foam, d = layers[name]
        rho, bulk = plain(air) if foam is None else foam.fluid(air)
        if z is None:
            z = stack_impedance([(rho, bulk, d)], air)
        else:
            k, zc = air.omega * np.sqrt(rho / bulk), np.sqrt(rho * bulk)
            t = np.tan(k * d)
            z = zc * (z - 1j * zc * t) / (zc - 1j * z * t)
        z += plates.get(name, 0.0)
    return z


STACKS = {"plate-air": {"gap": (None, 51 * MM)}, "plate-foam-air": {"foam": (FOAM, 24 * MM), "gap": (None, 27 * MM)}}


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
@pytest.mark.parametrize("name", STACKS)
def test_b2_stacks_against_transfer_matrices(name, coordinates):
    layers = {"front": (None, 30 * MM), **STACKS[name]}
    first = list(STACKS[name])[0]
    for frequency in (500.0, 2000.0):
        air = AIR.at(frequency=frequency)
        for plate in (PLATE, 300 - 150j):
            z = of(plate, air) if isinstance(plate, PerforatedPlate) else plate
            error = abs(strip(layers, {first: z if "foam" in first else plate}, air, coordinates)[0] / stack(layers, {first: z}, air) - 1)
            print(name, coordinates, frequency, error)
            assert error <= 1e-3


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
def test_b2_the_pressure_behind_the_plate(coordinates):
    """At the rigid end, sign and all. The impedance in front does not see a wrong sign behind a plate that parts the gas:
    with p1 + p2 in place of p1 - p2 every other check across the duct still held."""
    layers, z = {"front": (None, 30 * MM), "gap": (None, 51 * MM)}, of(PLATE, AIR)
    result = strip(layers, {"gap": PLATE}, AIR, coordinates)[1]
    nodes, k = result.mesh.nodes, AIR.omega / AIR.c
    far = result.acoustic_pressure[:len(nodes)][nodes[:, 1] > 80.9 * MM].mean()
    # p = q cos(k s) at s from the rigid end, so v = i q sin(k s) / zc towards it; through the plate, then back to the drive
    c, s = np.cos(k * 51 * MM), np.sin(k * 51 * MM)
    v = -1j * s / ZC
    p = c + z * v
    c, s = np.cos(k * 30 * MM), np.sin(k * 30 * MM)
    assert far == pytest.approx(1e-3 / (v * c - 1j * p * s / ZC), rel=1e-3)


def test_b3_a_plate_that_ends_in_the_gas_vanishes():
    clear = solve_half(half_covered(), 1e-9 * ZC)
    base = solve_boundary_layer_acoustics(
        half_covered(), **AIR.arguments(True), prescribed_acoustic_pressure={"left": 1.0},
        specific_acoustic_impedance={"right": ZC}, slip_walls=("top", "bottom"))
    n = len(base.mesh.nodes)
    assert np.abs(clear.acoustic_pressure[:n] - base.acoustic_pressure[:n]).max() <= 1e-7


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
def test_b3_no_plate_and_a_wall(coordinates):
    layers = {"front": (None, 30 * MM), "gap": (None, 51 * MM)}
    clear, tiny = strip(layers, {}, AIR, coordinates)[0], strip(layers, {"gap": 1e-9 * ZC}, AIR, coordinates)[0]
    wall = strip({"front": layers["front"]}, {}, AIR, coordinates)[0]
    huge = strip(layers, {"gap": 1e9 * ZC}, AIR, coordinates)[0]
    print(abs(tiny / clear - 1), abs(huge / wall - 1))
    assert abs(tiny / clear - 1) <= 1e-7 and abs(huge / wall - 1) <= 1e-7


def parts(r, suffix=""):
    return sum(getattr(r, n + suffix) for n in ("viscous_dissipation", "thermal_dissipation", "impedance_absorbed_power",
                                                "porous_dissipation")) + sum(getattr(r, "interior_impedance_dissipation" + suffix).values())


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
def test_b4_power(coordinates):
    layers = {"front": (None, 30 * MM), "foam": (FOAM, 24 * MM), "gap": (None, 27 * MM)}
    suffix, area = ("_per_depth", 6 * MM) if coordinates[0] == "c" else ("", np.pi * (6 * MM) ** 2)
    _z, r = strip(layers, {"foam": of(PLATE, AIR), "gap": 100 - 20j}, AIR, coordinates, end=2 * ZC)
    assert getattr(r, "acoustic_input_power" + suffix) == pytest.approx(parts(r, suffix), rel=1e-10)
    lost = getattr(r, "interior_impedance_dissipation" + suffix)
    assert set(lost) == {"under foam", "under gap"} and min(lost.values()) > 0
    # a plate on the driven end's own velocity: 1/2 Re Z |v|^2 over its area, the duct before it a thousandth of a wavelength
    _z, r = strip({"front": (None, 0.3 * MM), "gap": (None, 51 * MM)}, {"gap": PLATE}, AIR, coordinates, cell=0.15 * MM)
    one = np.asarray(r.mesh.boundary_edges["under gap"])[:, 0]
    y = r.mesh.nodes[:, 1]
    assert np.allclose(y[one], 0.3 * MM)
    k = AIR.omega / AIR.c
    behind = stack({"gap": (None, 51 * MM)}, {}, AIR) + of(PLATE, AIR)
    turn = np.tan(k * 0.3 * MM)
    front = ZC * (behind - 1j * ZC * turn) / (ZC - 1j * behind * turn)
    v = 1e-3 * (np.cos(k * 0.3 * MM) + 1j * front / ZC * np.sin(k * 0.3 * MM))
    assert getattr(r, "interior_impedance_dissipation" + suffix)["under gap"] == pytest.approx(
        0.5 * of(PLATE, AIR).real * abs(v) ** 2 * area, rel=1e-6)


# -- B5 to B7 plates along, part of the way across, and meeting ------------------------------------------------------

def lined_duct(cell=4 * MM):
    """Half of a duct 40 mm high with 25 mm of foam on 200 mm of it, 60 mm of bare duct before and after."""
    x = np.linspace(0, 320 * MM, int(round(320 * MM / cell)) + 1)
    y = np.concatenate([np.linspace(0, 20 * MM, int(round(20 * MM / cell)) + 1), np.linspace(20 * MM, 45 * MM, int(round(25 * MM / cell)) + 1)[1:]])
    middle = lambda v: (v[1:] + v[:-1]) / 2
    keep = (middle(y)[None, :] < 20 * MM) | ((middle(x)[:, None] > 60 * MM) & (middle(x)[:, None] < 260 * MM))
    mesh = with_regions(grid_mesh(x, y, keep), ["air", "foam"], lambda c: (c[:, 1] > 20 * MM).astype(int))
    n = mesh.nodes
    return add_tag(mesh, "plate", np.isclose(n[:, 1], 20 * MM) & (n[:, 0] > 59.9 * MM) & (n[:, 0] < 260.1 * MM))


@pytest.mark.parametrize("frequency", [250.0, 500.0, 1000.0, 2000.0])
def test_b5_a_plate_on_the_lining_against_mode_matching(frequency):
    air, mesh = AIR.at(frequency=frequency), lined_duct()
    r = solve_boundary_layer_acoustics(
        mesh, **air.arguments(True), prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": ZC},
        slip_walls=[t for t in mesh.boundary_edges if t not in ("left", "right", "plate")], porous_regions={"foam": material()},
        interior_impedances={"plate": of(PLATE, air)})
    v = r.acoustic_volume_velocity_per_depth["left"] / (20 * MM)
    arrives = 20 * MM * abs((1 - ZC * v) / 2) ** 2 / (2 * ZC)
    loss = -10 * np.log10(r.impedance_absorbed_power_per_depth / arrives)
    exact = LinedDuct(FOAM, 20 * MM, 25 * MM, 200 * MM, air, plate=of(PLATE, air))
    bare = LinedDuct(FOAM, 20 * MM, 25 * MM, 200 * MM, air)
    print(f"{frequency:g} Hz: {loss:.4f} dB, mode matching {exact.transmission_loss:.4f}; without the plate {bare.transmission_loss:.4f}")
    assert abs(loss - exact.transmission_loss) <= 0.1
    assert r.acoustic_input_power_per_depth == pytest.approx(parts(r, "_per_depth"), rel=1e-10)


def half_covered(cells=20):
    """A duct 40 x 80 mm with a plate over its lower half, halfway along: its upper rim is in the gas."""
    mesh = grid_mesh(np.linspace(0, 80 * MM, 2 * cells + 1), np.linspace(0, 40 * MM, cells + 1))
    mesh = Mesh(mesh.nodes, mesh.triangles, {}, mesh.boundary_edges, np.zeros(len(mesh.triangles), dtype=int), ["air"])
    n = mesh.nodes
    return add_tag(mesh, "plate", np.isclose(n[:, 0], 40 * MM) & (n[:, 1] < 20.1 * MM))


def solve_half(mesh, z=200 - 300j):
    return solve_boundary_layer_acoustics(
        mesh, **AIR.arguments(True), prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": ZC},
        slip_walls=("top", "bottom"), interior_impedances={"plate": z})


def test_b6_a_plate_that_ends_in_the_gas():
    mesh = half_covered()
    coarse = solve_half(mesh)
    assert len(coarse.mesh.nodes) == len(mesh.nodes) + 10                  # eleven nodes on the plate, its rim once
    fine = solve_half(refined(mesh)[0])
    # compared at the coarse mesh's points, side by side: the fine values at every node of the coarse P2 space
    points = np.concatenate([coarse.mesh.nodes, coarse.mesh.nodes[coarse.edges].mean(axis=1)])
    space = p2.space(coarse.mesh)
    side = np.zeros(space.size)
    side[space.cells] = np.sign(coarse.mesh.nodes[coarse.mesh.triangles].mean(axis=1)[:, :1] - 40 * MM)
    fine_side = np.zeros(len(fine.mesh.nodes))
    fine_side[fine.mesh.triangles] = np.sign(fine.mesh.nodes[fine.mesh.triangles].mean(axis=1)[:, :1] - 40 * MM)
    key = lambda q, s: (*np.round(q / 1e-7).astype(int).tolist(), int(s) if abs(q[0] - 40 * MM) < 1e-9 and q[1] < 19.9 * MM else 0)
    table = {key(q, s): v for q, s, v in zip(fine.mesh.nodes, fine_side, fine.acoustic_pressure)}
    other = np.array([table[key(q, s)] for q, s in zip(points, side)])
    _grad, area, bary, weights, _ = p2.affine_geometry(coarse.mesh)
    norm = lambda f: np.sqrt(np.einsum("t,q,tq->", area, weights, np.abs(f[space.cells] @ p2.basis(bary).T) ** 2))
    error = norm(coarse.acoustic_pressure - other) / norm(other)
    print("B6", error)
    assert error <= 3e-3
    assert coarse.acoustic_input_power_per_depth == pytest.approx(parts(coarse, "_per_depth"), rel=1e-10)


def test_b7_three_plates_that_meet():
    mesh = grid_mesh(np.linspace(0, 60 * MM, 13), np.linspace(0, 40 * MM, 9))
    mesh = Mesh(mesh.nodes, mesh.triangles, {}, mesh.boundary_edges, np.zeros(len(mesh.triangles), dtype=int), ["air"])
    n, at = mesh.nodes, lambda v, s: np.isclose(v, s, atol=1e-9)
    mesh = add_tag(mesh, "left plate", at(n[:, 1], 20 * MM) & (n[:, 0] < 30.1 * MM))
    mesh = add_tag(mesh, "lower", at(n[:, 0], 30 * MM) & (n[:, 1] < 20.1 * MM))
    mesh = add_tag(mesh, "upper", at(n[:, 0], 30 * MM) & (n[:, 1] > 19.9 * MM))
    order = np.random.default_rng(1).permutation(len(mesh.triangles))
    mixed = Mesh(mesh.nodes, mesh.triangles[order], {}, mesh.boundary_edges, mesh.regions[order], mesh.region_names)
    found = []
    for m in (mesh, mixed):
        r = solve_boundary_layer_acoustics(
            m, **AIR.arguments(True), outward_normal_velocity={"left": -1e-3}, specific_acoustic_impedance={"right": ZC},
            slip_walls=("top", "bottom"), interior_impedances={"left plate": 50 - 10j, "lower": 400.0, "upper": 20 - 300j})
        assert len(r.mesh.nodes) == len(mesh.nodes) + 6 + 4 + 4 + 2        # the meeting point three times
        assert r.acoustic_input_power_per_depth == pytest.approx(parts(r, "_per_depth"), rel=1e-10)
        found.append([*r.interior_impedance_dissipation_per_depth.values(), r.acoustic_input_power_per_depth])
    assert found[0] == pytest.approx(found[1], rel=1e-9)


# -- B9, B10 -------------------------------------------------------------------------------------------------------

def test_b9_plate_refusals_and_warnings():
    good = dict(SIZES, end_resistance_factor=4.0)
    with pytest.raises(TypeError, match="end_resistance_factor"):
        PerforatedPlate(**SIZES)
    for change, words in (({"end_resistance_factor": None}, "no default"), ({"end_resistance_factor": -1.0}, "not negative"),
                          ({"end_mass_factor": -0.1}, "not negative"), ({"end_resistance_factor": np.inf}, "finite"),
                          ({"end_resistance_factor": 1j}, "one real number"), ({"open_area_ratio": 1.0}, "below 1"),
                          ({"open_area_ratio": 0.0}, "open_area_ratio"), ({"hole_diameter": -1.0}, "hole_diameter"),
                          ({"plate_thickness": 0.0}, "plate_thickness"), ({"dynamic_viscosity": 0.0}, "dynamic_viscosity")):
        with pytest.raises(ValueError, match=words):
            PerforatedPlate(**{**good, **change})
    for value in (lambda **k: -1.0, lambda **k: np.nan, lambda **k: 1j, lambda **k: [1.0, 2.0], lambda **k: None):
        with pytest.raises(ValueError, match=r"end_resistance_factor at x = 8\.1"):
            of(PerforatedPlate(**{**good, "end_resistance_factor": value}), AIR)
    with pytest.raises(ValueError, match=r"end_mass_factor at x = 8\.1"):
        of(PerforatedPlate(**good, end_mass_factor=lambda *, perforation_constant, open_area_ratio: -open_area_ratio), AIR)
    with pytest.warns(PerforatedPlateWarning, match="mean free paths"):
        PerforatedPlate(**{**good, "hole_diameter": 6e-7})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        of(PLATE, AIR)
        PerforatedPlate(**{**good, "hole_diameter": 8e-7})
        for x in (0.3, 30.0):
            computed_sharp_edge_end_resistance_factor(perforation_constant=x)
            computed_sharp_edge_end_mass_factor(perforation_constant=x, open_area_ratio=0.01)
    mass = computed_sharp_edge_end_mass_factor
    for call in (lambda: computed_sharp_edge_end_resistance_factor(perforation_constant=0.29),
                 lambda: mass(perforation_constant=31.0, open_area_ratio=0.02),
                 lambda: mass(perforation_constant=3.0, open_area_ratio=0.05)):
        with pytest.warns(PerforatedPlateWarning, match="outside"):
            assert call() > 0


def test_b9_interior_impedance_refusals_and_warnings():
    mesh = half_covered()
    for z, words in ((0.0, "must be nonzero"), (-1.0 + 2j, "nonnegative real part")):
        with pytest.raises(ValueError, match=words):
            solve_half(mesh, z)
    with pytest.raises(TypeError):
        solve_half(mesh, "200")
    base = dict(**AIR.arguments(True), prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": ZC})
    n = mesh.nodes
    one = add_tag(mesh, "one", np.isclose(n[:, 0], 40 * MM) & np.isclose(n[:, 1], 29 * MM, atol=1.1 * MM))
    twice = add_tag(mesh, "again", np.isclose(n[:, 0], 40 * MM) & (n[:, 1] < 4.1 * MM))
    for m, tags, words in ((mesh, {"top": 1.0}, "does not lie between two triangles"), (mesh, {"nothing": 1.0}, "is not a tag"),
                           (one, {"one": 1.0}, "at least two edges"), (twice, {"plate": 1.0, "again": 1.0}, "shares an edge")):
        with pytest.raises(ValueError, match=words):
            solve_boundary_layer_acoustics(m, **base, slip_walls=("top", "bottom")[tags.get("top") is not None:], interior_impedances=tags)
    coarse = PerforatedPlate(**{**SIZES, "hole_diameter": 10 * MM}, end_resistance_factor=4.0)
    other = PerforatedPlate(**{**SIZES, "dynamic_viscosity": 2e-5}, end_resistance_factor=4.0)
    for plate, words in ((coarse, "mm apart|m apart"), (other, "made with dynamic_viscosity")):
        with pytest.warns(PerforatedPlateWarning, match=words) as caught:
            solve_half(mesh, plate)
        assert {w.filename for w in caught if issubclass(w.category, PerforatedPlateWarning)} == {__file__}


# -- absorbers beside a plate --------------------------------------------------------------------------------------

def touching(contact, **changes):
    return PerforatedPlate(**{**SIZES, "end_resistance_factor": computed_sharp_edge_end_resistance_factor,
                              "end_mass_factor": computed_sharp_edge_end_mass_factor, "porous_contact": contact, **changes})


OTHER = FOAM.with_(sigma=6000.0, viscous=120e-6)
BESIDE = {"behind": ("foam", {"foam": (FOAM, 24 * MM), "gap": (None, 27 * MM)}), "in front": ("gap", {"foam": (FOAM, 24 * MM), "gap": (None, 27 * MM)}),
          "both sides": ("other", {"foam": (FOAM, 24 * MM), "other": (OTHER, 27 * MM)})}


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
@pytest.mark.parametrize("name", BESIDE)
def test_an_absorber_that_touches_the_plate(name, coordinates):
    """A1: the term written again; the stack with it against transfer matrices."""
    tag, layers = BESIDE[name][0], {"front": (None, 30 * MM), **BESIDE[name][1]}
    for frequency in (500.0, 2000.0):
        air = AIR.at(frequency=frequency)
        z, r = strip(layers, {tag: touching(True)}, air, coordinates)
        heavier = {"behind": FOAM.fluid(air)[0] - air.rho, "in front": FOAM.fluid(air)[0] - air.rho,
                   "both sides": FOAM.fluid(air)[0] + OTHER.fluid(air)[0] - 2 * air.rho}[name]
        a = np.sqrt(0.02)
        psi = (1 - 1.40925 * a + 0.33818 * a ** 3 + 0.06793 * a ** 5 - 0.02287 * a ** 6 + 0.03015 * a ** 7 - 0.01641 * a ** 8
               + 0.01729 * a ** 9 - 0.01248 * a ** 10 + 0.01205 * a ** 11 - 0.00985 * a ** 12)
        x = 0.8e-3 * np.sqrt(air.omega * air.rho / (4 * air.eta))
        friction = np.hypot(3.458, 12.788 / x) * np.sqrt(2 * air.eta * air.omega * air.rho) / 2
        exact = of(PLATE, air) - (1j * air.omega * heavier * 0.85 / 2 * psi * 0.8e-3 + friction * (1 if name == "both sides" else 0.5)) / 0.02
        assert abs(r.interior_transfer_impedance["under " + tag] / exact - 1) <= 1e-12
        assert abs(z / stack(layers, {tag: exact}, air) - 1) <= 1e-3


@pytest.mark.parametrize("diameter", [0.5 * MM, 1 * MM, 3 * MM])
def test_a_meshed_hole_with_foam_behind_it(diameter):
    """A2: what the foam adds, against a loss-free hole in its cell. The flow leaves the mouth at more nearly uniform pressure
    than the formula's uniform velocity, which makes it 5 to 8 % less. The registered measure counts the spring of the gas in
    the hole as part of Z and misses 10 % at 8 % open area and 500 Hz (printed)."""
    for share in (0.01, 0.04, 0.08):
        for frequency in (500.0, 2000.0):
            air = AIR.at(frequency=frequency)
            term = contact_impedance(touching(True, hole_diameter=diameter, open_area_ratio=share, end_resistance_factor=0.0,
                                              end_mass_factor=0.0), air.omega, air.rho, FOAM.fluid(air)[0] - air.rho, 1)
            added = [plate_impedance(diameter, share, air, material(), FOAM.fluid(air), hole_volume=v)
                     - plate_impedance(diameter, share, air, None, plain(air), hole_volume=v) for v in (True, False)]
            error, registered = (abs(z / term - 1) for z in added)
            print(f"d {diameter:g} share {share} {frequency:g} Hz: {error:.4f}; as registered {registered:.4f}")
            assert error <= 0.1


@pytest.mark.parametrize("diameter, share", [(0.5 * MM, 0.02), (1 * MM, 0.05), (3 * MM, 0.05), (4 * MM, 0.2)])
def test_a_meshed_hole_that_rubs_with_foam_behind_it(diameter, share):
    """The resistance that foam adds to a hole with wall losses. Not a registered gate: the friction of the end in contact was
    taken off after a review had measured 9 to 40 % too much with it; without it these cases are 10 % below to 16 % above."""
    for sigma in (1e4, 4e4):
        for frequency in (500.0, 2000.0):
            air, foam = AIR.at(frequency=frequency), FOAM.with_(sigma=sigma)
            plate = touching(True, hole_diameter=diameter, plate_thickness=diameter, open_area_ratio=share)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                term = contact_impedance(plate, air.omega, air.rho, foam.fluid(air)[0] - air.rho, 1).real
                added = (plate_impedance(diameter, share, air, material(foam), foam.fluid(air), hole_volume=True, losses=True)
                         - plate_impedance(diameter, share, air, None, plain(air), hole_volume=True, losses=True)).real
            print(f"d {diameter:g} share {share} sigma {sigma:g} {frequency:g} Hz: {term:.1f} against {added:.1f} Pa s/m, {term / added - 1:+.3f}")
            assert abs(term / added - 1) <= 0.2


@pytest.mark.parametrize("coordinates", ["cartesian", "axisymmetric"])
def test_porous_contact_is_asked_for(coordinates):
    layers = {"front": (None, 30 * MM), "foam": (FOAM, 24 * MM), "gap": (None, 27 * MM)}
    for tag in ("foam", "gap"):
        with pytest.raises(ValueError, match=f"under {tag}.*lies on a porous region.*porous_contact=True"):
            strip(layers, {tag: PLATE}, AIR, coordinates)
        apart = strip(layers, {tag: touching(False)}, AIR, coordinates)[1]
        number = strip(layers, {tag: of(PLATE, AIR)}, AIR, coordinates)[1]
        assert apart.acoustic_pressure.tobytes() == number.acoustic_pressure.tobytes()
        assert apart.interior_transfer_impedance == number.interior_transfer_impedance == {"under " + tag: of(PLATE, AIR)}
    spaced = {"front": layers["front"], "gap": (None, 3 * MM), "foam": layers["foam"]}
    for gas_only in (spaced, {"front": layers["front"], "gap": layers["gap"]}):
        with pytest.raises(ValueError, match="no porous region lies beside"):
            strip(gas_only, {"gap": touching(True)}, AIR, coordinates)
        strip(gas_only, {"gap": PLATE}, AIR, coordinates)
    for value in ("yes", 1, 0.0):
        with pytest.raises(ValueError, match="porous_contact must be"):
            touching(value)


def test_a_plate_partly_on_an_absorber():
    """Half on foam and half on gas, or on two foams, it has no single impedance; foam that changes sides has."""
    grid = grid_mesh(np.linspace(0, 40 * MM, 9), np.linspace(0, 20 * MM, 5))
    grid = add_tag(grid, "plate", np.isclose(grid.nodes[:, 1], 10 * MM))
    quarter = lambda c: 2 * (c[:, 1] > 10 * MM) + (c[:, 0] > 20 * MM)
    solve = lambda foams, contact: solve_boundary_layer_acoustics(
        with_regions(grid, ["a", "b", "c", "d"], quarter), **AIR.arguments(True), prescribed_acoustic_pressure={"left": 1.0},
        slip_walls=("top", "bottom", "right"), porous_regions={n: material(f) for n, f in foams.items()},
        interior_impedances={"plate": touching(contact)}).interior_transfer_impedance["plate"]
    for foams in ({"c": FOAM}, {"c": FOAM, "d": OTHER}):
        with pytest.raises(ValueError, match="change along it"):
            solve(foams, True)
        assert solve(foams, False) == of(PLATE, AIR)
    assert solve({"c": FOAM, "b": FOAM}, True) == solve({"c": FOAM, "d": FOAM}, True) != of(PLATE, AIR)


def test_a_plate_too_thick_for_its_model():
    """Against the wavelength in the hole: nearly that of the gas in a wide one, far shorter in a narrow one."""
    k = AIR.omega / AIR.c
    for d in (3 * MM, 0.02 * MM):
        plate = PerforatedPlate(**{**SIZES, "hole_diameter": d, "end_resistance_factor": 4.0})
        wave = hole_wavelength(plate, AIR.omega, AIR.rho, AIR.c)
        narrow = 2 * np.pi / k * np.sqrt(d ** 2 * AIR.omega * AIR.rho / (32 * AIR.eta))         # Poiseuille: |rho| = 32 eta / (omega d^2)
        assert wave == pytest.approx(2 * np.pi / k if d > MM else narrow, rel=4e-2 if d > MM else 1e-3)
        for share, count in ((0.0999, 0), (0.1001, 1)):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                solve_half(half_covered(), PerforatedPlate(**{**SIZES, "hole_diameter": d, "plate_thickness": share * wave, "end_resistance_factor": 4.0}))
            found = [str(w.message) for w in caught if "times the wavelength" in str(w.message)]
            assert len(found) == count and all(f"{wave:.3g} m" in m and "0.1 times" in m for m in found)


def test_b10_without_interior_impedances_nothing_changes():
    mesh = half_covered(8)
    base = dict(**AIR.arguments(True), prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": ZC},
                slip_walls=("top", "bottom"))
    without, none = (solve_boundary_layer_acoustics(mesh, **base, **more) for more in ({}, {"interior_impedances": None}))
    assert without.acoustic_pressure.tobytes() == none.acoustic_pressure.tobytes()
    assert without.interior_impedance_dissipation_per_depth == {} and len(without.mesh.nodes) == len(mesh.nodes)


def test_the_other_boundaries_follow_the_cut():
    """A plate that meets the driven end: the end's two halves stay driven, also when it is given as a node tag."""
    mesh = grid_mesh(np.linspace(0, 40 * MM, 9), np.linspace(0, 20 * MM, 5))
    n = mesh.nodes
    mesh = add_tag(mesh, "plate", np.isclose(n[:, 1], 10 * MM))
    left = {"left": np.flatnonzero(n[:, 0] == 0)}
    by_nodes = Mesh(n, mesh.triangles, left, {k: v for k, v in mesh.boundary_edges.items() if k != "left"})
    case = dict(**AIR.arguments(True), prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": ZC},
                slip_walls=("top", "bottom"), interior_impedances={"plate": 5e3})
    a, b = (solve_boundary_layer_acoustics(m, **case) for m in (mesh, by_nodes))
    plain_ = solve_boundary_layer_acoustics(mesh, **{**case, "interior_impedances": None})
    flows = [r.acoustic_volume_velocity_per_depth["left"] for r in (a, b, plain_)]
    assert flows == pytest.approx([flows[2]] * 3, rel=1e-9)                 # a plane wave does not notice the plate


@pytest.mark.parametrize("page", ["docs/packages/galerkin/perforated_plates.md",
                                  "docs/locales/ko/pages/packages/galerkin/perforated_plates.md"])
def test_the_documented_example_runs(page, capsys):
    text = (Path(__file__).resolve().parents[2] / page).read_text(encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(re.search(r"```python\n(.*?)```", text, re.S).group(1), {})
    assert re.findall(r"0\.\d{3}", capsys.readouterr().out) == ["0.654"]
