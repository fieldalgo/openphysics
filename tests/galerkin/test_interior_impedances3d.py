# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Interior impedances of ``galerkin.acoustics3d``: thin layers on faces inside a tetrahedral mesh, across which the pressure
jumps. The gates G1 to G4, G9 to G11 and G13 to G15 were registered before the code was written.

References: transfer matrices and one duct mode in closed form, both written here; the flow through a tilted plate at low
frequency; node counts by hand; the same engine without the layer; the 2D engine for what an absorber adds to a plate.
Pressures are compared behind a layer as well as before it: the sound in front of a layer that parts the gas does not see
a wrong sign behind it."""
from pathlib import Path
import re
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from porous_reference import MM, Foam, layered_box, layered_mesh  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
import galerkin.acoustics3d  # noqa: E402
from galerkin.acoustics3d import NarrowDuct, PMLBox, solve_acoustic_pressure_3d  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.mesh3d import Mesh3D, box_mesh  # noqa: E402
from galerkin.perforated_plates import (PerforatedPlate, PerforatedPlateWarning,  # noqa: E402
                                        computed_sharp_edge_end_mass_factor, computed_sharp_edge_end_resistance_factor)
from galerkin.porous_acoustics import JohnsonChampouxAllard  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR, FOAM, V = Air(), Foam(), 1e-3
ZC, SCREEN = AIR.rho * AIR.c, 200 - 300j
GAS = dict(mass_density=AIR.rho, speed_of_sound=AIR.c)


def material(foam=FOAM):
    return JohnsonChampouxAllard(**foam.arguments(AIR))


def plate(**changes):
    return PerforatedPlate(**{**dict(hole_diameter=0.8e-3, plate_thickness=0.8e-3, open_area_ratio=0.02, dynamic_viscosity=AIR.eta,
                                     end_resistance_factor=computed_sharp_edge_end_resistance_factor,
                                     end_mass_factor=computed_sharp_edge_end_mass_factor), **changes})


# -- meshes ------------------------------------------------------------------------------------------------------

def with_plates(mesh, quadratic=True, nodes=None, **on):
    """``mesh`` with the interior faces whose corners (F, 3, 3) satisfy ``on[tag]`` (F, 3) bool, wound towards +x + y + z, so
    that side 1 is the lower one; its nodes moved to ``nodes`` afterwards."""
    faces, count = mesh.faces()
    faces = faces[count == 2]
    p = mesh.nodes[faces]
    down = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]).sum(axis=1) < 0
    faces[down] = faces[down][:, [0, 2, 1]]
    out = Mesh3D(mesh.nodes if nodes is None else nodes, mesh.tets.copy(), regions=mesh.regions, region_names=mesh.region_names,
                 tagged_faces=mesh.tagged_faces, interior_faces={tag: faces[f(p).all(axis=1)] for tag, f in on.items()})
    return QuadraticMesh3D(out) if quadratic else out


def at(axis, value, *limits):
    """The faces in a coordinate plane, within ``limits`` (axis, lowest, highest)."""
    def on(p):
        inside = np.isclose(p[..., axis], value, atol=1e-9)
        for a, low, high in limits:
            inside &= (p[..., a] > low - 1e-9) & (p[..., a] < high + 1e-9)
        return inside
    return on


def solve(mesh, layers, frequency=1000.0, **more):
    return solve_acoustic_pressure_3d(mesh, frequency=frequency, **{**GAS, **more}, interior_impedances=layers)


# -- the test's own integrals over faces ---------------------------------------------------------------------------

#: a rule of degree 5 on the triangle, from Gauss points on the square
_T, _W = np.polynomial.legendre.leggauss(4)
_T, _W = (_T + 1) / 2, _W / 2
RULE = np.array([[1 - s, s * (1 - t), s * t] for s in _T for t in _T])
WEIGHT = np.array([2 * s * ws * wt for s, ws in zip(_T, _W) for wt in _W])


def on_faces(nodes, faces, values):
    """(points (F, Q, 3), values there (F, Q), weights (F, Q) with the area) of a P1 or P2 field on ``faces``."""
    corners = nodes[faces[:, :3]]
    a, b, c = RULE.T
    shape = (RULE if faces.shape[1] == 3 else
             np.stack([a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1), 4 * a * b, 4 * b * c, 4 * c * a], axis=1))
    area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2
    return np.einsum("qa,fad->fqd", RULE, corners), values[faces] @ shape.T, area[:, None] * WEIGHT


def outer_faces(mesh, result, tag):
    """The faces of an exterior tag in the numbering of ``result``, found through the tetrahedron that owns each."""
    faces, given = np.asarray(mesh.tagged_faces[tag]), np.asarray(mesh.tets)
    if result.cells is None:
        return faces
    wanted, owner = set(map(frozenset, faces[:, :3].tolist())), {}
    for t, corners in enumerate(given[:, :4].tolist()):
        for k in range(4):
            face = frozenset(corners[:k] + corners[k + 1:])
            if face in wanted:
                owner[face] = t
    t = np.array([owner[frozenset(f)] for f in faces[:, :3].tolist()])
    return result.cells[t[:, None], np.argmax(given[t][:, None, :] == faces[:, :, None], axis=2)]


def places(mesh, result):
    return mesh.nodes if result.node_origin is None else mesh.nodes[result.node_origin]


def mean(mesh, result, tag):
    _x, p, w = on_faces(places(mesh, result), outer_faces(mesh, result, tag), result.acoustic_pressure)
    return np.sum(p * w) / np.sum(w)


def balance(mesh, result, drives, ends=None):
    """|input / (impedance + porous + layers) - 1|, every power but the porous one integrated here."""
    x, p = places(mesh, result), result.acoustic_pressure
    gives = 0.0
    for tag, v in drives.items():
        _x, q, w = on_faces(x, outer_faces(mesh, result, tag), p)
        gives -= 0.5 * np.sum(q * np.conj(v) * w).real
    takes = result.porous_dissipation
    for tag, z in (ends or {}).items():
        _x, q, w = on_faces(x, outer_faces(mesh, result, tag), p)
        takes += 0.5 * np.real(1 / z) * np.sum(abs(q) ** 2 * w)
    for tag, (one, two) in result.interior_impedance_faces.items():
        (_x, front, w), (_y, back, _w) = on_faces(x, one, p), on_faces(x, two, p)
        lost = 0.5 * np.real(1 / result.interior_transfer_impedance[tag]) * np.sum(abs(front - back) ** 2 * w)
        assert result.interior_impedance_dissipation[tag] == pytest.approx(lost, rel=1e-10, abs=1e-14 * abs(gives))
        takes += lost
    return abs(gives / takes - 1)


# -- G1 to G3 across a bar ------------------------------------------------------------------------------------------

def bar(layers, plates, frequency, cell=3 * MM, quadratic=True, density=None, speed=None, **more):
    """(mesh, result, p / v at the drive, p / v at the rigid end) of a bar along x of ``layers`` {name: thickness}, with
    ``plates`` {name of the layer behind: Z}."""
    mesh = layered_box(layers, cell, 6 * MM, 2, quadratic=False)
    starts = dict(zip(layers, np.cumsum([0.0, *layers.values()])))
    mesh = with_plates(mesh, quadratic, **{name: at(0, starts[name]) for name in plates})
    result = solve(mesh, plates or None, frequency, outward_normal_velocity={"x0": -V},
                   **({} if density is None else dict(mass_density=density, speed_of_sound=speed)), **more)
    return mesh, result, mean(mesh, result, "x0") / V, mean(mesh, result, "x1") / V


def stack(layers, plates, fluids, frequency):
    """(p / v at the drive, p / v at the rigid end) by transfer matrices, from the rigid end back; exp(-i omega t)."""
    p, v, w = 1.0 + 0j, 0j, 2 * np.pi * frequency
    for name in reversed(layers):
        rho, bulk = fluids.get(name, (AIR.rho, AIR.rho * AIR.c ** 2))
        k, z = w * np.sqrt(rho / bulk + 0j), np.sqrt(rho * bulk + 0j)
        c, s = np.cos(k * layers[name]), np.sin(k * layers[name])
        p, v = p * c - 1j * z * v * s, v * c - 1j * p * s / z
        p += plates.get(name, 0.0) * v
    return p / v, 1 / v


LAYERS = {"front": 30 * MM, "foam": 24 * MM, "gap": 27 * MM}
NUMBERS = {"foam": SCREEN, "gap": 90 + 40j}


def check_stack(got, exact, where):
    errors = [abs(a / b - 1) for a, b in zip(got, exact)]
    print("stack", where, *(f"{e:.2e}" for e in errors))
    assert max(errors) <= 1e-3


@pytest.mark.parametrize("frequency", [500.0, 2000.0])
def test_g1_g3_stacks_against_transfer_matrices(frequency):
    """Two layers of different Z around foam, around a narrow duct's gas, and a perforated plate behind another gas."""
    air = AIR.at(frequency=frequency)
    mesh, r, *got = bar(LAYERS, NUMBERS, frequency, porous_regions={"foam": material()})
    check_stack(got, stack(LAYERS, NUMBERS, {"foam": FOAM.fluid(air)}, frequency), f"foam {frequency:g} Hz")
    assert r.interior_transfer_impedance == NUMBERS and r.porous_dissipation > 0
    lost = balance(mesh, r, {"x0": -V})
    duct = NarrowDuct(cross_section="circle", radius=0.3 * MM, dynamic_viscosity=AIR.eta, thermal_conductivity=AIR.kappa,
                      specific_heat_capacity=AIR.cp, ambient_temperature=AIR.t0)
    _m, _r, *got = bar(LAYERS, NUMBERS, frequency, narrow_regions={"foam": duct})
    check_stack(got, stack(LAYERS, NUMBERS, {"foam": duct.effective_fluid(frequency=frequency, **GAS)}, frequency), "narrow duct")
    layers = {"other": 30 * MM, "front": 24 * MM, "gap": 27 * MM}
    mesh, r, *got = bar(layers, {"gap": plate()}, frequency, density={"other": 0.4, "front": AIR.rho, "gap": AIR.rho},
                        speed={"other": 600.0, "front": AIR.c, "gap": AIR.c})
    z = plate().transfer_impedance(frequency=frequency, mass_density=AIR.rho)
    assert r.interior_transfer_impedance == {"gap": z}
    check_stack(got, stack(layers, {"gap": z}, {"other": (0.4, 0.4 * 600.0 ** 2)}, frequency), "plate behind another gas")
    lost = max(lost, balance(mesh, r, {"x0": -V}))
    # a layer without resistance loses nothing
    mesh, r, *_got = bar(LAYERS, {"foam": -300j, "gap": 150j}, frequency, porous_regions={"foam": material()})
    lost = max(lost, balance(mesh, r, {"x0": -V}))
    print(f"G3 {lost:.1e}")
    assert lost <= 1e-10 and set(r.interior_impedance_dissipation.values()) == {0.0}


def test_g1_order_of_linear_elements():
    exact = stack(LAYERS, NUMBERS, {"foam": FOAM.fluid(AIR.at(frequency=500.0))}, 500.0)
    errors = []
    for cell in (3 * MM, 1.5 * MM, 0.75 * MM):
        got = bar(LAYERS, NUMBERS, 500.0, cell, quadratic=False, porous_regions={"foam": material()})[2:]
        errors.append([abs(a / b - 1) for a, b in zip(got, exact)])
    orders = np.log2(np.divide(errors[:-1], errors[1:]))
    print("G1 P1", errors, "orders", orders)
    assert orders.min() >= 1.8


def test_g2_no_plate_and_a_wall():
    layers = {"front": 30 * MM, "gap": 51 * MM}
    _m, clear, *_ = bar(layers, {}, 1000.0)
    for tiny in (1e-9, 1e-14):
        _m, r, *_ = bar(layers, {"gap": tiny * ZC}, 1000.0)
        error = np.abs(r.acoustic_pressure - clear.acoustic_pressure[r.node_origin]).max() / np.abs(clear.acoustic_pressure).max()
        print(f"G2 no plate, {tiny:g} rho c: {error:.1e}")
        assert error <= 1e-7
    _m, _r, wall, _ = bar({"front": 30 * MM}, {}, 1000.0)
    _m, r, front, behind = bar(layers, {"gap": 1e9 * ZC}, 1000.0)
    print(f"G2 wall {abs(front / wall - 1):.1e}, behind {abs(behind / front):.1e}")
    assert abs(front / wall - 1) <= 1e-7 and abs(behind) <= 1e-7 * abs(front)


def corner_patch(nx=5, ny=4, nz=4, quadratic=True):
    """A duct with a plate over 3/5 by half of its section, halfway along: both rims and their corner end in the gas, and a
    diagonal of the mesh crosses that corner."""
    return with_plates(box_mesh(A, B, 2 * L, nx, ny, nz), quadratic, patch=at(2, L, (0, 0.0, 0.6 * A), (1, B / 2, B)))


def closed_box():
    """A box of plates inside the gas, two cells wide, so that gas and nodes inside it touch nothing else."""
    inner = [(a, 25 * MM, 75 * MM) for a in range(3)]
    return with_plates(box_mesh(*(100 * MM,) * 3, 4, 4, 4), **{
        f"side {a}{i}": at(a, (25 + 50 * i) * MM, *(inner[b] for b in range(3) if b != a)) for a in range(3) for i in range(2)})


@pytest.mark.parametrize("tiny", [1e-9, 1e-14])
def test_g2_layers_in_the_gas_vanish(tiny):
    drive = dict(outward_normal_velocity={"z0": -V}, specific_acoustic_impedance={"z1": ZC})
    for name, mesh, copies in (("patch", corner_patch(), 4 * 3 * 2), ("closed box", closed_box(), 5 ** 3 - 3 ** 3)):
        clear, r = solve(mesh, None, **drive).acoustic_pressure, solve(mesh, dict.fromkeys(mesh.interior_faces, tiny * ZC), **drive)
        error = np.abs(r.acoustic_pressure - clear[r.node_origin]).max() / np.abs(clear).max()
        print(f"G2 {name}, {tiny:g} rho c: {error:.1e}")
        assert error <= 1e-7 and len(r.node_origin) == mesh.num_nodes + copies


# -- G4, G9 the (1, 1) mode of a duct --------------------------------------------------------------------------------

A, B, L = 100 * MM, 80 * MM, 50 * MM
OBLIQUE, OBLIQUE_DRIVE = 3500.0, {"plus": -V, "minus": V}


def oblique():
    """(kz, Z of the mode): the (1, 1) mode of the duct, a plane wave 51.7 degrees off the axis."""
    k = 2 * np.pi * OBLIQUE / AIR.c
    kz = np.sqrt(k * k - (np.pi / A) ** 2 - (np.pi / B) ** 2)
    return kz, ZC * k / kz


def duct(cells=(10, 8, 10)):
    """Two ducts 50 mm long with a plate between them; z0 in two tags, a checkerboard of four quadrants."""
    box = box_mesh(A, B, 2 * L, *cells)
    faces = box.tagged_faces["z0"]
    c = box.nodes[faces].mean(axis=1)
    odd = (c[:, 0] > A / 2) != (c[:, 1] > B / 2)
    box.tagged_faces = {**{k: v for k, v in box.tagged_faces.items() if k != "z0"}, "plus": faces[~odd], "minus": faces[odd]}
    return with_plates(box, plate=at(2, L))


def part(nodes, faces, pressure):
    """The (1, 1) part of a pressure over a section."""
    x, p, w = on_faces(nodes, faces, pressure)
    shape = np.cos(np.pi * x[..., 0] / A) * np.cos(np.pi * x[..., 1] / B)
    return np.sum(p * shape * w) / np.sum(shape ** 2 * w)


@pytest.fixture(scope="module")
def oblique_runs():
    mesh = duct()
    return mesh, {z: solve(mesh, {"plate": z}, OBLIQUE, outward_normal_velocity=OBLIQUE_DRIVE,
                           specific_acoustic_impedance={"z1": oblique()[1]}) for z in (SCREEN, 1000.0, -800j)}


def test_g4_oblique_incidence(oblique_runs):
    mesh, runs = oblique_runs
    kz, zm = oblique()
    for z, r in runs.items():
        x, p = places(mesh, r), r.acoustic_pressure
        one, two = r.interior_impedance_faces["plate"]
        drive = np.concatenate([outer_faces(mesh, r, tag) for tag in OBLIQUE_DRIVE])
        got = [part(x, f, p) for f in (drive, one, two, outer_faces(mesh, r, "z1"))]
        # behind the plate only a wave that leaves; before it, that wave and the plate are an impedance zm + z
        v0, turn, back = V * (4 / np.pi) ** 2, np.exp(1j * kz * L), z / (2 * zm + z)
        go = zm * v0 / (1 - back * turn ** 2)
        behind = go * turn * 2 * zm / (2 * zm + z)
        exact = [go * (1 + back * turn ** 2), go * turn * (1 + back), behind, behind * turn]
        errors = [abs(a / b - 1) for a, b in zip(got, exact)]
        # R and T from the pressures on both sides, with v that of the wave that leaves
        zeta, v = z / zm, got[2] / zm
        forth, returned = (got[1] + zm * v) / 2, (got[1] - zm * v) / 2
        errors += [abs(returned / forth - zeta / (2 + zeta)), abs(got[2] / forth - 2 / (2 + zeta))]
        lost = balance(mesh, r, OBLIQUE_DRIVE, {"z1": zm})
        print(f"G4 Z = {z}: drive, side 1, side 2, end, R, T", *(f"{e:.1e}" for e in errors), f"G3 {lost:.1e}")
        assert max(errors) <= 5e-3 and lost <= 1e-10


def turned(mesh, axis=(1.0, 2.0, 3.0), angle=0.7, seed=3):
    """(the mesh turned about ``axis``, its nodes and tetrahedra renumbered, the windings of its interior faces reversed at
    random; the rotation; the given number of each new tetrahedron)."""
    rng, linear = np.random.default_rng(seed), mesh.linear_mesh
    n = np.array(axis) / np.linalg.norm(axis)
    turn = np.eye(3) * np.cos(angle) + (1 - np.cos(angle)) * np.outer(n, n) - np.sin(angle) * np.cross(np.eye(3), n)
    number, order = rng.permutation(linear.num_nodes), rng.permutation(linear.num_tets)
    nodes = np.empty_like(linear.nodes)
    nodes[number] = linear.nodes @ turn.T
    flipped = {tag: np.where(rng.random(len(f))[:, None] < 0.5, f[:, [0, 2, 1]], f) for tag, f in linear.interior_faces.items()}
    out = Mesh3D(nodes, number[linear.tets][order], regions=linear.regions[order], region_names=linear.region_names,
                 tagged_faces={t: number[f] for t, f in linear.tagged_faces.items()},
                 interior_faces={t: number[f] for t, f in flipped.items()})
    return QuadraticMesh3D(out), turn, order


def test_g9_orientation_numbering_and_winding(oblique_runs):
    mesh, runs = oblique_runs
    other, turn, order = turned(mesh)
    assert np.allclose(turn @ turn.T, np.eye(3)) and np.linalg.det(turn) > 0
    r, base = (solve(other, {"plate": SCREEN}, OBLIQUE, outward_normal_velocity=OBLIQUE_DRIVE,
                     specific_acoustic_impedance={"z1": oblique()[1]}), runs[SCREEN])
    # every node of every tetrahedron, so both sides of the plate
    a, b = r.acoustic_pressure[r.cells], base.acoustic_pressure[base.cells[order]]
    error = np.abs(a - b).max() / np.abs(b).max()
    loss = abs(r.interior_impedance_dissipation["plate"] / base.interior_impedance_dissipation["plate"] - 1)
    print(f"G9 {error:.1e}, loss {loss:.1e}")
    assert error <= 1e-9 and loss <= 1e-9


# -- G10 a tilted plate ------------------------------------------------------------------------------------------

def test_g10_a_tilted_plate():
    """In slow flow the plate, tilted by 30 degrees, takes the flow through its true area, S / cos 30."""
    box = box_mesh(A, B, 2 * A, 5, 4, 10)
    x, _y, z = box.nodes.T
    nodes = box.nodes + np.outer(np.tan(np.pi / 6) * (x - A / 2) * (1 - np.abs(z - A) / A), [0, 0, 1])
    mesh = with_plates(box, nodes=nodes, plate=at(2, A))
    r = solve(mesh, {"plate": 400.0}, 1.0, outward_normal_velocity={"z0": -V}, specific_acoustic_impedance={"z1": ZC})
    front, end = mean(mesh, r, "z0") / V, mean(mesh, r, "z1") / V
    exact = 400 * np.cos(np.pi / 6) + ZC
    print(f"G10 {front.real:.6f}, off by {abs(front.real / exact - 1):.1e}, behind {abs(end.real / ZC - 1):.1e}")
    assert abs(front.real / exact - 1) <= 1e-4 and abs(end.real / ZC - 1) <= 1e-4
    assert balance(mesh, r, {"z0": -V}, {"z1": ZC}) <= 1e-10


# -- G11 the cut ---------------------------------------------------------------------------------------------------

def crossing(q=1, **ends):
    """A cube of 2 q cells a side with a plate on each middle plane; ``ends`` {tag: (axis, lowest, highest)} cut one short."""
    box = box_mesh(*(60 * MM,) * 3, *(2 * q,) * 3)
    return with_plates(box, **{f"plane {a}": at(a, 30 * MM, *ends.get("xyz"[a], ())) for a in range(3)})


def copies(result, size):
    """(size,) how many copies each given node has."""
    return np.bincount(result.node_origin, minlength=size)


@pytest.mark.parametrize("n, m", [(1, 1), (3, 2), (2, 3)])
def test_g11_a_patch_in_a_corner(n, m):
    """n x m cells of a plate: its nodes away from the rim twice, the rim once, also the midpoint between two rim vertices."""
    for quadratic, count in ((True, 4 * n * m), (False, n * m)):
        mesh = with_plates(box_mesh(4.0, 4.0, 2.0, 4, 4, 2), quadratic, patch=at(2, 1.0, (0, 0.0, n), (1, 4.0 - m, 4.0)))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PerforatedPlateWarning)              # linear elements do not jump in the corner
            r = solve(mesh, {"patch": ZC}, 20.0, prescribed_acoustic_pressure={"z0": 1.0})
        assert len(r.acoustic_pressure) == mesh.num_nodes + count
        assert np.array_equal(r.node_origin[:mesh.num_nodes], np.arange(mesh.num_nodes))
        x = mesh.nodes[np.flatnonzero(copies(r, mesh.num_nodes) == 2)]
        assert len(x) == count and np.all((x[:, 0] < n) & (x[:, 1] > 4 - m) & (x[:, 2] == 1))
        one, two = r.interior_impedance_faces["patch"]
        given = mesh.interior_faces["patch"]
        assert one.shape == two.shape == given.shape and np.array_equal(r.node_origin[one], given)
        assert np.array_equal(r.node_origin[two], given)                      # the same nodes in the same order
        # side 1 below, side 2 above, each made of faces of its own tetrahedra
        z = np.zeros(len(r.node_origin))
        z[r.cells] = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)[:, 2:]
        own = r.node_origin[two] != two
        split = one != two
        assert np.all(z[one[split]] < 1) and np.all(z[two[split]] > 1) and (own | (one != given))[split].all()
        assert np.array_equal(r.node_origin[r.cells], mesh.tets)


@pytest.mark.parametrize("q", [1, 2])
def test_g11_three_crossing_planes(q):
    """Eight cubes that share no node; three different Z, and the same renumbered."""
    mesh, layers = crossing(q), {"plane 0": 50 - 10j, "plane 1": 400.0, "plane 2": 20 - 300j}
    drive = dict(outward_normal_velocity={"x0": -V, "y1": 0.5j * V}, specific_acoustic_impedance={"z1": ZC})
    r = solve(mesh, layers, **drive)
    assert len(r.acoustic_pressure) == 8 * (2 * q + 1) ** 3
    count = copies(r, mesh.num_nodes)
    on = np.isclose(mesh.nodes, 30 * MM).sum(axis=1)
    assert np.array_equal(count, 2 ** on)                                       # 2 on a plane, 4 on a line, 8 at the point
    lost = balance(mesh, r, {"x0": -V, "y1": 0.5j * V}, {"z1": ZC})
    other, _turn, order = turned(mesh)
    again = solve(other, layers, **drive)
    a, b = again.acoustic_pressure[again.cells], r.acoustic_pressure[r.cells[order]]
    error = np.abs(a - b).max() / np.abs(b).max()
    print(f"G11 balance {lost:.1e}, renumbered {error:.1e}")
    assert lost <= 1e-10 and error <= 1e-9
    assert r.interior_impedance_dissipation == pytest.approx(again.interior_impedance_dissipation, rel=1e-9)


def test_g11_a_plate_that_ends_on_another():
    """Plane x = 30 mm over the lower half only: three copies along the line where it meets plane z, and on plane z above it two."""
    mesh = with_plates(box_mesh(*(60 * MM,) * 3, 4, 4, 4), across=at(2, 30 * MM), post=at(0, 30 * MM, (2, 0.0, 30 * MM)))
    r = solve(mesh, {"across": SCREEN, "post": 90.0}, outward_normal_velocity={"x0": -V})
    x = np.isclose(mesh.nodes, 30 * MM)
    below = mesh.nodes[:, 2] < 29 * MM
    assert np.array_equal(copies(r, mesh.num_nodes), np.where(x[:, 2] & x[:, 0], 3, np.where(x[:, 2] | x[:, 0] & below, 2, 1)))
    assert balance(mesh, r, {"x0": -V}) <= 1e-10


def test_the_other_boundaries_follow_the_cut():
    """A plate along a duct that meets its driven and its open end: a plane wave does not notice it but for the error of the
    mesh, whichever way the ends are given. A pressure on one side of the plate only is not held on the other."""
    box = box_mesh(120 * MM, 40 * MM, 40 * MM, 12, 4, 4)
    for quadratic in (True, False):
        mesh = with_plates(box, quadratic, along=at(1, 20 * MM))
        for ends in (dict(outward_normal_velocity={"x0": -V}, specific_acoustic_impedance={"x1": ZC}),
                     dict(prescribed_acoustic_pressure={"x0": 1.0}, specific_acoustic_impedance={"x1": ZC})):
            clear, r = solve(mesh, None, **ends), solve(mesh, {"along": 5e3}, **ends)
            error = np.abs(r.acoustic_pressure - clear.acoustic_pressure[r.node_origin]).max() / np.abs(clear.acoustic_pressure).max()
            print(f"plate along the duct, {error:.1e}")
            assert error <= (1e-3 if quadratic else 1e-2)
    faces = box.tagged_faces["x0"]
    low = box.nodes[faces][..., 1].mean(axis=1) < 20 * MM
    box.tagged_faces = {**{k: f for k, f in box.tagged_faces.items() if k != "x0"}, "low": faces[low], "high": faces[~low]}
    box.boundary = {k: np.unique(f) for k, f in box.tagged_faces.items()}
    mesh = with_plates(box, along=at(1, 20 * MM))
    r = solve(mesh, {"along": 5e3}, prescribed_acoustic_pressure={"low": 1.0}, outward_normal_velocity={"high": -V})
    p, (one, two) = r.acoustic_pressure, r.interior_impedance_faces["along"]
    start = np.isclose(places(mesh, r)[one][..., 0], 0)
    assert np.all(p[one[start]] == 1.0) and np.abs(p[two[start]] - 1.0).min() > 0.1
    both = solve(mesh, {"along": 5e3}, prescribed_acoustic_pressure={"low": 1.0, "high": 2.0})
    p = both.acoustic_pressure
    assert np.all(p[one[start]] == 1.0) and np.all(p[two[start]] == 2.0)


# -- G13 refusals and warnings, G14 without the key, G15 absorbers --------------------------------------------------

@pytest.fixture
def no_factorization(monkeypatch):
    def refused(*_args, **_kwargs):
        raise AssertionError("factorized before the refusal")
    monkeypatch.setattr(galerkin.acoustics3d, "splu", refused)


def regions(box, names, of):
    return Mesh3D(box.nodes, box.tets.copy(), regions=np.asarray(of(box.nodes[box.tets].mean(axis=1))).astype(int), region_names=names,
                  tagged_faces=box.tagged_faces)


def test_g13_refusals(no_factorization):
    box = regions(box_mesh(*(40 * MM,) * 3, 4, 4, 4), ["a", "b"], lambda c: c[:, 2] > 20 * MM)
    middle = at(2, 20 * MM)
    mesh = with_plates(box, plate=middle, again=at(2, 10 * MM), none=at(2, 11 * MM))
    drive = dict(outward_normal_velocity={"z0": -V})
    for z, words in ((0.0, "must be nonzero"), (0j, "must be nonzero"), (-1 + 2j, "nonnegative real part"), (np.nan, "must be finite"),
                     (complex(1, np.inf), "must be finite")):
        with pytest.raises(ValueError, match=r"interior_impedances\['plate'\].*" + words):
            solve(mesh, {"plate": z}, **drive)
    for layers in ({"plate": "200"}, {"plate": None}, {"plate": True}, "plate"):
        with pytest.raises(TypeError):
            solve(mesh, layers, **drive)
    with pytest.raises(ValueError, match="must map tags"):
        solve(mesh, [("plate", 1.0)], **drive)
    for tag, words in (("z1", "'z1' lies on the boundary, which takes specific_acoustic_impedance"), ("none", "'none' has no faces"),
                       ("nothing", r"unknown tag 'nothing'.*\['again', 'none', 'plate'\]")):
        with pytest.raises(ValueError, match=words):
            solve(mesh, {tag: 1.0}, **drive)
    for name in ("outward_normal_velocity", "prescribed_acoustic_pressure", "specific_acoustic_impedance"):
        with pytest.raises(ValueError, match=f"more than one condition.*{name}"):
            solve(mesh, {"plate": 1.0}, **{name: {"plate": 1.0}})
    with pytest.raises(ValueError, match='needs solver="direct"'):
        solve(mesh, {"plate": 1.0}, solver="gmres", **drive)
    # interfaces are stored unverified, so the solver looks at them itself
    linear = mesh.linear_mesh
    for faces, words in ((linear.tagged_faces["x0"], "do not lie between two tetrahedra"),
                         (np.vstack([linear.interior_faces["plate"]] * 2), "holds a face twice"), ([[0, 1, 9999]], "outside the mesh")):
        loose = Mesh3D(linear.nodes, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names,
                       interfaces={("a", "b"): faces}, interface_names={("a", "b"): "seam"})
        with pytest.raises(ValueError, match="'seam' .*" + words):
            solve(loose, {"seam": 1.0})
    seam = {("a", "b"): linear.interior_faces["plate"]}
    parts = dict(regions=linear.regions, region_names=linear.region_names, tagged_faces=linear.tagged_faces, interfaces=seam)
    twice = QuadraticMesh3D(Mesh3D(linear.nodes, linear.tets.copy(), **parts, interface_names={("a", "b"): "seam"},
                                   interior_faces={"plate": linear.interior_faces["plate"]}))
    with pytest.raises(ValueError, match="'seam' shares a face with 'plate'"):
        solve(twice, {"plate": 1.0, "seam": 1.0}, **drive)
    same_name = QuadraticMesh3D(Mesh3D(linear.nodes, linear.tets.copy(), **parts, interface_names={("a", "b"): "seam"},
                                       interior_faces={"seam": linear.interior_faces["again"]}))
    with pytest.raises(ValueError, match="mesh.interior_faces and in mesh.interface_names"):
        solve(same_name, {"seam": 1.0}, **drive)
    # a perforated plate's gas
    for change in (dict(mass_density={"a": 1.2, "b": 1.3}), dict(speed_of_sound={"a": 340.0, "b": 350.0})):
        with pytest.raises(ValueError, match="not the same all around the plate.*give the impedance as a number"):
            solve(mesh, {"plate": plate()}, **change, **drive)
    duct = NarrowDuct(cross_section="slit", gap=1 * MM, dynamic_viscosity=AIR.eta, thermal_conductivity=AIR.kappa,
                      specific_heat_capacity=AIR.cp, ambient_temperature=AIR.t0)
    with pytest.raises(ValueError, match="narrow region.*give the impedance as a number"):
        solve(mesh, {"plate": plate()}, narrow_regions={"b": duct}, **drive)


def test_g13_places_where_nothing_parts_the_gas(no_factorization):
    box = box_mesh(*(40 * MM,) * 3, 4, 4, 4)
    drive = dict(outward_normal_velocity={"z0": -V})
    cell = at(2, 20 * MM, (0, 10 * MM, 20 * MM), (1, 10 * MM, 20 * MM))
    triangle = lambda p: cell(p) & (p[..., 0].sum(axis=1) < 45 * MM)[:, None]           # one of the cell's two
    one, square = (lambda q: with_plates(box, q, part=triangle)), (lambda q: with_plates(box, q, part=cell))
    big = at(2, 30 * MM)
    both = lambda q: with_plates(box, q, part=lambda p: triangle(p) | big(p).all(axis=1)[:, None])    # beside a plate that does part it
    for mesh in (one(True), one(False), square(False), both(True), both(False)):
        with pytest.raises(ValueError, match="'part' has a part whose faces have every node on the rim.*finer mesh"):
            solve(mesh, {"part": 1.0}, **drive)
    with pytest.raises(AssertionError, match="factorized"):                             # the midpoint inside parts it
        solve(square(True), {"part": 1.0}, **drive)
    # two blocks of gas that share an edge only, each with a plate that ends on it
    keep = lambda c: (c[:, 0] < 20 * MM) == (c[:, 1] < 20 * MM)
    tets = box.tets[keep(box.nodes[box.tets].mean(axis=1))]
    bare = Mesh3D(box.nodes, tets)
    pinched = Mesh3D(box.nodes, tets, tagged_faces={"wall": bare.outward_boundary_faces()})
    with pytest.raises(ValueError, match=r"on 'part' the gas meets only at a point or an edge"):
        solve(with_plates(pinched, part=at(2, 20 * MM)), {"part": 1.0})


def test_g13_a_layer_and_the_pml(no_factorization):
    pml = PMLBox(lower_corner_position=(0, 0, 0), upper_corner_position=(40 * MM, 40 * MM, 30 * MM), pml_thickness={"z1": 10 * MM},
                 pml_absorption_rate={"z1": 1e5})
    box = box_mesh(*(40 * MM,) * 3, 4, 4, 4)
    drive = dict(outward_normal_velocity={"z0": -V}, pml=pml)
    for on in (at(2, 40 * MM - 10 * MM / 2), at(0, 20 * MM)):
        mesh = with_plates(box_mesh(*(40 * MM,) * 3, 4, 4, 8), part=on)
        with pytest.raises(ValueError, match="inside the PML layer"):
            solve(mesh, {"part": 1.0}, **drive)
    for z in (20 * MM, 30 * MM):                                                        # up to the layer's face
        with pytest.raises(AssertionError, match="factorized"):
            solve(with_plates(box, part=at(2, z)), {"part": 1.0}, **drive)


def test_g13_warnings():
    box = box_mesh(*(40 * MM,) * 3, 4, 4, 4)
    mesh, drive = with_plates(box, plate=at(2, 20 * MM)), dict(outward_normal_velocity={"z0": -V})

    def heard(mesh, layer, tag="plate"):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solve(mesh, {tag: layer}, **drive)
        assert all(issubclass(w.category, PerforatedPlateWarning) and w.filename == __file__ for w in caught)
        return [str(w.message) for w in caught]

    ends = dict(end_resistance_factor=4.0, end_mass_factor=None)
    assert heard(mesh, plate()) == [] and heard(mesh, SCREEN) == []
    apart, = heard(mesh, plate(hole_diameter=6 * MM, **ends))
    assert "interior_impedances['plate']: the holes are 0.0376 m apart" in apart
    thick, = heard(mesh, plate(plate_thickness=40 * MM, **ends))
    assert "times the wavelength" in thick and "Is plate_thickness in metres?" in thick
    # linear elements: the triangle in the free corner of a patch has every node on the rim, 1 of 18 or of 24
    for quadratic, n, m, count in ((False, 3, 3, 1), (False, 4, 3, 0), (True, 3, 3, 0)):
        mesh = with_plates(box_mesh(5.0, 5.0, 2.0, 5, 5, 2), quadratic, plate=at(2, 1.0, (0, 0.0, n), (1, 5.0 - m, 5.0)))
        said = heard(mesh, 100.0)
        assert len(mesh.interior_faces["plate"]) == 2 * n * m and len(said) == count
        assert all("6% of its area lies in triangles with every node on the rim" in s for s in said)


def test_g14_without_layers_nothing_changes():
    """None, an empty map and no argument give the same bytes, whatever else is asked for, also on a mesh with named faces."""
    air = AIR.at(frequency=700.0)
    mesh = layered_box({"air": 30 * MM, "foam": 30 * MM}, 10 * MM, 20 * MM, 2, quadratic=False)
    lined = with_plates(mesh, plate=at(0, 30 * MM))
    pml = PMLBox(lower_corner_position=(0, 0, 0), upper_corner_position=(40 * MM, 20 * MM, 20 * MM), pml_thickness={"x1": 20 * MM},
                 pml_absorption_rate={"x1": 1e5})
    duct = NarrowDuct(cross_section="slit", gap=1 * MM, dynamic_viscosity=air.eta, thermal_conductivity=air.kappa,
                      specific_heat_capacity=air.cp, ambient_temperature=air.t0)
    drive = dict(**GAS, frequency=700.0, outward_normal_velocity={"x0": -V})
    for m, more in ((mesh, {}), (QuadraticMesh3D(mesh), {}), (QuadraticMesh3D(mesh), dict(porous_regions={"foam": material()})),
                    (mesh, dict(narrow_regions={"foam": duct})), (QuadraticMesh3D(mesh), dict(pml=pml))):
        plain, *others = (solve_acoustic_pressure_3d(m, **drive, **more, **key) for key in
                          ({}, dict(interior_impedances=None), dict(interior_impedances={})))
        for r in others:
            assert r.acoustic_pressure.tobytes() == plain.acoustic_pressure.tobytes()
            assert r.porous_dissipation == plain.porous_dissipation
        assert plain.interior_impedance_dissipation == plain.interior_transfer_impedance == {}
        assert plain.interior_impedance_faces is plain.cells is plain.node_origin is None
    assert (solve_acoustic_pressure_3d(lined, **drive).acoustic_pressure.tobytes()
            == solve_acoustic_pressure_3d(QuadraticMesh3D(mesh), **drive).acoustic_pressure.tobytes())


OTHER = FOAM.with_(sigma=6000.0, viscous=120e-6)
BESIDE = {"behind": ({"front": 30 * MM, "foam": 24 * MM, "gap": 27 * MM}, "foam", {"foam": FOAM}),
          "in front": ({"front": 30 * MM, "foam": 24 * MM, "gap": 27 * MM}, "gap", {"foam": FOAM}),
          "both sides": ({"front": 30 * MM, "foam": 24 * MM, "other": 27 * MM}, "other", {"foam": FOAM, "other": OTHER})}


@pytest.mark.parametrize("contact", [True, False])
@pytest.mark.parametrize("name", BESIDE)
def test_g15_an_absorber_that_touches_the_plate(name, contact):
    layers, tag, foams = BESIDE[name]
    for frequency in (500.0, 2000.0):
        air, made = AIR.at(frequency=frequency), {n: material(f) for n, f in foams.items()}
        _m, r, *got = bar(layers, {tag: plate(porous_contact=contact)}, frequency, porous_regions=made)
        flat = layered_mesh(layers, 3 * MM, 6 * MM, 2)
        level = sum(d for n, d in list(layers.items())[:list(layers).index(tag)])
        row = np.flatnonzero(np.isclose(flat.nodes[:, 1], level, atol=1e-9))
        row = row[np.argsort(flat.nodes[row, 0])]
        flat = Mesh(flat.nodes, flat.triangles, {}, {**flat.boundary_edges, "plate": np.stack([row[:-1], row[1:]], axis=1)}, flat.regions,
                    flat.region_names)
        z = solve_boundary_layer_acoustics(
            flat, **air.arguments(True), outward_normal_velocity={"bottom": -V}, porous_regions=made,
            slip_walls=[t for t in flat.boundary_edges if t not in ("bottom", "plate")],
            interior_impedances={"plate": plate(porous_contact=contact)}).interior_transfer_impedance["plate"]
        off = abs(r.interior_transfer_impedance[tag] / z - 1)
        print(f"G15 against the 2D solver {off:.1e}")
        assert off <= 1e-12
        alone = plate().transfer_impedance(frequency=frequency, mass_density=AIR.rho)
        assert bool(z == alone) != contact
        check_stack(got, stack(layers, {tag: z}, {n: f.fluid(air) for n, f in foams.items()}, frequency), f"{name}, contact {contact}")


def test_g15_porous_contact_is_asked_for(no_factorization):
    layers, foams = {"front": 30 * MM, "foam": 24 * MM, "gap": 27 * MM}, {"foam": material()}
    for tag in ("foam", "gap"):
        with pytest.raises(ValueError, match=rf"\['{tag}'\]: the plate lies on a porous region.*porous_contact=True"):
            bar(layers, {tag: plate()}, 1000.0, porous_regions=foams)
    spaced = {"front": 30 * MM, "gap": 3 * MM, "foam": 24 * MM}
    for where, more in ((spaced, dict(porous_regions=foams)), (layers, {})):
        with pytest.raises(ValueError, match="no porous region lies beside"):
            bar(where, {"gap": plate(porous_contact=True)}, 1000.0, **more)
    box = regions(box_mesh(*(40 * MM,) * 3, 4, 4, 4), ["front", "foam", "gap"], lambda c: (c[:, 2] > 20 * MM) * (1 + (c[:, 0] > 20 * MM)))
    with pytest.raises(ValueError, match="change along it"):
        solve(with_plates(box, plate=at(2, 20 * MM)), {"plate": plate(porous_contact=True)}, porous_regions=foams)


def test_a_sheet_on_an_absorber_whose_frame_does_not_move():
    """-Im Z over 10 Re Z is a mass: on either face of the foam, not beyond a gap, and not where friction has a tenth of it."""
    layers, foams = {"front": 12 * MM, "gap": 3 * MM, "foam": 12 * MM, "back": 12 * MM}, {"foam": material()}
    for tag, z, told in (("foam", 10 - 100.1j, True), ("back", -300j, True), ("foam", 10 - 99.9j, False), ("gap", -300j, False), ("foam", 300j, False)):
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            bar(layers, {tag: z}, 1000.0, porous_regions=foams)
        assert [str(w.message).startswith(f"interior_impedances['{tag}']: it is a mass on the porous region 'foam'") for w in seen] == [True] * told


@pytest.mark.parametrize("page", ["docs/packages/galerkin/perforated_plates.md",
                                  "docs/locales/ko/pages/packages/galerkin/perforated_plates.md"])
def test_the_documented_example_runs(page, capsys):
    """The page's three-dimensional example, against the transfer matrices of a screen 50 mm before a wall."""
    text = (Path(__file__).resolve().parents[2] / page).read_text(encoding="utf-8")
    code, = (block for block in re.findall(r"```python\n(.*?)```", text, re.S) if "acoustics3d" in block)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(code, {})
    jump, loss = (float(x) for x in re.findall(r"\d+\.\d+", capsys.readouterr().out))
    end = stack({"front": 30 * MM, "gap": 50 * MM}, {"gap": 400.0}, {}, 800.0)[1]
    v = V * abs(end * np.sin(2 * np.pi * 800.0 / AIR.c * 50 * MM) / ZC)
    assert jump == pytest.approx(400 * v, abs=6e-4) and loss == pytest.approx(0.5 * 400 * v ** 2 * 1e6, abs=0.06)
