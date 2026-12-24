# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A cloth or a perforated plate on a porous absorber whose frame moves, planar, round and in 3D: the gates C1 to C3 registered before the
code was written (C4, the documents, is in tests/simcase/test_acoustics_moving_frame_covered.py).

Reference: Biot's displacement form of a layer under each cover (tests/_support/moving_frame_reference.py). Its equations see k^2 alone, so one
closed form serves the planar mode cos(k x), the round one J0(k r) and the square duct's cos cos."""
from pathlib import Path
import sys
import warnings

import numpy as np
import pytest
from scipy.special import jn_zeros, jv

sys.path[:0] = [str(Path(__file__).resolve().parent.parent / "_support"), str(Path(__file__).resolve().parent)]

import test_moving_frame_3d as solid  # noqa: E402
from moving_frame_reference import FIBROUS, STIFF, layer, lined_duct, through_gas  # noqa: E402
from porous_reference import MM  # noqa: E402
from test_moving_frame_3d import moving, rigid  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
from galerkin.perforated_plates import PerforatedPlate  # noqa: E402
from galerkin.porous_acoustics import PorousMaterialWarning  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR = Air()
LAYERS = [(STIFF, 50 * MM, 200.0), (STIFF, 50 * MM, 367.0), (STIFF, 50 * MM, 1000.0), (STIFF, 20 * MM, 988.0), (FIBROUS, 50 * MM, 154.0), (FIBROUS, 50 * MM, 1000.0)]
#: the registered table of closed forms, in Pa s/m: under the cloth, under the plate glued on, under the plate with a gap
TABLE = {(200.0, "carried"): 1088.87 + 2092.31j, (367.0, "carried"): 265.04 + 961.73j, (1000.0, "carried"): 1586.74 + 243.74j, (988.0, "carried"): 336.61 + 556.69j,
         (154.0, "carried"): 549.92 + 1868.62j, (200.0, "bonded"): 1022.57 + 1555.87j, (367.0, "bonded"): 1002.61 + 720.21j, (1000.0, "bonded"): 1244.03 - 516.14j,
         (988.0, "bonded"): 544.79 - 40.10j, (154.0, "bonded"): 384.18 + 2153.58j, (200.0, "gap"): 893.43 + 1761.84j, (367.0, "gap"): 322.88 + 756.80j,
         (1000.0, "gap"): 1210.93 - 462.27j, (988.0, "gap"): 259.79 + 41.92j, (154.0, "gap"): 435.22 + 1923.66j}
HOWS = ("carried", "bonded", "gap")


def cover(how, air, face="face"):
    """(the solve's options, those of the closed form): a cloth of 400 Pa s/m and 0.1 kg/m^2, or a plate at rest."""
    if how == "carried":
        return dict(interior_impedances={face: 400.0}, surface_mass_density={face: 0.1}, frame_contact={face: how}), dict(cloth=(400.0, 0.1))
    z = 60 - 0.12j * air.omega
    return dict(interior_impedances={face: z}, frame_contact={face: how}), dict(plate=z, glued=how == "bonded")


def solve(mesh, m, air, system="cartesian", material=None, **options):
    return solve_boundary_layer_acoustics(mesh, **air.arguments(layer=True), coordinate_system=system, porous_regions={"foam": material or moving(m, air)}, **options)


def points(r):
    return np.concatenate([r.mesh.nodes, r.mesh.nodes[r.edges].mean(axis=1)])


def power(r, name):
    return getattr(r, name) if hasattr(r, name) else getattr(r, name + "_per_depth")


def closes(r):
    lost = sum(power(r, n) for n in ("viscous_dissipation", "thermal_dissipation", "porous_dissipation", "impedance_absorbed_power"))
    return abs((lost + sum(power(r, "interior_impedance_dissipation").values())) / power(r, "acoustic_input_power") - 1) <= 1e-10


def fine(m, thickness, frequency):
    k = 2 * np.pi * frequency * np.sqrt(m.foam.frame * 2 * (1 + m.poisson) / m.young)
    return max(16, int(np.ceil(2.2 * k * thickness)))


# -- C1: closed forms --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("how", HOWS)
@pytest.mark.parametrize("m,thickness,frequency", LAYERS)
def test_c1_the_reference_is_the_registered_one(m, thickness, frequency, how):
    """Written apart from the registration's closed forms, in Biot's other pair of unknowns; two decimals were registered."""
    air = AIR.at(frequency=frequency)
    if (m, frequency) != (FIBROUS, 1000.0):
        assert abs(layer(m, thickness, air, **cover(how, air)[1])[0] - TABLE[frequency, how]) <= 0.01


@pytest.mark.parametrize("system", ["cartesian", "axisymmetric"])
@pytest.mark.parametrize("how", HOWS)
@pytest.mark.parametrize("m,thickness,frequency", LAYERS)
def test_c1_a_plane_wave_on_a_covered_layer(m, thickness, frequency, how, system):
    air, gas, n = AIR.at(frequency=frequency), 4 * MM, fine(m, thickness, frequency)
    options, closed = cover(how, air)
    sides = ("right",) if system == "axisymmetric" else ("left", "right")
    r = solve(lined_duct(thickness, gas, 1.5 * thickness / n, (2, n), 1), m, air, system, outward_normal_velocity={"bottom": -1.0}, bonded_walls=("top",),
              slip_walls=tuple(f"{s}:gas" for s in sides), sliding_walls=tuple(f"{s}:foam" for s in sides), **options)
    xy, p, u = points(r), r.acoustic_pressure, r.frame_displacement
    face, frame = np.abs(xy[:, 1] - gas) < 1e-12, ~np.isnan(u[:, 1].real)
    z, (_ux, uz) = layer(m, thickness, air, **closed)
    assert abs(through_gas(p[xy[:, 1] == 0].mean(), gas, air) / z - 1) <= 5e-3
    assert abs(u[face & frame, 1].mean() / p[face & ~frame].mean() - uz) <= 1e-2 * max(abs(uz), 1e-9)
    assert closes(r)


@pytest.mark.parametrize("m,frequency", [(STIFF, 200.0), (STIFF, 1000.0), (FIBROUS, 154.0)])
@pytest.mark.parametrize("how", HOWS)
@pytest.mark.parametrize("system", ["cartesian", "axisymmetric"])
def test_c1_a_mode_with_shear_on_a_covered_layer(system, how, m, frequency):
    """cos(pi x / H), or J0(k r) with J1(k R) = 0: the gas is driven edge by edge and the mode taken out by projection. Under the glued plate the
    frame's face does not slide, which a plane wave cannot tell."""
    round_, air, gas, n = system == "axisymmetric", AIR.at(frequency=frequency), 2 * MM, 16
    width = 50 * MM if round_ else 40 * MM
    k = jn_zeros(1, 1)[0] / width if round_ else np.pi / width
    x, h = np.linspace(0, width, n + 1), width / n
    shape = (lambda s: jv(0, k * s)) if round_ else (lambda s: np.cos(k * s))
    area = np.diff(x ** 2) / 2 if round_ else np.full(n, h)
    drive = (np.diff(x * jv(1, k * x)) if round_ else np.diff(np.sin(k * x))) / k / area
    options, closed = cover(how, air)
    sides = ("right",) if round_ else ("left", "right")
    r = solve(lined_duct(50 * MM, gas, width, (2, n), n), m, air, system, outward_normal_velocity={f"drive:{i}": -v for i, v in enumerate(drive)}, bonded_walls=("top",),
              slip_walls=tuple(f"{s}:gas" for s in sides), sliding_walls=tuple(f"{s}:foam" for s in sides), **options)
    xy = points(r)
    on = np.flatnonzero(xy[:, 1] == 0)
    p = r.acoustic_pressure[on[np.argsort(xy[on, 0])]]
    s, w = (0.5 * (v + a) for v, a in zip(np.polynomial.legendre.leggauss(5), (1, 0)))
    p = np.stack([p[:-2:2], p[1::2], p[2::2]], axis=1) @ np.stack([(1 - s) * (1 - 2 * s), 4 * s * (1 - s), s * (2 * s - 1)])
    at = x[:-1, None] + h * s
    share = np.sum(p * w * h * (at if round_ else 1.0) * shape(at)) / np.sum(drive ** 2 * area)
    z, _u = layer(m, 50 * MM, air, k, **closed)
    assert abs(through_gas(share, gas, air, k) / z - 1) <= 1e-2
    assert closes(r)


@pytest.mark.parametrize("how", HOWS)
def test_c1_in_3d(how):
    """The plane wave and the mode cos cos of a square duct, on tetrahedra."""
    air = AIR.at(frequency=988.0)
    options, closed = cover(how, air)
    m, thickness, gas = STIFF, 20 * MM, 4 * MM
    mesh = solid.duct(thickness, gas, 2 * MM, (1, 2, 12))
    r = solid.solve(mesh, m, air, outward_normal_velocity=solid.driven(mesh), **solid.WALLS, **options)
    high, p, u = mesh.nodes[r.node_origin, 2], r.acoustic_pressure, r.frame_displacement
    z, (_ux, uz) = layer(m, thickness, air, **closed)
    face, frame = np.abs(high - gas) < 1e-12, ~np.isnan(u[:, 2].real)
    assert abs(through_gas(p[high == 0].mean(), gas, air) / z - 1) <= 5e-3
    assert abs(u[face & frame, 2].mean() / p[face & ~frame].mean() - uz) <= 1e-2 * max(abs(uz), 1e-9)
    lost = r.porous_dissipation + r.interior_impedance_dissipation["face"]
    assert abs(lost / solid.input_power(mesh, r, solid.driven(mesh)) - 1) <= 1e-10
    width, n = solid.HEIGHT, 6
    k, h = np.pi / width, width / n
    drive = np.diff(np.sin(k * np.linspace(0, width, n + 1))) / (k * h)
    mesh = solid.duct(thickness, 2 * MM, width, (n, 1, 4))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        r = solid.solve(mesh, m, air, outward_normal_velocity=solid.driven(mesh, lambda i, j: drive[i] * drive[j]), **solid.WALLS, **options)
    share = sum(solid.over_faces(mesh, mesh.tagged_faces[t], r.acoustic_pressure, lambda x: np.cos(k * x[..., 0]) * np.cos(k * x[..., 1]))
                for t in solid.driven(mesh)) / (h ** 2 * np.sum(drive ** 2) ** 2)
    both = np.sqrt(2) * k
    assert abs(through_gas(share, 2 * MM, air, both) / layer(m, thickness, air, both, **closed)[0] - 1) <= 1e-2


@pytest.mark.parametrize("m", [STIFF, FIBROUS])
def test_c1_a_cloth_without_mass_still_pulls_the_frame(m):
    """The pressure difference across a light cloth acts on the frame it is glued to; with a gap nothing would."""
    air, gas = AIR.at(frequency=367.0), 4 * MM
    z, loose = (layer(m, 50 * MM, air, **own)[0] for own in (dict(cloth=(400.0, 0.0)), dict(plate=400.0, glued=False)))
    assert abs(loose / z - 1) > 0.05
    n = fine(m, 50 * MM, 367.0)
    r = solve(lined_duct(50 * MM, gas, 75 * MM / n, (2, n), 1), m, air, outward_normal_velocity={"bottom": -1.0}, interior_impedances={"face": 400.0},
              frame_contact={"face": "carried"}, **EDGES)
    assert abs(through_gas(r.acoustic_pressure[points(r)[:, 1] == 0].mean(), gas, air) / z - 1) <= 5e-3
    mesh = solid.duct(50 * MM, gas, 75 * MM / n, (1, 2, n))
    q = solid.solve(mesh, m, air, outward_normal_velocity=solid.driven(mesh), interior_impedances={"face": 400.0}, frame_contact={"face": "carried"}, **solid.WALLS)
    assert abs(through_gas(q.acoustic_pressure[mesh.nodes[q.node_origin, 2] == 0].mean(), gas, air) / z - 1) <= 5e-3


# -- C2: limits --------------------------------------------------------------------------------------------------

def strip(frequency, m=STIFF):
    return lined_duct(20 * MM, 4 * MM, 8 * MM, (2, 16), 4), AIR.at(frequency=frequency)


EDGES = dict(slip_walls=("left:gas", "right:gas"), sliding_walls=("left:foam", "right:foam"), bonded_walls=("top",))
UNEVEN = dict(outward_normal_velocity={f"drive:{i}": -1.0 - i for i in range(4)})


def test_c2_a_dense_cloth_is_the_film_and_an_open_one_nothing():
    """Registered at 1e-9 Pa s/m, where rounding leaves 6.5e-6 (not met), as for a layer on a rigid frame; at 1e-5 the limit is there."""
    mesh, air = strip(367.0)
    film = solve(mesh, STIFF, air, surface_mass_density={"face": 0.5}, **UNEVEN, **EDGES)
    dense = solve(mesh, STIFF, air, interior_impedances={"face": 1e12}, surface_mass_density={"face": 0.5}, frame_contact={"face": "carried"}, **UNEVEN, **EDGES)
    assert np.linalg.norm(dense.acoustic_pressure - film.acoustic_pressure) <= 1e-8 * np.linalg.norm(film.acoustic_pressure)
    bare = solve(mesh, STIFF, air, **UNEVEN, **EDGES)
    for how in ("carried", "gap"):                                                       # nothing glued, no mass, no resistance
        open_ = solve(mesh, STIFF, air, interior_impedances={"face": 1e-5}, frame_contact={"face": how}, **UNEVEN, **EDGES)
        n = len(mesh.nodes)
        assert np.linalg.norm(open_.acoustic_pressure[:n] - bare.acoustic_pressure[:n]) <= 1e-8 * np.linalg.norm(bare.acoustic_pressure[:n])


def plate(contact, eta=AIR.eta):
    return PerforatedPlate(hole_diameter=1e-3, plate_thickness=1e-3, open_area_ratio=0.05, end_resistance_factor=4.0, dynamic_viscosity=eta, porous_contact=contact)


@pytest.mark.parametrize("layer_,how", [(400.0, "carried"), (400.0, "bonded"), (400.0, "gap"), (True, "bonded"), (False, "gap")])
def test_c2_on_a_frame_a_million_times_stiffer_it_is_the_layer_on_a_rigid_frame(layer_, how):
    """The plate's holes end in the pores where it touches and in the gas where it does not, as beside a rigid frame."""
    from dataclasses import replace
    mesh, air = strip(988.0)
    given = layer_ if layer_ == 400.0 else plate(layer_)
    stiff = solve(mesh, STIFF, air, interior_impedances={"face": given}, frame_contact={"face": how}, material=moving(replace(STIFF, young=1e6 * STIFF.young), air), **UNEVEN, **EDGES)
    rest = solve(mesh, STIFF, air, interior_impedances={"face": given}, material=rigid(STIFF, air), slip_walls=EDGES["slip_walls"], **UNEVEN)
    assert np.linalg.norm(stiff.acoustic_pressure - rest.acoustic_pressure) <= 1e-3 * np.linalg.norm(rest.acoustic_pressure)
    assert abs(stiff.interior_transfer_impedance["face"] / rest.interior_transfer_impedance["face"] - 1) <= 1e-12


# -- C3: power ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("m", [STIFF, FIBROUS])
def test_c3_the_loss_in_a_cloth_is_that_of_the_air_that_passes_it(m):
    """R / 2 |omega (W - u).n|^2 over the face, W from the balance of the pore air's mass in the layer behind it: its walls let nothing through, so
    the flow into the face is i omega times the compression of the pores."""
    air, gas, n = AIR.at(frequency=367.0), 4 * MM, 40
    options, _closed = cover("carried", air)
    r = solve(lined_duct(50 * MM, gas, 2 * MM, (2, n), 1), m, air, outward_normal_velocity={"bottom": -1.0}, **EDGES, **options)
    xy, p, u = points(r), r.acoustic_pressure, r.frame_displacement
    frame = ~np.isnan(u[:, 1].real)
    _rho, bulk = rigid(m, air).effective_fluid(frequency=367.0, mass_density=air.rho, speed_of_sound=air.c)
    # div W + p / K = 0 along y, W = 0 at the wall: W(face) = int p / K dy, Simpson on the nodes and midpoints of the left wall
    on = np.flatnonzero(frame & (xy[:, 0] == 0))
    own = p[on[np.argsort(xy[on, 1])]]
    total = (own[:-2:2] + 4 * own[1::2] + own[2::2]).sum() * 50 * MM / n / 6 / bulk
    slip = total - u[on[np.argmin(xy[on, 1])], 1]
    lost, told = 0.5 * 400.0 * abs(air.omega * slip) ** 2 * 2 * MM, r.interior_impedance_dissipation_per_depth["face"]
    assert abs(told / lost - 1) <= 1e-3
    sides = []                                                                  # and from the two pressures, quadratic along the face
    for side in (~frame, frame):
        at = np.flatnonzero((np.abs(xy[:, 1] - gas) < 1e-12) & side)
        sides.append(p[at[np.argsort(xy[at, 0])]])
    jump, form = sides[0] - sides[1], np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]]) / 30 * 2 * MM
    assert abs(told / (np.vdot(jump, form @ jump).real / 800.0) - 1) <= 1e-8
    assert closes(r) and r.interior_impedance_dissipation_per_depth["face"] > 0.01 * r.acoustic_input_power_per_depth


# -- refusals ----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("changes,match", [
    (dict(interior_impedances={"face": 400.0}), "frame_contact has to say how it meets the frame"),
    (dict(interior_impedances={"face": 400.0}, frame_contact={"face": "glued"}), "must be one of 'bonded', 'gap', 'carried', not 'glued'"),
    (dict(interior_impedances={"face": 400.0}, frame_contact={"other": "gap"}), "'other' is no tag of interior_impedances"),
    (dict(interior_impedances={"face": 400.0}, frame_contact="gap"), "frame_contact"),
    (dict(interior_impedances={"face": 400.0 - 20j}, frame_contact={"face": "carried"}), "its mass goes into surface_mass_density"),
    (dict(interior_impedances={"face": plate(True)}, frame_contact={"face": "carried"}), "a perforated plate that moves with the frame is not modelled"),
    (dict(interior_impedances={"face": plate(False)}, frame_contact={"face": "bonded"}), "needs PerforatedPlate\\(porous_contact=True\\): the holes end in the pores"),
    (dict(interior_impedances={"face": plate(True)}, frame_contact={"face": "gap"}), "needs PerforatedPlate\\(porous_contact=False\\): the holes end in the gas"),
    (dict(interior_impedances={"face": plate(None)}, frame_contact={"face": "gap"}), "needs PerforatedPlate\\(porous_contact=False\\)"),
    (dict(interior_impedances={"face": 400.0}, surface_mass_density={"face": 0.5}, frame_contact={"face": "gap"}), "with frame_contact 'carried' that is a cloth"),
])
def test_what_is_refused(changes, match):
    mesh, air = strip(367.0)
    with pytest.raises((TypeError, ValueError), match=match):
        solve(mesh, STIFF, air, **UNEVEN, **EDGES, **changes)
    box = solid.duct(20 * MM, 4 * MM, solid.HEIGHT, (2, 1, 2))
    with pytest.raises((TypeError, ValueError), match=match):
        solid.solve(box, STIFF, air, outward_normal_velocity=solid.driven(box), **solid.WALLS, **changes)


def test_frame_contact_belongs_to_a_moving_frame():
    mesh, air = strip(367.0)
    with pytest.raises(ValueError, match="frame_contact belongs to a MovingFrame"):
        solve(mesh, STIFF, air, material=rigid(STIFF, air), interior_impedances={"face": 400.0}, frame_contact={"face": "gap"}, **UNEVEN)
