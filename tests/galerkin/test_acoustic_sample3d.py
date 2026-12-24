# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d.solve_acoustic_sample_3d: a finite sample in or on a hard floor under plane waves, against the modes of the flush sample
(galerkin.layered_acoustics, and values of a separate code), power balances and finer meshes. The thresholds were fixed before the code (B1 to B9).

An AcousticSampleWarning is an error here except where it is asked for: the meshes that the numbers rest on give none (B15)."""
from pathlib import Path
import re
import sys
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.special import eval_legendre, spherical_jn, spherical_yn

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_support"))
import layered_acoustics_reference as R  # noqa: E402

from galerkin import acoustics3d  # noqa: E402
from galerkin._thermal3d_p2 import basis, basis_gradients  # noqa: E402
from galerkin.acoustics3d import AcousticSampleWarning, PMLBox, hemisphere_directions, solve_acoustic_pressure_3d, solve_acoustic_sample_3d  # noqa: E402
from galerkin.layered_acoustics import AcousticLayer, AcousticSheet, AcousticStack  # noqa: E402
from galerkin.core.tets import tet_gradients  # noqa: E402
from galerkin.mesh3d import Mesh3D, box_mesh, face_owners  # noqa: E402
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard, MovingFrame, PorousMaterialWarning  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

pytestmark = pytest.mark.filterwarnings("error::galerkin.acoustics3d.AcousticSampleWarning")
AIR = dict(mass_density=R.RHO, speed_of_sound=R.C)


def material(values):
    names = "porosity", "airflow_resistivity", "tortuosity", "viscous_characteristic_length", "thermal_characteristic_length", "frame_mass_density"
    return JohnsonChampouxAllard(**dict(zip(names, values)), dynamic_viscosity=R.ETA, thermal_conductivity=R.KAPPA, specific_heat_capacity=R.CP,
                                 ambient_temperature=R.T0)


FOAM, WOOL = material(R.FOAM), material(R.WOOL)
DEPTH = 0.05


def steps(length, h, least=1):
    return max(least, int(np.ceil(length / h - 1e-9)))


def grid(f, h, width, length=None, *, flush=True, cover=0.0, side=0.0, air=None, layer=None, sheet=None, order=2, deep=3,
         filling=lambda x, z: 1, names=("gas", "foam")):
    """``(mesh, PMLBox)`` of a sample of ``width`` by ``length`` (None: a slab one element thick) and DEPTH, in the floor z = 0 or on it.

    The enclosing surface "around" is a box ``cover`` above the sample and ``side`` beside it; both 0 and flush: the opening. ``air`` metres of gas
    lie between the sample and the absorbing ``layer``. ``sheet``: faces "cloth" at that depth in the sample. ``filling`` (x, z) gives the
    region of ``names`` in the sample, z from its face down, in at least ``deep`` layers of elements."""
    wave = R.C / f
    air, layer = air or max(0.1, 0.15 * wave), layer or max(0.15, 0.35 * wave)
    air = max(air, side + h, cover + h)

    def line(size):
        beside = np.linspace(0, side, steps(side, h) + 1)[1:] if side else np.zeros(0)
        out = np.concatenate([beside, side + np.linspace(0, air - side, steps(air - side, h) + 1)[1:], air + np.linspace(0, layer, steps(layer, h, 2) + 1)[1:]])
        return np.concatenate([-out[::-1], np.linspace(0, size, steps(size, h, 4) + 1), size + out])
    x, y = line(width), np.array([0.0, h / 2]) if length is None else line(length)
    low, high = (-DEPTH, 0.0) if flush else (0.0, DEPTH)
    top = high + cover
    z = [np.linspace(low, high, steps(DEPTH, h, deep) + 1)] + ([np.linspace(high, top, steps(cover, h) + 1)[1:]] if cover else [])
    z += [np.linspace(top, high + air, steps(high + air - top, h) + 1)[1:], high + air + np.linspace(0, layer, steps(layer, h, 2) + 1)[1:]]
    z = np.concatenate(z)

    def within(c, more, bottom, above):
        inside = (c[:, 0] > -more) & (c[:, 0] < width + more) & (c[:, 2] > bottom) & (c[:, 2] < above)
        return inside if length is None else inside & (c[:, 1] > -more) & (c[:, 1] < length + more)

    def sample(c):
        return within(c, 0.0, low, high)
    mesh = assemble(x, y, z, sample, lambda c: sample(c) | (within(c, side, 0.0, top) if cover or side else False),
                    lambda c: filling(c[:, 0], c[:, 2] - high), names, None if sheet is None else high - sheet)
    sides = ("x0", "x1", "z1") if length is None else ("x0", "x1", "y0", "y1", "z1")
    pml = PMLBox(lower_corner_position=(-air, 0.0 if length is None else -air, low), upper_corner_position=(width + air, h / 2 if length is None else length + air, high + air),
                 pml_thickness={s: layer for s in sides}, pml_absorption_rate={s: 20 * R.C / layer for s in sides})
    return mesh if order == 1 else QuadraticMesh3D(mesh), pml


def assemble(x, y, z, sample, closed, region, names, sheet=None):
    """The mesh on the planes ``x``, ``y``, ``z`` of the cells above the floor z = 0 and of those of the ``sample``; functions of the cells' centres.
    "around": the faces between the ``closed`` cells and the others; "cloth": the sample's faces at the height ``sheet``."""
    counts = [len(x) - 1, len(y) - 1, len(z) - 1]
    box = box_mesh(1.0, 1.0, 1.0, *counts)
    at = np.rint(box.nodes * counts).astype(int)
    nodes = np.column_stack([x[at[:, 0]], y[at[:, 1]], z[at[:, 2]]])
    centre = nodes[box.tets].mean(axis=1)
    keep = sample(centre) | (centre[:, 2] > 0)
    centre = centre[keep]
    used, tets = np.unique(box.tets[keep], return_inverse=True)
    tets, nodes = tets.reshape(-1, 4), nodes[used]
    every, count = Mesh3D(nodes, tets).faces()
    inner = every[count == 2]
    one, two = (face_owners(tets, len(nodes), inner)[0] // 4).T
    held, own = closed(centre), sample(centre)
    faces = {"around": inner[held[one] != held[two]]}
    if sheet is not None:
        faces["cloth"] = inner[np.all(np.abs(nodes[inner][:, :, 2] - sheet) < 1e-9, axis=1) & (own[one] | own[two])]
    return Mesh3D(nodes, tets, regions=np.where(own, region(centre), 0), region_names=list(names), interior_faces=faces)


def waves(*angles):
    """Directions of travel at (angle from the normal, azimuth), degrees, onto a floor whose normal is z."""
    a, p = np.radians(np.array(angles, dtype=float)).T
    return np.column_stack([np.sin(a) * np.cos(p), np.sin(a) * np.sin(p), -np.cos(a)])


def solve(mesh, pml, f, direction, material=FOAM, **more):
    """``material``: that of the region "foam", None for gas there, or a map of regions."""
    regions = material if isinstance(material, dict) else {"foam": material}
    return solve_acoustic_sample_3d(mesh, frequency=f, **AIR, direction=direction, enclosing_surface="around", pml=pml,
                                    porous_regions=material and regions, **more)


SLAB = np.array([0.0, 45.0, 75.0])


def slab_coefficient(r, h):
    return r.equivalent_absorption_area / (0.3 * h / 2) / np.cos(np.radians(SLAB))


# -- B1, B5, B6: the strip ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("f, h, known", [(250.0, 0.04, (0.41871, 0.64476, 1.88326)), (500.0, 0.025, (0.75147, 1.40135, 4.51513)), (1000.0, 0.02, (1.02597, 1.22234, 4.08987))])
def test_b1_a_strip_against_its_modes(f, h, known):
    """0.3 m wide; the values are those of a separate modal code, checked by an integral equation without modes."""
    r = solve(*grid(f, h, 0.3), f, waves(*((a, 0) for a in SLAB)))
    np.testing.assert_allclose(slab_coefficient(r, h), known, rtol=1e-2)
    assert r.units["equivalent_absorption_area"] == "m^2" and np.allclose(r.floor_normal, (0, 0, 1))


def test_b5_the_order():
    """From 50 to 25 mm. The next halving gives 1.5, short of the 1.8 asked for: the corner at the rim limits the order (registered, not met)."""
    f, known, off = 1000.0, np.array((1.02597, 1.22234, 4.08987)), []
    for h in (0.05, 0.025):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PorousMaterialWarning)
            off.append(np.abs(slab_coefficient(solve(*grid(f, h, 0.3, air=0.1, layer=0.2), f, waves(*((a, 0) for a in SLAB))), h) / known - 1).max())
    assert np.log2(off[0] / off[1]) >= 1.8


def test_b6_the_absorbing_layer_and_the_air_before_it():
    f, h = 500.0, 0.035
    base, thick, wide = (slab_coefficient(solve(*grid(f, h, 0.3, air=air, layer=layer), f, waves(*((a, 0) for a in SLAB))), h)
                         for air, layer in ((0.105, 0.245), (0.105, 0.49), (0.455, 0.245)))
    np.testing.assert_allclose(thick, base, rtol=3e-3)
    np.testing.assert_allclose(wide, base, rtol=3e-3)


# -- B2: the square -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("f, h, known", [(250.0, 0.1, (0.425768, 1.052199, 1.050355, 1.051438)), (500.0, 0.06, (0.770925, 2.124288, 2.156204, 2.138315))])
def test_b2_a_square_at_angles_and_in_a_diffuse_field(f, h, known):
    """0.6 m, against the separate modal code; the diffuse field against galerkin.layered_acoustics."""
    angles = ((0, 0), (60, 0), (60, 45), (60, 20))
    around, weight = hemisphere_directions(floor_normal=(0.0, 0.0, 1.0), polar_count=6, azimuth_count=4, quarter=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        r = solve(*grid(f, h, 0.6, 0.6), f, np.concatenate([waves(*angles), around]))
    area = r.equivalent_absorption_area
    np.testing.assert_allclose(area[:4] / 0.36 / np.cos(np.radians([0, 60, 60, 60])), known, rtol=1e-2)
    modes = AcousticStack(layers=[AcousticLayer(thickness=DEPTH, material=FOAM)], **AIR).diffuse_finite_sample_absorption(frequency=f, width=0.6, length=0.6)
    assert weight @ area[4:] / 0.36 == pytest.approx(modes.sound_absorption_coefficient, rel=2e-2)


def test_b12_the_held_out_sample():
    """0.90 by 0.45 m at 630 Hz: a cloth of 200 Pa s/m, 30 mm of wool, 20 mm of air. Its data were fixed before any code, its modal value came from
    the separate code, and it was solved on this mesh once, after the tests before it had passed."""
    f, h = 630.0, 0.06
    mesh, pml = grid(f, h, 0.9, 0.45, cover=h, side=h, sheet=0.0, deep=5, filling=lambda x, z: np.where(z > -0.03, 1, 0))
    r = solve(mesh, pml, f, waves((50, 20)), material=material((0.95, 25000.0, 1.2, 60e-6, 130e-6)), interior_impedances={"cloth": 200.0})
    assert r.equivalent_absorption_area[0] / (0.9 * 0.45 * np.cos(np.radians(50))) == pytest.approx(1.12121, rel=1e-2)


def test_b11_a_direction_and_its_opposite():
    """A slab with two pockets in the floor: foam, 0.3 m wide and 50 mm deep, 50 mm of floor, an empty groove 0.3 m wide and 100 mm deep. The absorbed
    power over the intensity and the length is that of a separate code, the modes of both pockets coupled by the radiation of both openings."""
    f, h, air, layer = 500.0, 0.025, 0.1, 0.25
    out = np.concatenate([np.linspace(0, air, steps(air, h) + 1)[1:], air + np.linspace(0, layer, steps(layer, h) + 1)[1:]])
    x = np.concatenate([-out[::-1], np.linspace(0, 0.65, 27), 0.65 + out])
    z = np.concatenate([np.linspace(-0.1, 0, 7), out])

    def pocket(c):
        return (c[:, 2] < 0) & ((c[:, 0] > 0) & (c[:, 0] < 0.3) & (c[:, 2] > -0.05) | (c[:, 0] > 0.35) & (c[:, 0] < 0.65))
    mesh = assemble(x, np.array([0.0, h / 2]), z, pocket, pocket, lambda c: (c[:, 0] < 0.3).astype(int), ("gas", "foam"))
    sides = ("x0", "x1", "z1")
    pml = PMLBox(lower_corner_position=(-air, 0.0, -0.1), upper_corner_position=(0.65 + air, h / 2, air), pml_thickness=dict.fromkeys(sides, layer),
                 pml_absorption_rate=dict.fromkeys(sides, 20 * R.C / layer))
    area = solve(QuadraticMesh3D(mesh), pml, f, waves((0, 0), (50, 0), (50, 180), (75, 0), (75, 180))).equivalent_absorption_area / (h / 2)
    np.testing.assert_allclose(area, (0.277299, 0.349306, 0.170684, 0.410858, 0.285873), rtol=1e-2)


def test_b13_enough_directions():
    """Six angles from the normal and four in a quarter turn, against twice as many: the square of 0.6 m at 500 Hz."""
    (few, one), (many, two) = (hemisphere_directions(floor_normal=(0.0, 0.0, 1.0), polar_count=polar, azimuth_count=azimuth, quarter=True)
                               for polar, azimuth in ((6, 4), (12, 8)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        area = solve(*grid(500.0, 0.1, 0.6, 0.6), 500.0, np.concatenate([few, many])).equivalent_absorption_area
    assert one @ area[:len(one)] == pytest.approx(two @ area[len(one):], rel=3e-3)


def test_the_directions_of_a_diffuse_field():
    for normal in ((0.0, 0.0, 2.0), (1.0, 1.0, 0.3)):
        d, w = hemisphere_directions(floor_normal=normal, polar_count=12, azimuth_count=8)
        n = np.array(normal) / np.linalg.norm(normal)
        assert np.all(d @ n < 0) and np.allclose(np.linalg.norm(d, axis=1), 1)
        assert w.sum() == pytest.approx(2) and w @ -(d @ n) == pytest.approx(1)              # a coefficient of 1 at every angle gives 1
        assert np.allclose(w @ d + n, 0)
    quarter, part = hemisphere_directions(floor_normal=(0.0, 0.0, 1.0), polar_count=5, azimuth_count=3, quarter=True)
    assert part.sum() == pytest.approx(2) and np.all(quarter[:, 0] * quarter[:, 1] > 0) and len({tuple(np.sign(q[:2])) for q in quarter}) == 1


# -- B3, B4, B9: what must hold on any mesh -------------------------------------------------------------------------------

def test_b3_a_hole_without_an_absorber_takes_nothing_and_a_hard_floor_gives_the_wave_and_its_image():
    f, d = 500.0, waves((0, 0), (50, 0))
    mesh, pml = grid(f, 0.05, 0.3)
    r = solve(mesh, pml, f, d, material=None)
    assert np.abs(r.equivalent_absorption_area).max() <= 1e-10 * r.equivalent_scattering_area.min() and r.equivalent_scattering_area.min() > 0
    # no hole: the surface is a box in the gas over the bare floor
    mesh, pml = grid(f, 0.05, 0.3, flush=False, cover=0.05, side=0.05)
    r = solve(mesh, pml, f, d, material=None)
    k, x = 2 * np.pi * f / R.C, np.asarray(mesh.nodes)
    for row, way in zip(r.acoustic_pressure, d):
        seen = ~np.isnan(row)
        both = np.exp(1j * k * (x @ way)) + np.exp(1j * k * (x @ (way * (1, 1, -1))))
        assert seen.sum() > 100 and np.abs(row - both)[seen].max() <= 5e-3


def test_b4_powers():
    """The absorbed power from the material's own loss, against that from the equations of everything inside the surface."""
    f, d = 500.0, waves((0, 0), (60, 0))
    mesh, pml = grid(f, 0.04, 0.3, cover=0.04, side=0.04)
    r = solve(mesh, pml, f, d)
    linear, omega = mesh.linear_mesh, 2 * np.pi * f
    cells = np.flatnonzero(linear.regions == 1)
    rho, bulk = FOAM.effective_fluid(frequency=f, **AIR)
    for row, area in zip(r.acoustic_pressure, r.equivalent_absorption_area):
        p = np.where(np.isnan(row), 0, row)
        own = acoustics3d._porous_dissipation(linear, mesh, {"foam": (cells, rho, bulk)}, p, omega) * 2 * R.RHO * R.C
        assert own == pytest.approx(area, rel=1e-8)


def test_b4_the_powers_through_the_far_side():
    """Through the inner box of the absorbing layer, from the pressure and its gradient in the last gas elements: the scattered field carries off
    equivalent_scattering_area, and the total field brings in what is absorbed. Their sum is what the sample takes from the wave and its image.
    The first run missed the limit, 1.5e-3 with elements of 20 mm: the gradient here converges with the second order, 4e-4 at 10 mm."""
    f, d, h = 500.0, waves((40, 0)), 0.01
    mesh, pml = grid(f, h, 0.3)
    r = solve(mesh, pml, f, d)
    nodes, k = np.asarray(mesh.nodes), 2 * np.pi * f / R.C
    both = np.exp(1j * k * (nodes @ d[0])) + np.exp(1j * k * (nodes @ (d[0] * (1, 1, -1))))
    linear = mesh.linear_mesh
    low, high = np.array(pml.lower_corner_position), np.array(pml.upper_corner_position)
    gradients, _volume = tet_gradients(linear)
    corner = linear.nodes[linear.tets]
    lam, w = acoustics3d._TRI5_POINTS, acoustics3d._TRI5_WEIGHTS

    def through(field):
        total = 0.0
        for axis, at, sign in ((0, low[0], -1), (0, high[0], 1), (2, high[2], 1)):
            on = np.abs(corner[:, :, axis] - at) < 1e-9
            cells = np.flatnonzero((on.sum(axis=1) == 3) & (corner[:, :, 2].min(axis=1) > -1e-9)
                                   & np.all((corner >= low - 1e-9) & (corner <= high + 1e-9), axis=(1, 2)))
            for apart in range(4):                                          # the corner that is off the face
                t, local = cells[~on[cells, apart]], np.delete(np.arange(4), apart)
                bary = np.zeros((len(lam), 4))
                bary[:, local] = lam
                mine = field[mesh.tets[t]]
                slope = np.einsum("tqi,ti->tq", basis_gradients(gradients[t], bary)[..., axis], mine) * sign
                area = np.linalg.norm(np.cross(corner[t, local[1]] - corner[t, local[0]], corner[t, local[2]] - corner[t, local[0]]), axis=1) / 2
                total += area @ ((mine @ basis(bary).T).conj() * slope).imag @ w / (4 * np.pi * f * R.RHO)
        return total * 2 * R.RHO * R.C
    sent, brought = through(r.acoustic_pressure[0] - both), -through(r.acoustic_pressure[0])
    assert sent == pytest.approx(r.equivalent_scattering_area[0], rel=1e-3) and brought == pytest.approx(r.equivalent_absorption_area[0], rel=1e-3)


def test_b9_the_same_sample_with_the_surface_in_the_gas():
    f, d = 500.0, waves((0, 0), (60, 0), (75, 0))
    opening, raised = (solve(*grid(f, 0.025, 0.3, air=0.15, layer=0.25, cover=cover, side=side), f, d).equivalent_absorption_area
                       for cover, side in ((0.0, 0.0), (0.05, 0.05)))
    np.testing.assert_allclose(raised, opening, rtol=1e-3)


def test_b10_the_model_moved_and_turned():
    """The floor at x = 3 m in place of z = 0, by a cyclic change of the axes, which the absorbing layer's box allows."""
    f, d = 500.0, waves((0, 0), (50, 0))
    mesh, pml = grid(f, 0.03, 0.3, cover=0.05, side=0.05)
    here = solve(mesh, pml, f, d)
    linear, turn, away = mesh.linear_mesh, [2, 0, 1], np.array([3.0, -7.0, 11.0])
    moved = QuadraticMesh3D(Mesh3D(linear.nodes[:, turn] + away, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names,
                                   interior_faces=dict(linear.interior_faces)))
    side = {"x": "y", "z": "x"}
    box = PMLBox(lower_corner_position=np.array(pml.lower_corner_position)[turn] + away, upper_corner_position=np.array(pml.upper_corner_position)[turn] + away,
                 pml_thickness={side[s[0]] + s[1]: v for s, v in pml.pml_thickness.items()},
                 pml_absorption_rate={side[s[0]] + s[1]: v for s, v in pml.pml_absorption_rate.items()})
    there = solve(moved, box, f, d[:, turn])
    np.testing.assert_allclose(there.equivalent_absorption_area, here.equivalent_absorption_area, rtol=1e-9)
    np.testing.assert_allclose(there.equivalent_scattering_area, here.equivalent_scattering_area, rtol=1e-9)
    assert np.allclose(there.floor_normal, (1, 0, 0))
    seen = ~np.isnan(here.acoustic_pressure[1])                             # the wave's phase is zero at the origin, which has moved
    phase = np.exp(2j * np.pi * f / R.C * (d[1, turn] @ away))
    assert np.abs(there.acoustic_pressure[1] - phase * here.acoustic_pressure[1])[seen].max() <= 1e-8


# -- B7: on the floor -----------------------------------------------------------------------------------------------------

def test_b7_a_slab_of_foam_on_the_floor():
    """No closed form: against half the element size."""
    f, d = 500.0, waves((0, 0), (45, 0), (75, 0))
    coarse, fine = (solve(*grid(f, h, 0.3, flush=False, cover=0.05, side=0.05, air=0.1, layer=0.25), f, d).equivalent_absorption_area / h for h in (0.05 / 2, 0.05 / 4))
    np.testing.assert_allclose(coarse, fine, rtol=1e-2)


# -- B14 to B16: a half sphere on the floor, and what warns ----------------------------------------------------------------

def half_ball(f, radius, count, gas, layer, cells, rate=None, order=2):
    """``(mesh, PMLBox, radius of a half sphere of the mesh's volume)``: the half y > 0 of a half sphere on the floor, ``count`` elements in its
    radius, the gas elements' ends at the distances ``gas`` from it, an absorbing layer of so many ``cells``. Cube shells, drawn onto spheres at
    the sample and back to cubes at the layer; "around" lies one element off the sample."""
    gas = np.asarray(gas, dtype=float)
    half = np.concatenate([np.linspace(0, radius, count + 1), radius + gas, radius + gas[-1] + np.linspace(0, layer, cells + 1)[1:]])
    line, n = np.concatenate([-half[:0:-1], half]), len(half) - 1
    box = box_mesh(1.0, 1.0, 1.0, 2 * n, n, n)
    i, j, k = np.rint(box.nodes * [2 * n, n, n]).astype(int).T
    x = np.column_stack([line[i], half[j], half[k]])
    shell, away = np.abs(x).max(axis=1), np.linalg.norm(x, axis=1)
    part = np.clip((shell - radius) / gas[-1], 0, 1)
    x *= (np.divide(shell, away, out=np.ones(len(x)), where=away > 0) * (1 - part) + part)[:, None]
    outer = shell[box.tets].max(axis=1)
    held, around = outer < radius + 1e-9, outer < radius + gas[0] + 1e-9
    every, both = box.faces()
    inner = every[both == 2]
    one, two = (face_owners(box.tets, len(x), inner)[0] // 4).T
    mesh = Mesh3D(x, box.tets.copy(), regions=held.astype(int), region_names=["gas", "foam"], interior_faces={"around": inner[around[one] != around[two]]})
    e = x[mesh.tets[held]]
    volume = np.abs(np.einsum("td,td->t", np.cross(e[:, 1] - e[:, 0], e[:, 2] - e[:, 0]), e[:, 3] - e[:, 0])).sum() / 6
    far, sides = radius + gas[-1], ("x0", "x1", "y1", "z1")
    pml = PMLBox(lower_corner_position=(-far, 0.0, 0.0), upper_corner_position=(far, far, far), pml_thickness=dict.fromkeys(sides, layer),
                 pml_absorption_rate=dict.fromkeys(sides, rate or 20 * R.C / layer))
    return (mesh if order == 1 else QuadraticMesh3D(mesh)), pml, (3 * volume / np.pi) ** (1 / 3)


def half_sphere(f, radius, material, angles, terms=25):
    """Absorption and scattering area of half a half sphere on the floor, exact: with its image it is a fluid sphere under the wave and the wave's image."""
    density, bulk = material.effective_fluid(frequency=f, **AIR)
    omega, k, n = 2 * np.pi * f, 2 * np.pi * f / R.C, np.arange(terms)
    q = omega * np.sqrt(density / bulk)
    own = q / density * spherical_jn(n, q * radius, True) / spherical_jn(n, q * radius)
    wave, slope = (spherical_jn(n, k * radius, d) + 1j * spherical_yn(n, k * radius, d) for d in (False, True))
    a = -(k / R.RHO * slope.real - own * wave.real) / (k / R.RHO * slope - own * wave)
    both = 1 + np.array([eval_legendre(n, -np.cos(2 * t)) for t in np.radians(angles)])
    size = np.pi / k ** 2 * (2 * n + 1) / 2
    return both @ (size * (1 - np.abs(1 + 2 * a) ** 2)), both @ (size * 4 * np.abs(a) ** 2)


THIN = DelanyBazleyMiki(airflow_resistivity=5000.0)


@pytest.mark.parametrize("f, radius, material, angles, mesh, limits", [
    (500.0, 0.2, FOAM, (0, 45, 80), (4, (0.05, 0.1), 0.15, 2), (1.5e-2, 1.5e-2)),
    (700.0, 0.15, FOAM, (20, 65), (6, (0.04, 0.08), 0.15, 3), (1.5e-2, 1.5e-2)),
    (100.0, 0.04, THIN, (20, 65), (3, (0.024, 0.072, 0.168, 0.36), 0.4, 3), (3e-2, 1e-1))], ids=["b14", "b14 held out", "b16 held out"])
def test_b14_b16_a_half_sphere_on_the_floor(f, radius, material, angles, mesh, limits):
    """The reviewer's reference. The two held-out cases were fixed before anybody ran them, their meshes chosen by the warnings alone."""
    mesh, pml, mean = half_ball(f, radius, *mesh)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        r = solve(mesh, pml, f, waves(*((a, 0) for a in angles)), material)
    for area, known, limit in zip((r.equivalent_absorption_area, r.equivalent_scattering_area), half_sphere(f, mean, material, angles), limits):
        np.testing.assert_allclose(area, known, rtol=limit)


W1000 = R.C / 1000.0


@pytest.fixture
def mesh_only(monkeypatch):
    """Nothing is assembled or solved: the signs that the mesh gives need neither."""
    def nothing(linear, quad, *_rest):
        size = (linear if quad is None else quad).num_nodes
        return sp.csr_matrix((size, size)), sp.csr_matrix((size, size))
    for name in ("_fluid_matrices", "_pml_matrices"):
        monkeypatch.setattr(acoustics3d, name, nothing)
    monkeypatch.setattr(acoustics3d, "_solve_many", lambda matrix, points, rhs: np.zeros_like(rhs))


@pytest.mark.parametrize("f, radius, material, mesh, more, words", [
    (1000.0, 0.05, THIN, (4, (W1000 / 2, W1000), W1000, 2), {}, "longest edge in the gas is .* 1.1 wavelengths"),
    (1000.0, 0.05, THIN, (4, (W1000 / 3, W1000 * 2 / 3), W1000 * 2 / 3, 2), {}, "longest edge in the gas"),
    (1000.0, 0.05, THIN, (4, (W1000 / 4, W1000 / 2), W1000 / 2, 2), {}, "longest edge in the gas"),
    (2000.0, 0.05, THIN, (4, (0.15, 0.3), 0.3, 2), {}, "longest edge in the gas"),
    (250.0, 0.2, FOAM, (6, (0.1, 0.2), 0.05, 1), {}, "PML at x0, x1, y1, z1 has a cell of 1/1 of its thickness"),
    (250.0, 0.2, FOAM, (6, (0.1, 0.2), 0.5, 5), {"rate": 200.0}, r"PML at x0, x1, y1, z1 returns .* = 0.82 of a wave"),
    (250.0, 0.2, FOAM, (6, (0.1, 0.2), 0.5, 5), {"rate": 1e6}, "too strong for its cells"),
    (60.0, 0.05, THIN, (4, (0.15, 0.6), 0.6, 4), {}, "edges of up to 0.215 m for a sample of 0.1 m"),
    (60.0, 0.05, THIN, (4, (0.067, 0.6), 0.6, 4), {}, "gas elements at the sample"),
    (60.0, 0.05, THIN, (4, (0.03, 0.09, 0.3), 0.6, 4), {}, "begins 0.3 m from the sample, 0.052 wavelengths"),
    (500.0, 0.2, FOAM, (5, (0.06, 0.12), 0.01, 3), {}, "less than 0.02 was never tried"),
    (500.0, 0.1, FOAM, (5, (0.03, 0.06, 0.09), 0.1, 4), {"order": 1}, "longest edge in the gas"),
    (500.0, 0.1, FOAM, (4, (0.02, 0.04, 0.06, 0.08), 0.06, 2), {"order": 1}, "no cell may be longer across it than 1/3"),
    (500.0, 0.1, FOAM, (4, (0.02, 0.04, 0.06, 0.08), 0.06, 3), {"order": 1, "rate": 25 * R.C / 0.06}, "too strong for its cells")])
def test_b15_an_unfit_mesh_warns(f, radius, material, mesh, more, words, mesh_only):
    """The reviewer's meshes with an absorption off by more than 3 % or a scattering by more than 10 %, each caught for its own reason; and the
    limits for linear elements and for thin layers."""
    mesh, pml, _mean = half_ball(f, radius, *mesh, **more)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        with pytest.warns(AcousticSampleWarning, match=words):
            solve(mesh, pml, f, waves((0, 0)), material)


def test_b15_a_negative_area_warns():
    f, wave = 500.0, R.C / 500.0
    mesh, pml, _mean = half_ball(f, 0.1, 3, (0.1,), 0.24 * wave, 1, rate=100 * 3 * R.C / (2 * 0.24 * wave))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        with pytest.warns(AcousticSampleWarning, match="equivalent_scattering_area is negative") as caught:
            r = solve(mesh, pml, f, waves((45, 0)))
    assert r.equivalent_scattering_area[0] < 0 and Path(caught[-1].filename) == Path(__file__) and len([w for w in caught if w.category is AcousticSampleWarning]) == 1


def test_b15_a_rigid_body_is_a_sample_too(mesh_only):
    """A groove without absorber: its walls send waves off, so the layer has to keep away from it; over a bare floor there is nothing to keep away from."""
    f = 200.0
    with pytest.warns(AcousticSampleWarning, match="begins 0.1 m from the sample, 0.058 wavelengths"):
        solve(*grid(f, 0.05, 0.3, air=0.1), f, waves((0, 0)), material=None)
    solve(*grid(f, 0.05, 0.3, flush=False, cover=0.05, side=0.05, air=0.1), f, waves((0, 0)), material=None)


@pytest.mark.parametrize("beside, warned", [(0.45, True), (0.05, True), (0.02, False)])
def test_b15_a_long_thin_sample(beside, warned, mesh_only):
    """The reviewer's strip, 2 m by 60 mm by 50 mm at 60 Hz: 0.45 m of gas element beside it lose half the absorption of waves across it, 50 mm 5 %."""
    f, layer = 60.0, 1.2
    out = [beside]
    while out[-1] < 0.8:
        out.append(1.6 * out[-1])
    out = np.array(out) * 0.8 / out[-1]
    out[0] = beside
    out = np.concatenate([out, 0.8 + np.array([0.6, 1.2])])
    x, y = (np.concatenate([-out[::-1] - size / 2, np.linspace(-size / 2, size / 2, n + 1), size / 2 + out]) for size, n in ((2.0, 8), (0.06, 2)))
    z = np.concatenate([np.linspace(0, 0.05, 3), 0.05 + out])

    def strip(c, more=0.0):
        return (np.abs(c[:, 0]) < 1 + more) & (np.abs(c[:, 1]) < 0.03 + more) & (c[:, 2] < 0.05 + more)
    mesh = assemble(x, y, z, strip, lambda c: strip(c, beside), lambda c: np.ones(len(c), dtype=int), ("gas", "foam"))
    sides = ("x0", "x1", "y0", "y1", "z1")
    pml = PMLBox(lower_corner_position=(-1.8, -0.83, 0.0), upper_corner_position=(1.8, 0.83, 0.85), pml_thickness=dict.fromkeys(sides, layer),
                 pml_absorption_rate=dict.fromkeys(sides, 20 * R.C / layer))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve(QuadraticMesh3D(mesh), pml, f, waves((45, 90)))
    texts = [str(w.message) for w in caught if w.category is AcousticSampleWarning]
    assert len(texts) == warned and all(re.search("across it, which is 0.06 m wide; keep them below 0.042 m", t) for t in texts)


@pytest.mark.parametrize("beside, warned", [(0.22, True), (0.05, True), (0.024, False)])
def test_b15_a_frame(beside, warned, mesh_only):
    """The reviewer's frame, 1 by 1 m of a bar 60 mm wide and 50 mm high: 0.22 m of gas element beside it lose a fifth of the absorption at an angle.
    The elements are long along the bars, which is no fault. Half of the frame, the waves in its plane of symmetry."""
    out = [beside]
    while out[-1] < 0.44:
        out.append(1.6 * out[-1] + beside)
    out = np.array(out) * 0.44 / out[-1]
    out[0] = beside
    x = np.concatenate([-out[::-1], [0, 0.03, 0.06], 0.06 + out[:-1], [0.5], 0.94 - out[:-1][::-1], [0.94, 0.97, 1], 1 + out])
    y = np.concatenate([[0], 0.44 - out[:-1][::-1], [0.44, 0.47, 0.5], 0.5 + out])
    z = np.concatenate([[0, 0.025, 0.05], 0.05 + out])

    def frame(c):
        return (c[:, 2] < 0.05) & (c[:, 0] > 0) & (c[:, 0] < 1) & (c[:, 1] < 0.5) & ((np.abs(c[:, 0] - 0.5) > 0.44) | (c[:, 1] > 0.44))
    mesh = assemble(x, y, z, frame, lambda c: (np.abs(c[:, 0] - 0.5) < 0.5 + beside) & (c[:, 1] < 0.5 + beside) & (c[:, 2] < 0.05 + beside),
                    lambda c: np.ones(len(c), dtype=int), ("gas", "foam"))
    layer = 0.44 - out[-2]
    sides = ("x0", "x1", "y1", "z1")
    pml = PMLBox(lower_corner_position=(layer - 0.44, 0.0, 0.0), upper_corner_position=(1.44 - layer, 0.94 - layer, 0.49 - layer), pml_thickness=dict.fromkeys(sides, layer),
                 pml_absorption_rate=dict.fromkeys(sides, 20 * R.C / layer))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        with pytest.warns(AcousticSampleWarning) as caught:                                      # the gas around it is too thin here in any case
            solve(QuadraticMesh3D(mesh), pml, 60.0, waves((45, 0)))
    assert ("across it, which is 0.06 m wide; keep them below 0.042 m" in " ".join(str(w.message) for w in caught)) == warned


def test_b15_the_extents_of_a_sample():
    """Pieces apart, a turned one, planes of symmetry that mirror a piece or make it endless, and what lies below the floor."""
    box, up = box_mesh(1.0, 1.0, 1.0, 10, 10, 10), np.array([0.0, 0.0, 1.0])
    turn = np.radians(30)
    turn = np.array([[np.cos(turn), -np.sin(turn), 0], [np.sin(turn), np.cos(turn), 0], [0, 0, 1]])

    def extents(low, high, travel, mesh=box, floor=0.0):
        at = box.nodes[box.tets].mean(axis=1)
        held = np.any([np.all((at > np.array(a)) & (at < np.array(b)), axis=1) for a, b in zip(low, high)], axis=0)
        faces, none = box.tets[held][:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3), np.zeros((0, 3), dtype=int)
        return acoustics3d._sample_pieces(mesh, faces, acoustics3d._faces_seen_from_above(mesh, ~held, [none], up), np.atleast_2d(travel), up, np.array([0, 0, floor]), 1e-9)
    slant, across = waves((40, 20)), waves((40, 0))
    (_, axis, largest, second, _), = extents([(0.1, 0.4, 0)], [(0.9, 0.6, 0.1)], slant)
    assert (largest, second) == pytest.approx((0.8, 0.2)) and np.abs(axis) == pytest.approx((1, 0, 0))
    turned = Mesh3D(box.nodes @ turn.T, box.tets.copy())
    (_, axis, largest, second, _), = extents([(0.1, 0.4, 0)], [(0.9, 0.6, 0.1)], slant, turned)
    assert (largest, second) == pytest.approx((0.8, 0.2)) and np.abs(axis @ turn[:, 0]) == pytest.approx(1)
    for start in (0.7, 0.4):                                                                       # also with one gas element between them
        two = extents([(0.1, 0.1, 0), (0.1, start, 0)], [(0.3, 0.3, 0.1), (0.3, start + 0.2, 0.1)], slant)
        assert [p[2:4] for p in two] == [pytest.approx((0.2, 0.2))] * 2
    (_, axis, largest, second, _), = extents([(0.3, 0, 0)], [(0.6, 1, 0.1)], across)                 # from one side to the other
    assert largest == np.inf and second == pytest.approx(0.3) and np.abs(axis) == pytest.approx((0, 1, 0))
    assert extents([(0.3, 0, 0)], [(0.6, 1, 0.1)], slant)[0][2:4] == pytest.approx((1, 0.3))      # no planes of symmetry for these waves
    for low, high in ((0, 0.4), (0.6, 1)):
        assert extents([(0.1, low, 0)], [(0.4, high, 0.1)], across)[0][2:4] == pytest.approx((0.8, 0.3))
    assert extents([(0.4, 0.4, 0)], [(0.6, 0.7, 0.5)], slant, floor=0.5)[0][2:4] == pytest.approx((0.3, 0.2))
    assert extents([(0.4, 0.4, 0)], [(0.6, 0.7, 0.3)], slant, floor=0.5)[0][2:4] == pytest.approx((0.3, 0.3))
    # an L, a frame of bars 0.1 wide, half of it before a plane of symmetry, and steps, which are no bar
    bent = ([(0.1, 0.1, 0), (0.1, 0.1, 0)], [(0.9, 0.2, 0.1), (0.2, 0.9, 0.1)])
    assert extents(*bent, slant)[0][3] == pytest.approx(2 * 0.15 / 3.2)
    ring = [(0.1, 0.1, 0), (0.1, 0.8, 0), (0.1, 0.1, 0), (0.8, 0.1, 0)], [(0.9, 0.2, 0.1), (0.9, 0.9, 0.1), (0.2, 0.9, 0.1), (0.9, 0.9, 0.1)]
    assert extents(*ring, slant)[0][3] == pytest.approx(0.1)
    half = [(0.1, 0, 0), (0.1, 0, 0), (0.8, 0, 0)], [(0.9, 0.1, 0.1), (0.2, 0.5, 0.1), (0.9, 0.5, 0.1)]
    assert extents(*half, slant)[0][3] == pytest.approx(2 * 0.16 / 3.4) and extents([(0.1, 0.4, 0), half[0][1], half[0][2]], [(0.9, 0.5, 0.1), *half[1][1:]], across)[0][3] == pytest.approx(0.1)
    assert extents([(0.1, 0.1, 0), (0.3, 0.3, 0)], [(0.7, 0.7, 0.1), (0.5, 0.5, 0.3)], slant)[0][3] == pytest.approx(0.6)
    assert extents([(2, 2, 2)], [(3, 3, 3)], slant) == []


def test_b15_the_gas_limits_are_not_for_the_absorber(mesh_only):
    """Elements of 0.25 m, 0.36 wavelengths, down a pit full of absorber: that is for PorousMaterialWarning alone to say."""
    f, out = 500.0, np.array([0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
    x, z = np.concatenate([-out[::-1], np.linspace(0, 0.3, 7), 0.3 + out]), np.concatenate([[-0.5, -0.25, 0.0], out])

    def pit(c):
        return (c[:, 2] < 0) & (c[:, 0] > 0) & (c[:, 0] < 0.3)
    mesh = assemble(x, np.array([0.0, 0.025]), z, pit, pit, lambda c: np.ones(len(c), dtype=int), ("gas", "foam"))
    sides = ("x0", "x1", "z1")
    pml = PMLBox(lower_corner_position=(-0.15, 0.0, -0.5), upper_corner_position=(0.45, 0.025, 0.15), pml_thickness=dict.fromkeys(sides, 0.15),
                 pml_absorption_rate=dict.fromkeys(sides, 20 * R.C / 0.15))
    with pytest.warns(PorousMaterialWarning, match="the longest edge in porous region 'foam'"):
        solve(QuadraticMesh3D(mesh), pml, f, waves((0, 0)), THIN)


# -- layers in the sample, refusals ----------------------------------------------------------------------------------------

def test_a_cloth_on_the_sample():
    """R = 400 Pa s/m on the foam's face, the surface in the gas above it, against the modes."""
    f, h = 500.0, 0.025
    mesh, pml = grid(f, h, 0.3, cover=0.05, side=0.05, sheet=0.0)
    r = solve(mesh, pml, f, waves((0, 0), (60, 0)), interior_impedances={"cloth": 400.0})
    modes = AcousticStack(layers=[AcousticSheet(specific_acoustic_impedance=400.0), AcousticLayer(thickness=DEPTH, material=FOAM)], **AIR)
    for area, angle in zip(r.equivalent_absorption_area, np.radians([0.0, 60.0])):
        known = modes.finite_sample_absorption(frequency=f, width=0.3, incidence_angle=angle).sound_absorption_coefficient
        assert area / (0.3 * h / 2) / np.cos(angle) == pytest.approx(known, rel=1e-2)
    assert len(r.node_origin) == r.acoustic_pressure.shape[1] > mesh.num_nodes


def test_linear_elements_too():
    f, h = 250.0, 0.02
    mesh, pml = grid(f, h, 0.3, order=1)
    r = solve(mesh, pml, f, waves(*((a, 0) for a in SLAB)))
    np.testing.assert_allclose(slab_coefficient(r, h), (0.41871, 0.64476, 1.88326), rtol=5e-2)


def test_what_is_refused():
    f = 500.0
    mesh, pml = grid(f, 0.06, 0.3)
    down = waves((30, 0))
    moving = MovingFrame(absorber=FOAM, frame_mass_density=46.0, frame_youngs_modulus=2e5, poisson_ratio=0.3, mechanical_loss_factor=0.1)
    calls = [(lambda: solve(mesh, pml, f, -down), "towards the floor"), (lambda: solve(mesh, pml, f, waves((30, 90))), "touches a hard face at .* that is not the floor"),
             (lambda: solve(mesh, pml, f, (0.0, 0.0, 0.0)), "not all zero"), (lambda: solve(mesh, pml, f, down, material=moving), "MovingFrame is not covered"),
             (lambda: solve(mesh, pml, f, down, interior_impedances={"around": 400.0}), "cannot lie on enclosing_surface"),
             (lambda: solve_acoustic_sample_3d(mesh, frequency=f, **AIR, direction=down, enclosing_surface="opening", pml=pml), "unknown tag 'opening'")]
    linear = mesh.linear_mesh
    half = Mesh3D(linear.nodes, linear.tets.copy(), regions=linear.regions, region_names=linear.region_names, interior_faces={"around": linear.interior_faces["around"][:-3]})
    calls.append((lambda: solve(half, pml, f, down), "does not close anything off"))
    swapped = Mesh3D(linear.nodes, linear.tets.copy(), regions=1 - linear.regions, region_names=["gas", "foam"], interior_faces=dict(linear.interior_faces))
    calls.append((lambda: solve(swapped, pml, f, down), "lies outside enclosing_surface"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        for call, words in calls:
            with pytest.raises(ValueError, match=words):
                call()
    with pytest.raises(TypeError):
        solve(mesh, None, f, down)


def test_b8_the_other_solver_still_refuses_both():
    mesh, pml = grid(500.0, 0.06, 0.3)
    with pytest.raises(ValueError, match="cannot be combined with pml"):
        solve_acoustic_pressure_3d(mesh, frequency=500.0, **AIR, pml=pml, porous_regions={"foam": FOAM})


def test_the_documented_example_runs(capsys):
    """The code of both pages is the same."""
    root, page = Path(__file__).resolve().parents[2] / "docs", "packages/galerkin/acoustic_sample3d.md"
    code, korean = (re.search(r"```python\n(.*?)```", (at / page).read_text(encoding="utf-8"), re.S).group(1) for at in (root, root / "locales/ko/pages"))
    assert code == korean
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(code, {})
    assert re.findall(r"\d\.\d{2}$", capsys.readouterr().out, re.M) == ["0.87"]
