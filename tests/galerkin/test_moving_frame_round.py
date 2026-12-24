# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The moving frame of a porous absorber in round (axisymmetric) tubes: the gates A1 to A7 registered before the code was written.

Reference: the closed planar layer of ``moving_frame_reference``. In a round tube the mode J0(k r) pairs with J1(k r) as cos(k x) does with
sin(k x), and Biot's equations hold k^2 alone, so its impedance at the face is the planar cross mode's; the wall that lets the frame slide
needs J1(k R) = 0. A glued wall has no closed form: a thin ring against the planar solver, and elements of half the size."""
from pathlib import Path
import sys
import warnings

import numpy as np
import pytest
from scipy.special import jn_zeros, jv

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from moving_frame_reference import FIBROUS, STIFF, corner, layer, lined_duct, through_gas  # noqa: E402
from porous_reference import MM, refined, with_regions  # noqa: E402
from thermoviscous_meshes import grid_mesh  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
from galerkin import _moving_frame2d  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame, PorousMaterialWarning  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR = Air()
RADIUS = 50 * MM
MODE = jn_zeros(1, 1)[0] / RADIUS
SIDES = dict(slip_walls=("right:gas",), sliding_walls=("right:foam",), bonded_walls=("top",))
_S, _W = (0.5 * (x + a) for x, a in zip(np.polynomial.legendre.leggauss(5), (1, 0)))
_TRACE = np.stack([(1 - _S) * (1 - 2 * _S), 4 * _S * (1 - _S), _S * (2 * _S - 1)], axis=1)


def rigid(m, air):
    return JohnsonChampouxAllard(**m.foam.with_(frame=None).arguments(air))


def moving(m, air):
    return MovingFrame(absorber=rigid(m, air), frame_mass_density=m.foam.frame, frame_youngs_modulus=m.young, poisson_ratio=m.poisson,
                       mechanical_loss_factor=m.loss)


def solve(mesh, m, air, material=None, coordinate_system="axisymmetric", **options):
    return solve_boundary_layer_acoustics(mesh, **air.arguments(layer=True), coordinate_system=coordinate_system,
                                          porous_regions={"foam": material or moving(m, air)}, **options)


def points(r):
    return np.concatenate([r.mesh.nodes, r.mesh.nodes[r.edges].mean(axis=1)])


def closes(r):
    lost = r.viscous_dissipation + r.thermal_dissipation + r.porous_dissipation + r.impedance_absorbed_power
    return abs(lost / r.acoustic_input_power - 1) <= 1e-10


def fine(m, thickness, frequency):
    k = 2 * np.pi * frequency * np.sqrt(m.foam.frame * 2 * (1 + m.poisson) / m.young)
    return max(16, int(np.ceil(2.2 * k * thickness)))


def plane(m, thickness, frequency, film=None):
    """(Z off its closed form, the face's displacement off it) of a plane wave in the tube."""
    air, gas, n = AIR.at(frequency=frequency), 4 * MM, fine(m, thickness, frequency)
    r = solve(lined_duct(thickness, gas, 1.5 * thickness / n, (2, n), 1), m, air, outward_normal_velocity={"bottom": -1.0},
              surface_mass_density=film and {"face": film}, **SIDES)
    assert closes(r)
    xy, p, u = points(r), r.acoustic_pressure, r.frame_displacement
    face, frame = np.abs(xy[:, 1] - gas) < 1e-12, ~np.isnan(u[:, 1].real)
    z, (_ux, uz) = layer(m, thickness, air, film=film)
    outside = p[face & ~frame] if film else p[face]
    return abs(through_gas(p[xy[:, 1] == 0].mean(), gas, air) / z - 1), abs(u[face & frame, 1].mean() / outside.mean() / uz - 1)


def round_mode(m, thickness, frequency, n, film=None):
    """(Z of the mode J0(k r) off its closed form, the face's displacement along r and z off it). The gas is driven ring by ring with the mean of J0,
    and the mode's share of the pressure is taken out by projection with the weight r."""
    air, gas = AIR.at(frequency=frequency), 8 * MM
    x, h = np.linspace(0, RADIUS, n + 1), RADIUS / n
    area = np.diff(x ** 2) / 2
    drive = np.diff(x * jv(1, MODE * x)) / MODE / area
    r = solve(lined_duct(thickness, gas, RADIUS, (n // 4, n), n), m, air, surface_mass_density=film and {"face": film},
              outward_normal_velocity={f"drive:{i}": -v for i, v in enumerate(drive)}, **SIDES)
    assert closes(r)
    xy, at = points(r), x[:-1, None] + h * _S

    def share(values, height, shape, own=None):
        on = np.flatnonzero((np.abs(xy[:, 1] - height) < 1e-12) & (True if own is None else own))
        v = values[on[np.argsort(xy[on, 0])]]
        v = np.stack([v[:-2:2], v[1::2], v[2::2]], axis=1) @ _TRACE.T
        return np.sum(v * _W * h * at * shape(at)) / np.sum(_W * h * at * shape(at) ** 2)

    flat, bent = lambda s: jv(0, MODE * s), lambda s: jv(1, MODE * s)
    norm = np.sum(drive ** 2 * area) / np.sum(_W * h * at * flat(at) ** 2)
    z, (ux, uz) = layer(m, thickness, air, MODE, film=film)
    frame = ~np.isnan(r.frame_displacement[:, 1].real)
    p0 = share(r.acoustic_pressure, gas, flat, ~frame if film else None)
    # the planar field (ux, uz) exp(i k x) and its mirror image add to (i ux sin(k x), uz cos(k x)): here (i ux J1(k r), uz J0(k r))
    ur, uy = share(r.frame_displacement[:, 0], gas, bent, frame) / p0, share(r.frame_displacement[:, 1], gas, flat, frame) / p0
    return (abs(through_gas(share(r.acoustic_pressure, 0.0, flat) / norm, gas, air, MODE) / z - 1),
            np.hypot(abs(ur - 1j * ux), abs(uy - uz)) / np.hypot(abs(ux), abs(uz)))


# -- A1 to A3: the layer in closed form --------------------------------------------------------------------------

@pytest.mark.parametrize("film", [None, 0.5])
@pytest.mark.parametrize("m,thickness,frequency", [(m, t, f) for m, few in ((FIBROUS, (100.0, 154.0, 222.0, 1000.0, 3000.0)),
                                                                            (STIFF, (100.0, 367.0, 988.0, 2000.0, 3000.0))) for t in (20 * MM, 50 * MM) for f in few])
def test_a1_a_plane_wave_on_the_layer(m, thickness, frequency, film):
    z, u = plane(m, thickness, frequency, film)
    assert z <= 5e-3 and u <= 1e-2


LAYERS = [(FIBROUS, 50 * MM, 154.0), (FIBROUS, 20 * MM, 1000.0), (STIFF, 50 * MM, 200.0), (STIFF, 50 * MM, 1000.0), (STIFF, 20 * MM, 988.0)]


@pytest.mark.parametrize("m,thickness,frequency", LAYERS)
def test_a2_a3_a_round_mode_and_its_order(m, thickness, frequency):
    (z, u), (half, _u) = (round_mode(m, thickness, frequency, n) for n in (12, 24))
    assert z <= 1e-2 and u <= 1e-2
    assert np.log2(z / half) >= 3


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
def test_a2_a_film_under_the_round_mode(m):
    z, u = round_mode(m, 50 * MM, 367.0, 16, film=0.5)
    assert z <= 1e-2 and u <= 1e-2


def test_a2_sees_the_strain_around_the_axis_and_a_plane_wave_does_not_see_all_of_it(monkeypatch):
    """Without (u_r / r)^2 the plane wave stays right in both materials and the round mode goes wrong. Without the whole u_r / r the plane
    wave stays right in the wool alone, whose Poisson's ratio is 0; in the stiff foam it shows."""
    whole = _moving_frame2d.hoop
    wool, foam = (FIBROUS, 50 * MM, 154.0), (STIFF, 20 * MM, 988.0)
    monkeypatch.setattr(_moving_frame2d, "hoop", lambda *a: (0 * whole(*a)[0], whole(*a)[1]))
    assert max(plane(*wool)[0], plane(*foam)[0]) <= 5e-3 and min(round_mode(*wool, 12)[0], round_mode(*foam, 12)[0]) > 1e-2
    monkeypatch.setattr(_moving_frame2d, "hoop", lambda *a: tuple(0 * part for part in whole(*a)))
    assert plane(*wool)[0] <= 5e-3 < plane(*foam)[0] and min(round_mode(*wool, 12)[0], round_mode(*foam, 12)[0]) > 1e-2


# -- A4 to A7: glued walls, power, half the size -----------------------------------------------------------------

BLOCK = dict(outward_normal_velocity={"left": -1.0}, specific_acoustic_impedance={"right:gas": AIR.rho * AIR.c}, bonded_walls=("right:foam", "bottom:foam"))


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
@pytest.mark.parametrize("frequency", [200.0, 1000.0])
def test_a4_a_thin_ring_is_the_planar_solve(m, frequency):
    air, flat = AIR.at(frequency=frequency), corner()
    ring = Mesh(flat.nodes + [60.0, 0.0], flat.triangles, flat.boundary, flat.boundary_edges, flat.regions, flat.region_names)     # 1000 times its width
    one, two = solve(ring, m, air, **BLOCK), solve(flat, m, air, coordinate_system="cartesian", **BLOCK)
    for a, b in ((one.acoustic_pressure, two.acoustic_pressure), (np.nan_to_num(one.frame_displacement), np.nan_to_num(two.frame_displacement))):
        assert np.linalg.norm(a - b) <= 5e-3 * np.linalg.norm(b)
    assert abs(one.frame_dissipation / (2 * np.pi * 60.04) / two.frame_dissipation_per_depth - 1) <= 5e-3


def plug(cells=1):
    """A tube of 40 mm radius: 40 mm of gas, then 40 mm of foam glued to the wall and free behind; elements of 4 mm / ``cells``."""
    return with_regions(grid_mesh(np.linspace(0, 40 * MM, 10 * cells + 1), np.linspace(0, 80 * MM, 20 * cells + 1)), ["gas", "foam"],
                        lambda c: (c[:, 1] > 40 * MM).astype(int), split=("right",))


PLUG = dict(outward_normal_velocity={"bottom": -1.0}, specific_acoustic_impedance={"top": AIR.rho * AIR.c}, bonded_walls=("right:foam",), slip_walls=("right:gas",))


def strain_loss(r, m, omega):
    """eta omega / 2 int S:conj(eps) / (1 - i eta) 2 pi r dr dz with the strain u_r / r, by a 10 x 10 rule per triangle from the nodal displacement."""
    order = {tuple(e): len(r.mesh.nodes) + i for i, e in enumerate(np.asarray(r.edges).tolist())}
    n, total = m.young / (2 * (1 + m.poisson)), 0.0
    lam = 2 * m.poisson / (1 - 2 * m.poisson) * n
    g, w = np.polynomial.legendre.leggauss(10)
    g, w = (g + 1) / 2, w / 2
    for t in np.asarray(r.mesh.triangles).tolist():
        u = r.frame_displacement[t + [order[min(a, b), max(a, b)] for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))]]
        if np.isnan(u.real).any():
            continue
        x = r.mesh.nodes[t]
        c = np.linalg.inv(np.column_stack([np.ones(3), x]))[1:].T
        twice = abs(np.linalg.det(np.column_stack([np.ones(3), x])))
        for i, s in enumerate(g):
            for j, q in enumerate(g):
                hats = np.array([1 - s, s * (1 - q), s * q])
                value = np.concatenate([hats * (2 * hats - 1), 4 * hats * np.roll(hats, -1)])
                slope = np.array([(4 * hats[k] - 1) * c[k] for k in range(3)] + [4 * (hats[k] * c[l] + hats[l] * c[k]) for k, l in ((0, 1), (1, 2), (2, 0))])
                e, radius = np.zeros((3, 3), dtype=complex), hats @ x[:, 0]
                grad = u.T @ slope
                e[:2, :2] = (grad + grad.T) / 2
                e[2, 2] = value @ u[:, 0] / radius
                total += 2 * np.pi * radius * twice * s * w[i] * w[j] * (lam * abs(np.trace(e)) ** 2 + 2 * n * np.sum(np.abs(e) ** 2))
    return 0.5 * m.loss * omega * total


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
def test_a5_the_power_is_accounted_for_with_the_strain_around_the_axis(m):
    r = solve(plug(), m, AIR.at(frequency=367.0), **PLUG)
    assert closes(r) and 0 < r.frame_dissipation < r.porous_dissipation
    assert abs(r.frame_dissipation / strain_loss(r, m, 2 * np.pi * 367.0) - 1) <= 1e-8
    assert np.all(r.frame_displacement[(points(r)[:, 0] == 0) & ~np.isnan(r.frame_displacement[:, 0].real), 0] == 0)             # on the axis
    assert np.abs(np.nan_to_num(r.frame_displacement[:, 0])).max() > 0.01 * np.abs(np.nan_to_num(r.frame_displacement[:, 1])).max()


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
@pytest.mark.parametrize("frequency", [200.0, 1000.0])
def test_a6_a_plug_glued_to_its_tube_on_elements_of_half_the_size(m, frequency):
    air = AIR.at(frequency=frequency)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)
        coarse, half = (solve(mesh, m, air, **PLUG) for mesh in (plug(), refined(plug())[0]))
    p = half.acoustic_pressure[:len(coarse.acoustic_pressure)]
    assert np.linalg.norm(coarse.acoustic_pressure - p) <= 1e-2 * np.linalg.norm(p)


def test_a7_nothing_new_without_a_moving_frame_and_the_axis_is_no_wall():
    air = AIR.at(frequency=500.0)
    still = {k: v for k, v in PLUG.items() if k != "bonded_walls"}
    r = solve(plug(), STIFF, air, rigid(STIFF, air), **still)
    assert r.frame_displacement is None and r.frame_dissipation == 0.0
    with pytest.raises(ValueError, match="'right:foam'"):
        solve(plug(), STIFF, air, **still)
    with pytest.raises(ValueError, match="'left' lies on the axis"):
        solve(plug(), STIFF, air, **{**PLUG, "sliding_walls": ("left",)})
