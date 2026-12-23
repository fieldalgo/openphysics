# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous absorbers whose frame moves: the gates V1 to V12 registered before the code was written (V11, the frame resonances a paper
reports, is report-only and lives on the page; V12, the warnings of the rigid and limp models, is in test_porous_acoustics.py).

Reference (tests/_support/moving_frame_reference.py): Biot's displacement form, in none of whose coefficients the solver's appear.
A bare layer at rest sees the square of the coupling alone, so its sign is held by the film, the vibrating wall and the
displacement of the face."""
from pathlib import Path
import re
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from moving_frame_reference import FIBROUS, STIFF, corner, layer, lined_duct, through_gas  # noqa: E402
from porous_reference import MM, refined  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
from galerkin.acoustics3d import solve_acoustic_pressure_3d  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.perforated_plates import PerforatedPlate  # noqa: E402
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame, PorousMaterialWarning  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR = Air()
SIDES = dict(slip_walls=("left:gas", "right:gas"), sliding_walls=("left:foam", "right:foam"), bonded_walls=("top",))
CASES = [(m, thickness, f) for m, few in ((FIBROUS, (100.0, 154.0, 222.0, 1000.0, 3000.0)), (STIFF, (100.0, 367.0, 988.0, 2000.0, 3000.0)))
         for thickness in (20 * MM, 50 * MM) for f in few]
HEIGHT = 40 * MM
_S, _W = (0.5 * (x + a) for x, a in zip(np.polynomial.legendre.leggauss(5), (1, 0)))
_TRACE = np.stack([(1 - _S) * (1 - 2 * _S), 4 * _S * (1 - _S), _S * (2 * _S - 1)], axis=1)


def rigid(m, air):
    return JohnsonChampouxAllard(**m.foam.with_(frame=None).arguments(air))


def moving(m, air, **changes):
    return MovingFrame(**{**dict(absorber=rigid(m, air), frame_mass_density=m.foam.frame, frame_youngs_modulus=m.young, poisson_ratio=m.poisson,
                                 mechanical_loss_factor=m.loss), **changes})


def solve(mesh, m, air, material=None, **options):
    return solve_boundary_layer_acoustics(mesh, **air.arguments(layer=True), porous_regions={"foam": material or moving(m, air)}, **options)


def points(r):
    return np.concatenate([r.mesh.nodes, r.mesh.nodes[r.edges].mean(axis=1)])


def lost(r):
    return (r.viscous_dissipation_per_depth + r.thermal_dissipation_per_depth + r.porous_dissipation_per_depth + r.impedance_absorbed_power_per_depth
            + sum(r.interior_impedance_dissipation_per_depth.values()))


def fine(m, thickness, frequency):
    """Elements over the thickness: at least 16, and short enough that the solver has nothing to say about the frame's shear wave."""
    k = 2 * np.pi * frequency * np.sqrt(m.foam.frame * 2 * (1 + m.poisson) / m.young)
    return max(16, int(np.ceil(2.2 * k * thickness)))


def at_the_face(m, thickness, frequency, film=None):
    """(Z, its reference, displacement of the face over the pressure on it, its reference, the result) at normal incidence."""
    air, gas, n = AIR.at(frequency=frequency), 4 * MM, fine(m, thickness, frequency)
    mesh = lined_duct(thickness, gas, 1.5 * thickness / n, (2, n), 1)
    r = solve(mesh, m, air, outward_normal_velocity={"bottom": -1.0}, surface_mass_density=film and {"face": film}, **SIDES)
    xy, p, u = points(r), r.acoustic_pressure, r.frame_displacement
    face, frame = np.abs(xy[:, 1] - gas) < 1e-12, ~np.isnan(u[:, 1].real)
    outside = p[face & ~frame] if film else p[face]
    z, (_ux, uz) = layer(m, thickness, air, film=film)
    return through_gas(p[xy[:, 1] == 0].mean(), gas, air), z, u[face & frame, 1].mean() / outside.mean(), uz, r


# -- V1 to V5: layers in closed form -----------------------------------------------------------------------------

@pytest.mark.parametrize("m,thickness,frequency", CASES)
def test_v1_a_bare_layer_and_the_motion_of_its_face(m, thickness, frequency):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        z, expected, u, uz, r = at_the_face(m, thickness, frequency)
    assert abs(z / expected - 1) <= 5e-3
    assert abs(u / uz - 1) <= 1e-2
    assert abs(lost(r) / r.acoustic_input_power_per_depth - 1) <= 1e-10


@pytest.mark.parametrize("film", [0.1, 0.5])
@pytest.mark.parametrize("m,thickness,frequency", CASES)
def test_v3_an_airtight_film_bonded_to_the_layer(m, thickness, frequency, film):
    z, expected, u, uz, r = at_the_face(m, thickness, frequency, film)
    assert abs(z / expected - 1) <= 5e-3
    assert abs(u / uz - 1) <= 1e-2
    assert abs(lost(r) / r.acoustic_input_power_per_depth - 1) <= 1e-10


@pytest.mark.parametrize("m,thickness,frequency", CASES)
def test_v4_a_wall_that_vibrates_under_the_layer(m, thickness, frequency):
    air, n = AIR.at(frequency=frequency), fine(m, thickness, frequency)
    mesh = lined_duct(thickness, 4 * MM, 1.5 * thickness / n, (2, n), 1)
    r = solve(mesh, m, air, outward_normal_velocity={"top": 0.3 - 0.4j}, specific_acoustic_impedance={"bottom": air.rho * air.c}, **SIDES)
    p = r.acoustic_pressure[points(r)[:, 1] == 0].mean()
    assert abs(abs(p / (air.rho * air.c) / 0.5) ** 2 / layer(m, thickness, air, wall=True) - 1) <= 5e-3
    assert abs(lost(r) / r.acoustic_input_power_per_depth - 1) <= 1e-10


def cross_mode(m, thickness, frequency, n, film=None, **changes):
    """(Z of the duct's mode cos(pi x / H) at the face, its reference). The gas is driven edge by edge with the mean of the cosine, and
    the mode's share of the pressure is taken out by projection; the higher modes are orthogonal."""
    air, gas, kx = AIR.at(frequency=frequency), 8 * MM, np.pi / HEIGHT
    x, h = np.linspace(0, HEIGHT, n + 1), HEIGHT / n
    drive = np.diff(np.sin(kx * x)) / (kx * h)
    r = solve(lined_duct(thickness, gas, HEIGHT, (n // 4, n), n), m, air, surface_mass_density=film and {"face": film},
              outward_normal_velocity={f"drive:{i}": -v for i, v in enumerate(drive)}, **{**SIDES, **changes})
    xy = points(r)
    on = np.flatnonzero(xy[:, 1] == 0)
    p = r.acoustic_pressure[on[np.argsort(xy[on, 0])]]
    p = np.stack([p[:-2:2], p[1::2], p[2::2]], axis=1) @ _TRACE.T                       # (edges, points)
    share = np.sum(p * _W * np.cos(kx * (x[:-1, None] + h * _S))) / np.sum(drive ** 2)
    return through_gas(share, gas, air, kx), layer(m, thickness, air, kx, film=film)[0]


@pytest.mark.parametrize("m,thickness,frequency", [(FIBROUS, 50 * MM, 154.0), (FIBROUS, 20 * MM, 1000.0), (STIFF, 50 * MM, 200.0),
                                                   (STIFF, 50 * MM, 1000.0), (STIFF, 20 * MM, 988.0)])
def test_v2_v5_a_mode_with_shear_and_its_order(m, thickness, frequency):
    off = [abs(z / expected - 1) for z, expected in (cross_mode(m, thickness, frequency, n) for n in (12, 24))]
    assert off[0] <= 1e-2
    assert np.log2(off[0] / off[1]) >= 3


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
def test_v3_the_film_under_the_mode_with_shear(m):
    z, expected = cross_mode(m, 50 * MM, 367.0, 16, film=0.5)
    assert abs(z / expected - 1) <= 5e-3


# -- V6 to V9: limits, power, a corner ---------------------------------------------------------------------------

BLOCK = dict(outward_normal_velocity={"left": -1.0}, specific_acoustic_impedance={"right:gas": AIR.rho * AIR.c}, bonded_walls=("right:foam", "bottom:foam"))


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
@pytest.mark.parametrize("frequency", [200.0, 1000.0])
def test_v6_a_frame_without_stiffness_is_limp_and_one_without_motion_rigid(m, frequency):
    """On elements of 2 mm; on 4 mm the stiff foam at 1000 Hz is 1.1e-3 from the limp region, half of it on half the size."""
    air, open_ends = AIR.at(frequency=frequency), {k: v for k, v in BLOCK.items() if k != "bonded_walls"}
    for changes, own in ((dict(frame_youngs_modulus=1e-6 * m.young), JohnsonChampouxAllard(**m.foam.arguments(air))),
                         (dict(frame_mass_density=1e6 * m.foam.frame), rigid(m, air))):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PorousMaterialWarning)             # the shear wave of a frame without stiffness is short
            p = solve(corner(2), m, air, moving(m, air, **changes), **BLOCK).acoustic_pressure
        plain = solve(corner(2), m, air, own, **open_ends).acoustic_pressure
        assert np.linalg.norm(p - plain) <= 1e-3 * np.linalg.norm(plain)


def strain_loss(r, m, omega):
    """eta omega / 2 int S:conj(eps) / (1 - i eta) from the nodal displacement: gradients at the edge midpoints, exact for quadratics."""
    order = {tuple(e): len(r.mesh.nodes) + i for i, e in enumerate(np.asarray(r.edges).tolist())}
    n, total = m.young / (2 * (1 + m.poisson)), 0.0
    lam = 2 * m.poisson / (1 - 2 * m.poisson) * n
    for t in np.asarray(r.mesh.triangles).tolist():
        u = r.frame_displacement[t + [order[min(a, b), max(a, b)] for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))]]
        if np.isnan(u.real).any():
            continue
        c = np.linalg.inv(np.column_stack([np.ones(3), r.mesh.nodes[t]]))[1:].T                # gradients of the three hats
        area = 0.5 * abs(np.linalg.det(np.column_stack([np.ones(3), r.mesh.nodes[t]])))
        for hats in ((0.5, 0.5, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5)):
            slope = np.array([(4 * hats[i] - 1) * c[i] for i in range(3)] + [4 * (hats[i] * c[j] + hats[j] * c[i]) for i, j in ((0, 1), (1, 2), (2, 0))])
            grad = u.T @ slope
            e = (grad + grad.T) / 2
            total += area / 3 * (lam * abs(np.trace(e)) ** 2 + 2 * n * np.sum(np.abs(e) ** 2))
    return 0.5 * m.loss * omega * total


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
def test_v7_the_power_is_accounted_for(m):
    r = solve(corner(), m, AIR.at(frequency=367.0), **{**BLOCK, "outward_normal_velocity": {"left": -1.0, "bottom:foam": 0.5j}, "bonded_walls": ("bottom:foam",),
                                                      "sliding_walls": ("right:foam",)})
    assert abs(lost(r) / r.acoustic_input_power_per_depth - 1) <= 1e-10
    assert 0 < r.frame_dissipation_per_depth < r.porous_dissipation_per_depth
    assert abs(r.frame_dissipation_per_depth / strain_loss(r, m, 2 * np.pi * 367.0) - 1) <= 1e-8


@pytest.mark.parametrize("m", [FIBROUS, STIFF])
@pytest.mark.parametrize("frequency", [200.0, 1000.0])
def test_v8_a_corner_block_on_elements_of_half_the_size(m, frequency):
    air = AIR.at(frequency=frequency)
    coarse, half = (solve(mesh, m, air, **BLOCK) for mesh in (corner(), refined(corner())[0]))
    p = half.acoustic_pressure[:len(coarse.acoustic_pressure)]
    assert np.linalg.norm(coarse.acoustic_pressure - p) <= 1e-2 * np.linalg.norm(p)


def test_v9_nothing_new_without_a_moving_frame():
    air = AIR.at(frequency=500.0)
    r = solve(corner(), STIFF, air, rigid(STIFF, air), outward_normal_velocity={"left": -1.0})
    assert r.frame_displacement is None and r.frame_dissipation_per_depth == 0.0


# -- V10: refusals and warnings ----------------------------------------------------------------------------------

@pytest.mark.parametrize("changes,match", [
    (dict(poisson_ratio=0.46), "0 to 0.45"), (dict(poisson_ratio=-0.1), "0 to 0.45"), (dict(mechanical_loss_factor=1.1), "0 to 1"),
    (dict(mechanical_loss_factor=-0.1), "0 to 1"), (dict(frame_youngs_modulus=0.0), "frame_youngs_modulus"), (dict(frame_mass_density=-1.0), "frame_mass_density"),
    (dict(absorber=JohnsonChampouxAllard(**STIFF.foam.arguments(AIR))), "give the density to MovingFrame"), (dict(absorber=None), "JohnsonChampouxAllard")])
def test_v10_materials_refused(changes, match):
    with pytest.raises(ValueError, match=match):
        moving(STIFF, AIR, **changes)


def duct():
    return lined_duct(20 * MM, 4 * MM, 8 * MM, (2, 16), 4)


@pytest.mark.parametrize("changes,match", [
    (dict(bonded_walls=()), r"near \(.*\) m \(tag 'top'\) and is in neither"),
    (dict(sliding_walls=("left:foam",)), "'right:foam'"),
    (dict(sliding_walls=("left:foam", "right:foam", "top")), "given twice"),
    (dict(bonded_walls=("top", "bottom")), "no edge of 'bottom' is a wall beside"),
    (dict(bonded_walls="top"), "sequence of boundary tags"),
    (dict(prescribed_acoustic_pressure={"top": 1.0}), "'top' has a pressure or an impedance"),
    (dict(surface_mass_density={"face": 0.0}), "must be positive"),
    (dict(surface_mass_density={"face": 0.5}, interior_impedances={"face": 100.0}), "is in interior_impedances and in surface_mass_density"),
    (dict(interior_impedances={"face": 100.0}), "goes into surface_mass_density"),
    (dict(interior_impedances={"face": PerforatedPlate(hole_diameter=1e-3, plate_thickness=1e-3, open_area_ratio=0.05, end_resistance_factor=4.0, dynamic_viscosity=AIR.eta,
                                                       porous_contact=True)}), "perforated plate on a moving frame is not modelled"),
    (dict(outward_normal_velocity={"bottom": -1.0, "top": 1.0}, bonded_walls=("top", "left:foam"), sliding_walls=("right:foam",)), "different displacements"),
    (dict(coordinate_system="axisymmetric"), "needs coordinate_system='cartesian'"),
])
def test_v10_solves_refused(changes, match):
    with pytest.raises((TypeError, ValueError), match=match):
        solve(duct(), STIFF, AIR, **{**dict(outward_normal_velocity={"bottom": -1.0}), **SIDES, **changes})


def test_v10_a_sheet_needs_gas_on_its_other_side_and_the_options_a_moving_frame():
    mesh = duct()
    regions = {"gas": rigid(STIFF, AIR), "foam": moving(STIFF, AIR)}
    with pytest.raises(ValueError, match="between a region with a MovingFrame and the gas"):
        solve_boundary_layer_acoustics(mesh, **AIR.arguments(layer=True), porous_regions=regions, surface_mass_density={"face": 0.5},
                                       outward_normal_velocity={"bottom": -1.0}, **SIDES)
    for name, value in (("bonded_walls", ("top",)), ("sliding_walls", ("top",)), ("surface_mass_density", {"face": 0.5})):
        with pytest.raises(ValueError, match=f"{name} belongs to a MovingFrame"):
            solve(mesh, STIFF, AIR, rigid(STIFF, AIR), outward_normal_velocity={"bottom": -1.0}, **{name: value})
    with pytest.raises(ValueError, match="is below the gas's"):
        solve(mesh, STIFF, AIR, moving(STIFF, AIR, frame_mass_density=1.0), outward_normal_velocity={"bottom": -1.0}, **SIDES)
    box = box_mesh(0.02, 0.02, 0.02, 2, 2, 2)
    with pytest.raises(ValueError, match="solve_boundary_layer_acoustics alone"):
        solve_acoustic_pressure_3d(box, frequency=100.0, mass_density=AIR.rho, speed_of_sound=AIR.c, outward_normal_velocity={"x0": -1.0},
                                   porous_regions={box.region_names[0]: moving(STIFF, AIR)})


def test_v10_the_mesh_is_judged_by_the_slowest_wave():
    """At 1000 Hz the shear wave of the fibrous material has 1/|k| = 1.92 mm."""
    air = AIR.at(frequency=1000.0)
    for size, silent in ((1.35 * MM, True), (1.40 * MM, False)):                 # the diagonal is 1.41 times that
        n = 16
        mesh = lined_duct(n * size, 4 * MM, 2 * size, (2, n), 2)
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            solve(mesh, FIBROUS, air, outward_normal_velocity={"bottom": -1.0}, **SIDES)
        assert [w.filename for w in seen] == ([] if silent else [str(Path(__file__).with_name("test_moving_frame.py"))])
        assert silent or "slowest wave in its moving frame" in str(seen[0].message)


@pytest.mark.parametrize("page", ["docs/packages/galerkin/moving_frame.md", "docs/locales/ko/pages/packages/galerkin/moving_frame.md"])
def test_the_documented_example_runs(page, capsys):
    text = (Path(__file__).resolve().parents[2] / page).read_text(encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(re.search(r"```python\n(.*?)```", text, re.S).group(1), {})
    assert re.findall(r"share (0\.\d{3})", capsys.readouterr().out) == ["0.580", "0.285", "0.962"]


def test_the_density_of_the_solid_given_for_the_frames():
    """1100 kg/m^3 for 46 absorbs 0.589 for 0.285 at 367 Hz. The limit, 10^4 kg/m^3 with 0.005 of allowance on the porosity, lies above nickel."""
    def told(make):
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            make()
        return [(w.filename, "the solid of the frame" in str(w.message)) for w in seen]
    foam = STIFF.foam
    limp = lambda density, porosity=foam.phi: JohnsonChampouxAllard(**foam.with_(frame=density, phi=porosity).arguments(AIR))
    frame = lambda density: moving(STIFF, AIR, frame_mass_density=density)
    limit = 1e4 * (1 - foam.phi + 0.005)
    for make in (limp, frame):
        for density, count in ((46.0, 0), (limit * 0.999, 0), (limit * 1.001, 1), (1100.0, 1)):
            assert told(lambda: make(density)) == [(__file__, True)] * count, density
    assert told(lambda: limp(8900 * 0.05, 0.95)) == told(lambda: limp(11.958, 0.9996)) == []       # nickel foam; a very open foam
    with pytest.warns(PorousMaterialWarning, match="1100 is the density of the solid itself, the frame has 33"):
        frame(1100.0)


def test_a_modulus_in_the_wrong_unit_is_named_with_the_mesh():
    with pytest.warns(PorousMaterialWarning, match="check frame_youngs_modulus, 214 Pa"):
        solve(duct(), STIFF, AIR, moving(STIFF, AIR, frame_youngs_modulus=214.0), outward_normal_velocity={"bottom": -1.0}, **SIDES)
