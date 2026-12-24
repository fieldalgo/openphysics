# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.layered_acoustics: layers at an angle, diffuse fields and finite samples, against tests/_support/layered_acoustics_reference.py and
closed limits. The thresholds were fixed before the code (A1 to A7)."""
from pathlib import Path
import re
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_support"))
import layered_acoustics_reference as R  # noqa: E402

from galerkin import layered_acoustics  # noqa: E402
from galerkin.layered_acoustics import AcousticLayer, AcousticSheet, AcousticStack, SampleResolutionWarning  # noqa: E402
from galerkin.perforated_plates import PerforatedPlate, computed_sharp_edge_end_resistance_factor, contact_impedance  # noqa: E402
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard, MovingFrame  # noqa: E402

AIR = dict(mass_density=R.RHO, speed_of_sound=R.C)
RIGHT = np.pi / 2


def material(values):
    porosity, resistivity, tortuosity, viscous, thermal, *frame = values
    return JohnsonChampouxAllard(porosity=porosity, airflow_resistivity=resistivity, tortuosity=tortuosity, viscous_characteristic_length=viscous,
                                 thermal_characteristic_length=thermal, dynamic_viscosity=R.ETA, thermal_conductivity=R.KAPPA, specific_heat_capacity=R.CP,
                                 ambient_temperature=R.T0, frame_mass_density=frame[0] if frame else None)


def stack(*layers):
    return AcousticStack(layers=list(layers), **AIR)


FOAM = AcousticLayer(thickness=0.05, material=material(R.FOAM))
PLATE = AcousticSheet(surface_mass_density=10.0)
WALL = {"air": stack(PLATE, AcousticLayer(thickness=0.1), PLATE), "wool": stack(PLATE, AcousticLayer(thickness=0.1, material=material(R.WOOL)), PLATE)}


def wall(f, cavity, angle):
    plate = R.sheet(-2j * np.pi * f * 10.0)
    return plate @ R.layer(f, R.GAS if cavity == "air" else R.pores(f, *R.WOOL), 0.1, 2 * np.pi * f / R.C * np.sin(angle)) @ plate


def foam(f, angle):
    return R.layer(f, R.pores(f, *R.FOAM), 0.05, 2 * np.pi * f / R.C * np.sin(angle))


# -- A1, A2: angles and averages --------------------------------------------------------------------------------------

@pytest.mark.parametrize("f", [100.0, 200.0, 500.0, 2000.0])
def test_a1_angles_against_transfer_matrices(f):
    for angle in np.radians([0.0, 45.0, 60.0, 78.0, 89.0]):
        for cavity, built in WALL.items():
            assert built.transmission_loss(frequency=f, incidence_angle=angle) == pytest.approx(R.transmission_loss(wall(f, cavity, angle), angle), rel=1e-10)
        assert stack(FOAM).sound_absorption_coefficient(frequency=f, incidence_angle=angle) == pytest.approx(R.absorption(foam(f, angle), angle), rel=1e-10)
        z = foam(f, angle)
        assert stack(FOAM).surface_impedance(frequency=f, incidence_angle=angle) == pytest.approx(z[0, 0] / z[1, 0], rel=1e-10)


@pytest.mark.parametrize("cavity, f, to_78, to_90", [("air", 100, 7.389392, 7.322683), ("wool", 100, 18.441008, 17.521966), ("air", 200, 13.46669, 13.22127),
                                                      ("wool", 200, 40.28233, 37.87062), ("wool", 500, 63.5821, 60.02354)])
def test_a1_diffuse_transmission_loss(cavity, f, to_78, to_90):
    for limit, known in ((np.radians(78.0), to_78), (RIGHT, to_90)):
        value = WALL[cavity].diffuse_transmission_loss(frequency=f, incidence_angle_limit=limit)
        assert 10 ** (-value / 10) == pytest.approx(10 ** (-known / 10), rel=1e-3)


@pytest.mark.parametrize("f, points", [(500.0, 400_000), (2000.0, 2_000_000)])
def test_a1_the_narrow_resonances_of_an_empty_cavity_are_not_stepped_over(f, points):
    """By brute force: 200 directions, as many a table is made with, give 50.6 dB at 2000 Hz; the value is 43.5."""
    s = (np.arange(points) + 0.5) / points * np.sin(np.radians(78.0)) ** 2
    plate, q = -2j * np.pi * f * 10.0, 2 * np.pi * f / R.C * np.sqrt(1 - s)
    z = 2 * np.pi * f * R.RHO / q
    cos, sin = np.cos(q * 0.1), -1j * np.sin(q * 0.1)
    a, b, c = cos + plate * sin / z, (cos + plate * sin / z) * plate + z * sin + plate * cos, sin / z
    share = np.mean(np.abs(2 / (a + b / z + z * c + c * plate + cos)) ** 2)
    assert 10 ** (-WALL["air"].diffuse_transmission_loss(frequency=f, incidence_angle_limit=np.radians(78.0)) / 10) == pytest.approx(share, rel=1e-3)


def test_a1_the_sum_of_the_resonances_between_heavy_plates():
    """50 kg/m^2 at 2000 Hz: an adaptive quadrature alone steps over the peaks and gives 92 dB. Without losses 1/T = 1 + X^2 with X real, so a
    peak at X = 0 adds pi/|dX/ds|, s = sin^2 of the angle; between them next to nothing passes."""
    from scipy.optimize import brentq
    f, top = 2000.0, np.sin(np.radians(78.0)) ** 2

    def x(s):
        angle = np.arcsin(np.sqrt(s))
        plate = R.sheet(-2j * np.pi * f * 50.0)
        m = plate @ R.layer(f, R.GAS, 0.1, 2 * np.pi * f / R.C * np.sin(angle)) @ plate
        z = R.Z0 / np.cos(angle)
        return ((m[0, 1] / z - z * m[1, 0]) / 2j).real
    grid = np.linspace(1e-6, top, 20001)
    at = np.array([x(s) for s in grid])
    roots = [brentq(x, grid[j], grid[j + 1], xtol=1e-15) for j in np.flatnonzero(at[:-1] * at[1:] < 0)]
    known = sum(np.pi / abs((x(r + 1e-7) - x(r - 1e-7)) / 2e-7) for r in roots) / top
    plate = AcousticSheet(surface_mass_density=50.0)
    built = stack(plate, AcousticLayer(thickness=0.1), plate)
    assert 10 ** (-built.diffuse_transmission_loss(frequency=f, incidence_angle_limit=np.radians(78.0)) / 10) == pytest.approx(known, rel=1e-3)


@pytest.mark.parametrize("f, known", [(125.0, 0.1546), (250.0, 0.3920), (500.0, 0.6886), (1000.0, 0.8775)])
def test_a1_diffuse_absorption(f, known):
    x, w = np.polynomial.legendre.leggauss(200)
    angles = (x + 1) * RIGHT / 2
    weights = w * np.sin(2 * angles)
    mean = weights @ [R.absorption(foam(f, t), t) for t in angles] / weights.sum()
    value = stack(FOAM).diffuse_absorption_coefficient(frequency=f, incidence_angle_limit=RIGHT)
    assert value == pytest.approx(mean, rel=1e-3) and value == pytest.approx(known, abs=6e-5)
    assert stack(FOAM).diffuse_absorption_coefficient(frequency=f, incidence_angle_limit=1e-3) == pytest.approx(R.absorption(foam(f, 0.0), 0.0), rel=1e-5)


def test_a2_normal_incidence_is_that_of_the_materials_and_plates():
    f = 700.0
    for made in (material(R.FOAM), DelanyBazleyMiki(airflow_resistivity=18709.0)):
        known = made.surface_impedance(frequency=f, thickness=0.05, **AIR)
        assert stack(AcousticLayer(thickness=0.05, material=made)).surface_impedance(frequency=f, incidence_angle=0.0) == pytest.approx(known, rel=1e-12)
    holes = PerforatedPlate(hole_diameter=2e-3, plate_thickness=1e-3, open_area_ratio=0.05, dynamic_viscosity=R.ETA,
                            end_resistance_factor=computed_sharp_edge_end_resistance_factor)
    gap = 1j * R.Z0 / np.tan(2 * np.pi * f / R.C * 0.03)
    known = holes.transfer_impedance(frequency=f, mass_density=R.RHO) + gap
    assert stack(holes, AcousticLayer(thickness=0.03)).surface_impedance(frequency=f, incidence_angle=0.0) == pytest.approx(known, rel=1e-12)
    with pytest.raises(ValueError, match="porous_contact"):
        stack(holes, FOAM).surface_impedance(frequency=f, incidence_angle=0.0)
    touching = PerforatedPlate(hole_diameter=2e-3, plate_thickness=1e-3, open_area_ratio=0.05, dynamic_viscosity=R.ETA, porous_contact=True,
                               end_resistance_factor=computed_sharp_edge_end_resistance_factor)
    fluid = R.pores(f, *R.FOAM)
    known = (holes.transfer_impedance(frequency=f, mass_density=R.RHO) + contact_impedance(holes, 2 * np.pi * f, R.RHO, fluid[0] - R.RHO, 1)
             + foam(f, 0.0)[0, 0] / foam(f, 0.0)[1, 0])
    assert stack(touching, FOAM).surface_impedance(frequency=f, incidence_angle=0.0) == pytest.approx(known, rel=1e-12)
    cloth = stack(AcousticSheet(specific_acoustic_impedance=400.0, surface_mass_density=0.1), AcousticLayer(thickness=0.03))
    moves = -2j * np.pi * f * 0.1
    assert cloth.surface_impedance(frequency=f, incidence_angle=0.0) == pytest.approx(400 * moves / (400 + moves) + gap, rel=1e-12)


# -- A3, A5, A6, A7: finite samples -----------------------------------------------------------------------------------

def test_a3_a_wide_sample_is_the_endless_one():
    f = 1000.0
    r = stack(FOAM).finite_sample_absorption(frequency=f, width=40 * R.C / f, incidence_angle=0.0)
    known = R.absorption(foam(f, 0.0), 0.0)
    assert r.sound_absorption_coefficient == pytest.approx(known, rel=1e-2) and r.thomasson_sound_absorption_coefficient == pytest.approx(known, rel=1e-2)


def test_a3_a_small_sample_has_the_static_radiation_impedance():
    """0.05 wavelengths: the mean of 1/R over a square of side a is 4 (ln(1 + sqrt 2) + (1 - sqrt 2)/3)/a, and the resistance k^2 a^2/(2 pi)."""
    f, a = 100.0, 0.05 * R.C / 100.0
    cloth, depth = 2 * R.Z0, R.C / f / 4                                   # a gap of a quarter wave: the wall is not felt
    r = stack(AcousticSheet(specific_acoustic_impedance=cloth), AcousticLayer(thickness=depth)).finite_sample_absorption(
        frequency=f, width=a, length=a, incidence_angle=0.0, azimuth_angle=0.0)
    k = 2 * np.pi * f / R.C
    radiates = R.Z0 * (k ** 2 * a ** 2 / (2 * np.pi) - 1j * k * a * 4 * (np.log(1 + np.sqrt(2)) + (1 - np.sqrt(2)) / 3) / (2 * np.pi))
    assert r.sound_absorption_coefficient == pytest.approx(4 * cloth * R.Z0 / abs(cloth + radiates) ** 2, rel=1e-2)


@pytest.mark.parametrize("f, angle", [(250.0, 0.0), (250.0, 75.0), (1000.0, 0.0), (1000.0, 75.0)])
def test_a5_a_bulk_reacting_strip_without_modes(f, angle):
    coarse, fine = (R.strip_without_modes(f, 1.0, np.radians(angle), R.pores(f, *R.FOAM), 0.05, n) for n in (80, 160))
    r = stack(FOAM).finite_sample_absorption(frequency=f, width=1.0, incidence_angle=np.radians(angle))
    assert r.sound_absorption_coefficient == pytest.approx((4 * fine - coarse) / 3, rel=1e-3)
    assert r.relative_error_estimate <= 3e-3                               # A6


@pytest.mark.parametrize("f, values", [(250.0, (0.41871, 0.64476, 1.88326)), (500.0, (0.75147, 1.40135, 4.51513)), (1000.0, (1.02597, 1.22234, 4.08987))])
def test_a1_a_narrow_strip(f, values):
    """0.3 m wide at 0, 45 and 75 degrees: the reference has 80 modes of a separate code."""
    for angle, known in zip(np.radians([0.0, 45.0, 75.0]), values):
        assert stack(FOAM).finite_sample_absorption(frequency=f, width=0.3, incidence_angle=angle).sound_absorption_coefficient == pytest.approx(known, rel=1e-3)


#: modal value and Thomasson's estimate of the separate code, 50 mm of foam in a diffuse field
SAMPLES = {(0.6, 0.6, 250.0): (1.02786, 1.01633), (0.6, 0.6, 500.0): (2.07512, 1.88207), (0.6, 0.6, 1000.0): (1.67505, 1.51446),
           (1.0, 1.2, 250.0): (0.97989, 0.93874), (1.0, 1.2, 500.0): (1.64884, 1.45084), (1.0, 1.2, 1000.0): (1.33930, 1.21554),
           (3.0, 3.6, 250.0): (0.83104, 0.75094), (3.0, 3.6, 500.0): (1.08212, 0.95143)}


@pytest.mark.parametrize("width, length, f", list(SAMPLES))
def test_a1_a_rectangle_in_a_diffuse_field(width, length, f):
    modal, estimate = SAMPLES[width, length, f]
    r = stack(FOAM).diffuse_finite_sample_absorption(frequency=f, width=width, length=length)
    assert r.sound_absorption_coefficient == pytest.approx(modal, rel=1e-3) and r.thomasson_sound_absorption_coefficient == pytest.approx(estimate, rel=1e-3)
    assert r.relative_error_estimate <= 3e-3 and r.units["sound_absorption_coefficient"] == "1"


@pytest.mark.parametrize("filling, f, width, length, angle, azimuth", [
    ("foam", 800.0, 0.45, 0.35, 1.0, 0.5),                                 # fixed before anybody had run it
    ("foam", 500.0, 0.6, 0.6, 0.5, 0.3), ("foam", 500.0, 0.3, 0.5, 1.2, 1.0), ("foam", 1000.0, 0.4, 0.3, 1.4, 0.7),
    ("cloth", 500.0, 0.6, 0.6, 0.5, 0.3), ("cloth", 250.0, 0.6, 0.4, 0.0, 0.0), ("cloth", 1000.0, 0.4, 0.3, 1.4, 0.7)])
def test_a8_a_rectangle_by_collocation(filling, f, width, length, angle, azimuth):
    """The independent reviewer's route, 24 by 24 cells; ``cloth``: 400 Pa s/m and 0.3 kg/m^2 on 40 mm of wool and 50 mm of gas."""
    wool = (0.98, 10000.0, 1.05, 100e-6, 200e-6)
    if filling == "foam":
        built, layers = stack(FOAM), [(R.pores(f, *R.FOAM), 0.05)]
    else:
        moves = -2j * np.pi * f * 0.3
        built = stack(AcousticSheet(specific_acoustic_impedance=400.0, surface_mass_density=0.3), AcousticLayer(thickness=0.04, material=material(wool)),
                      AcousticLayer(thickness=0.05))
        layers = [400 * moves / (400 + moves), (R.pores(f, *wool), 0.04), (R.GAS, 0.05)]
    r = built.finite_sample_absorption(frequency=f, width=width, length=length, incidence_angle=angle, azimuth_angle=azimuth)
    assert r.sound_absorption_coefficient == pytest.approx(R.rectangle_by_collocation(layers, f, width, length, angle, azimuth, 24), rel=2e-3)


@pytest.mark.parametrize("width, length, f", [(1.0, 1.2, 340.0), (1.2, 1.0, 340.0), (1.0, 1.0, 170.0), (0.5, None, 340.0)])
def test_a_half_wave_that_fits_the_sample_exactly(width, length, f):
    """A cloth on gas on the hard wall: that mode runs along the wall and does not move the gas across it. The value is the limit from both sides."""
    built = AcousticStack(layers=[AcousticSheet(specific_acoustic_impedance=400.0), AcousticLayer(thickness=0.1)], mass_density=1.2, speed_of_sound=340.0)

    def values(at):
        size = dict(frequency=at, width=width, length=length)
        found = [built.finite_sample_absorption(**size, incidence_angle=0.7, azimuth_angle=None if length is None else 0.4)]
        found += [] if length is None else [built.diffuse_finite_sample_absorption(**size)]
        return np.array([(r.sound_absorption_coefficient, r.thomasson_sound_absorption_coefficient) for r in found])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        below, fit, above = values(f * (1 - 1e-7)), values(f), values(f * (1 + 1e-7))
    np.testing.assert_allclose(fit, below, rtol=1e-5)
    np.testing.assert_allclose(fit, above, rtol=1e-5)
    assert np.all(fit > 0.1)


def test_a_layer_whose_face_has_no_pressure_or_no_motion():
    """Gas alone on the wall: a quarter wave deep its face has no pressure, half a wave deep no motion. A cloth before it takes the known shares."""
    f = 850.0
    air = dict(mass_density=1.2, speed_of_sound=340.0)
    quarter, half = (AcousticStack(layers=[AcousticSheet(specific_acoustic_impedance=408.0), AcousticLayer(thickness=t)], **air) for t in (0.1, 0.2))
    assert quarter.sound_absorption_coefficient(frequency=f, incidence_angle=0.0) == pytest.approx(1.0, abs=1e-12)
    assert half.sound_absorption_coefficient(frequency=f, incidence_angle=0.0) == pytest.approx(0.0, abs=1e-12)
    bare = AcousticStack(layers=[AcousticLayer(thickness=0.1)], **air)
    assert abs(bare.surface_impedance(frequency=f, incidence_angle=0.0)) <= 1e-9 * 408
    r = bare.finite_sample_absorption(frequency=f, width=0.5, length=0.4, incidence_angle=0.3, azimuth_angle=0.2)
    assert abs(r.sound_absorption_coefficient) <= 1e-9


def test_a7_the_held_out_sample():
    """Its data were fixed before the code, and the reference was run after the code was done: cloth, wool, gap; 0.90 by 0.45 m, 630 Hz."""
    built = stack(AcousticSheet(specific_acoustic_impedance=200.0), AcousticLayer(thickness=0.03, material=material((0.95, 25000.0, 1.2, 60e-6, 130e-6))),
                  AcousticLayer(thickness=0.02))
    size = dict(frequency=630.0, width=0.90, length=0.45)
    found = [built.finite_sample_absorption(**size, incidence_angle=np.radians(a), azimuth_angle=np.radians(b)) for a, b in ((0, 0), (50, 20))]
    found.append(built.diffuse_finite_sample_absorption(**size))
    for r, modal, estimate in zip(found, (0.8177077, 1.1212107, 1.6376262), (0.7882281, 1.0811662, 1.5952323)):
        assert r.sound_absorption_coefficient == pytest.approx(modal, rel=1e-3) and r.thomasson_sound_absorption_coefficient == pytest.approx(estimate, rel=1e-3)
    turned = built.finite_sample_absorption(frequency=630.0, width=0.45, length=0.90, incidence_angle=np.radians(50), azimuth_angle=np.radians(70))
    assert turned.sound_absorption_coefficient == pytest.approx(found[1].sound_absorption_coefficient, rel=1e-10)
    assert found[1].sound_absorption_coefficient != pytest.approx(
        built.finite_sample_absorption(**size, incidence_angle=np.radians(50), azimuth_angle=np.radians(70)).sound_absorption_coefficient, rel=1e-3)


def test_a6_a_value_that_has_not_settled_says_so(monkeypatch):
    monkeypatch.setattr(layered_acoustics, "SAMPLE_TOLERANCE", 1e-9)
    with pytest.warns(SampleResolutionWarning, match="has not settled"):
        stack(FOAM).finite_sample_absorption(frequency=250.0, width=0.3, incidence_angle=1.0)


# -- A4: power ----------------------------------------------------------------------------------------------------------

def test_a4_no_power_is_lost_or_made_in_a_lossless_stack():
    built = stack(PLATE, AcousticLayer(thickness=0.07), AcousticSheet(surface_mass_density=4.0, coincidence_frequency=2500.0, mechanical_loss_factor=0.0),
                  AcousticLayer(thickness=0.03), PLATE)
    for f in (90.0, 400.0, 3000.0):
        for angle in np.radians([0.0, 30.0, 70.0]):
            matrix = built._at(f)
            a, b, c, d, scale = (x[0] for x in matrix(2 * np.pi * f / R.C * np.sin(angle)))
            z = R.Z0 / np.cos(angle)
            seen = (a * z + b) / (c * z + d)
            sent = 10 ** (-built.transmission_loss(frequency=f, incidence_angle=angle) / 10)
            assert scale == 0 and abs(abs((seen - z) / (seen + z)) ** 2 + sent - 1) <= 1e-12


def test_a4_one_plate_follows_the_mass_law_and_its_coincidence():
    for f in (100.0, 1000.0):
        for angle in np.radians([0.0, 60.0]):
            known = 10 * np.log10(1 + (2 * np.pi * f * 10.0 * np.cos(angle) / (2 * R.Z0)) ** 2)
            assert stack(PLATE).transmission_loss(frequency=f, incidence_angle=angle) == pytest.approx(known, rel=1e-12)
    bends = stack(AcousticSheet(surface_mass_density=10.0, coincidence_frequency=2500.0, mechanical_loss_factor=0.0))
    angle = np.arcsin(np.sqrt(2500.0 / 4000.0))                            # f sin^2 = the coincidence frequency
    assert bends.transmission_loss(frequency=4000.0, incidence_angle=angle) == pytest.approx(0.0, abs=1e-9)
    assert bends.transmission_loss(frequency=4000.0, incidence_angle=0.0) == pytest.approx(stack(PLATE).transmission_loss(frequency=4000.0, incidence_angle=0.0), rel=1e-12)


@pytest.mark.parametrize("angle", [0.0, 60.0])
def test_a4_the_resonance_of_two_masses_on_the_air_between(angle):
    angle = np.radians(angle)
    light = stack(PLATE, AcousticLayer(thickness=0.02), PLATE)
    known = np.sqrt(2 * R.RHO * R.C ** 2 / (10.0 * 0.02)) / (2 * np.pi) / np.cos(angle)
    f = np.linspace(0.9, 1.1, 2001) * known
    assert f[np.argmin([light.transmission_loss(frequency=x, incidence_angle=angle) for x in f])] == pytest.approx(known, rel=1e-2)


def test_a_thick_layer_does_not_overflow():
    wool = material(R.WOOL)
    loss = [stack(AcousticLayer(thickness=t, material=wool)).transmission_loss(frequency=4000.0, incidence_angle=0.3) for t in (10.0, 20.0, 40.0)]
    assert np.all(np.isfinite(loss)) and loss[2] - loss[1] == pytest.approx(2 * (loss[1] - loss[0]), rel=1e-9) and loss[2] > 5000


# -- refusals ---------------------------------------------------------------------------------------------------------

def test_what_is_refused():
    built = stack(FOAM)
    for call, words in (
            (lambda: AcousticLayer(thickness=0.05, material=MovingFrame(absorber=material(R.FOAM), frame_mass_density=46.0, frame_youngs_modulus=2e5, poisson_ratio=0.3, mechanical_loss_factor=0.1)),
             "MovingFrame is not covered"),
            (lambda: AcousticSheet(), "needs specific_acoustic_impedance, surface_mass_density or both"),
            (lambda: AcousticSheet(specific_acoustic_impedance=-1.0), "nonnegative real part"),
            (lambda: AcousticSheet(surface_mass_density=1.0, coincidence_frequency=2e3), "come together"),
            (lambda: AcousticSheet(specific_acoustic_impedance=1.0, coincidence_frequency=2e3, mechanical_loss_factor=0.1), "needs its surface_mass_density"),
            (lambda: stack(), "layers must be a list"),
            (lambda: stack(FOAM, 400.0), "layers must be a list"),
            (lambda: stack(FOAM, PLATE).surface_impedance(frequency=100.0, incidence_angle=0.0), "last of layers must be an AcousticLayer"),
            (lambda: built.sound_absorption_coefficient(frequency=100.0, incidence_angle=45.0), "in radians"),
            (lambda: built.diffuse_absorption_coefficient(frequency=100.0, incidence_angle_limit=78.0), "in radians"),
            (lambda: built.finite_sample_absorption(frequency=100.0, width=1.0, incidence_angle=0.0, azimuth_angle=0.0), "neither for an endless strip"),
            (lambda: built.finite_sample_absorption(frequency=100.0, width=1.0, length=1.0, incidence_angle=0.0), "give azimuth_angle"),
            (lambda: built.diffuse_finite_sample_absorption(frequency=5000.0, width=3.0, length=3.6), "modes, above")):
        with pytest.raises(ValueError, match=words):
            call()


def test_an_average_that_does_not_converge_is_refused(monkeypatch):
    monkeypatch.setattr(layered_acoustics, "AVERAGE_TOLERANCE", 1e-18)
    with pytest.raises(ValueError, match="did not converge"):
        stack(FOAM).diffuse_absorption_coefficient(frequency=500.0, incidence_angle_limit=1.0)


@pytest.mark.parametrize("page", ["docs/packages/galerkin/layered_acoustics.md", "docs/locales/ko/pages/packages/galerkin/layered_acoustics.md"])
def test_the_documented_example_runs(page, capsys):
    text = (Path(__file__).resolve().parents[2] / page).read_text(encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec(re.search(r"```python\n(.*?)```", text, re.S).group(1), {})
    assert re.findall(r"(\d\.\d{2}|\d+ dB)$", capsys.readouterr().out, re.M) == ["0.63", "0.69", "1.65", "13 dB", "40 dB"]
