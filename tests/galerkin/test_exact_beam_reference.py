# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The geometrically exact beam of tests/_support/exact_beam.py against closed forms, before it judges anything."""
import numpy as np
from scipy import optimize, special

import rotating_cases as R
from exact_beam import CLAMP, ExactBeam

STEEL = dict(young=R.E, poisson=R.NU, density=R.RHO)


def bent_blade(elements):
    beam = ExactBeam(length=0.2, width=0.015, depth=0.01, elements=elements, **STEEL)
    spin = 3000.0 * np.array([1.0, 0, 1.0]) / np.sqrt(2)
    tip = beam.settle(CLAMP, spin=spin, steps=10)
    return tip, beam.omega(CLAMP, 4, spin=spin)


def test_twice_the_elements_change_nothing():
    (tip, omega), (fine_tip, fine_omega) = bent_blade(6), bent_blade(12)
    assert np.linalg.norm(fine_tip) > 0.05 * 0.2
    assert np.linalg.norm(tip - fine_tip) <= 1e-6 * np.linalg.norm(fine_tip)
    assert np.max(np.abs(omega / fine_omega - 1)) <= 1e-6


def test_the_elastica_under_an_end_force():
    """Elliptic integrals for an inextensible cantilever with a force that keeps its direction (Bisshopp, Drucker)."""
    beam = ExactBeam(length=1.0, width=0.01, depth=0.01, elements=12, stiff=1e4, **STEEL)
    bending, load = beam.cm[1], 3.0                                    # P L^2 / (E I)

    def parts(angle):
        m = (1 + np.sin(angle)) / 2
        phi = np.arcsin(1 / np.sqrt(2 * m))
        return (special.ellipk(m) - special.ellipkinc(phi, m), special.ellipe(m) - special.ellipeinc(phi, m))

    angle = optimize.brentq(lambda a: parts(a)[0] - np.sqrt(load), 1e-6, np.pi / 2 - 1e-6, xtol=1e-15)
    first, second = parts(angle)
    down, along = 1 - 2 * second / first, np.sqrt(2 * np.sin(angle)) / np.sqrt(load)
    tip = beam.settle(CLAMP, tip_force=(0, 0, load * bending))
    assert abs(tip[2] - down) <= 1e-6 and abs(1 + tip[0] - along) <= 1e-6


def test_without_bending_it_is_the_blade_and_the_gyroscopic_shaft():
    length = 0.2
    scale = np.sqrt(R.E * 0.01 ** 2 / 12 / R.RHO) / length ** 2
    beam = ExactBeam(length=length, width=0.01, depth=0.01, elements=6, stiff=1e4, **STEEL)
    beam.spin = beam.spin * 1e-6                                           # neither shear nor rotary inertia
    spin = (0, 0, 5 * scale)
    beam.settle(CLAMP, spin=spin)
    flap = R.blade_omega(5)[0]
    ours = np.sort(beam.omega(CLAMP, 2, spin=spin).real) / scale
    np.testing.assert_allclose(ours, [np.sqrt(flap ** 2 - 25), flap], rtol=1e-3)

    shaft = ExactBeam(length=0.1, width=0.01, depth=0.01, elements=6, **STEEL)
    last, middle = 6 * (len(shaft.s) - 1), 6 * (len(shaft.s) // 2)
    held = [1, 2, 3, last + 1, last + 2, middle]                             # pinned; one twist and one slide held
    speed = 0.8 * R.fixed_frame_shaft_omega(0.1, 1, 0.0)[2]
    reference = np.sort(np.abs(R.fixed_frame_shaft_omega(0.1, 1, speed)[1:3] - speed))
    ours = np.sort(shaft.omega(held, 2, spin=(speed, 0, 0)).real)
    np.testing.assert_allclose(ours, reference, rtol=1e-3)


def test_its_critical_speeds_are_those_of_the_pinned_shaft():
    """Closed form for each bending plane of a b x 1.2 b bar, and the zero of its frequency for a clamped one."""
    shaft = ExactBeam(length=0.1, width=0.01, depth=0.012, elements=4, **STEEL)
    last, middle = 6 * (len(shaft.s) - 1), 6 * (len(shaft.s) // 2)
    held = [1, 2, 3, last + 1, last + 2, middle]
    reference = [R.shaft_critical_speed(0.1, 1, 0.01, 0.012, plane) for plane in (0, 1)]
    ours = shaft.critical_speeds(held, (1, 0, 0), 2, highest=2e4)
    np.testing.assert_allclose(ours, reference, rtol=1e-6)

    overhung = ExactBeam(length=0.1, width=0.01, depth=0.01, elements=4, young=R.E, poisson=0.0, density=R.RHO)
    critical = overhung.critical_speeds(CLAMP, (1, 0, 0), 1, highest=8e3)[0]
    overhung.settle(CLAMP, spin=(critical * (1 - 1e-6), 0, 0), steps=1)
    lowest = overhung.omega(CLAMP, 1, spin=(critical * (1 - 1e-6), 0, 0))[0]
    assert abs(lowest) <= 1e-5 * critical
