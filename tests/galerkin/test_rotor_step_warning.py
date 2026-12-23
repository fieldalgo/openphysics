# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warning for a rotor that jumps: R1 held or rounded rotations warn, R2 changing speeds do not, R3 the condition
against the error of the induced voltage over 520 motions rounded to whole pitches. The results are not changed."""
import warnings

import numpy as np
import pytest
import rotating_machine_cases as c
from galerkin import rotating_machine as rm

JUMPS = {"1 of 2": [1, 0], "1 of 4": [1, 0, 0, 0], "1 of 8": [0]*7 + [1], "3 of 4": [1, 1, 1, 0],
         "9 of 10": [1]*9 + [0], "2, 1": [2, 1], "2, 2, 1": [2, 2, 1], "8, 0": [8, 0]}
MOTIONS = {"steady": [1]*40, "steady, 8": [8]*40, "3, 2": [3, 2]*20, "5, 4": [5, 4]*20,
           "speeds": np.repeat([1, 2, 5], 20),
           "ramp": np.arange(20), "stop and go": [1]*48 + [0]*60 + [1]*48, "short stop": [3]*3 + [0]*2 + [3]*3,
           "reversal": [1]*20 + [-1]*20, "slow reversal": [2, 1, 1, 0, -1, -1, -2], "standing": [0]*20,
           "start late": [0]*9 + [2]*9, "two steps": [1, 0]}


def _warns(turned):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        rm._warn_jumps(np.r_[0, np.cumsum(turned)], 0.01)
    assert len(caught) <= 1 and all(w.category is rm.RotorStepWarning for w in caught)
    return bool(caught)


@pytest.mark.parametrize("sense", [1, -1])
def test_r1_r2_patterns(sense):
    assert {name: _warns(sense*np.tile(p, 10)) for name, p in JUMPS.items()} == dict.fromkeys(JUMPS, True)
    assert {name: _warns(sense*np.asarray(p)) for name, p in MOTIONS.items()} == dict.fromkeys(MOTIONS, False)


def _run(pattern, steps=8, **more):
    rotor, stator = c.sl_meshes(96)
    angle = 2*np.pi/96*np.r_[0, np.cumsum(np.resize(pattern, steps))]
    return rm.solve_rotating_machine(
        rotor, stator, time=np.arange(steps + 1)*1e-4, rotor_angle=angle,
        relative_permeability=c.SL_MU, length=c.LENGTH, integration_annulus_radii=(24*c.MM, 26*c.MM),
        permanent_magnet=c.SL_MAGNET, prescribed_magnetic_vector_potential=c.WALLS, **more)


def test_r1_r2_the_solver():
    with pytest.warns(rm.RotorStepWarning, match=r"by 0, 1 and 0 pitches in steps 2 to 4 .* 2 such jumps") as caught:
        _run([0, 0, 1, 0], windings=c.SL_WINDING)
    assert len(caught) == 1 and caught[0].filename == __file__
    with warnings.catch_warnings():
        warnings.simplefilter("error", rm.RotorStepWarning)
        _run([1], windings=c.SL_WINDING)
        _run([1, 0])                                                   # no winding, no conductor: nothing is induced


def _voltage(theta):
    """BDF2 rate of sin(2 theta), per step."""
    e = np.sin(2*theta)
    return 1.5*e[2:] - 2*e[1:-1] + 0.5*e[:-2]


def test_r3_the_condition_against_the_error(record_property):
    s, steps, rng = np.linspace(0, 1, 401), 400, np.random.default_rng(1)
    ramp = np.clip(3*s, 0, 1)
    profiles = [1 + 0*s, s, (1 + s)/2, ramp**2*(3 - 2*ramp), np.clip(np.minimum(4*s, 4*(1 - s)), 0, 1),
                np.clip(np.abs(8*s - 4) - 1, 0, 1), np.clip(4 - 8*s, -1, 1), 1 + 0.2*np.sin(20*s)]
    errors = {True: [], False: []}
    for peak in (0.3, 0.5, 0.8, 1, 1.3, 1.7, 2, 2.3, 3, 4.6, 8, 8.3, 20.5):
        for profile in profiles:
            for _ in range(5):
                v = peak*profile
                angle = np.r_[0, np.cumsum((v[1:] + v[:-1])/2)] + rng.random()
                turned = np.diff(np.rint(angle).astype(int))
                exact = _voltage(2*np.pi/384*angle)
                jumped = _voltage(2*np.pi/384*np.r_[0, np.cumsum(turned)] + 2*np.pi/384*np.rint(angle[0]))
                errors[_warns(turned)].append(np.max(np.abs(jumped - exact))/np.max(np.abs(exact)))
    assert len(turned) == steps and len(errors[True]) + len(errors[False]) == 520
    row = {"warned": len(errors[True]), "smallest": float(min(errors[True])),
           "largest without": float(max(errors[False]))}
    record_property("r3", row)
    assert row["smallest"] >= 0.4 and row["largest without"] <= 0.75, row
