# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``reference_stress``: a stress that keeps its direction, s(t) = f(t) s0, keeps its whole range, in any axes."""
import numpy as np
import pytest

from galerkin.fatigue import basquin_damage, equivalent_stress, reference_stress

F = np.sin(np.arange(48) / 48 * 2 * np.pi)
#: s0, its largest principal stress in magnitude, its von Mises stress
STATES = {"uniaxial": (np.diag([1.0, 0, 0]), 1.0, 1.0),
          "shear": (np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]]), 1.0, 3 ** 0.5),
          "biaxial": (np.diag([1.0, 1.0, 0]), 1.0, 1.0),
          "unequal": (np.diag([1.0, -0.5, 0]), 1.0, 1.75 ** 0.5),
          "hydrostatic": (np.eye(3), 1.0, 0.0)}
TURN, _ = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))


def amplitude(history):
    return np.ptp(history) / 2


@pytest.mark.parametrize("mean", [0.0, 0.3, 1.0, -1.0])
@pytest.mark.parametrize("name", STATES)
def test_the_range_of_a_proportional_stress_is_whole(name, mean):
    state, principal, von_mises = STATES[name]
    stress = 1e8 * (mean + F)[:, None, None] * (TURN @ state @ TURN.T)
    for measure, scale in (("maximum_principal", principal), ("signed_von_mises", von_mises)):
        assert amplitude(reference_stress(stress=stress, measure=measure)) == pytest.approx(1e8 * scale, rel=1e-12, abs=1e-6)


def test_what_the_measures_miss():
    """Closed forms: reversed tension counted by maximum_principal, reversed shear by signed_von_mises, half the range."""
    law = dict(fatigue_strength_coefficient=9e8, fatigue_strength_exponent=-0.1, periodic=True)
    for name, measure in (("uniaxial", "maximum_principal"), ("shear", "signed_von_mises")):
        stress = 1e8 * F[:, None, None] * STATES[name][0]
        read, followed = (f(stress=stress, measure=measure) for f in (equivalent_stress, reference_stress))
        assert amplitude(read) == pytest.approx(amplitude(followed) / 2, rel=1e-12)
        cycles = 1 if name == "uniaxial" else 2                              # both senses of a shear read as two peaks
        ratio = basquin_damage(stress=followed, **law).miner_sum / basquin_damage(stress=read, **law).miner_sum
        assert ratio == pytest.approx(2 ** 10 / cycles, rel=1e-9)


def test_many_points_at_once_and_refusals():
    stress = 1e8 * F[:, None, None, None] * np.stack([STATES[n][0] for n in ("uniaxial", "shear")])
    both = reference_stress(stress=stress, measure="maximum_principal")
    assert both.shape == (48, 2)
    for k in range(2):
        assert np.array_equal(both[:, k], reference_stress(stress=stress[:, k], measure="maximum_principal"))
    with pytest.raises(ValueError, match="measure must be"):
        reference_stress(stress=stress, measure="tresca")
    with pytest.raises(ValueError, match="stress must have shape"):
        reference_stress(stress=np.eye(3), measure="signed_von_mises")
