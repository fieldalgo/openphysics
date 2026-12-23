# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The model records of galerkin.viscoelastic_flow2d and their input checks (registration section 5): Oldroyd-B and
Giesekus take positive finite SI scalars, Giesekus alpha <= 1/2, and text quantities and JAX/PyTorch values are
refused like the other flow solvers' inputs."""
import dataclasses

import numpy as np
import pytest

from galerkin.viscoelastic_flow2d import MAXIMUM_MOBILITY_FACTOR, Giesekus, OldroydB, ViscoelasticConvergenceError


def test_records_hold_floats_and_are_frozen():
    model = Giesekus(polymer_viscosity=np.float32(0.41), relaxation_time=2, mobility_factor=0.3)
    assert type(model.polymer_viscosity) is float and model.relaxation_time == 2.0
    with pytest.raises(dataclasses.FrozenInstanceError):
        model.relaxation_time = 1.0
    assert OldroydB(polymer_viscosity=0.41, relaxation_time=0.3).mobility_factor == 0.0


@pytest.mark.parametrize("name", ["polymer_viscosity", "relaxation_time"])
@pytest.mark.parametrize("value", [0.0, -1.0, np.inf, np.nan], ids=["zero", "negative", "inf", "nan"])
def test_oldroyd_b_refuses_nonpositive_or_nonfinite(name, value):
    kwargs = {"polymer_viscosity": 1.0, "relaxation_time": 1.0, name: value}
    with pytest.raises(ValueError, match=name):
        OldroydB(**kwargs)


@pytest.mark.parametrize("value", [0.0, -0.1, 0.5 + 1e-12, 1.0], ids=["zero", "negative", "just_above", "one"])
def test_giesekus_mobility_factor_range(value):
    with pytest.raises(ValueError, match="mobility_factor"):
        Giesekus(polymer_viscosity=1.0, relaxation_time=1.0, mobility_factor=value)


def test_giesekus_accepts_the_bound():
    assert Giesekus(polymer_viscosity=1.0, relaxation_time=1.0,
                    mobility_factor=MAXIMUM_MOBILITY_FACTOR).mobility_factor == 0.5


@pytest.mark.parametrize("value", ["1 Pa*s", True, np.array([1.0, 2.0]), None],
                         ids=["text", "bool", "array", "none"])
def test_refuses_non_scalars(value):
    with pytest.raises((TypeError, ValueError)):
        OldroydB(polymer_viscosity=value, relaxation_time=1.0)


def test_text_quantity_is_a_type_error():
    with pytest.raises(TypeError, match="SI numbers only"):
        OldroydB(polymer_viscosity="0.41 Pa*s", relaxation_time=1.0)


def test_positional_arguments_are_refused():
    with pytest.raises(TypeError):
        OldroydB(1.0, 1.0)


def test_convergence_error_carries_its_record():
    error = ViscoelasticConvergenceError("message", [1e-2, np.float64(1e-3)], [0.25, 0.5], np.float64(0.25))
    assert error.history == (1e-2, 1e-3) and error.stages == (0.25, 0.5)
    assert type(error.last_converged_relaxation_time) is float
    assert ViscoelasticConvergenceError("m", [], [], None).last_converged_relaxation_time is None
