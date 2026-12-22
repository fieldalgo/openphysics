# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The refusals of the non-Newtonian flow registration (section 5), and the convergence error."""
import numpy as np
import pytest

import non_newtonian_cases as nc
import stokes_cases as cases
import galerkin.non_newtonian as nn

POWER = dict(reference_dynamic_viscosity=1.0, reference_shear_rate=1.0, flow_behavior_index=0.5,
             minimum_dynamic_viscosity=0.01, maximum_dynamic_viscosity=10.0)
CARREAU = dict(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=1.0, flow_behavior_index=0.5)
BINGHAM = dict(plastic_viscosity=1.0, yield_stress=1.0, regularization_time=10.0)


@pytest.mark.parametrize("cls, kwargs, match", [
    (nn.Newtonian, dict(dynamic_viscosity=0.0), "> 0"),
    (nn.Newtonian, dict(dynamic_viscosity=np.nan), "finite"),
    (nn.PowerLaw, {**POWER, "flow_behavior_index": 0.0}, "> 0"),
    (nn.PowerLaw, {**POWER, "flow_behavior_index": -1.0}, "> 0"),
    (nn.PowerLaw, {**POWER, "reference_shear_rate": 0.0}, "> 0"),
    (nn.PowerLaw, {**POWER, "minimum_dynamic_viscosity": 10.0}, "minimum_dynamic_viscosity must be <"),
    (nn.PowerLaw, {**POWER, "minimum_dynamic_viscosity": 0.0}, "> 0"),
    (nn.Carreau, {**CARREAU, "infinite_shear_viscosity": 2.0}, "infinite_shear_viscosity must be <="),
    (nn.Carreau, {**CARREAU, "infinite_shear_viscosity": -1.0}, ">= 0"),
    (nn.Carreau, {**CARREAU, "time_constant": 0.0}, "> 0"),
    (nn.CarreauYasuda, {**CARREAU, "transition_exponent": 0.0}, "> 0"),
    (nn.Cross, {k: v for k, v in CARREAU.items() if k != "flow_behavior_index"} | {"rate_exponent": -0.5}, "> 0"),
    (nn.Bingham, {**BINGHAM, "yield_stress": -1.0}, "> 0"),
    (nn.Bingham, {**BINGHAM, "regularization_time": 0.0}, "> 0"),
    (nn.HerschelBulkley, {**POWER, **{k: v for k, v in BINGHAM.items() if k != "plastic_viscosity"},
                          "maximum_dynamic_viscosity": 0.001}, "minimum_dynamic_viscosity must be <"),
    (nn.ArrheniusShift, dict(activation_temperature=-1.0, reference_temperature=300.0), ">= 0"),
    (nn.ArrheniusShift, dict(activation_temperature=1.0, reference_temperature=0.0), "> 0"),
    (nn.Carreau, {**CARREAU, "arrhenius": "hot"}, "ArrheniusShift"),
])
def test_law_parameters_are_refused(cls, kwargs, match):
    with pytest.raises(ValueError, match=match):
        cls(**kwargs)


def test_missing_parameters_and_text_are_refused():
    with pytest.raises(TypeError):
        nn.Bingham(plastic_viscosity=1.0, yield_stress=1.0)          # no regularization_time: no default
    with pytest.raises(TypeError):
        nn.PowerLaw(reference_dynamic_viscosity=1.0, reference_shear_rate=1.0, flow_behavior_index=0.5,
                    minimum_dynamic_viscosity=0.01)                  # a limit missing
    with pytest.raises(TypeError):
        nn.Newtonian(dynamic_viscosity="1 Pa s")
    with pytest.raises(TypeError):
        nn.Newtonian(1.0)                                            # keyword-only


def _call(**over):
    mesh = nc.channel_mesh(4)
    prescribed, traction = nc.channel_conditions()
    kw = dict(viscosity_model=nn.Carreau(**CARREAU), mass_density=0.0, prescribed_velocity=prescribed,
              traction=traction)
    kw.update(over)
    return nn.solve_non_newtonian_flow(mesh, **kw)


@pytest.mark.parametrize("over, match", [
    (dict(viscosity_model=1.0), "viscosity law"),
    (dict(viscosity_model=object()), "viscosity law"),
    (dict(viscosity_model={"fluid": nn.Carreau(**CARREAU), "other": nn.Carreau(**CARREAU)}), "region"),
    (dict(viscosity_model={"fluid": 1.0}), "must be one of"),
    (dict(temperature=300.0), "no viscosity law carries an Arrhenius shift"),
    (dict(viscosity_model=nn.Carreau(**CARREAU, arrhenius=nn.ArrheniusShift(activation_temperature=1.0,
                                                                            reference_temperature=300.0))),
     "temperature is required"),
    (dict(viscosity_model=nn.Carreau(**CARREAU, arrhenius=nn.ArrheniusShift(activation_temperature=1.0,
                                                                            reference_temperature=300.0)),
          temperature=np.full(36, 300.0)), "arrays of values are not accepted"),
    (dict(viscosity_model=nn.Carreau(**CARREAU, arrhenius=nn.ArrheniusShift(activation_temperature=1.0,
                                                                            reference_temperature=300.0)),
          temperature=-5.0), "finite and > 0"),
    (dict(viscosity_model=nn.Carreau(**CARREAU, arrhenius=nn.ArrheniusShift(activation_temperature=1.0,
                                                                            reference_temperature=300.0)),
          temperature=lambda x, y: np.nan * x), "finite and > 0"),
    (dict(coordinate_system="axisymmetric"), "not offered for non-Newtonian flow"),
    (dict(coordinate_system="polar"), "must be 'cartesian'"),
    (dict(element_order=1), "element_order must be 2"),
    (dict(mass_density=-1.0), "mass_density must be >= 0"),
    (dict(initial_velocity=np.zeros((3, 2))), "initial_velocity must be"),
])
def test_solver_inputs_are_refused(over, match):
    with pytest.raises(ValueError, match=match):
        _call(**over)


def test_a_temperature_array_at_the_quadrature_points_is_refused_before_the_solve(monkeypatch):
    """A (T, 36) array matches the quadrature layout but is refused up front, as a (36,) one: the wall shear stress
    needs T at edge midpoints, which an array cannot give (review finding, post hoc)."""
    calls = []
    monkeypatch.setattr(nn, "_newton", lambda *a, **k: calls.append(1))
    shifted = nn.Carreau(**CARREAU, arrhenius=nn.ArrheniusShift(activation_temperature=1.0, reference_temperature=300.0))
    count = len(nc.channel_mesh(4).triangles)
    with pytest.raises(ValueError, match="arrays of values are not accepted"):
        _call(viscosity_model=shifted, temperature=np.full((count, 36), 300.0))
    assert calls == []


def test_text_inputs_raise_type_error():
    with pytest.raises(TypeError):
        _call(temperature="300 K")
    with pytest.raises(TypeError):
        _call(mass_density="1000")


def test_no_convergence_raises_with_history_and_stages(monkeypatch):
    monkeypatch.setattr(nn, "_NEWTON_STEPS", 1)
    with pytest.raises(nn.NonNewtonianConvergenceError) as info:
        _call(viscosity_model=nn.Bingham(plastic_viscosity=1.0, yield_stress=5.0, regularization_time=100.0))
    err = info.value
    assert isinstance(err, RuntimeError)
    assert len(err.history) >= 1 and all(r > 0 for r in err.history)
    assert err.stages[0].startswith("start:") and len(err.stages) >= 2


def test_the_newtonian_path_refuses_a_temperature():
    mesh = cases.box_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match="no viscosity law carries"):
        nn.solve_non_newtonian_flow(mesh, viscosity_model=nn.Newtonian(dynamic_viscosity=1.0), mass_density=0.0,
                                    prescribed_velocity={"top": (1.0, 0.0), "bottom": (0.0, 0.0)}, temperature=300.0)
