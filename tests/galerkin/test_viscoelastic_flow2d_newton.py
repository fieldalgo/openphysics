# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V5 of the viscoelastic-flow registration: the Newton matrix against central differences of the residual.

On random states of the channel strip (ny = 4, inflow and traction boundaries, so every term is present) with Psi
of distinct, nearly equal (separation 1e-8) and equal eigenvalues, J w is compared with
(R(x + t w) - R(x - t w)) / (2 t) for t = 10^-k, k = 3..9, tau_s frozen at x (the residual the matrix is exact for).
The error of a step is the largest over the parts (momentum, continuity, constitutive, G projection) of
max |difference| / max |J w| in that part; the smallest over the ladder must be <= 1e-6, for Oldroyd-B and Giesekus,
rho = 0 and 10. Convergence rates are reported, not gated (test_newton_rates_are_reported).
"""
import numpy as np
import pytest

import viscoelastic_flow2d_cases as vc
import galerkin._viscoelastic_flow2d as engine
import galerkin._viscoelastic_flow2d_inputs as vi
import galerkin.viscoelastic_flow2d as ve

KINDS = ("distinct", "nearly_equal", "equal")


def _system(model, rho):
    case = vc.Channel(2.0)
    mesh = vc.channel_mesh(4)
    prescribed, traction = case.conditions()
    inflow = ve.channel_inflow_conformation(ve.OldroydB(polymer_viscosity=0.41, relaxation_time=1.0),
                                            solvent_viscosity=0.59, width=1.0, mean_velocity=case.flow_rate())
    flow, record, eta_s, _rho, inflow_data = vi.prepare(
        mesh, model_record=model, model_classes=(ve.OldroydB, ve.Giesekus), solvent_viscosity=0.59,
        mass_density=rho, prescribed_velocity=prescribed, traction=traction, body_force_density=None,
        inflow_conformation={"left": inflow}, element_order=2, coordinate_system="cartesian")
    return engine.System(flow, eta_s, record.polymer_viscosity, record.mobility_factor, inflow_data)


def _state(system, kind, rng):
    n1 = system.n1
    x = rng.normal(size=system.size)
    if kind == "distinct":
        psi = rng.normal(size=(n1, 3)) * 0.7
    else:
        level = rng.normal(size=(n1, 1)) * 0.7
        psi = np.concatenate([level, np.zeros((n1, 1)), level], axis=1)
        if kind == "nearly_equal":
            psi = psi + 1e-8 * rng.normal(size=(n1, 3))
    x[system.o_s:system.o_g] = psi.T.ravel()
    return x


def _parts(system):
    parts = [slice(0, 2 * system.n2), slice(system.o_p, system.o_s), slice(system.o_s, system.o_g),
             slice(system.o_g, system.o_m)]
    return parts


def _ladder_error(system, model, x, w):
    tau_s = system.supg(x, model.lam)
    Jw = system.jacobian(x, model, tau_s) @ w
    best = np.inf
    for k in range(3, 10):
        t = 10.0 ** -k
        central = (system.residual(x + t * w, model, tau_s) - system.residual(x - t * w, model, tau_s)) / (2 * t)
        err = max(float(np.max(np.abs(central[p] - Jw[p]))) / max(float(np.max(np.abs(Jw[p]))), 1e-300)
                  for p in _parts(system))
        best = min(best, err)
    return best


MODELS = {"oldroyd_b": ve.OldroydB(polymer_viscosity=0.41, relaxation_time=1.0),
          "giesekus": ve.Giesekus(polymer_viscosity=0.41, relaxation_time=1.0, mobility_factor=0.3)}


@pytest.mark.parametrize("rho", [0.0, 10.0], ids=["rho0", "rho10"])
@pytest.mark.parametrize("name", list(MODELS))
def test_v5_newton_matrix_against_central_differences(name, rho, record_property):
    record = MODELS[name]
    system = _system(record, rho)
    model = engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    rng = np.random.default_rng(5)
    errors = {}
    for kind in KINDS:
        x = _state(system, kind, rng)
        w = rng.normal(size=system.size)
        errors[kind] = _ladder_error(system, model, x, w)
    record_property("smallest_relative_errors", errors)
    print("V5", name, rho, errors)
    assert max(errors.values()) <= 1e-6, errors


def test_newton_rates_are_reported(record_property):
    """Not gated: the normalized residuals of the Oldroyd-B channel at Wi 2 (ny = 16), stage by stage."""
    case = vc.Channel(2.0)
    mesh = vc.channel_mesh(16)
    prescribed, traction = case.conditions()
    model = ve.OldroydB(polymer_viscosity=case.eta_p, relaxation_time=1.0)
    inflow = ve.channel_inflow_conformation(model, solvent_viscosity=case.eta_s, width=1.0,
                                            mean_velocity=case.flow_rate())
    result = ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=case.eta_s, mass_density=0.0,
                                        prescribed_velocity=prescribed, traction=traction,
                                        inflow_conformation={"left": inflow})
    history = np.array(result.newton_residuals)
    rates = np.log(history[1:]) / np.log(history[:-1])
    record_property("newton_residuals", list(history))
    print("Newton residuals", ["%.1e" % r for r in history])
    assert result.continuation == (0.25, 0.5, 0.75, 1.0) and np.all(np.isfinite(rates))
