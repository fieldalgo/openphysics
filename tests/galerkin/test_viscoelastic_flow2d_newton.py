# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V5 of the viscoelastic-flow registration: the Newton matrix against central differences of the residual.

On random states of the channel strip (ny = 4, inflow and traction boundaries, so every term is present) with Psi
of distinct, nearly equal (separation 1e-8) and equal eigenvalues, J w is compared with
(R(x + t w) - R(x - t w)) / (2 t) for t = 10^-k, k = 3..9, tau_s frozen at x (the residual the matrix is exact for).
The error of a step is the largest over the parts (momentum, continuity, constitutive, G projection) of
max |difference| / max |J w| in that part; the smallest over the ladder must be <= 1e-6, for Oldroyd-B and Giesekus,
rho = 0 and 10. Convergence rates are reported, not gated (test_newton_rates_are_reported).

Beside V5: the nested-dissection solve of large systems, here forced on small ones, gives the step of SuperLU's own
order with partial pivoting, and that order answers when the first one is refused.
"""
import numpy as np
import pytest
import scipy.sparse as sp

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


def _cavity():
    """A lid-driven cavity: enclosed, so the system has the multiplier of the mean pressure."""
    mesh = vc.channel_mesh(6)
    low, high = mesh.nodes[:, 0].min(), mesh.nodes[:, 0].max()

    def lid(x, y):                                                             # at rest at both corners
        return np.stack([4 * (x - low) * (high - x) / (high - low) ** 2, 0 * x], axis=-1)

    prescribed = {tag: lid if tag == "top" else (0.0, 0.0) for tag in mesh.boundary}
    flow, record, eta_s, _rho, inflow = vi.prepare(
        mesh, model_record=MODELS["oldroyd_b"], model_classes=(ve.OldroydB, ve.Giesekus), solvent_viscosity=0.59,
        mass_density=10.0, prescribed_velocity=prescribed, traction=None, body_force_density=None,
        inflow_conformation=None, element_order=2, coordinate_system="cartesian")
    return engine.System(flow, eta_s, record.polymer_viscosity, record.mobility_factor, inflow)


@pytest.mark.parametrize("case", ["creeping", "inertia", "enclosed"])
def test_the_dissected_step_is_the_pivoted_one(case, monkeypatch):
    record = MODELS["giesekus" if case == "inertia" else "oldroyd_b"]
    system = _cavity() if case == "enclosed" else _system(record, 10.0 if case == "inertia" else 0.0)
    assert bool(system.gauge) == (case == "enclosed")
    model = engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    x = 0.1 * _state(system, "distinct", np.random.default_rng(7))
    tau_s = system.supg(x, model.lam)
    pivoted = system.newton_step(x, model, tau_s)
    monkeypatch.setattr(engine, "DISSECTION_FROM", 0)
    J = system.jacobian(x, model, tau_s)
    assert system._dissected_step(J, -system.residual(x, model, tau_s)[system.free]) is not None         # not refused
    step = system.newton_step(x, model, tau_s)
    assert np.max(np.abs(step - pivoted)) <= 1e-10 * np.max(np.abs(pivoted)) and not np.array_equal(step, pivoted)
    if system.gauge:                                             # the multiplier, which couples to every pressure, goes last
        assert system._elimination[0][-1] == len(system.free) - 1 and system.free[-1] == system.o_m
    # the second system takes the order of the first
    y = 0.5 * x
    monkeypatch.setattr(engine, "DISSECTION_FROM", 10 ** 9)
    pivoted = system.newton_step(y, model, tau_s)
    monkeypatch.setattr(engine, "DISSECTION_FROM", 0)
    assert np.max(np.abs(system.newton_step(y, model, tau_s) - pivoted)) <= 1e-10 * np.max(np.abs(pivoted))


def test_the_dissected_factor_has_one_size_for_every_relaxation_time(monkeypatch):
    """Rows exchanged for the size of a pivot filled the factor five times as much at 1e-7 s."""
    monkeypatch.setattr(engine, "DISSECTION_FROM", 0)
    record = MODELS["oldroyd_b"]
    system = _system(record, 0.0)
    x = 0.1 * _state(system, "distinct", np.random.default_rng(7))
    original, sizes = engine.splu, []

    def splu(matrix, **options):
        lu = original(matrix, **options)
        sizes.append((options["permc_spec"], lu.nnz, bool(np.all(lu.perm_r == np.arange(matrix.shape[0])))))
        return lu

    monkeypatch.setattr(engine, "splu", splu)
    for relaxation_time in (1e-7, 1.0, 1e3):
        model = engine.Model(record.polymer_viscosity, relaxation_time, 0.0)
        assert system.newton_step(x, model, system.supg(x, relaxation_time)) is not None
        system.last_factor = None
    assert len(sizes) == 3 and set(sizes) == {("NATURAL", sizes[0][1], True)}


def test_a_solve_keeps_no_factor_between_stages_or_afterwards(monkeypatch):
    assert engine.DISSECTION_FROM <= 25808                       # the cylinder mesh C1, where the order takes half the time
    monkeypatch.setattr(engine, "DISSECTION_FROM", 0)
    original, held, orders = engine.newton, [], []

    def newton(system, model, x, history):
        held.append(system.last_factor)
        result = original(system, model, x, history)
        orders.append(system._elimination[0])
        return result

    monkeypatch.setattr(engine, "newton", newton)
    case = vc.Channel(2.0)
    prescribed, traction = case.conditions()
    model = MODELS["oldroyd_b"]
    inflow = ve.channel_inflow_conformation(model, solvent_viscosity=0.59, width=1.0, mean_velocity=case.flow_rate())
    system, *_ = ve._solve(vc.channel_mesh(4), model=model, solvent_viscosity=0.59, mass_density=0.0,
                           prescribed_velocity=prescribed, traction=traction, inflow_conformation={"left": inflow})
    assert len(held) == engine.STAGES and held == [None] * engine.STAGES
    assert all(order is orders[0] for order in orders)                                   # made once
    assert system.last_factor is None and system._elimination is None and system._fixed_pattern is None


@pytest.mark.parametrize("refusal", ["defect", "breakdown"])
def test_a_refused_dissected_factor_leaves_the_step_to_partial_pivoting(refusal, monkeypatch):
    record = MODELS["oldroyd_b"]
    system = _system(record, 0.0)
    model = engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    x = 0.1 * _state(system, "distinct", np.random.default_rng(7))
    tau_s = system.supg(x, model.lam)
    pivoted = system.newton_step(x, model, tau_s)
    monkeypatch.setattr(engine, "DISSECTION_FROM", 0)
    original, orders = engine.splu, []

    def splu(matrix, permc_spec, **options):
        orders.append(permc_spec)
        if refusal == "breakdown" and permc_spec == "NATURAL":
            raise RuntimeError("Factor is exactly singular")
        # a wrong factor: that of another matrix
        return original(matrix + sp.identity(matrix.shape[0], format="csc") if permc_spec == "NATURAL" else matrix,
                        permc_spec=permc_spec, **options)

    monkeypatch.setattr(engine, "splu", splu)
    assert np.array_equal(system.newton_step(x, model, tau_s), pivoted) and orders == ["NATURAL", engine.ORDERING]


def test_an_earlier_factor_serves_only_a_matrix_close_to_its_own(monkeypatch):
    record = MODELS["oldroyd_b"]
    system = _system(record, 10.0)
    model = engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    x = 0.1 * _state(system, "distinct", np.random.default_rng(7))
    tau_s = system.supg(x, model.lam)
    original, factored = engine.splu, []

    def splu(matrix, permc_spec, **options):
        factored.append(permc_spec)
        return original(matrix, permc_spec=permc_spec, **options)

    monkeypatch.setattr(engine, "splu", splu)
    for y, new in ((x, 1), (x * (1 + 1e-6), 0), (x * 1.01, 0), (-x, 1)):
        monkeypatch.setattr(engine, "DISSECTION_FROM", 10 ** 9)
        pivoted = system.newton_step(y, model, tau_s)
        monkeypatch.setattr(engine, "DISSECTION_FROM", 0)
        factored.clear()
        step = system.newton_step(y, model, tau_s)
        assert factored == ["NATURAL"] * new
        assert np.max(np.abs(step - pivoted)) <= 1e-10 * np.max(np.abs(pivoted))


@pytest.mark.parametrize("rho", [0.0, 10.0])
def test_the_newton_matrix_does_not_depend_on_the_batches(rho, monkeypatch):
    record = MODELS["giesekus"]
    system = _system(record, rho)
    model = engine.Model(record.polymer_viscosity, record.relaxation_time, record.mobility_factor)
    x = _state(system, "distinct", np.random.default_rng(3))
    whole = system.jacobian(x, model, system.supg(x, model.lam))
    monkeypatch.setattr(engine, "BATCH", 7)
    parts = system.jacobian(x, model, system.supg(x, model.lam))
    assert np.array_equal(whole.indices, parts.indices) and np.array_equal(whole.indptr, parts.indptr)
    assert np.max(np.abs(whole.data - parts.data)) <= 1e-14 * np.max(np.abs(whole.data))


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
