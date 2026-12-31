# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: the energy check (W-FSI-ENERGY), shared with galerkin.fsi3d_transient.

A plate 1 m long and 0.1 m thick (one layer of 6 cells) under a fluid layer 0.5 m high, held at both ends. From its
discrete static shape the coupled energy stays at or below the start with every option. From a shape written by a
formula (not a static solution of this discretization) the energy grows in the first step: with the consistent start
the start force works on the first step's motion and the fluid's first (backward Euler) step does not return it
(1.53 times at dt 0.02); with generalized-alpha the first step overshoots on the modes it does not resolve (1.04).
Both shrink about as dt^2 and grow with refinement. The run warns and names the cause for the options in use; the
remedies it names are checked here. Added with the check (2026-12-31); the constants are those of 3D.
"""
import warnings

import numpy as np
import pytest

import fsi_transient_cases as c
import galerkin.fsi as fsi
import galerkin.fsi3d_transient as ft
from galerkin import _fsi_energy, _p2_geometry as p2
from galerkin.fsi import FsiConvergenceError, region_submesh, solve_transient_fsi_2d

L, HS, HF, E, NU, K = 1.0, 0.1, 0.5, 1e4, 0.3, np.pi
HOLD = {"sx0": (0.0, 0.0), "sx1": (0.0, 0.0)}
SIDES = {"fx0": (0.0, 0.0), "fx1": (0.0, 0.0)}


def _tag(x, y):
    side = "s" if y < HS else "f"
    if abs(x) < 1e-12:
        return side + "x0"
    if abs(x - L) < 1e-12:
        return side + "x1"
    return "sbottom" if y < HS else "ftop"


@pytest.fixture(scope="module")
def plate():
    mesh = c.tensor_mesh(np.linspace(0, L, 7), np.concatenate([[0.0], HS + np.linspace(0, HF, 4)]), (0.0, L, 0.0, HS),
                         _tag)
    solid, _map = region_submesh(mesh, "solid")
    space = p2.space(solid)
    nodes = np.asarray(solid.nodes)
    X = np.zeros((space.size, 2))
    X[:space.nodes] = nodes
    for (a, b), dof in space.edge_dof.items():
        X[dof] = 0.5 * (nodes[a] + nodes[b])
    z = X[:, 1] - HS / 2
    formula = np.zeros_like(X)
    formula[:, 1] = 1e-4 * np.sin(K * X[:, 0]) ** 2
    formula[:, 0] = -z * 1e-4 * K * np.sin(2 * K * X[:, 0])
    load = np.zeros((space.size, 2))
    for a, b in np.asarray(solid.boundary_edges["interface"]).tolist():
        length = abs(nodes[b, 0] - nodes[a, 0])
        for dof, weight in ((a, length / 6), (b, length / 6), (space.edge_dof[(min(a, b), max(a, b))], 2 * length / 3)):
            load[dof, 1] += weight * np.sin(K * X[dof, 0]) ** 2
    static = np.asarray(fsi.solve_st_venant_kirchhoff_2d(solid, youngs_modulus=E, poisson_ratio=NU,
                                                          prescribed_displacement=HOLD, force_per_depth=load).displacement)
    return mesh, formula, static * (1e-4 / np.max(np.abs(static[:, 1])))


def _run(mesh, start, steps, dt=0.02, rho_f=1.0, flow=SIDES, **kw):
    return solve_transient_fsi_2d(mesh, mass_density=rho_f, dynamic_viscosity=1e-4, prescribed_velocity=flow,
                                  youngs_modulus=E, poisson_ratio=NU, solid_mass_density=10.0,
                                  prescribed_displacement=HOLD, time=dt * np.arange(steps + 1), initial_displacement=start,
                                  **kw)


def _energy(r):
    return np.asarray(r.solid.kinetic_energy) + np.asarray(r.solid.strain_energy) + np.asarray(r.fluid_kinetic_energy)


def _silent():
    context = warnings.catch_warnings()
    context.__enter__()
    warnings.simplefilter("error", fsi.EnergyBalanceWarning)
    return context


@pytest.mark.parametrize("options", [dict(consistent_start=True), dict(consistent_start=True, spectral_radius=0.8),
                                     dict(spectral_radius=0.8), {}])
def test_from_the_static_shape_the_energy_stays_at_the_start(plate, options):
    mesh, _formula, static = plate
    context = _silent()
    try:
        r = _run(mesh, static, 2, **options)
    finally:
        context.__exit__(None, None, None)
    e = _energy(r)
    assert np.max(e) <= e[0] * (1 + 1e-4) and r.energy_excess <= 1e-4


def test_a_consistent_start_from_a_formula_shape_warns_and_names_the_start_force(plate, record_property):
    mesh, formula, _static = plate
    with pytest.warns(fsi.EnergyBalanceWarning, match=r"W-FSI-ENERGY: by time step 1 .*the start energy E\(0\); the "
                      r"bound is 0\.01.*consistent_start=True this is the start force.*Start from such a static "
                      r"shape$") as caught:
        r = _run(mesh, formula, 1, consistent_start=True)
    text = str(caught[0].message)
    record_property("warning", text)
    assert "overshoots" not in text                                  # Newmark: the overshoot is not named
    e = _energy(r)
    assert e[1] / e[0] == pytest.approx(1.529, abs=0.01) and r.energy_excess == pytest.approx(e[1] / e[0] - 1, rel=1e-3)


def test_generalized_alpha_from_a_formula_shape_names_the_overshoot(plate):
    mesh, formula, _static = plate
    with pytest.warns(fsi.EnergyBalanceWarning, match="with a spectral radius the generalized-alpha step overshoots"
                      ) as caught:
        r = _run(mesh, formula, 1, spectral_radius=0.8)
    assert "start force" not in str(caught[0].message) and 0.03 < r.energy_excess < 0.06          # 0.040


def test_the_remedies_it_names_remove_the_warning(plate):
    # "use Newmark" (the overshoot's remedy): the formula shape with the default start; "start from a static shape"
    # is the test from the static shape above
    mesh, formula, _static = plate
    context = _silent()
    try:
        r = _run(mesh, formula, 1)
    finally:
        context.__exit__(None, None, None)
    assert r.energy_excess < 1e-3                                    # 2e-5


def test_the_excess_is_the_balance_of_the_result_arrays(plate):
    """energy_excess from the stored energies and powers (all per metre, trapezoid rule), and the units it is stored in."""
    mesh, formula, _static = plate
    with pytest.warns(fsi.EnergyBalanceWarning):
        r = _run(mesh, formula, 2, consistent_start=True)
    t = np.asarray(r.time)

    def integral(f):
        f = np.asarray(f)
        return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(t))])
    e = _energy(r)
    excess = e + integral(r.viscous_dissipation) + integral(r.outflow_kinetic_flux) - integral(r.load_power) - e[0]
    reference = max(e[0], float(integral(np.abs(r.load_power))[-1]))
    assert r.energy_excess == pytest.approx(max(0.0, float(np.max(excess)) / reference), rel=1e-12)
    assert r.UNITS["load_power"] == "W/m" and r.UNITS["energy_excess"] == "1"
    # walls at rest do no work: rounding only
    assert np.max(np.abs(r.load_power)) <= 1e-12 * np.max(np.abs(r.interface_power_solid))


def _balance(r):
    """(E(end) + int dissipation + int outflow - E(0), int load_power, int (P_s - P_f)) of a run."""
    t = np.asarray(r.time)

    def integral(f):
        f = np.asarray(f)
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(t)))
    e = _energy(r)
    gained = e[-1] - e[0] + integral(r.viscous_dissipation) + integral(r.outflow_kinetic_flux)
    return gained, integral(r.load_power), integral(np.asarray(r.interface_power_solid) - np.asarray(r.interface_power_fluid))


def test_a_driven_run_gains_the_loads_work_and_the_interface_transfer_s(plate):
    """An inflow from rest (the plate held at both ends, a lid at rest, x = 1 open). What enters is the loads' work
    plus what the untied interface transfer adds (P_s - P_f, the engine's recorded transfer defect: 4.5 % of the
    loads' work over 20 steps at dt 0.02, 1.4 % at 0.01), to the time discretization."""
    mesh, _formula, _static = plate

    def inflow(x, y, t):
        return np.stack([0.01 * np.sin(np.pi * (np.asarray(y) - HS) / HF) * min(1.0, t / 0.04) + 0 * np.asarray(x),
                         0 * np.asarray(x)], axis=-1)
    r = _run(mesh, None, 4, flow={"fx0": inflow, "ftop": (0.0, 0.0)}, spectral_radius=0.8)
    gained, work, transfer = _balance(r)
    # a flipped or a missing load work fails here; the start's time discretization leaves 2.9 % after 4 steps
    assert work > 0.0 and 0.8 * work <= gained and gained - work - transfer <= 0.04 * work


def test_a_body_force_from_rest_is_load_work(plate):
    mesh, _formula, _static = plate
    r = _run(mesh, None, 3, body_force_density=(0.0, -10.0))
    gained, work, transfer = _balance(r)
    assert work > 0.0 and 0.8 * work <= gained and gained - work - transfer <= 0.04 * work      # 5.5 % lost


def test_a_failure_names_the_balance_it_reached(plate, monkeypatch):
    mesh, formula, _static = plate
    monkeypatch.setattr(fsi, "_update_hook", lambda step, attempt, k, d: d + 1.0 if step == 2 else d)
    with pytest.raises(FsiConvergenceError, match=r"time step 2 .*before it, by time step 1 .* is -?[0-9.e-]+ of the "
                                                  r"reference energy \(the start energy E\(0\); the bound is 0\.01"):
        _run(mesh, formula, 3, restarts=0)


def test_the_check_is_the_one_of_3d():
    assert fsi.EnergyBalanceWarning is ft.EnergyBalanceWarning is _fsi_energy.EnergyBalanceWarning
    assert (fsi.ENERGY_EXCESS, fsi.ENERGY_EXCESS_DRIVEN, fsi.ENERGY_DRIVEN_STEPS) == (1e-2, 2e-2, 5)
    assert (ft.ENERGY_EXCESS, ft.ENERGY_EXCESS_DRIVEN, ft.ENERGY_DRIVEN_STEPS) == (1e-2, 2e-2, 5)


# ============================================================================= the inflow's kinetic energy

def test_the_kinetic_flux_counts_the_flow_through_the_moving_boundary(plate):
    """int 1/2 rho |u|^2 (u - w).n over the inlet x = 0 (outward normal -x, 0.5 m of fluid): a uniform (1, 0) gives
    -0.25 W/m; a mesh moving with the flow gives 0; a mesh moving along the boundary changes nothing."""
    mesh, _formula, _static = plate
    fluid, _map = region_submesh(mesh, "fluid")
    space = p2.space(fluid)
    edges = np.array(sorted(space.edge_dof), dtype=int)
    assert all(space.edge_dof[tuple(e)] == len(fluid.nodes) + k for k, e in enumerate(edges.tolist()))
    n2 = space.size
    ones, zeros = np.ones(n2), np.zeros(n2)
    state = {"x": np.asarray(fluid.nodes, dtype=float), "u": np.concatenate([ones, zeros]),
             "w": np.zeros(2 * n2)}
    assert fsi._open_kinetic_flux(state, fluid, edges, 1.0, ["fx0"]) == pytest.approx(-0.25, rel=1e-12)
    assert abs(fsi._open_kinetic_flux(dict(state, w=state["u"]), fluid, edges, 1.0, ["fx0"])) <= 1e-15
    along = np.concatenate([zeros, 0.3 * ones])
    assert fsi._open_kinetic_flux(dict(state, w=along), fluid, edges, 1.0, ["fx0"]) == pytest.approx(-0.25, rel=1e-12)


def _inflow(speed, ramp):
    def inflow(x, y, t):
        return np.stack([speed * np.sin(np.pi * (np.asarray(y) - HS) / HF) * min(1.0, t / ramp) + 0 * np.asarray(x),
                         0 * np.asarray(x)], axis=-1)
    return inflow


def test_a_correct_inflow_run_balances_and_does_not_warn(plate, record_property):
    """An inflow from rest (U 1 m/s ramped over 0.2 s, mu 0.01, a stiff plate: E 1e7, rho_s 1000), 10 steps of
    dt 0.02. The kinetic energy carried in through the inlet is not in the loads' work (the reaction times the
    velocity): without it the excess is 0.63 by t = 2 s and does not fall with dt; with it, 3.6e-5. The excess is
    the balance of the result's arrays, the inflow term entering as a gain (a negative flux where the flow enters)."""
    mesh, _formula, _static = plate
    with warnings.catch_warnings():
        warnings.simplefilter("error", fsi.EnergyBalanceWarning)
        r = solve_transient_fsi_2d(mesh, mass_density=1.0, dynamic_viscosity=1e-2,
                                   prescribed_velocity={"fx0": _inflow(1.0, 0.2), "ftop": (0.0, 0.0)},
                                   youngs_modulus=1e7, poisson_ratio=NU, solid_mass_density=1000.0,
                                   prescribed_displacement=HOLD, time=0.02 * np.arange(11), spectral_radius=0.8)
    gained, work, _transfer = _balance(r)
    t = np.asarray(r.time)
    inflow = float(np.sum(0.5 * (np.asarray(r.inflow_kinetic_flux)[1:] + np.asarray(r.inflow_kinetic_flux)[:-1])
                          * np.diff(t)))
    record_property("energy_excess", r.energy_excess)
    record_property("excess_without_inflow", (gained - work) / work)
    assert inflow < 0.0 and (gained - work) / work > 2e-2
    assert r.energy_excess <= 1e-3
    assert (gained + inflow - work) / work <= r.energy_excess * (1 + 1e-9) + 1e-12


def test_a_driven_run_at_a_coarse_step_is_told_to_halve_it(plate, record_property):
    """The plate (E 1e4) driven by an inflow of 0.01 m/s ramped over 0.04 s, dt 0.02: the untied transfer's work
    does not grow (its share falls to 0.74 of what it was 5 steps before) and the run warns at step 10, naming the
    step's own error. Halving the step removes the warning (the excess 0.036 stays below the bound) and brings the
    largest mid-span deflection from -24 % to -8.7 % of dt 0.0025's; a larger step, which the text named before, gives
    -37 % at dt 0.04 and -42 % at 0.05, in silence."""
    mesh, _formula, _static = plate
    with pytest.warns(fsi.EnergyBalanceWarning, match="by time step 10 .*half the time step") as caught:
        _run(mesh, None, 20, flow={"fx0": _inflow(0.01, 0.04), "ftop": (0.0, 0.0)}, spectral_radius=0.8)
    record_property("warning", str(caught[0].message))
    assert "larger time step" not in str(caught[0].message)


def test_a_growth_below_the_critical_step_is_told_to_enlarge_it(plate, record_property):
    """The plate from its discrete static shape with Newmark, dt 0.0025: below the transfer's critical step its
    energy grows (37,000 times the start by step 240); the run warns at step 61, the transfer's share 1.75 times
    what it was 5 steps before, naming a larger step (at dt 0.005 the run keeps its start energy)."""
    mesh, _formula, static = plate
    with pytest.warns(fsi.EnergyBalanceWarning, match="by time step 61 .*rerun with a larger time step") as caught:
        _run(mesh, static, 62, dt=0.0025)
    record_property("warning", str(caught[0].message))


class _Trend(_fsi_energy.EnergyCheck):
    def __init__(self, share, driven):
        self.start_energy_check(False, False, False, "GROWS")
        self.p_solid, self.p_fluid = [0.0] * len(share), [0.0] * len(share)
        self.share = list(share)
        self.skin, self.sstrain, self.fke = [1.0], [0.0], [0.0]
        self.balance["load_abs"] = 2.0 if driven else 0.0


@pytest.mark.parametrize("last, driven, said", [(1.1, True, "GROWS"), (1.09, True, "compare two runs"),
                                                 (0.95, True, "half the time step"), (0.96, True, "compare two runs"),
                                                 (0.5, False, "compare two runs"), (2.0, False, "GROWS")])
def test_the_transfer_is_told_apart_by_its_share_s_trend(last, driven, said):
    share = [0.0] + [1.0] * 5 + [last]
    assert said in _Trend(share, driven).energy_remedy(len(share) - 1)
    assert _fsi_energy.TRANSFER_TREND_STEPS == 5


@pytest.mark.parametrize("last, excess, said", [(2.0, 4.0, "GROWS"), (2.0, 4.01, "not the main part"),
                                                 (-2.0, 1.0, "not the main part"), (0.95, 1.9, "half the time step"),
                                                 (0.95, 1.91, "not the main part"), (-0.95, 0.5, "not the main part")])
def test_a_case_is_named_only_when_the_transfer_s_share_raises_the_excess(last, excess, said):
    """The floor (TRANSFER_FLOOR 0.5, chosen after the runs) and the sign: a 3D inflow plate at dt 0.04 had a share of
    -2.9e-5 against an excess of 2.7e-2, and the ratio of two small negative shares read as growth."""
    check = _Trend([0.0] + [1.0 if last > 0 else -1.0] * 5 + [last], True)
    check.excess = [0.0] * 6 + [excess]
    text = check.energy_remedy(6)
    assert said in text
    if said == "not the main part":
        assert "compare two runs" in text and "larger time step" not in text and "half the time step" not in text
    assert _fsi_energy.TRANSFER_FLOOR == 0.5
