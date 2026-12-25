# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: checks V1, V2, V5-V10 and V13 at their default sizes, and the fault
injections these checks catch (docs/packages/galerkin/lithium_ion.md, "Validation").

Thresholds are the registered ones. V8 (charge) and V9 (lithium) are identities of the scheme: they are asserted on
every run here but are not counted as validation. The slow sizes are in test_lithium_ion_studies.py and the files it
names.
"""
import math
import warnings

import numpy as np
import pytest

import lithium_ion_cases as lc
from galerkin import lithium_ion as li

L_CELL = 170e-6


def solve(c=None, current=lc.ONE_C, times=(0.0,), m=1, nr=5, start_balance=True, **kw):
    """A run and the words of its warnings."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = lc.run(c, current, times, m, nr, **kw)
    assert_balances(r, start_balance)
    return r, [(w.category, str(w.message)) for w in caught]


def assert_balances(r, start=True, cut_off_step=True):
    """V8 and V9 (identities of the lumped reaction and the consistent particle mass, asserted on every run). At zero
    current the charge balance is absolute (A/m^2). ``start=False`` reports the start's instead, ``cut_off_step=False``
    the located cut-off step's lithium balance."""
    first = 0 if start else 1
    if not start:
        print(f"V8 at the start (reported): {r.relative_charge_balance[0]:.2e}")
    assert np.all(r.relative_charge_balance[first:] <= 1e-9), r.relative_charge_balance.max()
    species = r.relative_species_balance
    if not cut_off_step:
        print(f"V9 at the located cut-off step (reported; {r.time[-1] - r.time[-2]:.3g} s long): {species[-1]:.2e}")
        species = species[:-1]
    assert np.all(species <= 1e-9), species.max()


def order(e1, e2):
    return math.log2(abs(e1) / abs(e2))


# -- V1: the Jacobian and Newton -------------------------------------------------------------------------------------

def _states(c, times, current=lc.ONE_C):
    disc = li._Discrete(c, lc.level(1), (5, 5))
    run = li._Run(disc, current, None)
    run.start(0.0)
    run.march(np.asarray(times, float))
    return disc, run


def _jacobian_error(disc, u, prev, dt, current, rng):
    R0, A, B, trip = disc.assemble(u, prev, dt, current)
    r, c, v = trip
    from scipy.sparse import coo_matrix
    J = coo_matrix((v, (r, c)), shape=(disc.n, disc.n)).tocsr()
    size = np.ones(disc.n)
    size[:disc.Nx] = 10.0                          # concentration deviations, mol/m^3
    size[disc.Nx:2 * disc.Nx] = 1e-2               # potentials, V
    size[2 * disc.Nx:2 * disc.Nx + disc.Ne] = 1e-2
    size[2 * disc.Nx + disc.Ne:] = 100.0
    fixed = np.zeros(disc.n, dtype=bool)
    fixed[disc.parts[0]["ps"][0]] = True
    worst = 0.0
    for _ in range(20):
        d = rng.standard_normal(disc.n) * size
        d[fixed] = 0.0
        e = 1e-6
        Rp = disc.assemble(u + e * d, prev, dt, current, jacobian=False)[0]
        Rm = disc.assemble(u - e * d, prev, dt, current, jacobian=False)[0]
        fd = (Rp - Rm) / (2 * e)
        jd = J @ d
        for idx in disc.blocks.values():
            free = idx[~fixed[idx]]
            scale = np.abs(jd[free]).max()
            if scale > 0:
                worst = max(worst, np.abs(jd[free] - fd[free]).max() / scale)
    return worst


@pytest.mark.parametrize("lam", [1.0, 1e3])
def test_v1_jacobian_matches_central_differences_and_newton_is_quadratic(lam):
    c = lc.cell(lam=lam)
    times = np.r_[0.0, 10.0, np.arange(30.0, 1800.0 + 1, 30.0)]
    disc, run = _states(c, times)
    rng = np.random.default_rng(7)
    k1800 = len(run.states) - 1
    picks = [(run.states[0], run.states[0], 10.0), (run.states[1], run.states[0], 10.0),
             (run.states[k1800], run.states[k1800 - 1], 30.0)]
    for u, prev, dt in picks:
        assert _jacobian_error(disc, u, prev, dt, lc.ONE_C, rng) <= 1e-6
    # V1b: the order of the last three Newton residuals above the rounding floor (1e-12; the last iterations of a
    # solve, run on towards 1e-13 until they gain less than a factor of 10, sit at the floor) of the solves that
    # give the t = 0, 10 s and 1800 s states. Met at t = 0; the two time steps are registered, not met (their first
    # residual is mostly in the linear particle rows, so the estimate from three residuals reads 1.1 to 1.5): they
    # are reported, not asserted.
    newton = li._Newton(disc)
    orders = {}
    for name, args in (("0 s", (disc.initial(), None, None, lc.ONE_C, run.fixed_start, 0.0)),
                       ("10 s", (run.states[0], run.states[0], 10.0, lc.ONE_C, run.fixed_step, 10.0)),
                       ("1800 s", (run.states[k1800 - 1], run.states[k1800 - 1], 30.0, lc.ONE_C, run.fixed_step,
                                   1800.0))):
        newton.solve(*args)
        h = [x for x in newton.history if x > 1e-12]
        r1, r2, r3 = h[-3:]
        orders[name] = math.log(r3 / r2) / math.log(r2 / r1)
    print(f"V1b lambda = {lam:g}: Newton orders " + ", ".join(f"{k} {v:.2f}" for k, v in orders.items()))
    assert orders["0 s"] >= 1.8


def test_v1_catches_conductivity_and_activity_derivatives_left_out(monkeypatch):
    # injection (i): d kappa/dc and d chi/dc left out of the Jacobian (the residual keeps them)
    original = li._Law.__call__

    def without(self, c):
        v, d = original(self, c)
        if "conductivity" in self.name or "thermodynamic" in self.name:
            d = np.zeros_like(d)
        return v, d
    c = lc.cell()
    disc, run = _states(c, [0.0, 10.0])
    monkeypatch.setattr(li._Law, "__call__", without)
    assert _jacobian_error(disc, run.states[1], run.states[0], 10.0, lc.ONE_C, np.random.default_rng(7)) > 1e-6


# -- V2: one particle with a constant flux ---------------------------------------------------------------------------

R_N, D_N, C_N, Q_N = 6e-6, 2e-14, 24000.0, 1.0796e-5
SCALE = Q_N * R_N / D_N


def _fine_grid(end):
    return lc.graded(1e-4, 1.05, 1.0, 0.25, end)


def test_v2_particle_surface_rate_and_inventory():
    t = _fine_grid(1800.0)
    i600, i1800 = np.argmin(abs(t - 600)), np.argmin(abs(t - 1800))
    ref = lc.sphere_surface(t[[i600, i1800]], R_N, D_N, C_N, Q_N)
    errs = {}
    for n in (10, 20, 40):
        surf, mean, _ = li._particle_steps(n, R_N, D_N, C_N, Q_N, t)
        errs[n] = np.abs(surf[[i600, i1800]] - ref)
        # V2c: the volume mean falls by exactly 3 q t / R
        exact = C_N - 3 * Q_N * t / R_N
        assert np.all(np.abs(mean / exact - 1) <= 1e-12)
    print(f"V2a surface errors over q R/D at 600, 1800 s: " + ", ".join(f"n_r {n}: {e / SCALE}" for n, e in errs.items()))
    for k in range(2):
        assert order(errs[10][k], errs[20][k]) >= 1.8 and order(errs[20][k], errs[40][k]) >= 1.8
    assert np.all(errs[40] <= 3e-5 * SCALE), errs[40] / SCALE
    # V2b: backward Euler's order at 60 s (n_r = 160)
    e = []
    for dt in (20.0, 10.0, 5.0, 2.5, 1.25):
        t = np.arange(0.0, 60.0 + dt / 2, dt)
        surf, _, _ = li._particle_steps(160, R_N, D_N, C_N, Q_N, t)
        e.append(abs(surf[-1] - lc.sphere_surface(60.0, R_N, D_N, C_N, Q_N)))
    print(f"V2b errors at 60 s for dt 20 ... 1.25 s: {e}; order {order(e[-2], e[-1]):.3f}")
    assert order(e[-2], e[-1]) >= 0.9, e


@pytest.mark.parametrize("injection", ["planar", "radius"])
def test_v2_catches_a_planar_particle_and_a_radius_read_in_micrometres(monkeypatch, injection):
    if injection == "planar":           # (g) the r^2 weight dropped
        monkeypatch.setattr(li, "_SPHERE", 0)
    else:                               # (d2) R x 1e6 in the radial mesh only
        monkeypatch.setattr(li, "_mesh_radius", lambda r: r * 1e6)
    t = _fine_grid(600.0)
    surf, mean, _ = li._particle_steps(40, R_N, D_N, C_N, Q_N, t)
    caught_a = abs(surf[-1] - lc.sphere_surface(600.0, R_N, D_N, C_N, Q_N)) > 3e-5 * SCALE
    caught_c = np.abs(mean / (C_N - 3 * Q_N * t / R_N) - 1).max() > 1e-12
    assert caught_a and (caught_c or injection == "radius")


# -- V5, V6: zero current --------------------------------------------------------------------------------------------

AMPLITUDE = 50.0


def _relaxation(monkeypatch, m, dt, unit_chi=False, end=60.0, k=1e-15):
    monkeypatch.setattr(li, "_initial_electrolyte_deviation", lambda x: AMPLITUDE * np.cos(np.pi * x / L_CELL))
    c = lc.cell(uniform_eps=True, constant_d=True, unit_chi=unit_chi, neg=dict(intercalation_rate_constant=k),
                pos=dict(intercalation_rate_constant=k))
    # V8 at the start of these zero-current runs is absolute and sits at the solid rows' rounding floor: registered,
    # not met where it exceeds 1e-9 A/m^2 (level 4: 5.8e-12 here, 1.47e-9 with OPENBLAS_CORETYPE=Haswell); reported
    r, _ = solve(c, 0.0, np.arange(0.0, end + dt / 2, dt), m, 5, start_balance=False)
    return r


def _cosine(r, rate, dt):
    n = np.arange(r.time.size)[:, None]
    return lc.C0 + AMPLITUDE * np.cos(np.pi * r.node_coordinates / L_CELL)[None, :] * (1 + dt * rate) ** (-n)


def test_v5_v6_relaxation_and_diffusion_potential(monkeypatch):
    errs, pot = {}, {}
    for m in (1, 2, 4):
        r = _relaxation(monkeypatch, m, 0.5)
        if m <= 2:     # V5a: discrete-exact
            assert np.abs(r.concentration - _cosine(r, lc.cosine_rate(m), 0.5)).max() <= 1e-9 * AMPLITUDE
        errs[m] = np.abs(r.concentration[-1] - _cosine(r, lc.cosine_rate(), 0.5)[-1]).max()
        ref = lc.diffusion_potential(r.concentration[-1])
        pot[m] = np.abs(r.electric_potential[-1] - r.electric_potential[-1][0] - ref).max() / np.ptp(ref)
    print(f"V5 default: x errors {errs}; V6 errors over the range {pot}")
    # V5b at the default size (levels 1 -> 2 -> 4, the pre-asymptotic threshold 1.6; 2 -> 4 -> 8 at 1.8 is slow)
    assert order(errs[1], errs[2]) >= 1.6 and order(errs[2], errs[4]) >= 1.6, errs
    assert pot[4] <= 2e-3, pot     # V6 at level 4 (its order, levels 4 -> 8, is slow)
    r = _relaxation(monkeypatch, 2, 0.5, unit_chi=True)
    ref = lc.diffusion_potential(r.concentration[-1], unit_chi=True)
    assert np.abs(r.electric_potential[-1] - r.electric_potential[-1][0] - ref).max() / np.ptp(ref) <= 2e-3


@pytest.mark.parametrize("injection", ["bruggeman", "storage"])
def test_v5a_catches_bruggeman_and_storage_faults(monkeypatch, injection):
    if injection == "bruggeman":        # (a1) eps^(b - 0.5)
        monkeypatch.setattr(li, "_bruggeman", lambda eps, b: eps ** (b - 0.5))
    else:                               # (k) eps left out of the storage term
        monkeypatch.setattr(li, "_storage_porosity", lambda eps: np.ones_like(eps))
    r = _relaxation(monkeypatch, 1, 0.5, end=20.0)
    assert np.abs(r.concentration - _cosine(r, lc.cosine_rate(1), 0.5)).max() > 1e-9 * AMPLITUDE


@pytest.mark.parametrize("injection", ["transference", "activity", "gradient"])
def test_v6_catches_diffusion_potential_faults(monkeypatch, injection):
    if injection == "transference":     # (b2) (1 - t+) -> 1 in the diffusion potential
        monkeypatch.setattr(li, "_diffusion_potential_factor", lambda rt, tp: 2.0 * rt)
    elif injection == "activity":       # (f) chi -> 1 in the diffusion potential
        monkeypatch.setattr(li, "_ACTIVITY", False)
    else:                               # (j) dc/dx in place of d ln c/dx
        monkeypatch.setattr(li, "_LOG_GRADIENT", False)
    r = _relaxation(monkeypatch, 2, 0.5, end=10.0)
    ref = lc.diffusion_potential(r.concentration[-1])
    assert np.abs(r.electric_potential[-1] - r.electric_potential[-1][0] - ref).max() / np.ptp(ref) > 2e-3


# -- V7: the Ohmic and kinetic limit at t = 0 ------------------------------------------------------------------------

def test_v7_newman_tobias_butler_volmer_and_the_separator():
    rc = lc.cell_resistance()
    for current in (1e-3, 1e-2):
        e = [((lc.ocv() - solve(current=current, m=m)[0].cell_voltage[0]) / current) / rc - 1
             for m in (1, 2, 4, 8, 16)]
        print(f"V7a I = {current:g}: relative errors {e}")
        assert abs(e[2]) <= 5e-4 and order(e[3], e[4]) >= 1.8, e
    ref = lc.bvp_voltage(lc.ONE_C)
    e = [solve(m=m)[0].cell_voltage[0] - ref for m in (4, 8, 16)]
    print(f"V7b V(0+) - D3b ({ref!r} V) at levels 4, 8, 16: {e}")
    assert abs(e[2]) <= 1e-6 and order(e[1], e[2]) >= 1.8, e
    sep2 = dict(lc.SEP, thickness=40e-6)
    long = lc.cell(sep=dict(thickness=40e-6))
    r1 = (lc.ocv() - solve(current=1e-2, m=4)[0].cell_voltage[0]) / 1e-2
    r2 = (lc.ocv() - solve(long, current=1e-2, m=4)[0].cell_voltage[0]) / 1e-2
    added = lc.SEP["thickness"] / (lc.kappa(lc.C0) * sep2["porosity"] ** sep2["bruggeman_exponent"])
    print(f"V7c change of R over L_s/kappa_eff,s - 1: {(r2 - r1) / added - 1:.2e}")
    assert abs((r2 - r1) / added - 1) <= 5e-4


@pytest.mark.parametrize("injection", ["bruggeman", "solid-bruggeman", "area", "ocv-sign", "start"])
def test_v7_catches_conduction_area_sign_and_start_faults(monkeypatch, injection):
    if injection == "bruggeman":            # (a1)
        monkeypatch.setattr(li, "_bruggeman", lambda eps, b: eps ** (b - 0.5))
    elif injection == "solid-bruggeman":    # (a2) eps^b applied to sigma too
        monkeypatch.setattr(li, "_solid_conductivity", lambda e, eps, b: e.electrical_conductivity * eps ** b)
    elif injection == "area":               # (e) a = eps_s
        monkeypatch.setattr(li, "_specific_area", lambda e: e.active_material_volume_fraction)
    elif injection == "ocv-sign":           # (c) eta = phi_s - phi_e + U
        monkeypatch.setattr(li, "_OCP_SIGN", 1.0)
    else:                                   # (l) the consistent start skipped: state 0 from the start guess
        def start(self, t0):
            u = self.d.initial()
            self._append(u, t0, 0, 0.0)
        monkeypatch.setattr(li._Run, "start", start)
    rc = lc.cell_resistance()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            r = lc.run(current=1e-2, m=4)
            caught = abs(((lc.ocv() - r.cell_voltage[0]) / 1e-2) / rc - 1) > 5e-4
        except li.LithiumIonConvergenceError:
            caught = True
    assert caught


# -- V8, V9: identities (not validation) -----------------------------------------------------------------------------

def test_v9_catches_a_particle_flux_taken_off_the_node(monkeypatch):
    # (h) the particle flux from j at an element midpoint while the electrolyte source stays lumped
    monkeypatch.setattr(li, "_NODAL_PARTICLE_FLUX", False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = lc.run(times=np.arange(0.0, 61.0, 10.0), m=1)
    assert r.relative_species_balance.max() > 1e-9
    assert r.relative_charge_balance.max() <= 1e-9


# -- V10: rest -------------------------------------------------------------------------------------------------------

def test_v10a_rest_from_the_initial_state_is_exact():
    for m in (1, 4):
        r, words = solve(current=0.0, times=np.r_[0.0, np.geomspace(1.0, 1e4, 10)], m=m)
        assert np.abs(r.cell_voltage - lc.ocv()).max() <= 1e-12
        for f in (r.concentration, r.particle_surface_concentration):
            ok = np.isfinite(f[0])
            assert np.abs(f[:, ok] / f[0, ok] - 1).max() <= 1e-12
        for name in ("negative", "positive"):
            p = r.particle_concentration[name]
            assert np.abs(p / p[0] - 1).max() <= 1e-12
        assert not [w for w in words if w[0] is li.VoltageStepWarning]


@pytest.mark.parametrize("injection", ["sign", "exchanged"])
def test_v10a_catches_a_swapped_ocv(monkeypatch, injection):
    if injection == "sign":                 # (c) eta = phi_s - phi_e + U
        monkeypatch.setattr(li, "_OCP_SIGN", 1.0)
        c = lc.cell()
    else:                                   # (c) U_n and U_p exchanged
        c = lc.cell(swap_ocp=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            r = lc.run(c, 0.0, [0.0, 1.0], 1)
            caught = np.abs(r.cell_voltage - lc.ocv()).max() > 1e-12
        except li.LithiumIonConvergenceError:
            caught = True
    assert caught


def rest_after_discharge(m, nr, end=2e4):
    c = lc.cell()
    disc = li._Discrete(c, lc.level(m), (nr, nr))
    run = li._Run(disc, lc.ONE_C, None)
    run.start(0.0)
    # D6 depends on the charge passed only (exact by V9), not on the discharge's accuracy: 30 s steps
    run.march(lc.graded(1e-3, 1.5, 30.0, 30.0, 1800.0))
    run.I = 0.0
    rest = [1800.0]
    dt = 1.0
    while rest[-1] + dt < end:
        rest.append(rest[-1] + dt)
        dt = min(2 * dt, 2000.0)
    rest.append(end)
    run.march(np.array(rest))
    return np.array(run.times), np.array([disc.voltage(u) for u in run.states])


def test_v10b_rest_after_a_discharge_reaches_the_mean_stoichiometries():
    t, v = rest_after_discharge(2, 10)
    print(f"V10b level 2: |V - D6| = {abs(v[-1] - lc.rest_voltage(lc.ONE_C * 1800.0)):.2e} V")
    assert abs(v[-1] - lc.rest_voltage(lc.ONE_C * 1800.0)) <= 1e-6
    tail = np.diff(v[-11:])
    assert np.all(tail >= 0) or np.all(tail <= 0)


# -- V13: refusals and warnings --------------------------------------------------------------------------------------

@pytest.mark.parametrize("where, change, words", [
    ("neg", dict(porosity=1.2), "negative electrode: porosity"),
    ("pos", dict(porosity=0.5, active_material_volume_fraction=0.6), "positive electrode: porosity + active"),
    ("neg", dict(thickness=0.0), "negative electrode: thickness"),
    ("pos", dict(particle_radius=-1.0), "positive electrode: particle_radius"),
    ("neg", dict(maximum_concentration=0.0), "negative electrode: maximum_concentration"),
    ("pos", dict(initial_electrode_stoichiometry=1.0), "positive electrode: initial_electrode_stoichiometry"),
    ("neg", dict(bruggeman_exponent=-0.1), "negative electrode: bruggeman_exponent"),
    ("pos", dict(electrical_conductivity=0.0), "positive electrode: electrical_conductivity"),
    ("neg", dict(diffusion_coefficient=0.0), "negative electrode: diffusion_coefficient"),
    ("pos", dict(intercalation_rate_constant=0.0), "positive electrode: intercalation_rate_constant"),
    ("sep", dict(porosity=0.0), "separator: porosity"),
    ("sep", dict(thickness=-1e-6), "separator: thickness"),
    ("sep", dict(bruggeman_exponent=-1.0), "separator: bruggeman_exponent"),
    ("el", dict(transference_number=1.0), "electrolyte: transference_number"),
    ("el", dict(initial_concentration=0.0), "electrolyte: initial_concentration"),
    ("T", None, "temperature"),
])
def test_v13_refuses_values_outside_their_domain(where, change, words):
    kw = {"neg": dict(neg=change), "pos": dict(pos=change), "sep": dict(sep=change),
          "el": dict(electrolyte=change), "T": dict(temperature=0.0)}[where]
    with pytest.raises(ValueError, match=words.replace("+", r"\+")):
        lc.cell(**kw)


@pytest.mark.parametrize("current", [-1.0, np.array([1.0, 2.0]), lambda t: 1.0])
def test_v13_refuses_charge_and_current_profiles(current):
    with pytest.raises(ValueError, match="constant-current discharge only"):
        lc.run(current=current)


def test_v13_refuses_laws_that_fail_at_the_initial_state():
    bad = li.ConcentrationLaw(lambda c: np.full_like(c, np.nan), (0.0, 1e5))
    with pytest.raises(ValueError, match="electrolyte electrical_conductivity"):
        lc.run(lc.cell(electrolyte=dict(electrical_conductivity=bad)))
    shape = li.ConcentrationLaw(lambda c: np.ones_like(c), (0.0, 1e5), lambda c: np.ones(3))
    with pytest.raises(ValueError, match="derivative of electrolyte thermodynamic_factor"):
        lc.run(lc.cell(electrolyte=dict(thermodynamic_factor=shape)))
    with pytest.raises(ValueError, match="electrolyte diffusion_coefficient must be > 0"):
        lc.run(lc.cell(electrolyte=dict(diffusion_coefficient=-1.0)))
    narrow = li.ConcentrationLaw(lc.kappa, (1500.0, 1e5))
    with pytest.raises(ValueError, match="range does not contain the initial concentration"):
        lc.run(lc.cell(electrolyte=dict(electrical_conductivity=narrow)))
    nan_ocp = li.Electrode(**lc.POS, open_circuit_potential=lambda x: np.full_like(x, np.nan))
    with pytest.raises(ValueError, match="positive electrode open_circuit_potential"):
        lc.run(li.Cell(**{**_parts(), "positive_electrode": nan_ocp}))


def _parts():
    c = lc.cell()
    return dict(negative_electrode=c.negative_electrode, separator=c.separator,
                positive_electrode=c.positive_electrode, electrolyte=c.electrolyte, temperature=c.temperature)


def test_v13_a_law_leaving_its_range_later_stops_with_its_name():
    narrow = li.ConcentrationLaw(lambda c: lc.kappa(c), (900.0, 1e5))
    with pytest.raises(li.LithiumIonConvergenceError, match="electrolyte electrical_conductivity") as info:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            lc.run(lc.cell(electrolyte=dict(electrical_conductivity=narrow)), 2 * lc.ONE_C,
                   np.arange(0.0, 1201.0, 20.0))
    assert info.value.reason == "law" and info.value.time is not None


def test_v13_surface_saturation_and_electrolyte_depletion_stop_with_their_reasons():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(li.LithiumIonConvergenceError) as info:
            lc.run(current=lc.ONE_C, times=np.arange(0.0, 4900.0, 100.0))
    assert info.value.reason == "surface-saturation"
    words = str(info.value)
    assert "electrode" in words and "x = " in words and "t = " in words and "lower_voltage_cut_off" in words
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(li.LithiumIonConvergenceError) as info:
            lc.run(current=10 * lc.ONE_C, times=np.arange(0.0, 601.0, 5.0))
    assert info.value.reason == "electrolyte-depletion", str(info.value)
    assert "x = " in str(info.value) and "t = " in str(info.value)


def test_v13_a_step_that_fails_past_a_given_cut_off_says_so():
    # 8 equal steps to 1.05 times the time at which the negative electrode is empty on average: the step across the
    # 2.8 V cut-off saturates a particle surface (here 12 or more equal steps reach the cut-off); the words name the
    # cut-off and ask for shorter steps
    t_empty = lc.USABLE / lc.ONE_C
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(li.LithiumIonConvergenceError) as info:
            lc.run(current=lc.ONE_C, times=np.linspace(0.0, 1.05 * t_empty, 9), m=1, lower_voltage_cut_off=2.8)
    words = str(info.value)
    print(f"V13 a failed step past the cut-off: {words}")
    assert info.value.reason == "surface-saturation"
    assert "lower_voltage_cut_off = 2.8 V is set" in words and "probably crossed the cut-off" in words
    assert "give shorter steps from" in words and "set lower_voltage_cut_off" not in words


def test_v13_the_cut_off_ends_the_run_at_the_located_time_without_a_warning():
    r, words = solve(times=lc.graded(1e-3, 1.5, 50.0, 50.0, 4000.0), m=1, lower_voltage_cut_off=3.0)
    assert r.termination == "voltage cut-off" and abs(r.cell_voltage[-1] - 3.0) <= 1e-9
    assert 3000.0 < r.time[-1] < 4000.0
    assert not [w for w in words if w[0] is not li.VoltageStepWarning]


def test_v13_a_cut_off_already_passed_at_the_start_stops_at_t_0():
    r, _ = solve(current=lc.ONE_C, times=[0.0, 10.0], lower_voltage_cut_off=3.7)
    assert r.termination == "voltage cut-off at start" and r.time.tolist() == [0.0]


def test_v13_a_cut_off_passed_within_a_judged_step_stops_at_its_start():
    # U_n flat, U_p rising with theta and fast solid diffusion: V falls while the electrolyte polarises, then rises;
    # the half-step state of the first (judged) step lies below a V_min that its start and end are above
    fast = dict(diffusion_coefficient=1e-12)
    flat = li.Electrode(**{**lc.NEG, **fast},
                        open_circuit_potential=(lambda x: np.full_like(x, 0.1), lambda x: np.zeros_like(x)))
    rising = li.Electrode(**{**lc.POS, **fast},
                          open_circuit_potential=(lambda x: 4.0 + 0.1 * x, lambda x: np.full_like(x, 0.1)))
    c = li.Cell(**{**_parts(), "negative_electrode": flat, "positive_electrode": rising})
    v_mid = solve(c, times=[0.0, 300.0])[0].cell_voltage[-1]
    full = solve(c, times=[0.0, 600.0])[0].cell_voltage
    assert v_mid < min(full)
    r, _ = solve(c, times=[0.0, 600.0], lower_voltage_cut_off=0.5 * (v_mid + min(full)))
    assert r.termination == "voltage cut-off within step" and r.time.tolist() == [0.0]
    assert "(0, 300) s" in r.termination_detail


def test_v13_unit_checks_warn():
    for change, words in ((dict(neg=dict(particle_radius=6.0)), "particle_radius"),
                          (dict(pos=dict(thickness=70.0)), "thickness"),
                          (dict(neg=dict(diffusion_coefficient=2e-6)), "diffusion_coefficient"),
                          (dict(neg=dict(maximum_concentration=30.0)), "mol/L"),
                          (dict(pos=dict(maximum_concentration=50.0)), "mol/L"),
                          (dict(electrolyte=dict(initial_concentration=1.0)), "mol/L")):
        with pytest.warns(li.LithiumIonInputWarning, match=words):
            try:
                lc.run(lc.cell(**change), current=0.0)
            except (li.LithiumIonConvergenceError, ValueError):
                pass


@pytest.mark.parametrize("factor", [li.FARADAY_CONSTANT, 1 / li.FARADAY_CONSTANT])
def test_v13_a_rate_constant_off_by_the_faraday_constant_warns(factor):
    c = lc.cell(neg=dict(intercalation_rate_constant=2e-6 * factor), pos=dict(intercalation_rate_constant=1e-6 * factor))
    with pytest.warns(li.LithiumIonInputWarning, match="rate-constant check") as rec:
        try:
            lc.run(c)
        except li.LithiumIonConvergenceError:
            pass
    assert sum("rate-constant check" in str(w.message) for w in rec) == 2


def test_v13_the_summary_reports_the_start_kinetics_and_the_c_rate():
    r, words = solve()
    text = r.summary()
    assert "j0 = 0.8314" in text and "j0 = 0.8485" in text and "C-rate 0.8523" in text
    assert abs(r.c_rate - 0.852325) < 1e-5 and abs(r.usable_capacity - lc.USABLE) < 1e-6 * lc.USABLE
    assert r.limiting_electrode == "negative" and not words
    eta = r.overpotential[0]
    assert np.all(eta[:9] > 0) and np.all(eta[-8:] < 0)


@pytest.mark.parametrize("current, warns", [(560.0, False), (660.0, True), (0.02, True)])
def test_v13_the_c_rate_check(current, warns):
    words = li._input_warnings(lc.cell(), li._Discrete(lc.cell(), lc.level(1), (5, 5)), current, 0.0)
    assert any("C-rate check" in w for w in words) == warns


def test_v13_a_requested_time_beyond_the_stoichiometries_warns_before_the_run():
    disc = li._Discrete(lc.cell(), lc.level(1), (5, 5))
    words = li._input_warnings(lc.cell(), disc, lc.ONE_C, 5000.0)
    assert any("time check" in w and "4223.74" in w and "negative electrode is empty" in w for w in words)
    assert not li._input_warnings(lc.cell(), disc, lc.ONE_C, 4000.0)
    with pytest.warns(li.LithiumIonInputWarning, match="time check"):
        try:
            lc.run(times=[0.0, 5000.0], lower_voltage_cut_off=3.0)
        except li.LithiumIonConvergenceError:
            pass


def test_v13_a_coarse_first_step_warns_and_a_graded_start_does_not():
    r, words = solve(times=[0.0, 600.0], m=1)
    assert r.maximum_voltage_step_error_estimate > 1e-3
    assert [w for w in words if w[0] is li.VoltageStepWarning and "first step" in w[1]]
    r, words = solve(times=lc.graded(1e-3, 1.2, 1.0, 1.0, 60.0), m=1)
    assert r.maximum_voltage_step_error_estimate <= 1e-3 and not words


def test_v13_rounding_floor_warns_in_the_high_conductivity_limit():
    # where the warning is given the potentials are resolved only to rounding: V8 is reported there, not asserted
    r, words = solve(lc.cell(lam=3e6), times=[0.0], start_balance=False)
    assert [w for w in words if "rounding limits the resolution" in w[1]], r.rounding_floor_excess


def test_v13_d1_a_radius_in_micrometres_warns_and_fails_or_is_far_off():
    # (d1) particle radii 6 and 4 read as metres
    c = lc.cell(neg=dict(particle_radius=6.0), pos=dict(particle_radius=4.0))
    with pytest.warns(li.LithiumIonInputWarning, match="particle_radius"):
        try:
            r = lc.run(c, times=[0.0, 60.0])
            far = abs(r.cell_voltage[-1] - lc.spm_voltage(60.0, lc.ONE_C)) > 1e-2
        except li.LithiumIonConvergenceError:
            far = True
    assert far


def test_text_is_refused_and_results_are_read_only():
    with pytest.raises(TypeError):
        lc.run(current="25 A/m^2")
    r, _ = solve()
    assert not r.cell_voltage.flags.writeable and not r.particle_concentration["negative"].flags.writeable
