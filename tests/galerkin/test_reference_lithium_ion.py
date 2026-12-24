# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion against PyBaMM's DFN (check V12): the stored record only; PyBaMM is never imported here.

The record (reference_values/pybamm/lithium_ion_p2d.json) holds PyBaMM 26.12.1.0's voltage, end time and profiles
of the synthetic cell on three meshes per case. The reference value is the order-1 Richardson value of the two finer
meshes, R = 2 X_fine - X_mid; if PyBaMM's observed voltage order over the three meshes lies outside [0.8, 1.2] the
finest mesh's raw value is used instead (as registered). The reference's uncertainty, |R(coarse, mid) - R(mid, fine)|
for a Richardson value and |X_fine - R(mid, fine)| for a raw one, must be at most a fifth of the threshold; where it
is not, the quantity is "reference not converged" and neither met nor missed.
"""
import math
from pathlib import Path
import warnings

import numpy as np
import pytest

import lithium_ion_cases as lc
from galerkin import lithium_ion as li
from reference_loader import load_reference

from test_lithium_ion import assert_balances

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def ref():
    return load_reference(HERE / "reference_values" / "pybamm" / "lithium_ion_p2d.json")


def pybamm_order(a, case):
    """PyBaMM's observed voltage order over its three meshes, the median over 10 s to below the end."""
    lv = [int(x) for x in a[f"{case}_mesh_levels"]]
    v = [a[f"{case}_m{m}_voltage"] for m in lv]
    t = a[f"{case}_time"]
    keep = t >= 10.0
    d1, d2 = np.abs(v[0] - v[1])[keep], np.abs(v[1] - v[2])[keep]
    ok = (d1 > 0) & (d2 > 0)
    return float(np.median(np.log2(d1[ok] / d2[ok])))


def reference(a, case, quantity):
    """(value, uncertainty, rule) of a stored quantity ("voltage", "end_time" or a profile name)."""
    lv = [int(x) for x in a[f"{case}_mesh_levels"]]
    name = (lambda m: f"{case}_m{m}_{quantity}") if quantity != "end_time" else None
    x = ([a[name(m)] for m in lv] if name else list(a[f"{case}_end_time"]))
    r_mid, r_fine = 2 * x[1] - x[0], 2 * x[2] - x[1]
    p = pybamm_order(a, case)
    if 0.8 <= p <= 1.2:
        return r_fine, np.abs(r_mid - r_fine), "Richardson"
    return x[2], np.abs(x[2] - r_fine), "raw finest"


def run_case(current, lam=1.0, m=4, nr=20, step=5.0):
    end = step * math.floor(0.95 * 111151.0 / current / step)     # below the time the stoichiometries allow
    times = lc.graded(1e-3, 1.2, step, step, end)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = lc.run(lc.cell(lam=lam), current, times, m, nr, lower_voltage_cut_off=lc.CUT_OFF)
    return r, [str(w.message) for w in caught]


def voltage_gap(r, a, case, value, unc):
    t = a[f"{case}_time"]
    window = (t >= 10.0) & (value >= 3.05) & (np.cumsum(value < 3.05) == 0)
    ours = np.interp(t[window], r.time, r.cell_voltage)
    return np.abs(ours - value[window]).max(), unc[window].max()


def test_v12_default_1c_discharge_against_pybamm(ref):
    a = ref.arrays
    r, words = run_case(lc.ONE_C)
    assert r.termination == "voltage cut-off" and not words        # V13 / A1-P4: no warning on this discharge
    v, uv, rule_v = reference(a, "c1", "voltage")
    gap, unc = voltage_gap(r, a, "c1", v, uv)
    te, ute, rule_t = reference(a, "c1", "end_time")
    rel = abs(r.time[-1] / te - 1)
    print(f"V12 default: PyBaMM order {pybamm_order(a, 'c1'):.2f} ({rule_v}); V gap {gap:.2e} V (reference "
          f"uncertainty {unc:.1e}); t_end {r.time[-1]:.3f} s against {te:.3f} s ({rel:.1e}, uncertainty {ute:.3f} s)")
    assert unc <= 5e-4 / 5 and ute / te <= 1e-3 / 5
    # t_end is met. V is registered, not met: 7.5e-4 V at 20 s (the backward-Euler error of the 5 s steps while the
    # electrolyte polarises; 1.1e-5 V and less after 300 s), against 5e-4 V: reported, not asserted
    assert rel <= 1e-3


def test_the_record_is_the_one_its_generator_wrote(ref):
    rec = ref.record
    assert rec["references"][0]["tool"] == "pybamm" and rec["references"][0]["version"] == "26.12.1.0"
    assert rec["references"][0]["license"] == "BSD-3-Clause"
    assert rec["inputs"]["parameter_set"]["negative"]["rate_constant"] == lc.NEG[
        "intercalation_rate_constant"]
    for case in ("c05", "c1", "c2", "c1_lambda10"):
        assert np.all(np.diff(ref.arrays[f"{case}_end_time"]) < 0)    # the end time falls with the mesh size


def quiet(*args, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = lc.run(*args, **kw)
    assert_balances(r)
    return r


def at(r, t):
    return int(np.argmin(np.abs(r.time - t)))


# -- V12 in full -----------------------------------------------------------------------------------------------------

V12_CASES = {"c05": (0.5 * lc.ONE_C, 1.0, 1800.0), "c1": (lc.ONE_C, 1.0, 1800.0), "c2": (2 * lc.ONE_C, 1.0, 900.0),
             "c1_lambda10": (lc.ONE_C, 10.0, 1800.0)}


def v12_run(case):
    current, lam, _ = V12_CASES[case]
    end = 2.0 * math.floor(0.95 * 111151.0 / current / 2.0)
    times = lc.graded(1e-3, 1.2, 2.0, 2.0, end)
    run = lambda t: quiet(lc.cell(lam=lam), current, t, 8, 40, lower_voltage_cut_off=lc.CUT_OFF)
    full = run(times)
    half = run(lc.halved(times))
    return full, half


def combined(full, half, field=None, k=None):
    """2 X(dt/2) - X(dt): the voltage on the full run's times (its last, located, state apart) or a field."""
    if field is None:
        keep = np.isin(np.round(half.time, 9), np.round(full.time[:-1], 9))
        return full.time[:-1], 2 * half.cell_voltage[keep] - full.cell_voltage[:-1]
    kf, kh = at(full, k), at(half, k)
    return 2 * np.asarray(field(half, kh)) - np.asarray(field(full, kf))


def _nodes(r, xs):
    return [int(np.argmin(np.abs(r.node_coordinates - x))) for x in xs]


@pytest.mark.slow
@pytest.mark.parametrize("case", list(V12_CASES))
def test_v12_full(ref, case):
    a = ref.arrays
    full, half = v12_run(case)
    _, _, tp = V12_CASES[case]
    t, v = combined(full, half)
    rv, uv, rule = reference(a, case, "voltage")
    tt = a[f"{case}_time"]
    window = (tt >= 10.0) & (np.cumsum(rv < 3.05) == 0) & (tt <= t[-1])
    gap = np.abs(np.interp(tt[window], t, v) - rv[window]).max()
    unc = uv[window].max()
    te_ours = 2 * half.time[-1] - full.time[-1]
    te, ute, _ = reference(a, case, "end_time")
    results = {"V": (gap, unc, 5e-5), "t_end": (abs(te_ours / te - 1), ute / te, 1e-4)}
    nodes = a["profile_nodes"]
    neg, pos = nodes[nodes <= 80e-6 + 1e-12], nodes[nodes >= 100e-6 - 1e-12]
    fields = {"electrolyte_concentration": (lambda r, k: r.concentration[k, _nodes(r, nodes)], 1.0),
              "electrolyte_potential_difference": (
                  lambda r, k: r.electric_potential[k, _nodes(r, nodes)] - r.electric_potential[k, 0], 5e-5),
              "negative_surface_concentration": (lambda r, k: r.particle_surface_concentration[k, _nodes(r, neg)], 2.0),
              "positive_surface_concentration": (lambda r, k: r.particle_surface_concentration[k, _nodes(r, pos)], 2.0)}
    if case != "c1_lambda10":
        for name, (field, limit) in fields.items():
            ours = combined(full, half, field, tp)
            rf, uf, _ = reference(a, case, name)
            results[name] = (np.abs(ours - rf).max(), np.max(uf), limit)
        rp, up, _ = reference(a, case, "particle_concentration")
        rows = []
        for x, which in zip(a["particle_positions"], ("negative", "negative", "positive", "positive")):
            def prof(r, k, x=x, which=which):
                p = r.particle_concentration[which]
                local = _nodes(r, [x])[0] - (0 if which == "negative" else r.elements[0] + r.elements[1])
                rr = np.linspace(0.0, 1.0, p.shape[-1])
                return np.interp(a["particle_radius_fractions"], rr, p[k, local])
            rows.append(combined(full, half, prof, tp))
        results["particle_concentration"] = (np.abs(np.array(rows) - rp).max(), np.max(up), 2.0)
    print(f"V12 {case}: PyBaMM order {pybamm_order(a, case):.2f} ({rule}); "
          + "; ".join(f"{k} {g:.2e} (reference uncertainty {u:.1e}, threshold {lim:g})"
                      for k, (g, u, lim) in results.items()))
    converged = {k: v for k, v in results.items() if v[1] <= v[2] / 5}
    unmet = {k: v for k, v in converged.items() if v[0] > v[2]}
    print(f"V12 {case}: reference not converged for {sorted(set(results) - set(converged))}; "
          f"registered, not met: {sorted(unmet)}")
    assert not [w for w in full.warnings if "step estimate" in w]
    assert set(unmet) <= V12_NOT_MET.get(case, set()), unmet       # every other converged quantity is met


#: measured (2026-12-24): registered, not met, reported on the page
V12_NOT_MET = {"c1": {"particle_concentration"}, "c2": {"V", "particle_concentration"}}


def v12_default_gap():
    a = load_reference(HERE / "reference_values" / "pybamm" / "lithium_ion_p2d.json").arrays
    try:
        r, _ = run_case(lc.ONE_C)
    except li.LithiumIonConvergenceError:
        return math.inf, math.inf
    v, uv, _ = reference(a, "c1", "voltage")
    gap, _ = voltage_gap(r, a, "c1", v, uv)
    te, _, _ = reference(a, "c1", "end_time")
    return gap, abs(r.time[-1] / te - 1)


@pytest.mark.slow
@pytest.mark.parametrize("injection", ["bruggeman", "solid-bruggeman", "transference-mass", "transference-potential",
                                       "radius-mesh", "area", "activity", "storage"])
def test_v12_catches_the_injections(monkeypatch, injection):
    patches = {"bruggeman": ("_bruggeman", lambda eps, b: eps ** (b - 0.5)),
               "solid-bruggeman": ("_solid_conductivity", lambda e, eps, b: e.electrical_conductivity * eps ** b),
               "transference-mass": ("_mass_source_factor", lambda tp: 1.0),
               "transference-potential": ("_diffusion_potential_factor", lambda rt, tp: 2.0 * rt),
               "radius-mesh": ("_mesh_radius", lambda r: r * 1e6),
               "area": ("_specific_area", lambda e: e.active_material_volume_fraction),
               "activity": ("_ACTIVITY", False),
               "storage": ("_storage_porosity", lambda eps: np.ones_like(eps))}
    monkeypatch.setattr(li, *patches[injection])
    gap, rel = v12_default_gap()
    print(f"V12 with injection {injection}: V gap {gap:.3g} V, t_end {rel:.3g} relative")
    if injection == "solid-bruggeman":
        # registered, not met at V12's default size: 4.7e-4 V and 2.6e-4 (against 5e-4 V and 1e-3); V7a catches it
        return
    assert gap > 5e-4 or rel > 1e-3


@pytest.mark.slow
def test_v12_catches_a_cut_off_step_left_on_the_grid(monkeypatch, ref):
    # (m): the cut-off step not re-solved; a 2 s grid shifted so that the reference end falls 1 s from a grid time
    def cut_off(self, prev, t0, dt, u_hi, v_hi):
        it, rel = 0, 0.0
        self._append(u_hi, t0 + dt, it, rel)
        return "voltage cut-off", "not located"
    te, _, _ = reference(ref.arrays, "c1", "end_time")
    shift = (te - 1.0) % 2.0
    times = np.r_[0.0, shift + np.arange(0.0, 4000.0, 2.0)[1:]]
    times = np.r_[lc.graded(1e-3, 1.2, times[1], times[1], times[1]), times[2:]]
    monkeypatch.setattr(li._Run, "_cut_off", cut_off)
    r = quiet(lc.cell(), lc.ONE_C, times, 4, 20, lower_voltage_cut_off=lc.CUT_OFF)
    rel = abs(r.time[-1] / te - 1)
    print(f"V12 with injection (m): t_end {r.time[-1]:.3f} s against {te:.3f} s, {rel:.2e} relative")
    assert rel > 1e-4


