# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 7b corpus (cad_coupling_cases.json) checked on its own: every expected value recomputed
from the oracle (cad_coupling_oracle.py), and the oracle checked against independent computations (a finite
difference solve of R2, numerical quadrature of the tables, R1's recursion converging to its closed form, the
contract's synthetic material numbers). No implementation of contract version 14 is involved."""
import json
import math
from pathlib import Path

import cad_coupling_oracle as O
import cad_physics_oracle as P
import numpy as np
import pytest
from scipy import integrate, sparse
from scipy.sparse import linalg

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_coupling_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
T = CORPUS["tables"]


def steps(cid, op):
    return [s for s in CASES[cid]["steps"] if s["op"] == op]


def items(step, quantity):
    return [e for e in step.get("expect", step.get("each_level", [])) if e["quantity"] == quantity]


def close(a, b, rel=1e-12):
    return math.isclose(a, b, rel_tol=rel, abs_tol=0.0)


def test_corpus_shape():
    assert CORPUS["format"] == "openphysics-cad-coupling-cases"
    assert len(CASES) == len(CORPUS["cases"]) == 19
    assert all(c["status"] in ("registered", "wired") for c in CORPUS["cases"])
    for c in CORPUS["cases"]:
        assert set(c["criteria"]) <= {int(k) for k in CORPUS["criteria"]}
        assert c["start"] in (None, *CORPUS["fixtures"])
    assert "800e06018" in CORPUS["registered_against"]


def test_tables_follow_the_grammar():
    """Every registered table is valid version 14: 2 to 64 points, strictly increasing kelvin in [1, 5000], values
    in the property's range."""
    ranges = {"sigma": (0, 1e9), "e": (0, 1e13), "alpha": (-1e-4, 1e-3)}
    for name, t in T.items():
        assert list(t) == ["kelvin", "values"] and 2 <= len(t["kelvin"]) == len(t["values"]) <= 64
        assert all(1 <= k <= 5000 for k in t["kelvin"]) and all(a < b for a, b in zip(t["kelvin"], t["kelvin"][1:]))
        lo, hi = ranges["sigma" if name.startswith("sigma") else name[0] if name[0] == "e" else "alpha"]
        assert all((lo < v <= hi) if lo == 0 else (lo <= v <= hi) for v in t["values"]), name


def test_sigma_tables_give_the_registered_lines():
    for name, gamma in (("sigma_up", 0.01), ("sigma_down", -0.01)):
        t = T[name]
        assert close(O.table_value(t, 300.0), 1e5)
        for k in np.linspace(t["kelvin"][0], t["kelvin"][-1], 7):
            assert close(O.table_value(t, k), 1e5 * (1 + gamma * (k - 300.0)), 1e-12)


def test_table_integral_against_quadrature():
    for t in (T["alpha3"], T["e2"], T["e5"]):
        a, b = t["kelvin"][0] + 3.7, t["kelvin"][-1] - 11.3
        q, _ = integrate.quad(lambda x, t=t: O.table_value(t, x), a, b, points=t["kelvin"][1:-1], epsabs=0,
                              epsrel=1e-13)
        assert close(O.table_integral(t, a, b), q, 1e-11)
    with pytest.raises(ValueError):
        O.table_value(T["alpha3"], 501.0)


def test_r1_recursion_converges_to_the_closed_form():
    (st,) = steps("CJ1", "converge_time")
    (temp,) = items(st, "temperature_k_in_body")
    p = st["against_closed_form"]["params"]
    levels = st["study"]["time"]["steps"]
    want = [O.uniform_joule_be_temperature({**p, "steps": n}) for n in levels]
    assert want == temp["values"]
    closed = O.uniform_joule_temperature(p)
    assert closed == st["against_closed_form"]["value"] and close(closed, 300 + math.expm1(1.0) / 0.01)
    d = np.diff(want)
    orders = np.log2(np.abs(d[:-1] / d[1:]))
    assert all(o > 0.95 for o in orders) and abs(want[-1] - closed) < abs(want[0] - closed) / 7
    # P0 and C as the text states, and the converged loop's contraction below 0.02 per interval
    p0, g, c = O._r1(p)
    assert close(p0, 0.1) and close(c, 1.0) and g * p0 * (1000 / levels[0]) / c <= 0.02


def r2_fd(p, n=4000):
    """R2 by finite differences on n intervals with Picard on sigma, independent of the first integral."""
    x = np.linspace(0, p["L"], n + 1)
    h = x[1] - x[0]
    a = sparse.diags([2 * np.ones(n - 1), -np.ones(n - 2), -np.ones(n - 2)], [0, 1, -1]).tocsc() * p["k"] / h ** 2
    th = np.zeros(n + 1)
    for _ in range(100):
        sig = p["sigma0"] * (1 + p["gamma"] * th)
        j = p["dV"] / np.sum(h / ((sig[1:] + sig[:-1]) / 2))
        new = np.zeros(n + 1)
        new[1:-1] = linalg.spsolve(a, j * j / sig[1:-1])
        if np.max(np.abs(new - th)) < 1e-12:
            break
        th = new
    return x, th, j


def test_r2_first_integral_against_finite_differences():
    (st,) = steps("CJ2", "converge")
    temp, cur = st["errors"]
    p = temp["params"]
    x, th, j = r2_fd(p)
    assert close(O.coupled_bar_current(p), j * p["A"], 1e-6)
    assert close(O.coupled_bar_midpoint_temperature(p) - 300, th.max(), 1e-6)
    for xi in (0.002, 0.005, 0.013):
        assert abs(O.coupled_bar_profile({**p, "x": xi}) - 300 - np.interp(xi, x, th)) < 1e-5
    # the recorded value is the oracle's, written on Linux; recomputed on macOS and Windows its last bit can
    # differ (libm, scipy's quad and brentq), so within 4 ulp: far below the oracle's own epsrel of 1e-13
    assert math.isclose(cur["value"], O.coupled_bar_current(p), rel_tol=4 * np.finfo(float).eps, abs_tol=0.0)
    assert close(temp["finest_max"], O.coupled_bar_temperature_bound({**p, "h": 5e-4, "margin": 2}))
    assert close(cur["finest_max"], O.coupled_bar_current_bound({**p, "h": 5e-4, "margin": 2, "c": 2}), 1e-9)
    # the coupling matters: the uncoupled bar's midpoint is 12.5 K above 300 K, 0.75 K (50 bounds) from R2's
    uncoupled = (p["sigma0"] * p["dV"] / p["L"]) ** 2 * p["L"] ** 2 / (8 * p["k"] * p["sigma0"])
    assert uncoupled == 12.5 and abs(O.coupled_bar_midpoint_temperature(p) - 300 - uncoupled) > 20 * temp["finest_max"]


def test_r3_r4_exact_values():
    (run,) = steps("CT1", "run")
    eps = O.table_integral(T["alpha3"], 300.0, 400.0)
    assert close(eps, 6.5e-4 + (1.4e-5 + 1.4e-5 + 2e-6 / 3) / 2 * 50)
    assert items(run, "thermal_strain_extremes")[0]["value"] == eps
    assert [e["value"] for e in items(run, "face_mean_displacement_mm")] == [eps * 20, eps * 10]
    (run,) = steps("CT2", "run")
    s = items(run, "principal_stress_pa")[0]["value"][2]
    assert close(s, -1.8e11 * eps) and close(items(run, "reactions_n")[0]["value"][0], -s * 5e-5)


def test_r5_force_and_bound():
    (st,) = steps("CT3", "converge")
    (err,) = st["errors"]
    p = err["params"]
    inv, _ = integrate.quad(lambda x: 1 / O.table_value(p["E"], 300 + 200 * x / p["L"]), 0, p["L"], epsrel=1e-13)
    n = -p["A"] * p["alpha"] * 100 * p["L"] / inv
    assert close(err["value"], -n, 1e-11) and close(O.linear_e_force(p), n, 1e-11)
    assert close(n, -6000 / math.log(2), 1e-11)
    assert close(err["finest_max"], O.linear_e_reaction_bound({**p, "h": 5e-4, "c": 2, "margin": 2}))


def test_synthetic_material_numbers():
    """Contract version 14 section 15's numbers for the synthetic material."""
    p = {"E": 1e9, "nu": 0.25, "alpha": 1e-3, "T0": 300.0, "rho_c": 3.8e6}
    syn = CORPUS["materials"]["synthetic"]
    assert syn["density"] * syn["specific_heat"] == p["rho_c"]
    assert close(O.beta(p), 2e6) and close(O.p_wave_modulus(p), 1.2e9) and close(O.strain_capacity(p), 2e6)
    assert close(O.coupling_number(p), 0.5) and close(O.uniaxial_capacity(p), 3e6)
    assert close(O.uniaxial_capacity(p), O.strain_capacity(p) * (1 + O.coupling_number(p)))
    assert close(p["rho_c"] / O.strain_capacity(p), 1.9)


def test_r7_r9_values():
    (run,) = [s for s in steps("CE7", "run") if s.get("label") == "coupled"]
    p = {"E": 1e9, "nu": 0.25, "alpha": 1e-3, "T0": 300.0, "rho_c": 3.8e6, "q": 3.8e6, "vol": 1e-6}
    assert [e["value"] for e in items(run, "temperature_k_in_body")] == [305.0, 310.0]
    assert close(items(run, "thermoelastic_w_each_interval")[0]["value"], -1.8)
    assert close(items(run, "stored_j")[0]["value"], 20.0)
    # balance with the equation's capacity: rho c_eps V theta' - q V - thermoelastic = 2 - 3.8 + 1.8 = 0
    assert abs(O.strain_capacity(p) * p["vol"] - p["q"] * p["vol"] + 1.8) < 1e-12
    (run,) = steps("CE9", "run")
    assert close(items(run, "temperature_k_in_body")[0]["value"], 319.0)
    assert close(items(run, "stored_j")[0]["value"], 38.0)
    assert close(items(run, "principal_stress_pa")[0]["value"][0], -3.8e7)


def test_r8_reference_bounds_and_what_it_distinguishes():
    (st,) = steps("CE8", "converge_space")
    t, u = st["outputs"]
    p = t["params"]
    assert close(t["value"], P.slab_temperature({**p, "rho_c": 3e6, "x": p["L"]}), 1e-13)
    assert close(t["tol"]["abs"], O.uniaxial_end_temperature_bound(t["tol"]["params"]))
    assert close(u["tol"]["abs"], O.uniaxial_end_displacement_bound(u["tol"]["params"]))
    # int theta dz by quadrature of the series, against the stored-heat form
    q, _ = integrate.quad(lambda z: O.slab.slab_temperature({**p, "rho_c": 3e6, "x": z}) - 300.0, 0, p["L"],
                          epsrel=1e-12)
    assert close(u["value"], 1e3 * 2e6 / 1.2e9 * q, 1e-9)
    for wrong in st["distinguishes"].values():
        assert abs(wrong - t["value"]) > 20 * t["tol"]["abs"]


def test_assembly_and_three_field_cases():
    (run,) = steps("CA1", "run")
    p = items(run, "current_a")[0]["params"]
    p0, g, c = O._r1(p)
    assert close(p0, 0.2) and close(c, 2.0) and close(g * p0 / c, 1e-3)
    want = O.uniform_joule_be_temperature({**p, "steps": 100})
    assert items(run, "temperature_k_in_body")[0]["value"] == want
    r1 = steps("CJ1", "converge_time")[0]["against_closed_form"]["params"]
    assert want == O.uniform_joule_be_temperature({**r1, "steps": 100})        # the same gamma P0 / C and P0 / C
    (run,) = steps("C3F", "run")
    p = items(run, "current_a")[0]["params"]
    assert close(O._r1(p)[2], 2.0)
    temp = items(run, "temperature_k_in_body")[0]["value"]
    assert temp == O.uniform_joule_be_temperature({**p, "steps": 100})
    assert close(items(run, "principal_stress_pa")[0]["value"][0], -2e6 * (temp - 300))


def test_refusal_cases():
    cr2 = steps("CR2", "refused")
    p = {"sigma0": 1e5, "gamma": 0.01, "dV": 0.02, "L": 0.02, "A": 5e-5, "rho_c": 1e6, "vol": 1e-6, "T0": 300.0}
    t_cross = 1000 * math.log1p(100 * 0.01)
    assert t_cross < cr2[0]["study"]["time"]["end_s"] and close(O.uniform_joule_temperature({**p, "t": t_cross}), 400)
    assert cr2[1]["params"]["kelvin"] < T["alpha3"]["kelvin"][0]
    (cr5,) = steps("CR5", "refused")
    assert cr5["params"]["capacity_j_m3_k"] == -3e5
    (first, second) = steps("CR4", "refused")
    assert first["params"]["iterations"] == second["params"]["iterations"] == 1
    reads = steps("CR1", "read_refused")
    assert len({r["label"] for r in reads}) == len(reads) == 20
    assert len(steps("CR1", "read_refused")[1]["edit"]["value"]["kelvin"]) == 65


def test_version_identity_names_wired_cases():
    """VI1 names wired cases of the earlier corpora. Stage 7a's corpus lands before stage 7b (contract version 14:
    implementation after 7a lands); until it is in the tree, its entries are checked by name only."""
    (st,) = steps("VI1", "version_identity")
    for name, cid in st["cases"]:
        if name == "cad_assembly_cases.json" and not (HERE / name).exists():
            assert cid in ("AS4", "AS7", "AS29")
            continue
        corpus = json.loads((HERE / name).read_text(encoding="utf-8"))
        (case,) = [c for c in corpus["cases"] if c["id"] == cid]
        assert case["status"] == "wired", (name, cid)


def test_page_lists_every_case():
    for page in ("docs/packages/simcase/cad_coupling_acceptance.md",
                 "docs/locales/ko/pages/packages/simcase/cad_coupling_acceptance.md"):
        text = (HERE.parents[1] / page).read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page, cid)


def first_table_fault(table, path, lo, hi):
    """Contract version 14 section 4 (d986a15a8): the first fault of a table in its order, (code, path)."""
    if not isinstance(table, dict) or list(table) != ["kelvin", "values"]:
        return "CAD_SCHEMA", path
    ks, vs = table["kelvin"], table["values"]
    if not isinstance(ks, list) or not isinstance(vs, list) or not 2 <= len(ks) <= 64 or len(vs) != len(ks):
        return "CAD_SCHEMA", path
    for name, entries in (("kelvin", ks), ("values", vs)):
        for k, x in enumerate(entries):
            if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
                return "CAD_SCHEMA", f"{path}/{name}/{k}"
    for k, x in enumerate(ks):
        if not 1 <= x <= 5000:
            return "CAD_RANGE", f"{path}/kelvin/{k}"
    for k in range(1, len(ks)):
        if not ks[k] > ks[k - 1]:
            return "CAD_SCHEMA", f"{path}/kelvin/{k}"
    for k, x in enumerate(vs):
        if not (lo < x <= hi if lo == 0 else lo <= x <= hi):
            return "CAD_RANGE", f"{path}/values/{k}"
    return None


def test_cr1_table_paths_follow_the_contract_order():
    ranges = {"electrical_conductivity": (0, 1e9), "thermal_expansion": (-1e-4, 1e-3)}
    checked = 0
    for r in steps("CR1", "read_refused"):
        key = r["edit"].get("material_key")
        if key in ranges:
            assert r["path_exact"]
            want = first_table_fault(r["edit"]["value"], f"/materials/0/{key}", *ranges[key])
            assert want == (r["code"], r["path"]), (r["label"], want)
            checked += 1
    assert checked == 11


COUPLING_KEYS = {"joule": ["tolerance_k", "iterations", "relaxation"],
                 "thermo_structural": ["thermoelastic", "tolerance_k", "iterations", "relaxation"]}
COUPLING_RANGES = {"tolerance_k": (1e-12, 1.0, False), "iterations": (1, 200, False), "relaxation": (0.0, 1.0, True)}


def first_coupling_fault(study, path):
    """Contract version 14 section 5 (4333ccd06): the first fault of a study's coupling, (code, path)."""
    c, keys = study["coupling"], COUPLING_KEYS.get(study["kind"])
    if keys is None or not isinstance(c, dict) or any(k not in keys for k in c) \
            or list(c) != [k for k in keys if k in c]:
        return "CAD_SCHEMA", path
    for k in c:
        v = c[k]
        ok = isinstance(v, bool) if k == "thermoelastic" else not isinstance(v, bool) and (
            isinstance(v, int) or (isinstance(v, float) and v.is_integer()) if k == "iterations"
            else isinstance(v, (int, float)) and math.isfinite(v))
        if not ok:
            return "CAD_SCHEMA", f"{path}/{k}"
    for k in c:
        if k in COUPLING_RANGES:
            lo, hi, open_low = COUPLING_RANGES[k]
            if not ((lo < c[k] <= hi) if open_low else (lo <= c[k] <= hi)):
                return "CAD_RANGE", f"{path}/{k}"
    return None


def test_cr1_coupling_paths_follow_the_contract_order():
    checked = 0
    for r in steps("CR1", "read_refused"):
        study = r["edit"].get("study")
        if study and "coupling" in study:
            assert r["path_exact"]
            assert first_coupling_fault(study, "/studies/0/coupling") == (r["code"], r["path"]), r["label"]
            checked += 1
    assert checked == 7


def test_ce7_relaxes_the_free_body_loop_and_cr6_does_not():
    """A free body's staggered loop multiplies the change by -3 T0 alpha beta / rho c_eps per iterate (-0.9 with
    the synthetic material): at omega = 1, 50 iterations leave 0.9^50 of it; CE7's omega = 0.5 makes it 0.05."""
    p = {"E": 1e9, "nu": 0.25, "alpha": 1e-3, "T0": 300.0, "rho_c": 3.8e6}
    factor = -3 * p["T0"] * p["alpha"] * O.beta(p) / O.strain_capacity(p)
    assert math.isclose(factor, -0.9, rel_tol=1e-12) and abs(factor) ** 50 > 1e-3
    (run,) = [s for s in steps("CE7", "run") if s.get("label") == "coupled"]
    omega = run["study"]["coupling"]["relaxation"]
    assert omega == 0.5 and abs(1 - omega + omega * factor) <= 0.05 + 1e-12
    assert run["study"]["coupling"]["tolerance_k"] == 1e-9
    (refusal,) = steps("CR6", "refused")
    assert "relaxation" not in refusal["study"]["coupling"] and refusal["params"]["iterations"] == 50
    assert {k: v for k, v in run["study"].items() if k != "coupling"} == \
        {k: v for k, v in refusal["study"].items() if k != "coupling"}
    assert [s for s in CASES["CE7"]["steps"] if s["op"] in ("set_material", "set_body", "set_condition")] == \
        [s for s in CASES["CR6"]["steps"] if s["op"] in ("set_material", "set_body", "set_condition")]
