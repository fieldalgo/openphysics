# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.phase_change2d`` on material regions: the version 1 region form, as a document.

Checks registered before the region code of the kind (never loosened; registration and amendment 1):

- K1 document = engine: the shipped two-region example, run through ``run``, against a direct
  ``galerkin.phase_change.solve_phase_change_heat_regions`` call on the document's own mesh hand-off with this test's
  own literal values: every result array within relative 1e-12 (bit identity recorded, not asserted).
- K2 contact melting as a document (a hot inert substrate against a solid phase-change material, the engine's R2
  values), against the similarity solution written here from its closed form. x from -6 to 6 m, y from 0 to 0.03 m,
  element_size 0.015 m, 800 equal steps to 0.25 s, the initial temperature per region (300 K, 263.15 K): front
  e_s <= 1e-2, T_c within 1e-2 of (T_w - T_m), temperature L2 <= 5e-3 and nodal max <= 2e-2 of (T_w - T_i).
  The coarse K2 (amendment 1, A4): element_size 0.06 m on a 0.06 m high strip, 200 steps: e_s <= 5e-2, T_c within
  2e-2, L2 <= 1e-2, max <= 5e-2.
- K2b (amendment 1, A1) the start by region: (i) a shared node of K2's mesh against H-bar written out by hand from its
  lumped shares, 1e-12; the initial stored heat equals sum_r sum_i w_i^r H_r(T_r), 1e-12. (ii) a start whose shared
  node lands inside the plateau (fraction about 0.5, chosen by evaluating H-bar only): the same two gates, one step
  keeps the step balance (1e-12), per region the heat on its unshared nodes equals its own heat (1e-12), the heat
  moved between regions at shared nodes reported. Injection: a start from the nodal temperatures alone fails the
  total-heat gate.
- K3 per region, latent + sensible = stored and stored equals sum_i w_i^r H_r(T_i) (written here) within 1e-12
  relative; the regions' stored heat sums to the total within 1e-12; the step balance within 1e-12 of the step's
  largest rate.
- K4 K1's document in mm, degC, ms, W/(cm K) and MJ against SI: every array within relative 1e-12; save, load and
  re-run give the same arrays.
- K5 the rectangle form is unchanged: tests/simcase/test_thermal_phase_change2d.py passes unchanged (D1-D8), and
  the rectangle example's arrays are compared bit for bit against the base commit outside this file.
- K6 refusals, coded with their paths, before the solve; with amendment 1's two wall tests (A2).
- K7 the shipped example: under 60 s on one thread, its melted area grows monotonically and its heat balance meets K3.
- K7b the slot table and Studio's headless refusal (here); the units closure, capability table and provider manifest
  in their own test files.
"""
import copy
import json
import math
import time

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import erf, erfc

import galerkin.phase_change as gpc

from simcase import Document, DocumentError, examples, phase_change2d_regions, run
from simcase.phase_change2d_examples import paraffin_in_aluminium

# ---- shared helpers ------------------------------------------------------------------------------------------------


def lumped(mesh, region=None):
    """Lumped nodal weights (area / 3 per corner), of one region index or of all triangles."""
    tri, reg = np.asarray(mesh.triangles), np.asarray(mesh.regions)
    nodes = np.asarray(mesh.nodes)
    p = nodes[tri]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    keep = np.ones(len(tri), dtype=bool) if region is None else reg == region
    w = np.zeros(len(nodes))
    np.add.at(w, tri[keep].ravel(), np.repeat(area[keep] / 3.0, 3))
    return w


def h_pcm(T, cs, cl, L, Ts, Tl, f=None):
    """H(T) of a phase-change material, zero for the solid at the solidus (on an isothermal plateau, L f)."""
    T = np.asarray(T, dtype=float)
    if Tl == Ts:
        H = np.where(T < Ts, cs * (T - Ts), L + cl * (T - Tl))
        return np.where(T == Ts, L * (np.zeros_like(T) if f is None else f), H)
    cm = 0.5 * (cs + cl)
    H = np.where(T <= Ts, cs * (T - Ts), cm * (Tl - Ts) + L + cl * (T - Tl))
    return np.where((T > Ts) & (T < Tl), (cm + L / (Tl - Ts)) * (T - Ts), H)


def arrays_close(a, b, rel=1e-12):
    assert set(a) == set(b)
    worst = 0.0
    for key in a:
        x, y = np.asarray(a[key], dtype=float), np.asarray(b[key], dtype=float)
        assert x.shape == y.shape, key
        scale = max(float(np.max(np.abs(y))) if y.size else 0.0, 1e-300)
        worst = max(worst, float(np.max(np.abs(x - y))) / scale if x.size else 0.0)
    assert worst <= rel, worst
    return worst


_RUNS = {}


def example_run():
    """The shipped example, run once per session (K1, K3, K7 use it)."""
    if "example" not in _RUNS:
        t = time.perf_counter()
        _RUNS["example"] = run(Document.from_dict(examples.EXAMPLES["phase_change_paraffin_in_aluminium"]),
                               verbose=False)
        _RUNS["example_seconds"] = time.perf_counter() - t
    return _RUNS["example"]


# ---- K1 ------------------------------------------------------------------------------------------------------------

K_AL, C_AL = 200.0, 2.4e6
KS_P, KL_P, CS_P, CL_P, L_P, TS_P, TL_P = 0.24, 0.15, 1.8e6, 1.9e6, 1.9e8, 300.0, 302.0
PARAFFIN = {"thermal_conductivity": {"solid": KS_P, "liquid": KL_P},
            "volumetric_heat_capacity": {"solid": CS_P, "liquid": CL_P},
            "volumetric_latent_heat": L_P, "solidus_temperature": TS_P, "liquidus_temperature": TL_P}
ALUMINIUM = {"thermal_conductivity": K_AL, "volumetric_heat_capacity": C_AL}


def direct_example(mesh):
    """The engine called with this test's own literal values on the document's mesh."""
    return gpc.solve_phase_change_heat_regions(
        mesh, regions={"paraffin": PARAFFIN, "background": ALUMINIUM}, time=np.linspace(0.0, 600.0, 241),
        initial_temperature=np.full(len(mesh.nodes), 295.0), prescribed_temperature={},
        inward_heat_flux={"left": 2000.0}, lumped_mass=True)


RESULT_FIELDS = ("temperature", "liquid_fraction", "volumetric_enthalpy", "heat_flux", "stored_heat_per_depth",
                 "latent_heat_per_depth", "sensible_heat_per_depth", "melted_area", "reaction_heat_rate_per_depth",
                 "heat_storage_rate_per_depth", "generated_heat_rate_per_depth", "iteration_count")


def _difference(r, d):
    worst = 0.0
    for key in RESULT_FIELDS:
        a, b = np.asarray(getattr(r.solved, key), dtype=float), np.asarray(getattr(d, key), dtype=float)
        scale = max(float(np.max(np.abs(b))), 1e-300)
        worst = max(worst, float(np.max(np.abs(a - b))) / scale)
    return worst


def test_k1_document_equals_the_engine_with_the_test_s_values(record_property):
    r = example_run()
    assert list(r.mesh.region_names) == ["paraffin", "background"]
    d = direct_example(r.mesh)
    worst = _difference(r, d)
    record_property("k1_bit_identical", all(np.array_equal(np.asarray(getattr(r.solved, k)), np.asarray(getattr(d, k)))
                                            for k in RESULT_FIELDS))
    record_property("k1_worst", worst)
    assert worst <= 1e-12
    assert 0.0 < float(r.arrays()["melted_area"][-1, 0]) < 0.02 * 0.006      # part of the slab melted


def test_k1_catches_swapped_region_materials(monkeypatch):
    """Not registered: a fault injection for K1 (the two regions' materials swapped in the hand-off)."""
    real = phase_change2d_regions.solver_inputs

    def wrong(doc, mesh, region_materials):
        kw = real(doc, mesh, region_materials)
        kw["regions"] = {"paraffin": kw["regions"]["background"], "background": kw["regions"]["paraffin"]}
        return kw
    monkeypatch.setattr(phase_change2d_regions, "solver_inputs", wrong)
    doc = paraffin_in_aluminium(steps=24, t_end=60.0)
    r = run(Document.from_dict(doc), verbose=False)
    d = gpc.solve_phase_change_heat_regions(
        r.mesh, regions={"paraffin": PARAFFIN, "background": ALUMINIUM}, time=np.linspace(0.0, 60.0, 25),
        initial_temperature=np.full(len(r.mesh.nodes), 295.0), prescribed_temperature={},
        inward_heat_flux={"left": 2000.0})
    assert _difference(r, d) > 1e-6


def k1_variant(**changes):
    """Not registered: a second two-region document with a wall temperature per time, convection, a source, an
    initial temperature per region and a tabled k in the inert region, against the engine with literal values.
    (Its 306 K wall stopped at galerkin's earlier cap of 50 Newton iterations; with the cap raised it converges.)"""
    doc = paraffin_in_aluminium(steps=80, t_end=200.0)
    doc["materials"]["aluminium"]["thermal_conductivity"] = {
        "model": "temperature_table", "temperature": {"unit": "K", "values": [250, 350, 450]},
        "values": {"unit": "W/(m K)", "values": [190, 210, 220]}}
    p = doc["physics"]["pc"]
    p["initial_temperature"] = {"paraffin": "296 K", "background": "297 K"}
    p["prescribed_temperature"] = {"bottom": {"unit": "K", "values": [297] + [306] * 80}}
    p["convection"] = {"right": {"heat_transfer_coefficient": "15 W/(m^2 K)", "ambient_temperature": "293 K"}}
    p["heat_source_density"] = "1e5 W/m^3"
    for path, value in changes.items():
        *head, last = path.split(".")
        node = doc
        for key in head:
            node = node[key]
        node[last] = value
    return doc


def test_k1_variant_with_every_input_equals_the_engine():
    doc = k1_variant()
    try:
        r = run(Document.from_dict(doc), verbose=False)
    except DocumentError as exc:
        pytest.fail(f"the variant did not run: {exc}")
    mesh = r.mesh
    times = np.linspace(0.0, 200.0, 81)
    wall = {float(t): (297.0 if i == 0 else 306.0) for i, t in enumerate(times)}
    table = {"temperature": [250.0, 350.0, 450.0], "value": [190.0, 210.0, 220.0]}
    d = gpc.solve_phase_change_heat_regions(
        mesh, regions={"paraffin": PARAFFIN, "background": {"thermal_conductivity": table,
                                                            "volumetric_heat_capacity": C_AL}},
        time=times, initial_temperature={"paraffin": 296.0, "background": 297.0},
        prescribed_temperature={int(n): (lambda t: wall[float(t)]) for n in mesh.boundary["bottom"]},
        heat_source_density=1e5, inward_heat_flux={"left": 2000.0}, convection={"right": (15.0, 293.0)})
    assert _difference(r, d) <= 1e-12


# ---- K2: contact melting, the similarity solution from its closed form ----------------------------------------------

TM, TI, TW = 273.15, 263.15, 300.0
KW, CW, KS, CS, KL, CL, L = 4.0, 2.0, 2.0, 1.5, 1.0, 1.0, 10.0
HALF, T_END = 6.0, 0.25


class Contact:
    """Hot inert substrate (x < 0) against a solid PCM (x > 0), isothermal melting at TM."""

    def __init__(self):
        self.aw, self.as_, self.al = KW / CW, KS / CS, KL / CL
        self.nu = math.sqrt(self.al / self.as_)
        self.ew, self.el = math.sqrt(KW * CW), math.sqrt(KL * CL)
        self.lam = brentq(self._stefan, 1e-6, 5.0, xtol=1e-15)
        self.Tc = self._contact(self.lam)

    def _contact(self, lam):              # interface flux continuity
        b = self.el / math.erf(lam)
        return (self.ew * TW + b * TM) / (self.ew + b)

    def _stefan(self, lam):               # L ds/dt = q_liquid - q_solid at the front
        Tc = self._contact(lam)
        q_l = KL * (Tc - TM) * math.exp(-lam ** 2) / (math.erf(lam) * math.sqrt(math.pi * self.al))
        q_s = KS * (TM - TI) * math.exp(-(lam * self.nu) ** 2) / (math.erfc(lam * self.nu)
                                                                  * math.sqrt(math.pi * self.as_))
        return L * lam * math.sqrt(self.al) - (q_l - q_s)

    def front(self, t):
        return 2.0 * self.lam * math.sqrt(self.al * t)

    def temperature(self, x, t):
        x = np.asarray(x, dtype=float)
        s = self.front(t)
        substrate = self.Tc + (TW - self.Tc) * erf(-x / (2 * np.sqrt(self.aw * t)))
        liquid = self.Tc + (TM - self.Tc) * erf(x / (2 * np.sqrt(self.al * t))) / math.erf(self.lam)
        solid = TI + (TM - TI) * erfc(x / (2 * np.sqrt(self.as_ * t))) / math.erfc(self.lam * self.nu)
        return np.where(x < 0, substrate, np.where(x < s, liquid, solid))


CONTACT = Contact()
SOURCE = "nondimensional contact-melting values (not a material)"


def k2_doc(element, height, steps, *, t_end=T_END, start=(TW, TI)):
    return {"openphysics": "0.3", "name": "contact_melting",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": -HALF, "xmax": HALF, "ymin": 0, "ymax": height},
                "background": {"material": "substrate"},
                "features": [{"name": "pcm", "type": "rect", "x": 0, "y": 0, "w": HALF, "h": height,
                              "material": "pcm"}]}}},
            "materials": {"substrate": {"thermal_conductivity": "4 W/(m K)", "volumetric_heat_capacity": "2 J/(m^3 K)",
                                        "source": SOURCE},
                          "pcm": {"source": SOURCE, "phase_change": {
                              "solid": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1.5 J/(m^3 K)"},
                              "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1 J/(m^3 K)"},
                              "volumetric_latent_heat": {"value": "10 J/m^3", "accept": {"W-MAGNITUDE": SOURCE}},
                              "melting_temperature": "273.15 K"}}},
            "physics": {"pc": {"type": "thermal.phase_change2d",
                               "initial_temperature": {"background": f"{start[0]!r} K", "pcm": f"{start[1]!r} K"}}},
            "mesh": {"element_size": f"{element!r} m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [t_end * i / steps for i in range(steps + 1)]}},
            "results": {"save_fields": False, "plots": False}}


def k2_errors(r, height):
    a = r.arrays()
    x = a["node_coordinates"][:, 0]
    w = lumped(r.mesh)
    T, exact = a["temperature"][-1], CONTACT.temperature(x, T_END)
    s = CONTACT.front(T_END)
    pcm = list(r.mesh.region_names).index("pcm")
    ell = float(a["melted_area"][-1, pcm]) / height
    interface = np.abs(x) <= 1e-12 * HALF
    assert interface.sum() >= 2
    return {"e_s": abs(ell - s) / s, "Tc": abs(float(T[interface].mean()) - CONTACT.Tc) / (TW - TM),
            "l2": float(np.sqrt((w * (T - exact) ** 2).sum() / w.sum()) / (TW - TI)),
            "max": float(np.abs(T - exact).max() / (TW - TI))}


def test_k2_reference_satisfies_its_interface_and_stefan_conditions():
    t, eps = 0.1, 1e-7
    c = CONTACT
    q_sub = -KW * (c.temperature([0.0], t)[0] - c.temperature([-eps], t)[0]) / eps
    q_liq = -KL * (c.temperature([eps], t)[0] - c.temperature([0.0], t)[0]) / eps
    assert q_sub == pytest.approx(q_liq, rel=1e-5)
    s = c.front(t)
    latent = L * c.lam * math.sqrt(c.al / t)
    liquid = (c.temperature([s - eps], t)[0] - TM) / eps
    solid = (c.temperature([s + eps], t)[0] - TM) / eps
    assert latent == pytest.approx(KL * liquid + KS * solid, rel=1e-5)
    assert all(8 * math.sqrt(a * T_END) <= HALF for a in (c.aw, c.as_, c.al))


@pytest.mark.parametrize("case", ["registered", "coarse"])
def test_k2_contact_melting_as_a_document(case, record_property):
    element, height, steps, gates = {
        "registered": (0.015, 0.03, 800, {"e_s": 1e-2, "Tc": 1e-2, "l2": 5e-3, "max": 2e-2}),
        "coarse": (0.06, 0.06, 200, {"e_s": 5e-2, "Tc": 2e-2, "l2": 1e-2, "max": 5e-2})}[case]
    t = time.perf_counter()
    r = run(Document.from_dict(k2_doc(element, height, steps)), verbose=False)
    seconds = time.perf_counter() - t
    e = k2_errors(r, height)
    print(f"K2 {case}: e_s {e['e_s']:.3e}, T_c {e['Tc']:.3e}, L2 {e['l2']:.3e}, max {e['max']:.3e}; "
          f"{len(r.mesh.nodes)} nodes, {seconds:.1f} s")
    record_property(f"k2_{case}", {**e, "seconds": seconds, "nodes": len(r.mesh.nodes)})
    for key, limit in gates.items():
        assert e[key] <= limit, (key, e[key], limit)


# ---- K2b: the start by region ----------------------------------------------------------------------------------------

def _start(start, steps=1, t_end=1e-3):
    return run(Document.from_dict(k2_doc(0.015, 0.03, steps, t_end=t_end, start=start)), verbose=False)


def _shares(mesh):
    names = list(mesh.region_names)
    w_s, w_p = lumped(mesh, names.index("background")), lumped(mesh, names.index("pcm"))
    return w_s, w_p, np.flatnonzero((w_s > 0) & (w_p > 0))


def _own_heat(w_s, w_p, start):
    """sum_i w_i^r H_r(T_r) per region (the substrate's H is zero at its own start, the PCM's at its solidus)."""
    return w_s * 0.0, w_p * float(h_pcm(start[1], CS, CL, L, TM, TM))


def test_k2b_i_a_shared_node_starts_at_its_regions_own_heat():
    r = _start((TW, TI))
    w_s, w_p, shared = _shares(r.mesh)
    assert shared.size >= 2
    i = int(shared[0])
    by_hand = (w_s[i] * 0.0 + w_p[i] * CS * (TI - TM)) / (w_s[i] + w_p[i])
    H0 = r.arrays()["volumetric_enthalpy"][0]
    assert abs(H0[i] - by_hand) <= 1e-12 * abs(by_hand)
    heat_s, heat_p = _own_heat(w_s, w_p, (TW, TI))
    total = heat_s.sum() + heat_p.sum()
    assert abs(float(r.arrays()["stored_heat_per_depth"][0]) - total) <= 1e-12 * abs(total)


def _plateau_start(mesh, i):
    """The PCM start that puts shared node i half way across the plateau with the substrate at 300 K, from H-bar
    alone. At T_m the node's mixture plateau spans w_s c_w (T_m - T_w) / w to that plus w_p L / w (the substrate's
    H is zero at its own start), and the start's H-bar is w_p c_s (T_p - T_m) / w."""
    w_s, w_p, _ = _shares(mesh)
    return TM + (w_s[i] * CW * (TM - TW) + 0.5 * w_p[i] * L) / (w_p[i] * CS)


def _plateau_node(mesh, shared):
    """The shared node whose plateau start is nearest the PCM's K2 start T_i, and that start (a float)."""
    starts = np.array([_plateau_start(mesh, int(j)) for j in shared])
    k = int(np.argmin(np.abs(starts - TI)))
    return int(shared[k]), float(starts[k])


def _heat(w_s, w_p, T, f):
    """sum_i w_i^r H_r(T_i) per region from nodal values (the substrate referred to its 300 K start)."""
    return w_s * CW * (T - TW), w_p * h_pcm(T, CS, CL, L, TM, TM, f)


def test_k2b_ii_a_shared_node_starts_half_melted_and_keeps_the_heat(record_property):
    probe = _start((TW, TI))
    w_s, w_p, shared = _shares(probe.mesh)
    i, T_p = _plateau_node(probe.mesh, shared)
    assert T_p < TM
    r = _start((TW, T_p))
    a = r.arrays()
    record_property("k2b_ii", {"node": i, "pcm_start": T_p, "fraction": float(a["liquid_fraction"][0, i])})
    assert a["temperature"][0, i] == TM
    assert 0.45 < a["liquid_fraction"][0, i] < 0.55
    by_hand = w_p[i] * CS * (T_p - TM) / (w_s[i] + w_p[i])
    assert abs(a["volumetric_enthalpy"][0, i] - by_hand) <= 1e-12 * abs(by_hand)
    heat_s, heat_p = _own_heat(w_s, w_p, (TW, T_p))
    total = heat_s.sum() + heat_p.sum()
    assert abs(float(a["stored_heat_per_depth"][0]) - total) <= 1e-12 * abs(total)
    # one step from that start keeps the step balance (D4's gate)
    assert float(np.max(np.abs(r.imbalance()) / r.step_rate_scale())) <= 1e-12
    # per region on unshared nodes, each region's own heat; at shared nodes the start moves heat between regions
    unshared = np.ones(len(w_s), dtype=bool)
    unshared[shared] = False
    now = _heat(w_s, w_p, a["temperature"][0], a["liquid_fraction"][0])
    for own, there in zip((heat_s, heat_p), now):
        assert abs(there[unshared].sum() - own[unshared].sum()) <= 1e-12 * max(abs(own[unshared].sum()), 1.0)
    names = list(r.mesh.region_names)
    stored0 = a["latent_heat_per_depth"][0] + a["sensible_heat_per_depth"][0]
    moved = {"background": float(stored0[names.index("background")] - heat_s.sum()),
             "pcm": float(stored0[names.index("pcm")] - heat_p.sum())}
    print(f"K2b (ii) heat moved between regions at shared nodes at t0 (J/m): {moved}")
    record_property("k2b_moved_heat", moved)


def test_k2b_injection_a_start_from_temperatures_alone_fails_the_total_heat_gate():
    """The (ii) start rebuilt from the nodal temperatures alone (the half-melted node at H(T_m) on the lower side)
    misses the regions' own heat."""
    probe = _start((TW, TI))
    w_s, w_p, shared = _shares(probe.mesh)
    i, T_p = _plateau_node(probe.mesh, shared)
    r = _start((TW, T_p))
    heat_s, heat_p = _own_heat(w_s, w_p, (TW, T_p))
    total = heat_s.sum() + heat_p.sum()
    T0 = r.arrays()["temperature"][0]
    from_T = sum(h.sum() for h in _heat(w_s, w_p, T0, np.zeros_like(T0)))
    assert abs(from_T - total) > 1e-12 * abs(total)
    with_f = sum(h.sum() for h in _heat(w_s, w_p, T0, r.arrays()["liquid_fraction"][0]))
    assert abs(with_f - total) <= 1e-12 * abs(total)              # the same sum with the start's fractions passes


# ---- K3: per-region heat -----------------------------------------------------------------------------------------

def test_k3_per_region_heat_written_here_and_the_step_balance():
    r = example_run()
    a = r.arrays()
    names = list(r.mesh.region_names)
    T = a["temperature"]
    laws = {"paraffin": lambda T: h_pcm(T, CS_P, CL_P, L_P, TS_P, TL_P),
            "background": lambda T: C_AL * (T - 295.0)}            # the inert region referred to its own start
    latent = a["latent_heat_per_depth"]
    stored = latent + a["sensible_heat_per_depth"]                 # each region's stored heat
    np.testing.assert_allclose(stored, r.region_arrays()["stored_heat_per_depth"], rtol=1e-12, atol=0)
    for k, name in enumerate(names):
        w = lumped(r.mesh, k)
        by_hand = np.array([np.sum(w * laws[name](T[n])) for n in range(len(T))])
        scale = float(np.max(np.abs(by_hand)))
        assert float(np.max(np.abs(stored[:, k] - by_hand))) <= 1e-12 * scale, name
        f_r = np.clip((T - TS_P) / (TL_P - TS_P), 0.0, 1.0) if name == "paraffin" else np.zeros_like(T)
        L_r = L_P if name == "paraffin" else 0.0
        hand_latent = (w * L_r * f_r).sum(axis=1)
        assert float(np.max(np.abs(latent[:, k] - hand_latent))) <= 1e-12 * max(float(np.max(hand_latent)), 1.0)
        assert float(np.max(np.abs(a["melted_area"][:, k] - (w * f_r).sum(axis=1)))) <= 1e-12 * 0.02 * 0.006
    total = a["stored_heat_per_depth"]
    assert float(np.max(np.abs(stored.sum(axis=1) - total))) <= 1e-12 * float(np.max(np.abs(total)))
    assert np.all(np.abs(a["heat_rate_imbalance_per_depth"]) <= 1e-12 * r.step_rate_scale())
    assert r.summary()["energy"]["largest_relative_step_imbalance"] <= 1e-12
    # the heat put in: 2000 W/m^2 on the 10 mm left side for 600 s (no other boundary exchanges heat)
    put_in = 2000.0 * 0.01 * 600.0
    assert abs((total[-1] - total[0]) - put_in) <= 1e-9 * put_in


# ---- K4: unit identity ---------------------------------------------------------------------------------------------

def test_k4_units_round_trip_save_and_load(tmp_path):
    si = example_run()
    other = run(Document.from_dict(paraffin_in_aluminium("mm_degC_MJ")), verbose=False)
    a = si.arrays()
    arrays_close(other.arrays(), a)
    doc = Document.from_dict(paraffin_in_aluminium())
    doc.save(tmp_path / "doc.json")
    again = run(Document.load(tmp_path / "doc.json"), verbose=False).arrays()
    for key in a:
        np.testing.assert_array_equal(np.asarray(a[key]), np.asarray(again[key]))
    out = si.save(tmp_path / "out")
    from pathlib import Path
    with np.load(Path(out) / "fields.npz") as saved:
        for key in ("liquid_fraction", "melted_area", "triangle_regions", "sensible_heat_per_depth"):
            np.testing.assert_array_equal(saved[key], a[key])
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "thermal.phase_change2d-regions-result-v1"
    assert summary["mesh"]["regions"] == ["paraffin", "background"]
    assert summary["regions"]["paraffin"]["kind"] == "phase_change"
    assert summary["regions"]["background"] == {**summary["regions"]["background"], "material": "aluminium",
                                                "kind": "inert"}
    assert summary["field_locations"]["melted_area"] == "regions"


# ---- K6: refusals ----------------------------------------------------------------------------------------------------

def _refused(doc):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    found = getattr(err.value, "diagnostics", None) or [err.value]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}, str(err.value)


def _run_refused(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return (err.value.code, err.value.path), str(err.value)


def small():
    doc = paraffin_in_aluminium(steps=4, t_end=10.0)
    doc["mesh"]["element_size"] = "0.002 m"
    return doc


BASE = "geometry.components.wall"
PC = "physics.pc"


def _set(path, value):
    def change(doc):
        *head, last = path.split(".")
        node = doc
        for key in head:
            node = node[int(key)] if isinstance(node, list) else node[key]
        if value is _DROP:
            node.pop(last)
        else:
            node[last] = value
    return change


_DROP = object()
FEATURE = f"{BASE}.features"


@pytest.mark.parametrize("change,path,code,words", [
    # the region helpers' own path for a void background (shared with region heat)
    (_set("geometry.components.wall.background.material", None), "geometry.background.material", "E-CONTRACT",
     "takes no void background"),
    (_set("geometry.components.wall.features.0.material", None), f"{FEATURE}[0].material", "E-CONTRACT",
     "a void feature is not taken"),
    (_set("geometry.components.wall.dimension", "axisymmetric"), f"{BASE}.dimension", "E-CONTRACT",
     "no axisymmetric form"),
    (_set("physics.pc.material", "paraffin"), f"{PC}.material", "E-CONTRACT", "belongs to the rectangle form"),
    (_set("mesh.subdivision_count", [10, 4]), "mesh.subdivision_count", None, None),
    (lambda d: d["materials"]["aluminium"].update(phase_change=copy.deepcopy(d["materials"]["paraffin"]["phase_change"])),
     "materials.aluminium", "E-CONTRACT", "not both"),
    (lambda d: d["materials"]["aluminium"].pop("volumetric_heat_capacity"),
     "materials.aluminium.volumetric_heat_capacity", None, None),
    (_set("materials.paraffin.phase_change.solid.thermal_conductivity",
          {"model": "temperature_table", "temperature": {"unit": "K", "values": [250, 300]},
           "values": {"unit": "W/(m K)", "values": [0.25, 0.24]}}),
     "materials.paraffin.phase_change.solid.thermal_conductivity", None, None),
    (_set("physics.pc.heat_source_density", {"paraffin": "1 W/m^3"}), f"{PC}.heat_source_density", None, None),
    (_set("physics.pc.radiation", {"right": {"emissivity": 0.5, "ambient_temperature": "300 K"}}),
     f"{PC}.radiation", "E-CONTRACT", "takes no radiation"),
    (_set("physics.pc.initial_temperature", {"type": "affine", "reference_temperature": "295 K",
                                            "reference_point": ["0 m", "0 m"], "gradient": ["1 K/m", "0 K/m"]}),
     f"{PC}.initial_temperature", "E-CONTRACT", "initial temperature is not taken"),
    (_set("physics.pc.inward_heat_flux", {"left": {"unit": "W/m^2", "values": [0, 1, 1, 1, 1]}}),
     f"{PC}.inward_heat_flux.left", None, None),
    (_set("physics.pc.initial_temperature", {"paraffin": "295 K"}), f"{PC}.initial_temperature", "E-KEY-MISSING",
     "missing ['background']"),
    (_set("physics.pc.initial_temperature", {"paraffin": "295 K", "background": "295 K", "lid": "295 K"}),
     f"{PC}.initial_temperature.lid", "E-SELECTION-UNKNOWN", "no region of that name"),
    (_set("physics.pc.inward_heat_flux", {"lid": "1 W/m^2"}), f"{PC}.inward_heat_flux.lid", "E-SELECTION-UNKNOWN",
     None),
    (_set("results.plots", True), "results.plots", None, None),
])
def test_k6_refusals_by_name(change, path, code, words):
    doc = small()
    change(doc)
    codes, text = _refused(doc)
    assert any(p == path and (code is None or c == code) for c, p in codes), (codes, text)
    if words:
        assert words in text, text


def test_k6_an_initial_temperature_at_an_isothermal_melting_temperature_is_refused_per_region():
    doc = small()
    pc = doc["materials"]["paraffin"]["phase_change"]
    del pc["solidus_temperature"], pc["liquidus_temperature"]
    pc["melting_temperature"] = "301 K"
    doc["physics"]["pc"]["initial_temperature"] = {"paraffin": "301 K", "background": "301 K"}
    codes, text = _refused(doc)
    assert ("E-DOMAIN", f"{PC}.initial_temperature.paraffin") in codes, codes
    assert "is the melting temperature of 'paraffin' (region 'paraffin')" in text


def test_k6_a_physics_material_also_names_the_component():
    """The rectangle form's refusal of a material region (D6) still holds: both paths carry the diagnostic."""
    doc = small()
    doc["physics"]["pc"]["material"] = "paraffin"
    codes, text = _refused(doc)
    assert {("E-CONTRACT", f"{PC}.material"), ("E-CONTRACT", f"{BASE}.background.material")} <= codes, codes
    assert "takes one material on a homogeneous rectangle" in text


def test_k6_interface_boundary_data_is_refused():
    """A boundary name on the interface between two regions (the paraffin rectangle's tag) is not exterior."""
    doc = small()
    doc["geometry"]["components"]["wall"]["selections"] = {"slab": {"boundary": {"between": ["paraffin",
                                                                                           "background"]}}}
    doc["physics"]["pc"]["convection"] = {"slab": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                   "ambient_temperature": "295 K"}}
    codes, text = _refused(doc)
    assert any(p == f"{PC}.convection.slab" for _c, p in codes), (codes, text)
    assert "lies on an interface between two regions" in text
    doc["physics"]["pc"].pop("convection")
    doc["physics"]["pc"]["prescribed_temperature"] = {"slab": "295 K"}
    codes, text = _refused(doc)
    assert any(p == f"{PC}.prescribed_temperature.slab" for _c, p in codes), (codes, text)


def test_k6_consistent_mass_with_a_shared_melting_node_names_the_engine_reason():
    doc = small()
    doc["physics"]["pc"]["mass"] = "consistent"
    (code, path), text = _run_refused(doc)
    assert path == f"{PC}.mass" and code == "E-CONTRACT", (code, path, text)


def test_k6_a_wall_that_differs_from_a_uniform_start_names_the_array_to_write():
    doc = small()
    doc["physics"]["pc"]["prescribed_temperature"] = {"bottom": "300.5 K"}
    del doc["physics"]["pc"]["inward_heat_flux"]
    codes, text = _refused(doc)
    assert ("E-CONTRACT", f"{PC}.prescribed_temperature.bottom") in codes, codes
    advice = '"bottom": {"unit": "K", "values": [295, 300.5, 300.5, 300.5, 300.5]}'
    assert advice in text, text
    doc["physics"]["pc"]["prescribed_temperature"] = json.loads("{" + advice + "}")
    run(Document.from_dict(doc), verbose=False)


def test_k6_a2_a_wall_across_an_interface_with_different_starts_is_refused_before_the_solve(monkeypatch):
    """Amendment 1, A2: the left side crosses the paraffin when the slab reaches it; its regions start apart."""
    doc = small()
    doc["geometry"]["components"]["wall"]["features"][0].update(x=0.0, w=0.025)
    del doc["physics"]["pc"]["inward_heat_flux"]
    doc["physics"]["pc"]["initial_temperature"] = {"paraffin": "290 K", "background": "295 K"}
    doc["physics"]["pc"]["prescribed_temperature"] = {"left": {"unit": "K", "values": [295, 298, 298, 298, 298]}}

    def never(*args, **kwargs):
        raise AssertionError("the solve was reached")
    monkeypatch.setattr(gpc, "solve_phase_change_heat_regions", never)
    (code, path), text = _run_refused(doc)
    assert (code, path) == ("E-CONTRACT", f"{PC}.prescribed_temperature.left"), text
    assert "touches regions starting at paraffin 290 K, background 295 K" in text, text
    assert "give those regions one initial temperature" in text


def test_k6_a2_the_same_wall_with_equal_starts_runs():
    doc = small()
    doc["geometry"]["components"]["wall"]["features"][0].update(x=0.0, w=0.025)
    del doc["physics"]["pc"]["inward_heat_flux"]
    doc["physics"]["pc"]["initial_temperature"] = {"paraffin": "295 K", "background": "295 K"}
    doc["physics"]["pc"]["prescribed_temperature"] = {"left": {"unit": "K", "values": [295, 298, 298, 298, 298]}}
    r = run(Document.from_dict(doc), verbose=False)
    assert np.all(np.isfinite(r.arrays()["temperature"]))
    doc["physics"]["pc"]["prescribed_temperature"] = {"left": {"unit": "K", "values": [296, 298, 298, 298, 298]}}
    (code, path), text = _run_refused(doc)
    assert path == f"{PC}.prescribed_temperature.left"
    assert '"left": {"unit": "K", "values": [295, 298, 298, 298, 298]}' in text, text


# ---- review of the region form: boundary names that share mesh edges ----------------------------------------------

def _heater(touching=False):
    """The 30 x 10 mm wall with a selection ``heater`` on its left side and ``waxleft`` on the paraffin's part of it
    (the paraffin reaches the left side when ``touching``), 100 s in four steps, no boundary data yet."""
    doc = paraffin_in_aluminium(steps=4, t_end=100.0)
    doc["mesh"]["element_size"] = "0.002 m"
    wall = doc["geometry"]["components"]["wall"]
    if touching:
        wall["features"][0].update(x=0.0, w=0.025)
    wall["selections"] = {"heater": {"boundary": "left"},
                          "waxleft": {"boundary": {"between": ["paraffin", "exterior"]}, "optional": True}}
    del doc["physics"]["pc"]["inward_heat_flux"]
    return doc


FILM = {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "400 K"}


def test_a_flux_on_one_name_puts_its_exact_heat_in():
    """1000 W/m^2 on the 10 mm left side for 100 s: 1000 J per metre of depth (the reference of the refusals below)."""
    doc = _heater()
    doc["physics"]["pc"]["inward_heat_flux"] = {"heater": "1000 W/m^2"}
    stored = run(Document.from_dict(doc), verbose=False).region_arrays()["stored_heat_per_depth"].sum(axis=1)
    assert abs((stored[-1] - stored[0]) - 1000.0) <= 1e-12 * 1000.0


@pytest.mark.parametrize("touching,group,data,path,words", [
    (False, "inward_heat_flux", {"left": "1000 W/m^2", "heater": "1000 W/m^2"}, f"{PC}.inward_heat_flux",
     "'heater' and 'left' share mesh edges"),
    (True, "inward_heat_flux", {"left": "1000 W/m^2", "waxleft": "1000 W/m^2"}, f"{PC}.inward_heat_flux",
     "'left' and 'waxleft' share mesh edges"),
    (False, "convection", {"left": FILM, "heater": FILM}, f"{PC}.convection", "'heater' and 'left' share mesh edges"),
])
def test_two_names_on_the_same_edges_are_refused_by_name_before_the_solve(monkeypatch, touching, group, data, path,
                                                                           words):
    """A side and a selection of it (or of part of it) given the same data would apply it twice (review: 2000 and
    1600 J/m instead of 1000; convection 6373.6 instead of 3796.1 J/m on the reviewer's own case)."""
    doc = _heater(touching)
    doc["physics"]["pc"][group] = data

    def never(*args, **kwargs):
        raise AssertionError("the solve was reached")
    monkeypatch.setattr(gpc, "solve_phase_change_heat_regions", never)
    (code, where), text = _run_refused(doc)
    assert (code, where) == ("E-CONTRACT", path), text
    assert words in text and "give that boundary one entry" in text, text


@pytest.mark.parametrize("group,value", [("inward_heat_flux", "1000 W/m^2"), ("convection", FILM)])
def test_a_flux_or_convection_on_edges_held_at_a_temperature_under_another_name_is_refused(monkeypatch, group, value):
    """A temperature on ``heater`` and a flux on ``left``: the same edges; the flux would not act (review)."""
    doc = _heater()
    doc["physics"]["pc"][group] = {"left": value}
    doc["physics"]["pc"]["prescribed_temperature"] = {"heater": "295 K"}

    def never(*args, **kwargs):
        raise AssertionError("the solve was reached")
    monkeypatch.setattr(gpc, "solve_phase_change_heat_regions", never)
    (code, where), text = _run_refused(doc)
    assert (code, where) == ("E-CONTRACT", f"{PC}.{group}.left"), text
    assert "shares mesh edges with the prescribed-temperature boundary 'heater'" in text, text


def test_neighbouring_walls_stepped_with_the_same_array_run_and_different_arrays_are_refused():
    """A block in a bath: all four sides stepped from the start to 298 K share their corner nodes; equal value lists
    agree there (review: refused as "another temperature"). Two different lists at a corner are still refused."""
    doc = small()
    del doc["physics"]["pc"]["inward_heat_flux"]
    step = {"unit": "K", "values": [295, 298, 298, 298, 298]}
    doc["physics"]["pc"]["prescribed_temperature"] = {side: copy.deepcopy(step)
                                                      for side in ("left", "right", "bottom", "top")}
    r = run(Document.from_dict(doc), verbose=False)
    T = r.arrays()["temperature"]
    corner = int(np.argmin(np.sum(np.asarray(r.mesh.nodes) ** 2, axis=1)))       # the (0, 0) corner
    assert T[0, corner] == 295.0 and np.all(T[1:, corner] == 298.0)
    doc["physics"]["pc"]["prescribed_temperature"]["bottom"] = {"unit": "K", "values": [295, 297, 297, 297, 297]}
    (code, where), text = _run_refused(doc)
    assert where.startswith(f"{PC}.prescribed_temperature.") and "already carries another temperature" in text, text


@pytest.mark.parametrize("name", ["outer", "waxleft"])
@pytest.mark.parametrize("group,value", [("prescribed_temperature", "295 K"), ("inward_heat_flux", "10 W/m^2"),
                                         ("convection", FILM)])
def test_boundary_data_on_a_name_without_mesh_edges_is_refused_by_name(group, value, name):
    """``outer`` without a void border, and an optional selection that selects nothing (the paraffin does not reach
    the outside here): refused at the key (review: a bare KeyError)."""
    doc = _heater()
    doc["physics"]["pc"][group] = {name: value}
    (code, where), text = _run_refused(doc)
    assert (code, where) == ("E-CONTRACT", f"{PC}.{group}.{name}"), text
    assert f"no mesh edge lies on {name!r}" in text, text


def test_a_wall_at_a_melting_temperature_is_refused_only_where_it_touches_that_region(monkeypatch):
    """An isothermal paraffin melting at 300 K inside the aluminium: the left wall stepped to 300 K touches only
    aluminium and runs (review: refused for the enclosed wax); when the paraffin reaches the left side it is refused
    before the solve, with the region named."""
    doc = small()
    pc = doc["materials"]["paraffin"]["phase_change"]
    del pc["solidus_temperature"], pc["liquidus_temperature"]
    pc["melting_temperature"] = "300 K"
    del doc["physics"]["pc"]["inward_heat_flux"]
    doc["physics"]["pc"]["prescribed_temperature"] = {"left": {"unit": "K", "values": [295, 300, 300, 300, 300]}}
    r = run(Document.from_dict(doc), verbose=False)
    assert np.all(np.isfinite(r.arrays()["temperature"]))
    doc["geometry"]["components"]["wall"]["features"][0].update(x=0.0, w=0.025)

    def never(*args, **kwargs):
        raise AssertionError("the solve was reached")
    monkeypatch.setattr(gpc, "solve_phase_change_heat_regions", never)
    (code, where), text = _run_refused(doc)
    assert (code, where) == ("E-DOMAIN", f"{PC}.prescribed_temperature.left"), text
    assert "300 K is the melting temperature of 'paraffin' (region 'paraffin', which the boundary touches)" in text


def test_a_feature_fully_covered_by_a_later_one_is_named_in_the_log():
    """A chip drawn first and then covered by the paraffin has no triangles; the log names it, as the other region
    kinds do (review note: it disappeared without a word)."""
    doc = small()
    doc["geometry"]["components"]["wall"]["features"].insert(
        0, {"name": "chip", "type": "rect", "x": 0.01, "y": 0.003, "w": 0.004, "h": 0.002, "material": "aluminium"})
    r = run(Document.from_dict(doc), verbose=False)
    assert "chip" not in r.mesh.region_names
    assert "shapes fully covered by later shapes (no triangles): ['chip']" in r.log, r.log


def _validate(tmp_path, capsys, document):
    from simcase.cli import main
    path = tmp_path / "model.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    code = main(["validate", str(path), "--json"])
    report = json.loads(capsys.readouterr().out)
    return code, [(d["code"], d["path"]) for d in report["diagnostics"]], report


def _isothermal_wall(doc):
    pc = doc["materials"]["paraffin"]["phase_change"]
    del pc["solidus_temperature"], pc["liquidus_temperature"]
    pc["melting_temperature"] = "300 K"
    del doc["physics"]["pc"]["inward_heat_flux"]
    doc["physics"]["pc"]["prescribed_temperature"] = {"left": {"unit": "K", "values": [295, 300, 300, 300, 300]}}
    return doc


def test_validate_notes_the_checks_that_need_the_mesh(tmp_path, capsys):
    """validate cannot see which regions a wall touches or which edges two names hold; it exits 0 with an
    I-CHECKED-AT-RUN note at the key, and run decides (review re-check)."""
    code, found, report = _validate(tmp_path, capsys, _isothermal_wall(small()))
    assert code == 0 and report["valid"], report
    assert ("I-CHECKED-AT-RUN", f"{PC}.prescribed_temperature.left") in found, found
    doc = _heater()
    doc["physics"]["pc"]["inward_heat_flux"] = {"left": "1000 W/m^2", "heater": "1000 W/m^2"}
    code, found, _ = _validate(tmp_path, capsys, doc)
    assert code == 0 and ("I-CHECKED-AT-RUN", f"{PC}.inward_heat_flux.left") in found, found
    doc = _heater()
    doc["physics"]["pc"]["inward_heat_flux"] = {"left": "1000 W/m^2"}
    doc["physics"]["pc"]["prescribed_temperature"] = {"heater": "295 K"}
    code, found, _ = _validate(tmp_path, capsys, doc)
    assert code == 0 and ("I-CHECKED-AT-RUN", f"{PC}.inward_heat_flux.left") in found, found


def test_validate_adds_no_note_where_nothing_waits_for_the_mesh(tmp_path, capsys):
    """Two domain sides never share an edge, and a wall away from every melting temperature needs no note."""
    doc = small()
    doc["physics"]["pc"]["convection"] = {"right": FILM}
    doc["physics"]["pc"]["prescribed_temperature"] = {"bottom": {"unit": "K", "values": [295, 298, 298, 298, 298]}}
    code, found, _ = _validate(tmp_path, capsys, doc)
    assert code == 0 and not [f for f in found if f[0] == "I-CHECKED-AT-RUN"], found


# ---- K7: the shipped example -----------------------------------------------------------------------------------------

def test_k7_the_shipped_example_runs_in_under_60_s_and_melts_monotonically(record_property):
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    on_disk = json.loads((root / "examples/simcase/phase_change_paraffin_in_aluminium.json").read_text(encoding="utf-8"))
    assert on_disk == examples.EXAMPLES["phase_change_paraffin_in_aluminium"] == paraffin_in_aluminium()
    r = example_run()
    record_property("k7_seconds", _RUNS["example_seconds"])
    assert _RUNS["example_seconds"] < 60.0
    melted = r.arrays()["melted_area"][:, 0]
    assert np.all(np.diff(melted) >= 0.0) and 0.0 < melted[-1] < 0.02 * 0.006
    assert r.summary()["phase_step"]["steps_over_limit"] == 0
    assert not [d for d in r.doc.diagnostics if d.code == "W-PHASE-STEP"]


# ---- K7b: slot table and Studio --------------------------------------------------------------------------------------

def test_k7b_slot_table_and_studio_headless():
    from importlib import resources
    table = json.loads(resources.files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))
    assert table["kinds"]["thermal_phase_change2d"] == ["thermal.phase_change2d"]
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    reply = TestClient(server.app, raise_server_exceptions=False).post("/api/validate", json={"doc": small()})
    body = reply.json()
    assert body["ok"] is False
    assert body["error"] == "Studio unsupported: thermal.phase_change2d is headless Python/CLI only", body
