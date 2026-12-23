# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.phase_change2d``: melting and freezing by the enthalpy method on a rectangle, as a document.

Checks registered before the implementation (never loosened; registration, amendments 1 and 2):

- D1 document = engine: a rectangle document and a mushy variant, run through ``run``, against a direct
  ``galerkin.phase_change.solve_phase_change_heat`` call this test writes with its own literal values (four
  different numbers for k_s, k_l, c_s, c_l): every array within relative 1e-12 (bit identity recorded on Linux).
  D1 is the only check that catches a wrong key mapping, so two fault injections (solid and liquid swapped; k and c
  swapped) must make it fail.
- D2 two-phase Neumann problem (the engine's P2): T_m = 273.15 K, wall 283.15 K, initial 263.15 K, k_l = c_l = 1,
  k_s = 2, c_s = 1.5, L = 10 (SI), X = 4 m, ny = 1. It starts from the uniform solid at t = 0, with the wall sampled
  263.15 K at t = 0 and 283.15 K after. The reference is the similarity solution, with lambda from
  St_l / (e^{l^2} erf l) - St_s / (nu e^{nu^2 l^2} erfc(nu l)) = l sqrt(pi), written here without galerkin.
  - Gates at n = 400 cells and 800 equal steps to 0.25 s: the melted length's relative error e_s <= 1e-2; the
    temperature error, lumped L2 <= 5e-3 and nodal maximum <= 2e-2 of the wall-to-initial difference; the wall
    heat within 1e-2 of the exact.
  - Reported, not gated: n = 100 and 200, the pairwise orders, and e_s at 0.05, 0.1 and 0.25 s (amendment 1, A3).
- D3 unit round trip: D2 in mm, degC, ms, W/(cm K), MJ/(m^3 K) and MJ/m^3 against the SI document, every array within
  relative 1e-12; save, load and re-run give the same arrays. (Amendment 3, post hoc: the registration named kJ/m^3
  and kJ/(m^3 K), which the registry does not accept for these quantities; MJ takes their place.)
- D4 energy: each step's imbalance <= 1e-12 of the step's largest summed rate. The cumulative stored heat equals the
  summed storage rates, and latent + sensible = stored, within relative 1e-12.
- D5 zero latent heat: L = 0, equal phases, consistent mass, against the same rectangle as thermal.transient2d:
  temperature history within relative 1e-10.
- D6 refusals, coded with their paths, before the solve.
- D7 format and Studio: the kind is in the slot table; Studio refuses it with the headless words.
- D8 (amendment 1, A1): a strip heated by a constant flux, taken from 10 K below the solidus to 10 K above the
  liquidus, in one step and in 200 steps, isothermal and mushy. The stored heat gained equals the heat put in,
  within 1e-12 relative, and the latent part equals L times the area. W-PHASE-STEP (more than 5 % of the nodes going
  fully solid to fully liquid in one step) is on the one-step run and not on the 200-step run.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import erf, erfc

import galerkin.phase_change as gpc
from galerkin import rectangle_mesh

from simcase import Document, DocumentError, examples, phase_change2d, run

ROOT = Path(__file__).resolve().parents[2]
TM, TW, TI = 273.15, 283.15, 263.15
KL, CL, KS, CS, LAT = 1.0, 1.0, 2.0, 1.5, 10.0
X, T_END = 4.0, 0.25


def strip(n=400, steps=800, *, unit_set="si", t_end=T_END):
    """D2 as a document: the shipped example is this at n = 400 and 800 steps."""
    times = [t_end * i / steps for i in range(steps + 1)]
    if unit_set == "si":
        geometry = {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": X, "ymin": 0, "ymax": X / n}}
        wall = {"unit": "K", "values": [TI] + [TW] * steps}
        temps = {"melting_temperature": f"{TM!r} K"}, f"{TI!r} K"
        known = {"accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}
        props = ({"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": {"value": "1.5 J/(m^3 K)", **known}},
                 {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": {"value": "1 J/(m^3 K)", **known}},
                 {"value": "10 J/m^3", **known})
        study = {"unit": "s", "values": times}
    else:
        geometry = {"length_unit": "mm", "depth": None,
                    "domain": {"xmin": 0, "xmax": 4000, "ymin": 0, "ymax": 4000 / n}}
        wall = {"unit": "degC", "values": [-10] + [10] * steps}
        temps = {"melting_temperature": "0 degC"}, "-10 degC"
        props = ({"thermal_conductivity": "0.02 W/(cm K)", "volumetric_heat_capacity": "1.5e-6 MJ/(m^3 K)"},
                 {"thermal_conductivity": "0.01 W/(cm K)", "volumetric_heat_capacity": "1e-6 MJ/(m^3 K)"},
                 {"value": "1e-5 MJ/m^3", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}})
        study = {"unit": "ms", "values": [1000 * t for t in times]}
    return {"openphysics": "0.3", "name": "Melting of a strip, Neumann's solution", "geometry": geometry,
            "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
                                  "phase_change": {"solid": props[0], "liquid": props[1],
                                                   "volumetric_latent_heat": props[2], **temps[0]}}},
            "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": temps[1],
                               "prescribed_temperature": {"left": wall}}},
            "mesh": {"subdivision_count": [n, 1]}, "study": {"type": "transient", "time": study},
            "results": {"save_fields": True, "plots": False}}


# -- the Neumann reference (written from the closed form alone) ----------------------------------------------

def neumann():
    al, as_ = KL / CL, KS / CS
    nu = math.sqrt(al / as_)
    st_l, st_s = CL * (TW - TM) / LAT, CS * (TM - TI) / LAT
    f = lambda lam: st_l / (math.exp(lam ** 2) * math.erf(lam)) - st_s / (
        nu * math.exp(nu ** 2 * lam ** 2) * math.erfc(nu * lam)) - lam * math.sqrt(math.pi)
    lam = brentq(f, 1e-6, 5.0, xtol=1e-15)
    return lam, nu, al, as_


def exact(x, t):
    lam, nu, al, as_ = neumann()
    s = 2 * lam * math.sqrt(al * t)
    x = np.asarray(x, dtype=float)
    liquid = TW - (TW - TM) * erf(x / (2 * np.sqrt(al * t))) / math.erf(lam)
    solid = TI + (TM - TI) * erfc(x / (2 * np.sqrt(as_ * t))) / math.erfc(nu * lam)
    return np.where(x < s, liquid, solid), s


def wall_heat(t):
    """Heat that entered through the wall up to t, per unit wall area: int k_l (T_w - T_m) / (erf l sqrt(pi a t))."""
    lam, nu, al, as_ = neumann()
    return 2 * KL * (TW - TM) * math.sqrt(t) / (math.erf(lam) * math.sqrt(math.pi * al))


def errors(result, t_index=-1):
    a = result.arrays()
    t = float(a["time"][t_index])
    x = a["node_coordinates"][:, 0]
    w = result.weights
    Te, s = exact(x, t)
    T = a["temperature"][t_index]
    e_s = abs(float(a["melted_length"][t_index]) - s) / s
    l2 = math.sqrt(float(np.sum(w * (T - Te) ** 2) / np.sum(w))) / (TW - TI)
    mx = float(np.max(np.abs(T - Te))) / (TW - TI)
    return e_s, l2, mx


def test_d2_the_reference_satisfies_the_stefan_condition():
    lam, nu, al, as_ = neumann()
    t = 0.25
    s = 2 * lam * math.sqrt(al * t)
    h = 1e-7
    dTl = (exact(s - h, t)[0] - exact(s - 2 * h, t)[0]) / h
    dTs = (exact(s + 2 * h, t)[0] - exact(s + h, t)[0]) / h
    speed = lam * math.sqrt(al / t)
    assert LAT * speed == pytest.approx(-KL * dTl + KS * dTs, rel=1e-4)


def test_d2_two_phase_neumann_strip(record_property):
    rows = []
    for n in (100, 200, 400):
        r = run(Document.from_dict(strip(n=n, steps=2 * n)), verbose=False)
        e = errors(r)
        early = {}
        times = np.asarray(r.arrays()["time"])
        for t in (0.05, 0.1, 0.25):
            k = int(np.argmin(np.abs(times - t)))
            early[t] = errors(r, k)[0]
        reaction = np.asarray(r.solved.reaction_heat_rate_per_depth)
        dt = np.diff(times)
        heat_in = float(np.sum(dt * reaction.sum(axis=1))) / r.height()
        rows.append((n, *e, abs(heat_in - wall_heat(T_END)) / wall_heat(T_END), early))
    for n, e_s, l2, mx, qw, early in rows:
        print(f"D2 n={n}: e_s {e_s:.3e}, L2 {l2:.3e}, max {mx:.3e}, wall heat {qw:.3e}; e_s at 0.05/0.1/0.25 s "
              f"{early[0.05]:.3e} {early[0.1]:.3e} {early[0.25]:.3e}")
    orders = {k: [math.log2(rows[i][k] / rows[i + 1][k]) for i in range(2)] for k in (1, 2, 3)}
    print(f"D2 orders e_s {orders[1]}, L2 {orders[2]}, max {orders[3]}")
    record_property("d2_rows", [r[:5] for r in rows])
    n, e_s, l2, mx, qw, _ = rows[-1]
    assert e_s <= 1e-2 and l2 <= 5e-3 and mx <= 2e-2 and qw <= 1e-2


def test_the_shipped_example_is_d2():
    assert examples.EXAMPLES["phase_change_neumann_strip"] == strip()
    on_disk = json.loads((ROOT / "examples/simcase/phase_change_neumann_strip.json").read_text(encoding="utf-8"))
    assert on_disk == strip()


# -- D1 ------------------------------------------------------------------------------------------------------

KS1, KL1, CS1, CL1, L1 = 2.1, 0.37, 1.7e6, 2.9e6, 2.3e8


def d1_doc(mushy=False):
    melt = ({"solidus_temperature": "299 K", "liquidus_temperature": "301 K"} if mushy
            else {"melting_temperature": "300 K"})
    times = [20.0 * i for i in range(31)]
    return {"openphysics": "0.3", "name": "d1", "geometry": {"length_unit": "m", "depth": "0.2 m",
                                                             "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0,
                                                                        "ymax": 0.01}},
            "materials": {"pcm": {"source": "test values with four different k and c (D1)",
                                  "phase_change": {
                                      "solid": {"thermal_conductivity": "2.1 W/(m K)",
                                                "volumetric_heat_capacity": "1.7e6 J/(m^3 K)"},
                                      "liquid": {"thermal_conductivity": "0.37 W/(m K)",
                                                 "volumetric_heat_capacity": "2.9e6 J/(m^3 K)"},
                                      "volumetric_latent_heat": "2.3e8 J/m^3", **melt}}},
            "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": "295 K",
                               "prescribed_temperature": {"left": {"unit": "K", "values": [295] + [330] * 30}},
                               "convection": {"right": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                        "ambient_temperature": "290 K"}},
                               "heat_source_density": "2e4 W/m^3"}},
            "mesh": {"subdivision_count": [20, 4]}, "study": {"type": "transient", "time": {"unit": "s",
                                                                                           "values": times}},
            "results": {"save_fields": False, "plots": False}}


def direct(mushy=False):
    """The engine called with this test's own literal values."""
    mesh = rectangle_mesh(0.05, 0.01, 20, 4)
    times = np.array([20.0 * i for i in range(31)])
    table = {float(t): (295.0 if i == 0 else 330.0) for i, t in enumerate(times)}
    prescribed = {int(n): (lambda t: table[float(t)]) for n in mesh.boundary["left"]}
    lo, hi = (299.0, 301.0) if mushy else (300.0, 300.0)
    return gpc.solve_phase_change_heat(
        mesh, thermal_conductivity={"solid": KS1, "liquid": KL1}, volumetric_heat_capacity={"solid": CS1, "liquid": CL1},
        volumetric_latent_heat=L1, solidus_temperature=lo, liquidus_temperature=hi, time=times,
        initial_temperature=np.full(mesh.num_nodes, 295.0), prescribed_temperature=prescribed,
        heat_source_density=2e4, inward_heat_flux=None, convection={"right": (10.0, 290.0)}, lumped_mass=True)


D1_FIELDS = ("temperature", "liquid_fraction", "volumetric_enthalpy", "heat_flux", "stored_heat_per_depth",
             "reaction_heat_rate_per_depth", "heat_storage_rate_per_depth", "outward_convective_heat_rate_per_depth")


def _d1_difference(mushy):
    r = run(Document.from_dict(d1_doc(mushy)), verbose=False)
    d = direct(mushy)
    worst = 0.0
    for key in D1_FIELDS:
        a, b = np.asarray(getattr(r.solved, key)), np.asarray(getattr(d, key))
        scale = max(float(np.max(np.abs(b))), 1e-300)
        worst = max(worst, float(np.max(np.abs(a - b))) / scale)
    return worst, r, d


@pytest.mark.parametrize("mushy", [False, True])
def test_d1_document_equals_the_engine_with_the_test_s_values(mushy, record_property):
    worst, r, d = _d1_difference(mushy)
    bitwise = all(np.array_equal(np.asarray(getattr(r.solved, k)), np.asarray(getattr(d, k))) for k in D1_FIELDS)
    record_property("d1_bit_identical", bitwise)                  # recorded, not asserted
    assert worst <= 1e-12
    assert 0.0 < float(r.arrays()["melted_area"][-1])     # some of it melted


@pytest.mark.parametrize("swap", ["phases", "k_and_c"])
def test_d1_catches_a_wrong_key_mapping(swap, monkeypatch):
    real = phase_change2d.solver_inputs

    def wrong(doc, mesh):
        kw = real(doc, mesh)
        if swap == "phases":
            for key in ("thermal_conductivity", "volumetric_heat_capacity"):
                kw[key] = {"solid": kw[key]["liquid"], "liquid": kw[key]["solid"]}
        else:
            kw["thermal_conductivity"], kw["volumetric_heat_capacity"] = (kw["volumetric_heat_capacity"],
                                                                          kw["thermal_conductivity"])
        return kw
    monkeypatch.setattr(phase_change2d, "solver_inputs", wrong)
    try:
        worst = _d1_difference(False)[0]
    except DocumentError:
        return                                                       # the injected document did not even solve
    assert worst > 1e-6


# -- D3 ------------------------------------------------------------------------------------------------------

def test_d3_units_round_trip(tmp_path):
    si = run(Document.from_dict(strip(n=100, steps=200)), verbose=False)
    other = run(Document.from_dict(strip(n=100, steps=200, unit_set="mm_degC_MJ")), verbose=False)
    a, b = si.arrays(), other.arrays()
    assert set(a) == set(b)
    for key in a:
        x, y = np.asarray(a[key], dtype=float), np.asarray(b[key], dtype=float)
        scale = max(float(np.max(np.abs(x))), 1e-300) if x.size else 1.0
        assert float(np.max(np.abs(x - y))) / scale <= 1e-12 if x.size else True, key
    doc = Document.from_dict(strip(n=100, steps=200))
    doc.save(tmp_path / "doc.json")
    again = run(Document.load(tmp_path / "doc.json"), verbose=False).arrays()
    for key in a:
        np.testing.assert_array_equal(np.asarray(a[key]), np.asarray(again[key]))
    out = si.save(tmp_path / "out")
    with np.load(Path(out) / "fields.npz") as saved:
        np.testing.assert_array_equal(saved["liquid_fraction"], a["liquid_fraction"])
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "thermal.phase_change2d-result-v1"
    assert list(summary["regions"]) == ["domain"] and summary["regions"]["domain"]["material"] == "pcm"


# -- D4 ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("which", ["neumann", "d1"])
def test_d4_energy(which):
    r = run(Document.from_dict(strip(n=100, steps=200) if which == "neumann" else d1_doc(True)), verbose=False)
    a = r.arrays()
    assert np.all(np.abs(a["heat_rate_imbalance_per_depth"]) <= 1e-12 * r.step_rate_scale())
    stored = a["stored_heat_per_depth"]
    storage = np.asarray(r.solved.heat_storage_rate_per_depth).sum(axis=1)
    gained = float(np.sum(np.diff(a["time"]) * storage))
    assert abs((stored[-1] - stored[0]) - gained) <= 1e-12 * max(abs(gained), abs(stored[-1]))
    np.testing.assert_allclose(a["latent_heat_per_depth"] + a["sensible_heat_per_depth"], stored, rtol=1e-12, atol=0)
    assert r.summary()["energy"]["largest_relative_step_imbalance"] <= 1e-12


# -- D5 ------------------------------------------------------------------------------------------------------

def test_d5_zero_latent_heat_equals_transient_heat():
    times = [0.5 * i for i in range(21)]
    pc = d1_doc()
    p = pc["physics"]["pc"]
    p.update(mass="consistent", prescribed_temperature={"left": {"unit": "K", "values": [295] + [330] * 20}})
    pc["study"]["time"]["values"] = times
    pc["materials"]["pcm"]["phase_change"] = {
        "solid": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "3e6 J/(m^3 K)"},
        "liquid": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "3e6 J/(m^3 K)"},
        "volumetric_latent_heat": "0 J/m^3", "melting_temperature": "300 K"}
    th = {"openphysics": "0.3", "name": "d5", "geometry": copy.deepcopy(pc["geometry"]), "materials": {},
          "physics": {"h": {"type": "thermal.transient2d", "thermal_conductivity": "2 W/(m K)",
                            "volumetric_heat_capacity": "3e6 J/(m^3 K)", "initial_temperature": "295 K",
                            "heat_source_density": "2e4 W/m^3",
                            "prescribed_temperature": {"left": {"unit": "K", "values": [295] + [330] * 20}},
                            "convection": {"right": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                     "ambient_temperature": "290 K"}}}},
          "mesh": {"subdivision_count": [20, 4]}, "study": {"type": "transient", "time": {"unit": "s",
                                                                                         "values": times}},
          "results": {"save_fields": False, "plots": False}}
    a = np.asarray(run(Document.from_dict(pc), verbose=False).solved.temperature)
    b = np.asarray(run(Document.from_dict(th), verbose=False).temperature)
    assert a.shape == b.shape
    assert float(np.max(np.abs(a - b))) / float(np.max(np.abs(b))) <= 1e-10


# -- D6 ------------------------------------------------------------------------------------------------------

def _refused(doc):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    found = getattr(err.value, "diagnostics", None) or [err.value]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}, str(err.value)


def test_d6_a_constant_wall_that_differs_from_the_initial_temperature_names_the_array_to_write():
    doc = strip(n=10, steps=4)
    doc["physics"]["pc"]["prescribed_temperature"] = {"left": "283.15 K"}
    codes, words = _refused(doc)
    assert ("E-CONTRACT", "physics.pc.prescribed_temperature.left") in codes, codes
    assert "initial t0 mismatch (32 eps bound); no projection" in words
    advice = '"left": {"unit": "K", "values": [263.15, 283.15, 283.15, 283.15, 283.15]}'
    assert advice in words, words
    doc["physics"]["pc"]["prescribed_temperature"] = json.loads("{" + advice + "}")
    run(Document.from_dict(doc), verbose=False)                  # the written array runs


@pytest.mark.parametrize("change,path,code,words", [
    (lambda d: d["physics"]["pc"].update(initial_temperature="273.15 K"), "physics.pc.initial_temperature",
     "E-DOMAIN", "is the melting temperature"),
    (lambda d: d["physics"]["pc"]["prescribed_temperature"].update(left={"unit": "K", "values": [263.15] + [273.15] * 4}),
     "physics.pc.prescribed_temperature.left", "E-DOMAIN", "is the melting temperature"),
    (lambda d: d["physics"]["pc"].update(radiation={"right": {"emissivity": 0.5, "ambient_temperature": "300 K"}}),
     "physics.pc.radiation", "E-CONTRACT", "takes no radiation"),
    (lambda d: d["physics"]["pc"].update(thermal_conductivity="2 W/(m K)"), "physics.pc.thermal_conductivity",
     "E-CONTRACT", "reads k per phase"),
    (lambda d: d["materials"]["pcm"].pop("source"), "materials.pcm.source", "E-KEY-MISSING", "give the source"),
    (lambda d: d["materials"]["pcm"]["phase_change"].update(solidus_temperature="270 K"),
     "materials.pcm.phase_change.melting_temperature", "E-CONTRACT", "not both"),
    (lambda d: d["materials"]["pcm"]["phase_change"].pop("liquid"), "materials.pcm.phase_change.liquid",
     "E-KEY-MISSING", None),
    (lambda d: d["physics"]["pc"].update(material="physmat:copper"), "physics.pc.material", None, None),
    (lambda d: d["physics"]["pc"].update(inward_heat_flux={"left": "1 W/m^2"}), "physics.pc.inward_heat_flux.left",
     "E-CONTRACT", "holds a prescribed temperature"),
])
def test_d6_refusals_by_name(change, path, code, words):
    doc = strip(n=10, steps=4)
    change(doc)
    codes, text = _refused(doc)
    assert any(p == path and (code is None or c == code) for c, p in codes), (codes, text)
    if words:
        assert words in text, text


def test_d6_a_second_material_or_an_axisymmetric_component_is_refused():
    doc = strip(n=10, steps=4)
    doc["geometry"] = {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "m", "depth": None,
        "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 0.4}, "background": {"material": "pcm"}, "features": []}}}
    codes, words = _refused(doc)
    assert ("E-CONTRACT", "geometry.components.c.background.material") in codes, codes
    assert "takes one material on a homogeneous rectangle" in words
    doc["geometry"]["components"]["c"]["background"] = {}
    doc["geometry"]["components"]["c"]["dimension"] = "axisymmetric"
    codes, words = _refused(doc)
    assert "no axisymmetric form" in words, words


def test_d6_a_non_converging_step_names_its_time(monkeypatch):
    def fail(*args, **kwargs):
        raise gpc.PhaseChangeConvergenceError(3, time=0.75, history=(), reason="iteration limit")
    monkeypatch.setattr(gpc, "solve_phase_change_heat", fail)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(strip(n=10, steps=4)), verbose=False)
    assert err.value.code == "E-DOMAIN" and err.value.path == "physics.pc"
    assert "the phase-change step ending at 0.75 s (time index 3) did not converge: iteration limit" in str(err.value)


# -- D7 ------------------------------------------------------------------------------------------------------

def test_d7_the_kind_is_in_the_slot_table_and_headless_in_studio():
    from importlib import resources
    table = json.loads(resources.files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))
    assert table["kinds"]["thermal_phase_change2d"] == ["thermal.phase_change2d"]
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    reply = TestClient(server.app, raise_server_exceptions=False).post("/api/validate", json={"doc": strip(n=10,
                                                                                                         steps=4)})
    body = reply.json()
    assert body["ok"] is False
    assert body["error"] == "Studio unsupported: thermal.phase_change2d is headless Python/CLI only", body
    assert any(d["code"] == "E-CONTRACT" and d["path"] == "physics.pc.type" for d in body["diagnostics"]), body


# -- D8 ------------------------------------------------------------------------------------------------------

def d8_doc(steps, mushy):
    """The D8 strip. The energy balance fixes only the mean enthalpy at t_end; "latent = L x area" also needs every
    node above the liquidus. With a constant flux q into one end of a strip of length X, the temperature spread about
    the mean is at most about the steady q X / (2 k) = (3.6e8 x 0.1 / 36000) x 0.1 / (2 x 200) = 0.25 K (0.254 K
    mushy), well under the 10 K margin above the liquidus, so the whole strip ends liquid for a physical reason."""
    lo, hi = (273.15, 275.15) if mushy else (273.15, 273.15)
    ks, kl, cs, cl, L = 200.0, 200.0, 2.0e6, 4.0e6, 3.0e8
    t0, t1 = lo - 10.0, hi + 10.0
    cm = 0.5 * (cs + cl)

    def enthalpy(T):                       # the engine's documented H(T), zero for the solid at the solidus
        if T <= lo:
            return cs * (T - lo)
        return cm * (hi - lo) + L + cl * (T - hi)
    width, height, t_end = 0.1, 0.01, 36000.0
    q = (enthalpy(t1) - enthalpy(t0)) * width / t_end      # W/m^2 on the left side, per unit height
    melt = ({"solidus_temperature": f"{lo!r} K", "liquidus_temperature": f"{hi!r} K"} if mushy
            else {"melting_temperature": f"{lo!r} K"})
    doc = {"openphysics": "0.3", "name": "d8", "geometry": {"length_unit": "m", "depth": None,
                                                            "domain": {"xmin": 0, "xmax": width, "ymin": 0,
                                                                       "ymax": height}},
           "materials": {"pcm": {"source": "test values (D8)", "phase_change": {
               "solid": {"thermal_conductivity": f"{ks!r} W/(m K)", "volumetric_heat_capacity": f"{cs!r} J/(m^3 K)"},
               "liquid": {"thermal_conductivity": f"{kl!r} W/(m K)", "volumetric_heat_capacity": f"{cl!r} J/(m^3 K)"},
               "volumetric_latent_heat": f"{L!r} J/m^3", **melt}}},
           "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": f"{t0!r} K",
                              "inward_heat_flux": {"left": f"{q!r} W/m^2"}}},
           "mesh": {"subdivision_count": [100, 1]},
           "study": {"type": "transient", "time": {"unit": "s", "values": [t_end * i / steps for i in range(steps + 1)]}},
           "results": {"save_fields": False, "plots": False}}
    return doc, q * height * t_end, L * width * height


def _d8(steps, mushy):
    doc, heat_in, latent_full = d8_doc(steps, mushy)
    d = Document.from_dict(doc)
    r = run(d, verbose=False)
    a = r.arrays()
    gained = float(a["stored_heat_per_depth"][-1] - a["stored_heat_per_depth"][0])
    warned = [g for g in d.diagnostics if getattr(g, "code", None) == "W-PHASE-STEP"]
    return r, a, abs(gained - heat_in) / heat_in, abs(float(a["latent_heat_per_depth"][-1]) - latent_full) / latent_full, \
        warned


def test_d8_two_hundred_steps_keep_the_heat_and_do_not_warn(record_property):
    r, a, energy, latent, warned = _d8(200, False)
    record_property("d8_energy_relative", energy)
    assert energy <= 1e-12 and latent <= 1e-12
    assert float(np.min(a["liquid_fraction"][-1])) == 1.0               # all melted at the end
    assert not warned, warned


@pytest.mark.parametrize("mushy", [False, True])
def test_d8_one_step_over_the_whole_range_keeps_the_latent_heat_and_warns(mushy, record_property):
    """The latent part, the warning and the energy gate (1e-12), as registered. The energy gate was first not met:
    1.45e-11 (isothermal) and 1.77e-11 (mushy), the rounding of galerkin's K1 u with u of about 2000 W/m. Since the
    engine evaluates the conduction edge by edge (adopted post hoc, after the registered remedies failed), the
    one-step runs keep the heat to 6.6e-14 on Linux (Haswell and SkylakeX), so the registered gate is met post hoc."""
    r, a, energy, latent, warned = _d8(1, mushy)
    record_property("d8_energy_relative", energy)
    print(f"D8 one step, mushy={mushy}: energy {energy:.3e}, latent {latent:.3e}")
    assert energy <= 1e-12
    assert latent <= 1e-12
    assert float(np.min(a["liquid_fraction"][-1])) == 1.0
    assert len(warned) == 1 and warned[0].path == "study.time", warned
    assert "in the step ending at 36000 s, 100 % of the nodes went from solid to liquid" in warned[0].message


def test_d8_the_mushy_strip_in_200_steps_converges_and_keeps_its_heat(record_property):
    """Registered, not met with the registered engine: with galerkin's cap of 50 Newton iterations the mushy D8 strip
    in 200 steps stopped at the step ending at 1980 s. With the cap raised (1000 plus 8 per free node; post hoc, after
    an independent review) it converges, at most 173 iterations in a step, and keeps its heat to 1e-12 (2.3e-13
    measured). (The strip's values were fixed after a first run: amendment 3, post hoc.)"""
    r, a, energy, latent, warned = _d8(200, True)
    record_property("d8_energy_relative", energy)
    assert energy <= 1e-12 and latent <= 1e-12
    assert float(np.min(a["liquid_fraction"][-1])) == 1.0
    assert not warned, warned


def test_a_step_that_melts_a_part_of_many_nodes_warns():
    """A wide mushy range: no node crosses it in one step, yet each step melts a quarter of the strip."""
    doc, _heat, _latent = d8_doc(8, True)
    doc["materials"]["pcm"]["phase_change"].update(solidus_temperature="270 K", liquidus_temperature="290 K")
    d = Document.from_dict(doc)
    r = run(d, verbose=False)
    said = [g for g in d.diagnostics if g.code == "W-PHASE-STEP"]
    share = r.melted_changes()
    assert r.phase_jumps().max() <= 0.05 and share.max() > 0.10
    assert len(said) == 1 and f"{100 * share.max():.3g} % of the melting material melted" in said[0].message
    step = r.summary()["phase_step"]
    assert step["steps_over_limit"] == 0 and step["steps_over_melted_limit"] == int(np.sum(share > 0.10))
    melted = np.asarray(r.arrays()["melted_area"])
    assert np.allclose(share, np.diff(melted) / r.weights.sum(), rtol=1e-12, atol=1e-12)
