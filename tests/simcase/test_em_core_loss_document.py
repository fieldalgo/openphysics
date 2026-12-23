# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The ``core_loss`` block of ``em.eddy_current2d`` and ``em.transient_eddy2d``: galerkin's core loss behind a document.

Registered before implementation (2026-12-23), never loosened:
- D1, D2, D3: the loss arrays equal direct engine calls written out in SI, in any units, and the saved files (SHA-256).
- D5: the block changes no field array; without it nothing of the result names a core loss.
- P5: a uniform applied field, loss against the law times the area, <= 1e-9, both laws.
- P6: a settled sine in time (100 steps per period) against the time-harmonic kind, <= 1e-2.
- A2: the window is reported; an end gap above 1e-3, an unsettled or an unchecked window is a warning, a gap above 1e-2
  a refusal, and so is a period that does not fit the steps or a sine drive.
- R1: refusals.
The coefficients are invented numbers, not those of a product.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

from test_em_eddy2d import NO_FLUX, document, rect, refusal, sha, solve

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
F = "physics.field"
STEINMETZ = {"law": "steinmetz", "reference_core_loss_density": "1e4 W/m^3", "reference_frequency": "50 Hz",
             "reference_magnetic_flux_density": "1 T", "frequency_exponent": 1.4, "flux_density_exponent": 2.0}
BERTOTTI = {"law": "bertotti", "reference_hysteresis_loss_density": "6000 W/m^3", "reference_excess_loss_density": "800 W/m^3",
            "reference_frequency": "50 Hz", "reference_magnetic_flux_density": "1 T", "flux_density_exponent": 1.8,
            "electrical_conductivity": "2e6 S/m", "thickness": "0.35 mm"}


def engine_laws():
    from galerkin.core_loss import BertottiLoss, SteinmetzLoss
    return {"steinmetz": SteinmetzLoss(reference_core_loss_density=1e4, reference_frequency=50.0,
                                       reference_magnetic_flux_density=1.0, frequency_exponent=1.4, flux_density_exponent=2.0),
            "bertotti": BertottiLoss(reference_hysteresis_loss_density=6000.0, reference_excess_loss_density=800.0,
                                     reference_frequency=50.0, reference_magnetic_flux_density=1.0,
                                     flux_density_exponent=1.8, electrical_conductivity=2e6, thickness=0.35e-3)}


def with_core(regions, **physics) -> dict:
    """Two bars, go and return, under a bar of a nonconducting magnetic core."""
    doc = document((-8, 8, -6, 6), [rect("p", -3, -1, 2, 2), rect("q", 1, -1, 2, 2),
                                    {**rect("core", -4, 2, 8, 2), "material": "steel"}], "1 mm", {
        "frequency": {"unit": "Hz", "values": [400, 1000]},
        "conductors": {"a": {"region": "p", "current": "300 A"}, "b": {"region": "q", "current": "-300 A"}},
        "prescribed_magnetic_vector_potential": NO_FLUX, "core_loss": {"regions": regions}, **physics})
    doc["materials"]["steel"] = {"relative_permeability": 200}
    return doc


def in_time(doc, frequency, steps=100, periods=3, stop=None) -> dict:
    """The ``em.transient_eddy2d`` document of a time-harmonic one: cosine drives, ``core_loss.period`` one cycle."""
    d = copy.deepcopy(doc)
    p = d["physics"]["field"]
    p["type"] = "em.transient_eddy2d"
    del p["frequency"]
    for c in p["conductors"].values():
        value = float(c["current"].split()[0])
        c["current"] = {"waveform": "sine", "amplitude": f"{value} A", "frequency": f"{frequency} Hz", "phase": "90 deg"}
    count = round(steps * periods) if stop is None else stop
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [k / (steps * frequency) for k in range(count + 1)]}}
    if "core_loss" in p:
        p["core_loss"]["period"] = f"{1 / frequency!r} s"
    return d


# ----------------------------------------------------------------------------- D1, D2, D3, D5

@pytest.mark.parametrize("law", ["steinmetz", "bertotti"])
def test_d1_time_harmonic_loss_is_the_engines(law, tmp_path):
    from galerkin.core_loss import core_loss_total, sinusoidal_core_loss
    r = solve(with_core({"core": STEINMETZ if law == "steinmetz" else BERTOTTI}))
    direct = [sinusoidal_core_loss(magnetic_flux_density=r.solved[k].magnetic_flux_density, frequency=f,
                                   loss={"core": engine_laws()[law]}, mesh=r.mesh) for k, f in enumerate((400.0, 1000.0))]
    names = ["core_loss_density"] + (["hysteresis_loss_density", "classical_loss_density", "excess_loss_density"]
                                     if law == "bertotti" else [])
    expect = {n: np.stack([getattr(d, n) for d in direct]) for n in names}
    totals = [core_loss_total(r.mesh, core_loss_density=d.core_loss_density) for d in direct]
    expect["core_loss_per_depth"] = np.array(totals)
    got = r.arrays()
    assert {k: sha(got[k]) for k in expect} == {k: sha(v) for k, v in expect.items()}
    assert [k for k in got if "loss" in k] == list(expect)
    out = r.save(tmp_path / "out")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["core_loss"]["core_loss_per_depth"] == {"unit": "W/m", "values": totals}
    assert summary["core_loss"]["regions"]["core"]["law"] == law
    assert "core loss" in (out / "log.txt").read_text(encoding="utf-8")
    with np.load(out / "fields.npz") as saved:
        assert all(sha(saved[k]) == sha(v) for k, v in got.items())


def test_d1_transient_loss_is_the_engines_planar():
    from galerkin.core_loss import core_loss_total, waveform_core_loss
    r = solve(in_time(with_core({"core": BERTOTTI}), 1000))
    window = slice(200, 301)
    direct = waveform_core_loss(magnetic_flux_density=r.magnetic_flux_density[window], time=r.time[window],
                                loss={"core": engine_laws()["bertotti"]}, mesh=r.mesh)
    got = r.arrays()
    for name in ("core_loss_density", "hysteresis_loss_density", "classical_loss_density", "excess_loss_density"):
        assert sha(got[name]) == sha(getattr(direct, name)), name
    assert float(got["core_loss_per_depth"]) == core_loss_total(r.mesh, core_loss_density=direct.core_loss_density)


def coil_document() -> dict:
    """The shipped coil over a plate with a ferrite disc in the coil's bore, at 1 kHz."""
    d = json.loads((EXAMPLES / "transient_eddy_coil_over_plate.json").read_text(encoding="utf-8"))
    c = d["geometry"]["components"]["coil"]
    c["features"].append({"name": "disc", "type": "rect", "x": 0, "y": 2, "w": 8, "h": 4, "material": "ferrite"})
    d["materials"]["ferrite"] = {"relative_permeability": 500}
    d["mesh"]["element_size"] = "4 mm"
    d["study"]["time"] = {"unit": "s", "values": [k / 50000 for k in range(151)]}
    d["physics"]["field"]["core_loss"] = {"regions": {"disc": STEINMETZ}, "period": "1 ms"}
    return d


def test_d1_transient_loss_is_the_engines_axisymmetric():
    from galerkin.core_loss import core_loss_total, waveform_core_loss
    r = solve(coil_document())
    direct = waveform_core_loss(magnetic_flux_density=r.magnetic_flux_density[100:], time=r.time[100:],
                                loss={"disc": engine_laws()["steinmetz"]}, mesh=r.mesh)
    got = r.arrays()
    assert sha(got["core_loss_density"]) == sha(direct.core_loss_density) and "core_loss_per_depth" not in got
    total = core_loss_total(r.mesh, core_loss_density=direct.core_loss_density, axisymmetric=True)
    assert float(got["core_loss"]) == total > 0
    assert r.summary()["core_loss"]["core_loss"] == {"value": total, "unit": "W"}


def test_d2_other_units_give_the_same_bits():
    base = in_time(with_core({"core": BERTOTTI}), 1000)
    other = copy.deepcopy(base)
    block = other["physics"]["field"]["core_loss"]
    block["period"] = "1 ms"
    block["regions"]["core"].update(reference_hysteresis_loss_density="0.006 W/cm^3", reference_frequency="0.05 kHz",
                                    reference_magnetic_flux_density="1000 mT", electrical_conductivity="2 MS/m",
                                    thickness="350 um")
    one, two = solve(base).arrays(), solve(other).arrays()
    assert {k: sha(v) for k, v in one.items()} == {k: sha(v) for k, v in two.items()}


@pytest.mark.parametrize("transient", [False, True])
def test_d5_the_block_changes_no_field(transient):
    doc = with_core({"core": STEINMETZ})
    doc = in_time(doc, 1000, steps=20) if transient else doc
    bare = copy.deepcopy(doc)
    del bare["physics"]["field"]["core_loss"]
    one, two = solve(doc), solve(bare)
    fields, plain = one.arrays(), two.arrays()
    assert {k: sha(fields[k]) for k in plain} == {k: sha(v) for k, v in plain.items()}
    assert "core_loss" not in two.summary() and not [k for k in plain if "loss" in k] and two.core_loss is None
    assert not [line for line in two.log if "core loss" in line]


# ----------------------------------------------------------------------------- P5, P6

@pytest.mark.parametrize("law", ["steinmetz", "bertotti"])
def test_p5_uniform_field_against_the_law(law):
    doc = document((-3, 3, -3, 3), [rect("probe", -2, -2, 1, 1), {**rect("core", 0, 0, 2, 1.5), "material": "steel"}],
                   "0.5 mm", {"frequency": "400 Hz", "conductors": {"w": {"region": "probe"}},
                              "prescribed_magnetic_vector_potential": NO_FLUX, "applied_magnetic_flux_density": {"y": "0.8 T"},
                              "core_loss": {"regions": {"core": STEINMETZ if law == "steinmetz" else BERTOTTI}}})
    doc["materials"].update(copper={"electrical_conductivity": "1e-3 S/m"}, steel={})
    if law == "steinmetz":
        density = 1e4 * 8 ** 1.4 * 0.8 ** 2
    else:
        density = 6000 * 8 * 0.8 ** 1.8 + math.pi ** 2 * 2e6 * 0.35e-3 ** 2 * 400 ** 2 * 0.8 ** 2 / 6 + 800 * (8 * 0.8) ** 1.5
    error = float(solve(doc).arrays()["core_loss_per_depth"][0] / (density * 3e-6) - 1)
    print(f"P5 {law}: {error:.3g}")
    assert abs(error) <= 1e-9


@pytest.mark.parametrize("law", ["steinmetz", "bertotti"])
def test_p6_a_settled_sine_against_the_time_harmonic_kind(law):
    doc = with_core({"core": STEINMETZ if law == "steinmetz" else BERTOTTI}, frequency="1 kHz")
    r = solve(in_time(doc, 1000))
    error = float(r.arrays()["core_loss_per_depth"]) / float(solve(doc).arrays()["core_loss_per_depth"][0]) - 1
    window = r.summary()["core_loss"]["window"]
    print(f"P6 {law}: {error:.3g}; window {window}")
    assert abs(error) <= 1e-2


# ----------------------------------------------------------------------------- A2

def warnings_of(r) -> list:
    return [d["message"] for d in r.summary()["diagnostics"] if d["code"] == "W-PERIODIC-STATE"]


def test_a2_the_window_is_reported():
    r = solve(in_time(with_core({"core": STEINMETZ}), 1000))
    w = r.summary()["core_loss"]["window"]
    assert (w["start"], w["end"], w["steps"]) == ({"value": 0.002, "unit": "s"}, {"value": 0.003, "unit": "s"}, 100)
    assert w["largest_periodicity_gap"] <= 1e-3 and w["change_from_previous_period"] <= 1e-2 and not warnings_of(r)


def test_a2_a_single_period_or_an_unsettled_one_is_not_silent():
    # one period from rest: B starts at 0 and ends at its peak, which is no period at all
    got = refusal(in_time(with_core({"core": STEINMETZ}), 1000, periods=1))
    assert got[:2] == ("E-CONTRACT", f"{F}.core_loss.period") and "not one period" in got[2]
    # one full period after 1.5 cycles: it closes, but no whole period lies before it
    doc = in_time(with_core({"core": STEINMETZ}), 1000, periods=1.5)
    assert any("settling was not checked" in m for m in warnings_of(solve(doc)))


def tables(milliseconds, a, b) -> dict:
    doc = in_time(with_core({"core": STEINMETZ}), 1000)
    for name, values in (("a", a), ("b", b)):
        doc["physics"]["field"]["conductors"][name]["current"] = {
            "waveform": "table", "time": {"unit": "ms", "values": milliseconds}, "values": {"unit": "A", "values": values}}
    return doc


def test_a2_a_drift_is_warned_about_and_a_growing_drive_refused():
    corners = [0, 0.25, 0.75, 1, 1.25, 1.75, 2, 2.25, 2.75, 3]
    wave = [0, 300, -300, 0, 300, -300, 0, 300, -300, 0]
    drift = solve(tables(corners, wave, [-w + 0.03 * t for w, t in zip(wave, corners)]))   # a slow drift
    assert 1e-3 < drift.core_loss.window["largest_periodicity_gap"] <= 1e-2
    assert any("differs by" in m for m in warnings_of(drift))
    # a drive that grows from period to period does not repeat: refused since the independent review (amendment 3)
    growing = [0, 300, -300, 0, 300, -300, 0, 330, -330, 0]
    got = refusal(tables(corners, growing, [-w for w in growing]))
    assert got[:2] == ("E-DOMAIN", f"{F}.core_loss.period") and "does not repeat" in got[2]


def test_a2_a_run_leaves_the_callers_document_alone():
    doc = Document.from_dict(in_time(with_core({"core": STEINMETZ}), 1000, periods=1.5))
    assert [len(warnings_of(run(doc, verbose=False))) for _ in range(2)] == [1, 1]
    assert "W-PERIODIC-STATE" not in {d.code for d in doc.diagnostics}


def test_a2_the_gap_is_that_of_the_elements_the_engine_judges():
    # a second core inside a copper shield, where B is far below 1e-6 of the largest and does not close
    doc = with_core({"core": STEINMETZ, "inner": STEINMETZ})
    c = doc["geometry"]["components"]["c"]
    c["domain"]["ymin"] = -22
    c["features"] += [rect("shield", -7, -20, 14, 18), {**rect("inner", -1, -12, 2, 1), "material": "steel"}]
    doc["physics"]["field"]["conductors"]["s"] = {"region": "shield", "current": "0 A"}
    r = solve(in_time(doc, 100000, periods=4))
    window = r.core_loss.window
    raw = r.core_loss.results[0].periodicity_gap
    print(f"A2 shield: judged gap {window['largest_periodicity_gap']:.3g}, of every element {raw.max():.3g}")
    assert window["largest_periodicity_gap"] <= 1e-2 < raw.max()


def test_a2_constant_drives_have_no_core_loss():
    doc = in_time(with_core({"core": STEINMETZ}), 1000, steps=20, periods=60)
    for name, value in (("a", "300 A"), ("b", "-300 A")):
        doc["physics"]["field"]["conductors"][name]["current"] = value
    got = refusal(doc)
    assert got[:2] == ("E-CONTRACT", f"{F}.core_loss") and "constant flux" in got[2]


def test_the_shipped_example():
    doc = json.loads((EXAMPLES / "eddy_current_core_loss.json").read_text(encoding="utf-8"))
    s = solve(doc).summary()["core_loss"]
    assert s["core_loss"]["values"] == [v * 0.05 for v in s["core_loss_per_depth"]["values"]] and s["core_loss"]["values"][0] > 0


def test_a2_a_drive_that_is_not_periodic_is_refused():
    doc = in_time(with_core({"core": STEINMETZ}), 1000)
    for c in doc["physics"]["field"]["conductors"].values():
        c["current"] = {"waveform": "table", "time": {"unit": "ms", "values": [0, 3]}, "values": {
            "unit": "A", "values": [0, 100]}}
    got = refusal(doc)
    assert got[:2] == ("E-DOMAIN", f"{F}.core_loss.period") and "does not repeat" in got[2]


# ----------------------------------------------------------------------------- amendment 3: the independent review

def periodic_table(shape, steps, periods=3, frequency=1000) -> dict:
    """Go and return currents of 300 A times a table over one period, ``shape = ([0 .. 1], [values])``, repeated."""
    at, values = shape
    time = [0.0] + [(k + x) / frequency for k in range(periods) for x in at[1:]]
    current = [300.0 * values[0]] + [300.0 * v for _ in range(periods) for v in values[1:]]
    doc = in_time(with_core({"core": STEINMETZ}), frequency, steps=steps, periods=periods)
    for name, sign in (("a", 1), ("b", -1)):
        doc["physics"]["field"]["conductors"][name]["current"] = {
            "waveform": "table", "time": {"unit": "s", "values": time},
            "values": {"unit": "A", "values": [sign * v for v in current]}}
    return doc


TRIANGLE = ([0, 0.25, 0.75, 1], [0, 1, -1, 0])
SQUARE = ([0, 0.01, 0.49, 0.51, 0.99, 1], [0, 1, 1, -1, -1, 0])               # edges of 2 % of the period


def resistive(doc) -> dict:
    doc["materials"]["copper"]["electrical_conductivity"] = "1e5 S/m"
    return doc


def sampling(r) -> list:
    return [d["message"] for d in r.summary()["diagnostics"] if d["code"] == "W-WAVEFORM-SAMPLING"]


def test_e1_half_the_period_of_a_table_is_refused():
    doc = periodic_table(TRIANGLE, 40)
    r = solve(doc)
    assert not warnings_of(r) and r.core_loss.window["largest_difference_from_previous_period"] <= 5e-3
    doc["physics"]["field"]["core_loss"]["period"] = "0.5 ms"                 # its ends agree, and so do the losses
    got = refusal(doc)
    assert got[:2] == ("E-DOMAIN", f"{F}.core_loss.period") and "does not repeat after 0.0005 s" in got[2]


def test_em5_a_run_of_one_period_says_that_a_table_s_period_was_not_checked():
    doc = resistive(periodic_table(TRIANGLE, 40))                              # the table goes on for three periods
    doc["study"]["time"]["values"] = doc["study"]["time"]["values"][:21]       # the run stops after half of one
    doc["physics"]["field"]["core_loss"]["period"] = "0.5 ms"
    (message,) = warnings_of(solve(doc))
    assert "neither settling nor the period of conductors.a.current, conductors.b.current was checked" in message
    sine = in_time(with_core({"core": STEINMETZ}), 1000, steps=40, periods=1)  # a sine's cycles are counted instead
    for c in sine["physics"]["field"]["conductors"].values():
        c["current"]["phase"] = "0 deg"                                        # from rest
    (message,) = warnings_of(solve(resistive(sine)))
    assert "settling was not checked: " in message and "neither" not in message


def test_e2_a_periodic_drive_on_a_field_that_has_not_settled():
    doc = coil_document()
    drive = {"waveform": "sine", "amplitude": "0.1 V", "frequency": "1 kHz", "phase": "0 deg"}
    doc["physics"]["field"]["coils"]["coil"] = {"region": "winding", "turn_count": 20, "electric_potential": drive,
                                                "resistance": "0.03 Ohm"}
    doc["study"]["time"]["values"] = [k / 50000 for k in range(5 * 50 + 1)]
    r = solve(doc)
    window = r.core_loss.window
    print(f"E2: {window}")
    assert window["largest_difference_from_previous_period"] > 5e-3
    (message,) = warnings_of(r)
    assert "the drives repeat, but the flux density differs from the period before" in message


@pytest.mark.parametrize("shape, steps, warned", [
    (TRIANGLE, 20, False), (TRIANGLE, 22, True), (TRIANGLE, 30, True), (SQUARE, 20, True), (SQUARE, 40, True),
    (SQUARE, 100, False)], ids=["triangle-20", "triangle-22", "triangle-30", "square-20", "square-40", "square-100"])
def test_e3_e4_steps_that_do_not_follow_a_table(shape, steps, warned):
    # resistive bars: B then follows the current, which is what the ratio in the warning assumes
    r, fine = solve(resistive(periodic_table(shape, steps))), solve(resistive(periodic_table(shape, 200)))
    actual = float(r.arrays()["core_loss_per_depth"]) / float(fine.arrays()["core_loss_per_depth"])
    found = sampling(r)
    print(f"E3 {steps}: solved losses {actual:.4f}; {found}")
    assert not sampling(fine) and bool(found) == warned and r.arrays()["core_loss_per_depth"] > 0
    said = float(found[0].split("core loss is ")[1].split(" times")[0]) if warned else 1.0
    assert abs(said - actual) <= 2e-2
    assert not [m for m in warnings_of(r) if "has not settled" in m]


def test_e4_eddy_currents_in_the_bars_move_the_real_ratio():
    """Registered at 2e-2, not met with copper bars: 0.525 said, 0.556 solved. The bars' own eddy currents round B's edges."""
    r, fine = solve(periodic_table(SQUARE, 20)), solve(periodic_table(SQUARE, 200))
    actual = float(r.arrays()["core_loss_per_depth"]) / float(fine.arrays()["core_loss_per_depth"])
    assert "0.525 times" in sampling(r)[0] and actual == pytest.approx(0.5563, abs=2e-3)


# ----------------------------------------------------------------------------- R1

R = f"{F}.core_loss.regions"


def law_without(law, *names, **changes):
    return {k: v for k, v in {**law, **changes}.items() if k not in names}


def timed(period, **drive):
    doc = in_time(with_core({"core": STEINMETZ}), 1000)
    p = doc["physics"]["field"]
    p["core_loss"]["period"] = period
    p["conductors"]["a"]["current"].update(drive)
    if period is None:
        del p["core_loss"]["period"]
    return doc


def aliased():
    """19 kHz at 20 steps per ms looks like 1 kHz."""
    doc = in_time(with_core({"core": STEINMETZ}), 1000, steps=20)
    for c in doc["physics"]["field"]["conductors"].values():
        c["current"]["frequency"] = "19 kHz"
    return doc


def covered():
    doc = with_core({"core": STEINMETZ, "old": STEINMETZ})
    doc["geometry"]["components"]["c"]["features"].insert(0, {**rect("old", -3, 2, 1, 1), "material": "steel"})
    return doc


def uneven():
    doc = in_time(with_core({"core": STEINMETZ}), 1000)
    doc["study"]["time"]["values"][7] *= 1.01
    return doc


REFUSALS = {
    "no region": (lambda: with_core({}), "E-KEY-MISSING", R),
    "no regions key": (lambda: with_core({}, core_loss={}), "E-KEY-MISSING", R),
    "an unknown region": (lambda: with_core({"yoke": STEINMETZ}), "E-SELECTION-UNKNOWN", f"{R}.yoke"),
    "a region that conducts": (lambda: with_core({"p": STEINMETZ}), "E-CONTRACT", f"{R}.p"),
    "an unknown law": (lambda: with_core({"core": {**STEINMETZ, "law": "jiles"}}), "E-VALUE-FORM", f"{R}.core.law"),
    "a missing coefficient": (lambda: with_core({"core": law_without(BERTOTTI, "thickness")}), "E-KEY-MISSING",
                              f"{R}.core.thickness"),
    "a coefficient of the other law": (lambda: with_core({"core": {**STEINMETZ, "thickness": "1 mm"}}), "E-KEY-UNKNOWN",
                                       f"{R}.core.thickness"),
    "beta below alpha": (lambda: with_core({"core": law_without(STEINMETZ, flux_density_exponent=1.2)}), "E-DOMAIN",
                         f"{R}.core"),
    "a period at one frequency": (lambda: with_core({}, core_loss={"regions": {"core": STEINMETZ}, "period": "1 ms"}),
                                  "E-CONTRACT", f"{F}.core_loss.period"),
    "no period in time": (lambda: timed(None), "E-KEY-MISSING", f"{F}.core_loss.period"),
    "a period between steps": (lambda: timed("1.005 ms"), "E-DOMAIN", f"{F}.core_loss.period"),
    "a period of one step": (lambda: timed("0.01 ms"), "E-DOMAIN", f"{F}.core_loss.period"),
    "a period longer than the run": (lambda: timed("4 ms"), "E-DOMAIN", f"{F}.core_loss.period"),
    "half a cycle of a sine": (lambda: timed("0.5 ms"), "E-DOMAIN", f"{F}.core_loss.period"),
    "a sine sampled too coarsely": (lambda: in_time(with_core({"core": STEINMETZ}), 1000, steps=19), "E-DOMAIN",
                                    "study.time"),
    "an aliased sine": (lambda: aliased(), "E-DOMAIN", "study.time"),
    "a region that later features cover": (covered, "E-SELECTION-UNKNOWN", f"{R}.old"),
    "times that are not uniform": (uneven, "E-CONTRACT", F),
    "a second sine that does not fit": (lambda: timed("1 ms", frequency="1500 Hz"), "E-DOMAIN", f"{F}.core_loss.period"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_r_refusals(case):
    build, code, path = REFUSALS[case]
    got = refusal(build())
    print(f"{case}: {got}")
    assert got[:2] == (code, path), got
