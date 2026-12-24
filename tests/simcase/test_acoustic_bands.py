# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One-third octave band values of transmission loss and absorption (``simcase.band_average`` and ``"frequency": {"bands": ...}``):
the band edges, closed-form band means, documents against formulas, and the warning where a resonance hides between two frequencies.
Pre-registered as gates B1 to B10; the formulas here share nothing with the solver but the constants of air."""
import copy
import json
import math
from fractions import Fraction
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError
from simcase import _acoustic_bands as B

ROOT = Path(__file__).resolve().parents[2]
RHO, C, ETA = 1.2043, 343.2, 1.814e-5
RC = RHO * C


def example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def sound(d) -> dict:
    return next(iter(d["physics"].values()))


def bands(first, last, steps) -> dict:
    return {"bands": {"from": f"{first} Hz", "to": f"{last} Hz", "frequencies_per_band": steps}}


def solve(d):
    return simcase.run(Document.from_dict(d), verbose=False)


def codes(result) -> list:
    return [d.code for d in result.doc.diagnostics]


def reference(power, low, high):
    """The mean of ``power`` between two frequencies, by halving until it stands still at 1e-9."""
    steps, old = 2000, None
    while True:
        f = np.linspace(low, high, steps + 1)
        y = power(f)
        new = float((y.sum() - (y[0] + y[-1]) / 2) / steps)
        if old is not None and abs(new - old) <= 1e-9 * max(1.0, abs(new)):
            return new
        old, steps = new, 2 * steps


# ----------------------------------------------------------------------------- B1: the bands

def test_b1_midbands_and_edges_are_powers_of_ten():
    getcontext().prec = 30
    for x in range(-20, 14):
        for got, tenths in ((B.midband(x), Fraction(x, 10)), (B.edge(x), Fraction(2 * x - 1, 20)), (B.edge(x + 1), Fraction(2 * x + 1, 20))):
            want = 1000 * Decimal(10) ** (Decimal(tenths.numerator) / Decimal(tenths.denominator))
            assert abs(Decimal(got) / want - 1) < Decimal("1e-14")
        assert B.index(B.nominal(x)) == x and abs(B.nominal(x) / B.midband(x) - 1) < 0.02
    assert round(B.midband(7), 3) == 5011.872                                                        # the standard's own example
    assert [B.nominal(x) for x in (-10, -9, -8, -7, -1, 0, 5)] == [100, 125, 160, 200, 800, 1000, 3150]
    assert B.index(1001.0) is None and B.index(0.0) is None


def test_b1_neighbouring_bands_share_their_edge():
    f = B.sweep(-10, 5, 6)
    assert len(f) == 97 and len(set(f)) == 97 and f == sorted(f)
    assert [B.edge(x) in f for x in range(-10, 7)] == [True] * 17
    for x in range(-10, 6):
        own = [v for v in f if B.edge(x) <= v <= B.edge(x + 1)]
        assert len(own) == 7 and np.ptp(np.diff(own)) < 1e-9 * own[-1]


# ----------------------------------------------------------------------------- B2, B3: the mass law

def through(f, mass):
    """The amplitude a limp sheet of ``mass`` lets through at normal incidence."""
    return 1 / (1 - 1j * math.pi * np.asarray(f) * mass / RC)


def mass_law(mass, low, high):
    """The transmission loss of the band mean, closed form."""
    k = math.pi * mass / RC
    return -10 * math.log10((math.atan(k * high) - math.atan(k * low)) / k / (high - low))


@pytest.mark.parametrize("mass", [1.0, 10.0])
def test_b2_the_mass_law_against_its_closed_band_mean(mass):
    worst = {}
    for steps in (2, 4, 8):
        f = B.sweep(-10, 5, steps)
        rows = simcase.band_average(f, np.abs(through(f, mass)) ** 2, through(f, mass), transmission_loss=True)
        assert [r["nominal"] for r in rows] == [B.nominal(x) for x in range(-10, 6)] and {r["resolution"] for r in rows} == {"resolved" if steps > 2 else "not judged"}
        worst[steps] = max(abs(r["value"] - mass_law(mass, r["lower"], r["upper"])) for r in rows)
    assert worst[2] < 0.03 and worst[4] < 0.01
    assert 3.6 < worst[2] / worst[4] < 4.4 and 3.6 < worst[4] / worst[8] < 4.4


@pytest.mark.parametrize("mass", [1.0, 10.0])
def test_b3_a_film_in_a_duct_gives_the_mass_law_in_every_band(mass):
    d = example("screen_absorber")
    e = sound(d)
    del e["absorption"]
    e["slip_walls"] = ["bottom", "top"]
    e["specific_acoustic_impedance"] = {"right": f"{RC!r} Pa s/m"}
    e["transmission"] = {"from": "left", "to": "right"}
    e["acoustic_screens"] = {"cloth": {"surface_mass_density": f"{mass} kg/m^2"}}
    e["frequency"] = bands(100, 3150, 4)
    result = solve(d)
    rows = result.summary()["bands"]["transmission_loss"]
    assert len(rows) == 16 and len(result.frequency) == 65 and "W-BAND-RESOLUTION" not in codes(result)
    for r in rows:
        want = mass_law(mass, r["lower_edge"]["value"], r["upper_edge"]["value"])
        assert abs(r["value"]["value"] - want) < 0.02 and r["value"]["unit"] == "dB"


# ----------------------------------------------------------------------------- B4, B6: a narrow absorber

def narrow_absorber(frequency) -> dict:
    """A plate of few holes before 2.5 mm of air: a heavy mass on a stiff spring, so a narrow absorption near 340 Hz."""
    d = example("perforated_absorber")
    (tube,), e = d["geometry"]["components"].values(), sound(d)
    tube["domain"] = {"xmin": 0, "xmax": 25, "ymin": 0, "ymax": 10}
    tube["features"][0].update(x=22.5, y=0, w=2.5, h=10)
    d["mesh"]["element_size"] = "2.5 mm"
    e["perforated_plates"]["plate"] = {"hole_diameter": "8 mm", "plate_thickness": "2 mm", "open_area_ratio": 0.001, "hole_ends": "given_factors",
                                       "end_resistance_factor": 2, "end_mass_factor": 1}
    e["frequency"] = frequency
    return d


def reflected(f):
    """R of that plate before its cavity: the plate's own impedance and the cavity's -i cot(kL), by hand."""
    from galerkin.perforated_plates import PerforatedPlate
    plate = PerforatedPlate(hole_diameter=8e-3, plate_thickness=2e-3, open_area_ratio=0.001, dynamic_viscosity=ETA, end_resistance_factor=2.0,
                            end_mass_factor=1.0)
    f = np.atleast_1d(np.asarray(f, dtype=float))
    z = np.array([complex(plate.transfer_impedance(frequency=float(v), mass_density=RHO)) for v in f]) / RC + 1j / np.tan(2 * np.pi * f * 2.5e-3 / C)
    return (z - 1) / (z + 1)


def absorbed_in(row):
    f = np.linspace(row["lower_edge"]["value"], row["upper_edge"]["value"], 6001)
    y = 1 - np.abs(reflected(f)) ** 2
    return float(np.trapezoid(y, f) / (f[-1] - f[0]))


def test_b4_b6_too_few_frequencies_give_a_wrong_band_value_with_a_warning_whose_advice_cures_it():
    result = solve(narrow_absorber(bands(200, 630, 3)))
    rows = result.summary()["bands"]["sound_absorption_coefficient"]
    wrong = [r for r in rows if abs(r["value"]["value"] - absorbed_in(r)) > 0.02]
    assert wrong and [r for r in rows if r["resolution"] == "unresolved"] == wrong
    notes = [d for d in result.doc.diagnostics if d.code == "W-BAND-RESOLUTION"]
    assert len(notes) == len(wrong)
    row, note = next((r, d) for r, d in zip(wrong, notes) if r["resonances"])                      # the band with the peak in it
    (peak,) = row["resonances"]
    assert note.path == "physics.sound.frequency" and "a resonance near" in str(note.message) and f"{row['nominal_frequency']['value']:g} Hz band" in str(note.message)
    step = (row["upper_edge"]["value"] - row["lower_edge"]["value"]) / 3
    assert step > 2 * peak["width"]["value"]                                                    # the registered case: a step of twice the width or more
    assert abs(row["fitted_value"]["value"] - absorbed_in(row)) < 0.005                           # what the fit says is right
    advised = max(r["advised_frequencies_per_band"] for r in wrong)
    again = solve(narrow_absorber(bands(315, 400, advised)))
    held = again.summary()["bands"]["sound_absorption_coefficient"]
    assert "W-BAND-RESOLUTION" not in codes(again) and all(abs(r["value"]["value"] - absorbed_in(r)) < 0.02 for r in held)
    fine = solve(narrow_absorber(bands(315, 315, 3 * math.ceil(3 * step / peak["width"]["value"]))))
    assert all(abs(r["value"]["value"] - absorbed_in(r)) < 0.005 for r in fine.summary()["bands"]["sound_absorption_coefficient"])


# ----------------------------------------------------------------------------- B5, B7: the judge on formulas

def resonant(places, sharpness):
    """R of resonators in parallel on a hard wall, at ``places`` in Hz, with ``sharpness`` times their damping."""
    def out(f):
        f = np.asarray(f, dtype=float)
        y = sum(0.5 / (1 - 1j * sharpness * (f / f0 - f0 / f)) for f0 in places)
        return (1 - y) / (1 + y)
    return out


@pytest.mark.parametrize("sharpness, spread", [(60, ()), (300, ()), (80, (0.35,))])
def test_b5_a_peak_between_two_frequencies_is_not_missed_wherever_it_lies(sharpness, spread):
    low, high = B.edge(-3), B.edge(-2)
    f = np.array(B.sweep(-6, 0, 4))
    wrong = halved = 0
    for s in np.linspace(0.05, 0.6, 60):
        r = resonant([low + (high - low) * (s + d) for d in (0, *spread)], sharpness)
        power = 1 - np.abs(r(f)) ** 2
        row = simcase.band_average(f, power, r(f))[3]
        off = abs(row["value"] - reference(lambda v: 1 - np.abs(r(v)) ** 2, low, high))
        assert (row["resolution"] == "unresolved") == (off > B.SHARE) or 0.5 < off / B.SHARE < 1.5, (s, off, row)
        i = slice(12, 17)
        wrong += off > B.SHARE
        halved += off > B.SHARE and abs(B._trapezoid(f[i], power[i]) - B._trapezoid(f[i][::2], power[i][::2])) <= B.SHARE
    assert wrong > 30 and (spread or halved >= 5)                                  # halving the step alone misses some of the very same cases


def test_b7_a_narrow_peak_of_the_transmission_loss_moves_its_band_little():
    for sharpness in (20, 100):
        for s in np.linspace(0.05, 0.95, 20):
            f0 = B.edge(-3) + (B.edge(-2) - B.edge(-3)) * s
            t = lambda f: 1 / (1 + 10 / (1 - 1j * sharpness * (np.asarray(f) / f0 - f0 / np.asarray(f))))
            f = np.array(B.sweep(-6, 0, 4))
            row = simcase.band_average(f, np.abs(t(f)) ** 2, t(f), transmission_loss=True)[3]
            want = -10 * math.log10(reference(lambda v: np.abs(t(v)) ** 2, row["lower"], row["upper"]))
            assert abs(row["value"] - want) < 0.5 and row["resolution"] == "resolved"


def side_tubes(*tubes):
    """R at the end of a pipe of 50 mm radius closed by side tubes (length, radius) with friction along their walls."""
    def out(f):
        w, y = 2 * np.pi * np.asarray(f, dtype=float), 0.0
        for length, radius in tubes:
            k = w / C * (1 + (1 + 1j) * 1.5 * np.sqrt(ETA / (2 * RHO * w)) / radius)
            y = y - 1j * (radius / 0.05) ** 2 * np.tan(k * length)
        return (1 - y) / (1 + y)
    return out


def test_a_fit_larger_than_the_wave_that_arrives_is_not_a_judge():
    """Side tubes with some thirty narrow resonances: the fit passes through all frequencies and is impossible between some."""
    r = side_tubes((0.9, 0.010), (1.3, 0.012))
    f = np.array(B.sweep(-10, 5, 4))
    rows = simcase.band_average(f, 1 - np.abs(r(f)) ** 2, r(f))
    fit = B.RationalFit(f, r(f))
    assert fit.settled and np.abs(r(np.linspace(80, 3600, 20001))).max() < 1
    largest = [np.abs(fit(np.linspace(row["lower"], row["upper"], 20001))).max() for row in rows]
    refused = [row["impossible"] for row in rows]
    assert 0 < sum(refused) < len(rows) and all(size > 1.001 for size, no in zip(largest, refused) if no)
    assert all((row["resolution"], row["fitted_value"]) == ("not judged", None) and row["value"] is not None for row in rows if row["impossible"])
    louder = r(f) * 1.01 / np.abs(r(f)).max()                                  # solved values above 1 already: then the rule says nothing
    assert not any(row["impossible"] for row in simcase.band_average(f, 1 - np.abs(louder) ** 2, louder))


# ----------------------------------------------------------------------------- a fit that must not be believed (amendments 3 and 4)

def films(masses, gaps):
    """What limp films (kg/m^2) with air (m) between them let through to a rho c end: transfer matrices."""
    def out(f):
        w = 2 * np.pi * np.asarray(f, dtype=float)
        a, b, c, d = np.ones_like(w) + 0j, np.zeros_like(w) + 0j, np.zeros_like(w) + 0j, np.ones_like(w) + 0j
        for mass, gap in zip(masses, (*gaps, None)):
            z = -1j * w * mass / RC
            b, d = a * z + b, c * z + d
            if gap is not None:
                co, si = np.cos(w / C * gap), -1j * np.sin(w / C * gap)
                a, b, c, d = a * co + b * si, a * si + b * co, c * co + d * si, c * si + d * co
        return 2 / (a + b + c + d)
    return out


def loss_rows(t, steps):
    f = np.array(B.sweep(-10, 5, steps))
    return simcase.band_average(f, np.abs(t(f)) ** 2, t(f), transmission_loss=True), f


@pytest.mark.parametrize("masses, gaps, steps, band, wrong, why", [
    ((2.0, 2.0, 0.5), (0.15, 0.3), 2, 3150, 50, "fewer than 3 frequencies per band"),
    ((0.5, 0.2, 0.1), (0.15, 0.3), 2, 2500, 15, "fewer than 3 frequencies per band"),
    ((0.66, 1.44, 0.54), (0.5, 0.2), 4, 3150, 40, "does not predict a frequency it is not shown")])
def test_a_band_far_off_is_not_called_resolved(masses, gaps, steps, band, wrong, why):
    """The review's two ducts of three films, 57 and 21 dB off and called resolved, and one with 21 terms for 65 frequencies, 45 dB off."""
    t = films(masses, gaps)
    rows, f = loss_rows(t, steps)
    fit = B.RationalFit(f, t(f))
    assert fit.settled
    row = next(r for r in rows if r["nominal"] == band)
    x = np.linspace(row["lower"], row["upper"], 2000001)
    true = -10 * math.log10(np.trapezoid(np.abs(t(x)) ** 2, x) / (x[-1] - x[0]))
    assert row["value"] - true > wrong
    assert row["resolution"] == "not judged" and row["fitted_value"] is None and why in row["doubt"]


def test_a_fit_with_too_many_terms_vouches_for_nothing():
    t = films((2.0, 2.0, 0.5), (0.15, 0.3))
    f = np.array(B.sweep(-3, 3, 3))
    rows = simcase.band_average(f, np.abs(t(f)) ** 2, t(f), transmission_loss=True)
    fit = B.RationalFit(f, t(f))
    terms = len(fit.z)
    assert fit.settled and B.MOST_TERMS * len(f) < terms <= len(f) / 2
    for row in rows:
        assert row["resolution"] != "resolved" and row["fitted_value"] is None
        assert row["impossible"] or f"{terms} terms for {len(f)} frequencies" in row["doubt"]


def test_no_miss_in_random_ducts_with_films():
    """A tenth of the held-out sets (i) and (ii), 4 per band: a band that is wrong is never called resolved, and most right ones are."""
    draw = np.random.default_rng(77001)
    wrong = right = kept = 0
    for low, high, near, far in [(0.1, 5, 0.05, 0.3)] * 6 + [(0.5, 10, 0.1, 0.6)] * 6:
        t = films(np.exp(draw.uniform(math.log(low), math.log(high), 3)), draw.uniform(near, far, 2))
        fine = np.concatenate([np.linspace(B.edge(x), B.edge(x + 1), 20001) for x in range(-10, 6)]).reshape(16, -1)
        for row, x in zip(loss_rows(t, 4)[0], fine):
            off = abs(row["value"] + 10 * math.log10(np.trapezoid(np.abs(t(x)) ** 2, x) / (x[-1] - x[0]))) > B.DECIBELS
            assert not (off and row["resolution"] == "resolved")
            wrong, right, kept = wrong + off, right + (not off), kept + (not off and row["resolution"] == "resolved")
    assert wrong > 50 and kept > 0.95 * right


def test_the_warning_sends_nobody_away_with_a_number_it_cannot_vouch_for():
    """Three films in a duct as a document: at 2 per band no fitted value anywhere, and every message asks to solve and read again."""
    d = example("screen_absorber")
    (tube,), e = d["geometry"]["components"].values(), sound(d)
    del e["absorption"]
    e["frequency"] = bands(200, 1250, 2)
    result = solve({**d, "physics": {"sound": {**e, "absorption": {"at": "left"}}}})
    rows = result.summary()["bands"]["sound_absorption_coefficient"]
    notes = [n for n in result.doc.diagnostics if n.code == "W-BAND-RESOLUTION"]
    assert len(notes) == len(rows) == 9 and all(r["fitted_value"] is None and r["resolution"] != "resolved" for r in rows)
    for n in notes:
        assert "Solve again with" in str(n.message) and "fewer than 3 frequencies per band" in str(n.message) and "but about" not in str(n.message)


def test_not_judged_ends_a_strict_run_with_3(tmp_path):
    from simcase.cli import main
    d = example("perforated_absorber")
    for steps, code in ((2, 3), (8, 0)):
        sound(d)["frequency"] = bands(400, 1000, steps)
        path = tmp_path / f"{steps}.json"
        path.write_text(json.dumps(d), encoding="utf-8")
        assert main(["run", str(path), "--strict", "--quiet", "--out", str(tmp_path / f"out{steps}")]) == code


def test_the_run_counts_its_bands():
    d = example("perforated_absorber")
    sound(d)["frequency"] = bands(1000, 3150, 4)
    log = solve(d).log
    assert log[-1] == "  of these 5 resolved, 1 unresolved, 0 not judged" and sum(line.startswith("  of these") for line in log) == 1


def test_the_fit_goes_through_a_rational_function_and_finds_its_poles():
    f = np.linspace(100, 900, 30)
    poles = np.array([310 - 4j, 640 - 0.5j])
    fit = B.RationalFit(f, sum(3 / (f - p) for p in poles))
    assert fit.settled and np.allclose(sorted(fit.poles(), key=lambda v: v.real), poles, rtol=1e-9)
    x = np.linspace(100, 900, 997)
    assert np.allclose(fit(x), sum(3 / (x - p) for p in poles), rtol=1e-8)


# ----------------------------------------------------------------------------- B8: what has no value

def test_b8_a_band_that_is_not_covered_or_has_a_gap_gets_a_reason_and_no_value():
    f = np.linspace(400, 700, 31)
    c = [0.5] * 31
    rows = {r["nominal"]: r for r in simcase.band_average(f, c)}
    assert list(rows) == [400, 500, 630] and rows[500]["value"] == pytest.approx(0.5, abs=1e-15) and rows[500]["resolution"] == "not judged"
    assert rows[400]["value"] is None and "from edge to edge" in rows[400]["reason"] and rows[630]["value"] is None
    c[15] = None
    row = simcase.band_average(f, c)[1]
    assert row["value"] is None and "no coefficient" in row["reason"]
    assert simcase.band_average([500.0], [0.1])[0]["value"] is None and simcase.band_average([], []) == []
    assert simcase.band_average([600, 400, 500], [1, 1, 1])[1]["value"] == 1                        # any order
    for bad in (([500, 500], [1, 1]), ([500], [1, 1]), ([-1.0], [1])):
        with pytest.raises(ValueError, match="band_average"):
            simcase.band_average(*bad)


def test_b8_few_frequencies_are_not_judged_and_say_so():
    d = example("perforated_absorber")
    sound(d)["frequency"] = bands(500, 500, 4)
    result = solve(d)
    (row,) = result.summary()["bands"]["sound_absorption_coefficient"]
    assert row["resolution"] == "not judged" and row["fitted_value"] is None
    (note,) = [n for n in result.doc.diagnostics if n.code == "W-BAND-RESOLUTION"]
    assert "not judged: fewer than 8 frequencies" in str(note.message)
    assert any("not judged" in line for line in result.log)
    sound(d)["frequency"]["bands"]["accept"] = {"W-BAND-RESOLUTION": "a smooth absorber"}
    (note,) = [n for n in solve(d).doc.diagnostics if n.code == "W-BAND-RESOLUTION"]
    assert note.acknowledged == "a smooth absorber"


BAND = "physics.sound.frequency.bands"


@pytest.mark.parametrize("change, path, code, words", [
    ({"from": "110 Hz"}, f"{BAND}.from", "E-DOMAIN", "80, 100, 125"),
    ({"to": "0 Hz"}, f"{BAND}.to", "E-DOMAIN", "no nominal midband"),
    ({"to": "80 Hz"}, f"{BAND}.to", "E-DOMAIN", "lies below from"),
    ({"frequencies_per_band": 1}, f"{BAND}.frequencies_per_band", "E-DOMAIN", "at least 2"),
    ({"frequencies_per_band": 8}, f"{BAND}.frequencies_per_band", "E-DOMAIN", "129 frequencies, above 100; these bands fit with 6"),
    ({"frequencies_per_band": None}, f"{BAND}.frequencies_per_band", "E-KEY-MISSING", "needs frequencies_per_band"),
])
def test_b8_the_reader_refuses_at_the_key(change, path, code, words):
    d = example("perforated_absorber")
    sound(d)["frequency"] = bands(100, 3150, 4)
    b = sound(d)["frequency"]["bands"]
    b.update({k: v for k, v in change.items() if v is not None})
    for k in [k for k, v in change.items() if v is None]:
        del b[k]
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(d).validate()
    assert (caught.value.path, caught.value.code) == (path, code) and words in str(caught.value)


def test_b8_bands_of_nothing_and_bands_twice_are_refused():
    d = example("perforated_absorber")
    sound(d)["frequency"] = bands(100, 200, 4)
    twice = copy.deepcopy(d)
    sound(twice)["absorption"]["bands"] = True
    del sound(d)["absorption"]
    for doc, path, words in ((d, BAND, "nothing to average"), (twice, "physics.sound.absorption.bands", "already")):
        with pytest.raises(DocumentError, match=words) as caught:
            Document.from_dict(doc).validate()
        assert caught.value.path == path


def test_a_list_of_frequencies_is_averaged_when_asked():
    d = example("perforated_absorber")
    sound(d)["frequency"] = {"unit": "Hz", "values": [440, 460, 480, 500, 520, 540, 560, 580]}
    assert "bands" not in solve(d).summary()
    sound(d)["absorption"]["bands"] = True
    summary = solve(d).summary()["bands"]
    rows = {r["nominal_frequency"]["value"]: r for r in summary["sound_absorption_coefficient"]}
    assert "frequencies_per_band" not in summary and rows[500]["value"] and "reason" in rows[630]


# ----------------------------------------------------------------------------- 3D

def test_the_3d_kind_gives_the_bands_of_its_absorption():
    d = example("perforated_tube_3d")
    sound(d)["frequency"] = bands(400, 630, 5)
    result = solve(d)
    summary = result.summary()
    own = [r["sound_absorption_coefficient"]["value"] for r in summary["frequencies"]]
    rows = summary["bands"]["sound_absorption_coefficient"]
    assert [r["nominal_frequency"]["value"] for r in rows] == [400, 500, 630] and {r["resolution"] for r in rows} == {"resolved"}
    f = result.frequency
    for i, r in enumerate(rows):
        assert r["value"]["value"] == pytest.approx(np.trapezoid(own[5 * i:5 * i + 6], f[5 * i:5 * i + 6]) / (f[5 * i + 5] - f[5 * i]), rel=1e-12)
        assert abs(r["fitted_value"]["value"] - r["value"]["value"]) < 0.02
    assert any("per one-third octave band" in line for line in result.log)
    del sound(d)["absorption"]
    with pytest.raises(DocumentError, match="nothing to average: bands need absorption"):
        Document.from_dict(d).validate()
