# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One-third octave bands on Studio's 2D acoustics page (gate B10 and the form): the page, the run and ``simcase.band_average``
give the same numbers, and the frequency row writes what the reader reads."""
import copy
import json

import numpy as np

import simcase
from simcase import Document
from simcase.studio import physics2d_acoustics as A
from simcase.studio import run_warnings
from test_studio_acoustic_layers import accepted, apply, ask, example, fields, page, record, shows, sound
from test_studio_physics2d_compare import compare


def banded(first="250 Hz", last="630 Hz", steps=4) -> dict:
    d = example("perforated_lined_duct")
    sound(d)["frequency"] = {"bands": {"from": first, "to": last, "frequencies_per_band": steps}}
    return d


def test_b10_the_page_the_run_and_the_function_give_one_number():
    d = banded()
    read = A.read(d)
    rec = record(A.solve(read, A.mesh(read)))
    result = simcase.run(Document.from_dict(d), verbose=False)
    rows = result.summary()["bands"]["transmission_loss"]
    series = next(s for s in rec["history"]["series"] if s["name"] == "Transmission loss")
    assert [b["value"] for b in series["bands"]] == [r["value"]["value"] for r in rows] and len(rows) == 5
    own = simcase.band_average(result.frequency, result.transmission()[1].tolist(), transmission_loss=True)
    assert [r["value"] for r in own if r["value"] is not None] == [r["value"]["value"] for r in rows]
    for b, r in zip(series["bands"], [r for r in own if r["value"] is not None], strict=True):   # the two ends of its step in the graph
        assert (b["nominal"], b["lower"], b["upper"]) == (r["nominal"], r["lower"], r["upper"])
        assert b["lower"] < b["nominal"] < b["upper"]
    for r, line in zip(rows, [text for text in result.log if text.startswith("  ") and " Hz: " in text and text.endswith(" dB")], strict=True):
        assert line == f"  {r['nominal_frequency']['value']:g} Hz: {r['value']['value']:.4g} dB"
    assert page({"action": "check_record", "record": rec}) == {"ok": True}
    shown = page({"action": "bands", "record": rec})
    for b, r in zip(series["bands"], rows, strict=True):
        assert f'data-p2d-band="{b["nominal"]:g}"' in shown["svg"]
        assert f'<th scope="row">{b["nominal"]:g}</th><td>{float(f"{r["value"]["value"]:.4g}"):g}</td>' in shown["table"]
    assert A.frequencies(sound(read.si)) == result.frequency.tolist() == simcase.band_frequencies(250, 630, 4)


def test_a_band_that_is_unresolved_or_not_judged_says_so_in_the_table():
    d = banded("500 Hz", "500 Hz", 4)
    read = A.read(d)
    rec = record(A.solve(read, A.mesh(read)))
    assert "not judged" in page({"action": "bands", "record": rec})["table"]
    (path,) = {w["path"] for w in rec["warnings"] if w["code"] == "W-BAND-RESOLUTION"}
    assert ask("paths", d, paths=[path]) == ["frequency"]
    row = {"nominal_frequency": {"value": 500.0}, "lower_edge": {"value": 447.0}, "upper_edge": {"value": 562.0}, "value": {"value": 9.0},
           "resolution": "unresolved", "fitted_value": {"value": 7.123456}, "advised_frequencies_per_band": 12}
    assert A._band(row, "dB")["note"] == "unresolved: about 7.123 dB with what lies between the frequencies; solve again with about 12 frequencies per band and look again"
    row.update(fitted_value=None, advised_frequencies_per_band=None)                            # impossible waves in the fit: no value to give
    assert A._band(row, "dB")["note"] == "unresolved: what it would be with more frequencies is not known"


def test_the_frequency_row_writes_bands_and_a_list_and_keeps_what_is_there():
    start = example("perforated_lined_duct")
    assert shows(start, "frequency") == {"by", "list", "unit"}
    assert shows(start, "frequency", {"by": "bands"}) == {"by", "from", "to", "frequencies_per_band"}
    assert [f["value"] for name, f in fields(start, "frequency").items() if name in ("from", "to", "frequencies_per_band")] == ["", "", ""]
    got = apply(start, "frequency", {"by": "bands", "from": "250", "to": "630", "frequencies_per_band": "4"})
    assert got == banded() and accepted(got) is None
    assert ask("submit", got, "frequency")["doc"] == got
    text = dict((key, value) for key, _label, value in ask("rows", got))["frequency"]
    assert text == "250 to 630 Hz in one-third octave bands, 4 frequencies each"
    html = ask("html", got, "frequency")
    assert "0.04 dB" in html and "Rw" in html and "all directions" in html
    back = apply(got, "frequency", {"by": "list", "list": "250, 500", "unit": "Hz"})
    assert sound(back)["frequency"] == {"unit": "Hz", "values": [250, 500]}
    for fill, words in (({"by": "bands", "from": "250", "to": "630"}, "frequencies per band"), ({"by": "bands", "to": "630", "frequencies_per_band": "4"}, "the first band"),
                        ({"by": "bands", "from": "250", "to": "630", "frequencies_per_band": "1"}, "2 or more")):
        assert words in ask("submit", start, "frequency", fill=fill)["error"]


def test_the_bands_offered_are_the_readers():
    options = [float(v) for v, _text in fields(example("perforated_lined_duct"), "frequency")["from"]["options"] if v]
    assert options[0] == 10 and options[-1] == 20000 and len(options) == 34
    for one, two in zip(options, options[1:]):
        assert len(simcase.band_frequencies(one, two, 2)) == 5
    d = copy.deepcopy(banded())
    sound(d)["frequency"]["bands"].update({"from": "0.25 kHz"})
    assert accepted(d) is None and np.allclose(A.frequencies(sound(A.read(d).si)), simcase.band_frequencies(250, 630, 4))
    assert json.dumps(ask("submit", d, "frequency")["doc"]) == json.dumps(d)                    # the page reads 0.25 kHz as 250 Hz


def test_m7_the_bands_warning_stands_at_its_row_with_its_reason_and_another_value_loses_the_reason():
    d = banded("500 Hz", "500 Hz", 4)
    sound(d)["frequency"]["bands"]["accept"] = {"W-BAND-RESOLUTION": "a first look"}
    read = A.read(d)
    result = A.solve(read, A.mesh(read))
    warned = [w for w in run_warnings.of(result, read) if w["code"] == "W-BAND-RESOLUTION"]
    assert [w["acknowledged"] for w in warned] == ["a first look"]
    assert ask("paths", d, paths=[warned[0]["path"]]) == ["frequency"]
    assert json.dumps(ask("submit", d, "frequency")["doc"]) == json.dumps(d)
    finer = ask("submit", d, "frequency", fill={"frequencies_per_band": "8"})["doc"]
    assert sound(finer)["frequency"]["bands"] == {"from": "500 Hz", "to": "500 Hz", "frequencies_per_band": 8}


def test_m11_two_runs_compare_band_by_band_whatever_frequency_is_shown():
    """Three against four frequencies per band: the runs share few frequencies, and their bands all pair."""
    coarse, fine = banded("250 Hz", "400 Hz", 3), banded("315 Hz", "500 Hz", 4)
    one, two = ({**record(A.solve(read, A.mesh(read))), "adapter": A.ID} for read in (A.read(coarse), A.read(fine)))
    of = [{b["nominal"]: b for b in next(s for s in r["history"]["series"] if s["name"] == "Transmission loss")["bands"]} for r in (one, two)]
    shown = [o["comparison"] for o in compare([one, two], {"a": 0, "b": 1, "instant": 0}, {"a": 0, "b": 1, "instant": 3})]
    assert not shown[0]["ok"] and "was not solved at the shown frequency" in shown[0]["reason"]
    for c in shown:
        (table,) = c["bands"]
        assert (table["name"], table["unit"]) == ("Transmission loss", "dB") and [r["nominal"] for r in table["rows"]] == [250, 315, 400, 500]
        for r in table["rows"]:
            a, b = (x.get(r["nominal"]) for x in of)
            assert r["a"] == (a and a["value"]) and r["b"] == (b and b["value"])
            assert r["diff"] == (b["value"] - a["value"] if a and b else None)
            assert r["notes"] == [a and a["note"], b and b["note"]]
