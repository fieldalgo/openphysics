# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shelf of the plates page: one pine board under 20 kg, held in the five ways of its table, against beam formulas."""
import re
from pathlib import Path

import pytest

from simcase import Document, DocumentError, examples, run

PAGES = [Path(__file__).parents[2] / p for p in ("docs/packages/simcase/mechanics_shell.md",
                                                "docs/locales/ko/pages/packages/simcase/mechanics_shell.md")]
REST, WALL = "simply_supported", "clamped"
W, L = 981 * 0.25, 0.8                                                          # N/m, m
EI, Z = 9e9 * 0.25 * 0.018**3 / 12, 0.25 * 0.018**2 / 6
#: supports: (sag by hand in m, stress by hand in Pa, bounds), as the table of the page orders them
HELD = [({"left": REST, "right": REST}, 5 * W * L**4 / (384 * EI), W * L**2 / 8 / Z, 0.02),
        ({"left": WALL, "right": WALL}, W * L**4 / (384 * EI), W * L**2 / 12 / Z, 0.12),
        ({"left": WALL}, W * L**4 / (8 * EI), W * L**2 / 2 / Z, 0.04),
        ({"left": REST, "right": REST, "top": REST}, None, None, None),
        ({side: WALL for side in ("left", "right", "bottom", "top")}, None, None, None)]


@pytest.mark.parametrize("row", range(5))
def test_the_table_of_the_page_is_what_the_runs_give(row):
    """The sag also against the hand value; the stress is read at the centres of the triangles, below a clamped end's peak."""
    supports, sag, stress, bound = HELD[row]
    shelf = examples.document("plate_shelf_two_supports")
    if row == 0:
        assert shelf["physics"]["shelf"]["supports"] == supports
    shelf["physics"]["shelf"]["supports"] = supports
    result = run(Document.from_dict(shelf), verbose=False)
    summary = result.summary()
    got = summary["maximum_displacement"]["value"], summary["maximum_von_mises_stress"]["value"]
    if sag is not None:
        assert got == (pytest.approx(sag, rel=min(bound, 0.04)), pytest.approx(stress, rel=bound))
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        table = [line.split("|") for line in text.splitlines() if re.search(r"\| [0-9.]+ mm \|.* MPa", line)]
        cells = table[row]
        mm, mpa = (float(re.match(r" ([0-9.]+) ", cells[k])[1]) for k in (3, 5))
        assert float(f"{got[0] * 1e3:.{len(cells[3].split()[0].split('.')[1])}f}") == mm, page.name
        assert float(f"{got[1] / 1e6:.{len(cells[5].split()[0].split('.')[1])}f}") == mpa, page.name


def test_the_report_names_the_sides_that_are_free():
    shelf = examples.document("plate_shelf_two_supports")
    assert "supports left simply_supported, right simply_supported; free: bottom, top" in Document.from_dict(shelf).summary()
    square = Document.from_dict(examples.document("plate_mindlin_square")).summary()
    assert "free" not in square


def shelf(size=(800, 250), **physics):
    document = examples.document("plate_shelf_two_supports")
    document["geometry"]["domain"].update(xmax=size[0], ymax=size[1])
    document["physics"]["shelf"].update(physics)
    return Document.from_dict(document)


def test_the_report_says_the_load_and_which_sides_are_which():
    """A longer board under the same pressure carries more: the report shows it."""
    text = shelf().summary()
    assert "gauge_pressure 981 Pa over 0.2 m^2 = 196.2 N, the weight of 20.01 kg" in text
    assert "left and right are the two sides of 0.25 m, bottom and top those of 0.8 m" in text
    assert "over 0.3 m^2 = 294.3 N, the weight of 30.01 kg" in shelf((1200, 250)).summary()


@pytest.mark.parametrize("size, physics, warns", [
    ((800, 250), {"thickness": "18 m"}, True), ((0.8, 0.25), {}, True),              # metres for millimetres, either way
    ((800, 250), {"supports": {"bottom": REST, "top": REST}, "thickness": "130 mm"}, True),
    ((800, 250), {"supports": {"bottom": REST, "top": REST}, "thickness": "120 mm"}, False),
    ((800, 250), {}, False), ((800, 30), {}, False)])                               # a narrow board on its ends is a beam
def test_a_plate_too_thick_for_its_span_warns(size, physics, warns):
    result = run(shelf(size, **physics), verbose=False)
    assert ("W-PLATE-THICK" in [d.code for d in result.doc.diagnostics]) == warns
    if size == (800, 30):
        assert result.summary()["maximum_displacement"]["value"] == pytest.approx(HELD[0][1], rel=0.02)


@pytest.mark.parametrize("physics, words", [
    ({"gauge_pressure": "981 N/m^2"}, "1 Pa. As written it is 981 Pa"), ({"gauge_pressure": "100 kg/m^2"}, "multiply the number by 9.81"),
    ({"supports": {"left": "pinned"}}, 'write "simply_supported"'), ({"supports": {"left": "fixed"}}, 'write "clamped"'),
    ({"supports": {"left": "free"}}, "leave the side out")])
def test_other_words_are_answered_with_the_ones_to_write(physics, words):
    with pytest.raises(DocumentError, match=re.escape(words)):
        shelf(**physics)


@pytest.mark.parametrize("core, five_sixths, corrected", [(70e6, 0.109, 0.193), (20e6, 0.109, 0.406)])
def test_the_sandwich_panel_of_the_page(core, five_sixths, corrected):
    """mm; the exact 3D deflections are 0.192 and 0.406 mm, which the layers' own shear stiffness and the page's factor both give."""
    faces, foam = 70e9 / 2.66 * 0.001, core / 2.6
    factor = foam * 0.031**2 / 0.030 / (2 * faces + foam * 0.030)
    panel = {"openphysics": "0.3", "name": "panel", "mesh": {"subdivision_count": [32, 32]}, "geometry": {
                 "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
             "materials": {"skin": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33},
                           "foam": {"youngs_modulus": f"{core:g} Pa", "poisson_ratio": 0.3}},
             "physics": {"panel": {"type": "mechanics.plate2d", "gauge_pressure": "1 kPa",
                                   "supports": {side: REST for side in ("left", "right", "bottom", "top")},
                                   "layers": [{"material": m, "thickness": t} for m, t in
                                              (("skin", "1 mm"), ("foam", "30 mm"), ("skin", "1 mm"))]}}}
    for given, sag in ((None, corrected), (factor, corrected), (5 / 6, five_sixths)):
        if given is not None:
            panel["physics"]["panel"]["shear_correction_factor"] = given
        assert run(Document.from_dict(panel), verbose=False).peak() * 1e3 == pytest.approx(sag, rel=0.01)
