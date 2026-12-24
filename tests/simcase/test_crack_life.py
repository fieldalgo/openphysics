# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.crack_growth`` of mechanics.crack3d documents. The criteria L1 to L8 were registered before the results
(docs/packages/simcase/crack_life.md, "Validation"); each test names its row and prints what it measured."""
import copy
import json
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin.crack_growth import crack_growth_life
from simcase import Document, crack_life, crack_mesh3d, mechanics_crack3d as c3, run, surface_crack_life
from simcase.diagnostics import DocumentError
from test_mechanics_crack3d import CLOSED, PULL, circle, surface, tada, through

LAW = dict(reference_growth_rate="1e-11 m", reference_stress_intensity_range="1 MPa m^(1/2)", paris_exponent=3)
RATE = dict(reference_growth_rate=1e-11, reference_stress_intensity_range=1e6, paris_exponent=3.0)
HERE = "results.crack_growth"
ROOT = Path(__file__).resolve().parents[2]


def grown(doc, final="0.6 m", count=3, load=(0, 1), periodic=True, law=LAW, **constants):
    data = copy.deepcopy(doc.data)
    data["materials"]["steel"].update({**law, **constants})
    data["results"] = {"crack_growth": {"final_crack_length": final, "crack_length_count": count,
                                        "load_factor": load if isinstance(load, dict) else list(load),
                                        "periodic": periodic}}
    return Document.from_dict(data)


def strip(**kwargs):
    """A crack across a strip, a/b = 0.5, on a coarse mesh."""
    return through(**{"h": 0.1, "a": 0.5, "height": 1.0, **kwargs})


def refused(make, code, path, *words):
    with pytest.raises(DocumentError) as caught:
        make()
    assert caught.value.code == code and path in caught.value.path, (caught.value.code, caught.value.path)
    assert all(w in str(caught.value) for w in words), str(caught.value)


@pytest.fixture(scope="module")
def grew():
    return run(grown(strip()), verbose=False)


@pytest.fixture(scope="module")
def table(grew):
    """The strip's three lengths, each a document of its own without ``results.crack_growth``."""
    g = grew.growth
    return g.crack_length, [run(strip(a=a, h=h), verbose=False) for a, h in zip(g.crack_length, g.element_size)]


# ---- L1: the document is separate documents and one engine call ------------------------------------------------------

def test_the_table_is_separate_documents_and_the_life_the_engine_call(grew, table):
    """L1, bit for bit."""
    a, runs = table
    g = grew.growth
    assert a == pytest.approx([0.5, 0.5 * 1.2 ** 0.5, 0.6], rel=1e-15) and (a[0], a[-1]) == (0.5, 0.6)
    # the element size keeps its ratio to the distance ahead of the front, 1 - a, the smaller one here
    assert g.element_size == pytest.approx(0.1 * (1 - a) / 0.5, rel=1e-14)
    for i, r in enumerate(runs):
        k, y = r.front.opening_stress_intensity_factor[0], r.front.position[:, 1]
        assert g.mean_stress_intensity_factor[i] == crack_life.mean_opening(r.front)[0]
        assert g.mean_stress_intensity_factor[i] == pytest.approx(
            np.sum((k[1:] + k[:-1]) / 2 * np.abs(np.diff(y))) / 0.2, rel=1e-13)
        assert g.largest_stress_intensity_factor[i] == k.max()
        assert g.variation[i] == pytest.approx(np.ptp(k) / g.mean_stress_intensity_factor[i], rel=1e-12)
    for life, k in ((g.life, g.mean_stress_intensity_factor),
                    (g.life_from_largest, g.largest_stress_intensity_factor)):
        direct = crack_growth_life(crack_length=g.crack_length, stress_intensity_factor=k, load_factor=[0, 1], **RATE)
        assert life.repeats_to_end == direct.repeats_to_end and life.status == direct.status == "final_length"
        assert np.array_equal(life.repeats, direct.repeats)
    half = crack_growth_life(crack_length=g.crack_length[::2], stress_intensity_factor=g.mean_stress_intensity_factor[
        ::2], load_factor=[0, 1], **RATE)
    assert g.interval_estimate == abs(half.repeats_to_end / g.life.repeats_to_end - 1) > 0
    assert g.life_from_largest.repeats_to_end < g.life.repeats_to_end


# ---- L2 to L4: closed forms and the spacing of the lengths -----------------------------------------------------------

@pytest.mark.slow
def test_a_circular_crack_against_the_closed_life():
    """L2: K_I = 2 sigma sqrt(a / pi), m = 3: N = 2 (a0^-1/2 - a1^-1/2) / (C (2 sigma / sqrt(pi))^3)."""
    g = run(grown(circle(0.2, 10.0), final="2 m", count=4), verbose=False).growth
    exact = 2 * (1 - 2 ** -0.5) / (1e-11 * CLOSED ** 3)
    error = g.life.repeats_to_end / exact - 1
    print(f"\nL2 {100 * error:.2f} %; every other length left out {100 * g.interval_estimate:.2g} %")
    assert abs(error) <= 0.061 and g.assumption == "the circular crack stays a circle"


@pytest.mark.slow
def test_a_crack_across_the_width_against_tada_and_the_spacing_of_the_lengths():
    """L3 and L4."""
    lives = [run(grown(through(h=0.015, a=0.3, width=0.05), count=n), verbose=False).growth for n in (6, 11)]
    a = np.linspace(0.3, 0.6, 20001)
    f = 1 / (1e-11 * (np.sqrt(np.pi * a) * tada(a)) ** 3)
    exact = float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(a)))
    error = lives[0].life.repeats_to_end / exact - 1
    change = abs(lives[1].life.repeats_to_end / lives[0].life.repeats_to_end - 1)
    print(f"\nL3 {100 * error:.2f} %; L4 {100 * change:.2g} % against {100 * lives[0].interval_estimate:.2g} %")
    assert abs(error) <= 0.046 and change <= lives[0].interval_estimate


# ---- L5 and L8: how the growth ends, and loads below zero ------------------------------------------------------------

@pytest.fixture(scope="module")
def life_of(grew, table):
    """The life of another history or material on the strip's own solves."""
    runs = {round(a, 9): r for a, r in zip(*table)}

    def life(**changes):
        doc = grown(strip(), **changes)
        lengths = crack_life.lengths(doc)[1:]
        longer = [(crack_life.at_length(doc, a), (round(float(a), 9), None)) for a in lengths]
        return crack_life.grow(doc, grew, longer, lambda _doc, a: runs[a])
    return life


def test_how_the_growth_ends(life_of, grew):
    k = grew.growth.mean_stress_intensity_factor
    text = lambda v: f"{float(v)!r} N/m^(3/2)"
    level = float(np.sqrt(k[0] * k[1]))
    broke = life_of(fracture_toughness=text(level))
    assert broke.life.status == "fracture" and 0.5 < broke.life.final_crack_length < 0.5 * 1.2 ** 0.5
    assert broke.life.repeats_to_end < grew.growth.life.repeats_to_end
    assert "to fracture at" in broke.lines()[0]
    # Delta K grows with the crack, so a crack that starts below the threshold does not start
    stopped = life_of(threshold_stress_intensity_range=text(level))
    assert stopped.life.status == "arrested" and stopped.life.final_crack_length == 0.5
    assert np.isinf(stopped.life.repeats_to_end) and np.isnan(stopped.interval_estimate)
    summary = stopped.summary()
    assert summary["repeats_to_end"]["value"] is None and summary["status"] == "arrested"
    assert "stops at 0.5 m" in stopped.lines()[0] and "no number" in stopped.lines()[-1]
    direct = crack_growth_life(crack_length=grew.growth.crack_length, stress_intensity_factor=k, load_factor=[0.2, 1],
                               walker_exponent=0.5, **RATE)
    walker = life_of(load=(0.2, 1), walker_exponent=0.5).life
    assert walker.repeats_to_end == pytest.approx(direct.repeats_to_end, rel=1e-9)


def test_the_history(life_of):
    """L8: a load below zero closes the crack, so [-1, 1] is [0, 1]; the history once is half a cycle of it."""
    full = life_of().life.repeats_to_end
    assert life_of(load=(-1, 1)).life.repeats_to_end == full
    assert life_of(load=(-3, 1)).life.repeats_to_end == full
    assert life_of(load=(0, 1), periodic=False).life.repeats_to_end == pytest.approx(2 * full, rel=1e-12)
    assert life_of(load=(0, 2)).life.repeats_to_end == pytest.approx(full / 8, rel=1e-12)
    assert life_of(load={"values": [0, 1, 0, 1, 0, 1]}).life.repeats_to_end == pytest.approx(full / 3, rel=1e-12)
    refused(lambda: grown(strip(), load=(0, 1, 0, 1)), "E-VALUE-FORM", "load_factor", "{'values': [...]}")
    assert life_of(load=(0.5, 1)).life.repeats_to_end == pytest.approx(8 * full, rel=1e-12)


# ---- L6: what one length does not describe ---------------------------------------------------------------------------

@pytest.mark.parametrize("make, code, path, words", [
    (lambda: grown(strip(), "0.4 m"), "E-DOMAIN", "final_crack_length", ("above the crack's own length",)),
    (lambda: grown(strip(), "0.5 m"), "E-DOMAIN", "final_crack_length", ("above the crack's own length",)),
    (lambda: grown(strip(), "1.1 m"), "E-DOMAIN", "final_crack_length", ("the box does not take",)),
    (lambda: grown(circle(), "5 m"), "E-DOMAIN", "final_crack_length", ("the box does not take",)),
    (lambda: grown(strip(), count=2), "E-DOMAIN", "crack_length_count", ("from 3 to 50",)),
    (lambda: grown(strip(), load=(-1, 0)), "E-DOMAIN", "load_factor", ("below zero closes it",)),
    (lambda: grown(strip(), load=(1, 1)), "E-DOMAIN", "load_factor", ("constant load",)),
    (lambda: grown(strip(), law={"paris_exponent": 3}), "E-PROPERTY-MISSING", "reference_growth_rate", ("Paris law",)),
])
def test_refused_documents(make, code, path, words):
    refused(make, code, path, *words)


def test_an_ellipse_is_refused_and_a_circle_in_other_words_is_not():
    data = copy.deepcopy(circle().data)
    data["physics"]["crack"]["crack"]["semi_axes"] = {"x": "1 m", "y": "100 cm"}
    grown(Document.from_dict(data), "2 m")
    data["physics"]["crack"]["crack"]["semi_axes"]["y"] = "1.01 m"
    refused(lambda: grown(Document.from_dict(data), "2 m"), "E-CONTRACT", HERE, "ellipse",
            "Without results.crack_growth")


def test_the_example_of_the_page_is_accepted():
    pages = [(ROOT / "docs" / part / "packages" / "simcase" / "crack_life.md").read_text(encoding="utf-8")
             for part in (".", "locales/ko/pages")]
    examples = [page.split("```json\n")[1].split("```")[0] for page in pages]
    assert examples[0] == examples[1]
    doc = Document.from_dict(json.loads(examples[0]))
    assert crack_life.lengths(doc)[[0, -1]].tolist() == [0.004, 0.01]


def test_constants_without_the_request_and_tubes_with_it_are_refused():
    data = grown(strip()).data
    without = {k: v for k, v in data.items() if k != "results"}
    refused(lambda: Document.from_dict(without), "E-CONTRACT", "materials.steel.reference_growth_rate", HERE)
    given = copy.deepcopy(data)
    given["physics"]["crack"]["crack"]["integration_annulus_radii"] = {"unit": "m", "values": [[0.15, 0.3]]}
    refused(lambda: Document.from_dict(given), "E-CONTRACT", "integration_annulus_radii", "default tubes")


def test_a_length_the_mesh_cannot_take_is_refused_before_the_first_solve(monkeypatch):
    monkeypatch.setattr(c3, "_solved", lambda *a: pytest.fail("solved before every mesh was made"))
    doc = grown(strip(height=2.0))
    monkeypatch.setattr(c3, "MAXIMUM_UNKNOWNS", 3 * c3.build_mesh(doc)[0].num_nodes)      # the longer cracks need more
    refused(lambda: run(doc, verbose=False), "E-MESH-COUNT", "final_crack_length", "at the crack length 0.")


@pytest.mark.parametrize("final", ["4.9 m", "4.99 m", "4.999 m", "4.9999999 m"])
def test_a_front_next_to_a_side_is_refused_before_its_mesh_is_made(final, monkeypatch):
    monkeypatch.setattr(c3, "_solved", lambda *_a: pytest.fail("solved"))
    made, make = [], crack_mesh3d.box_crack_mesh
    monkeypatch.setattr(crack_mesh3d, "box_crack_mesh", lambda crack, h: made.append(crack) or make(crack, h))
    refused(lambda: run(grown(circle(), final), verbose=False), "E-MESH-COUNT", "final_crack_length",
            "A shorter final_crack_length", "more than")
    assert max(dict(c.semi_axes)[0] for c in made) < 0.98 * float(final[:-2])


def _polygon(angle, k, closed):
    """A front on the unit circle with K_I ``k`` at its vertices."""
    ends = np.zeros(len(angle), bool)
    ends[[0, -1]] = not closed
    return SimpleNamespace(position=np.column_stack([np.cos(angle), np.sin(angle), 0 * angle]), front_end=ends,
                           on_symmetry_plane=ends, opening_stress_intensity_factor=np.array([k]))


def test_the_mean_along_a_closed_front_takes_the_edge_from_the_last_vertex_to_the_first():
    angle = np.array([0.0, 1.0, 2.0, 3.0])                          # the closing edge is the longest
    k = np.array([5.0, 1.0, 1.0, 5.0])
    chord = lambda t: 2 * np.sin(t / 2)
    inner, closing = chord(1.0), chord(2 * np.pi - 3.0)
    open_mean = (3 + 1 + 3) / 3
    assert crack_life.mean_opening(_polygon(angle, k, False))[0] == pytest.approx(open_mean, rel=1e-12)
    assert crack_life.mean_opening(_polygon(angle, k, True))[0] == pytest.approx(
        (7 * inner + 5 * closing) / (3 * inner + closing), rel=1e-12)


@pytest.mark.parametrize("count, evens, odds", [
    (3, [0, 2], [0, 1, 2]), (6, [0, 2, 4, 5], [0, 1, 3, 5]), (7, [0, 2, 4, 6], [0, 1, 3, 5, 6])])
def test_the_estimate_leaves_out_every_other_length_and_never_the_last(count, evens, odds, monkeypatch):
    doc = grown(strip(), count=count)
    a = crack_life.lengths(doc)
    k = 1e6 * np.exp(3 * a ** 2)
    monkeypatch.setattr(crack_life, "_row", lambda _run, length: (k[np.argmin(abs(a - length))],) * 2 + (0.0, 0.0))
    growth = crack_life.grow(doc, None, [(doc, (None, None))] * (count - 1), lambda *_a: None)
    for kept, half in zip((evens, odds), growth.lives_from_half, strict=True):
        direct = crack_growth_life(crack_length=a[kept], stress_intensity_factor=k[kept], load_factor=[0, 1], **RATE)
        assert half.repeats_to_end == direct.repeats_to_end and half.final_crack_length == 0.6


@pytest.mark.parametrize("doc, words", [
    (lambda: strip(traction={**PULL, "z1": (0.2, 0, 1.0), "z0": (-0.2, 0, -1.0), "x1": (0, 0, 0.2),
                             "x0": (0, 0, -0.2)}), ("K_II or K_III", "leave its plane")),
])
def test_refused_after_the_first_solve(doc, words):
    refused(lambda: run(grown(doc()), verbose=False), "E-DOMAIN", HERE, "at the crack length 0.5 m", *words)


def test_loads_that_close_the_crack_are_refused(grew):
    front = copy.copy(grew.front)
    object.__setattr__(front, "opening_stress_intensity_factor", -front.opening_stress_intensity_factor)
    refused(lambda: crack_life.grow(grew.doc, SimpleNamespace(front=front), [], None), "E-DOMAIN", HERE,
            "at the crack length 0.5 m", "close the crack")


def test_a_front_that_does_not_keep_its_shape_is_refused(grew):
    """K_I of the strip's own front, raised at one inner vertex: 4.9 % is taken, 6 % is not."""
    front = copy.copy(grew.front)
    k = grew.front.opening_stress_intensity_factor

    def raised(part):
        object.__setattr__(front, "opening_stress_intensity_factor", np.full_like(k, k[0, 0]))
        front.opening_stress_intensity_factor[0, 1] *= 1 + part
        return crack_life._row(type("Run", (), {"front": front}), 0.5)
    assert raised(0.049)[2] < crack_life.EVEN
    refused(lambda: raised(0.06), "E-DOMAIN", HERE, "differs along the front", "Without results.crack_growth")


def test_ends_at_a_free_surface_are_left_out():
    """A strip with free sides: the ends have no K, and they and the vertices next to them count for nothing."""
    data = copy.deepcopy(strip(width=1.0).data)
    del data["physics"]["crack"]["supports"]
    free = run(Document.from_dict(data), verbose=False).front
    k, y = free.opening_stress_intensity_factor[0], free.position[:, 1]
    mean, used = crack_life.mean_opening(free)
    assert np.isnan(k[[0, -1]]).all() and used.tolist() == [False] * 2 + [True] * (len(k) - 4) + [False] * 2
    inner = slice(2, -2)
    assert mean == pytest.approx(np.sum((k[inner][1:] + k[inner][:-1]) / 2 * np.diff(y[inner]))
                                 / np.ptp(y[inner]) * np.sign(y[-1] - y[0]), rel=1e-12)


def _scaled(result, unit):
    """The front of ``result`` for lengths ``unit`` times as long under the same stresses."""
    front = copy.copy(result.front)
    object.__setattr__(front, "position", unit * front.position)
    for mode in ("opening", "sliding", "tearing"):
        name = mode + "_stress_intensity_factor"
        object.__setattr__(front, name, unit ** 0.5 * getattr(front, name))
    return SimpleNamespace(front=front)


# ---- L7: units ---------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("unit", [1e-9, 1e3])
def test_lengths_scale_out(unit, grew, table):
    """Everything but the solves, whose scaling is C6: their fronts are scaled here."""
    law = dict(reference_growth_rate=f"{1e-11 * unit!r} m", paris_exponent=3,
               reference_stress_intensity_range=f"{1e6 * unit ** 0.5!r} N/m^(3/2)")
    doc = grown(strip(unit=unit), final=f"{0.6 * unit!r} m", law=law)
    lengths, runs = crack_life.lengths(doc), [_scaled(r, unit) for r in table[1]]
    assert lengths == pytest.approx(unit * table[0], rel=1e-12)
    longer = [(crack_life.at_length(doc, a), (i, None)) for i, a in enumerate(lengths) if i]
    g = crack_life.grow(doc, runs[0], longer, lambda _doc, i: runs[i])
    assert g.mean_stress_intensity_factor == pytest.approx(unit ** 0.5 * grew.growth.mean_stress_intensity_factor, rel=1e-12)
    assert g.life.repeats_to_end == pytest.approx(grew.growth.life.repeats_to_end, rel=1e-9)


@pytest.mark.parametrize("rate, stress_unit, scale", [
    ("4.2e-8 m", "MPa m^(1/2)", 1.0), ("4.2e-5 mm", "N/mm^(3/2)", 1e6 / 1000 ** 1.5),
    (f"{4.2e-8 / 0.0254!r} in", "ksi in^(1/2)", 1e6 / (6894757.293168 * 0.0254 ** 0.5)),
    (f"{4.2e-8 / 0.0254!r} in", "psi in^(1/2)", 1e6 / (6894.757293168 * 0.0254 ** 0.5))])
def test_the_law_may_be_given_in_the_units_of_its_source(life_of, rate, stress_unit, scale):
    """L7: the same material, 4.2e-8 m a cycle at 20 MPa m^(1/2), m = 3.3, threshold 0.1, toughness 60."""
    k = lambda value: f"{value * scale!r} {stress_unit}"
    law = lambda r, k: dict(law=dict(reference_growth_rate=r, reference_stress_intensity_range=k(20.0),
                                     paris_exponent=3.3),
                            threshold_stress_intensity_range=k(0.1), fracture_toughness=k(60.0))
    si = life_of(**law("4.2e-8 m", lambda v: f"{v * 1e6!r} N/m^(3/2)")).life
    life = life_of(**law(rate, k)).life
    assert life.status == si.status == "final_length"
    assert life.repeats_to_end == pytest.approx(si.repeats_to_end, rel=1e-9)


# ---- what the run tells and saves --------------------------------------------------------------------------------------

def test_the_log_the_summary_and_the_files(grew, table, tmp_path):
    grew.save(tmp_path / "out")
    g, summary = grew.growth, json.loads((tmp_path / "out" / "summary.json").read_text())
    s, log = summary["crack_growth"], "\n".join(grew.log)
    assert s["repeats_to_end"]["value"] == g.life.repeats_to_end
    assert s["from_the_largest_k_on_the_front"]["repeats_to_end"]["value"] == g.life_from_largest.repeats_to_end
    assert s["assumption"] == "the crack across the whole width keeps a straight front" and s["assumption"] in log
    assert s["largest_variation_along_front"] == g.variation.max() > 0 and "differs by" in log
    assert "closes the crack" in s["load_below_zero"] and "with the largest K_I on the front" in log
    with np.load(tmp_path / "out" / "fields.npz") as f:
        assert np.array_equal(f["table_crack_length"], g.crack_length)
        assert np.array_equal(f["life_load_repeats"], g.life.repeats)
        added = set(f.files) - set(table[1][0].arrays()) - {"field_layout", "result_format", "metadata_json"}
        assert added == set(crack_life.FIELDS) - set(surface_crack_life.FIELDS)                 # and everything else is of the document's own length
        for name, value in table[1][0].arrays().items():
            assert np.array_equal(f[name], value, equal_nan=True), name


@pytest.fixture
def stored(monkeypatch, table):
    """Runs of the strip take its three solves from ``table`` instead of solving; returns them in that order."""
    runs = [copy.copy(r) for r in table[1]]
    sizes = [r.doc.si["mesh"]["element_size"] for r in runs]

    def solved(doc, _mesh, _seconds):
        at = int(np.argmin(np.abs(np.array(sizes) / doc.si["mesh"]["element_size"] - 1)))
        assert sizes[at] == pytest.approx(doc.si["mesh"]["element_size"], rel=1e-12)
        runs[at].doc = doc
        return runs[at]
    for r in runs:
        r.warnings, r.coded, r.timings = list(r.warnings), list(r.coded), dict(r.timings)
    monkeypatch.setattr(c3, "_solved", solved)
    return runs


def test_values_in_another_unit_are_one_diagnostic(stored):
    """The engine is called three times and would warn as often; the document has one diagnostic and its life."""
    slip = {**LAW, "reference_stress_intensity_range": "1 N/m^(3/2)"}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = run(grown(strip(), law=slip), verbose=False)
    told = [d for d in result.doc.diagnostics if d.code == "W-CRACK-GROWTH-SCALE"]
    assert len(told) == 1 and told[0].path == HERE and "one cycle grows the crack" in told[0].message
    assert sum("W-CRACK-GROWTH-SCALE" in line for line in result.log) == 1 and np.isfinite(result.growth.life.repeats_to_end)


def test_too_few_lengths_are_warned_about(grew):
    g = copy.copy(grew.growth)
    assert g.interval_estimate < crack_life.ESTIMATE_WARNED and g.warnings == []
    life = lambda factor=1.0, status=g.life.status: SimpleNamespace(repeats_to_end=factor * g.life.repeats_to_end, status=status)
    for pair in ((life(1.16), life()), (life(), life(1.16))):                      # either half of the lengths
        g.lives_from_half = pair
        told, = g.warnings
        assert "changes by 16 %" in told and "crack_length_count" in told
    g.lives_from_half = (life(), life(status="fracture"))
    told, = g.warnings
    assert "ends in another way" in told and "ends in another way" in g.lines()[-1]
    assert g.summary()["relative_change_without_every_other_length"] is None


def test_six_lengths_that_keep_the_last_interval_are_told(monkeypatch):
    """K rises and falls again, so the last interval decides much of the life. The even lengths keep that interval: they change the
    life by 0.5 % where it is 5 % off, and nothing was said."""
    doc = grown(strip(), count=6, law={**LAW, "paris_exponent": 4.0})

    def opening(length):
        part = np.log(length / 0.5) / np.log(1.2)
        return 1e6 * np.exp(0.3 * (part - 1.5 * (np.maximum(part - 0.75, 0) / 0.25) ** 2))
    monkeypatch.setattr(crack_life, "_row", lambda _run, length: (float(opening(length)),) * 2 + (0.0, 0.0))
    growth = crack_life.grow(doc, None, [(doc, (None, None))] * 5, lambda *_a: None)
    fine = crack_life.lengths(grown(strip(), count=50))
    record = doc.si["materials"]["steel"]
    exact = crack_growth_life(crack_length=fine, stress_intensity_factor=opening(fine), load_factor=[0, 1], periodic=True,
                              **{key: float(record[key]) for key in crack_life.LAW_KEYS}).repeats_to_end
    evens, odds = (abs(half.repeats_to_end / growth.life.repeats_to_end - 1) for half in growth.lives_from_half)
    assert abs(growth.life.repeats_to_end / exact - 1) > 0.05 > 0.01 > evens and growth.interval_estimate == odds > 0.05
    told, = [d for d in doc.diagnostics if d.code == "W-CRACK-LENGTHS"]
    assert told.path == HERE + ".crack_length_count" and "raise results.crack_growth.crack_length_count" in told.message


def test_a_right_document_has_no_scale_diagnostic_and_other_warnings_pass(grew, monkeypatch):
    assert not [d for d in grew.doc.diagnostics if d.code == "W-CRACK-GROWTH-SCALE"]

    def other(*_args):
        warnings.warn("something else", RuntimeWarning)
    monkeypatch.setattr(crack_life, "_grow", other)
    with pytest.warns(RuntimeWarning, match="something else"):
        crack_life.grow(grew.doc, None, (), None)


def test_a_warning_at_another_length_is_told(stored):
    """Every mesh of the strip but the first is told to disagree between its tubes."""
    for other in stored[1:]:
        text = "K differs by 7 % between the integration tubes"
        other.warnings.append(text)
        other.coded.append((c3.TUBES, text))
    result = run(grown(strip()), verbose=False)
    assert result.warnings == ["at 2 of the 2 other crack sizes solved for the growth: K differs by 7 % between the "
                               "integration tubes"]
    assert result.summary()["warnings"] == result.warnings and "other crack sizes" in result.log[-1]
    assert [(d.code, d.path, d.message) for d in result.doc.diagnostics.warnings] == [
        ("W-CRACK-TUBES", "physics.crack.crack", result.warnings[0])]


def test_each_kind_of_warning_at_other_lengths_is_a_diagnostic_of_its_own(stored):
    """Only the first was one, so that ``accept`` of it hid that the faces overlap at another length."""
    stored[1].coded += [(c3.TUBES, "K differs"), (c3.TUBES, "no second tube")]
    stored[2].coded += [(c3.TUBES, "K differs more"), (c3.OVERLAP, "the faces overlap"), ("W-CRACK-END", "an end")]
    result = run(grown(strip()), verbose=False)
    of = "other crack sizes solved for the growth:"
    assert [(d.code, d.message) for d in result.doc.diagnostics.warnings] == [
        ("W-CRACK-TUBES", f"at 2 of the 2 {of} K differs"), ("W-CRACK-FACES-OVERLAP", f"at 1 of the 2 {of} the faces overlap")]
    assert result.warnings == [d.message for d in result.doc.diagnostics.warnings]


def test_too_few_lengths_are_a_diagnostic(monkeypatch, stored):
    monkeypatch.setattr(crack_life.CrackGrowth, "warnings", ["the life changes by 9 %"])
    result = run(grown(strip()), verbose=False)
    assert [(d.code, d.path, d.message) for d in result.doc.diagnostics.warnings] == [
        ("W-CRACK-LENGTHS", HERE + ".crack_length_count", "the life changes by 9 %")]
