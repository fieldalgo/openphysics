# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""docs/guide/warnings.md lists every warning code of the register once, in both languages (tools/warning_guide.py), and
its five runs give the numbers it prints. A new code in physmat's quantities.json needs one row in each page."""
import copy
import importlib
from importlib import resources
import json
from pathlib import Path
import re
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import warning_guide  # noqa: E402

PAGES = warning_guide.PAGES
REGISTER = json.loads(resources.files("physmat").joinpath("quantities.json").read_text(encoding="utf-8"))
CODES = {code: entry for code, entry in REGISTER["diagnostics"].items() if code.startswith("W-")}


def listed(language):
    """(codes of the tables in order, codes of the reserved section)."""
    _, tables, reserved = warning_guide.parts(PAGES[language].read_text(encoding="utf-8"), language)
    return [row[0] for row in warning_guide.ROW.findall(tables)], re.findall(r"`(W-[A-Z0-9-]+)`", reserved)


@pytest.mark.parametrize("language", ["en", "ko"])
def test_every_code_has_one_row_with_the_registers_sentence(language):
    page = PAGES[language]
    read = lambda target: (page.parent / target).read_text(encoding="utf-8") if (page.parent / target).is_file() else ""
    found = warning_guide.problems(page.read_text(encoding="utf-8"), language, CODES, read)
    assert not found, f"{PAGES[language].relative_to(ROOT)}, see tools/warning_guide.py:\n" + "\n".join(found)


def test_both_languages_have_the_same_rows_in_the_same_order():
    assert listed("en") == listed("ko")


def test_the_check_sees_a_missing_a_double_an_unknown_and_a_changed_row():
    text = PAGES["en"].read_text(encoding="utf-8")
    line = next(row for row in text.splitlines() if row.startswith("| `W-TIME-STEP` | The"))
    check = lambda changed: [p.split(":")[0] for p in warning_guide.problems(changed, "en", CODES)]
    assert check(text.replace(line + "\n", "")) == ["no row"]
    assert check(text.replace(line, line + "\n" + line)) == ["listed twice"]
    unknown = text.replace(line, line + "\n| `W-NO-SUCH-CODE` | x | y | [z](../a.md) |")
    assert check(unknown)[0] == "not in the register"
    changed = text.replace("The steps of a transient are too long", "Steps are long")
    assert check(changed) == ["a meaning differs from the register"]
    assert warning_guide.refreshed(changed, "en", CODES) == warning_guide.refreshed(unknown, "en", CODES) == text


def test_a_row_needs_a_link_to_a_page_that_names_its_code():
    text = PAGES["en"].read_text(encoding="utf-8")
    line = next(row for row in text.splitlines() if row.startswith("| `W-TIME-STEP` | The"))
    bare = line[:line.rindex(" [")]
    check = lambda changed, read=None: warning_guide.problems(changed, "en", CODES, read)
    assert check(text.replace(line, bare)) == ["no link to the section that explains it: W-TIME-STEP"]
    names = " ".join(CODES).replace("W-TIME-STEP", "")
    assert [p for p in check(text, lambda target: names) if "does not name it" in p][0].split(": ")[1].startswith("W-TIME-STEP,")


def test_write_moves_a_warning_out_of_the_document_format_page():
    """A batch that still adds its row there: the guide takes the link, and only what no other page explains stays."""
    text = PAGES["en"].read_text(encoding="utf-8")
    line = next(row for row in text.splitlines() if row.startswith("| `W-TIME-STEP` | The"))
    bare = text.replace(line, line[:line.rindex(" [")])
    own, copy = "| `W-DEPTH-RATIO` | outside 1e-6 to 1e6 |\n", "| `W-TIME-STEP` | too long ([steps](thermal_transient2d.md#time-error-of-long-steps)) |\n"
    both = "| `E-A`, `W-TIME-STEP` | an error keeps its row |\n"
    links = warning_guide.format_rows(own + copy + both)
    assert links == {"W-DEPTH-RATIO": None, "W-TIME-STEP": "[steps](../packages/simcase/thermal_transient2d.md#time-error-of-long-steps)"}
    written = warning_guide.refreshed(bare, "en", CODES, links)
    assert links["W-TIME-STEP"] in written and not warning_guide.problems(written, "en", CODES)
    assert warning_guide.without_copies(own + copy + both, written, "en") == own + both


def test_the_reserved_codes_are_those_that_no_code_raises():
    """A code is raised when a package's source quotes it, or an entry of the register names it."""
    folders = [Path(importlib.import_module(name).__file__).parent for name in ("galerkin", "meshine", "physmat", "simcase")]
    source = "\n".join(path.read_text(encoding="utf-8") for folder in folders for path in folder.rglob("*.py"))
    quoted = set(re.findall(r"""["'](W-[A-Z0-9-]+)["']""", source))
    named = set(re.findall(r"W-[A-Z0-9-]+", json.dumps({k: v for k, v in REGISTER.items() if k != "diagnostics"})))
    assert set(listed("en")[1]) == set(CODES) - quoted - named


# -- the five runs of section 2 ----------------------------------------------------------------------------------

def solve(document):
    from simcase import Document, run
    result = run(Document.from_dict(copy.deepcopy(document)))
    summary = result.summary()
    return result, summary, [d["code"] for d in summary["diagnostics"] if d["code"].startswith("W-")]


def example(name):
    return json.loads((ROOT / "examples/simcase" / f"{name}.json").read_text(encoding="utf-8"))


def held_plate():
    plate = example("elastic_plate")
    plate["physics"]["plate"]["prescribed_displacement"] = {"left": {"x": "0 mm", "y": "0 mm"}}
    return plate


def printed(*numbers):
    """The numbers stand in the table of section 2 in both languages."""
    for path in PAGES.values():
        text = path.read_text(encoding="utf-8")
        assert all(number in text for number in numbers), (path, numbers)


def test_the_locking_run():
    plate, deflection = held_plate(), {}
    plate["physics"]["plate"]["traction"] = {"right": ["0 MPa", "1 MPa"]}
    for cells in ([20, 4], [60, 12], [160, 32]):
        plate["mesh"]["subdivision_count"] = cells
        _, summary, codes = solve(plate)
        assert codes == (["W-P1-LOCKING"] if cells == [20, 4] else [])
        deflection[cells[0]] = 1e6 * summary["balance"]["maximum_displacement"]["value"]
    assert [f"{deflection[n]:.1f}" for n in (20, 60, 160)] == ["42.7", "50.7", "51.8"]
    printed("42.7 µm", "50.7 µm", "51.8 µm")


def test_the_time_step_run():
    slab = example("transient_thermal_boundary")
    _, short, none = solve(slab)
    slab["study"]["time"]["values"] = [0, 80]
    _, long, codes = solve(slab)
    assert codes == ["W-TIME-STEP"] and none == []
    ends = [f"{s['minimum_temperature']['values'][-1]:.1f}" for s in (long, short)]
    assert ends == ["373.1", "370.5"]
    printed("373.1 K", "370.5 K")


def test_the_skin_depth_run():
    bars, loss = example("eddy_current_busbar_pair"), []
    bars["physics"]["field"]["frequency"]["values"] = [100000]
    for size in (None, "0.1 mm"):
        for bar in bars["geometry"]["components"]["bars"]["features"] if size else []:
            bar["element_size"] = size
        _, summary, codes = solve(bars)
        assert codes == ([] if size else ["W-SKIN-DEPTH", "W-SKIN-DEPTH"])
        loss.append(1e3 * summary["joule_power_per_depth"]["values"][0])
    assert loss == pytest.approx([9.42, 8.71], abs=0.02)             # the mesher may choose otherwise elsewhere
    printed("9.42 mW/m", "8.71 mW/m", "8.66 mW/m")


def test_the_unbounded_peak_run():
    plate = held_plate()
    plate["results"]["mesh_check"] = True
    _, summary, codes = solve(plate)
    peak = summary["mesh_check"]["von_mises_stress_peak"]
    assert codes == ["W-PEAK-UNBOUNDED"]
    assert [f"{peak[key]['value'] / 1e6:.3f}" for key in ("value", "second_value")] == ["1.083", "1.181"]
    printed("1.083 MPa", "1.181 MPa")


def test_the_sliding_contact_run():
    """Only the run with the warning, in fewer steps to the same end: the shipped one, with "large", takes 44 s."""
    document = example("sliding_cylinder_on_block")
    slide = document["physics"]["slide"]
    top = slide["load_path"]["translation"]["top"]
    slide["sliding"], slide["load_path"]["translation"]["top"] = "small", top[::6][:3] + top[-1:]
    result, _, codes = solve(document)
    pressure = result.fields["contact_pressure"][-1]
    x = result.fields["node_coordinates"][result.fields["contact_node_ids"], 0]
    assert codes == ["W-CONTACT-LARGE-SLIDING"]
    assert 1e3 * float(x @ pressure / pressure.sum()) == pytest.approx(-0.05, abs=0.005)
    assert 1e-6 * pressure.max() == pytest.approx(5.49, abs=0.01)
    printed("−0.05 mm", "1.95 mm", "5.49 MPa", "5.50 MPa")


def test_the_accept_of_section_3_reaches_the_warning():
    plate = held_plate()
    entry = plate["physics"]["plate"]
    entry["traction"] = {"right": ["0 MPa", "1 MPa"]}
    entry["accept"] = {"W-P1-LOCKING": "only the direction of the deflection is used"}
    _, summary, codes = solve(plate)
    (warning,) = [d for d in summary["diagnostics"] if d["code"] == "W-P1-LOCKING"]
    assert codes == ["W-P1-LOCKING"] and warning["acknowledged"] == entry["accept"]["W-P1-LOCKING"]
