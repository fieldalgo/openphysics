# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""docs/guide/warnings.md lists every warning code of the register once, in both languages, and its four runs give the
numbers it prints. A new code in physmat's quantities.json needs one row in each page: the failure prints the row."""
import copy
import importlib
from importlib import resources
import json
from pathlib import Path
import re

import pytest

ROOT = Path(__file__).resolve().parents[2]
PAGES = {"en": ROOT / "docs/guide/warnings.md", "ko": ROOT / "docs/locales/ko/pages/guide/warnings.md"}
RESERVED = {"en": "### Reserved codes", "ko": "### 아직 나지 않는 코드"}
REGISTER = json.loads(resources.files("physmat").joinpath("quantities.json").read_text(encoding="utf-8"))
CODES = {code: entry for code, entry in REGISTER["diagnostics"].items() if code.startswith("W-")}


def rows(language):
    """([(code, meaning, action)] of the tables, [codes of the reserved section])."""
    tables, reserved = PAGES[language].read_text(encoding="utf-8").split(RESERVED[language])
    found = []
    for line in tables.splitlines():
        if line.startswith("| `W-") and re.match(r"\| `W-[A-Z0-9-]+` \| ", line):
            cells = [cell.strip().replace("\\|", "|") for cell in re.split(r"(?<!\\)\|", line)[1:-1]]
            if len(cells) == 3:                                     # the table of runs in section 2 has four
                found.append((cells[0].strip("`"), cells[1], cells[2]))
    return found, re.findall(r"`(W-[A-Z0-9-]+)`", reserved)


@pytest.mark.parametrize("language", ["en", "ko"])
def test_every_code_has_one_row_with_the_registers_sentence(language):
    table, reserved = rows(language)
    listed = [code for code, _, _ in table] + reserved
    missing = [f"| `{code}` | {CODES[code][language]} | ... |" for code in CODES if code not in listed]
    assert not missing, f"add to {PAGES[language].relative_to(ROOT)}, with what to do:\n" + "\n".join(missing)
    assert sorted(listed) == sorted(CODES), "a code is listed twice, or is not in the register"
    assert [(code, text) for code, text, _ in table if text != CODES[code][language]] == []
    assert all(action for _, _, action in table)


def test_both_languages_have_the_same_rows_in_the_same_order():
    english, korean = rows("en"), rows("ko")
    assert [row[0] for row in english[0]] == [row[0] for row in korean[0]] and english[1] == korean[1]


def test_the_reserved_codes_are_those_that_no_code_raises():
    """A code is raised when a package's source quotes it, or an entry of the register names it."""
    folders = [Path(importlib.import_module(name).__file__).parent for name in ("galerkin", "meshine", "physmat", "simcase")]
    source = "\n".join(path.read_text(encoding="utf-8") for folder in folders for path in folder.rglob("*.py"))
    quoted = set(re.findall(r"""["'](W-[A-Z0-9-]+)["']""", source))
    named = set(re.findall(r"W-[A-Z0-9-]+", json.dumps({k: v for k, v in REGISTER.items() if k != "diagnostics"})))
    assert set(rows("en")[1]) == set(CODES) - quoted - named


# -- the four runs of section 2 ----------------------------------------------------------------------------------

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
    for cells in ([20, 4], [40, 8], [160, 32]):
        plate["mesh"]["subdivision_count"] = cells
        _, summary, codes = solve(plate)
        assert codes == (["W-P1-LOCKING"] if cells == [20, 4] else [])
        deflection[cells[0]] = 1e6 * summary["balance"]["maximum_displacement"]["value"]
    assert [f"{deflection[n]:.1f}" for n in (20, 40, 160)] == ["42.7", "49.2", "51.8"]
    printed("42.7 µm", "49.2 µm", "51.8 µm")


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


def test_the_accept_of_section_3_reaches_the_warning():
    plate = held_plate()
    entry = plate["physics"]["plate"]
    entry["traction"] = {"right": ["0 MPa", "1 MPa"]}
    entry["accept"] = {"W-P1-LOCKING": "only the direction of the deflection is used"}
    _, summary, codes = solve(plate)
    (warning,) = [d for d in summary["diagnostics"] if d["code"] == "W-P1-LOCKING"]
    assert codes == ["W-P1-LOCKING"] and warning["acknowledged"] == entry["accept"]["W-P1-LOCKING"]
