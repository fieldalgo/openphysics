# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/result_evidence.py: simcase's evidence data is the documentation's, and each kind of disagreement is caught.

The first tests read the pages with code of their own (``_rows``), sharing nothing with the tool."""
import json
from pathlib import Path
import re
import shutil
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import result_evidence as tool  # noqa: E402
from simcase import result_evidence  # noqa: E402

DATA = result_evidence._data()                        # as a reader gets it: the files leave out usual values
DOCS = {"en": ROOT / "docs", "ko": ROOT / "docs/locales/ko/pages"}
#: page -> (its rows of validation tables, its items of the English register), counted by hand on main 4ba78f1 (2027-01-01)
COUNTED = {"electric_steady3d": (7, 0), "thermal_steady3d": (39, 4), "joule_steady3d": (18, 3),
           "mechanics_thermoelastic3d": (39, 6), "mechanics_elasticity3d": (25, 1), "multiphysics_document": (9, 0)}
HEADS = {"Threshold", "Gate", "Criterion", "Registered", "Gated (1e-9 unless stated)", "Result"}


def _tables(page, language):
    """Every table of the page as (its heading, its rows of cells with the header first), links as their text: a second
    reading, by splitting."""
    tables, inside, heading = [], False, ""
    for line in (DOCS[language] / f"packages/simcase/{page}.md").read_text(encoding="utf-8").split("\n"):
        if re.match("#+ ", line):
            heading = line.lstrip("# ")
        cells = [_words(c.strip().replace("\0", "\\|")) for c in line.strip().replace("\\|", "\0")[1:-1].split("|")]
        if not line.strip().startswith("|"):
            inside = False
        elif not inside:
            inside = True
            tables.append((heading, [cells]))
        elif set("".join(cells)) - set("-: "):
            tables[-1][1].append(cells)
    return [(heading, rows) for heading, rows in tables if len(rows) > 1]


def _rows(page, language):
    """Every row of the page's validation tables. The English table in the same place says which these are, so that the
    words of a Korean header do not matter; a table that the tool says is about no connection of the 3D types is left out."""
    english, here = _tables(page, "en"), _tables(page, language)
    assert len(english) == len(here)
    return [row for (heading, rows), (_heading, own) in zip(english, here)
            if rows[0][0] in {"Check", "Gate", "Case"} and HEADS & set(rows[0][1:])
            and not (page == "multiphysics_document" and heading in tool.OTHER_SECTIONS) for row in own[1:]]


def _words(text):
    return re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)


@pytest.mark.parametrize("language", ["en", "ko"])
@pytest.mark.parametrize("page", COUNTED)
def test_the_rows_are_those_of_the_page_in_both_directions(page, language):
    ours = [[_words(c) for c in row[1:]] for table in DATA["pages"][f"packages/simcase/{page}.md"][language]["tables"]
            for row in table["rows"]]
    assert ours == _rows(page, language) and len(ours) >= COUNTED[page][0]


@pytest.mark.parametrize("language", ["en", "ko"])
def test_only_these_rows_are_recorded_as_failed(language):
    said = [(page, row[0]) for page in COUNTED for row in _rows(page, language)
            if re.search(r"\bfailed\b|\*\*실패\*\*", " ".join(row))]
    flagged = [(name.split("/")[-1][:-3], row[1]) for name, page in DATA["pages"].items()
               for table in page[language].get("tables", []) for row in table["rows"] if row[0] == "failed"]
    assert said == flagged and [page for page, _ in flagged] == ["thermal_steady3d", "mechanics_thermoelastic3d"]


@pytest.mark.parametrize("language", ["en", "ko"])
def test_every_item_of_the_register_is_there_and_nothing_else_as_one(language):
    text = (DOCS[language] / "validation/registered-not-met.md").read_text(encoding="utf-8")
    label = {"en": "Item", "ko": "항목"}[language]
    for name, page in DATA["pages"].items():
        listed = re.findall(rf"^- \*\*{label}\*\* \(\[(?:(?!\]\().)*\]\(\.\./{re.escape(name)}[^)]*\)\): (.*)$", text, re.M)
        items = page[language]["not_met"]
        assert sorted(_words(t) for t in listed) == sorted(_words(i["text"]) for i in items if i["in_register"]), name
        for item in items:                                       # the others are on the page, word for word
            whole = re.sub(r"\s+", " ", (DOCS[language] / name).read_text(encoding="utf-8"))
            assert item["in_register"] or _words(item["text"]) in _words(whole)
        short = name.split("/")[-1][:-3]
        if language == "en" and name.startswith("packages/simcase/"):
            assert len(listed) >= COUNTED[short][1]


def test_the_data_is_up_to_date_and_small():
    assert not (found := tool.check()), "\n".join(found)
    assert max(path.stat().st_size for path in tool.DATA.iterdir()) < 200_000


def test_a_reader_gets_every_field_that_the_files_leave_out():
    assert json.dumps(DATA) == json.dumps(tool.build())          # the order of the fields too: ``simcase evidence --json`` shows it
    items = [item for name in json.loads((tool.DATA / tool.INDEX).read_text(encoding="utf-8"))["pages"].values()
             for one in json.loads((tool.DATA / name).read_text(encoding="utf-8")).values() for item in one["not_met"]]
    assert any("in_register" not in item for item in items) and any(item.get("in_register") is False for item in items)
    assert not [item for item in items if "not documented" in item.values() or "문서에 없음" in item.values()]


# -- a disagreement is caught ------------------------------------------------------------------------------------------

@pytest.fixture
def copy(tmp_path):
    """The pages the tool reads, in a folder of their own."""
    names = [*DATA["pages"], "validation/registered-not-met.md"]
    for prefix in DATA["prefix"].values():
        for name in names:
            (tmp_path / prefix / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ROOT / prefix / name, tmp_path / prefix / name)
        path = tmp_path / prefix / "validation/registered-not-met.md"      # only the entries of these pages: a tenth of it
        entries = re.split(r"(?m)^(?=- \*\*|#+ |<!--)", path.read_text(encoding="utf-8"))
        path.write_text("".join(e for e in entries if not e.startswith("- **") or any(f"../{n}#" in e for n in names)),
                        encoding="utf-8")
    shutil.copytree(tool.DATA, tmp_path / "data")
    return tmp_path


def test_the_copied_pages_agree_before_a_change(copy):
    assert tool.check(copy, copy / "data") == []


def _change(root, name, old, new, languages=("en", "ko")):
    for language in languages:
        path = root / DATA["prefix"][language] / name
        text = path.read_text(encoding="utf-8")
        assert text.count(old) == 1, (path, old, text.count(old))
        path.write_text(text.replace(old, new), encoding="utf-8")


THERMAL, JOULE = "packages/simcase/thermal_steady3d.md", "packages/simcase/joule_steady3d.md"


def _row_of(root, name, language, start):
    lines = (root / DATA["prefix"][language] / name).read_text(encoding="utf-8").splitlines()
    (line,) = [line for line in lines if line.startswith(start)]
    return line


def _after_row(root, name, start, more):
    for language in ("en", "ko"):
        row = _row_of(root, name, language, start)
        _change(root, name, row, more(row), (language,))


def _register_item(root):
    for language in ("en", "ko"):
        path = root / DATA["prefix"][language] / "validation/registered-not-met.md"
        lines = path.read_text(encoding="utf-8").splitlines()
        (k,) = [i for i, line in enumerate(lines) if "joule_steady3d.md#" in line and "G-K3" in line and line.startswith("- **")]
        path.write_text("\n".join(lines[:k] + lines[k + 4:]), encoding="utf-8")


def _edit(path, old, new):
    text = path.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new), encoding="utf-8", newline="\n")


CHANGES = {
    "a digit of a measured value": lambda r: _change(r, THERMAL, "1.68e-2, 7.51e-3, 2.71e-3", "1.68e-2, 7.51e-3, 2.81e-3"),
    "a digit of a threshold": lambda r: _after_row(r, THERMAL, "| G0 |", lambda row: row.replace("2e-3", "3e-3")),
    "a row removed": lambda r: _after_row(r, JOULE, "| JH5 ", lambda row: ""),
    "a row added": lambda r: _after_row(r, THERMAL, "| C5 |", lambda row: row + "\n| C6 | new | 1 | 2 |"),
    "a new validation table": lambda r: _after_row(r, THERMAL, "| C5 |", lambda row: row + (
        "\n\nText.\n\n| Check | Case | Threshold | Measured |\n|---|---|---|---|\n| C6 | new | 1 | 2 |")),
    "a table with an unknown header": lambda r: _after_row(r, THERMAL, "| C5 |", lambda row: row + (
        "\n\nText.\n\n| Trial | Limit |\n|---|---|\n| C6 | 1 |")),
    "the words not met removed": lambda r: (
        _change(r, THERMAL, "**not met for q3**: 0.51", "0.51", ("en",)), _change(r, THERMAL, "**q3 미달**: 0.51", "0.51", ("ko",))),
    "an item of the register removed": _register_item,
    "a number of the Korean page only": lambda r: _change(r, THERMAL, "1.68e-2, 7.51e-3", "1.68e-2, 7.61e-3", ("ko",)),
    "a file edited by hand": lambda r: _edit(r / "data/simcase-thermal_steady3d.json", "1.68e-2", "1.58e-2"),
    "the index edited by hand": lambda r: _edit(r / "data/index.json", "galerkin/thermal3d.md\"]", "galerkin/hexahedra.md\"]"),
    "a file written in another way": lambda r: _edit(r / "data/simcase-thermal_steady3d.json", '{\n"en":', '{ "en":'),
    "a file missing": lambda r: (r / "data/simcase-thermal_steady3d.json").unlink(),
    "a file of no page": lambda r: shutil.copy(r / "data/index.json", r / "data/simcase-thermal_steady2d.json"),
}
NAMED = {"the index edited by hand": "index.json/types/thermal.steady3d/engine", "a file missing": "thermal_steady3d.json cannot be read",
         "a file written in another way": "thermal_steady3d.json is not written", "a file of no page": "thermal_steady2d.json: no page",
         "a table with an unknown header": "Trial | Limit", "a number of the Korean page only": "7.61e-3",
         "an item of the register removed": "joule_steady3d.md", "a row removed": "joule_steady3d.md"}


@pytest.mark.parametrize("what", CHANGES)
def test_a_change_of_one_side_fails_with_the_command_that_settles_it(copy, what):
    CHANGES[what](copy)
    found = "\n".join(tool.check(copy, copy / "data"))
    assert NAMED.get(what, "thermal_steady3d.md") in found, found
    assert "python tools/result_evidence.py --write" in found
    if what not in ("a table with an unknown header", "a number of the Korean page only"):      # those need an edit first
        tool.write(tool.build(copy), copy / "data")
        assert tool.check(copy, copy / "data") == []


def test_a_file_that_the_tool_does_not_remove_is_to_be_deleted_by_hand(copy):
    (copy / "data/notes.txt").write_text("mine", encoding="utf-8")
    tool.write(tool.build(copy), copy / "data")
    assert "notes.txt: no page has this file; delete it yourself" in tool.check(copy, copy / "data")[0]


def test_a_new_engine_page_and_a_new_heading_of_the_chain_page_are_not_left_out(copy):
    _change(copy, THERMAL, "## Limits\n", "## Limits\n\nSee [modes](../galerkin/structural_modes3d.md).\n", ("en",))
    assert "structural_modes3d.md" in tool.check(copy, copy / "data")[0]
    shutil.copy(ROOT / "docs" / THERMAL, copy / "docs" / THERMAL)
    assert "CHAINS" not in "".join(tool.check(copy, copy / "data"))
    _change(copy, "packages/simcase/multiphysics_document.md", "\n## Validation\n", "\n## More checks\n", ("en",))
    assert tool.check(copy, copy / "data")


SECTION = """
## {title}

{words}

| {check} | {threshold} | {measured} |
|---|---|---|
| Z1 | 1 | {outcome} |

### {more}

{words}

"""


def _section(root, before, title, place=None):
    """A section with a table and two unmet passages, one of them in a subsection, on both multiphysics pages."""
    for language, heading, words in (("en", before[0], ("Check", "Threshold", "Measured", "2: registered, not met", "It is not met.", "More")),
                                     ("ko", before[1], ("검사", "기준", "측정", "2: 미충족", "미충족입니다.", "더"))):
        check, threshold, measured, outcome, sentence, more = words
        _change(root, tool.MULTIPHYSICS, f"\n## {heading}\n", SECTION.format(
            title=title, words=sentence, check=check, threshold=threshold, measured=measured, outcome=outcome, more=more)
            + f"## {heading}\n", (language,))


RESULTS = ("Results: `multiphysics-run-v1`", "결과: `multiphysics-run-v1`")


def _passages(data, language):
    """(connection, text) of the unmet criteria of the multiphysics page."""
    return [(i["chain"], i["text"]) for i in data["pages"][tool.MULTIPHYSICS][language]["not_met"]]


def _added(before, after):
    rest = list(after)
    for one in before:
        rest.remove(one)                            # every passage that was there is there, with its connection
    return [chain for chain, _text in rest]


@pytest.mark.parametrize("listed", ["CHAINS", "OTHER_SECTIONS"])
def test_a_listed_section_needs_only_the_command_and_its_criteria_go_with_it(copy, monkeypatch, listed):
    before = tool.build(copy)
    _section(copy, RESULTS, "A section of this test")
    chain = "of-this-test" if listed == "CHAINS" else "other"
    if listed == "CHAINS":
        monkeypatch.setitem(tool.CHAINS, chain, ("A section of this test", [("a.type", "b.type")]))
    else:
        monkeypatch.setitem(tool.OTHER_SECTIONS, "A section of this test", "nothing of the 3D types")
    data = tool.build(copy)
    for language in ("en", "ko"):
        assert _added(_passages(before, language), _passages(data, language)) == [chain] * 3
        old, new = ([t["chain"] for t in d["pages"][tool.MULTIPHYSICS][language]["tables"]] for d in (before, data))
        assert sorted(new) == sorted([*old, *([chain] if listed == "CHAINS" else [])])
    assert set(data["chains"]) - set(before["chains"]) == ({chain} if listed == "CHAINS" else set())


def test_an_unlisted_section_stops_the_tool_and_a_passage_elsewhere_is_of_unknown_connection(copy):
    before = tool.build(copy)
    _section(copy, RESULTS, "Something new")
    found = "\n".join(tool.check(copy, copy / "data"))
    assert "'Something new'" in found and "CHAINS" in found and tool.COMMAND in found
    for language, sentence in (("en", "It is not met."), ("ko", "미충족입니다.")):
        shutil.copy(ROOT / DATA["prefix"][language] / tool.MULTIPHYSICS, copy / DATA["prefix"][language] / tool.MULTIPHYSICS)
        _change(copy, tool.MULTIPHYSICS, f"\n## {RESULTS[language == 'ko']}\n", f"\n## {RESULTS[language == 'ko']}\n\n{sentence}\n", (language,))
    data = tool.build(copy)
    for language in ("en", "ko"):
        assert _added(_passages(before, language), _passages(data, language)) == [None]


def test_the_sections_that_this_round_adds_are_listed():
    assert {heading for heading, _pairs in tool.CHAINS.values()} >= {
        "The same chain on a 3D component", "A conductivity that follows the temperature", "A part that a fluid cools"}
    assert "Sweeps: one value, several points" in tool.OTHER_SECTIONS
