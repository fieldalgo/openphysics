# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_registered_not_met.py: the register and the documentation agree, and each kind of
disagreement is caught (on small synthetic trees)."""
import dataclasses
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_registered_not_met as c  # noqa: E402


@pytest.mark.parametrize("code", ["en", "ko"])
def test_the_register_agrees_with_the_documentation(code):
    problems = c.check(c.LANGUAGES[code])
    assert not problems, "\n".join(problems[:20]) + f"\n... {len(problems)} problems"
    entries, _ = c.parse_register(c.LANGUAGES[code])
    assert sum(e.kind == "item" for e in entries) > 100


PAGE = """# Heat solver

## Validation

| Check | Gate | Result |
|---|---|---|
| A1 order | >= 1.9 | 2.01 |
| A2 order | >= 2.9 | **registered, not met**: 2.41 |

The A2 order is not met because the mesh is pre-asymptotic. A finer mesh is planned.

## Notes

A gate that is not met is printed in bold.
"""

REGISTER = """# Register

<!-- register:begin -->

## heat

### [heat.md](../pages/heat.md)

- **Item** ([Validation](../pages/heat.md#validation)): Check: A2 order; Gate: >= 2.9; Result: **registered, not met**: 2.41
  - **Cause:** "because the mesh is pre-asymptotic"
  - **Next action:** "A finer mesh is planned."
  - **Impact:** Heat solver: not established: ">= 2.9"
- **Item** ([Validation](../pages/heat.md#validation)): The A2 order is not met because the mesh is pre-asymptotic. A finer mesh is planned.
  - **Cause:** "because the mesh is pre-asymptotic"
  - **Next action:** not documented
  - **Impact:** Heat solver: not established: "The A2 order"

## Lines that describe the convention

- **Line** ([Notes](../pages/heat.md#notes)): A gate that is not met is printed in bold.
  - **Why not an item:** States how results are printed.

<!-- register:end -->
"""


def _tree(tmp_path, page=PAGE, register=REGISTER):
    docs = tmp_path / "docs"
    (docs / "pages").mkdir(parents=True)
    (docs / "validation").mkdir()
    (docs / "pages" / "heat.md").write_text(page, encoding="utf-8")
    (docs / "validation" / "registered-not-met.md").write_text(register, encoding="utf-8")
    return dataclasses.replace(c.EN, sources=docs, register=docs / "validation" / "registered-not-met.md")


def test_a_consistent_tree_passes(tmp_path):
    assert c.check(_tree(tmp_path)) == []


def test_a_tree_on_another_drive_is_checked(tmp_path, monkeypatch):
    # On Windows the temporary directory can sit on another drive than the checkout, and
    # os.path.relpath to the checkout then raises; messages fall back to the full path.
    relpath = c.os.path.relpath

    def other_drive(path, start=None):
        if start is not None and Path(start) == c.ROOT:
            raise ValueError("path is on mount 'C:', start on mount 'D:'")
        return relpath(path, start)

    monkeypatch.setattr(c.os.path, "relpath", other_drive)
    lang = _tree(tmp_path)
    assert c.check(lang) == []
    assert c.shown(lang.register) == str(lang.register)
    broken = _tree(tmp_path / "b", register=REGISTER.replace("<!-- register:begin -->", ""))
    assert c.check(broken)[0].startswith(str(broken.register) + ": missing")


@pytest.mark.parametrize("change, expect", [
    (lambda p, r: (p, r.replace("""- **Item** ([Validation](../pages/heat.md#validation)): The A2 order is not met because the mesh is pre-asymptotic. A finer mesh is planned.
  - **Cause:** "because the mesh is pre-asymptotic"
  - **Next action:** not documented
  - **Impact:** Heat solver: not established: "The A2 order"
""", "")), "does not list"),                                                       # i1 an item deleted
    (lambda p, r: (p, r.replace("## Lines that", """- **Item** ([Validation](../pages/heat.md#validation)): Check: A3 order; Result: not met
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Heat solver: not established: "A3"

## Lines that""")), "no marked block"),                                           # i2 an item not in the docs
    (lambda p, r: (p, r.replace("**registered, not met**: 2.41", "**registered, not met**: 2.42")),
     "no marked block"),                                                            # i3 a digit changed
    (lambda p, r: (p, r.replace('"because the mesh is pre-asymptotic"\n  - **Next action:** "A',
                                '"because the mesh is too coarse"\n  - **Next action:** "A')),
     "not a quote of its section"),                                                 # i4 a cause not in the page
    (lambda p, r: (p + "\nThe A4 gate is not met.\n", r), "does not list"),        # i5 a new marked line
    (lambda p, r: (p, r.replace("heat.md#validation)): Check", "heat.md#validations)): Check")),
     "section link should be"),                                                    # i6 a wrong anchor
    (lambda p, r: (p, r.replace('not established: ">= 2.9"', 'not established: ">= 3.9"')),
     "must read"),                                                                   # i8 an impact not in the item
    (lambda p, r: (p, r.replace("  - **Next action:** not documented\n", "  - **Next action:** TODO\n")),
     "fill 'Next action'"),
    (lambda p, r: (p, r.replace("  - **Why not an item:** States how results are printed.\n", "")),
     "give the reason"),
])
def test_each_disagreement_is_caught(tmp_path, change, expect):
    page, register = change(PAGE, REGISTER)
    problems = c.check(_tree(tmp_path, page, register))
    assert any(expect in p for p in problems), problems


def test_update_keeps_written_fields_and_marks_new_items(tmp_path):
    lang = _tree(tmp_path, PAGE + "\nThe A4 gate is not met.\n")
    c.update(lang)
    text = lang.register.read_text(encoding="utf-8")
    assert '"A finer mesh is planned."' in text and "States how results are printed." in text
    assert "The A4 gate is not met.\n  - **Cause:** TODO" in text
    problems = c.check(lang)
    assert len(problems) == 3 and all("fill" in p for p in problems)


def test_korean_markers_and_the_failure_message():
    assert c.MARKER_KO.search("기준은 등록, 미충족입니다") and c.MARKER_KO.search("판정 불가")
    assert c.MARKER.search("registered, not met") and not c.MARKER.search("the gate was met")


def test_main_reports_and_exits(capsys):
    assert c.main(["--check"]) == 0
    assert capsys.readouterr().out.strip().endswith("register items checked")


@pytest.mark.parametrize("code, lead, first, second", [
    ("en", "The A5 order was", "not", "met at 0.1 mm."), ("en", "The A5 order is registered,", "not", "decidable."),
    ("ko", "A5 차수의 기준은", "**충족하지", "못했습니다**."), ("ko", "A5 차수는", "판정", "불가입니다.")])
@pytest.mark.parametrize("form", ["{} {}\n{}", "- {} {}\n  {}", "One line before.\n{} {}\n{}\nOne line after.", "{}\n{}\n{}"])
def test_words_that_go_over_the_end_of_a_line_are_found(tmp_path, code, lead, first, second, form):
    page = tmp_path / "page.md"
    page.write_text("# Heat\n\n## Checks\n\n" + form.format(lead, first, second) + "\n\nNo mark here.\n", encoding="utf-8")
    (block,) = c.scan_page(page, c.LANGUAGES[code].marker)
    assert f"{lead} {first} {second}" in block.text and block.anchor == "checks"
    assert first in page.read_text(encoding="utf-8").split("\n")[block.marked_line - 1]          # where the words begin


def test_words_of_two_paragraphs_or_of_a_table_s_header_are_not_joined(tmp_path):
    page = tmp_path / "page.md"
    page.write_text("# Heat\n\nThe order was not\n\nmet with care.\n\n- it is not\n- met\n\n| Kernel | Not met (of 10) |\n|---|---|\n| A | 0 |\n",
                    encoding="utf-8")
    assert c.scan_page(page, c.MARKER) == []
