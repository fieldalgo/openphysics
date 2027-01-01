# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for tools/cad_support_page.py on fixture inventories (the real inventory lands with the
acceptance case list)."""

import copy
import importlib.util
import json
import math
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("cad_support_page", ROOT / "tools" / "cad_support_page.py")
page = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(page)

PAGE = """# Support

Text before.

{heading}

{begin}
stale text
{end}

Text after.
"""


def fixture(tmp_path):
    """A small inventory whose sources are files under ``tmp_path``."""
    for name in ("cases.json", "runs.json", "limits.py"):
        (tmp_path / name).write_text("{}\n", encoding="utf-8")
    return {
        "schema": page.SCHEMA,
        "sources": {"cases": {"path": "cases.json", "commit": "77c0695c5",
                              "machine": {"en": "Linux, 4 cores", "ko": "Linux, 4코어"}},
                    "runs": {"path": "runs.json", "commit": "2484fdec9"},
                    "limits": {"path": "limits.py", "commit": "abcdef1"}},
        "cases": [
            {"id": "B1", "study": "steady_heat", "model": "part", "reference": {"kind": "closed_form"},
             "quantity": {"en": "heat rate", "ko": "열 흐름률"}, "unit": "W", "parts": 1, "instances": 1,
             "sizes": [{"h_mm": 1, "tetrahedra": 8000, "error": 1e-3, "bound": 5e-3},
                       {"h_mm": 2, "tetrahedra": 1000, "error": 4e-3, "bound": 1e-2}],
             "source": "cases"},
            {"id": "A3", "study": "steady_heat", "model": "assembly", "reference": {"kind": "scikit_fem"},
             "quantity": {"en": "interface temperature", "ko": "경계면 온도"}, "unit": "K", "parts": 2, "instances": 5,
             "sizes": [{"h_mm": 0.5, "tetrahedra": 120000, "error": 2.5e-4, "bound": 1e-3}], "source": "cases"},
            {"id": "S7", "study": "structural", "model": "part", "reference": {"kind": "tool", "tool": "CalculiX"},
             "quantity": {"en": "tip deflection", "ko": "끝 처짐"}, "unit": "mm", "parts": 1, "instances": 1,
             "sizes": [{"h_mm": 4, "tetrahedra": 900, "error": 0.0, "bound": 1e-9},
                       {"h_mm": 2, "tetrahedra": 7100, "error": 0.0, "bound": 1e-9}],
             "source": "cases"},
            {"id": "SW2.q1", "study": "sweep", "inner_study": "electric", "model": "part",
             "reference": {"kind": "closed_form"}, "quantity": {"en": "resistance ratio", "ko": "저항 비"}, "unit": "",
             "parts": 1, "instances": 1, "sizes": [{"h_mm": 2, "tetrahedra": 3300, "error": 3e-6, "bound": 1e-4}],
             "source": "cases"},
            {"id": "H1", "study": "steady_heat", "model": "part", "reference": {"kind": "closed_form"},
             "quantity": {"en": "heat rate", "ko": "열 흐름률"}, "unit": "W", "parts": 1, "instances": 1,
             "error_printed": False, "sizes": [{"h_mm": 1, "tetrahedra": 5000}, {"h_mm": 2, "tetrahedra": 700}],
             "note": {"en": "its sizes are those of the heat runs it checks", "ko": "그 크기는 확인하는 열 실행의 것"},
             "source": "cases"},
            {"id": "SW9", "study": "sweep", "inner_study": "steady_heat", "model": "assembly",
             "reference": {"kind": "closed_form"}, "quantity": {"en": "heat rate", "ko": "열 흐름률"}, "unit": "W",
             "parts": 2, "instances": 2, "sizes": [{"h_mm": 2, "tetrahedra": 1500, "error": 1e-6, "bound": 1e-3}],
             "source": "cases"},
        ],
        "runs": [
            {"study": "steady_heat", "model": "part", "shape": {"en": "4:2:1 plate", "ko": "4:2:1 판"},
             "platform": "linux", "tetrahedra": 112414, "wall_s": 21.37, "peak_mb": 512.25,
             "estimate_time_s": 20.0, "source": "runs"},
            {"study": "steady_heat", "model": "part", "shape": {"en": "40:1 bar", "ko": "40:1 막대"},
             "platform": "macos", "tetrahedra": 394000, "wall_s": 80.0, "peak_mb": 3562.0,
             "estimate_time_s": 50.0, "source": "runs"},
            {"study": "structural", "model": "part", "shape": {"en": "4:2:1 plate", "ko": "4:2:1 판"},
             "platform": "linux", "tetrahedra": 56089, "wall_s": 9.5, "peak_mb": 1050.6, "source": "runs"},
            {"study": "sweep", "model": "part", "case": "SW2.q1", "platform": "linux", "tetrahedra": 3300,
             "wall_s": 4.25, "peak_mb": 210.0, "source": "runs"},
        ],
        "limits": [{"name": "tetrahedra_other_3d", "value": 600000, "source": "limits"},
                   {"name": "instances", "value": 64, "source": "limits"}],
    }


def pages(tmp_path):
    paths = {}
    for lang in ("en", "ko"):
        path = tmp_path / f"cad_support.{lang}.md"
        path.write_text(PAGE.format(heading=page.HEADINGS[lang], begin=page.BEGIN, end=page.END), encoding="utf-8")
        paths[lang] = path
    return paths


def write(tmp_path, inventory):
    path = tmp_path / "inventory.json"
    path.write_text(json.dumps(inventory), encoding="utf-8")
    return path


def test_every_study_and_model_has_a_row_and_an_empty_one_says_no_registered_case(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    for lang in ("en", "ko"):
        text = page.render(inventory, lang)
        rows = [line for line in text.split(f"### {page.WORDS[lang]['errors']}")[0].splitlines()
                if line.startswith("| ") and not line.startswith(f"| {page.WORDS[lang]['cases_head'][0]} ")]
        assert len(rows) == len(page.STUDIES) * len(page.MODELS)
        empty = [r for r in rows if page.WORDS[lang]["none"] in r]
        assert len(empty) == len(rows) - 5      # steady heat part and assembly, structural part, sweep part and assembly
        for row in empty:
            assert not re.search(r"\d", row.replace(page.WORDS[lang]["none"], "")), row


def test_the_cases_row_lists_ranges_and_references(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    text = page.render(inventory, "en")
    assert "| Steady heat | Part document | B1, H1 | closed form | 1–2 | 700–8,000 | 1 / 1 |" in text
    assert "| Steady heat | Assembly | A3 | scikit-fem | 0.5 | 120,000 | 2 / 5 |" in text
    assert "| Structural | Part document | S7 | CalculiX | 2–4 | 900–7,100 | 1 / 1 |" in text
    assert "| Electric | Assembly | no registered case | — | — | — | — |" in text
    ko = page.render(inventory, "ko")
    assert "| 전기 | 조립체 | 등록된 사례 없음 | — | — | — | — |" in ko
    assert "| 정상 열 | 부품 문서 | B1, H1 | 닫힌 꼴 | 1–2 | 700–8,000 | 1 / 1 |" in ko


def test_errors_run_coarsest_first_with_the_observed_order(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    text = page.render(inventory, "en")
    # 4e-3 at h 2 and 1e-3 at h 1: order ln 4 / ln 2 = 2
    assert ("| B1 | Steady heat | Part document | heat rate | 2: 4.00e-3 / 1.00e-2 W; 1: 1.00e-3 / 5.00e-3 W "
            "| 2.00 | S1 |") in text
    assert "| A3 | Steady heat | Assembly | interface temperature | 0.5: 2.50e-4 / 1.00e-3 K | — | S1 |" in text
    # an exact case has no order
    assert "| S7 | Structural | Part document | tip deflection | 4: 0 / 1.00e-9 mm; 2: 0 / 1.00e-9 mm | — | S1 |" in text
    # a sweep names its inner study; a quantity without unit has none
    assert "| SW2.q1 | Sweep (Electric) | Part document | resistance ratio | 2: 3.00e-6 / 1.00e-4 | — | S1 |" in text
    # a case whose runner does not print its error: no number, no order
    assert "| H1 | Steady heat | Part document | heat rate | 2; 1: passes; error not printed | — | S1 |" in text
    assert "| H1 | 정상 열 | 부품 문서 | 열 흐름률 | 2; 1: 통과; 오차는 출력하지 않음 | — | S1 |" in page.render(inventory, "ko")
    assert "| SW9 | Sweep (Steady heat) | Assembly | heat rate | 2: 1.00e-6 / 1.00e-3 W | — | S1 |" in text
    assert "| SW2.q1 | 스윕 (전기) | 부품 문서 | 저항 비 | 2: 3.00e-6 / 1.00e-4 | — | S1 |" in page.render(inventory, "ko")


def test_observed_order_matches_the_closed_form():
    ordered, found = page.orders([{"h_mm": 0.5, "error": 0.01 * 0.5 ** 1.7}, {"h_mm": 2, "error": 0.01 * 2 ** 1.7},
                                  {"h_mm": 1, "error": 0.01}])
    assert [s["h_mm"] for s in ordered] == [2, 1, 0.5]
    assert found == pytest.approx([1.7, 1.7], abs=1e-12)


def test_the_largest_run_and_the_time_band(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    text = page.render(inventory, "en")
    assert "| Steady heat | Part document | 40:1 bar | 394,000 | 80.0 | 3,562.0 | macOS | S3 |" in text
    assert "| Structural | Part document | 4:2:1 plate | 56,089 | 9.5 | 1,050.6 | Linux | S3 |" in text
    assert "| Sweep | Part document | SW2.q1 | 3,300 | 4.2 | 210.0 | Linux | S3 |" in text
    assert "| Sweep | Part document | SW2 | closed form | 2 | 3,300 | 1 / 1 |" in text
    # 21.37 / 20 and 80 / 50; the structural run gives no estimate
    assert "| Steady heat | 2 | 1.07–1.60 |" in text
    assert "| Structural |" not in text.split("### Time model error")[1].split("### Limits")[0]
    assert "| Tetrahedra per run of another three-dimensional document | 600,000 | S2 |" in text
    assert text.index("Instances per assembly") < text.index("Tetrahedra per run of another three-dimensional document")
    assert "| 다른 입체 문서의 실행당 사면체 | 600,000 | S2 |" in page.render(inventory, "ko")
    assert "- Shapes measured: 40:1 bar, 4:2:1 plate" in text
    assert "- Platforms measured: Linux, macOS" in text
    assert "| S1 | `cases.json` | `77c0695c5` | Linux, 4 cores |" in text
    assert "| S2 | `limits.py` | `abcdef1` | — |" in text
    assert "| S1 | `cases.json` | `77c0695c5` | Linux, 4코어 |" in page.render(inventory, "ko")


def test_every_number_in_the_tables_comes_from_the_inventory_or_is_derived_from_it(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    allowed = set()
    for case in inventory["cases"]:
        allowed |= {page.plain(case["parts"]), page.plain(case["instances"])}
        for size in case["sizes"]:
            allowed |= {page.plain(size["h_mm"]), page.whole(size["tetrahedra"])}
            if "error" in size:
                allowed |= {page.error_text(size["error"]), page.error_text(size["bound"])}
        if case.get("error_printed", True):
            allowed |= {f"{p:.2f}" for p in page.orders(case["sizes"])[1] if p is not None}
    ratios = {}
    for run in inventory["runs"]:
        allowed |= {page.whole(run["tetrahedra"]), page.one_place(run["wall_s"]), page.one_place(run["peak_mb"])}
        if "estimate_time_s" in run:
            ratios.setdefault(run["study"], []).append(run["wall_s"] / run["estimate_time_s"])
    for values in ratios.values():
        allowed |= {f"{x:.2f}" for x in values} | {page.whole(len(values))}
    allowed |= {page.whole(l["value"]) for l in inventory["limits"]}
    for lang in ("en", "ko"):
        text = page.render(inventory, lang)
        checked = 0
        for line in text.splitlines():
            if not line.startswith("| ") or line.startswith("|---"):
                continue
            line = re.sub(r"`[^`]*`", "", line)                          # source files and commits, verbatim
            line = re.sub(r"\b(S\d+|B1|A3|S7|H1|SW9|SW2\.q1|SW2)(?![\w.])", "", line)  # source labels and case ids
            line = re.sub(r"\d+ cores|\d+코어", "", line)                  # machine words, recorded text
            line = re.sub(r"4:2:1 (plate|판)|40:1 (bar|막대)", "", line)      # shape names, recorded words
            for token in re.findall(r"\d[\d,.]*(?:e-?\d+)?", line):
                assert token in allowed, (lang, line, token)
                checked += 1
        assert checked > 30


def test_render_is_deterministic_and_ignores_entry_order(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    shuffled = copy.deepcopy(inventory)
    shuffled["cases"].reverse()
    shuffled["limits"].reverse()
    shuffled["sources"] = dict(reversed(list(shuffled["sources"].items())))
    for lang in ("en", "ko"):
        assert page.render(inventory, lang) == page.render(inventory, lang) == page.render(shuffled, lang)


def test_build_replaces_only_the_section_and_check_fails_on_a_stale_page(tmp_path, monkeypatch, capsys):
    inventory_path = write(tmp_path, fixture(tmp_path))
    paths = pages(tmp_path)
    monkeypatch.setattr(page, "ROOT", tmp_path)
    monkeypatch.setattr(page, "PAGES", paths)
    monkeypatch.setattr(page, "INVENTORY", inventory_path)
    assert page.main(["--check"]) == 1
    assert "out of date" in capsys.readouterr().err
    assert page.main([]) == 0
    for lang, path in paths.items():
        text = path.read_text(encoding="utf-8")
        assert text.startswith("# Support\n\nText before.\n\n")
        assert text.endswith(f"{page.END}\n\nText after.\n")
        assert "stale text" not in text
        assert page.render(page.load(inventory_path), lang) in text
    assert page.main(["--check"]) == 0
    first = {lang: path.read_bytes() for lang, path in paths.items()}
    assert page.main([]) == 0
    assert {lang: path.read_bytes() for lang, path in paths.items()} == first
    paths["ko"].write_text(paths["ko"].read_text(encoding="utf-8").replace("40:1 막대", "40:1 봉"), encoding="utf-8")
    assert page.main(["--check"]) == 1


def test_a_page_without_the_markers_is_an_error(tmp_path, monkeypatch, capsys):
    inventory_path = write(tmp_path, fixture(tmp_path))
    paths = pages(tmp_path)
    paths["en"].write_text("# Support\n", encoding="utf-8")
    monkeypatch.setattr(page, "ROOT", tmp_path)
    monkeypatch.setattr(page, "PAGES", paths)
    assert page.main(["--check", "--inventory", str(inventory_path)]) == 2
    assert "needs exactly one line" in capsys.readouterr().err


def test_an_empty_inventory_gives_no_registered_case_everywhere(tmp_path):
    inventory = page.check_inventory({"schema": page.SCHEMA, "sources": {}, "cases": [], "runs": [], "limits": []},
                                     tmp_path)
    for lang in ("en", "ko"):
        text = page.render(inventory, lang)
        rows = [line for line in text.splitlines() if line.startswith("| ") and page.WORDS[lang]["none"] in line]
        assert len(rows) == len(page.STUDIES) * len(page.MODELS)
        assert page.WORDS[lang]["none"] in text.split(f"### {page.WORDS[lang]['errors']}")[1].splitlines()
        assert page.WORDS[lang]["no_run"] in text and page.WORDS[lang]["no_band"] in text


def broken(tmp_path, change):
    inventory = fixture(tmp_path)
    change(inventory)
    return inventory


@pytest.mark.parametrize("change, message", [
    (lambda i: i.update(schema="cad-support-inventory-0"), "schema"),
    (lambda i: i["sources"]["cases"].update(path="missing.json"), "is not a file"),
    (lambda i: i["sources"]["cases"].update(path="../cases.json"), "repository-relative"),
    (lambda i: i["sources"]["cases"].update(commit="77C0695C5"), "hex"),
    (lambda i: i["sources"].update(extra={"path": "cases.json", "commit": "1234567"}), "not used"),
    (lambda i: i["cases"][0].update(source="nowhere"), "is not in sources"),
    (lambda i: i["cases"][1].update(id="B1"), "repeated"),
    (lambda i: i["cases"][0].update(study="thermal"), "is not one of"),
    (lambda i: i["cases"][0].update(instances=2), "1 part and 1 instance"),
    (lambda i: i["cases"][0].update(quantity={"en": "heat rate"}), "\"en\" and \"ko\""),
    (lambda i: i["cases"][0]["reference"].update(tool="Elmer"), "exactly when kind is tool"),
    (lambda i: i["cases"][2]["reference"].pop("tool"), "exactly when kind is tool"),
    (lambda i: i["cases"][0].update(sizes=[]), "at least one size"),
    (lambda i: i["cases"][0]["sizes"][0].update(error=float("nan")), "finite"),
    (lambda i: i["cases"][0]["sizes"][0].update(error=-1e-3), "negative"),
    (lambda i: i["cases"][0]["sizes"][0].update(tetrahedra=8000.5), "whole number"),
    (lambda i: i["cases"][0]["sizes"][0].update(h_mm=2), "h_mm repeated"),
    (lambda i: i["cases"][0].update(order=2.0), "unknown order"),
    (lambda i: i["runs"][0].update(wall_s=True), "finite"),
    (lambda i: i["cases"][0]["sizes"][0].pop("bound"), "missing bound"),
    (lambda i: i["cases"][0]["sizes"][0].update(bound=0), "not positive"),
    (lambda i: i["cases"][0].update(unit=" W"), "unit symbol"),
    (lambda i: i["cases"][0].update(inner_study="electric"), "exactly when study is sweep"),
    (lambda i: i["cases"][3].pop("inner_study"), "exactly when study is sweep"),
    (lambda i: i["cases"][3].update(inner_study="sweep"), "is not one of"),
    (lambda i: i["runs"][3].update(case="Z9"), "is not a case"),
    (lambda i: i["cases"][4].update(error_printed=True), "only as false"),
    (lambda i: i["cases"][4].update(error_printed="no"), "true or false"),
    (lambda i: i["cases"][4]["sizes"][0].update(error=0.0, bound=1.0), "unknown bound, error"),
    (lambda i: i["cases"][0]["sizes"][0].pop("error"), "missing error"),
    (lambda i: i["sources"]["cases"].update(machine="Linux"), "\"en\" and \"ko\""),
    (lambda i: i["cases"][4].update(note={"en": "x"}), "\"en\" and \"ko\""),
    (lambda i: i["runs"][3].update(shape={"en": "bar", "ko": "막대"}), "either a"),
    (lambda i: i["runs"][0].pop("shape"), "either a"),
    (lambda i: i["runs"][0].update(platform="bsd"), "is not one of"),
    (lambda i: i["runs"][0].pop("source"), "missing source"),
    (lambda i: i["limits"].append({"name": "tetrahedra_other_3d", "value": 1, "source": "limits"}), "repeated"),
    (lambda i: i["limits"].append({"name": "tetrahedra", "value": 1, "source": "limits"}), "is not one of"),
])
def test_the_inventory_rules(tmp_path, change, message):
    with pytest.raises(page.InventoryError, match=re.escape(message)):
        page.check_inventory(broken(tmp_path, change), tmp_path)


def test_the_page_says_under_which_study_a_case_of_several_studies_is_listed(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    en, ko = page.render(inventory, "en"), page.render(inventory, "ko")
    assert ("listed once: a case with a sweep under Sweep, with its swept study as the inner study; every other "
            "case under the most coupled study it records") in en
    assert "under-report the studies a case records, never over-report them" in en
    assert "스윕이 있는 사례는 스윕 아래에" in ko and "더 적지는 않습니다" in ko
    assert en.index(page.WORDS["en"]["cases_intro"]) < en.index("| Study | Model | Registered cases |")


def test_a_case_note_is_listed_after_the_error_table(tmp_path):
    inventory = page.check_inventory(fixture(tmp_path), tmp_path)
    en, ko = page.render(inventory, "en"), page.render(inventory, "ko")
    assert "Notes on cases:\n\n- H1: its sizes are those of the heat runs it checks\n" in en
    assert "- H1: 그 크기는 확인하는 열 실행의 것\n" in ko
    assert en.index("Notes on cases:") < en.index("### Largest run measured")
    plain = copy.deepcopy(inventory)
    del plain["cases"][4]["note"]
    assert "Notes on cases:" not in page.render(plain, "en")


def test_registered_cases_are_named_once_in_natural_order():
    assert sorted(["AS30", "AS4", "AS4R", "AS10"], key=page.natural) == ["AS4", "AS4R", "AS10", "AS30"]
    assert page.registered_case("EL1.loads_n") == "EL1" and page.registered_case("B1") == "B1"


def test_numbers_as_text():
    assert page.error_text(1.234e-5) == "1.23e-5"
    assert page.error_text(0.5) == "5.00e-1"
    assert page.error_text(0) == "0"
    assert page.plain(0.31) == "0.31" and page.plain(2.0) == "2" and page.plain(600000) == "600,000"
    assert page.one_place(1840.25) == "1,840.2" or page.one_place(1840.25) == "1,840.3"
    assert math.isclose(float(page.span([1.07, 1.6], lambda x: f"{x:.2f}").split("–")[1]), 1.6)
