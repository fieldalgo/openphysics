# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Build simcase's evidence data from the documentation, and check that the two agree.

    python tools/result_evidence.py --write     # after editing one of the pages below, or the register
    python tools/result_evidence.py --check     # exit 1 and list every disagreement

The files of ``packages/simcase/src/simcase/evidence_data`` are what ``simcase evidence`` shows about a document type: the
validation tables of its page, row by row as written, and the items of the register of criteria not met
(docs/validation/registered-not-met.md) that belong to the page and to the engine pages behind it, in English and Korean.
Each page has a file of its own, and ``index.json`` has the rest and the names of the files.
The pages are the source. The files are never edited by hand, and after a merge conflict they are written again, not resolved.

Every table of a page is sorted by its header. One that starts with Check, Gate or Case and has a column of CRITERIA is a
validation table; any other header must be in OTHER_TABLES, so that a new table cannot be left out silently. In the same
way every galerkin page that a type's page links to is one of its engine pages or in OTHER_LINKS with the reason, and every
table of the multiphysics page is under a heading of CHAINS or OTHER_SECTIONS. An unmet criterion there goes with the
connection of its section; one in any other section is kept for all of them, marked as of unknown connection. The numbers of a row must be the
same in both languages; NUMBER_WORDS lists the cells where one language writes a number as a word. Standard library only.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_registered_not_met as register  # noqa: E402
from check_markdown_links import FENCE, HEADING, slug  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "packages/simcase/src/simcase/evidence_data"
INDEX = "index.json"
COMMAND = "python tools/result_evidence.py --write"
PREFIX = {"en": "docs/", "ko": "docs/locales/ko/pages/"}

S, G = "packages/simcase/", "packages/galerkin/"
#: document type -> its page and the pages of the engine that solves it
TYPES = {
    "electric.steady3d": (S + "electric_steady3d.md", [G + "electric_steady3d.md"]),
    "thermal.steady3d": (S + "thermal_steady3d.md", [G + "thermal3d.md"]),
    "joule.steady3d": (S + "joule_steady3d.md", [G + "electric_steady3d.md", G + "steady_joule_heat3d.md", G + "thermal3d.md"]),
    "mechanics.thermoelastic3d": (S + "mechanics_thermoelastic3d.md", [
        G + "thermal3d.md", G + "thermoelasticity3d.md", G + "elasticity3d.md", G + "anisotropic_elasticity3d.md",
        G + "stress_recovery.md", G + "hexahedra.md"]),
    "mechanics.elasticity3d": (S + "mechanics_elasticity3d.md", [
        G + "elasticity3d.md", G + "anisotropic_elasticity3d.md", G + "stress_recovery.md", G + "hexahedra.md"]),
}
#: the page of the multiphysics documents, whose sections are about different connections
MULTIPHYSICS = S + "multiphysics_document.md"
#: the connections with validation tables on that page: key -> (the English heading of their section, whose subsections belong
#: to it, and the pairs of types, from and to, that it checks). A heading that is not on the page yet does no harm: a table
#: under a heading that is on neither list stops the tool
CHAINS = {
    "electric-heat-stress": ("The same chain on a 3D component", [
        ("electric.steady3d", "thermal.steady3d"), ("thermal.steady3d", "mechanics.thermoelastic3d")]),
    "temperature-feedback": ("A conductivity that follows the temperature", [("thermal.steady3d", "electric.steady3d")]),
    "cooled-part": ("A part that a fluid cools", [("thermal.conjugate3d", "mechanics.thermoelastic3d")]),
    "cooled-current": ("A part that a current heats and a fluid cools", [("electric.steady3d", "thermal.conjugate3d")]),
    "cooled-feedback": ("A cooled conductor whose conductivity follows the temperature", [("thermal.conjugate3d", "electric.steady3d")]),
    "switched-current": ("A current switched on and off", [
        ("electric.steady3d", "thermal.transient3d"), ("thermal.transient3d", "mechanics.thermoelastic3d"),
        ("thermal.transient3d", "electric.steady3d")]),
}
#: headings of that page whose tables and unmet criteria are about none of these connections, with what they are about
OTHER_SECTIONS = {
    "Validation": "heat into the optical modes on 2D regions, which has no evidence data yet",
    "DC conduction → Joule heating → thermal expansion": "the same connections on 2D regions, which have no evidence data yet",
    "A cooled part in 2D": "the cooled part on 2D regions, whose types have no evidence data yet",
    "Heat → n(T) → optical modes": "the optical modes on 2D regions, which have no evidence data yet",
    "Sweeps: one value, several points": "how the points of a sweep are run and saved, not what a point's physics gives",
}
#: an engine page about one element shape only
SHAPE = {G + "hexahedra.md": "hexahedra"}
#: galerkin pages that a type's page links to without being solved by them
OTHER_LINKS = {
    ("thermal.steady3d", G + "elasticity3d.md"): "the rounding of another solve, for comparison",
    ("thermal.steady3d", G + "coupling.md"): "the transfer between the members of a chain",
    ("joule.steady3d", G + "electrothermomechanical_3d.md"): "the source of the powered bar's reference",
    ("mechanics.thermoelastic3d", G + "electrothermomechanical_3d.md"): "the source of the powered bar's reference",
    ("mechanics.elasticity3d", G + "structural_harmonic3d.md"): "another type",
    ("mechanics.elasticity3d", G + "slender_solid3d.md"): "another solver, for bodies this one refuses",
    ("mechanics.elasticity3d", G + "large_deflection.md"): "another theory",
}
FIRST = ("Check", "Gate", "Case")
CRITERIA = ("Threshold", "Gate", "Criterion", "Registered", "Gated (1e-9 unless stated)", "Independent reference", "Result")
#: headers of the tables that record no check against a criterion, as their cells joined with " | "
OTHER_TABLES = frozenset({
    "Key | Meaning", "Key | Unit | Meaning", "Summary key | Meaning", "Array | Shape | Unit | Location",
    "Case | Code, path", "Case | Code, path | Words", "Problem | Code and path", "From | To | Field",
    "Component | Route | Exterior tags", "Types | Reported when", "Model | Use",
    # costs and sizes
    'Nodes | Iterations, `"diagonal"` / `"amg"` | Time | Peak memory',
    'Unknowns | Iterations, `"diagonal"` / `"amg"` | Time | Peak memory',
    'Nodes | Factorized | `"diagonal"` | `"amg"`', "Vias | 1 | 4 | 16 | 64",
    "Model, `element_size` | Tetrahedra | Hexahedra, order 1 | Hexahedra, order 2",
    "Mesh | Structure | Unknowns | Whole run | Of it the structure | Peak memory | Deflection, of 27-node hexahedra",
    "route | size | tetrahedra | nodes | unknowns 3N | heat s | elastic s | factor s | SuperLU nnz | peak MiB | ",
    "route | size | tetrahedra | unknowns 3N | elastic s | run s | peak MiB | ",
    "route | size | tetrahedra | unknowns 3N | iterations / cap | factorizations | run s | peak MiB | ",
    # measured errors without a criterion of their own; the checks they belong to are rows of other tables
    "Case | Mesh | Total | Now | First name: read first | Read second",
    "Case | h (m), tetrahedra | Support, component | Reference | Now | Before v3: key first | Key second",
    "h (m) | 0.25 | 0.125 | 0.0625 | 0.05 | 0.04 | 0.035",
    "σ₁/σ₂ | 0.5 mm | 0.25 mm | 0.125 mm | 0.0625 mm | Warned",
    "σ₁/σ₂ (2D) | 0.5 mm | 0.25 mm | 0.125 mm | 0.0625 mm | Warned",
    "h | Tetrahedra | e(q1) | e(q2) | e(q3) | e(q4)",
    "h_ox | Tetrahedra (estimate then; now) | Run | e(q1) | e(q2) | e(q3) | e(q4)",
    "n (near) | Tetrahedra (estimate) | Mesh + solve | e(q1) | e(q2) | e(q3) | e(q4)",
    "Element size | Tetrahedra | Curvature error", "Element size | Tetrahedra | Tip deflection | Error",
    "Scale | 40 × 0.2 × 0.1 mm at 0.2, 0.1, 0.05 mm | 360 × 0.2 × 0.01 mm at 0.2 mm",
    "Elements across | Tip deflection, cantilevers 2 to 5 thicknesses long | First frequency, width = thickness | "
    "First frequency, width = length",
    "Cells across, `element_order` | Largest cell mean, von Mises | Corner σ_xx at the clamp | Corner σ_xx halfway",
})
#: (page, the first 24 characters of a row's first cell, a heading or a passage in English, column) -> why its numbers differ between the languages
NUMBER_WORDS = {
    (S + "thermal_steady3d.md", "C4", "Case"): "2.6 million and 260만",
    (S + "thermal_steady3d.md", "a 1 mm cube of k = (4, 1", "Case"): "an eighth and 1/8",
    (S + "mechanics_thermoelastic3d.md", "TQ7: element_order 0, 3,", "Check"): "ten-node and 10절점",
    (S + "mechanics_thermoelastic3d.md", "curvatures of a [0/90] l", "Case"): "2 × 1 mm and 1 mm 두 층",
    (S + "mechanics_thermoelastic3d.md", "scikit-fem weak form on ", "Case"): "linear and ten-node, 1차와 10절점",
    (S + "mechanics_elasticity3d.md", "Accepted answers of the ", "Check"): "ten-node and 10절점",
    (S + "mechanics_elasticity3d.md", "Large documents (215,475", "Result"): "three documents and 문서 3개",
    (S + "mechanics_elasticity3d.md", "D7 curvature of a three-", "Check"): "three-layer and 3층",
    (S + "multiphysics_document.md", "TF13 two materials in se", "Check"): "one-dimensional and 1차원",
    (S + "multiphysics_document.md", "Check: TF13 two material", "not met"): "one-dimensional and 1차원",
    (S + "mechanics_thermoelastic3d.md", "Ten-node tetrahedra (ele", "heading"): "ten-node and 10절점",
    (S + "multiphysics_document.md", "The structure on ten-nod", "heading"): "ten-node and 10절점",
    (S + "multiphysics_document.md", "T3 a linear temperature", "Case"): "quadratic displacements and 2차 변위",
    (S + "multiphysics_document.md", "T12 damaged on purpose", "Case"): "ten-node and 10절점",
    (S + "thermal_steady3d.md", "Check: C4; Case: source ", "not met"): "2.6 million and 260만",
    (S + "thermal_steady3d.md", "- **Convection with a vo", "not met"): "quadratic field and 2차 장",
    (G + "elasticity3d.md", "The iterations drop by 1", "not met"): "one and four threads, at most one",
    (G + "elasticity3d.md", "Linear tetrahedra were n", "not met"): "second-order and 2차",
}
#: (page, language) -> the start of a passage that only says again that criteria of another page were missed. One
#: language's register lists it. It is shown as the remark it is and not counted
REMARKS = {(G + "steady_joule_heat3d.md", "en"): "Newton does not change the discretization",
           (G + "steady_joule_heat3d.md", "ko"): "Newton은 이산화를 바꾸지 않습니다"}
#: a row that the page calls failed without the words of the register of criteria not met
FAILED = {"en": re.compile(r"\*\*failed\*\*"), "ko": re.compile(r"\*\*실패\*\*")}
NUMBER = re.compile(r"\d+(?:[.,]\d+)*(?:e[-+]?\d+)?")
GALERKIN_LINK = re.compile(r"\]\(\.\./galerkin/([a-z0-9_]+\.md)")


def connection_of(heads: list, index: int | None):
    """The key of CHAINS, ``"other"`` or None (unknown) for a place under the English heading ``index`` of the multiphysics
    page: the first of it and the headings around it that is on a list."""
    level = 7
    while index is not None and index >= 0:
        if heads[index][0] < level:
            level, text = heads[index][:2]
            for key, (heading, _pairs) in CHAINS.items():
                if heading == text:
                    return key
            if text in OTHER_SECTIONS:
                return "other"
        index -= 1
    return None


class Problem(Exception):
    """A page that the rules above cannot sort."""


def page_path(name: str, language: str, root: Path) -> Path:
    return root / PREFIX[language] / name


def rebase(text: str, page: Path, root: Path) -> str:
    """``text`` with its relative links written from the top of the repository."""
    return register.rebase(text, page, root / "x.md")


def read_page(path: Path):
    """(headings, tables) of a page: a heading is (level, text, anchor); a table is (index of its heading, header, rows,
    line), its cells as written."""
    lines = path.read_text(encoding="utf-8").splitlines()
    headings, tables, counts, fence, i = [], [], Counter(), None, 0
    while i < len(lines):
        mark = FENCE.match(lines[i])
        if mark:
            fence = mark.group(1) if fence is None else None if fence == mark.group(1) else fence
        elif fence is None:
            heading = HEADING.match(lines[i])
            if heading:
                base = slug(heading.group(2))
                headings.append((len(heading.group(1)), heading.group(2), f"{base}-{counts[base]}" if counts[base] else base))
                counts[base] += 1
            elif lines[i].lstrip().startswith("|") and i + 1 < len(lines) and register._is_separator(lines[i + 1]):
                start = i
                while i < len(lines) and lines[i].lstrip().startswith("|"):
                    i += 1
                rows = [register._cells(line) for line in lines[start + 2:i]]
                tables.append((len(headings) - 1, register._cells(lines[start]), rows, start + 1))
                continue
        i += 1
    return headings, tables


def is_validation(header: list[str], where: str) -> bool:
    if header[0] in FIRST and any(cell in CRITERIA for cell in header[1:]):
        return True
    if " | ".join(header) not in OTHER_TABLES:
        raise Problem(f"{where}: a table with the header {' | '.join(header)!r} is neither a validation table (first cell "
                      f"{', '.join(FIRST)}; one of {', '.join(CRITERIA)} after it) nor listed in OTHER_TABLES of "
                      f"tools/result_evidence.py. Give it such a header or list it there, then run {COMMAND}")
    return False


def validation_tables(name: str, root: Path, used: set) -> dict:
    """{language: {title, limits, tables}} of one page; the English header decides, and the Korean page must have the same
    headings, tables and rows in the same places."""
    pages = {language: read_page(page_path(name, language, root)) for language in PREFIX}
    (heads, tables), (ko_heads, ko_tables) = pages["en"], pages["ko"]
    if [h[0] for h in heads] != [h[0] for h in ko_heads] or [(t[0], len(t[1]), len(t[2])) for t in tables] != \
            [(t[0], len(t[1]), len(t[2])) for t in ko_tables]:
        raise Problem(f"{PREFIX['en']}{name} and {PREFIX['ko']}{name}: the headings, tables or numbers of rows differ. Bring "
                      f"the two pages together, then run {COMMAND}")
    limits = [i for i, h in enumerate(heads) if h[0] == 2 and h[1] in ("Limits", "Limitations", "Not in this release")]
    if len(limits) != 1:
        raise Problem(f"{PREFIX['en']}{name}: no single section Limits, Limitations or Not in this release")
    validation = [i for i, h in enumerate(heads) if h[:2] == (2, "Validation")]
    if len(validation) != 1:
        raise Problem(f"{PREFIX['en']}{name}: no single section Validation")
    out = {}
    marker = {"en": register.MARKER, "ko": register.MARKER_KO}
    for language, (own_heads, own_tables) in pages.items():
        path, kept = page_path(name, language, root), []
        for k, (section, header, rows, _line) in enumerate(own_tables):
            if not is_validation(tables[k][1], f"{PREFIX['en']}{name}:{tables[k][3]}"):
                continue
            chain = connection_of(heads, section) if name == MULTIPHYSICS else None
            if name == MULTIPHYSICS and chain is None:
                raise Problem(f"{PREFIX['en']}{name}:{tables[k][3]}: a validation table under {heads[section][1]!r}, which is "
                              "neither in CHAINS (with the types it connects) nor in OTHER_SECTIONS (with what it is about) of "
                              f"tools/result_evidence.py. Add it to one of them, then run {COMMAND}")
            if chain == "other":
                continue
            shown = []
            for row in rows:
                cells = [rebase(cell, path, root) for cell in row]
                text = " ".join(cells)
                outcome = "not met" if marker[language].search(text) else "failed" if FAILED[language].search(text) else ""
                shown.append([outcome, *cells])
            kept.append({"section": own_heads[section][1], "anchor": own_heads[section][2], "columns": header,
                         **({"chain": chain} if chain else {}), "rows": shown})
        out[language] = {"validation": own_heads[validation[0]][2], "limits": own_heads[limits[0]][2], "tables": kept}
    for table, ko_table in zip(out["en"]["tables"], out["ko"]["tables"]):
        same_numbers(name, table["section"], "heading", table["section"], ko_table["section"], used)
        for row, ko_row in zip(table["rows"], ko_table["rows"]):
            if row[0] != ko_row[0]:
                raise Problem(f"{name}: {row[1]!r} is recorded as {row[0] or 'neither not met nor failed'} in English and "
                              f"{ko_row[0] or 'neither'} in Korean")
            for column, cell, ko_cell in zip(table["columns"], row[1:], ko_row[1:]):
                same_numbers(name, row[1], column, cell, ko_cell, used)
    return out


def page_anchor(heading: str, language: str, root: Path) -> str:
    """The anchor of an English heading of the multiphysics page, in either language."""
    index = [h[1] for h in read_page(page_path(MULTIPHYSICS, "en", root))[0]].index(heading)
    return read_page(page_path(MULTIPHYSICS, language, root))[0][index][2]


def languages(root: Path) -> dict:
    return {"en": register.Language("en", root / "docs", root / "docs/validation/registered-not-met.md",
                                    *_rest(register.EN)),
            "ko": register.Language("ko", root / PREFIX["ko"].rstrip("/"), root / PREFIX["ko"] / "validation/registered-not-met.md",
                                    *_rest(register.KO))}


def _rest(one):
    return [getattr(one, f) for f in ("marker", "item", "cause", "action", "impact", "convention_title", "convention_line",
                                      "reason", "undocumented", "not_established")]


def register_items(language: register.Language, entries: list, name: str, root: Path, heads: list) -> list[dict]:
    """The passages of a page that record a criterion as not met or not decidable, in the page's order, with what the
    register says of each. One that the register does not list, a passage of REMARKS, is taken from the page with
    ``in_register`` false."""
    path, found = page_path(name, language.code, root).resolve(), []
    listed = {}
    for entry in entries:
        if entry.page == path:
            listed.setdefault(entry.text, []).append(entry)
    remark = REMARKS.get((name, language.code))
    for block in register.scan_page(path, re.compile("")):
        text = register.rebase(block.text, path, language.register)
        entry = listed[text].pop(0) if listed.get(text) else None
        if entry is not None and entry.kind == "convention":
            continue
        if entry is None and not language.marker.search(block.text) and not (remark and block.text.startswith(remark)):
            continue
        item = {"section": block.heading, "anchor": block.anchor, "in_register": entry is not None,
                "remark": bool(remark and block.text.startswith(remark)),
                "text": rebase(block.text, path, root)}
        if entry is not None:
            item |= {key: rebase(entry.fields.get(field, ""), language.register, root) for key, field in
                     (("cause", language.cause), ("next_action", language.action), ("impact", language.impact))}
        if name == MULTIPHYSICS:                                   # by the place of its heading, which both languages share
            anchors = [h[2] for h in read_page(path)[0]]
            item["chain"] = connection_of(heads, anchors.index(block.anchor) if block.anchor in anchors else None)
        found.append(item)
    return found


def same_numbers(name: str, first: str, column: str, text: str, ko_text: str, used: set) -> None:
    """Refuse a passage whose numbers differ between the languages, unless NUMBER_WORDS says why."""
    numbers = [sorted(NUMBER.findall(re.sub(r"\]\([^)]*\)", "]", t))) for t in (text, ko_text)]
    key = (name, first[:24], column)
    if numbers[0] == numbers[1]:
        return
    if key not in NUMBER_WORDS:
        raise Problem(f"{name}: the numbers of {first[:60]!r} ({column}) differ: English {text!r}, Korean {ko_text!r}. Correct "
                      f"the page, or list {key!r} in NUMBER_WORDS when one language writes a number as a word; then run {COMMAND}")
    used.add(key)


def check_links(root: Path) -> None:
    for name, (page, engine) in TYPES.items():
        linked = {G + m for m in GALERKIN_LINK.findall(page_path(page, "en", root).read_text(encoding="utf-8"))}
        loose = sorted(p for p in linked if p not in engine and (name, p) not in OTHER_LINKS)
        if loose:
            raise Problem(f"{PREFIX['en']}{page} links to {', '.join(loose)}: add each to the engine pages of {name} in TYPES, "
                          "or to OTHER_LINKS with the reason, in tools/result_evidence.py")


def build(root: Path = ROOT) -> dict:
    """The data, from the pages under ``root``."""
    check_links(root)
    used, pages = set(), {}
    for name in [*(page for page, _ in TYPES.values()), MULTIPHYSICS]:
        pages[name] = validation_tables(name, root, used)
    for name in dict.fromkeys(p for _, more in TYPES.values() for p in more):
        pages[name] = {language: {} for language in PREFIX}
    read = {}
    for language, one in languages(root).items():
        entries, problems = register.parse_register(one)
        if problems:
            raise Problem("; ".join(problems))
        read[language] = (one, entries)
    for name, page in pages.items():
        heads = read_page(page_path(name, "en", root))[0]
        for language, (one, entries) in read.items():
            page[language]["not_met"] = register_items(one, entries, name, root, heads)
        items, ko_items = page["en"]["not_met"], page["ko"]["not_met"]
        if len(items) != len(ko_items):
            raise Problem(f"{name}: {len(items)} passages record a criterion as not met or not decidable in English and "
                          f"{len(ko_items)} in Korean. Bring the two pages together, then run {COMMAND}")
        for item, ko_item in zip(items, ko_items):
            same_numbers(name, item["text"], "not met", item["text"], ko_item["text"], used)
    unused = sorted(set(NUMBER_WORDS) - used)
    if unused:
        raise Problem(f"NUMBER_WORDS of tools/result_evidence.py lists passages whose numbers agree: {unused}. Remove them")
    return {"prefix": PREFIX, "types": {t: {"page": p, "engine": e} for t, (p, e) in TYPES.items()},
            "multiphysics": MULTIPHYSICS,
            "chains": {key: {"pairs": [list(p) for p in pairs], "anchor": {
                language: page_anchor(heading, language, root) for language in PREFIX}}
                for key, (heading, pairs) in CHAINS.items() if any(t["chain"] == key for t in pages[MULTIPHYSICS]["en"]["tables"])},
            "shape": SHAPE, "pages": pages}


#: what an unmet criterion says in most items, per language: the files leave it out and ``simcase.result_evidence``
#: puts it back when it reads them, so that a reader sees every field (a test compares the two)
USUAL = {"en": "not documented", "ko": "문서에 없음"}


def file_of(page: str) -> str:
    """The name of a page's file: ``packages/galerkin/thermal3d.md`` is in ``galerkin-thermal3d.json``."""
    return page.removeprefix("packages/").removesuffix(".md").replace("/", "-") + ".json"


def stored(data: dict) -> dict[str, str]:
    """``{file name: its text}``: ``data`` without the fields of an unmet criterion that have their usual value."""
    def short(item: dict, language: str) -> dict:
        usual = {"in_register": True, "remark": False}
        if item["in_register"]:                                  # an item that no register lists has none of the three
            usual |= dict.fromkeys(("cause", "next_action", "impact"), USUAL[language])
        return {key: value for key, value in item.items() if key not in usual or value != usual[key]}
    pages = {name: {language: {**one, "not_met": [short(item, language) for item in one["not_met"]]}
                    for language, one in page.items()} for name, page in data["pages"].items()}
    return {INDEX: dumps({**data, "pages": {name: file_of(name) for name in pages}}) + "\n",
            **{file_of(name): dumps(page) + "\n" for name, page in pages.items()}}


def write(data: dict, folder: Path) -> None:
    """Write the files of ``data`` into ``folder``, and remove the file of a page that is no longer read."""
    folder.mkdir(exist_ok=True)
    files = stored(data)
    for path in folder.glob("*.json"):
        if path.name not in files:
            path.unlink()
    for name, text in files.items():
        (folder / name).write_text(text, encoding="utf-8", newline="\n")


def dumps(value) -> str:
    """JSON with one row, or one field of an item, on each line, so that a change of the pages is a small diff. Without
    indentation or spaces between values, which were 11 kB of the package."""
    flat = json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    if not isinstance(value, (dict, list)) or not value or not any(isinstance(v, (dict, list)) for v in (
            value.values() if isinstance(value, dict) else value)):
        return flat
    if isinstance(value, dict):
        return "{\n" + ",\n".join(f"{json.dumps(k, ensure_ascii=False)}:{dumps(v)}" for k, v in value.items()) + "\n}"
    return "[\n" + ",\n".join(map(dumps, value)) + "\n]"


def differences(old, new, where="") -> list[str]:
    """Where the stored data and the pages differ, in words."""
    if isinstance(old, dict) and isinstance(new, dict):
        return [d for key in dict.fromkeys([*new, *old]) for d in (
            differences(old[key], new[key], f"{where}/{key}" if where else key) if key in old and key in new
            else [f"{where}/{key}: only in the {'file' if key in old else 'documentation'}"])]
    if isinstance(old, list) and isinstance(new, list) and len(old) != len(new):
        gone, come = [v for v in old if v not in new], [v for v in new if v not in old]
        return [f"{where}: {len(new)} in the documentation, {len(old)} in the file"
                + "".join(f"; only in the {side}: {json.dumps(v, ensure_ascii=False)[:160]}"
                          for side, some in (("documentation", come), ("file", gone)) for v in some[:2])]
    if isinstance(old, list) and isinstance(new, list):
        return [d for i, (a, b) in enumerate(zip(old, new)) for d in differences(a, b, f"{where}[{i}]")]
    return [] if old == new else [f"{where}: the documentation has {str(new)[:200]!r}, the file {str(old)[:200]!r}"]


def check(root: Path = ROOT, data: Path = DATA) -> list[str]:
    again = f"Run {COMMAND} and commit the files of {data.name}; do not edit them by hand."
    try:
        new = stored(build(root))
    except Problem as exc:
        return [str(exc), f"Then: {again}"]
    found = [f"{data.name}/{path.name}: no page has this file" + ("" if path.suffix == ".json" else "; delete it yourself, the "
             "tool removes only its own .json files") for path in sorted(data.glob("*")) if path.name not in new]
    pages = {file_of(page): page for page in json.loads(new[INDEX])["pages"]}
    for name, text in new.items():
        try:
            here = (data / name).read_bytes().decode("utf-8")
            old = json.loads(here)
        except (OSError, ValueError) as exc:
            found.append(f"{data.name}/{name} cannot be read ({exc})")
            continue
        differ = differences(old, json.loads(text), pages.get(name, name))
        if not differ and here.replace("\r\n", "\n") != text:
            differ = [f"{data.name}/{name} is not written as the tool writes it"]
        found += differ
    return [*found, f"{data.name} and the documentation disagree. {again}"] if found else []


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args(argv)
    if args.write:
        try:
            write(build(), DATA)
        except Problem as exc:
            print(exc)
            return 1
        sizes = [path.stat().st_size for path in DATA.glob("*.json")]
        print(f"wrote {len(sizes)} files of {DATA.relative_to(ROOT).as_posix()} ({sum(sizes):,} bytes, the largest {max(sizes):,})")
        return 0
    problems = check()
    print("\n".join(problems) if problems else "the evidence data and the documentation agree")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
