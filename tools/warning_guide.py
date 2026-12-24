# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Keep the one list of warning codes, docs/guide/warnings.md and its Korean page, equal to the register.

    python tools/warning_guide.py --check
    python tools/warning_guide.py --write

A row is ``| `CODE` | meaning | what to do | [section](page.md#section) |``. The meaning is that of ``diagnostics`` in
physmat's ``quantities.json``; the link goes to the section that explains the code, and that page must name it.
document_format.md lists only the warnings that no other page explains: those whose link goes there.

``--write`` copies the meanings, removes rows of codes that the register no longer has, gives a row without a link the
one that document_format.md has for its code, and removes the rows of document_format.md that are here. It names the
codes without a row: add those by hand, in the section that fits. After a merge, keep the rows of both sides, then
``--write``.
"""
import argparse
import json
from pathlib import Path
import posixpath
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
REGISTER = ROOT / "packages/physmat/src/physmat/quantities.json"
PAGES = {"en": ROOT / "docs/guide/warnings.md", "ko": ROOT / "docs/locales/ko/pages/guide/warnings.md"}
START = {"en": "## Find your code", "ko": "## 코드 찾기"}
RESERVED = {"en": "### Reserved codes", "ko": "### 아직 나지 않는 코드"}
FORMAT = "../packages/simcase/document_format.md"
CELL = r"((?:[^|\\]|\\.)*)"
ROW = re.compile(rf"^\| `(W-[A-Z0-9-]+)` \| {CELL} \| {CELL} \|(?: {CELL} \|)?$", re.M)
LINK = re.compile(r"\[(?:[^\[\]]|\[[^\]]*\])+\]\(([^)#]+)(?:#[^)]*)?\)")


def codes(register=REGISTER):
    entries = json.loads(Path(register).read_text(encoding="utf-8"))["diagnostics"]
    return {code: entry for code, entry in entries.items() if code.startswith("W-")}


def parts(text, language):
    """(before the tables, the tables, the reserved codes and what follows)."""
    before, start, rest = text.partition(START[language])
    tables, reserved, after = rest.partition(RESERVED[language])
    return before + start, tables, reserved + after


def format_rows(text):
    """{code: its link as written from the guide, or None} of the rows of document_format.md that hold warnings only."""
    found = {}
    for line in text.splitlines():
        names = re.findall(r"`([WIE]-[A-Z0-9-]+)`", line.split("|")[1]) if line.startswith("| `") else []
        if names and all(name.startswith("W-") for name in names):
            link = re.search(LINK, line)
            moved = link and link[0].replace(f"]({link[1]}", "](" + posixpath.normpath("../packages/simcase/" + link[1]))
            found.update({name: moved or found.get(name) for name in names})
    return found


def refreshed(text, language, register, links=None):
    """The page with every row's meaning from the register, a link where ``links`` has one, and no unknown codes."""
    def row(match):
        code, _, action, link = match.groups()
        link = link or (links or {}).get(code)
        meaning = register[code][language].replace("|", "\\|") if code in register else ""
        return f"| `{code}` | {meaning} | {action} |" + (f" {link} |" if link else "") if meaning else "\0"
    before, tables, after = parts(text, language)
    return before + ROW.sub(row, tables).replace("\0\n", "") + after


def without_copies(text, page, language):
    """document_format.md without the rows whose warnings the guide explains with a link to another page."""
    kept = {code for code, _, _, link in ROW.findall(parts(page, language)[1]) if not link or FORMAT in link}
    listed = {code for code, *_ in ROW.findall(parts(page, language)[1])}
    def copy(line):
        names = format_rows(line)
        return names and not kept & set(names) and set(names) <= listed
    return "".join(line for line in text.splitlines(keepends=True) if not copy(line.rstrip("\n")))


def problems(text, language, register, read=None):
    """What is wrong with a page; ``read`` gives the text of a page that a row links to."""
    _, tables, reserved = parts(text, language)
    rows = ROW.findall(tables)
    listed = [code for code, *_ in rows] + re.findall(r"`(W-[A-Z0-9-]+)`", reserved)
    found = [f"no row: | `{code}` | {register[code][language]} | ... | ... |" for code in register if code not in listed]
    found += [f"listed twice: {code}" for code in sorted({code for code in listed if listed.count(code) > 1})]
    found += [f"not in the register: {code}" for code in listed if code not in register]
    found += [] if refreshed(text, language, register) == text else ["a meaning differs from the register: run --write"]
    for code, _, _, link in rows:
        target = LINK.fullmatch(link)
        if not target:
            found.append(f"no link to the section that explains it: {code}")
        elif read and not re.search(rf"{code}(?![A-Z0-9-])", read(target[1])):
            found.append(f"the linked page does not name it: {code}, {target[1]}")
    if read and without_copies(read(FORMAT), text, language) != read(FORMAT):
        found.append("document_format.md repeats warnings of this page: run --write")
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    options = parser.parse_args(argv)
    register, count = codes(), 0
    for language, page in PAGES.items():
        def read(target, folder=page.parent):
            path = folder / target
            return path.read_text(encoding="utf-8") if path.is_file() else ""
        text = page.read_text(encoding="utf-8")
        if options.write:
            text = refreshed(text, language, register, format_rows(read(FORMAT)))
            page.write_text(text, encoding="utf-8", newline="\n")
            (page.parent / FORMAT).write_text(without_copies(read(FORMAT), text, language), encoding="utf-8", newline="\n")
        for problem in problems(text, language, register, read):
            count += 1
            print(f"{page.relative_to(ROOT)}: {problem}")
    print(f"{count} problems; {len(register)} warning codes")
    return 1 if count else 0


if __name__ == "__main__":
    sys.exit(main())
