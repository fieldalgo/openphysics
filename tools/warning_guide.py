# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Keep docs/guide/warnings.md and its Korean page equal to the register of warning codes.

    python tools/warning_guide.py --check
    python tools/warning_guide.py --write

A row is ``| `CODE` | meaning | what to do |``. ``--write`` copies the meaning of every row from ``diagnostics`` in
physmat's ``quantities.json``, removes rows of codes that the register no longer has, and names the codes without a row:
add those by hand, in the section that fits, with what to do. After a merge, keep the rows of both sides, then ``--write``.
"""
import argparse
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
REGISTER = ROOT / "packages/physmat/src/physmat/quantities.json"
PAGES = {"en": ROOT / "docs/guide/warnings.md", "ko": ROOT / "docs/locales/ko/pages/guide/warnings.md"}
RESERVED = {"en": "### Reserved codes", "ko": "### 아직 나지 않는 코드"}
ROW = re.compile(r"^\| `(W-[A-Z0-9-]+)` \| ((?:[^|\\]|\\.)*) \| ((?:[^|\\]|\\.)*) \|$", re.M)


def codes(register=REGISTER):
    entries = json.loads(Path(register).read_text(encoding="utf-8"))["diagnostics"]
    return {code: entry for code, entry in entries.items() if code.startswith("W-")}


def refreshed(text, language, register):
    """The page with every row's meaning from the register, and without rows of unknown codes."""
    def row(match):
        code, _, action = match.groups()
        meaning = register[code][language].replace("|", "\\|") if code in register else ""
        return f"| `{code}` | {meaning} | {action} |" if meaning else "\0"
    return ROW.sub(row, text).replace("\0\n", "")


def problems(text, language, register):
    tables, _, reserved = text.partition(RESERVED[language])
    listed = [match[0] for match in ROW.findall(tables)] + re.findall(r"`(W-[A-Z0-9-]+)`", reserved)
    found = [f"no row: | `{code}` | {register[code][language]} | ... |" for code in register if code not in listed]
    found += [f"listed twice: {code}" for code in sorted({code for code in listed if listed.count(code) > 1})]
    found += [f"not in the register: {code}" for code in listed if code not in register]
    found += [] if refreshed(text, language, register) == text else ["a meaning differs from the register: run --write"]
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    options = parser.parse_args(argv)
    register, count = codes(), 0
    for language, page in PAGES.items():
        text = page.read_text(encoding="utf-8")
        if options.write:
            text = refreshed(text, language, register)
            page.write_text(text, encoding="utf-8", newline="\n")
        for problem in problems(text, language, register):
            count += 1
            print(f"{page.relative_to(ROOT)}: {problem}")
    print(f"{count} problems; {len(register)} warning codes")
    return 1 if count else 0


if __name__ == "__main__":
    sys.exit(main())
