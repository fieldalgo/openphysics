# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check the register of criteria recorded as not met against the documentation, both ways.

The register (docs/validation/registered-not-met.md, and its Korean page) lists every item of the
documentation that records a registered criterion as not met or not decidable. An *item* is the
paragraph, list item or table row of a source page, outside fenced code, whose words match MARKER
(English pages) or MARKER_KO (Korean pages), also where a line ends between them; the header of a table
marks no row. Its text is copied, never retyped:
a paragraph or list item is its lines joined with single spaces; a table row is ``Header: cell; ...``
from the table's header and the row's cells. Relative links in it are rebased to the register's directory.

Each register item carries a Cause and a Next action, each either a quote of its source section
(between its heading and the next heading of the same or a higher level) or "not documented", and an
Impact, ``<page title>: not established: "<a fragment of the item>"``. A marked block that states the
convention instead of a result is listed under "Lines that describe the convention" with the reason.

    python tools/check_registered_not_met.py --check     # exit 1 and list every disagreement
    python tools/check_registered_not_met.py --update    # rewrite item texts and order from the pages,
                                                         # keeping the written fields; new items get TODO

``--check`` fails when a marked block is missing from the register or listed in neither part, when the
register lists text no page holds, when an item's text differs from its source, when a quote is not in
its section or a fragment not in its item, when a field still says TODO, or when a link or anchor is
wrong. Standard library only.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from dataclasses import dataclass, field
from itertools import accumulate
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_markdown_links import FENCE, HEADING, slug  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
MARKER = re.compile(r"(?i)\b(not met|not decidable|undecidable|unmet)\b")
MARKER_KO = re.compile(r"미충족|판정 불가|미달|충족하지 못|(?i:\bnot met\b|\bnot decidable\b|\bundecidable\b|\bunmet\b)")
BEGIN, END = "<!-- register:begin -->", "<!-- register:end -->"


def shown(path: Path) -> str:
    """Path for a message: relative to the checkout, or as-is on another drive (Windows)."""
    try:
        return os.path.relpath(path, ROOT)
    except ValueError:
        return str(path)


TODO = "TODO"


@dataclass(frozen=True)
class Language:
    code: str
    sources: Path            # the tree of source pages
    register: Path           # the register page
    marker: re.Pattern
    item: str
    cause: str
    action: str
    impact: str
    convention_title: str
    convention_line: str
    reason: str
    undocumented: str
    not_established: str


EN = Language("en", ROOT / "docs", ROOT / "docs/validation/registered-not-met.md", MARKER,
              "Item", "Cause", "Next action", "Impact", "Lines that describe the convention", "Line",
              "Why not an item", "not documented", "not established")
KO = Language("ko", ROOT / "docs/locales/ko/pages", ROOT / "docs/locales/ko/pages/validation/registered-not-met.md",
              MARKER_KO, "항목", "원인", "다음 조치", "영향", "관례를 설명하는 줄", "줄", "항목이 아닌 이유",
              "문서에 없음", "확립되지 않음")
LANGUAGES = {"en": EN, "ko": KO}


@dataclass
class Block:
    page: Path               # source page, absolute
    line: int                # first line of the block (1-based)
    marked_line: int         # the first marked line in it
    text: str                # the item text built by the rule
    heading: str             # the section heading's text ("" before any heading)
    anchor: str              # its anchor ("" before any heading)
    section: str             # the section's text, whitespace collapsed
    title: str               # the page's first H1


def collapse(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def _cells(row: str) -> list[str]:
    body = row.strip()
    if body.startswith("|"):
        body = body[1:]
    if body.endswith("|") and not body.endswith("\\|"):
        body = body[:-1]
    return [c.strip() for c in re.split(r"(?<!\\)\|", body)]


def _is_separator(row: str) -> bool:
    return bool(re.fullmatch(r"\s*\|?\s*:?-{2,}:?\s*(\|\s*:?-{2,}:?\s*)*\|?\s*", row))


def _row_text(header: list[str], row: list[str]) -> str:
    pairs = []
    for i, cell in enumerate(row):
        name = header[i] if i < len(header) else ""
        pairs.append(f"{name}: {cell}" if name else cell)
    return "; ".join(pairs)


LINK = re.compile(r"(\[(?:[^\[\]]|\[[^\]]*\])*\]\()([^)\s]+)(\))")
SCHEME = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]*:")


def rebase(text: str, page: Path, register: Path) -> str:
    """The item text as the register shows it: relative link targets rewritten from the page's directory to the
    register's (``#anchor`` becomes ``page.md#anchor``); everything else unchanged."""
    def one(m):
        target = m.group(2)
        if SCHEME.match(target) or target.startswith("/"):
            return m.group(0)
        path, sep, anchor = target.partition("#")
        absolute = page if not path else (page.parent / path)
        rel = os.path.relpath(absolute, register.parent).replace(os.sep, "/")
        return f"{m.group(1)}{rel}{sep}{anchor}{m.group(3)}"
    return LINK.sub(one, text)


LIST_START = re.compile(r"^\s*([-*+]|\d+[.)])\s+")


def scan_page(page: Path, marker: re.Pattern) -> list[Block]:
    """The marked blocks of one page, in order."""
    lines = page.read_text(encoding="utf-8").splitlines()
    fence, in_code = None, [False] * len(lines)
    for i, line in enumerate(lines):
        m = FENCE.match(line)
        if m:
            in_code[i] = True
            if fence is None:
                fence = m.group(1)
            elif m.group(1) == fence:
                fence = None
            continue
        in_code[i] = fence is not None
    # headings: (index, level, text, anchor)
    headings, counts = [], {}
    for i, line in enumerate(lines):
        h = None if in_code[i] else HEADING.match(line)
        if h:
            base = slug(h.group(2))
            n = counts.get(base, 0)
            counts[base] = n + 1
            headings.append((i, len(h.group(1)), h.group(2), base if n == 0 else f"{base}-{n}"))
    title = next((t for _, lv, t, _ in headings if lv == 1), "")

    def section_of(i):
        before = [h for h in headings if h[0] <= i]
        if not before:
            return "", "", collapse(" ".join(lines[:headings[0][0]] if headings else lines))
        start = before[-1]
        stop = next((h[0] for h in headings if h[0] > start[0] and h[1] <= start[1]), len(lines))
        return start[2], start[3], collapse(" ".join(lines[start[0]:stop]))

    blocks, i = [], 0
    while i < len(lines):
        if in_code[i] or not lines[i].strip() or HEADING.match(lines[i]):
            i += 1
            continue
        if lines[i].lstrip().startswith("|"):                      # a table: header, separator, rows
            start = i
            while i < len(lines) and not in_code[i] and lines[i].lstrip().startswith("|"):
                i += 1
            rows = lines[start:i]
            header = _cells(rows[0]) if len(rows) > 1 and _is_separator(rows[1]) else []
            for k, row in enumerate(rows):
                if _is_separator(row) or (header and k == 0) or not marker.search(row):
                    continue
                text = _row_text(header, _cells(row)) if header else row.strip()
                h, a, s = section_of(start + k)
                blocks.append(Block(page, start + k + 1, start + k + 1, text, h, a, s, title))
            continue
        start = i                                                    # a paragraph or a list item
        i += 1
        while (i < len(lines) and lines[i].strip() and not in_code[i] and not HEADING.match(lines[i])
               and not lines[i].lstrip().startswith("|") and not LIST_START.match(lines[i])):
            i += 1
        chunk = [collapse(line) for line in lines[start:i]]
        found = marker.search(" ".join(chunk))                       # the words can go over the end of a line
        if found:
            ends = accumulate(len(line) + 1 for line in chunk)       # where each line ends in the joined text
            first = next(k for k, end in enumerate(ends) if found.start() < end)
            h, a, s = section_of(start)
            blocks.append(Block(page, start + 1, start + first + 1, " ".join(chunk), h, a, s, title))
    return blocks


def source_pages(lang: Language) -> list[Path]:
    pages = sorted(lang.sources.rglob("*.md"))
    if lang.code == "en":
        pages = [p for p in pages if "locales" not in p.relative_to(lang.sources).parts]
    return [p for p in pages if p != lang.register]


def scan(lang: Language) -> list[Block]:
    return [b for page in source_pages(lang) for b in scan_page(page, lang.marker)]


# ---- the register ----------------------------------------------------------------------------------------------

@dataclass
class Entry:
    kind: str                # "item" or "convention"
    page: Path
    anchor: str
    heading: str
    text: str
    fields: dict = field(default_factory=dict)
    line: int = 0


def _link_target(register: Path, target: str) -> tuple[Path, str]:
    path, _, anchor = target.partition("#")
    return (register.parent / path).resolve(), anchor


ENTRY = re.compile(r"^- \*\*(?P<label>[^*]+)\*\* \(\[(?P<heading>.*?)\]\((?P<target>[^)\s]+)\)\): (?P<text>.*)$")
FIELD = re.compile(r"^  - \*\*(?P<name>[^*]+):\*\* (?P<value>.*)$")


def parse_register(lang: Language) -> tuple[list[Entry], list[str]]:
    text = lang.register.read_text(encoding="utf-8")
    problems = []
    if BEGIN not in text or END not in text:
        return [], [f"{shown(lang.register)}: missing {BEGIN} / {END}"]
    head = text.split(BEGIN)[0].count("\n") + 1
    body = text.split(BEGIN, 1)[1].split(END, 1)[0].splitlines()
    entries, current, convention = [], None, False
    for k, line in enumerate(body):
        number = head + k
        if line.startswith("## "):
            convention = line[3:].strip() == lang.convention_title
            continue
        m = ENTRY.match(line)
        if m:
            label = m.group("label")
            want = lang.convention_line if convention else lang.item
            if label != want:
                problems.append(f"{shown(lang.register)}:{number}: entry label {label!r}, expected {want!r}")
            page, anchor = _link_target(lang.register, m.group("target"))
            current = Entry("convention" if convention else "item", page, anchor, m.group("heading"),
                            m.group("text"), {}, number)
            entries.append(current)
            continue
        f = FIELD.match(line)
        if f and current is not None:
            current.fields[f.group("name")] = f.group("value")
    return entries, problems


QUOTE = re.compile(r'^"(?P<quote>.*)"$')


def _check_fields(lang: Language, entry: Entry, block: Block, where: str) -> list[str]:
    out = []
    if entry.kind == "convention":
        reason = entry.fields.get(lang.reason, "")
        if not reason or reason == TODO:
            out.append(f"{where}: give the reason under '{lang.reason}'")
        return out
    for name in (lang.cause, lang.action):
        value = entry.fields.get(name)
        if value is None or value == TODO:
            out.append(f"{where}: fill '{name}' with a quote of the section or '{lang.undocumented}'")
            continue
        if value == lang.undocumented:
            continue
        q = QUOTE.match(value)
        quote = collapse(q.group("quote")) if q else ""
        if not q or (quote not in block.section and quote not in rebase(block.section, block.page, lang.register)):
            out.append(f"{where}: '{name}' is not a quote of its section ({block.heading or 'page start'})")
    impact = entry.fields.get(lang.impact)
    prefix = f"{block.title}: {lang.not_established}: "
    if impact is None or impact == TODO:
        out.append(f'{where}: fill \'{lang.impact}\' as {prefix}"<a fragment of the item>"')
    else:
        q = QUOTE.match(impact[len(prefix):]) if impact.startswith(prefix) else None
        shown = rebase(block.text, block.page, lang.register)
        if not q or not q.group("quote") or (q.group("quote") not in block.text and q.group("quote") not in shown):
            out.append(f"{where}: '{lang.impact}' must read {prefix}\"<a fragment of the item text>\"")
    return out


def check(lang: Language) -> list[str]:
    blocks = scan(lang)
    entries, problems = parse_register(lang)
    reg = shown(lang.register)
    pool = {}
    for b in blocks:
        pool.setdefault((b.page, rebase(b.text, b.page, lang.register)), []).append(b)
    used = set()
    for e in entries:
        where = f"{reg}:{e.line}"
        candidates = [b for b in pool.get((e.page, e.text), []) if id(b) not in used]
        if not candidates:
            problems.append(f"{where}: no marked block of {shown(e.page)} has this text "
                            f"(the page changed, or the entry is not in the docs); run "
                            f"python tools/check_registered_not_met.py --update")
            continue
        b = candidates[0]
        used.add(id(b))
        if e.anchor != b.anchor or e.heading != b.heading:
            problems.append(f"{where}: section link should be [{b.heading}](...#{b.anchor})")
        problems += _check_fields(lang, e, b, where)
    for b in blocks:
        if id(b) not in used:
            problems.append(f"{shown(b.page)}:{b.marked_line}: a marked line ({lang.marker.pattern!r}) "
                            f"that {reg} does not list. Run python tools/check_registered_not_met.py --update, then fill "
                            f"its {lang.cause}, {lang.action} and {lang.impact} (or '{lang.undocumented}'), or move it to "
                            f"'{lang.convention_title}' with the reason")
    return problems


# ---- writing ----------------------------------------------------------------------------------------------------

def _group(page: Path, lang: Language) -> str:
    rel = page.relative_to(lang.sources).parts
    return rel[1] if rel[0] == "packages" and len(rel) > 2 else rel[0] if len(rel) > 1 else "docs"


def render(lang: Language, blocks: list[Block], entries: list[Entry]) -> str:
    known = {}
    for e in entries:
        known.setdefault((e.kind, e.page, e.text), []).append(e)
    conventions = {(e.page, e.text) for e in entries if e.kind == "convention"}
    out, last_group, last_page, conv = [], None, None, []
    for b in blocks:
        if (b.page, rebase(b.text, b.page, lang.register)) in conventions:
            conv.append(b)
            continue
        group = _group(b.page, lang)
        if group != last_group:
            out += ["", f"## {group}"]
            last_group, last_page = group, None
        if b.page != last_page:
            rel = os.path.relpath(b.page, lang.register.parent).replace(os.sep, "/")
            out += ["", f"### [{b.page.name}]({rel})", ""]
            last_page = b.page
        old = known.get(("item", b.page, rebase(b.text, b.page, lang.register)), [])
        fields = old.pop(0).fields if old else {}
        out += _entry(lang, lang.item, b, fields, (lang.cause, lang.action, lang.impact))
    if conv:
        out += ["", f"## {lang.convention_title}", ""]
        for b in conv:
            old = known.get(("convention", b.page, rebase(b.text, b.page, lang.register)), [])
            out += _entry(lang, lang.convention_line, b, old.pop(0).fields if old else {}, (lang.reason,))
    return "\n".join(out).lstrip("\n")


def _entry(lang, label, b, fields, names):
    rel = os.path.relpath(b.page, lang.register.parent).replace(os.sep, "/")
    link = f"{rel}#{b.anchor}" if b.anchor else rel
    lines = [f"- **{label}** ([{b.heading or b.page.name}]({link})): {rebase(b.text, b.page, lang.register)}"]
    lines += [f"  - **{name}:** {fields.get(name, TODO)}" for name in names]
    return lines


def update(lang: Language) -> None:
    text = lang.register.read_text(encoding="utf-8")
    entries, _ = parse_register(lang)
    body = render(lang, scan(lang), entries)
    before, rest = text.split(BEGIN, 1)
    after = rest.split(END, 1)[1]
    lang.register.write_text(f"{before}{BEGIN}\n\n{body}\n\n{END}{after}", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--update", action="store_true")
    parser.add_argument("--language", choices=sorted(LANGUAGES), action="append")
    args = parser.parse_args(argv)
    langs = [LANGUAGES[c] for c in (args.language or ["en", "ko"])]
    if args.update:
        for lang in langs:
            update(lang)
        return 0
    problems = [p for lang in langs for p in check(lang)]
    for p in problems:
        print(p)
    items = sum(1 for lang in langs for e in parse_register(lang)[0] if e.kind == "item")
    print(f"{len(problems)} problems; {items} register items checked")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
