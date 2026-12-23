# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents for ``apply_browser.mjs``, and the judgement of what the pages did with them.

``--write DIR`` takes one shipped document of every kind (the examples, the documents of Studio's cards, the JSON blocks of
the docs) and writes it as it is and with its values in other units that the reader takes, vectors and time lists also in
their other form (``{"unit", "values"}`` or a list of quantities), and with every value accepted for a reason
(``{"value", "accept"}``). Each file is ``{name, type, variant, doc}``.
``--judge DIR REPORT`` reads the lines of the browser's report: a form applied unchanged must leave every value (in SI)
as it was, and a number changed in one field, with its unit kept, must be taken and change that value alone. A reason
stays with a value that was not changed and goes with one that was. It prints what did not hold and exits 1 if anything did not.
"""
from __future__ import annotations

import collections
import copy
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

from physmat import units
from simcase import reader

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "_support"))
from annotated_values import accepted  # noqa: E402

STATIC = ROOT / "packages" / "simcase" / "src" / "simcase" / "studio" / "static"
UNITS, SPELLINGS = units._UNITS, units._SPELLINGS
NUMBER = r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?"
QUANTITY = re.compile(rf"^\s*({NUMBER})\s+(\S.*?)\s*$")
FIRST = {"s": ["ms", "min", "us", "h"], "m": ["um", "mm", "cm"], "K": ["degC", "mK"]}      # the units tried first, by SI unit


def unit_of(text):
    return SPELLINGS.get(text, text) if SPELLINGS.get(text, text) in UNITS else None


def is_array(node):
    return isinstance(node, dict) and set(node) in ({"unit", "values"}, {"unit", "value"}) and unit_of(str(node["unit"])) is not None


# -- documents in other units -----------------------------------------------------------------------------------------

def shipped():
    """(name, document) of the examples, Studio's cards and the docs, nested ones too."""
    def walk(name, node):
        if isinstance(node, dict) and str(node.get("openphysics", "")).startswith("0.3") and node.get("physics"):
            yield name, node
        elif isinstance(node, (dict, list)):
            for key, value in node.items() if isinstance(node, dict) else enumerate(node):
                yield from walk(f"{name}~{key}", value)
    for path in [*sorted((ROOT / "examples" / "simcase").glob("*.json")), *sorted(STATIC.glob("*.json"))]:
        yield from walk(path.stem, json.loads(path.read_text(encoding="utf-8")))
    for path in sorted((ROOT / "docs" / "packages" / "simcase").glob("*.md")):
        for i, block in enumerate(re.findall(r"```json\n(.*?)```", path.read_text(encoding="utf-8"), re.S)):
            try:
                yield from walk(f"{path.stem}~{i}", json.loads(block))
            except ValueError:
                pass


def errors(doc):
    return {d.path or "" for d in reader.check(copy.deepcopy(doc))[1] if d.severity == "error"}


def sites(node, path=()):
    """(path, the quantity or array written there) of every value with a unit."""
    if is_array(node) or isinstance(node, str) and (m := QUANTITY.match(node)) and unit_of(m[2]):
        yield path, node
    elif isinstance(node, (dict, list)):
        for key, value in node.items() if isinstance(node, dict) else enumerate(node):
            if key not in ("name", "couplings"):
                yield from sites(value, (*path, key))


def shown(path):
    return "".join(f"[{k}]" if isinstance(k, int) else f".{k}" for k in path)[1:]


def written(node, unit):
    """The value in another unit, exact before it is rounded to a float."""
    old = unit_of(node["unit"] if isinstance(node, dict) else QUANTITY.match(node)[2])

    def convert(x):
        if isinstance(x, list):
            return [convert(v) for v in x]
        a, b = UNITS[old], UNITS[unit]
        return float((Fraction(str(x)) * a.factor + a.offset - b.offset) / b.factor)
    if isinstance(node, dict):
        return {k: unit if k == "unit" else convert(v) for k, v in node.items()}
    return f"{convert(QUANTITY.match(node)[1])!r} {unit}"


def in_other_units(doc, turn):
    """The document with every value in the ``turn``-th other unit its place takes, or None when it has none."""
    base, places = errors(doc), []
    for path, node in sites(doc):
        old = unit_of(node["unit"] if isinstance(node, dict) else QUANTITY.match(node)[2])
        same = [u for u, v in UNITS.items() if (v.dimension, v.angle, v.reference) == (UNITS[old].dimension, UNITS[old].angle, UNITS[old].reference) and u not in (old, "%", "1")]
        si = next((f for f in FIRST if f == old or f in same), None)
        same.sort(key=lambda u: FIRST.get(si, []).index(u) if u in FIRST.get(si, []) else 99)
        if same:
            places.append([path, node, same[turn % len(same):] + same[:turn % len(same)]])
    for _ in range(40):
        out = copy.deepcopy(doc)
        for path, node, left in places:
            if left:
                at = out
                for key in path[:-1]:
                    at = at[key]
                at[path[-1]] = written(node, left[0])
        found = errors(out) - base
        if not found:
            return out if any(left for *_, left in places) else None
        hit = [p for p in places if p[2] and any(shown(p[0]).startswith(f) or f.startswith(shown(p[0])) for f in found)]
        for place in hit or [p for p in places if p[2]]:
            place[2] = place[2][1:]                                 # the place does not take that unit
    return None


def in_other_form(doc):
    """The document with ``{"unit", "values"}`` for a list of quantities and the other way, where the reader takes it."""
    base, kept = errors(doc), set()

    def turn(node, path=()):
        if shown(path) not in kept:
            if is_array(node) and isinstance(node.get("values"), list) and all(isinstance(v, (int, float)) for v in node["values"]):
                return [f"{v} {node['unit']}" for v in node["values"]]
            if isinstance(node, list) and node and all(isinstance(v, str) and QUANTITY.match(v) for v in node):
                if len(found := {QUANTITY.match(v)[2] for v in node}) == 1 and unit_of(*found):
                    return {"unit": found.pop(), "values": [float(QUANTITY.match(v)[1]) for v in node]}
        if isinstance(node, dict):
            return {k: v if k in ("name", "couplings") else turn(v, (*path, k)) for k, v in node.items()}
        return [turn(v, (*path, i)) for i, v in enumerate(node)] if isinstance(node, list) else node
    for _ in range(40):
        out = turn(doc)
        found = errors(out) - base
        if not found:
            return out if out != doc else None
        kept |= {re.sub(r"(\[\d+\]|\.unit|\.values.*)$", "", f) for f in found} | found
    return None


def write(folder: Path) -> int:
    folder.mkdir(parents=True, exist_ok=True)
    seen, n = set(), 0
    for name, doc in shipped():
        kind = "+".join(sorted(str(e.get("type")) for e in doc["physics"].values()))
        if kind in seen or errors(doc):
            continue
        seen.add(kind)
        other = in_other_units(doc, 0)
        for variant, variation in (("as shipped", doc), ("other units", other), ("more units", in_other_units(doc, 1)),
                                   ("other form", in_other_form(other or doc)), ("accepted", accepted(doc)[0])):
            if variation is not None and (variant != "accepted" or variation != doc):
                (folder / f"{n:04d}.json").write_text(json.dumps({"name": name, "type": kind, "variant": variant, "doc": variation}), encoding="utf-8")
                n += 1
    print(f"{n} documents of {len(seen)} kinds in {folder}")
    return 0


# -- the judgement ----------------------------------------------------------------------------------------------------

def is_accepted(node):
    return isinstance(node, dict) and set(node) == {"value", "accept"}


def reasons(node, path=()):
    """{path: (the value, its reason)} of every accepted value."""
    if is_accepted(node):
        return {path: (in_si(node), node["accept"])}
    items = node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else ()
    return {k: v for key, value in items for k, v in reasons(value, (*path, key)).items()}


def at(node, path):
    for key in path:
        try:
            node = node[key]
        except (KeyError, IndexError, TypeError):
            return None
    return node


def misplaced(held, doc):
    """Reasons that an unchanged value lost, and those that stayed with a changed one."""
    found = []
    for path, (value, reason) in reasons(held).items():
        now = at(doc, path)
        if now is None:
            continue
        kept, unchanged = is_accepted(now) and now["accept"] == reason, not differences(value, in_si(now))
        if kept != unchanged:
            found.append((shown(path), "lost its reason unchanged" if unchanged else "kept the reason of the value before"))
    return found


def in_si(node):
    """The document with every value in SI: numbers and lists of numbers."""
    def si(x, unit):
        return [si(v, unit) for v in x] if isinstance(x, list) else x * float(UNITS[unit].factor) + float(UNITS[unit].offset) if isinstance(x, (int, float)) else x
    if is_accepted(node):
        return in_si(node["value"])
    if is_array(node):
        return si(node.get("values", node.get("value")), unit_of(node["unit"]))
    if isinstance(node, dict):
        return {k: in_si(v) for k, v in node.items()}
    if isinstance(node, list):
        return [in_si(v) for v in node]
    if isinstance(node, str):
        m = QUANTITY.match(node)
        return si(float(m[1]), unit_of(m[2])) if m and unit_of(m[2]) else float(node) if re.fullmatch(NUMBER, node) else node
    return node if isinstance(node, bool) or node is None else float(node)


def differences(a, b, path=""):
    if isinstance(a, float) and isinstance(b, float):
        return [] if abs(a - b) <= 1e-12 * max(abs(a), abs(b)) else [(path, a, b)]
    if isinstance(a, dict) and isinstance(b, dict):
        return [x for k in {**a, **b} for x in differences(a.get(k), b.get(k), f"{path}.{k}".strip("."))]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [x for i, (p, q) in enumerate(zip(a, b)) for x in differences(p, q, f"{path}[{i}]")]
    return [] if a == b else [(path, a, b)]


def judge(folder: Path, report: Path) -> int:
    count, wrong, held, was = collections.Counter(), collections.defaultdict(list), None, None
    for line in report.read_text(encoding="utf-8").splitlines():
        entry = json.loads(line)
        count[entry["what"]] += 1
        case = json.loads((folder / entry["file"]).read_text(encoding="utf-8"))
        place = (entry.get("page"), case["type"], entry.get("control", ""))
        say = (case["name"], case["variant"], entry.get("row"), entry.get("shown"))
        if entry["what"] == "failed":
            wrong[place].append((*say, entry["error"]))
        elif entry["what"] == "opened":
            was, held = entry["held"], in_si(entry["held"])
        else:
            found = differences(held, in_si(entry["doc"])) if entry["doc"] else []
            if entry["errors"]:
                wrong[place].append((*say, "page error", entry["errors"]))
            elif entry["what"] == "applied" and (found or entry["refused"]):
                wrong[place].append((*say, "applied unchanged:", found[:2] or entry["refused"]))
            elif entry["what"] == "changed" and not found and (not entry["refused"] or re.search(r"is not (a|an) (\w+ )*unit", entry["refused"])):
                wrong[place].append((*say, "not taken:", entry["refused"]))
            elif entry["doc"] and (moved := misplaced(was, entry["doc"])):
                wrong[place].append((*say, "reasons:", len(moved), moved[:2]))
    for place, all_of_it in sorted(wrong.items(), key=str):
        print("FAIL", place, len(all_of_it), "times, such as", all_of_it[0])
    print(f"{dict(count)}; {sum(map(len, wrong.values()))} did not hold")
    return 1 if wrong or not count["applied"] or not count["changed"] else 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--write":
        sys.exit(write(Path(sys.argv[2])))
    if len(sys.argv) == 4 and sys.argv[1] == "--judge":
        sys.exit(judge(Path(sys.argv[2]), Path(sys.argv[3])))
    sys.exit(__doc__)
