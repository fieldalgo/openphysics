# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A document in the reader's other notations: quantities as ``{"value", "accept"}``, vectors as ``{"unit", "values"}``.

``python tests/_support/annotated_values.py OUT`` writes every shipped example that has such a place, for
``tools/studio_browser/annotated_values_browser.mjs``: ``OUT/accepted`` and ``OUT/tagged``, each with its ``plain-`` original.
"""
from __future__ import annotations

import copy
import json
import re
import sys
from pathlib import Path

from simcase import Document, DocumentError, GeometryError

ROOT = Path(__file__).resolve().parents[2]
QUANTITY = re.compile(r"\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s+(\S.*)")
REASON = {"W-MAGNITUDE": "checked"}



def _number(text):
    """The number as JSON writes it; "+1" and "5." are quantities to the reader and no numbers to JSON."""
    try:
        return json.loads(text)
    except ValueError:
        return float(text)


def _places(node, path=()):
    yield path, node
    items = node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else ()
    for key, value in items:
        if key != "accept":
            yield from _places(value, (*path, key))


def _read(data):
    try:
        return repr(Document.from_dict(copy.deepcopy(data)).si)
    except (DocumentError, GeometryError):
        return None


def _rewritten(plain: dict, write) -> tuple[dict, list]:
    data, paths, want = copy.deepcopy(plain), [], _read(plain)
    for path, value in list(_places({k: v for k, v in plain.items() if k not in ("openphysics", "name")})):
        new = write(value)
        if new is None:
            continue
        trial = copy.deepcopy(data)
        at = trial
        try:
            for key in path[:-1]:
                at = at[key]
            at[path[-1]] = new
        except (KeyError, IndexError, TypeError):        # inside a value rewritten before
            continue
        if want is not None and _read(trial) == want:
            data = trial
            paths.append(path)
    return data, paths


def accepted(plain: dict) -> tuple[dict, list]:
    """The document with every value annotated that its reader takes so, and their paths; it reads as the same SI document."""
    def write(value):
        number = isinstance(value, (int, float)) and not isinstance(value, bool)
        return {"value": value, "accept": dict(REASON)} if number or isinstance(value, str) and QUANTITY.fullmatch(value) else None
    return _rewritten(plain, write)


def tagged(plain: dict) -> tuple[dict, list]:
    """The document with every list of quantities in one unit written ``{"unit", "values"}``, where the reader takes it."""
    def write(value):
        found = [QUANTITY.fullmatch(v) if isinstance(v, str) else None for v in value] if isinstance(value, list) else []
        if not found or None in found or len({m[2] for m in found}) != 1:
            return None
        return {"unit": found[0][2], "values": [_number(m[1]) for m in found]}
    return _rewritten(plain, write)


def main(out: str) -> None:
    for path in sorted((ROOT / "examples" / "simcase").glob("*.json")):
        plain = json.loads(path.read_text(encoding="utf-8"))
        for name, rewrite in (("accepted", accepted), ("tagged", tagged)):
            data, paths = rewrite(plain)
            folder = Path(out) / name
            folder.mkdir(parents=True, exist_ok=True)
            if paths:
                (folder / path.name).write_text(json.dumps(data), encoding="utf-8")
                (folder / f"plain-{path.name}").write_text(json.dumps(plain), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
