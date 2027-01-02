# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warnings of a run, for every Studio page: what a record keeps, and the page's words for the codes.

``of(result)`` lists every warning of the document a result was solved from, the reader's and the solve's, as ``{code, path,
message, acknowledged}``; ``add(record, found)`` puts them first in ``record["warnings"]``, before what the page's adapter wrote there
itself (a power balance that does not close, a note of a default), and writes nothing without one, so such a
record is the one it was before. The page side is ``static/workspace-warnings.mjs``.

A diagnostic's detailed message is English. ``static/workspace-warning-words.mjs`` holds the registry's Korean sentence for each
warning code. It is generated: ``python tools/studio_warning_words.py --write`` (``--check`` compares).
"""
from __future__ import annotations

import json
from pathlib import Path

from physmat.units import DIAGNOSTIC_CODES

WORDS = Path(__file__).resolve().parent / "static" / "workspace-warning-words.mjs"
KEYS = ("code", "path", "message", "acknowledged")
#: notes (``info``) that the pages list with the warnings: what a result is read for depends on them
NOTES = ("I-STRESS-UNBOUNDED",)


def of(result, document=None) -> list:
    """Every warning of ``result.doc`` (of ``document`` for a result that does not hold its document), in order;
    ``acknowledged`` is the document's ``accept`` reason or None. A result read back from a solve process has no
    document but its engine summary, a dict, whose ``diagnostics`` are the document's after the solve."""
    summary = getattr(result, "summary", None)
    if isinstance(summary, dict):
        return of_diagnostics(summary["diagnostics"])
    doc = getattr(result, "doc", document)
    return of_diagnostics(d.as_dict() for d in getattr(doc, "diagnostics", ()))


def of_diagnostics(diagnostics) -> list:
    """The warnings of diagnostics as a summary writes them, and the ``NOTES``."""
    return [{k: d.get(k) for k in KEYS} for d in diagnostics if d["severity"] == "warning" or d["code"] in NOTES]


def add(record: dict, found: list) -> dict:
    """``found`` first, then the record's own entries that are not among them: the same code, place and message is one
    warning (an entry without a place has ``None`` or ``""``)."""
    if found:
        same = lambda w: (w["code"], w.get("path") or "", w["message"])
        held = {same(w) for w in found}
        record["warnings"] = [*found, *(w for w in record.get("warnings") or [] if same(w) not in held)]
    return record


def words() -> str:
    """The text of ``workspace-warning-words.mjs``."""
    rows = [f" {json.dumps(code)}:{json.dumps(c['ko'], ensure_ascii=False)},"
            for code, c in sorted(DIAGNOSTIC_CODES.items()) if c["severity"] == "warning" or code in NOTES]
    return "\n".join(["// Copyright 2026 Yongha Kim (FieldAlgo)", "// SPDX-License-Identifier: Apache-2.0",
                      "// Generated from physmat's diagnostic codes: python tools/studio_warning_words.py --write",
                      "// The Korean sentence of each warning code, and of the notes listed with them.", "export const KOREAN=Object.freeze({", *rows, "});", ""])
