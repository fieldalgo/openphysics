# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Coded diagnostics of a document, from reading to the last result.

A diagnostic is ``physmat.units.Diagnostic``: ``{code, severity, path, message, fix,
suggestions, acknowledged}``, with a code from the registry's closed list. A document keeps
its diagnostics in one ``DiagnosticList``, which only grows: no stage clears what another
stage found. A stage that is run again takes back what it found the last time itself
(``forget``), so a warning about a solve does not outlive that solve.

``DocumentError`` and ``GeometryError`` carry diagnostics too. Built from one message, as
every kind refusal is, ``str()`` is exactly that message and the error is one ``E-CONTRACT``
diagnostic. Built from the reader's diagnostics, ``str()`` has one line per error.

Only the standard library and ``physmat.units`` are imported here.
"""

from __future__ import annotations

import dataclasses
import json
import re
from collections import Counter
from typing import Iterable

from physmat.units import DIAGNOSTIC_CODES, Diagnostic

__all__ = ["CodedError", "DocumentError", "DiagnosticList", "contract", "acknowledge", "forget",
           "from_exception", "exit_code", "note_unused_accepts", "unacknowledged_warnings", "summary_warnings",
           "count_codes", "render_text", "render_json", "error_lines"]

#: an info diagnostic that ``--strict`` refuses like a warning (answer 3.8)
STRICT_INFOS = frozenset({"I-DATUM-ASSUMED"})


#: the code of an engine warning without one of its own (``simcase.engine_warnings``); its message is "<class>: <text>"
ENGINE = "W-ENGINE"
#: a part of a warning's text that accepts it has at least this many characters
ENGINE_PART = 12
_PLAIN = frozenset({"Warning", "UserWarning", "RuntimeWarning"})


def is_engine_code(code: str) -> bool:
    """``W-ENGINE``, or a kind's own code for any other warning of its engine, such as ``W-MHD-ENGINE``."""
    return code == ENGINE or (code.startswith("W-") and code.endswith("-ENGINE"))


def engine_accept_problem(value, code: str = ENGINE) -> str | None:
    """Why ``value`` does not accept an engine code, or None. It names each warning, because the code covers any."""
    what = "any warning of any library" if code == ENGINE else "any warning of the engine without a code of its own"
    how = (f'{code} covers {what}, so its accept names each one: {{"{code}": {{"<the warning\'s '
           f'class, or at least {ENGINE_PART} characters of its text>": "<reason>"}}}}')
    if not isinstance(value, dict) or not value:
        return how
    for part, reason in value.items():
        if not isinstance(reason, str) or not reason.strip():
            return "an acknowledgement gives its reason as a string"
        if part in _PLAIN:
            return f"{part} is the class of warnings about anything; give a part of the text instead. {how}"
        if not _class_name(part) and len(part.strip()) < ENGINE_PART:
            return f"{json.dumps(part, ensure_ascii=False)} is too short to name one warning. {how}"
    return None


def _class_name(part: str) -> bool:
    return part.isidentifier() and part.endswith("Warning")


def _engine_reason(message: str, accepted: dict) -> str | None:
    kind, _, text = message.partition(": ")
    if not _class_name(kind):                       # some kinds give the engine's words without the class
        kind, text = "", message
    return next((reason for part, reason in accepted.items() if (part == kind if _class_name(part) else part in text)), None)


def error_lines(diagnostics: Iterable[Diagnostic]) -> list[str]:
    """One line per error: an ``E-CONTRACT`` message as it is (it names its own path), any
    other code as ``<path>: <message> (<code>)``, because registry messages do not name it.
    A message that already starts with ``<path>: `` (once or more, as when a kind re-raises an
    engine refusal) keeps exactly one; the diagnostics themselves are not changed."""
    lines = []
    for d in diagnostics:
        if d.severity != "error":
            continue
        message = " ".join(d.message.split("\n"))
        prefix = f"{d.path}: " if d.path else None
        named = False
        while prefix and message.startswith(prefix):
            message, named = message[len(prefix):], True
        if d.code == "E-CONTRACT":
            lines.append(f"{prefix}{message}" if named else message)
        else:
            lines.append(f"{prefix}{message} ({d.code})" if prefix else f"{message} ({d.code})")
    return lines


class CodedError(ValueError):
    """A refusal with a code and a JSON path, and the diagnostics behind it.

    ``CodedError(message)`` keeps the single-message form every raise site uses: ``str()``
    is the message and ``diagnostics`` holds one diagnostic of ``code`` at ``path``. With
    ``diagnostics``, ``str()`` is one line per error diagnostic (``error_lines``)."""

    def __init__(self, message: str = "", *, path: str | None = None, code: str = "E-CONTRACT",
                 diagnostics: Iterable[Diagnostic] = ()):
        found = tuple(diagnostics)
        text = message
        if found:
            lines = error_lines(found)
            if lines:
                text = "\n".join(lines)
                first = next(d for d in found if d.severity == "error")
                path, code = (first.path or None), first.code
        else:
            if code not in DIAGNOSTIC_CODES:
                raise ValueError(f"unknown diagnostic code {code!r}")
            found = (Diagnostic(code, path or "", message),)
        super().__init__(text)
        self.message = message
        self.path = path
        self.code = code
        self.diagnostics = found


class DocumentError(CodedError):
    """A document that this reader or its physics kind does not accept."""


def contract(message: str, path: str = "") -> Diagnostic:
    """A kind refusal as an ``E-CONTRACT`` diagnostic."""
    return Diagnostic("E-CONTRACT", path, message)


def acknowledge(diagnostic: Diagnostic, reason: str) -> Diagnostic:
    """The same diagnostic, marked acknowledged with ``reason``; errors cannot be."""
    if diagnostic.severity == "error":
        raise ValueError("an error cannot be acknowledged")
    return dataclasses.replace(diagnostic, acknowledged=reason)


def report_late(doc, found) -> None:
    """Add a warning of the solve to a document of one physics entry, once, acknowledged by ``accept`` at its path or in the
    entry."""
    accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
    entry = f"physics.{next(iter(doc.si['physics']))}"
    reason = {**(accepts.get(entry) or {}), **(accepts.get(found.path) or {})}.get(found.code)
    found = found if reason is None else acknowledge(found, reason)
    if not any((d.code, d.path, d.message) == (found.code, found.path, found.message) for d in doc.diagnostics):
        doc.diagnostics.append(found)


#: what a solver raises when it refuses a problem or cannot finish it (a singular matrix is a ValueError or a RuntimeError)
SOLVE_FAILED = (ValueError, RuntimeError, MemoryError, ArithmeticError)


def not_checked(doc, path, what, exc, advice="compare a run on another mesh") -> None:
    """``W-CHECK-FAILED``: a check that solves again after the run could not finish, ``exc``. The result stands without it;
    ``advice`` ends the message (what to compare the result with instead)."""
    words = " ".join(str(exc).split())
    report_late(doc, Diagnostic("W-CHECK-FAILED", path, (
        f"{what} was not checked: the second solve this takes failed ({type(exc).__name__}{': ' if words else ''}{words}). "
        f"The result stands, but nothing is known of this error; {advice}")))


def guarded_check(what):
    """A check made after the solve: whatever it raises but a refusal (``DocumentError``) leaves one ``W-CHECK-FAILED``
    at ``physics.<name>`` with the reason, and the run goes on with its answer unchanged. ``what`` names what is not
    checked, as ``not_checked`` does ("The element size")."""
    import functools

    def wrap(check):
        @functools.wraps(check)
        def guarded(doc, *args, **kwargs):
            try:
                return check(doc, *args, **kwargs)
            except DocumentError:
                raise
            except Exception as exc:                           # the answer is solved: a failed check must not cost it
                words = " ".join(str(exc).split())
                name = next(iter((getattr(doc, "si", None) or {}).get("physics") or {"": None}))
                report_late(doc, Diagnostic("W-CHECK-FAILED", f"physics.{name}" if name else "physics", (
                    f"{what} was not checked: the check failed after the solve ({type(exc).__name__}"
                    f"{': ' if words else ''}{words}). The result stands, but nothing is known of this error; compare a "
                    "run on another mesh")))
                return None
        return guarded
    return wrap


#: a refusal message that starts with the path it refuses (``physics.heat1.convection.top: ...``)
_LEADING_PATH = re.compile(r'([A-Za-z_][A-Za-z0-9_-]*(?:\.[A-Za-z_][A-Za-z0-9_-]*|\[\d+\]|\["[^"]*"\])*):\s')


def from_exception(exc: BaseException) -> tuple[Diagnostic, ...]:
    """The diagnostics of a refusal. A single-message refusal is one diagnostic of its code; its
    path is the one it was given, or the path its message starts with."""
    found = tuple(getattr(exc, "diagnostics", ()) or ())
    if not found:
        found = (contract(str(exc), getattr(exc, "path", None) or ""),)
    out = []
    for d in found:
        if not d.path:
            m = _LEADING_PATH.match(d.message)
            if m is not None:
                d = dataclasses.replace(d, path=m.group(1))
        out.append(d)
    return tuple(out)


class DiagnosticList:
    """An append-only list of diagnostics. There is no way to remove or replace an entry.

    ``accepts`` is ``{code: reason}`` (for ``W-ENGINE`` and the kinds' ``W-*-ENGINE`` codes ``{class or part of the
    text: reason}``), the ``accept`` object of the document's physics entry: a warning
    or info of such a code appended after it is set is acknowledged with that reason, whichever stage
    finds it (the kind's checks, the mesh, the solve or the look at its result)."""

    __slots__ = ("_items", "accepts")

    def __init__(self, items: Iterable[Diagnostic] = ()):
        self._items: list[Diagnostic] = []
        self.accepts: dict = {}
        self.extend(items)

    def append(self, diagnostic: Diagnostic) -> None:
        if not isinstance(diagnostic, Diagnostic):
            raise TypeError("a diagnostic is a physmat.units.Diagnostic")
        if diagnostic.code not in DIAGNOSTIC_CODES:
            raise ValueError(f"unknown diagnostic code {diagnostic.code!r}")
        reason = self.accepts.get(diagnostic.code)
        if is_engine_code(diagnostic.code) and reason is not None:
            reason = _engine_reason(diagnostic.message, reason)
        if reason is not None and diagnostic.acknowledged is None and diagnostic.severity != "error":
            diagnostic = acknowledge(diagnostic, reason)
        self._items.append(diagnostic)

    def extend(self, diagnostics: Iterable[Diagnostic]) -> None:
        for d in diagnostics:
            self.append(d)

    def __iter__(self):
        return iter(tuple(self._items))

    def __len__(self) -> int:
        return len(self._items)

    def __getitem__(self, index):
        return tuple(self._items)[index]

    def __repr__(self) -> str:
        return f"DiagnosticList({len(self._items)} entries)"

    def copy(self) -> "DiagnosticList":
        other = DiagnosticList(self._items)
        other.accepts = dict(self.accepts)
        return other

    def of_severity(self, severity: str) -> list[Diagnostic]:
        return [d for d in self._items if d.severity == severity]

    @property
    def errors(self) -> list[Diagnostic]:
        return self.of_severity("error")

    @property
    def warnings(self) -> list[Diagnostic]:
        return self.of_severity("warning")

    @property
    def infos(self) -> list[Diagnostic]:
        return self.of_severity("info")

    def as_dicts(self) -> list[dict]:
        return [d.as_dict() for d in self._items]


def forget(doc, *codes: str) -> None:
    """Give ``doc`` a new ``DiagnosticList`` without the entries of ``codes``. For a stage about to run again, with
    the codes only that stage raises; call it before the stage, so that a silent run leaves none behind."""
    if any(d.code in codes for d in doc.diagnostics):
        doc.diagnostics = DiagnosticList(d for d in doc.diagnostics if d.code not in codes)


def note_unused_accepts(doc) -> None:
    """``I-ACCEPT-UNUSED`` for each ``accept`` that names the code of a warning which stays open: it stands where that warning
    is not accepted. An ``accept`` whose code no open warning has is left alone; a later run may need it. So is one beside a
    value when the open warning is about something else."""
    from .reader import display_path
    accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
    if not accepts:
        return
    entries = {display_path(["physics", name]) for name in doc.data.get("physics") or {}}
    noted = {d.path for d in doc.diagnostics if d.code == "I-ACCEPT-UNUSED"}

    def within(path, place):
        return path == place or path.startswith((f"{place}.", f"{place}["))
    for place, reasons in accepts.items():
        for code, reason in reasons.items():
            path = f"{place}.accept.{code}"
            still = next((d for d in doc.diagnostics if d.code == code and d.acknowledged is None
                          and (place in entries or within(d.path, place)
                               # on the geometry for a warning that the run raised elsewhere, such as on the mesh
                               or within(place, "geometry") and not within(d.path, "geometry"))), None)
            given = set(reason.values()) if isinstance(reason, dict) else {reason}
            heard = any(d.code == code and d.acknowledged in given
                        and (place in entries or within(d.path, place))
                        for d in doc.diagnostics)
            if still is None or heard or path in noted:
                continue
            others = sorted(entries - {place})
            if any(within(still.path, entry) for entry in entries):
                others = [entry for entry in others if within(still.path, entry)]
            if others:
                where = " or ".join(f"{entry}.accept" for entry in others)
                how = f"write it beside that value, or in {where} when the run raised it"
            elif is_engine_code(code):
                how = "name that warning by its class or by a part of its text"
            else:
                how = "write it beside that value"
            doc.diagnostics.append(Diagnostic("I-ACCEPT-UNUSED", path, (
                f"{code} at {still.path or 'the document'} stays open, because this accept does not reach it: {how}")))


def exit_code(diagnostics: Iterable[Diagnostic], strict: bool = False) -> int:
    """2 with any error; 3 under ``strict`` with an unacknowledged warning or a strict info; else 0."""
    found = list(diagnostics)
    if any(d.severity == "error" for d in found):
        return 2
    if strict and any((d.severity == "warning" and d.acknowledged is None) or d.code in STRICT_INFOS
                      for d in found):
        return 3
    return 0


def unacknowledged_warnings(*lists: Iterable[Diagnostic]) -> list[Diagnostic]:
    """The warnings nobody has acknowledged, each once, over one or more diagnostic lists (a run can
    add its warnings to the document it was given, to its result's own copy, or to both)."""
    found = {}
    for diagnostics in lists:
        for d in diagnostics:
            if d.severity == "warning" and d.acknowledged is None:
                found.setdefault((d.code, d.path, d.message), d)
    return list(found.values())


def summary_warnings(summary: dict) -> list[str]:
    """The codes of the unacknowledged warnings in a run's ``summary.json`` data, sorted, each once."""
    return sorted({d["code"] for d in summary.get("diagnostics") or ()
                   if d.get("severity") == "warning" and d.get("acknowledged") is None})


def count_codes(lists: Iterable[Iterable[str]]) -> dict[str, int]:
    """``{code: in how many of the lists it is}``, sorted by code."""
    counts = Counter(code for codes in lists for code in set(codes))
    return dict(sorted(counts.items()))


def render_text(diagnostics: Iterable[Diagnostic]) -> str:
    """Every diagnostic as physmat prints it, with its acknowledgement."""
    blocks = []
    for d in diagnostics:
        text = str(d)
        if d.acknowledged is not None:
            text += f"\n  Acknowledged: {d.acknowledged}"
        blocks.append(text)
    return "\n".join(blocks)


def render_json(diagnostics: Iterable[Diagnostic]) -> str:
    return json.dumps([d.as_dict() for d in diagnostics], indent=2, ensure_ascii=False)
