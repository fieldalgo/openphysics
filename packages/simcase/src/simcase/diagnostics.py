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
from typing import Iterable

from physmat.units import DIAGNOSTIC_CODES, Diagnostic

__all__ = ["CodedError", "DocumentError", "DiagnosticList", "contract", "acknowledge", "forget",
           "from_exception", "exit_code", "render_text", "render_json", "error_lines"]

#: an info diagnostic that ``--strict`` refuses like a warning (answer 3.8)
STRICT_INFOS = frozenset({"I-DATUM-ASSUMED"})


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


#: the last step of a dotted path: ``.key``, ``[3]`` or ``["a key"]``
_LAST_STEP = re.compile(r'(?:\.[^.\[\]"]+|\[\d+\]|\["[^"]*"\])$')


def _accepting_place(tree, accepts, diagnostic: Diagnostic, reason=None) -> str | None:
    """The first block whose ``accept`` names the diagnostic's code (with ``reason``, when one is given): the value at its path,
    the blocks that hold it, ``mesh.element_size`` for any path in ``mesh``, then the physics entries."""
    path, places = diagnostic.path, []
    while path:
        places.append(path)
        path, found = _LAST_STEP.subn("", path)
        if not found:
            break
    if diagnostic.path.startswith("mesh."):
        places.append("mesh.element_size")
    places += [f"physics.{name}" for name in (tree.get("physics") or {})]
    for place in places:
        given = (accepts.get(place) or {}).get(diagnostic.code)
        if given is not None and reason in (None, given):
            return place
    return None


def found_by_run(doc, diagnostic: Diagnostic) -> Diagnostic:
    """A diagnostic that a mesh or a solve found, acknowledged when an ``accept`` of the document names its code: beside the
    value at its path, in a block that holds it, beside ``mesh.element_size`` for any path in ``mesh``, or in the physics
    entry, which takes every code of its run."""
    return _found_under(doc.data, getattr(getattr(doc, "_resolution", None), "accepts", None) or {}, diagnostic)


def _found_under(tree, accepts, diagnostic: Diagnostic) -> Diagnostic:
    if diagnostic.severity == "error" or not accepts:
        return diagnostic
    place = _accepting_place(tree, accepts, diagnostic)
    return diagnostic if place is None else acknowledge(diagnostic, accepts[place][diagnostic.code])


def note_unused_accepts(doc) -> None:
    """``I-ACCEPT-UNUSED`` for each acknowledgement that no warning of the finished run needed, with what became of its code."""
    accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
    if not accepts:
        return
    covered, open_ = {}, {}                         # code: the places that cover it; code: the path of one that stands
    for one in (doc, *(getattr(doc, "views", None) or {}).values()):
        for d in one.diagnostics:
            if d.acknowledged is None:
                open_.setdefault(d.code, d.path)
            else:
                covered.setdefault(d.code, set()).add(_accepting_place(doc.data, accepts, d, d.acknowledged))
    for place, reasons in accepts.items():
        for code in reasons:
            path = f"{place}.accept.{code}"
            if place in covered.get(code, ()) or any(d.path == path for d in doc.diagnostics):
                continue
            if code in open_:
                said = f"{code} was raised at {open_[code]}, which this accept does not reach: write it beside that value"
            elif code in covered:
                others = " and ".join(sorted(p for p in covered[code] if p))
                said = f"{code} was already acknowledged{f' at {others}' if others else ''}; this acknowledgement can be removed"
            else:
                said = f"the run raised no {code}; this acknowledgement can be removed"
            doc.diagnostics.append(Diagnostic("I-ACCEPT-UNUSED", path, said))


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
    """An append-only list of diagnostics. There is no way to remove or replace an entry. The list of a document that was read
    (``accepted_by``) acknowledges what its mesh or solve appends where an ``accept`` names it (``found_by_run``)."""

    __slots__ = ("_items", "_accepting")

    def __init__(self, items: Iterable[Diagnostic] = ()):
        self._accepting = None
        self._items: list[Diagnostic] = []
        self.extend(items)

    def append(self, diagnostic: Diagnostic) -> None:
        if not isinstance(diagnostic, Diagnostic):
            raise TypeError("a diagnostic is a physmat.units.Diagnostic")
        if diagnostic.code not in DIAGNOSTIC_CODES:
            raise ValueError(f"unknown diagnostic code {diagnostic.code!r}")
        if self._accepting is not None and diagnostic.acknowledged is None:
            diagnostic = _found_under(self._accepting.tree, self._accepting.accepts, diagnostic)
        self._items.append(diagnostic)

    def accepted_by(self, resolution) -> None:
        """From here on, the ``accept`` blocks of ``resolution`` acknowledge what is appended."""
        self._accepting = resolution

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
        other._accepting = self._accepting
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


def exit_code(diagnostics: Iterable[Diagnostic], strict: bool = False) -> int:
    """2 with any error; 3 under ``strict`` with an unacknowledged warning or a strict info; else 0."""
    found = list(diagnostics)
    if any(d.severity == "error" for d in found):
        return 2
    if strict and any((d.severity == "warning" and d.acknowledged is None) or d.code in STRICT_INFOS
                      for d in found):
        return 3
    return 0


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
