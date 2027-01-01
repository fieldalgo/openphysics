# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The sweep of a multiphysics document: one value of one physics entry, several points.

    "study": {"type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.right",
              "values": {"unit": "V", "values": [0.05, 0.1, 0.2]}}

A point is a document: the authored tree with that one value replaced (``sweep.sweep_point``) and the
study ``single``, with the accepted loops of the sweep. ``check`` reads every point when the document is
read, so a value a physics refuses is found before anything is solved. ``run`` gives each point to
``multiphysics.run``; no solve is written here.

The physics that the swept value does not reach through the couplings are solved at the first point
and their answer is used again: their single-physics view is the same at every point. A point that fails
in its solve is recorded as ``refused`` and the next one runs; the words ``done``, ``refused`` and
``cancelled`` are those of a CAD sweep.
"""

from __future__ import annotations

import csv
import dataclasses
import io
import math
import os
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from physmat import units
from physmat.units import Diagnostic

from .diagnostics import DocumentError

__all__ = ["MAX_POINTS", "MultiphysicsSweepResult", "check", "is_sweep", "run"]

#: the most points of one sweep: every point's document is read before the first one is solved
MAX_POINTS = 1000
#: a tagged list of a physics' summary with more numbers than this is a field or a long list, not a value
#: for the table of points
LISTED = 16
#: what a failed point raises; anything else (a defect, no memory, an interrupt) ends the sweep
REFUSED = (ValueError, RuntimeError)
#: kinds of RuntimeError that say that the program is at fault, not the point
_DEFECTS = (NotImplementedError, RecursionError)
#: the blocks of a physics' summary that repeat its inputs or say how it ran
_NOT_ANSWERS = frozenset({"resolved_inputs", "materials", "timing", "diagnostics", "defaults_applied", "study"})


def is_sweep(study) -> bool:
    return isinstance(study, dict) and study.get("type") == "sweep"


# -- reading --------------------------------------------------------------------------------------

def _single(tree: dict) -> dict:
    """The tree with a single study; its accepted loops stay."""
    study = {"type": "single"}
    if "loops" in tree["study"]:
        study["loops"] = tree["study"]["loops"]
    return {**tree, "study": study}


def _swept(base: dict, parameter: str):
    """``(the authored value, its slot)`` of the swept leaf, or None when it is not one quantity."""
    from .registry import kind_of_type
    from .slots import table_for
    from .sweep import _leaf, _spellings, component_slot
    try:
        holder, key = _leaf(base, parameter)
    except DocumentError:
        return None
    keys = _spellings(base, parameter)[0]
    component = component_slot(base, keys)
    if component is not None:
        return holder[key], component
    table = table_for(kind_of_type(base["physics"][keys[1]]["type"]))
    found = table.match(keys, base) or table.match(keys[:-1], base)      # the value of {"value", "accept"}
    return holder[key], found[0]


def _not_swept(base: dict, parameter: str) -> str:
    """Why ``parameter`` is not a value a sweep can vary."""
    from .sweep import _MISSING, _lookup, _spellings, component_words
    words = component_words(base, parameter)
    if words is not None:
        return words
    readings = _spellings(base, parameter)
    written = _lookup(base, readings[0]) if readings else _MISSING
    if isinstance(written, dict) and "accept" in written and "value" in written:
        if _swept(base, parameter + ".value") is not None:
            return f"{parameter!r} is written with its accept; its value is swept as {parameter + '.value'!r}"
        entry = f"physics.{readings[0][1]}.accept"
        return (f"{parameter!r} is written with its accept, and a value under a name cannot be swept in that form; write "
                f"the value alone there and its accept in {entry}")
    return (f"{parameter!r} is not one quantity of a physics entry; a multiphysics sweep varies one value under "
            "physics.<name>.")


def _values(study: dict, leaf, slot, checks, result):
    """``(the SI values, the values as a point writes them)``, or None (reported)."""
    from .sweep import sweep_values
    where, values = ["study", "values"], study["values"]
    quantity = units.quantity(slot["quantity"])
    if not isinstance(values, (list, dict)):
        checks.add("E-VALUE-FORM", where, "study.values is a tagged array or a list")
        return None
    if not quantity.bare and (isinstance(values, list) or "unit" not in values):
        checks.add("E-UNIT-MISSING", where, f"study.values of {study['parameter']} ({quantity.name}) have one unit, written "
                                            "once beside the numbers and not in each value: write "
                                            f'{{"unit": "{quantity.menu[0]}", "values": [1, 2]}}')
        return None
    data = values if isinstance(values, dict) else {"values": values}
    converted = units.convert_array(data, quantity.name, path="study.values")
    for d in converted.diagnostics:                    # point k is study.values[k], whichever form the list has
        checks.diagnostics.append(dataclasses.replace(d, path=d.path.replace("study.values.values[", "study.values[")))
    if not converted.ok:
        return None
    if len(converted.entries) > MAX_POINTS:
        checks.add("E-VALUE-FORM", where, f"a multiphysics sweep has at most {MAX_POINTS:,} points; "
                                          f"{len(converted.entries):,} values were given")
        return None
    try:
        written = sweep_values(data, base=leaf)
    except DocumentError as exc:                       # no value, or one value twice
        checks.add(exc.code, f"study.{exc.path}", str(exc))
        return None
    count = quantity.kind == "count"
    si = [int(e.exact) if count else e.value for e in converted.entries]
    if count:
        written = [int(w) for w in written]
    for i, (value, entry) in enumerate(zip(si, converted.entries)):
        path = f"study.values[{i}]"
        result.exact[path] = entry.exact
        result.inputs[path] = {"authored": data["values"][i], "value": value, "unit": quantity.unit}
    return si, written


def check(tree: dict, result, checks) -> None:
    """The sweep of a document whose physics, couplings and loops are already accepted: the swept leaf, its
    values, and the document of every point. What a point's reading finds is added once per code and path."""
    from .schema import Document
    from .sweep import sweep_point
    study, base = tree["study"], _single(tree)
    parameter = study["parameter"]
    found = _swept(base, parameter)
    if found is None:
        checks.add("E-CONTRACT", ["study", "parameter"], _not_swept(base, parameter))
        return
    read = _values(study, *found, checks, result)
    if read is None:
        return
    si, written = read
    for i, value in enumerate(written):
        where = f"study.values[{i}]"
        try:
            point = Document.from_dict(sweep_point(base, parameter, value, check=False))
        except DocumentError as exc:
            for d in exc.diagnostics:
                if d.severity == "error":
                    checks.diagnostics.append(dataclasses.replace(
                        d, path=where, message=f"point {i} ({value}): {d.message}", suggestions=(), fix=None))
            continue
        _told(checks.diagnostics, i, value, point.diagnostics)
    unit = units.quantity(found[1]["quantity"]).unit
    result.si["study"] = {"type": "sweep", "parameter": parameter, "values": si,
                          **({"loops": study["loops"]} if "loops" in study else {})}
    result.sweep_points = {"written": written, "unit": unit}
    reached = _reached(tree, parameter)
    for name in reached:
        if tree["physics"][name]["type"] == "em.modes2d":
            checks.add("I-MODES-NOT-MATCHED", ["physics", name],
                       f"the modes of {name} are not matched between the points of the sweep: each point lists its "
                       "modes in its own order, so one place in the list can be another mode at another point")


def _told(into, index: int, value, found) -> None:
    """Add what a point was told (warnings and notes) to the sweep's list, once per code and path."""
    seen = {(d.code, d.path) for d in into}
    for d in found:
        if d.severity != "error" and (d.code, d.path) not in seen:
            into.append(dataclasses.replace(d, message=f"point {index} ({value}): {d.message}"))
            seen.add((d.code, d.path))


def _reached(tree: dict, parameter: str) -> list[str]:
    """The physics whose answer can change with the swept value: its own entry and all that its outputs
    reach through the couplings."""
    from .sweep import _spellings
    reached, more = set(), [_spellings(_single(tree), parameter)[0][1]]
    while more:
        name = more.pop()
        if name not in reached:
            reached.add(name)
            more += [c["to"].split(".", 1)[0] for c in (tree.get("couplings") or {}).values()
                     if c["from"].split(".", 1)[0] == name]
    return [name for name in tree["physics"] if name in reached]


# -- running --------------------------------------------------------------------------------------

def run(doc, verbose: bool = True, *, on_event=None, on_result=None, outdir=None) -> "MultiphysicsSweepResult":
    """Solve every point of a validated multiphysics sweep, in the order of ``study.values``.

    With ``outdir`` (a folder that does not exist yet) each point is saved as it ends and its fields are let
    go, and ``summary.json`` is written again after every point, so a sweep that is ended keeps what it
    finished. Without it the result holds every point's result until ``save``. ``on_event`` gets
    ``point_started`` and ``point_finished`` around the events of each point's run."""
    from . import multiphysics
    from .engine_warnings import _HOOK, collecting, save
    from .schema import Document
    from .sweep import sweep_point
    from .thermal import require_fresh_output
    base, parameter = _single(doc.data), doc.si["study"]["parameter"]
    written, unit = doc._resolution.sweep_points["written"], doc._resolution.sweep_points["unit"]
    reached = _reached(doc.data, parameter)
    kept = {"names": frozenset(doc.si["physics"]) - set(reached), "groups": {}}
    emit = on_event if on_event is not None else (lambda event: None)
    result = MultiphysicsSweepResult(doc, parameter, unit, [
        {"authored": w if isinstance(w, str) else doc._resolution.inputs[f"study.values[{i}]"]["authored"],
         "value": v, "unit": unit, "status": "cancelled"}
        for i, (w, v) in enumerate(zip(written, doc.si["study"]["values"]))])
    count, raised = len(written), []

    def watched(callback):
        """``callback``, whose own exception is no refusal of a point: it ends the sweep."""
        def call(*arguments):
            try:
                return callback(*arguments)
            except BaseException as exc:
                raised.append(exc)
                raise
        return callback and call

    def say(text):
        result.log.append(text)
        if verbose:
            print(text)

    if outdir is not None:
        outdir = Path(outdir)
        require_fresh_output(outdir)
        outdir.mkdir(parents=True)
        result._write(outdir)
    say(f"multiphysics sweep: {doc.si.get('name', 'untitled')}, {parameter} at {count} points")
    try:
        for i, value in enumerate(written):
            entry, started = result.points[i], time.perf_counter()
            emit({"event": "point_started", "point": i, "points": count})
            say(f"point {i} of {count}: {value}")
            point = Document.from_dict(sweep_point(base, parameter, value, check=False))
            before = {name for group in kept["groups"] for name in group}
            # what a point is told is kept in its own document and passed on by _told, which names the point
            _HOOK.open(lambda *warning: None)
            try:
                with collecting(point):
                    solved = multiphysics.run(point, verbose, on_event=watched(on_event), on_result=watched(on_result),
                                             _kept=kept)
            except REFUSED as exc:
                if raised or isinstance(exc, _DEFECTS):
                    raise
                entry.update(status="refused", code=getattr(exc, "code", None), path=getattr(exc, "path", None),
                             message=str(exc))
                say(f"point {i} refused: {exc}")
            else:
                if outdir is not None:                 # a point that cannot be saved ends the sweep
                    partial = outdir / (_folder(i) + ".partial")
                    save(solved, point, partial)
                    partial.rename(outdir / _folder(i))      # so that a folder point_<i> is a whole result
                entry.update(status="done", folder=_folder(i),
                             reused=[n for n in doc.si["physics"] if n in before], summary=_answers(solved))
                if outdir is None:
                    result.results[i] = solved
                del solved
            finally:
                _HOOK.close()
            _told(doc.diagnostics, i, value, point.diagnostics)
            result.timings[i] = time.perf_counter() - started
            emit({"event": "point_finished", "point": i, "points": count, "status": entry["status"],
                  "seconds": result.timings[i]})
            if outdir is not None:
                result._write(outdir)
    except BaseException:
        if outdir is not None:
            try:
                result._write(outdir)
            except OSError:                            # the first failure is the one to tell
                pass
        raise
    result.saved_to = outdir
    return result


def _folder(i: int) -> str:
    return f"point_{i:04d}"


def _answers(solved) -> list:
    """``[name, value, unit]`` of the numbers in the summary of each physics, as ``<physics>/<key>/...``."""
    out = []

    def listed(name, value, unit):
        if isinstance(value, (list, tuple)):
            for i, v in enumerate(value):
                listed(f"{name}/{i}", v, unit)
        elif isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value):
            out.append([name, float(value) if isinstance(value, float) else int(value), unit])   # no numpy number

    def size(value):
        return sum(map(size, value)) if isinstance(value, (list, tuple)) else 1

    def walk(name, block):
        if not isinstance(block, dict):
            return
        if "unit" in block and isinstance(block["unit"], str):
            for key in ("value", "values", "re", "im"):
                if key in block and size(block[key]) <= LISTED:
                    listed(name if key in ("value", "values") else f"{name}/{key}", block[key], block["unit"])
            return
        for key, value in block.items():
            walk(f"{name}/{key}", value)

    for name, one in solved.results.items():
        walk(name, {k: v for k, v in one.summary().items() if k not in _NOT_ANSWERS})
    return out


@dataclass
class MultiphysicsSweepResult:
    """``multiphysics-run-v1`` of a sweep: one entry per point in ``points``, in the order of the values.

    An entry has the ``value`` (SI), its ``unit``, the value as ``authored`` and a ``status``. ``done`` adds the
    ``folder``, the physics ``reused`` from an earlier point and the ``summary`` (``[name, value, unit]``);
    ``refused`` adds ``code``, ``path`` and ``message``; ``cancelled`` is a point that did not end.
    ``results[i]`` is the point's ``MultiphysicsRunResult`` when the sweep ran without ``outdir``."""
    doc: Any
    parameter: str
    unit: str
    points: list
    results: dict = field(default_factory=dict)
    timings: dict = field(default_factory=dict)
    log: list = field(default_factory=list)
    saved_to: Any = None

    @property
    def refused(self) -> list[int]:
        return [i for i, p in enumerate(self.points) if p["status"] == "refused"]

    def summary(self) -> dict:
        from . import multiphysics
        doc = self.doc
        edges = multiphysics._edges(doc)
        return {"result": multiphysics.RESULT_FORMAT, "format": multiphysics.ENVELOPE,
                "name": doc.si.get("name", "untitled"), "diagnostics": [d.as_dict() for d in doc.diagnostics],
                "defaults_applied": list(doc.defaults_applied),
                "solve_order": multiphysics.solve_order(list(doc.si["physics"]), edges),
                "complete": all(p["status"] != "cancelled" for p in self.points),
                "study": {"parameter": self.parameter,
                          "values": {"unit": self.unit, "values": [p["value"] for p in self.points]},
                          "points": [dict(p) for p in self.points]},
                "timing": {"points": [{"value": self.timings[i], "unit": "s"} if i in self.timings else None
                                      for i in range(len(self.points))]}}

    def table(self) -> str:
        """``sweep.csv``: the value, the status, the code and every number of the points' summaries."""
        names = list(dict.fromkeys((n, u) for p in self.points for n, _, u in p.get("summary", ())))

        def head(name, unit):
            return name if unit == "1" else f"{name} [{unit}]"
        out = io.StringIO()
        rows = csv.writer(out, lineterminator="\n")
        rows.writerow([head("value", self.unit), "status", "code", *(head(*n) for n in names)])
        for p in self.points:
            numbers = {(n, u): v for n, v, u in p.get("summary", ())}
            rows.writerow([repr(p["value"]), p["status"], p.get("code") or "",
                           *(repr(numbers[n]) if n in numbers else "" for n in names)])
        return out.getvalue()

    def save(self, outdir) -> Path:
        """Write the sweep to a folder that does not exist yet: nothing of an earlier sweep can then be taken for
        a point of this one. A sweep that ran with this ``outdir`` is already there."""
        from .engine_warnings import save
        from .thermal import require_fresh_output
        outdir = Path(outdir)
        if self.saved_to is not None:
            if outdir.resolve() == self.saved_to.resolve():
                return outdir
            raise ValueError(f"this sweep was saved point by point in {self.saved_to}; its fields are not in memory")
        require_fresh_output(outdir)
        outdir.mkdir(parents=True)
        for i, solved in self.results.items():
            save(solved, solved.doc, outdir / _folder(i))
        self._write(outdir)
        return outdir

    def _write(self, outdir: Path) -> None:
        from . import results_common
        results_common.write_model_json(self.doc, outdir / "model.json")
        for name, text in (("log.txt", "\n".join(self.log) + "\n"), ("sweep.csv", self.table()),
                           ("summary.json", results_common.dumps_summary(self.summary()))):
            new = outdir / (name + ".new")             # a reader never sees half a file
            new.write_text(text, encoding="utf-8")
            os.replace(new, outdir / name)
