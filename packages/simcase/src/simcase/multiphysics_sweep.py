# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The sweep of a multiphysics document: one value of one physics entry or of one material, several points.

    "study": {"type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.right",
              "values": {"unit": "V", "values": [0.05, 0.1, 0.2]}}

A point is a document: the authored tree with that one value replaced (``sweep.sweep_point``) and the
study ``single``, with the accepted loops of the sweep. ``check`` reads every point when the document is
read, so a value a physics refuses is found before anything is solved. ``run`` gives each point to
``multiphysics.run``; no solve is written here.

The physics that the swept value does not reach through the couplings are solved at the first point
and their answer is used again: their single-physics view is the same at every point. Inside a physics that is
solved again, a mesh or a flow whose every input is the same as at the last point is used again (``_solve_store``).
A point that fails
in its solve is recorded as ``refused`` and the next one runs; the words ``done``, ``refused`` and
``cancelled`` are those of a CAD sweep.
"""

from __future__ import annotations

import csv
import dataclasses
import gc
import io
import math
import os
import pickle
import re
import shutil
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from physmat import units
from physmat.units import Diagnostic

import simcase._sweep_folder as _sweep_folder
import simcase.open_files as open_files     # not "from . import": that loads the whole package first, and a worker starts here
from .diagnostics import DocumentError

__all__ = ["MAX_POINTS", "MultiphysicsSweepResult", "check", "is_sweep", "run", "swept_quantity"]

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
    from .sweep import _leaf, _material_slot, _spellings, leaf_slot
    try:
        holder, key = _leaf(base, parameter)
    except DocumentError:
        return None
    keys = _spellings(base, parameter)[0]
    if keys[0] == "materials":
        return (holder[key], _material_slot(base, keys)) if _read_by(base, keys[2]) else None
    if keys[0] != "physics":
        return None
    deep = leaf_slot(base, keys)
    if deep is not None:
        return holder[key], deep
    table = table_for(kind_of_type(base["physics"][keys[1]]["type"]))
    found = table.match(keys, base) or table.match(keys[:-1], base)      # the value of {"value", "accept"}
    return holder[key], found[0]


def _read_by(tree: dict, name: str) -> list[str]:
    """The physics entries whose type reads the material property ``name``."""
    from .registry import kind_of_type
    from .slots import table_for

    def reads(entry):
        kind = kind_of_type(entry["type"]) if isinstance(entry, dict) and isinstance(entry.get("type"), str) else None
        return () if kind is None else (table_for(kind).policy().get("reads") or {}).get(entry["type"], ())
    physics = tree.get("physics")
    return [n for n, entry in physics.items() if name in reads(entry)] if isinstance(physics, dict) else []


def _material_words(base: dict, parameter: str) -> str:
    """Why ``parameter``, under ``materials``, is not a value a sweep can vary."""
    from .multiphysics import THERMO_OPTIC_KEYS
    from .sweep import _leaf, _spellings
    readings = _spellings(base, parameter)
    if not readings:
        return f"{parameter!r} names no value of this document's materials; a sweep names materials.<name>.<property>"
    if len(readings[0]) == 3 and readings[0][2] in THERMO_OPTIC_KEYS:
        return f"{parameter!r} belongs to the temperature's effect on the modes, which a sweep does not vary"
    try:
        _leaf(base, parameter)
    except DocumentError as exc:
        return str(exc)
    return f"{parameter!r} is read by no physics of this document, so every point would be the same"


def swept_quantity(tree: dict, parameter: str):
    """``(the authored value, the name of its quantity)`` when ``parameter`` of a multiphysics document's tree is a value
    that a sweep can vary, else None. The tree's own study is not read."""
    found = _swept(_single({**tree, "study": tree.get("study") or {}}), parameter)
    return None if found is None else (found[0], found[1]["quantity"])


def _not_swept(base: dict, parameter: str) -> str:
    """Why ``parameter`` is not a value a sweep can vary."""
    from .sweep import _MISSING, _lookup, _spellings, component_words
    if re.match(r"materials[.\[]", parameter):
        return _material_words(base, parameter)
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
            "physics.<name> or one property of a material (materials.<name>.<property>).")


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
    """The physics whose answer can change with the swept value: its own entry, or those whose view has the material's
    property, and all that their outputs reach through the couplings."""
    from .multiphysics import _view_tree
    from .registry import kind_of_type
    from .sweep import _spellings
    base = _single(tree)
    keys = _spellings(base, parameter)[0]
    if keys[0] == "materials":
        views = {n: _view_tree(base, n, kind_of_type(entry["type"])) for n, entry in base["physics"].items()}
        more = [n for n, view in views.items() if keys[2] in view["materials"][keys[1]]]
    else:
        more = [keys[1]]
    reached = set()
    while more:
        name = more.pop()
        if name not in reached:
            reached.add(name)
            more += [c["to"].split(".", 1)[0] for c in (tree.get("couplings") or {}).values()
                     if c["from"].split(".", 1)[0] == name]
    return [name for name in tree["physics"] if name in reached]


# -- running --------------------------------------------------------------------------------------

def run(doc, verbose: bool = True, *, on_event=None, on_result=None, outdir=None,
        workers=None, resume=False, _begun=None) -> "MultiphysicsSweepResult":
    """Solve every point of a validated multiphysics sweep, in the order of ``study.values``.

    With ``outdir`` (a folder that does not exist yet) each point is saved as it ends and its fields are let
    go, and ``summary.json`` and ``sweep.csv`` are replaced whole after every point, so a sweep that is ended keeps
    what it finished, and a folder ``point_<k>`` is always a whole result. Without it the result holds every
    point's result until ``save``.

    ``workers=N`` (with ``outdir``) solves the points in N processes of ``points.WorkerPool``, one BLAS thread each.
    The first solved point is alone: its peak memory tells how many of the N the available memory can hold.
    A worker that ends without a result has its point solved once more in a new one, and a worker's ``MemoryError``
    has it solved once more there; then the point is ``refused``. Without workers a ``MemoryError`` ends the sweep.

    ``resume=True`` (with ``outdir``) goes on in the folder of a sweep that was ended: the points that are ``done`` or
    ``refused`` there stay as they are and are not solved again, and the others are solved, those among them that were refused
    for lack of memory. The folder is then the one
    that an uninterrupted sweep writes, but for the times and the ``reused`` lists. The document must be the one that the
    folder has as ``model.json`` (ValueError otherwise, and nothing there is changed). That the folder was written by this
    version of simcase, and that no other process works in it, is the caller's to know. A folder that does not exist is a
    new sweep. No event is given for a point that is not solved again.

    ``on_event`` gets one dict per step:

    - ``{"event": "point_started", "point": k, "points": n, "authored": value}``;
    - the events of the point's run (``multiphysics.run``), each with ``"point": k`` added; none with workers;
    - ``{"event": "point_finished", "point": k, "points": n, "status": s, "seconds": t, "entry": {...}}`` with the
      point's entry of ``study.points``, after ``summary.json`` has it;
    - with workers, ``{"event": "points_running", "points": [k, ...]}`` about every second, and
      ``{"event": "workers_reduced", "asked": N, "workers": m, "peak_bytes": p, "available_bytes": a}`` when the
      memory is short.

    An exception that a callback raises ends the sweep and its workers, and is raised again as it is; the points
    that did not finish are ``cancelled``."""
    from .points import check_workers
    from .thermal import require_fresh_output
    workers = check_workers(workers)
    if resume and outdir is None:
        raise ValueError("resume needs outdir: the folder of the sweep that was ended")
    if workers is not None and outdir is None:
        raise ValueError("workers needs outdir: a worker saves its points there and hands over no fields")
    if workers is not None and on_result is not None:
        raise ValueError("on_result is not called with workers: the results are in their processes; read them from outdir")
    sweep, ended = _Sweep(doc, verbose, on_event, None if outdir is None else Path(outdir)), None
    if sweep.outdir is not None:
        if resume and os.path.lexists(sweep.outdir):
            ended = sweep.earlier()
        else:
            require_fresh_output(sweep.outdir)
            sweep.outdir.mkdir(parents=True)
            if _begun is not None:                     # the command line's, before anything else is written there
                _begun(sweep.outdir)
    sweep.say(None, f"multiphysics sweep: {doc.si.get('name', 'untitled')}, {sweep.job['parameter']} at {sweep.count} points")
    if ended:
        sweep.go_on(ended)
    sweep.write()
    try:
        if workers is None:
            sweep.here(on_result)
        else:
            sweep.in_workers(workers)
        sweep.written()
    except BaseException:
        sweep.ended()
        raise
    sweep.result.saved_to = sweep.outdir
    return sweep.result


def left_in(doc, outdir) -> tuple[list[int], dict]:
    """``(the points still to be solved, its summary.json)`` of the folder of an earlier sweep of this document; ValueError
    when it is not that. Nothing is changed."""
    sweep = _Sweep(doc, False, None, Path(outdir))
    summary = sweep.earlier()
    return [i for i, entry in enumerate(summary["study"]["points"]) if sweep.open(i, entry)], summary


class _State:
    """What one process keeps between the points of a sweep: the physics the swept value does not reach
    (``multiphysics._hold``) and the last answer of each stage of a solve (``_solve_store``)."""

    def __init__(self, names):
        from ._solve_store import Store
        self.kept, self.store = {"names": frozenset(names), "groups": {}}, Store()


def _solve_point(job: dict, i: int, state: _State, verbose=False, on_event=None, on_result=None, raised=()):
    """``(what to add to the entry, the point's diagnostics, its result or None)`` of point ``i``. With
    ``job["outdir"]`` the result is saved as ``point_<i>.partial``, which the caller renames. ``raised`` holds what a
    callback raised: that is no refusal of the point."""
    from . import _solve_store, multiphysics
    from .engine_warnings import _HOOK, collecting, save
    from .schema import Document
    from .sweep import sweep_point
    point = Document.from_dict(sweep_point(job["base"], job["parameter"], job["written"][i], check=False))
    before = {name for group in state.kept["groups"] for name in group}
    # what a point is told is kept in its own document and passed on by _told, which names the point
    _HOOK.open(lambda *warning: None)
    try:
        with _solve_store.using(state.store):
            try:
                with collecting(point):
                    solved = multiphysics.run(point, verbose, on_event=on_event, on_result=on_result, _kept=state.kept)
            except REFUSED as exc:
                if raised or isinstance(exc, _DEFECTS):
                    raise
                return ({"status": "refused", "code": getattr(exc, "code", None), "path": getattr(exc, "path", None),
                         "message": str(exc)}, list(point.diagnostics), None)
        if job["outdir"] is not None:                  # a point that cannot be saved ends the sweep
            save(solved, point, Path(job["outdir"]) / (_folder(i) + ".partial"))
        return ({"status": "done", "folder": _folder(i), "reused": [n for n in point.si["physics"] if n in before],
                 "summary": _answers(solved)}, list(point.diagnostics), solved)
    finally:
        _HOOK.close()


class _Sweep:
    """One sweep as it runs: its result, and what its points said, which is put in the order of the points whatever
    order they end in."""

    def __init__(self, doc, verbose, on_event, outdir):
        self.doc, self.verbose, self.on_event, self.outdir = doc, verbose, on_event, outdir
        points, values = doc._resolution.sweep_points, doc.si["study"]["values"]
        written, parameter = points["written"], doc.si["study"]["parameter"]
        self.count = len(written)
        #: what a point is made from, in this process or in a worker
        self.job = {"base": _single(doc.data), "parameter": parameter, "written": written,
                    "outdir": None if outdir is None else str(outdir.resolve()),
                    "still": sorted(set(doc.si["physics"]) - set(_reached(doc.data, parameter)))}
        self.result = MultiphysicsSweepResult(doc, parameter, points["unit"], [
            {"authored": w if isinstance(w, str) else doc._resolution.inputs[f"study.values[{i}]"]["authored"],
             "value": v, "unit": points["unit"], "status": "cancelled"} for i, (w, v) in enumerate(zip(written, values))])
        self.head, self.lines, self.found, self.passed, self.since = [], {}, {}, 0, {}
        self.behind = ()                               # the files that were open in another program at the last write
        #: the points to solve
        self.left = list(range(self.count))

    def earlier(self) -> dict:
        """The summary of an earlier sweep of this document in ``outdir``, or ValueError. Nothing is changed."""
        import json
        from .results_common import dumps
        out, document = self.outdir, self.doc.source_bytes
        try:
            summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
            model = (out / "model.json").read_bytes()
            count = len(summary["study"]["points"])
        except (OSError, ValueError, KeyError, TypeError) as exc:
            raise ValueError(f"{out} is not the folder of a multiphysics sweep that can go on ({type(exc).__name__}: {exc})") from None
        if document is None:
            document = (dumps(self.doc.data, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
            model = model.replace(b"\r\n", b"\n")       # a text file of Windows
        if model != document or count != self.count:
            raise ValueError(f"{out} has the sweep of another document (its model.json differs); choose another folder")
        return summary

    def open(self, i: int, entry: dict) -> bool:
        """Whether point ``i`` of an earlier sweep, with this entry, is still to be solved."""
        if entry["status"] == "done":
            return not (self.outdir / _folder(i) / "summary.json").is_file()
        return entry["status"] != "refused" or MEMORY in entry["message"]      # it can have enough memory now

    def go_on(self, summary: dict) -> None:
        """Take the points that ended from the files of the earlier sweep."""
        import json
        out, times = self.outdir, summary["timing"]["points"]
        for i, entry in enumerate(summary["study"]["points"]):
            if self.open(i, entry):
                continue
            done = entry["status"] == "done"
            self.left.remove(i)
            self.result.points[i].update({k: v for k, v in entry.items() if k not in ("authored", "value", "unit")})
            self.result.timings[i] = times[i]["value"]
            self.say(i, self.point_line(i))
            if done:
                told = json.loads((out / _folder(i) / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
                self.found[i] = [_read_back(d) for d in told]
            else:                                      # a refused point has no folder: what the sweep passed on of it
                self.say(i, f"point {i} refused: {entry['message']}")
                mark = f"point {i} ({self.job['written'][i]}): "
                self.found[i] = [_read_back({**d, "message": d["message"][len(mark):]}) for d in summary["diagnostics"]
                                 if d["message"].startswith(mark) and d["severity"] != "error"]
        for i in self.left:                            # written in part, or whole and not yet in the summary
            left, aside = out / _folder(i), out / (_folder(i) + ".partial")
            if not open_files.remove_tree(left, aside) or aside.exists():
                raise OSError(f"{left} could not be removed, to solve this point again: a file there is open in another program, or "
                              "not writable. Close it there and go on again")
        self.tell()

    def point_line(self, i: int) -> str:
        return f"point {i} of {self.count}: {self.job['written'][i]}"

    def emit(self, event: dict) -> None:
        if self.on_event is not None:
            self.on_event(event)

    def say(self, i, text: str) -> None:
        """A line of the log, at point ``i``'s place or (None) before the points."""
        (self.head if i is None else self.lines.setdefault(i, [])).append(text)
        self.result.log[:] = self.head + [line for k in sorted(self.lines) for line in self.lines[k]]
        if self.verbose:
            print(text)

    def write(self) -> None:
        """The files of the sweep as it is now. One that another program has open keeps its old content until the next
        write, and is waited for once only: a spreadsheet can have it open as long as the sweep runs."""
        if self.outdir is not None:
            self.behind = self.result._write(self.outdir, self.behind)

    def written(self) -> None:
        """At the end: the files that another program has kept open until now, which the sweep did not wait for."""
        if self.behind:
            self.behind = self.result._write(self.outdir)
            if self.behind:
                raise OSError(_behind_words(self.behind, self.outdir))

    def tell(self, last: bool = False) -> None:
        """Pass on what the points were told, up to the first one that has not ended (``last``: of all)."""
        for i in sorted(self.found):
            if i != self.passed and not last:
                break
            _told(self.doc.diagnostics, i, self.job["written"][i], self.found.pop(i))
            self.passed = i + 1

    def started(self, i: int) -> None:
        if i not in self.since:                        # a point that a second worker takes has started already
            self.since[i] = time.perf_counter()
            self.emit({"event": "point_started", "point": i, "points": self.count,
                       "authored": self.result.points[i]["authored"]})
            self.say(i, self.point_line(i))

    def finished(self, i: int, update: dict, found: list, seconds: float) -> None:
        entry = self.result.points[i]
        if update["status"] == "done" and self.outdir is not None:
            # only now, so that a folder point_<i> is a whole result of a point that the summary calls done
            open_files.rename(self.outdir / (_folder(i) + ".partial"), self.outdir / _folder(i))
        entry.update(update)
        if update["status"] == "refused":
            self.say(i, f"point {i} refused: {update['message']}")
        self.found[i], self.result.timings[i] = found, seconds
        self.tell()
        self.write()
        self.emit({"event": "point_finished", "point": i, "points": self.count, "status": entry["status"],
                   "seconds": seconds, "entry": dict(entry)})

    def ended(self) -> None:
        """Leave the files of what finished, whatever ended the sweep: the first failure is the one to tell."""
        self.tell(last=True)
        if self.outdir is not None:
            try:
                self.write()
            except OSError:
                pass

    def here(self, on_result) -> None:
        raised, state = [], _State(self.job["still"])

        def watched(callback):
            """``callback``, whose own exception is no refusal of a point: it ends the sweep."""
            def call(*arguments):
                try:
                    return callback(*arguments)
                except BaseException as exc:
                    raised.append(exc)
                    raise
            return callback and call
        for i in self.left:
            at = time.perf_counter()
            self.started(i)
            inner = self.on_event and (lambda event, i=i: self.on_event({**event, "point": i}))
            update, found, solved = _solve_point(self.job, i, state, self.verbose, watched(inner), watched(on_result), raised)
            if solved is not None and self.outdir is None:
                self.result.results[i] = solved
            del solved
            self.finished(i, update, found, time.perf_counter() - at)

    def in_workers(self, workers: int) -> None:
        from .points import WorkerPool
        token = uuid.uuid4().hex
        measured, waiting = {}, list(self.left)

        def finish(entry):
            i = indices[entry["index"]]
            answer = entry.get("summary") or {}
            # a worker that ended twice, of which the exit code does not tell why, or a point twice without memory
            failed = entry.get("error") or answer.get("no_memory")
            if failed is not None:
                self.finished(i, {"status": "refused", "code": None, "path": None, "message":
                                  f"{failed}; {_memory_words(pool.workers)}"}, [], time.perf_counter() - self.since[i])
                return
            if "ended" in answer:
                raise answer["ended"]
            measured.update(answer["memory"], done=answer["update"]["status"] == "done")
            self.finished(i, answer["update"], answer["found"], answer["seconds"])
        try:
            with WorkerPool(1, "simcase.multiphysics_sweep:_point_in_worker") as pool:
                # one point at a time until one is solved: a refused point may have ended before its memory was taken
                while waiting:
                    alone = not measured.get("done")
                    indices = [waiting.pop(0)] if alone else waiting
                    pool.run([{"token": token, "job": self.job, "index": i} for i in indices], None, finish,
                             started=lambda k: self.started(indices[k]),
                             waiting=lambda ks: self.emit({"event": "points_running", "points": [indices[k] for k in ks]}))
                    if not alone:
                        return
                    if measured.get("done") and waiting:
                        pool.workers = self.fitting(min(workers, len(waiting)), measured)
        finally:                                       # the workers have ended: what one was writing is no point
            for partial in self.outdir.glob("point_*.partial"):
                open_files.clear(partial)

    def fitting(self, workers: int, measured: dict) -> int:
        """How many workers the memory holds, each with the peak that a solved point had."""
        from .available_memory import available_bytes
        available, peak = available_bytes(), measured["peak"]
        if workers == 1:
            return 1
        if available is None or not peak:
            self.say(None, f"{workers} workers; the memory of this machine or of a worker cannot be read, so their number is as asked")
            return workers
        # the worker that is there already holds ``now`` of its own peak
        fit = max(1, min(workers, (available + (measured["now"] or 0)) // peak))
        if fit < workers:
            self.say(None, f"{fit} of {workers} workers: a point took up to {peak / 1e6:,.0f} MB and {available / 1e6:,.0f} MB are available")
            self.emit({"event": "workers_reduced", "asked": workers, "workers": fit, "peak_bytes": peak,
                       "available_bytes": available})
        return fit


def _read_back(told: dict):
    """The ``Diagnostic`` that ``as_dict`` wrote."""
    fix = None if told["fix"] is None else units.Fix(told["fix"])
    return Diagnostic(told["code"], told["path"], told["message"], fix, tuple(units.Suggestion(**s) for s in told["suggestions"]),
                      told["acknowledged"])


#: in the message of a point that was refused for lack of memory
MEMORY = "the memory may have been too small"


def _behind_words(names, outdir) -> str:
    """What is said of the files that another program did not let go."""
    return (f"{', '.join(names)} in {outdir} could not be replaced: open in another program, or not writable. Every point "
            f"that is done is saved; the newest content is in {', '.join(n + '.new' for n in names)} beside it")


def _memory_words(workers: int) -> str:
    """Why a point may have failed beside ``workers - 1`` others, and what to do."""
    if workers == 1:
        return (f"{MEMORY} for this point, which ran alone: solve it with larger elements or on a "
                "computer with more memory")
    return (f"{MEMORY} for {workers} workers at once: sweep this value again with fewer workers, or "
            "without workers")


#: in a worker: the sweep it works for and what it keeps between the points of that sweep
_WORKER: dict = {}


def _point_in_worker(task: dict, max_nodes=None) -> dict:
    """A worker's run of one point: its entry, under ``no_memory`` the words of a point that twice found no memory, or
    under ``ended`` the exception that ends the sweep."""
    from .available_memory import resident_bytes
    from .points import ATTEMPTS
    job, i, started = task["job"], task["index"], time.perf_counter()
    if not _WORKER:
        threading.Thread(target=_end_with_parent, daemon=True).start()
    if _WORKER.get("token") != task["token"]:
        _WORKER.update(token=task["token"], state=_State(job["still"]), held=_sweep_folder.join(job["outdir"]))
    partial = Path(job["outdir"]) / (_folder(i) + ".partial")
    for _ in range(ATTEMPTS):
        if partial.exists():                           # of a worker, or an attempt, that ended on this point
            open_files.patiently(shutil.rmtree, partial)
        try:
            update, found, _solved = _solve_point(job, i, _WORKER["state"])
            del _solved
            break
        except MemoryError as exc:
            failed = f"MemoryError: {exc}" if str(exc) else "MemoryError"
        except Exception as exc:                       # noqa: BLE001 - raised again in the sweep's process
            return {"ended": _portable(exc)}
        _WORKER["state"] = _State(job["still"])        # without what it kept, which takes memory too
        gc.collect()
    else:
        shutil.rmtree(partial, ignore_errors=True)
        return {"no_memory": f"the point ended {ATTEMPTS} times for lack of memory ({failed})"}
    now, peak = resident_bytes()
    return {"update": update, "found": found, "seconds": time.perf_counter() - started, "memory": {"now": now, "peak": peak}}


def _portable(exc: Exception) -> Exception:
    """``exc`` if another process can rebuild it, else a RuntimeError with its words."""
    try:
        if type(pickle.loads(pickle.dumps(exc))) is type(exc):
            return exc
    except Exception:                                  # noqa: BLE001 - any failure means the same
        pass
    return RuntimeError(f"{type(exc).__name__}: {exc}")


def _end_with_parent() -> None:
    """End this worker when the sweep's process ends, also when that was killed in the middle of a point."""
    import multiprocessing
    parent = multiprocessing.parent_process()
    if parent is not None:
        parent.join()
        os._exit(1)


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
        walk(name, {k: v for k, v in (solved._saved.get(name) or one.summary()).items() if k not in _NOT_ANSWERS})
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
        behind = self._write(outdir)
        if behind:
            raise OSError(_behind_words(behind, outdir))
        return outdir

    def _write(self, outdir: Path, open_before=()) -> tuple:
        """Write the sweep's own files; the names of those that another program has open, whose new content stays beside
        them as ``<name>.new``. One that was ``open_before`` is not waited for."""
        from . import results_common
        behind = []
        if not (outdir / "model.json").exists():       # whole or not there: a sweep that goes on is known by it
            results_common.write_model_json(self.doc, outdir / "model.json.new")
            open_files.replace(outdir / "model.json.new", outdir / "model.json")
        for name, text in (("log.txt", "\n".join(self.log) + "\n"), ("sweep.csv", self.table()),
                           ("summary.json", results_common.dumps_summary(self.summary()))):
            new = outdir / (name + ".new")             # a reader never sees half a file
            new.write_text(text, encoding="utf-8")
            try:
                open_files.replace(new, outdir / name, () if name in open_before else open_files.WAITS)
            except PermissionError:
                behind.append(name)
        return tuple(behind)
