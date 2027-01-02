# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's sweep page: ``GET /sweep`` and ``/api/sweep/...``, the sweep of a multiphysics document.

The page solves a document with physics joined by couplings at several values of one quantity. It computes nothing
itself: a run is one ``simcase.multiphysics.run(doc, outdir=...)`` in a **spawn child process**, the call ``simcase
run`` makes, and every number shown is read from the files that call writes (``summary.json``, ``sweep.csv``, a folder
``point_<k>`` for each solved point). So a point solved here and one solved by ``simcase run`` have the same files.

The document travels as its **text**, and the run solves those bytes. ``POST /api/sweep/write`` writes the study of a
sweep into a text: the values (a list, or a range with its ends and the number of points) go through
``simcase.sweep_values``, and every other number of the document keeps its digits.

Runs are kept on this computer, so they outlive the page and the server:

- **Where.** ``OPENPHYSICS_STUDIO_SWEEPS``, otherwise ``openphysics/sweeps`` under ``$XDG_CACHE_HOME`` or ``~/.cache``
  (``%LOCALAPPDATA%`` on Windows). A run's folder has ``run.json`` (its state), ``document.json`` (the text that was
  solved), ``held`` and ``result`` (what ``simcase run`` would write).
- **Several points at once.** ``workers`` is that of ``simcase run --workers``: the engine solves the points in processes of its
  own and starts only as many as the memory holds. Without it the points are solved one after another.
- **The distributions** of a solved point are drawn from its files (``sweep_maps``).
- **Stop** ends the process; with workers it is first asked to end them. The engine replaces ``summary.json`` and ``sweep.csv`` whole after every point, and a folder
  ``point_<k>`` is a whole point, so the points that ended before the stop stay.
- **A server that is gone.** The child watches its parent and ends with it. It holds a lock on ``held`` while it lives: a
  run that says ``running`` and whose lock is free was interrupted, and its solved points are shown.
- **Going on.** ``resume`` solves the points that a run left, in the same folder (``multiphysics.run(..., resume=True)``), with the
  simcase that solved the others: run.json has its version.
- **How many.** One sweep runs at a time. The newest ``MAX_KEPT`` are kept; a run that another server is solving is
  never removed.
"""
from __future__ import annotations

import atexit
import json
import multiprocessing
import ntpath
import os
import re
import shutil
import tempfile
import threading
import time
import uuid
import zipfile
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path

from fastapi import APIRouter, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse, Response
from starlette.background import BackgroundTask

from physmat import units
from simcase import (Document, DocumentError, __version__, available_bytes, examples, multiphysics, open_files, reader,
                     resident_bytes, sweep_values, swept_quantity)

from . import limits
from . import sweep_maps
from .bodies import USER_FACING, diagnostics as coded, exact_json, unexpected
from .child_end import receive
from .child_end import stop as end_process

router = APIRouter()
STATIC = Path(__file__).parent / "static"
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
# The page loads only its own files: no inline script or style, no other origin.
PAGE_POLICY = ("default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self'; "
               "connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
#: the page reads and solves at most this many points: the document of every point is read before the first is solved
MAX_POINTS = 200
MAX_KEPT = 4
#: a run's folder younger than this may not have its lock yet (s)
STARTING = 60.0
#: how long a run tries to take its lock while another server looks at it (s)
LOOKING = 10.0
FOLDER = "OPENPHYSICS_STUDIO_SWEEPS"
RUN_ID = re.compile(r"sw-[0-9]{14}-[0-9a-f]{6}")
#: a folder whose path has more characters than this leaves too few of Windows's 260 for a run's files
LONG = 150
#: before the name of a run that is being removed: no run any more, and removed again later when a file was in use
REMOVED = "removed-"
POINT = re.compile(r"point_[0-9]{4,}")
BUSY = "A sweep is running; wait for it to finish or stop it."
#: seconds that a run with workers has to end them when it is asked to stop, before its process is ended
ASKED = 3.0
#: why the points that a run left are not solved in its folder
GOING_ON = {
    "running": "This sweep is running.",
    "complete": "Every point of this sweep has ended; there is nothing left to solve.",
    "version": "This sweep was solved by another version of simcase. Its other points could differ from those solved now: solve all "
               "points again.",
    "document": "The files of this sweep are of two documents: solve all points again.",
}
UNKNOWN = "There is no such sweep on this computer; it may have been removed."
#: what the engine says in the message of a point that was refused for lack of memory: such a point is solved again
MEMORY = "the memory may have been too small"
IN_USE = "A file of this sweep is open in another program; close it there and remove the sweep again. Nothing was removed."
IN_USE_ON = "A file of this sweep is open in another program; close it there and go on again. Every solved point is kept."
ENDED = "The sweep's process ended without a result; the points solved before that are kept."
#: the shipped documents the page offers, each with a sweep written into it
EXAMPLES = (
    ("bar", "multiphysics_joule_thermoelastic_bar3d", "physics.dc.prescribed_electric_potential.left", "V", ("0.05", "0.1", "0.2")),
    ("slab", "multiphysics_heated_slab", "physics.heat1.prescribed_temperature.top", "K", ("310", "320", "330", "340", "350")),
    ("strip", "multiphysics_joule_thermoelastic_strip", "physics.dc.prescribed_electric_potential.right", "V",
     ("0.05", "0.1", "0.15", "0.2")),
    ("plate", "multiphysics_cold_plate3d", 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]', "m/s",
     ("0.1", "0.2", "0.4")),
)


class Refused(Exception):
    def __init__(self, status, message, found=(), **more):
        super().__init__(message)
        self.status, self.message, self.found, self.more = status, message, list(found), more

    def body(self) -> dict:
        return {"detail": self.message, "diagnostics": coded(self.found), **self.more}


# ----------------------------------------------------------------------------- the document

def read_text(text) -> dict:
    """The tree of a document's text, with its digits, or ``Refused`` in the reader's words."""
    if not isinstance(text, str):
        raise Refused(400, "text: the document is sent as its JSON text")
    tree, found = reader.parse(text.encode("utf-8"))
    if tree is None or found or not isinstance(tree, dict):
        said = "; ".join(d.message for d in found) or "a document is a JSON object"
        raise Refused(400, f"the document is not readable JSON: {said}", found)
    bound = limits.feature_count_refusal(tree) or limits.shape_count_refusal(tree)
    if bound is not None:
        raise Refused(400, bound[1])
    return tree


def joined(tree: dict) -> dict:
    """``{"ok": True}`` for a multiphysics document; otherwise why this page does not solve it (``reason``)."""
    if tree.get("openphysics") == multiphysics.ENVELOPE:
        return {"ok": True}
    physics = tree.get("physics") if isinstance(tree.get("physics"), dict) else {}
    types = [p.get("type") for p in physics.values() if isinstance(p, dict)]
    return {"ok": False, "reason": "modes" if types == ["em.modes2d"] else "single"}


def _leaves(tree: dict) -> list[list]:
    """The keys of every text and number of the physics entries and of the materials, in the document's order."""
    out = []

    def walk(node, keys):
        if isinstance(node, dict):
            for key, value in node.items():
                if key not in ("type", "accept"):
                    walk(value, [*keys, key])
        elif isinstance(node, list):
            for i, value in enumerate(node):
                walk(value, [*keys, i])
        elif isinstance(node, (str, int, float, Decimal)) and not isinstance(node, bool):
            out.append(keys)
    for part in ("physics", "materials"):
        entries = tree.get(part)
        for name, entry in entries.items() if isinstance(entries, dict) else ():
            walk(entry, [part, name])
    return out


def _plain(value):
    return value if isinstance(value, str) else str(value)


def parameters(tree: dict) -> list[dict]:
    """The quantities a sweep of this document can vary: path, the physics or the material it is of, value as
    written and units. Which values those are is the engine's to say (``swept_quantity``)."""
    base, out = {**tree, "study": {"type": "single"}}, []
    for keys in _leaves(tree):
        path = reader.display_path(keys)
        try:
            found = swept_quantity(base, path)
        except (DocumentError, LookupError, TypeError, ValueError, AttributeError):   # no single value, or a tree of the wrong shape
            continue
        if found is None:
            continue
        value, quantity = found[0], units.quantity(found[1])
        written = units.normalize(value).rpartition(" ")[2] if isinstance(value, str) and " " in value else None
        out.append({"path": path, "part": keys[0], "of": keys[1], "name": reader.display_path(keys[2:]), "value": _plain(value),
                    "quantity": quantity.name, "units": [] if quantity.bare else list(quantity.menu),
                    "unit": None if quantity.bare else written if written in quantity.menu else quantity.menu[0]})
    return out


def written_values(tree: dict):
    """``{parameter, unit, values}`` of the document's sweep with the values as texts, or None."""
    study = tree.get("study")
    if not isinstance(study, dict) or study.get("type") != "sweep":
        return None
    values = study.get("values")
    unit = values.get("unit") if isinstance(values, dict) else None
    listed = values.get("values") if isinstance(values, dict) else values
    return {"parameter": _plain(study.get("parameter", "")), "unit": unit,
            "values": [_plain(v) for v in listed] if isinstance(listed, list) else []}


def check(text) -> dict:
    """What the page shows of a document: whether it is one to sweep, its quantities, its sweep, and the reader's
    diagnostics, those of every point among them."""
    tree = read_text(text)
    kind = joined(tree)
    out = {"ok": False, "name": _plain(tree.get("name") or ""), "joined": kind, "parameters": [], "sweep": None,
           "diagnostics": [], "points": []}
    if not kind["ok"]:
        return out
    out["parameters"], out["sweep"], out["save_fields"] = parameters(tree), written_values(tree), saves_fields(tree)
    count = len(out["sweep"]["values"]) if out["sweep"] else 0
    if count > MAX_POINTS:
        out["too_many"] = {"points": count, "limit": MAX_POINTS}
        return out
    doc, found = reader.check(tree)
    out["diagnostics"] = coded(found)
    if doc is not None and out["sweep"] is not None:
        out["ok"], out["points"] = True, [_plain(w) for w in doc._resolution.sweep_points["written"]]
    return out


def _values_refusal(exc: DocumentError, given: list | None) -> Refused:
    """A refusal of ``sweep_values``, with the place of the value it is about."""
    at = re.search(r"\[(\d+)\]", getattr(exc, "path", None) or "")
    index = int(at.group(1)) if at else None
    return Refused(400, str(exc), index=index, value=given[index] if given and index is not None and index < len(given) else None)


def write(body: dict) -> dict:
    """``{"text", "values", "check"}``: the document's text with this sweep as its study. The values are a list of
    texts (``values``) or a range (``from``, ``to``, ``count``); the accepted ``loops`` of the study stay."""
    tree = read_text(body.get("text"))
    if not joined(tree)["ok"]:
        raise Refused(400, "only a document with physics joined by couplings is swept here")
    parameter, unit = body.get("parameter"), body.get("unit")
    if "save_fields" in body:
        return _keeping(tree, body["save_fields"])
    known = {p["path"]: p for p in parameters(tree)}
    if not isinstance(parameter, str) or parameter not in known:
        raise Refused(400, f"{parameter!r} is not a value of this document that a sweep can vary")
    ranged = "values" not in body
    spec = {**({"unit": unit} if unit else {}),
            **({k: body.get(k) for k in ("from", "to", "count")} if ranged else {"values": body["values"]})}
    if ranged and isinstance(spec["count"], int) and spec["count"] > MAX_POINTS:
        raise Refused(400, f"this page solves at most {MAX_POINTS} points", too_many=True)
    try:
        values = sweep_values(spec)
    except DocumentError as exc:
        raise _values_refusal(exc, None if ranged else body["values"]) from None
    numbers = [v if isinstance(v, Decimal) else Decimal(v.split(" ", 1)[0]) for v in values]
    old = tree.get("study") if isinstance(tree.get("study"), dict) else {}
    study = {"type": "sweep", "parameter": parameter, "values": {"unit": unit, "values": numbers} if unit else numbers,
             **({"loops": old["loops"]} if "loops" in old else {})}
    written = {**tree, "study": study}
    text = reader.dumps(written, indent=2, ensure_ascii=False) + "\n"
    return {"text": text, "values": [str(n) for n in numbers], "check": check(text)}


def saves_fields(tree: dict) -> bool:
    """Whether a run of this document saves its arrays: the format's default is that it does."""
    results = tree.get("results")
    return not (isinstance(results, dict) and results.get("save_fields") is False)


def _keeping(tree: dict, save) -> dict:
    """``{"text", "check"}``: the document with ``results.save_fields``; only that changes."""
    results = tree.get("results")
    if not isinstance(save, bool) or not (results is None or isinstance(results, dict)):
        raise Refused(400, "save_fields is true or false, and results is a block of the document")
    text = reader.dumps({**tree, "results": {**(results or {}), "save_fields": save}}, indent=2, ensure_ascii=False) + "\n"
    return {"text": text, "check": check(text)}


def example(name: str) -> dict:
    for key, document, parameter, unit, values in EXAMPLES:
        if key == name:
            tree = {**examples.document(document), "study": {
                "type": "sweep", "parameter": parameter, "values": {"unit": unit, "values": [Decimal(v) for v in values]}}}
            return {"name": document, "text": reader.dumps(tree, indent=2, ensure_ascii=False) + "\n"}
    raise Refused(404, f"there is no example {name!r}")


# ----------------------------------------------------------------------------- the folder of the runs

def root() -> Path:
    named = os.environ.get(FOLDER)
    if named:
        return Path(long_path(named))
    base = (os.environ.get("XDG_CACHE_HOME") or (os.environ.get("LOCALAPPDATA") if os.name == "nt" else None)
            or os.path.join(os.path.expanduser("~"), ".cache"))
    return Path(long_path(os.path.join(base, "openphysics", "sweeps")))


def long_path(path: str, system: str = os.name) -> str:
    """``path``, and where it is long on Windows the form of it that has no limit of 260 characters, which a point's files
    would pass."""
    if system != "nt" or path.startswith("\\\\?\\") or len(path := ntpath.abspath(path)) <= LONG:
        return path
    return "\\\\?\\UNC\\" + path[2:] if path.startswith("\\\\") else "\\\\?\\" + path


def _lock(handle) -> bool:
    """Take the lock of an open file without waiting; whether it was free. It ends with the process that holds it."""
    try:
        if os.name == "nt":
            import msvcrt
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        return False
    return True


def _unlock(handle) -> None:
    """Let the lock go at once: Windows may take its time to do so after the file is closed."""
    if os.name == "nt":
        import msvcrt
        handle.seek(0)
        msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
    else:
        import fcntl
        fcntl.flock(handle, fcntl.LOCK_UN)


def _take(handle) -> None:
    """Take the lock for the life of this process. ``held`` of another server has it for a moment while it looks."""
    end = time.monotonic() + LOOKING
    while not _lock(handle):
        if time.monotonic() > end:
            raise RuntimeError("another process is solving in this sweep's folder")
        time.sleep(0.01)


def held(folder: Path) -> bool:
    """Whether a process is solving the run of this folder."""
    try:
        with open(folder / "held", "r+b") as handle:
            if not _lock(handle):
                return True
            _unlock(handle)
            return False
    except FileNotFoundError:
        return False
    except PermissionError:                          # Windows, while another program has it or its folder goes
        return True


def _replace(path: Path, text: str, waits=open_files.WAITS) -> None:
    new = path.with_name(path.name + ".new")
    new.write_text(text, encoding="utf-8")
    open_files.replace(new, path, waits)


def _load(path: Path):
    """A JSON file of a run, or None when it is not there (yet) or not whole. In the moment it is replaced Windows may not
    open it: it is read again then."""
    try:
        return json.loads(open_files.patiently(lambda: path.read_text(encoding="utf-8")))
    except (OSError, ValueError):
        return None


# ----------------------------------------------------------------------------- the child

class _Stop(Exception):
    """Raised from the engine's progress callback: the user stops a run that has workers."""


def _bytes(folder: Path) -> int:
    """What the files of ``folder`` take. While a run goes on its points are renamed when they are whole: a file or a
    folder that has gone since it was listed is not counted, and the next answer counts it at its new name."""
    total = 0
    for at, _, names in os.walk(folder):                      # a folder that has gone is passed over
        for name in names:
            try:
                total += os.stat(os.path.join(at, name)).st_size
            except OSError:                                   # gone; Windows can refuse one that is going
                pass
    return total


def child(folder: str, conn, workers=None) -> None:
    """In a spawn child: the run of ``simcase run`` on the folder's document, its events sent to the server. Where an earlier
    run left points in ``result``, it goes on with the others."""
    folder = Path(folder)
    handle = open(folder / "held", "r+b")            # noqa: SIM115 - held until the process ends
    parent = multiprocessing.parent_process()

    def watch():
        parent.join()                                # the server is gone: nobody reads this run, and nobody can stop it
        os._exit(1)

    def tell(event):
        conn.send(("event", event))
        if conn.poll():                              # the server sends one thing: stop
            raise _Stop
    if parent is not None:
        threading.Thread(target=watch, daemon=True).start()
    try:
        _take(handle)
        handle.seek(0)
        handle.write(b"\1")                          # the lock was taken: from here on a free lock means that the run is over
        handle.flush()
        conn.send(("began", None))
        doc = Document.loads((folder / "document.json").read_bytes())
        result = multiphysics.run(doc, verbose=False, on_event=tell, outdir=folder / "result", workers=workers,
                                  resume=True)
        conn.send(("done", {"refused": result.refused}))
    except _Stop:
        conn.send(("stopped", None))
    except Exception as exc:                         # noqa: BLE001 - Studio's policy: a refusal keeps its words
        conn.send(("failed", {"detail": str(exc) if isinstance(exc, (*USER_FACING, OSError)) else
                              unexpected(exc, "sweep"), "type": type(exc).__name__}))
    finally:
        conn.close()


# ----------------------------------------------------------------------------- runs

class Live:
    """What only this server knows of a run it is solving: the process, and where it is."""

    def __init__(self, process, conn=None, workers=None):
        self.process, self.started, self.stopping = process, time.monotonic(), False
        self.conn, self.workers, self.at_work, self.reduced = conn, workers, [], None
        self.began = False                           # whether its process has the lock of the folder
        self.point, self.point_started, self.physics, self.loop = None, None, [], None
        self.preparing = None                        # the physics whose mesh is being made

    def event(self, event: dict) -> None:
        kind = event.get("event")
        self.preparing = event["physics"] if kind == "physics_preparing" else None
        if kind == "point_started":
            self.point, self.point_started, self.physics, self.loop = event["point"], time.monotonic(), [], None
            self.at_work = sorted({*self.at_work, event["point"]})
        elif kind == "points_running":
            self.at_work = list(event["points"])
        elif kind == "workers_reduced":
            self.reduced = {k: event[k] for k in ("asked", "workers", "peak_bytes", "available_bytes")}
        elif kind in ("physics_started", "loop_started"):
            named = event["physics"]
            self.physics, self.loop = list(named) if isinstance(named, (list, tuple)) else [named], None
        elif kind == "loop_iteration":
            self.loop = event.get("iteration")
        elif kind == "point_finished":
            self.physics, self.loop = [], None
            self.at_work = [k for k in self.at_work if k != event["point"]]


def _named(parent: Path, form: re.Pattern, name: str) -> Path | None:
    """The entry of ``parent`` that a request names, or None. The path is the folder's own listing, never the request's
    text, so no name leads out of ``parent``."""
    try:
        return next((p for p in parent.iterdir() if form.fullmatch(p.name) and p.name == name), None)
    except OSError:
        return None


def _left(point: dict) -> bool:
    """Whether a run that goes on solves this point of ``summary.json``, as the engine decides it."""
    return point["status"] == "cancelled" or (point["status"] == "refused" and MEMORY in point["message"])


class SweepRuns:
    """The sweeps of this computer: at most one solved by this server, the newest few kept in their folders."""

    def __init__(self):
        self.lock = threading.RLock()
        self.live: dict[str, Live] = {}
        self.context = multiprocessing.get_context("spawn")
        self.maps = sweep_maps.Maps()
        #: of runs whose ``run.json`` was open in another program when they ended: what it has, and how they ended, which
        #: ``state`` writes later
        self.ended: dict[str, tuple[dict, dict]] = {}

    def _folder(self, run_id) -> Path:
        folder = _named(root(), RUN_ID, run_id)
        if folder is None or not (folder / "run.json").is_file():
            raise Refused(404, UNKNOWN)
        return folder

    def start(self, text, workers=None) -> dict:
        workers = checked_workers(workers)
        found = check(text)
        if "too_many" in found:
            raise Refused(400, f"this sweep has {found['too_many']['points']} points; this page solves at most {MAX_POINTS}. "
                               "Run it with simcase run")
        if not found["ok"]:
            raise Refused(400, "the document is refused; nothing was solved" if found["diagnostics"] else
                          "the document has no sweep: choose what changes and its values")
        with self.lock:
            if self.live:
                raise Refused(429, BUSY)
            base = root()
            base.mkdir(parents=True, exist_ok=True)
            self._prune(MAX_KEPT - 1)
            now = datetime.now(timezone.utc)
            run_id = f"sw-{now:%Y%m%d%H%M%S}-{uuid.uuid4().hex[:6]}"
            folder = base / run_id
            folder.mkdir()
            try:
                (folder / "document.json").write_bytes(text.encode("utf-8"))
                (folder / "held").write_bytes(b"\0")
                state = {"run": run_id, "name": found["name"], "created": now.isoformat(timespec="seconds"), "status": "running",
                         "parameter": found["sweep"]["parameter"], "points": found["points"], "version": __version__}
                _replace(folder / "run.json", json.dumps(state, ensure_ascii=False))
                self._launch(run_id, folder, workers)
            except BaseException:
                shutil.rmtree(folder, ignore_errors=True)
                raise
        return {"run": run_id, "status": "running"}

    def _launch(self, run_id, folder, workers) -> None:
        """Start the process of a run whose folder is ready, and follow it. The caller holds the lock."""
        here, there = self.context.Pipe()
        # not a daemon, which could have no workers of its own: ``shutdown`` ends it when the server exits, and it ends with a
        # server that is killed
        process = self.context.Process(target=child, args=(str(folder), there, workers), daemon=False)
        process.start()
        there.close()
        self.live[run_id] = live = Live(process, here, workers)
        threading.Thread(target=self._wait, args=(run_id, folder, live, here), daemon=True).start()

    def resume(self, run_id, workers=None) -> dict:
        """Solve the points that a run left, in its own folder."""
        workers = checked_workers(workers)
        folder = self._folder(run_id)
        with self.lock:
            if self.live:
                raise Refused(429, BUSY)
            state = self.state(run_id, folder)
            why = self._cannot_go_on(state, folder)
            if why is not None:
                raise Refused(409, GOING_ON[why], reason=why)
            if (folder / "result").exists() and not (folder / "result" / "summary.json").is_file():
                # it ended before the engine wrote anything
                if not open_files.remove_tree(folder / "result", folder / (REMOVED + "result")):
                    raise Refused(409, IN_USE_ON)
            before = {k: v for k, v in state.items() if k not in ("error", "reduced")}
            open_files.patiently((folder / "held").write_bytes, b"\0")
            try:
                _replace(folder / "run.json", json.dumps({**before, "status": "running"}, ensure_ascii=False))
            except PermissionError:
                raise Refused(409, IN_USE_ON) from None
            self.ended.pop(run_id, None)
            self.maps.forget(folder)
            try:
                self._launch(run_id, folder, workers)
            except BaseException:
                _replace(folder / "run.json", json.dumps(state, ensure_ascii=False))
                raise
        return {"run": run_id, "status": "running"}

    def _cannot_go_on(self, state: dict, folder: Path) -> str | None:
        """Why the points that a run left cannot be solved in its folder (a key of ``GOING_ON``), or None."""
        if state["status"] == "running":
            return "running"
        summary = _load(folder / "result" / "summary.json") or {}
        points = (summary.get("study") or {}).get("points") or []
        if points and not any(_left(p) for p in points) or state["status"] == "done" and not points:
            return "complete"
        if state.get("version") != __version__:
            return "version"
        if points:
            try:
                same = (folder / "document.json").read_bytes() == (folder / "result" / "model.json").read_bytes()
            except OSError:
                same = False
            return None if same else "document"
        return None

    def _wait(self, run_id, folder, live, conn) -> None:
        ending = {"status": "failed", "error": {"detail": ENDED}}
        try:
            while True:
                kind, body = receive(conn, live.process)
                if kind == "began":
                    live.began = True
                    continue
                if kind == "event":
                    with self.lock:
                        live.event(body)
                    if not (folder / "run.json").is_file():       # its folder was removed: nobody can read this run
                        end_process(live.process)
                        break
                    continue
                ending = {"status": kind} if kind in ("done", "stopped") else {"status": "failed", "error": body}
                break
        except (EOFError, OSError):
            pass
        finally:
            conn.close()
            live.process.join(timeout=5)
            end_process(live.process)
            with self.lock:
                self._end(run_id, folder, live, ending)

    def _end(self, run_id, folder, live, ending) -> None:
        """Write how a run ended, once: its state, its time, no half-saved point."""
        if self.live.get(run_id) is not live:
            return
        if not live.began and held(folder):          # another server's process took the folder first: everything there is its own
            del self.live[run_id]
            return
        if live.stopping and ending["status"] != "done":
            ending = {"status": "stopped"}
        state = _load(folder / "run.json")
        if state is not None:
            for partial in (folder / "result").glob("point_*.partial"):
                open_files.clear(partial)            # its workers may still be letting go of it
            seconds = (state.get("seconds") or 0.0) + time.monotonic() - live.started
            more = {"reduced": live.reduced} if live.reduced else {}
            ended = {**state, **ending, **more, "seconds": seconds}
            try:
                _replace(folder / "run.json", json.dumps(ended, ensure_ascii=False))
            except OSError:                          # the run is over all the same, and the next one can start
                self.ended[run_id] = state, ended
        del self.live[run_id]

    def _prune(self, keep: int) -> None:
        finished = [s["run"] for s in self.listed() if s["status"] != "running"]
        for run_id in finished[keep:]:
            self._remove(root() / run_id)
        for left in root().glob(REMOVED + "*"):      # a file of it was in use when it was removed
            shutil.rmtree(left, ignore_errors=True)

    @staticmethod
    def _remove(folder: Path) -> bool:
        return open_files.remove_tree(folder, folder.with_name(REMOVED + folder.name))

    def stop(self, run_id) -> dict:
        with self.lock:
            live = self.live.get(run_id)             # can be stopped also when its folder is gone
            if live is None:
                return {"run": run_id, "status": self.state(run_id, self._folder(run_id))["status"]}
            folder = root() / run_id
            live.stopping = True
        if live.workers is not None:                 # it ends its workers and what they were writing, then itself
            try:
                live.conn.send("stop")
                live.process.join(ASKED)
            except (OSError, ValueError):            # it has just ended
                pass
        ended = end_process(live.process)
        with self.lock:
            if ended:
                self._end(run_id, folder, live, {"status": "stopped"})
        return {"run": run_id, "status": "stopped" if ended else "running", "alive": not ended}

    def remove(self, run_id) -> dict:
        folder = self._folder(run_id)
        with self.lock:
            if self.state(run_id, folder)["status"] == "running":
                raise Refused(409, "This sweep is running; stop it first.")
            self.maps.forget(folder)
            if not self._remove(folder):
                raise Refused(409, IN_USE)
            self.ended.pop(run_id, None)
        return {"run": run_id, "removed": not folder.exists()}

    def shutdown(self) -> None:
        """End the sweep being solved: the server is exiting. Its solved points stay."""
        for run_id in list(self.live):
            try:
                self.stop(run_id)
            except (Refused, OSError):
                pass

    # -- reading

    def state(self, run_id, folder) -> dict:
        """``run.json``, with ``interrupted`` for a run whose process is gone without having said so."""
        with self.lock:
            seen, ended = self.ended.get(run_id, (None, None))
            if ended is not None and _load(folder / "run.json") not in (seen, None):
                del self.ended[run_id]               # another server has gone on with it: what it wrote is newer
                ended = None
            if ended is not None and not held(folder):           # held: another server goes on with it now
                try:
                    _replace(folder / "run.json", json.dumps(ended, ensure_ascii=False), ())
                    del self.ended[run_id]
                except OSError:                      # still open
                    pass
                return dict(ended)
        state = _load(folder / "run.json") or {"run": run_id, "name": "", "created": "", "status": "failed", "points": []}
        if state["status"] == "running" and run_id not in self.live:
            # read before the lock is looked at: a process that takes it in between is one that starts, not one that is gone
            try:
                young = time.time() - (folder / "held").stat().st_mtime < STARTING and (folder / "held").read_bytes() == b"\0"
            except PermissionError:                  # Windows: who has the lock has the byte
                young = True
            except OSError:
                young = False
            if not held(folder) and not young:
                state = {**state, "status": "interrupted"}
        return state

    def listed(self) -> list[dict]:
        base, out = root(), []
        for folder in sorted(base.iterdir(), reverse=True) if base.is_dir() else []:
            if RUN_ID.fullmatch(folder.name) and (folder / "run.json").is_file():
                state = self.state(folder.name, folder)
                out.append({k: state.get(k) for k in ("run", "name", "created", "status", "parameter")} | {
                    "points": len(state["points"]), "here": folder.name in self.live})
        return out

    def status(self, run_id) -> dict:
        """What the page asks for while a run goes on: small, whatever the number of values of a point."""
        folder = self._folder(run_id)
        with self.lock:
            state, live = self.state(run_id, folder), self.live.get(run_id)
            now = None if live is None else {
                "point": live.point, "physics": list(live.physics), "iteration": live.loop, "stopping": live.stopping,
                "preparing": live.preparing,
                "seconds": time.monotonic() - live.started,
                "points": list(live.at_work), "workers": live.workers, "reduced": live.reduced,
                "point_seconds": None if live.point_started is None else time.monotonic() - live.point_started}
        summary = _load(folder / "result" / "summary.json") or {}
        points = (summary.get("study") or {}).get("points") or []
        times = (summary.get("timing") or {}).get("points") or []
        why = self._cannot_go_on(state, folder)
        left = sum(_left(p) for p in points) if points else len(state["points"])
        return {**{k: state.get(k) for k in ("run", "name", "created", "status", "parameter", "error", "seconds", "reduced")},
                "go_on": {"ok": why is None, "reason": why, "left": 0 if why in ("running", "complete") else left},
                "values": state["points"], "now": now,
                "points": [{"status": p["status"], "seconds": t and t["value"]} for p, t in zip(points, times)]}

    def result(self, run_id) -> dict:
        """The points of a run as ``summary.json`` has them: the numbers as one list of names and a row per point."""
        folder = self._folder(run_id)
        summary = _load(folder / "result" / "summary.json")
        out = {**self.status(run_id), "document": (folder / "document.json").read_text(encoding="utf-8"), "columns": [],
               "rows": [], "unit": None, "diagnostics": [], "solve_order": []}
        if summary is None:
            return out
        out["bytes"] = _bytes(folder / "result")
        points = summary["study"]["points"]
        columns = list(dict.fromkeys((n, u) for p in points for n, _, u in p.get("summary", ())))
        for p in points:
            numbers = {(n, u): v for n, v, u in p.get("summary", ())}
            out["rows"].append({**{k: p.get(k) for k in ("authored", "value", "status", "code", "path", "message", "reused")},
                                "numbers": [numbers.get(c) for c in columns]})
        return {**out, "columns": [list(c) for c in columns], "unit": summary["study"]["values"]["unit"],
                "diagnostics": summary["diagnostics"], "solve_order": summary["solve_order"]}

    def point(self, run_id, k: int) -> Path:
        folder = _named(self._folder(run_id) / "result", POINT, f"point_{k:04d}")
        if folder is None or not (folder / "summary.json").is_file():
            raise Refused(404, "This point has no result.")
        return folder


    def solved(self, run_id) -> list[Path]:
        """The folders of the solved points, in their order."""
        folder = self._folder(run_id) / "result"
        points = ((_load(folder / "summary.json") or {}).get("study") or {}).get("points") or []
        return [folder / f"point_{k:04d}" for k, p in enumerate(points) if p["status"] == "done"]


def cores() -> int:
    """The cores that this process may use."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def machine() -> dict:
    """What the choice of how many points to solve at once depends on, and the space for what they leave."""
    at = root()
    while not at.exists():
        at = at.parent
    # the engine bounds its workers where it can read what a process took at its most
    return {"cores": cores(), "available_bytes": available_bytes(), "bounded": resident_bytes()[1] is not None,
            "disk_bytes": shutil.disk_usage(at).free}


def checked_workers(workers):
    if workers is None:
        return None
    if isinstance(workers, bool) or not isinstance(workers, int) or not 1 <= workers <= cores():
        raise Refused(400, f"workers is a whole number from 1 to {cores()}, the cores of this computer")
    return workers


def point_view(folder: Path) -> dict:
    """What the page shows of one solved point beside its numbers: what it was told, its log and its pictures."""
    summary = _load(folder / "summary.json") or {}
    try:
        log = (folder / "log.txt").read_text(encoding="utf-8")
    except OSError:
        log = ""
    return {"diagnostics": summary.get("diagnostics", []), "solve_order": summary.get("solve_order", []),
            "loops": summary.get("loops", []), "log": log, "maps": sweep_maps.listing(folder),
            "pictures": [p.parent.name for p in sorted(folder.glob("*/results.png"))]}


def packed(folder: Path) -> Path:
    """The files of a point in one zip, in a temporary file the reply deletes."""
    handle, name = tempfile.mkstemp(prefix="studio-sweep-", suffix=".zip")
    os.close(handle)
    try:
        with zipfile.ZipFile(name, "w") as z:
            for path in sorted(p for p in folder.rglob("*") if p.is_file()):
                # the arrays are compressed already, or do not compress
                z.write(path, f"{folder.name}/{path.relative_to(folder).as_posix()}",
                        zipfile.ZIP_STORED if path.suffix in (".npz", ".png") else zipfile.ZIP_DEFLATED)
    except BaseException:
        os.unlink(name)
        raise
    return Path(name)


runs = SweepRuns()
atexit.register(runs.shutdown)


# ----------------------------------------------------------------------------- routes

def _reply(call, *arguments, write_exact=False):
    try:
        out = call(*arguments)
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    return exact_json(out) if write_exact else JSONResponse(out, headers=NO_STORE)


async def _body(request: Request, keys) -> dict:
    tree, found = reader.parse(await request.body())
    if not isinstance(tree, dict) or found or set(tree) - set(keys):
        raise Refused(400, f"the request body is a JSON object with the keys {', '.join(keys)}")
    return tree


@router.get("/sweep")
@router.get("/sweep/")
def sweep_index():
    return FileResponse(STATIC / "sweep.html", headers={**NO_STORE, "Content-Security-Policy": PAGE_POLICY})


@router.get("/sweep-assets/{filename}")
def sweep_asset(filename: str):
    assets = {path.name: path for path in STATIC.glob("sweep-*.mjs")}
    assets["sweep.css"] = STATIC / "sweep.css"
    path = assets.get(filename)
    if path is None:
        raise HTTPException(404, "Unknown sweep page asset")
    return FileResponse(path, media_type="text/css" if path.suffix == ".css" else "text/javascript", headers=NO_STORE)


@router.get("/api/sweep/examples")
def sweep_examples():
    return JSONResponse({"examples": [{"id": e[0], "document": e[1]} for e in EXAMPLES], "limit": MAX_POINTS, "kept": MAX_KEPT},
                        headers=NO_STORE)


@router.get("/api/sweep/examples/{name}")
def sweep_example(name: str):
    return _reply(example, name)


@router.post("/api/sweep/check")
async def sweep_check(request: Request):
    try:
        body = await _body(request, ("text",))
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    return await run_in_threadpool(_reply, check, body.get("text"), write_exact=True)


@router.post("/api/sweep/write")
async def sweep_write(request: Request):
    try:
        body = await _body(request, ("text", "parameter", "unit", "values", "from", "to", "count", "save_fields"))
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    return await run_in_threadpool(_reply, write, body, write_exact=True)


@router.post("/api/sweep/run")
async def sweep_run(request: Request):
    try:
        body = await _body(request, ("text", "workers"))
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    return await run_in_threadpool(_reply, runs.start, body.get("text"), body.get("workers"))


@router.get("/api/sweep/machine")
def sweep_machine():
    return _reply(machine)


@router.get("/api/sweep/runs")
def sweep_list():
    return _reply(lambda: {"runs": runs.listed()})


@router.get("/api/sweep/runs/{run_id}")
def sweep_status(run_id: str):
    return _reply(runs.status, run_id)


@router.get("/api/sweep/runs/{run_id}/result")
def sweep_result(run_id: str):
    return _reply(runs.result, run_id)


@router.post("/api/sweep/runs/{run_id}/stop")
def sweep_stop(run_id: str):
    return _reply(runs.stop, run_id)


@router.post("/api/sweep/runs/{run_id}/resume")
async def sweep_resume(run_id: str, request: Request):
    try:
        body = await _body(request, ("workers",))
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    return await run_in_threadpool(_reply, runs.resume, run_id, body.get("workers"))


@router.post("/api/sweep/runs/{run_id}/remove")
def sweep_remove(run_id: str):
    return _reply(runs.remove, run_id)


@router.get("/api/sweep/runs/{run_id}/csv")
def sweep_csv(run_id: str):
    try:
        body = (runs._folder(run_id) / "result" / "sweep.csv").read_bytes()
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    except OSError:
        return exact_json({"detail": "This sweep has no table yet."}, 404)
    return Response(body, media_type="text/csv; charset=utf-8", headers={**NO_STORE, "Content-Disposition": 'attachment; filename="sweep.csv"'})


@router.get("/api/sweep/runs/{run_id}/points/{k}")
def sweep_point(run_id: str, k: int):
    return _reply(lambda: point_view(runs.point(run_id, k)))


@router.get("/api/sweep/runs/{run_id}/points/{k}/picture/{physics}")
def sweep_picture(run_id: str, k: int, physics: str):
    try:
        folder = runs.point(run_id, k)
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    picture = next((p for p in folder.glob("*/results.png") if p.parent.name == physics), None)
    if picture is None:
        return exact_json({"detail": "This physics has no picture."}, 404)
    return FileResponse(picture, media_type="image/png", headers=NO_STORE)


def _map(call, *arguments):
    try:
        return _reply(call, *arguments)
    except sweep_maps.NoMap as exc:
        return exact_json(exc.body, 404)


@router.get("/api/sweep/runs/{run_id}/points/{k}/mesh/{physics}")
def sweep_mesh(run_id: str, k: int, physics: str):
    return _map(lambda: runs.maps.mesh(runs.point(run_id, k), physics))


@router.get("/api/sweep/runs/{run_id}/points/{k}/field/{physics}/{field}")
def sweep_field(run_id: str, k: int, physics: str, field: str):
    return _map(lambda: runs.maps.field(runs.solved(run_id), runs.point(run_id, k), physics, field))


@router.get("/api/sweep/runs/{run_id}/points/{k}/files")
def sweep_files(run_id: str, k: int):
    try:
        path = packed(runs.point(run_id, k))
    except Refused as exc:
        return exact_json(exc.body(), exc.status)
    return FileResponse(path, media_type="application/zip", filename=f"{run_id}-point_{k:04d}.zip", headers=NO_STORE,
                        background=BackgroundTask(os.unlink, path))


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
