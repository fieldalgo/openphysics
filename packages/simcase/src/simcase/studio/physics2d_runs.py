# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page: ``GET /api/physics2d/types``, ``POST /api/physics2d/check``, ``POST /api/physics2d/run``,
``GET /api/physics2d/runs/{id}``, ``GET /api/physics2d/runs/{id}/record``, ``POST /api/physics2d/runs/{id}/cancel`` and
``GET /api/physics2d/runs/{id}/export/vtu`` and ``/export/csv`` (the field export, ``physics2d_export``).

The shell knows no physics. Each problem type is an **adapter** (``ADAPTERS``; the flow adapter is
``physics2d_flow``), a module with:

- ``ID``, ``TITLE``, ``TYPES`` (the document types it answers) and ``MAX_TRIANGLES`` (Studio's bound on its mesh);
- ``read(doc) -> Document``: the document read and validated, ``DocumentError`` in the kind's words and path;
- ``mesh(document) -> meshed`` and ``triangles(meshed) -> int``: the mesh the solve runs on, and its size;
- ``bound(document, meshed) -> refusal or None`` (optional): the adapter's own bound after meshing and before the
  solve, as ``{detail, code, path}`` (a transient record's estimated size);
- ``solve(document, meshed) -> result``; a ``DocumentError`` it raises may carry ``studio`` (a dict), whose keys are
  added to the refusal (the semiconductor adapter's ``stopped``: the bias point that failed and the last that converged);
- ``PROGRESS = True`` with ``end_time(document) -> seconds or None`` (optional): ``solve(document, meshed,
  progress=...)`` then calls ``progress(t, accepted, rejected)`` after its steps; the child sends it as a ``progress``
  message (at most every ``PROGRESS_SECONDS``) and the status of the running run gives it with ``elapsed_seconds``;
- ``digests(result) -> dict`` (optional): the SHA-256 of each full-precision result array, kept in the record as
  ``result_sha256`` (the record's fields are float32);
- ``EXPORT`` (optional): the field export's table per type (``physics2d_export``); a run of a type in it keeps its
  arrays for the export;
- ``record(result) -> dict``: the mesh (``nodes``, ``triangles``, ``boundary`` edges per name), ``fields`` (name,
  title, unit, ``where`` nodes or triangles, values), at most one ``vector`` field (values at the nodes and, for a
  ``p2`` interpolation, the edge midpoints of ``edges``; for a ``p0`` interpolation one per triangle), ``values``
  rows, ``boundary`` rows (``columns``, ``rows``), ``balance`` (or None: of flow, or of energy with ``what``),
  ``history`` (or None; for a transient run ``{title, x: {values, unit}, series: [{name, values}]}``), ``warnings``
  (optional: ``code``, ``path``, ``message``, and ``instant`` for a warning that belongs to one instant) and, for a
  transient run, ``time`` ``{values, unit}`` with ``steps`` (per instant: ``fields`` {name: [values]}, ``vector``,
  ``boundary_rows``, ``values``; with ``fields_at``, the instants that hold fields, the fields and vector at those
  only); its top-level arrays and rows are the last instant's, and a field with ``of_vector`` (magnitude, x or y) is
  computed from the vector.

A run meshes, checks the bound and solves in a **spawn child process** (``Cancel`` terminates it); the parent keeps
the record. A child whose adapter gives ``digests`` also writes the run's full-precision arrays to a snapshot in the
server's own directory (``physics2d_export.write_snapshot``, before ``done``): the field export reads it. The file
goes with its run: when a fifth finished run prunes it, on cancel, on failure, when the record is refused, and the
directory at exit; a file being exported is deleted once its readers are done. At most one run runs; a few finished runs are kept. The record is ``studio-physics2d-run-v1``:
``{result, run, adapter, kind, document, document_sha256, seconds, mesh, fields, vector, values, boundary, balance,
history}``, arrays as little-endian base64 (float64 coordinates, float32 field values, uint32 indices).
"""
from __future__ import annotations

import atexit
import base64
import copy
import hashlib
import importlib
import json
import logging
import re
import shutil
import multiprocessing
import threading
import time
import traceback
import uuid

import numpy as np
from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse, Response

from meshine import MeshSizeLimitError
from simcase import DocumentError

from . import physics2d_export
from .bodies import RequestRefused, exact_json, read_envelope
from .child_end import stop

router = APIRouter()
_log = logging.getLogger("simcase.studio")
TRACEBACK_CHARS = 8000       # the end of a child's traceback the server logs
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
RECORD = "studio-physics2d-run-v1"
#: adapter id -> module path (imported on first use, in the server and in the child)
ADAPTERS = {"flow2d": "simcase.studio.physics2d_flow", "conjugate2d": "simcase.studio.physics2d_conjugate",
           "porous2d": "simcase.studio.physics2d_porous",
           "semiconductor2d": "simcase.studio.physics2d_semiconductor",
           "electrochem2d": "simcase.studio.physics2d_electrochem",
           "contact2d": "simcase.studio.physics2d_contact",
           "acoustics2d": "simcase.studio.physics2d_acoustics",
           "species2d": "simcase.studio.physics2d_species",
           "fracture2d": "simcase.studio.physics2d_fracture",
           "phase_change2d": "simcase.studio.physics2d_phase_change",
           "richards2d": "simcase.studio.physics2d_richards"}
MAX_DONE, MAX_FAILED = 4, 4
RUN_PREFIX = "p2d-"
RECORD_BYTES = 8_000_000
BUSY = "A 2D physics run is running; wait for it to finish or cancel it."
UNKNOWN = "No such run (finished runs are kept a short while; run again)."
CANCELLED = "The run was cancelled; nothing was solved to the end and no result was kept."
#: a done run whose arrays the server no longer has (or never had: an adapter without digests)
NO_ARRAYS = "This run's full-precision arrays are not kept on the server; run again to export."
#: a done run of a type whose adapter has no export table yet
NO_TABLE = "The field export does not cover {kind} yet; export it from Python: simcase.run(document).arrays()"


class Refused(Exception):
    def __init__(self, status, message, code=None, path=None):
        super().__init__(message)
        self.status, self.message, self.code, self.path = status, message, code, path


def b64(array, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(np.asarray(array), dtype=np.dtype(dtype).newbyteorder("<"))
                            .tobytes()).decode("ascii")


def adapter(adapter_id):
    if adapter_id not in ADAPTERS:
        raise Refused(400, f"no 2D physics adapter {adapter_id!r}; the page has {', '.join(ADAPTERS)}")
    return importlib.import_module(ADAPTERS[adapter_id])


def kind_of(doc) -> str | None:
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict) or len(physics) != 1:
        return None
    entry = next(iter(physics.values()))
    return entry.get("type") if isinstance(entry, dict) else None


def adapter_for(doc):
    """The adapter whose ``TYPES`` name the document's type, or ``Refused`` naming every type the page runs."""
    kind = kind_of(doc)
    for adapter_id in ADAPTERS:
        a = adapter(adapter_id)
        if kind in a.TYPES:
            return a
    types = [t for adapter_id in ADAPTERS for t in adapter(adapter_id).TYPES]
    raise Refused(400, f"The 2D physics page runs {', '.join(types)} documents with one physics entry; this "
                       f"document's type is {kind!r}.", code="E-CONTRACT", path="physics")


def read(doc: dict):
    a = adapter_for(doc)
    try:
        return a, a.read(copy.deepcopy(doc))
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None), path=getattr(exc, "path", None)) from exc


def text_of(tree) -> str:
    """Canonical JSON of a document (numbers as the floats ``json.loads`` gives)."""
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=float)


# ----------------------------------------------------------------------------- the child

#: the shortest time between two progress messages of a run
PROGRESS_SECONDS = 0.25


def progress_sender(conn, end_time, every=PROGRESS_SECONDS, clock=time.monotonic):
    """The ``progress(t, accepted, rejected)`` callback an adapter with ``PROGRESS`` passes to its solve: it sends
    ``("progress", {time, end_time, accepted_steps, rejected_steps})`` on ``conn``, at most once every ``every``
    seconds (the first at once), the same shape as the ``meshed`` message. It reads the numbers only."""
    last = [None]

    def send(t, accepted, rejected=0):
        now = clock()
        if last[0] is not None and now - last[0] < every:
            return
        last[0] = now
        conn.send(("progress", {"time": float(t), "end_time": None if end_time is None else float(end_time),
                                "accepted_steps": int(accepted), "rejected_steps": int(rejected)}))
    return send


def child(module, doc, conn, snapshot=None) -> None:
    """In a spawn child: read, mesh, the bound, solve, the record; one message on ``conn``. ``module`` is the
    adapter's module path (the child imports it; an adapter added to ``ADAPTERS`` at run time is found too).
    ``snapshot``: the path of the run's arrays for the field export (written when the adapter gives ``digests``)."""
    try:
        start = time.monotonic()
        a = importlib.import_module(module)
        document = a.read(copy.deepcopy(doc))
        meshed = a.mesh(document)
        count = a.triangles(meshed)
        if count > a.MAX_TRIANGLES:
            conn.send(("refused", {"detail": f"the mesh has {count} triangles; Studio's 2D page solves at most "
                                             f"{a.MAX_TRIANGLES} (a larger mesh.element_size, or run the document with "
                                             "simcase)", "code": "E-MESH-COUNT", "path": "mesh.element_size"}))
            return
        if hasattr(a, "bound"):           # an adapter's own bound before the solve (a transient record's size)
            refusal = a.bound(document, meshed)
            if refusal:
                conn.send(("refused", refusal))
                return
        conn.send(("meshed", {"triangles": count}))
        if getattr(a, "PROGRESS", False):     # a run in time that reports its steps: the progress message
            result = a.solve(document, meshed, progress=progress_sender(conn, a.end_time(document)))
        else:
            result = a.solve(document, meshed)
        record = a.record(result)
        done = {"record": record}
        if hasattr(a, "digests"):        # SHA-256 of the solve's full-precision arrays (the record stores float32)
            record["result_sha256"] = a.digests(result)
            if snapshot is not None:     # the arrays themselves, for the field export (never the run's failure)
                try:
                    done["snapshot"] = physics2d_export.write_snapshot(result, snapshot)
                except Exception as exc:      # noqa: BLE001 - the run's result stands; only its export is refused
                    physics2d_export.remove_snapshot(snapshot)
                    done["snapshot"] = {"refused": {"detail": f"{NO_ARRAYS} ({type(exc).__name__}: {str(exc)[:200]})",
                                                    "code": physics2d_export.CODE, "reason": "arrays", "path": None}}
        conn.send(("done", {**done, "seconds": time.monotonic() - start}))
    except DocumentError as exc:
        body = {"detail": str(exc), "code": getattr(exc, "code", None), "path": getattr(exc, "path", None)}
        extra = getattr(exc, "studio", None)       # an adapter's own words on the refusal (a sweep that stopped)
        if isinstance(extra, dict):
            body.update({k: v for k, v in extra.items() if k not in body})
        conn.send(("refused", body))
    except MeshSizeLimitError as exc:  # the mesher's own cap on points, before the triangle bound is reached
        conn.send(("refused", {"detail": f"meshing stopped at the mesher's limit ({exc}); Studio's 2D page solves at "
                                         f"most {a.MAX_TRIANGLES} triangles: a larger mesh.element_size",
                               "code": "E-MESH-COUNT", "path": "mesh.element_size"}))
    except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the type kept, the traceback logged
        conn.send(("failed", {"detail": "The run failed unexpectedly; see the server log.", "code": None,
                              "path": None, "type": type(exc).__name__, "message": str(exc)[:500],
                              "traceback": traceback.format_exc()[-TRACEBACK_CHARS:]}))
    finally:
        conn.close()


# ----------------------------------------------------------------------------- runs

def logged(run_id, body: dict) -> dict:
    """A child's answer without its traceback, which goes to the server log (the reply says to look there)."""
    body = dict(body)
    trace = body.pop("traceback", None)
    if trace is not None:
        _log.error("2D physics run %s failed unexpectedly (%s):\n%s", run_id, body.get("type"), trace)
    return body


class Run:
    def __init__(self, run_id, adapter_id, doc):
        self.id, self.adapter, self.doc = run_id, adapter_id, doc
        self.status, self.error, self.record, self.process = "running", None, None, None
        self.started, self.seconds, self.triangles = time.monotonic(), None, None
        self.progress = None
        # the field export's arrays: the path given to the child, what it answered, the exports reading it now, and
        # whether the file goes once they are done
        self.snapshot_path, self.snapshot, self.readers, self.drop = None, None, 0, False


class Physics2DRuns:
    """The 2D physics runs of one server: at most one running (in a child process), a few finished."""

    def __init__(self):
        self.lock = threading.Lock()
        self.runs: dict[str, Run] = {}
        self.context = multiprocessing.get_context("spawn")
        self.directory = None

    def _directory(self):
        """The server's snapshot directory, made at the first run (crashed servers' left first) and removed at exit."""
        if self.directory is None:
            physics2d_export.remove_stale_directories()
            self.directory = physics2d_export.make_directory()
            atexit.register(shutil.rmtree, self.directory, ignore_errors=True)
        return self.directory

    def _forget(self, run) -> None:
        """Delete a run's snapshot, now or, while an export reads it, once that export is done (under the lock)."""
        if run.snapshot_path is None:
            return
        if run.readers:
            run.drop = True
            return
        physics2d_export.remove_snapshot(run.snapshot_path)
        run.snapshot_path, run.snapshot = None, None

    def start(self, doc: dict) -> dict:
        a, _document = read(doc)
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, a.ID, copy.deepcopy(doc))
            self._prune()
            self.runs[run_id] = run
            if hasattr(a, "digests") and kind_of(run.doc) in (getattr(a, "EXPORT", None) or {}):   # a type it exports
                run.snapshot_path = str(self._directory() / f"{run_id}.npz")
            parent, child_end = self.context.Pipe(duplex=False)
            run.process = self.context.Process(target=child, args=(a.__name__, run.doc, child_end, run.snapshot_path),
                                               daemon=True)
            run.process.start()
            child_end.close()
        threading.Thread(target=self._wait, args=(run, parent), daemon=True).start()
        return {"run": run_id, "status": "running", "adapter": a.ID}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status == "done", MAX_DONE),
                              (lambda r: r.status not in ("running", "done"), MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                self._forget(self.runs.pop(k))

    def _wait(self, run: Run, conn) -> None:
        try:
            while True:
                try:
                    kind, body = conn.recv()
                except (EOFError, OSError):
                    with self.lock:
                        if run.status == "running":
                            run.status, run.error = "failed", {"detail": "The run's process ended without a result.",
                                                               "code": None, "path": None}
                        if run.status != "done":
                            self._forget(run)
                    return
                if kind == "meshed":
                    with self.lock:
                        run.triangles = body["triangles"]
                    continue
                if kind == "progress":
                    with self.lock:
                        run.progress = body
                    continue
                with self.lock:
                    if run.status != "running":          # cancelled meanwhile: nothing is kept
                        self._forget(run)
                        return
                    if kind == "done":
                        record = self._record(run, body)
                        if record is not None:
                            run.record, run.status = record, "done"
                            run.seconds = body["seconds"]
                            run.snapshot = body.get("snapshot")
                            if run.snapshot is not None and "refused" in run.snapshot:
                                run.snapshot_path = None          # the child kept no file
                    else:
                        run.status, run.error = "failed", logged(run.id, body)
                    if run.status != "done":
                        self._forget(run)
                return
        finally:
            conn.close()
            if run.process is not None:
                run.process.join(timeout=5)

    def _record(self, run, body):
        rec = body["record"]
        out = {"result": RECORD, "run": run.id, "adapter": run.adapter, "kind": kind_of(run.doc),
               "document": run.doc, "document_sha256": hashlib.sha256(text_of(run.doc).encode("utf-8")).hexdigest(),
               "seconds": body["seconds"], **rec}
        size = len(text_of(out))
        if size > RECORD_BYTES:
            run.status, run.error = "failed", {"detail": f"the record has {size} bytes; Studio keeps at most "
                                                         f"{RECORD_BYTES} (a larger mesh.element_size)",
                                               "code": "E-MESH-COUNT", "path": "mesh.element_size"}
            return None
        return out

    def cancel(self, run_id) -> dict:
        run = self.get(run_id)
        with self.lock:
            if run.status != "running":
                return {"run": run.id, "status": run.status}
            run.status, run.error = "cancelled", {"detail": CANCELLED, "code": None, "path": None}
            process = run.process
            self._forget(run)
        ended = process is None or stop(process)
        return {"run": run.id, "status": "cancelled", "alive": not ended}

    def get(self, run_id) -> Run:
        with self.lock:
            run = self.runs.get(run_id)
        if run is None:
            raise Refused(404, UNKNOWN)
        return run

    def status(self, run_id) -> dict:
        run = self.get(run_id)
        out = {"run": run.id, "status": run.status, "adapter": run.adapter}
        if run.triangles is not None:
            out["triangles"] = run.triangles
        if run.status == "running" and run.progress is not None:
            out["progress"] = dict(run.progress)
            out["elapsed_seconds"] = time.monotonic() - run.started
        if run.error:
            out["error"] = run.error
        if run.status == "done":
            out["seconds"] = run.seconds
        return out

    def record(self, run_id) -> dict:
        run = self.get(run_id)
        if run.status != "done":
            raise Refused(409, f"run {run_id} is {run.status}; its record exists once it is done")
        return run.record

    def export(self, run_id, writer, *args):
        """``writer(snapshot, record, *args)`` (``physics2d_export.vtu`` or ``csv``) on a done run's snapshot, with the
        file held for the export; ``ExportRefused`` for a run that has none."""
        run = self.get(run_id)
        with self.lock:
            if run.status != "done":
                raise physics2d_export.ExportRefused(409, f"run {run_id} is {run.status}; it has no result to export",
                                                     "status")
            if run.record.get("kind") not in (getattr(adapter(run.adapter), "EXPORT", None) or {}):
                raise physics2d_export.ExportRefused(409, NO_TABLE.format(kind=run.record.get("kind")), "type")
            if run.snapshot is not None and "refused" in run.snapshot:
                body = run.snapshot["refused"]
                raise physics2d_export.ExportRefused(409, body["detail"], body.get("reason", "size"), body.get("path"))
            if run.snapshot_path is None:
                raise physics2d_export.ExportRefused(409, NO_ARRAYS, "arrays")
            run.readers += 1
            path, record = run.snapshot, run.record
        try:
            return writer(path, record, *args)
        finally:
            with self.lock:
                run.readers -= 1
                if run.drop and not run.readers:
                    physics2d_export.remove_snapshot(run.snapshot_path)
                    run.snapshot_path, run.snapshot, run.drop = None, None, False


runs = Physics2DRuns()


def _refusal(exc: Refused):
    body = {"detail": exc.message}
    if exc.code:
        body["code"] = exc.code
    if exc.path:
        body["path"] = exc.path
    return JSONResponse(body, status_code=exc.status, headers=NO_STORE)


def _found(found):
    return "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found)


@router.get("/api/physics2d/types")
def physics2d_types():
    out = []
    for adapter_id in ADAPTERS:
        a = adapter(adapter_id)
        out.append({"adapter": a.ID, "title": a.TITLE, "types": list(a.TYPES), "max_triangles": a.MAX_TRIANGLES})
    return JSONResponse({"adapters": out}, headers=NO_STORE)


def _refused_extra(doc) -> dict:
    """What an adapter can still say of a document its reader refuses (``refused_extra``), or {}."""
    try:
        a = adapter_for(doc)
    except Refused:
        return {}
    return a.refused_extra(copy.deepcopy(doc)) if hasattr(a, "refused_extra") else {}


#: seconds the child spends outside the adapter's solve, whatever the problem: reading the document, the record and
#: its message (measured 2026-12-23: 0.10 to 0.18 s for the smallest shipped examples, 256 to 512 triangles, whose
#: solves take 0.05 s); added to an adapter's estimated seconds (both ends of a range)
CHILD_SECONDS = 0.08


def with_child_seconds(extra: dict) -> dict:
    """An adapter's check answer with CHILD_SECONDS added to its estimated seconds (and to the low end of a range)."""
    out = dict(extra)
    for key in ("estimated_seconds", "estimated_seconds_low"):
        if isinstance(out.get(key), (int, float)):
            out[key] = float(out[key]) + CHILD_SECONDS
    return out


@router.post("/api/physics2d/check")
async def physics2d_check(request: Request):
    """The reader's verdict on a document (the page checks every edit): ``{ok, adapter}`` or the refusal."""
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"ok": False, "detail": _found(found)}, headers=NO_STORE)
    try:
        a, document = await run_in_threadpool(read, tree["doc"])
        extra = with_child_seconds(a.check_extra(document) if hasattr(a, "check_extra") else {})
        return JSONResponse({"ok": True, "adapter": a.ID, **extra}, headers=NO_STORE)
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path,
                             **await run_in_threadpool(_refused_extra, tree["doc"])}, headers=NO_STORE)


@router.post("/api/physics2d/run")
async def physics2d_run(request: Request):
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"detail": _found(found)}, status_code=400, headers=NO_STORE)
    try:
        return JSONResponse(await run_in_threadpool(runs.start, tree["doc"]), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/physics2d/runs/{run_id}")
def physics2d_status(run_id: str):
    try:
        return JSONResponse(runs.status(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/physics2d/runs/{run_id}/record")
def physics2d_record(run_id: str):
    try:
        return exact_json(runs.record(run_id))
    except Refused as exc:
        return _refusal(exc)


#: a query's time_index: an integer, or the text as it came (refused in the export's words)
_INTEGER = re.compile(r"-?\d{1,9}\Z")


def _query_index(request: Request):
    text = request.query_params.get("time_index")
    if text is None:
        return None
    return int(text) if _INTEGER.match(text) else text


def _export_reply(call):
    try:
        name, media, data = call()
    except Refused as exc:
        if exc.status == 404:
            return JSONResponse({"detail": exc.message, "code": physics2d_export.CODE, "reason": "unknown",
                                 "path": None}, status_code=404, headers=NO_STORE)
        return _refusal(exc)
    except physics2d_export.ExportRefused as exc:
        return JSONResponse(exc.body(), status_code=exc.status, headers=NO_STORE)
    return Response(data, media_type=media, headers={**NO_STORE, "Content-Disposition": f'attachment; filename="{name}"'})


@router.get("/api/physics2d/runs/{run_id}/export/vtu")
def physics2d_export_vtu(run_id: str, request: Request):
    """The run's fields as VTU: one record instant (``time_index``), or every instant as a ZIP."""
    return _export_reply(lambda: runs.export(run_id, physics2d_export.vtu, _query_index(request)))


@router.get("/api/physics2d/runs/{run_id}/export/csv")
def physics2d_export_csv(run_id: str, request: Request):
    """The run's ``table`` (nodes, triangles or domain) as CSV: one record instant, or every instant as a ZIP."""
    table = request.query_params.get("table", "")
    return _export_reply(lambda: runs.export(run_id, physics2d_export.csv, table, _query_index(request)))


@router.post("/api/physics2d/runs/{run_id}/cancel")
def physics2d_cancel(run_id: str):
    try:
        return JSONResponse(runs.cancel(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
