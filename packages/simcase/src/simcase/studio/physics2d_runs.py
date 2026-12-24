# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page: ``GET /api/physics2d/types``, ``POST /api/physics2d/check``, ``POST /api/physics2d/run``,
``GET /api/physics2d/runs/{id}``, ``GET /api/physics2d/runs/{id}/record`` and ``POST /api/physics2d/runs/{id}/cancel``.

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
- ``record(result) -> dict``: the mesh (``nodes``, ``triangles``, ``boundary`` edges per name), ``fields`` (name,
  title, unit, ``where`` nodes or triangles, values), at most one ``vector`` field (values at the nodes and, for a
  ``p2`` interpolation, the edge midpoints of ``edges``; for a ``p0`` interpolation one per triangle), ``values``
  rows, ``boundary`` rows (``columns``, ``rows``), ``balance`` (or None: of flow, or of energy with ``what``),
  ``history`` (or None; for a transient run ``{title, x: {values, unit}, series: [{name, values}]}``), ``warnings``
  (optional: ``code``, ``path``, ``message``) and, for a transient run, ``time`` ``{values, unit}`` with ``steps``
  (per instant: ``fields`` {name: [values]}, ``vector``, ``boundary_rows``, ``values``); its top-level arrays and rows
  are the last instant's, and a field with ``of_vector`` (magnitude, x or y) is computed from the vector.

A run meshes, checks the bound and solves in a **spawn child process** (``Cancel`` terminates it); the parent keeps
the record. At most one run runs; a few finished runs are kept. The record is ``studio-physics2d-run-v1``:
``{result, run, adapter, kind, document, document_sha256, seconds, mesh, fields, vector, values, boundary, balance,
history}``, arrays as little-endian base64 (float64 coordinates, float32 field values, uint32 indices).
"""
from __future__ import annotations

import base64
import copy
import hashlib
import importlib
import json
import logging
import multiprocessing
import threading
import time
import traceback
import uuid

import numpy as np
from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse

from meshine import MeshSizeLimitError
from simcase import DocumentError

from . import run_warnings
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
           "acoustics2d": "simcase.studio.physics2d_acoustics"}
MAX_DONE, MAX_FAILED = 4, 4
RUN_PREFIX = "p2d-"
RECORD_BYTES = 8_000_000
BUSY = "A 2D physics run is running; wait for it to finish or cancel it."
UNKNOWN = "No such run (finished runs are kept a short while; run again)."
CANCELLED = "The run was cancelled; nothing was solved to the end and no result was kept."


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


def regions_of(result, mesh) -> dict:
    """``{"regions": each drawn triangle's region (uint32, base64), "region_names": [...]}`` when the result names
    them for exactly the triangles the record draws (``result.mesh.triangles`` equal to the record's, the kind's
    ``triangle_regions`` one per triangle); else nothing: the page then takes the mesh's connected parts."""
    try:
        arrays = result.arrays()
        names = list(result.mesh.region_names)
        drawn = np.frombuffer(base64.b64decode(mesh["triangles"]), dtype="<u4").reshape(-1, 3)
        own = np.asarray(result.mesh.triangles)
    except (AttributeError, KeyError, TypeError, ValueError):
        return {}
    regions = arrays.get("triangle_regions") if isinstance(arrays, dict) else None
    if regions is None or own.shape != drawn.shape or not np.array_equal(own, drawn) or len(regions) != len(drawn):
        return {}
    regions = np.asarray(regions, dtype=np.int64)
    if regions.size and (regions.min() < 0 or regions.max() >= len(names)):
        return {}
    return {"regions": base64.b64encode(regions.astype("<u4").tobytes()).decode("ascii"), "region_names": names}


def child(module, doc, conn) -> None:
    """In a spawn child: read, mesh, the bound, solve, the record; one message on ``conn``. ``module`` is the
    adapter's module path (the child imports it; an adapter added to ``ADAPTERS`` at run time is found too)."""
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
        record = run_warnings.add(a.record(result), run_warnings.of(result, document))
        record["mesh"].update(regions_of(result, record["mesh"]))     # the cut line's sides (additive)
        if hasattr(a, "digests"):        # SHA-256 of the solve's full-precision arrays (the record stores float32)
            record["result_sha256"] = a.digests(result)
        conn.send(("done", {"record": record, "seconds": time.monotonic() - start}))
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


class Physics2DRuns:
    """The 2D physics runs of one server: at most one running (in a child process), a few finished."""

    def __init__(self):
        self.lock = threading.Lock()
        self.runs: dict[str, Run] = {}
        self.context = multiprocessing.get_context("spawn")

    def start(self, doc: dict) -> dict:
        a, _document = read(doc)
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, a.ID, copy.deepcopy(doc))
            self._prune()
            self.runs[run_id] = run
            parent, child_end = self.context.Pipe(duplex=False)
            run.process = self.context.Process(target=child, args=(a.__name__, run.doc, child_end), daemon=True)
            run.process.start()
            child_end.close()
        threading.Thread(target=self._wait, args=(run, parent), daemon=True).start()
        return {"run": run_id, "status": "running", "adapter": a.ID}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status == "done", MAX_DONE),
                              (lambda r: r.status not in ("running", "done"), MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                del self.runs[k]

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
                        return
                    if kind == "done":
                        record = self._record(run, body)
                        if record is not None:
                            run.record, run.status = record, "done"
                            run.seconds = body["seconds"]
                    else:
                        run.status, run.error = "failed", logged(run.id, body)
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
        extra = a.check_extra(document) if hasattr(a, "check_extra") else {}
        return JSONResponse({"ok": True, "adapter": a.ID, **extra}, headers=NO_STORE)
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path},
                            headers=NO_STORE)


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


@router.post("/api/physics2d/runs/{run_id}/cancel")
def physics2d_cancel(run_id: str):
    try:
        return JSONResponse(runs.cancel(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
