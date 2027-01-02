# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D frames: ``POST /api/frame/check``, ``POST /api/frame/run`` and ``/api/frame/runs/...``.

One route runs the three frame document types (``mechanics.frame3d``, ``mechanics.frame_modes3d`` and
``mechanics.frame_buckling3d``) through the public simcase API (``Document`` and ``run``); the page renders its fields
from ``GET /api/form/{type}`` (``form_api``).

- The check answers the reader's verdict (code, path and message), the counts (document and galerkin members, nodes),
  the information and warning items (``W-NODE-ON-MEMBER``, shown on the node its path names), the model the page draws (nodes in
  metres, the document members' ends and each document member's local axes from ``simcase.frame_member_axes``),
  the members of a modes or buckling document that are solved in one part, and an estimated solve time.
- Studio runs at most ``N_RUN`` galerkin members. The registered bound was 23,000, from static runs through the route
  without the page (23,725 members took 55.0 s and 27,729 took 80.0 s); timed through the page (Run to drawn results,
  headless Chromium, a one-thread server) a static run at that bound took a median 61.4 s against its 60 s bound
  (registered, not met). After that measurement the bound was lowered to 21,000, so that Studio does not offer a size
  measured over its limit: through the page 21,900 members took a median 57.0 s (two runs). A record of
  ``RECORD_BYTES`` holds about 30,000 members (2.1 kB each), so time binds. A larger document is refused in Studio's
  words before solving, with what still runs it; the kind's own bound is 200,000.
- A run solves in a **spawn child process** (``Cancel`` terminates it); the parent keeps the record. At most one run
  runs; finished runs are kept up to ``HELD_BYTES`` of records, the oldest freed first (the newest always kept).

The record ``studio-frame-run-v1`` holds the document and its SHA-256, the summary's values, and, as little-endian
base64: the galerkin nodes (float64, m) and members (int32 ends, document member, part k of n), each document member's
local axes (float64, rows x̂ ŷ ẑ); for a static run (and a buckling run's prestress normal force) every station
array the page shows or draws, float64: ``position``, ``station_displacement``, ``station_rotation`` and the six section
forces, with the nodal displacement, rotation, reactions, applied loads and spring forces; for modes and buckling the
factors (float64) and the shape vectors (float32, drawn only). ``result_sha256`` is the SHA-256 of every full-precision
result array; ``warnings`` (``run_warnings``), when the document or the run raised any.
"""
from __future__ import annotations

import base64
import copy
import hashlib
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

from physmat.units import DIAGNOSTIC_CODES
from simcase import Document, DocumentError, frame_member_axes, frame_model

from . import frame_large, run_warnings
from .bodies import RequestRefused, exact_json, read_envelope
from .child_end import receive, stop

router = APIRouter()
_log = logging.getLogger("simcase.studio")
TRACEBACK_CHARS = 8000       # the end of a child's traceback the server logs
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
RECORD = "studio-frame-run-v1"
STATIC, MODES, BUCKLING = "mechanics.frame3d", "mechanics.frame_modes3d", "mechanics.frame_buckling3d"
LARGE = "mechanics.frame_large_displacement3d"
TYPES = (STATIC, MODES, BUCKLING, LARGE)
#: a finished run's statuses that hold a record ("stopped": a large-displacement path that stopped before its end)
FINISHED = ("done", "stopped")
BLOCK = "geometry.frame"
#: Studio's run bound in galerkin members: chosen after the F9 measurement (see the module docstring)
N_RUN = 21_000
RECORD_BYTES = 64_000_000
HELD_BYTES = 256_000_000
MAX_DONE, MAX_FAILED = 8, 4
RUN_PREFIX = "frame-"
BUSY = "A frame run is running; wait for it to finish or cancel it."
UNKNOWN = "No such run (finished runs are kept a short while; run again)."
CANCELLED = "The run was cancelled; nothing was solved to the end and no result was kept."
#: estimated seconds a (M / 8330) ** b of M galerkin members on one thread (one machine): static runs through this
#: route (18,492 to 27,729 members: read, solve, summary and record), and six-mode engine solves of 3,848 to 45,136
#: members (the route's reading and summary add to those); buckling is their sum
ESTIMATE = {STATIC: (7.01, 2.00), MODES: (9.38, 2.20)}
#: the station arrays of a static record (float64) and the nodal arrays
STATION = ("position", "station_displacement", "station_rotation", "normal_force", "shear_force", "torsional_moment",
           "bending_moment")
NODAL = ("displacement", "rotation", "reaction_force", "reaction_moment", "applied_force", "applied_moment",
         "spring_force", "spring_moment")
SHAPES = {MODES: ("frequency", ("mode_displacement", "mode_rotation"), ("modal_mass", "torsion_energy_fraction")),
          BUCKLING: ("load_factor", ("buckling_displacement", "buckling_rotation"), ("torsion_energy_fraction",))}


class Refused(Exception):
    def __init__(self, status, message, code=None, path=None):
        super().__init__(message)
        self.status, self.message, self.code, self.path = status, message, code, path


def b64(array, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(np.asarray(array), dtype=np.dtype(dtype).newbyteorder("<"))
                            .tobytes()).decode("ascii")


def text_of(tree) -> str:
    """Canonical JSON of a document (numbers as the floats ``json.loads`` gives)."""
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=float)


def kind_of(doc) -> str | None:
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict) or len(physics) != 1:
        return None
    entry = next(iter(physics.values()))
    return entry.get("type") if isinstance(entry, dict) else None


def estimate(kind, count) -> float | None:
    """Estimated solve seconds of ``count`` galerkin members (one thread, the machine the fit was measured on); a
    large-displacement path's estimate is ``frame_large.estimate``."""
    if kind not in (STATIC, MODES, BUCKLING) or not count:
        return None
    seconds = sum(a * (count / 8330) ** b for k, (a, b) in ESTIMATE.items()
                  if k == kind or (kind == BUCKLING))
    return float(seconds)


def read(doc: dict) -> Document:
    """The document as simcase reads it, or ``Refused`` (400) in the reader's words; another type by name."""
    kind = kind_of(doc)
    if kind not in TYPES:
        raise Refused(400, f"Frames runs {', '.join(TYPES)} documents with one physics entry; this document's type "
                           f"is {kind!r}.", code="E-CONTRACT", path="physics")
    try:
        d = Document.from_dict(copy.deepcopy(doc))
        d.validate()
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None), path=getattr(exc, "path", None)) from exc
    return d


#: what still runs a frame over Studio's bound: measured with ``python -m simcase run`` on one thread
LARGER_RUN = "a static frame of 34,510 galerkin members ran there in about 2 minutes on one thread"


def size_refusal(count) -> Refused | None:
    if count is None or count <= N_RUN:
        return None
    return Refused(400, f"the frame has {count} galerkin members; Studio runs at most {N_RUN} (a static run of that "
                        "size takes about a minute here). The same document runs from Python (simcase.run) or the "
                        f"command line (python -m simcase run <document>): {LARGER_RUN}. Or use fewer parts per "
                        "member.", code="E-DOMAIN", path=f"{BLOCK}.subdivision_count")


def path_refusal(document, count) -> Refused | None:
    """A large-displacement path over Studio's time, in size words (``frame_large.refusal``), or None."""
    if kind_of(document.data) != LARGE:
        return None
    found = frame_large.refusal(document, count)
    return None if found is None else Refused(400, found[0], code="E-DOMAIN", path=found[1])


def model_of(document):
    """The kind's galerkin model of a read document; a refusal it raises (a section galerkin cannot use) in its words."""
    return _refusing(frame_model, document)


def _refusing(function, *args):
    """``function(*args)``; a refusal of the kind as the page's answer, with its code and path."""
    try:
        return function(*args)
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None), path=getattr(exc, "path", None)) from exc


def one_part_members(doc: dict, model) -> list[str]:
    """The document members of a modes or buckling document solved in one part (no interior node: their own modes
    are not resolved)."""
    if kind_of(doc) not in (MODES, BUCKLING):
        return []
    return [name for name in model.member_names if len(model.elements_of[name]) == 1]


def drawn_model(model, document) -> dict:
    """What the page draws before a run: the galerkin nodes (m; the document's nodes first, by name, then the interior
    nodes of split members), the document members' ends and axes, and each document member's section (shape and SI
    dimensions) for the true-size outline."""
    first = [model.elements_of[name][0] for name in model.member_names]
    last = [model.elements_of[name][-1] for name in model.member_names]
    axes = _refusing(frame_member_axes, document, model)
    ends = np.array([[model.members[i].start, model.members[j].end] for i, j in zip(first, last)], dtype=np.int64)
    return {"nodes": b64(model.nodes, "f8"), "node_count": int(len(model.nodes)), "doc_nodes": int(model.doc_nodes),
            "node_names": list(model.node_names[:model.doc_nodes]), "member_names": list(model.member_names),
            "member_ends": b64(ends, "i4"), "axes": b64(np.asarray(axes).reshape(len(first), 9), "f8"),
            "parts": [len(model.elements_of[name]) for name in model.member_names],
            "sections": {name: {k: v for k, v in sec.items()} for name, sec in document.si["geometry"]["frame"]["sections"].items()},
            "member_sections": [document.si["geometry"]["frame"]["members"][name]["section"] for name in model.member_names]}


def drawn_loads(document, model) -> dict:
    """The document's loads as the page draws them, in SI and global axes (a load in a member's local axes is turned
    with that member's axes): nodal forces and moments at node indices, point forces and moments, linear segments and
    whole-member line loads at a document member index and a distance from its start, gravity, and per member the
    station spacing (part length over station count - 1, static only) that a jump at a point load is read against."""
    p = next(iter(document.si["physics"].values()))
    names = {name: k for k, name in enumerate(model.member_names)}
    axes = np.asarray(frame_member_axes(document, model))

    def turned(k, value, load):
        v = np.asarray(value, dtype=float)
        return (axes[k].T @ v if load.get("axes", "global") == "local" else v).tolist()

    out = {"nodal": [], "points": [], "segments": [], "lines": [], "gravity": None, "spacing": None}
    for load in p.get("nodal_loads") or []:
        a = model.node_index[load["node"]]
        for key in ("force", "moment"):
            if key in load:
                out["nodal"].append({"node": a, "what": key, "value": [float(v) for v in load[key]]})
    for index, load in enumerate(p.get("member_loads") or []):
        k = names[load["member"]]
        if "distance" in load:
            for key in ("force", "moment"):
                if key in load:
                    out["points"].append({"member": k, "load": index, "what": key, "distance": float(load["distance"]),
                                          "value": turned(k, load[key], load)})
        elif "line_force_density" in load:
            qa = turned(k, load["line_force_density"], load)
            qb = turned(k, load.get("line_force_density_end", load["line_force_density"]), load)
            if "from" in load or "line_force_density_end" in load:
                start = model.nodes[model.members[model.elements_of[load["member"]][0]].start]
                end = model.nodes[model.members[model.elements_of[load["member"]][-1]].end]
                total = float(np.linalg.norm(end - start))
                f0, f1 = (float(load["from"]), float(load["to"])) if "from" in load else (0.0, total)
                out["segments"].append({"member": k, "load": index, "from": f0, "to": f1, "start": qa, "end": qb})
            else:
                out["lines"].append({"member": k, "load": index, "value": qa})
    if "gravitational_acceleration" in p:
        out["gravity"] = [float(v) for v in p["gravitational_acceleration"]]
    stations = p.get("station_count", 11) if kind_of(document.data) == STATIC else None
    if stations:
        spacing = []
        for name in model.member_names:
            i = model.elements_of[name][0]
            length = float(np.linalg.norm(model.nodes[model.members[i].end] - model.nodes[model.members[i].start]))
            spacing.append(length / (int(stations) - 1))
        out["spacing"] = spacing
    return out


def check(doc: dict) -> dict:
    """The page's check of a document: the reader's verdict, then the counts and the drawn model."""
    document = read(doc)
    model = model_of(document)
    count = len(model.members)
    info = [{"code": d.code, "path": d.path, "message": d.message} for d in document.diagnostics
            if str(d.code).startswith(("I-", "W-")) and d.acknowledged is None]
    over = size_refusal(count) or path_refusal(document, count)
    drawn = drawn_model(model, document)
    path = frame_large.estimate(document, count) if kind_of(doc) == LARGE else None
    return {"ok": True, "kind": kind_of(doc), "members": len(model.member_names), "galerkin_members": count,
            "run_bound": N_RUN, "path_estimate": path,
            "nodes": int(len(model.nodes)), "document_nodes": int(model.doc_nodes), "information": info,
            "one_part_members": one_part_members(doc, model), "estimated_seconds": estimate(kind_of(doc), count),
            "runnable": over is None, "run_refusal": None if over is None else
            {"detail": over.message, "code": over.code, "path": over.path}, "model": drawn,
            "loads": drawn_loads(document, model)}


# ----------------------------------------------------------------------------- the record

def digests(result) -> dict:
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in result.arrays().items()}


def _values(result) -> dict:
    s = result.summary()
    keep = ("engine", "frame", "strain_energy", "maximum_displacement", "maximum_normal_stress",
            "maximum_normal_stress_not_available", "reactions", "springs", "equilibrium_residual", "frequency",
            "modal_mass", "torsion_energy_fraction", "load_factor", "field_units")
    return {k: s[k] for k in keep if k in s}


def record_body(result) -> dict:
    """The run's arrays and values (the parent adds the run id and the document)."""
    kind = result.physics_type
    if kind == LARGE:
        found = run_warnings.of(result)
        return run_warnings.add(frame_large.record_body(result, b64, drawn_model, drawn_loads, found, RECORD_BYTES),
                                found)
    a = result.arrays()
    m = result.model
    parts = np.array([m.element_part[i] for i in range(len(m.members))], dtype=np.int64).reshape(-1, 2)
    out = {"kind": kind, "values": _values(result), "result_sha256": digests(result),
           "loads": drawn_loads(result.doc, m),
           "model": {**drawn_model(m, result.doc), "connectivity": b64(a["member_connectivity"], "i4"),
                     "member_of_element": b64(a["member_of_element"], "i4"), "element_part": b64(parts, "i4"),
                     "galerkin_members": int(len(m.members))}}
    if kind == STATIC:
        stations = int(a["position"].shape[1])
        out["stations"] = {"count": stations, **{k: {"shape": list(a[k].shape), "values": b64(a[k], "f8")}
                                                  for k in STATION}}
        out["nodal"] = {k: b64(a[k], "f8") for k in NODAL}
        offsets = np.asarray(a["section_point_offsets"])
        out["normal_stress_points"] = b64(offsets, "i4")
    else:
        factor, vectors, extra = SHAPES[kind]
        out["modes"] = {"factor_name": factor, "factor": b64(a[factor], "f8"), "count": int(len(a[factor])),
                        **{k: b64(a[k], "f8") for k in extra},
                        **{k: b64(a[k], "f4") for k in vectors}}
        if kind == BUCKLING:
            out["prestress_normal_force"] = {"shape": list(a["normal_force"].shape),
                                             "values": b64(a["normal_force"], "f8")}
    return run_warnings.add(out, run_warnings.of(result))


def record_text(record) -> str:
    """The record as the record route sends it (``reader.dumps``, as ``exact_json`` writes a reply)."""
    from simcase import reader
    return reader.dumps(record, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def record_of(run_id, doc_tree, body, seconds=None, keep_size=False, status="done") -> dict:
    out = {"result": RECORD, "run": run_id, "document": doc_tree,
           "document_sha256": hashlib.sha256(text_of(doc_tree).encode("utf-8")).hexdigest(), "seconds": seconds,
           **body}
    if status != "done":
        out["status"] = status
    text = record_text(out)
    size = len(text.encode("utf-8"))
    if size > RECORD_BYTES:
        raise Refused(400, f"the record has {size} bytes; Studio keeps at most {RECORD_BYTES} (fewer parts per "
                           "member)", code="E-DOMAIN", path=f"{BLOCK}.subdivision_count")
    return {**out, "_text": text} if keep_size else out


def logged(run_id, body: dict) -> dict:
    """A child's answer without its traceback, which goes to the server log (the reply says to look there)."""
    body = dict(body)
    trace = body.pop("traceback", None)
    if trace is not None:
        _log.error("3D frames run %s failed unexpectedly (%s):\n%s", run_id, body.get("type"), trace)
    return body


# ----------------------------------------------------------------------------- the child

def child(doc, conn) -> None:
    """In a spawn child: read, the bound, solve, the record's body; one message on ``conn``."""
    try:
        from simcase import run as simcase_run
        start = time.monotonic()
        document = read(doc)
        model = model_of(document)
        over = size_refusal(len(model.members))
        if over is not None:
            conn.send(("refused", {"detail": over.message, "code": over.code, "path": over.path}))
            return
        if over is None:
            over = path_refusal(document, len(model.members))
        if over is not None:
            conn.send(("refused", {"detail": over.message, "code": over.code, "path": over.path}))
            return
        conn.send(("counted", {"galerkin_members": len(model.members)}))
        if kind_of(doc) != LARGE:
            result = simcase_run(document, verbose=False)
            conn.send(("done", {"body": record_body(result), "seconds": time.monotonic() - start}))
            return
        on_event = frame_large.time_stop(lambda what, body: conn.send((what, body)), start)
        try:
            result, status = simcase_run(document, verbose=False, on_event=on_event), "done"
        except DocumentError as exc:
            if getattr(exc, "code", None) != "E-PATH-STOPPED" or getattr(exc, "partial", None) is None:
                raise
            result, status = exc.partial, "stopped"         # a stopped path is a result: the states so far
        conn.send((status, {"body": record_body(result), "seconds": time.monotonic() - start}))
    except Refused as exc:
        conn.send(("refused", {"detail": exc.message, "code": exc.code, "path": exc.path}))
    except DocumentError as exc:
        conn.send(("refused", {"detail": str(exc), "code": getattr(exc, "code", None),
                               "path": getattr(exc, "path", None)}))
    except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the type kept, the traceback logged
        conn.send(("failed", {"detail": "The run failed unexpectedly; see the server log.", "code": None,
                              "path": None, "type": type(exc).__name__, "message": str(exc)[:500],
                              "traceback": traceback.format_exc()[-TRACEBACK_CHARS:]}))
    finally:
        conn.close()


# ----------------------------------------------------------------------------- runs

class Run:
    def __init__(self, run_id, doc):
        self.id, self.doc = run_id, doc
        self.status, self.error, self.record, self.process = "running", None, None, None
        self.started, self.seconds, self.members, self.nbytes, self.text = time.monotonic(), None, None, 0, None
        self.progress = None


class FrameRuns:
    """The frame runs of one server: at most one running (in a child process), finished ones within a byte cap."""

    def __init__(self):
        self.lock = threading.Lock()
        self.runs: dict[str, Run] = {}
        self.context = multiprocessing.get_context("spawn")

    def start(self, doc: dict) -> dict:
        """Start a run: the type is checked here; the child reads the document, refuses one over ``N_RUN`` before
        solving (the run then fails with that refusal, its code and path) and solves (the page's check said both
        before)."""
        kind = kind_of(doc)
        if kind not in TYPES:
            read(doc)                                   # the refusal in its words
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, copy.deepcopy(doc))
            self._prune()
            self.runs[run_id] = run
            parent, child_end = self.context.Pipe(duplex=False)
            run.process = self.context.Process(target=child, args=(run.doc, child_end), daemon=True)
            run.process.start()
            child_end.close()
        threading.Thread(target=self._wait, args=(run, parent), daemon=True).start()
        return {"run": run_id, "status": "running"}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status in FINISHED, MAX_DONE),
                              (lambda r: r.status not in ("running", *FINISHED), MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                del self.runs[k]
        done = [r for r in self.runs.values() if r.status in FINISHED]
        total = sum(r.nbytes for r in done)
        for r in done[:-1]:                      # the oldest first; the newest is always kept
            if total <= HELD_BYTES:
                break
            total -= r.nbytes
            del self.runs[r.id]

    def _wait(self, run: Run, conn) -> None:
        try:
            while True:
                try:
                    kind, body = receive(conn, run.process)
                except (EOFError, OSError):
                    with self.lock:
                        if run.status == "running":
                            run.status, run.error = "failed", {"detail": "The run's process ended without a result.",
                                                               "code": None, "path": None}
                    return
                if kind == "counted":
                    with self.lock:
                        run.members = body["galerkin_members"]
                    continue
                if kind == "progress":
                    with self.lock:
                        run.progress = dict(body)
                    continue
                with self.lock:
                    if run.status != "running":          # cancelled meanwhile: nothing is kept
                        return
                    if kind in FINISHED:
                        try:
                            run.record = record_of(run.id, run.doc, body["body"], body["seconds"], keep_size=True,
                                                   status=kind)
                            run.text = run.record.pop("_text").encode("utf-8")      # sent as it is, once made
                            run.nbytes = len(run.text)
                            run.seconds, run.status = body["seconds"], kind
                            self._prune()
                        except Refused as exc:
                            run.status, run.error = "failed", {"detail": exc.message, "code": exc.code,
                                                               "path": exc.path}
                    else:
                        run.status, run.error = "failed", logged(run.id, body)
                return
        finally:
            conn.close()
            if run.process is not None:
                run.process.join(timeout=5)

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
        out = {"run": run.id, "status": run.status}
        if run.members is not None:
            out["galerkin_members"] = run.members
        if run.progress is not None:
            out["progress"] = run.progress
        if run.error:
            out["error"] = {**run.error, **_korean(run.error.get("code"))}
        if run.status in FINISHED:
            out["seconds"] = run.seconds
        return out

    def record(self, run_id) -> dict:
        run = self.get(run_id)
        if run.status not in FINISHED:
            raise Refused(409, f"run {run_id} is {run.status}; its record exists once it is done")
        return run.record

    def record_bytes(self, run_id) -> bytes:
        """The record's JSON as the route sends it (written once, when the run finished)."""
        self.record(run_id)
        return self.get(run_id).text


runs = FrameRuns()


def _korean(code) -> dict:
    """``{"korean": the registry's short Korean sentence of a code}``, or nothing: the page shows it before the refusal's
    own words, which are English."""
    entry = DIAGNOSTIC_CODES.get(code) if code else None
    return {"korean": entry["ko"]} if entry else {}


def _refusal(exc: Refused):
    body = {"detail": exc.message, **_korean(exc.code)}
    if exc.code:
        body["code"] = exc.code
    if exc.path:
        body["path"] = exc.path
    return JSONResponse(body, status_code=exc.status, headers=NO_STORE)


def _found(found):
    return "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found)


@router.post("/api/frame/check")
async def frame_check(request: Request):
    """``{ok: true, ...}`` (see ``check``) or ``{ok: false, detail, code, path}`` in the reader's words."""
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        d = found[0]
        return JSONResponse({"ok": False, "detail": _found(found), "code": d.code, "path": d.path, **_korean(d.code)},
                            headers=NO_STORE)
    try:
        return exact_json(await run_in_threadpool(check, tree["doc"]))
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path, **_korean(exc.code)},
                            headers=NO_STORE)


@router.post("/api/frame/run")
async def frame_run(request: Request):
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        d = found[0]
        return JSONResponse({"detail": _found(found), "code": d.code, "path": d.path}, status_code=400,
                            headers=NO_STORE)
    try:
        return JSONResponse(await run_in_threadpool(runs.start, tree["doc"]), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/frame/runs/{run_id}")
def frame_status(run_id: str):
    try:
        return JSONResponse(runs.status(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/frame/runs/{run_id}/record")
def frame_record(run_id: str):
    from fastapi.responses import Response
    try:
        return Response(runs.record_bytes(run_id), media_type="application/json", headers={"Cache-Control": "no-store"})
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/frame/runs/{run_id}/cancel")
def frame_cancel(run_id: str):
    try:
        return JSONResponse(runs.cancel(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
