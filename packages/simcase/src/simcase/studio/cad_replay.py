# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Replay the versioned Studio CAD commands in a separate, pinned native worker."""
import base64
import contextlib
import contextvars
import hashlib
import json
import logging
import os
import re
import shutil
import signal
import subprocess
import threading
import time

import numpy as np

from simcase import reader

from . import cad_reply, cad_worker_memory

REVISION = "021f71592a29056834e713a49926b41980b15825"
PROTOCOL = 12  # cad_document_v17.md section 11 (11: section 12; 10: cad_stage7c.md section 1.1; 8: cad_document_v9.md section 8)
#: the reply protocol of an assembly document: 9 from cad_document_v13.md section 9, the same as a part
#: document's from cad_stage7c.md section 1.1 (the patch of each contact) and cad_document_v17.md section 12
ASSEMBLY_PROTOCOL = PROTOCOL


def reply_protocol(doc):
    """The protocol a worker reply to ``doc`` carries: ``ASSEMBLY_PROTOCOL`` for an assembly, else ``PROTOCOL``."""
    return ASSEMBLY_PROTOCOL if isinstance(doc, dict) and doc.get("kind") == "assembly" else PROTOCOL
#: cad_document_v7.md section 10: a document without its files' text, as JSON, is at most this
MAX_BYTES = 128 * 1024
#: section 3: the files' text of a document together (checked by the document readers, not here)
FILE_BYTES = 10 * 1024 * 1024
#: section 10: a CAD request body, refused with HTTP 413 before it is parsed (the files' text as JSON
#: strings, whose escapes at most double it, plus the document)
REQUEST_BYTES = MAX_BYTES + 2 * FILE_BYTES
DOCUMENT_VERSION = 17  # docs/packages/simcase/cad_document_v17.md
_slots = threading.BoundedSemaphore(2)

# ---- stopping a request (stage 8, long CAD requests) --------------------------------------------------
#: the task id of the CAD request being served: the ``X-CAD-Task`` header the page sends, set in the thread that
#: serves the request (``as_task``); None when the request has none
current_task = contextvars.ContextVar("openphysics_cad_task", default=None)
#: a task id as the page writes it (a UUID, or any id of letters, digits and hyphens)
TASK_ID = re.compile(r"[A-Za-z0-9-]{1,64}")
_tasks = {}                    # task id -> its running process
_cancelled_tasks = set()       # task ids whose process ``cancel`` killed
_waiting = set()               # task ids that wait for another request to read the same imports (_reading_imports)
_tasks_lock = threading.Lock()


class Cancelled(Exception):
    """The request's process was killed by ``cancel``, or the run it works for was cancelled."""


#: the run (``cad_runs.Run``) whose thread this is, set by ``cad_runs``; None in a request and in a child process
current_run = contextvars.ContextVar("openphysics_cad_run", default=None)


def stop_if_cancelled():
    """Raise ``Cancelled`` when the run this thread works for was cancelled; for a computation in the server itself."""
    run = current_run.get()
    if run is not None and run.cancelled:
        raise Cancelled(run.id)


class OutOfTime(Exception):
    """The run this thread works for has passed its time limit."""


def stop_if_over():
    """``stop_if_cancelled``, and ``OutOfTime`` once the run is past its time limit: for a long computation in the server
    itself, which no process limit ends."""
    stop_if_cancelled()
    run = current_run.get()
    if run is not None and run.out_of_time():
        raise OutOfTime(run.id)


def cancelled():
    return dict(ok=False, code="CAD_WORKER", params=dict(reason="cancelled"), refused="The CAD request was stopped.")


def as_task(task, operation, *args, **kwargs):
    """``operation(*args, **kwargs)`` with ``task`` (a valid id, else None) as the current task.

    One request per task id: the page sends a fresh id with each request. Two requests running at once under
    the same id share one registration (the second replaces the first's process, and the first's end clears a
    stop meant for the second)."""
    token = current_task.set(task if isinstance(task, str) and TASK_ID.fullmatch(task) else None)
    try:
        return operation(*args, **kwargs)
    finally:
        current_task.reset(token)


#: how this system ends a process and the processes it started: "process_group" (POSIX: the process runs in a
#: session of its own, killed with os.killpg), "process_tree" (Windows: ``taskkill /T``, which follows the
#: processes it started), or "process" (the process alone; its children may outlive it)
KILL_METHOD = ("process_group" if hasattr(os, "killpg")
               else "process_tree" if os.name == "nt" and shutil.which("taskkill") else "process")


def _kill(process):
    """Kill ``process`` and, where the system allows (``KILL_METHOD``), every process it started."""
    try:
        if KILL_METHOD == "process_group":
            os.killpg(process.pid, signal.SIGKILL)
        elif KILL_METHOD == "process_tree":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(process.pid)], capture_output=True, timeout=10, check=False)
            if process.poll() is None:
                process.kill()
        else:
            process.kill()
    except (ProcessLookupError, PermissionError, OSError, subprocess.TimeoutExpired):
        pass


def run_process(args, *, input, timeout, env, memory_mb=None):
    """``subprocess.run(args, input=input, capture_output=True, timeout=timeout, check=True, env=env)`` in a
    process group of its own, registered under the current task so that ``cancel`` can kill it. Raises
    ``subprocess.TimeoutExpired`` at the limit (the group killed), ``Cancelled`` when the task was stopped, and
    ``subprocess.CalledProcessError`` on a non-zero exit. The caller keeps its own slot and releases it.

    ``memory_mb`` (the CAD worker's requests only) is the memory limit in MB: the process is ended once its resident memory
    is past it, and ``cad_worker_memory.OverMemory`` raised.

    A request without a task (no header) runs as ``subprocess.run`` does it. A run's process (its
    model's replay, its mesher, its steady heat) is held by the run instead, as its solve child is, so that
    cancelling the run ends it: it starts under the lock the cancel takes, so a cancelled run starts none."""
    run = current_run.get()
    if run is not None:
        return _run_process_of(run, args, input, timeout, env, memory_mb)
    task = current_task.get()
    if task is None:
        if memory_mb is None:
            return subprocess.run(args, input=input, capture_output=True, timeout=timeout, check=True, env=env)
        return _run_limited(args, input, timeout, env, memory_mb)
    # a session of its own on POSIX (killed as a group), a process group of its own on Windows (taskkill /T)
    own = (dict(start_new_session=True) if os.name != "nt"
           else dict(creationflags=getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)))
    process = subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env, **own)
    with _tasks_lock:
        _tasks[task] = process
    try:
        try:
            with cad_worker_memory.Watch(process, memory_mb) as watch:
                out, err = process.communicate(input, timeout=timeout)
        except subprocess.TimeoutExpired:
            _kill(process)
            process.communicate()
            raise
        with _tasks_lock:
            if task in _cancelled_tasks:
                raise Cancelled(task)
        if process.returncode and watch.over is not None:
            raise watch.over
        if process.returncode:
            raise subprocess.CalledProcessError(process.returncode, args, out, err)
        return subprocess.CompletedProcess(args, 0, out, err)
    finally:
        with _tasks_lock:
            if _tasks.get(task) is process:
                del _tasks[task]
            _cancelled_tasks.discard(task)


def _run_limited(args, input, timeout, env, memory_mb):
    """``subprocess.run(args, input=input, capture_output=True, timeout=timeout, check=True, env=env)``, step by step, with
    the process watched for its memory."""
    with subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env) as process:
        try:
            with cad_worker_memory.Watch(process, memory_mb) as watch:
                out, err = process.communicate(input, timeout=timeout)
        except subprocess.TimeoutExpired as error:
            process.kill()
            if os.name == "nt":                     # as subprocess.run: only there does a second read give what was written
                error.stdout, error.stderr = process.communicate()
            else:
                process.wait()
            raise
        except BaseException:
            process.kill()
            raise
    if process.returncode and watch.over is not None:
        raise watch.over
    if process.returncode:
        raise subprocess.CalledProcessError(process.returncode, args, out, err)
    return subprocess.CompletedProcess(args, 0, out, err)


def _run_process_of(run, args, input, timeout, env, memory_mb):
    with run.lock:
        stop_if_cancelled()
        process = run.process = subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                                 env=env)
    try:
        with cad_worker_memory.Watch(process, memory_mb) as watch:
            out, err = process.communicate(input, timeout=timeout)
    except BaseException:                                   # the limit too: no process outlives its run
        process.kill()
        process.communicate()
        raise
    stop_if_cancelled()
    if process.returncode and watch.over is not None:
        raise watch.over
    if process.returncode:
        raise subprocess.CalledProcessError(process.returncode, args, out, err)
    return subprocess.CompletedProcess(args, 0, out, err)


def cancel(task):
    """Stop the running process of ``task``: {ok: True, stopped: whether one was running, method: how it was
    ended (``KILL_METHOD``), when it was}. The request it served answers CAD_WORKER ``cancelled`` and releases its
    slot as it ends. A cancel that arrives before the request has started its process (between the request's
    arrival and its Popen) finds nothing and answers stopped false; that request then runs to its end or limit."""
    with _tasks_lock:
        if isinstance(task, str) and task in _waiting:
            _cancelled_tasks.add(task)
            return dict(ok=True, stopped=True, method=KILL_METHOD)
        process = _tasks.get(task) if isinstance(task, str) else None
        if process is None or process.poll() is not None:
            return dict(ok=True, stopped=False)
        _cancelled_tasks.add(task)
    _kill(process)
    return dict(ok=True, stopped=True, method=KILL_METHOD)


#: the second face of a display edge that bounds one face (cad_document_v7.md section 10)
NO_FACE = 2**32 - 1


def _packed(values, dtype):
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode("ascii")


def _file_lists(doc):
    """The ``files`` lists ``doc`` carries: its own, and in an assembly each part definition's (version 13 section 1;
    version 16 section 4.2.4 gives an assembly files of its own too)."""
    if not isinstance(doc, dict):
        return []
    lists = [doc.get("files")]
    parts = doc.get("parts")
    if isinstance(parts, list):
        lists += [p.get("files") for p in parts if isinstance(p, dict)]
    return [files for files in lists if isinstance(files, list)]


def _file_text_bytes(doc):
    """The UTF-8 bytes of the files' text that ``doc`` carries (version 7 section 3), each file entry once; 0 without
    files."""
    return sum(len(f["text"].encode("utf-8", "surrogatepass")) for files in _file_lists(doc) for f in files
               if isinstance(f, dict) and isinstance(f.get("text"), str))


def _bare(files):
    return [{k: v for k, v in f.items() if k != "text"} if isinstance(f, dict) else f for f in files]


def _without_text(doc):
    """``doc`` with every file entry written without ``text`` (its own and, in an assembly, each part definition's):
    what the 128 KiB limit measures."""
    if not isinstance(doc, dict):
        return doc
    out = dict(doc, files=_bare(doc["files"])) if isinstance(doc.get("files"), list) else doc
    parts = doc.get("parts")
    if isinstance(parts, list):
        out = dict(out, parts=[dict(p, files=_bare(p["files"])) if isinstance(p, dict) and isinstance(p.get("files"), list)
                               else p for p in parts])
    return out


def _found_worker():
    """The CAD worker to run and where it was found: ``("variable", path)`` for ``OPENPHYSICS_CAD_WORKER``,
    ``("wheel", path)`` for the executable of the installed ``openphysics-cad-worker`` wheel, ``("path", path)`` for
    ``openphysics-cad-worker`` on PATH, or ``(None, None)``."""
    named = os.environ.get("OPENPHYSICS_CAD_WORKER")
    if named:
        return "variable", named
    try:
        from openphysics_cad_worker import executable
    except ImportError:
        pass
    else:
        try:
            return "wheel", str(executable())
        except FileNotFoundError:
            pass
    found = shutil.which("openphysics-cad-worker")
    return ("path", found) if found else (None, None)


def worker_path():
    """The CAD worker to run, or None: ``OPENPHYSICS_CAD_WORKER`` when set, else the executable of the installed
    ``openphysics-cad-worker`` wheel (its ``openphysics_cad_worker`` package), else ``openphysics-cad-worker`` on
    PATH. The installed wheel comes before PATH so that the worker installed with simcase is the one it was
    released with; the variable still names any other build."""
    return _found_worker()[1]


def _installed_version(distribution):
    """The installed version of ``distribution``, or None when it is not installed."""
    import importlib.metadata
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return None


def worker_info():
    """What Studio would run as the CAD worker, without running it (stage 8): whether one is found and where
    (``source``: ``variable``, ``wheel`` or ``path``; null when none), the version of the installed
    ``openphysics-cad-worker`` wheel and of simcase (null when not installed; a wheel of another release is used
    as long as its replies carry the protocol and kernel revision below, so the two may differ), and the protocols
    and the kernel revision Studio accepts in a reply. The executable's path is not given."""
    source, _ = _found_worker()
    return dict(ok=True, found=source is not None, source=source,
                wheel_version=_installed_version("openphysics-cad-worker"), simcase_version=_installed_version("simcase"),
                protocol=PROTOCOL, step_protocol=STEP_PROTOCOL, kernel_commit=REVISION)


#: s, the base of the limit on every request to the worker, beside 3 s per MiB of file text (cad_document_v7.md
#: section 10): 60 s since stage 8 (user's approval), where it was 20 s. Public parts of 0.7 to 1.9 MiB that a repair
#: does not close take 25 to 59 s to be refused, so that the user saw a timeout in place of the reason.
TIME_BASE_S = 60


def request_limit(size):
    """Seconds Studio waits for the worker on a request carrying ``size`` bytes of file text."""
    return TIME_BASE_S + 3 * size / (1024 * 1024)


def time_limit(doc):
    """Seconds Studio waits for the worker on a request carrying ``doc``: ``TIME_BASE_S`` plus 3 s per MiB of
    file text (cad_document_v7.md section 10)."""
    return request_limit(_file_text_bytes(doc))


#: s, the base of the limit on the worker's ``--plc`` replay (the replay for meshing), which samples every face
#: of every body: 60 s since stage 8, as every other request (user's approval); 30 s in stage 7c. Measured: a package
#: of 484 bumps with its underfill 34 to 39 s; the 400-face sweep model F = 400 (holes_f400) 16.4 to 21.8 s across
#: the CI runner and macOS.
PLC_TIME_BASE_S = 60


def plc_time_limit(doc):
    """Seconds Studio waits for the worker's ``--plc`` replay of ``doc``: ``PLC_TIME_BASE_S`` plus 3 s per
    MiB of file text."""
    return PLC_TIME_BASE_S + 3 * _file_text_bytes(doc) / (1024 * 1024)


def _encoded(doc):
    """(request bytes, None) or (None, refusal): the document as the worker reads it, after the
    section 10 limit on its JSON without the files' text."""
    if len(reader.dumps(_without_text(doc), separators=(",", ":"), ensure_ascii=False).encode()) > MAX_BYTES:
        return None, dict(ok=False, code="CAD_SIZE",
                          refused="The CAD document, without its files' text, exceeds 128 KiB.")
    return reader.dumps(doc, separators=(",", ":"), ensure_ascii=False).encode(), None


#: the worker's line on its error output once it has kept the model a ``--plc`` request is about to sample (model.rs)
MODEL_KEPT = b"openphysics: model kept"


def _timed_out(error=None):
    """The refusal of a request stopped at its limit. Where the worker's error output, as far as ``error`` (the
    ``TimeoutExpired``) has it, says that it kept the model before the sampling, it is the refusal of a sampling that ran
    out of time: asked again, the request starts from that model."""
    params = dict(reason="timeout")
    if MODEL_KEPT in (getattr(error, "stderr", None) or b"").splitlines():
        params.update(during="sampling", model_kept=True)
    return dict(ok=False, code="CAD_WORKER", params=params, refused="The CAD worker exceeded its time limit.")


def _stopped(error):
    """The refusal for a worker that ended without a reply (a crash, or a kill by the system): it answers every
    request it can judge, a refusal included, with exit code 0. ``exit`` is its exit code, negative for a signal
    on POSIX. What it wrote to stderr goes to the server's log, not into the reply."""
    log = (error.stderr or b"")[-2000:].decode("utf-8", "replace").strip()
    logging.getLogger(__name__).error("The CAD worker stopped with exit code %s: %s", error.returncode, log)
    return dict(ok=False, code="CAD_WORKER", params=dict(reason="stopped", exit=error.returncode),
                refused="The CAD worker stopped unexpectedly before it could answer.")


def faces_of(result):
    """Every face of a protocol 4 reply in body order, each with the ID of its body.

    Display face IDs follow this order (cad_document_v5.md section 7)."""
    return [dict(face, body=body["id"]) for body in result["bodies"] for face in body["face_table"]]


def _edge_points(edges):
    """The (n, 3) points of the drawn edges' segments: ``edges`` holds the points (lists) of ``json.loads``, or the
    (2k, 3) arrays of ``cad_reply`` meshes, one per edge (a reply's bodies are all read one way)."""
    if edges and isinstance(edges[0], np.ndarray):
        return np.concatenate(edges)
    return np.asarray(edges).reshape(-1, 3)


def _moved(points, motion):
    """``points`` ((n, 3) float, mm) moved by an instance's 4 x 4 ``motion`` (None: not moved) as the worker moves a body
    (placement.rs ``Motion::point``, then ``v3``): ``m[0][i] x + m[1][i] y + m[2][i] z + m[3][i]``, in that order, in
    float64, plus 0 (a negative zero written as 0), so each coordinate is the worker's to the bit (cad_document_v17.md
    section 12)."""
    if motion is None:
        return points
    m = [[float(v) for v in row] for row in motion]
    x, y, z = points[:, 0], points[:, 1], points[:, 2]
    return np.column_stack([m[0][i] * x + m[1][i] * y + m[2][i] * z + m[3][i] + 0.0 for i in range(3)])


def _placed(shared, body):
    """An assembly body's display mesh (protocol 11): the shared mesh it names (``mesh_of``) moved by its ``motion``,
    as a ``cad_reply.Mesh``; its keys leave the body, as a body's ``mesh`` did."""
    holder = shared[body.pop("mesh_of")]
    motion = body.pop("motion")
    mesh = holder["mesh"]
    if not isinstance(mesh, cad_reply.Mesh):
        mesh = cad_reply.Mesh(edge_faces=mesh["edge_faces"], owners=np.asarray(mesh["owners"], dtype=np.int64),
                              triangles=np.asarray(mesh["triangles"], dtype=np.int64).reshape(-1, 3),
                              vertices=np.asarray(mesh["vertices_mm"], dtype=float).reshape(-1, 3),
                              edges=[np.asarray(line, dtype=float).reshape(-1, 3) for line in mesh["edges_mm"]])
    return cad_reply.Mesh(mesh, vertices=_moved(mesh["vertices"], motion),
                          edges=[_moved(line, motion) for line in mesh["edges"]])


def _display(result):
    bodies = result["bodies"]
    shared = result.pop("meshes", None)
    lo = np.min([np.asarray(b["measure"]["bbox"]["min"]) for b in bodies], axis=0) / 1000
    hi = np.max([np.asarray(b["measure"]["bbox"]["max"]) for b in bodies], axis=0) / 1000
    origin = (lo + hi) / 2
    faces, positions, indices, triangle_faces, edges, edge_pairs, edge_first = [], [], [], [], [], [], []
    first = offset = base = segments = 0
    for body in bodies:
        mesh = _placed(shared, body) if shared is not None else body.pop("mesh")
        table = body["face_table"]
        if len(table) != body["measure"]["faces"] or any(f["index"] != i for i, f in enumerate(table)):
            raise ValueError("Incomplete CAD boundary table")
        read = isinstance(mesh, cad_reply.Mesh)       # arrays already (cad_reply.loads), or the lists of json.loads
        # integer arrays even when empty: a body whose kernel tessellation has no triangle (a horn torus) gives
        # empty lists, which numpy would read as floats
        owners = mesh["owners"] if read else np.asarray(mesh["owners"], dtype=np.int64)
        if len(owners) != len(mesh["triangles"]) or np.any(owners < 0) or np.any(owners >= len(table)):
            raise ValueError("Invalid display triangle owner")
        order = np.argsort(owners, kind="stable")
        xyz = (mesh["vertices"] if read else np.asarray(mesh["vertices_mm"], dtype=float).reshape(-1, 3)) / 1000 - origin
        positions.append(xyz)
        triangles = mesh["triangles"] if read else np.asarray(mesh["triangles"], dtype=np.int64).reshape(-1, 3)
        indices.append(triangles[order] + offset)
        triangle_faces.append(owners[order] + base)
        for i, count in enumerate(np.bincount(owners, minlength=len(table))):
            reference = table[i]["reference"]
            faces.append(dict(id=base + i, axis=None, first_triangle=first, triangle_count=int(count),
                              minus=[body["id"]], plus=[], names=[reference] if reference else []))
            first += int(count)
        lines = mesh["edges"] if read else mesh["edges_mm"]
        if len(lines) != len(mesh["edge_faces"]):
            raise ValueError("Invalid display edge faces")
        for line, adjacent in zip(lines, mesh["edge_faces"]):
            if len(line) < 2:
                continue                      # a point, not a drawn edge
            if not 1 <= len(adjacent) <= 2 or any(not 0 <= a < len(table) for a in adjacent):
                raise ValueError("Invalid display edge faces")
            # cad_document_v7.md section 10: two display face IDs per edge (the second 2^32 - 1 for an
            # edge with one face, such as a seam), and the index of the edge's first segment
            edge_first.append(segments)
            edge_pairs.extend((base + adjacent[0], base + adjacent[1] if len(adjacent) == 2 else NO_FACE))
            if read:
                edges.append(np.repeat(line, 2, axis=0)[1:-1])    # p0 p1 p1 p2 ... as the lists below
            else:
                for p, q in zip(line, line[1:]):
                    edges.extend((p, q))
            segments += len(line) - 1
        offset += len(xyz)
        base += len(table)
    return dict(unit="mm", metres_per_unit=0.001, origin_m=origin.tolist(),
                half_extent_m=((hi-lo)/2).tolist(), regions=[dict(name=b["id"], void=False) for b in bodies],
                faces=faces, positions=_packed(np.concatenate(positions), "<f4"),
                indices=_packed(np.concatenate(indices), "<u4"),
                triangle_faces=_packed(np.concatenate(triangle_faces), "<u4"),
                edges=_packed(_edge_points(edges)/1000-origin, "<f4"),
                edge_faces=_packed(edge_pairs, "<u4"), edge_first=_packed(edge_first, "<u4"))


def conditions(doc):
    """The fixed faces {reference: kelvin} of a version 1-6 document and whether any condition is unresolved.

    Only `fixed_temperature` conditions give faces; an unresolved item of any kind counts (version 6
    section 6). The worker has checked the document before a caller relies on the faces."""
    if not isinstance(doc, dict):
        return {}, False
    if "conditions" in doc:
        items = doc["conditions"] if isinstance(doc["conditions"], list) else []
        fixed = {face: c["kelvin"] for c in items if isinstance(c, dict) and c.get("kind") == "fixed_temperature"
                 for face in c.get("faces") or []}
        return fixed, any(isinstance(c, dict) and c.get("unresolved") for c in items)
    fixed = {c["face"]: c["kelvin"] for c in doc.get("fixed_temperatures") or []}
    return fixed, bool(doc.get("pending_temperatures"))


#: what to do when the server has no CAD worker, or one of another release (the order worker_path() looks in): the
#: worker wheel of this release comes with the cad extra of openphysics, which pins it to the release
WORKER_INSTALL = ('Install the CAD worker of this release (openphysics-cad-worker) with pip install "openphysics[cad]", or set '
                  "OPENPHYSICS_CAD_WORKER to the path of a worker built from these sources (tools/studio_cad/build.py).")


def worker_missing():
    """CAD_WORKER ``missing``: no worker is installed or named; the message says what to install."""
    return dict(ok=False, code="CAD_WORKER",
                refused='The CAD worker is not installed on this Studio server. Install the CAD worker of this release (openphysics-cad-worker) with pip install "openphysics[cad]", or set OPENPHYSICS_CAD_WORKER to the path of a worker built from these sources (tools/studio_cad/build.py).',
                params={"reason": "missing"})


def worker_mismatch(expected_protocol, result):
    """CAD_VERSION ``worker``: the installed worker answers another protocol or kernel than this server needs, with
    both sides' protocol and kernel commit in ``params`` and the message."""
    found_protocol, found_kernel = result.get("protocol"), result.get("kernel_commit")
    # a reply without the key gives null in params (section 10) and "none" in the message
    short = lambda k: "none" if k is None else str(k)[:12]
    return dict(ok=False, code="CAD_VERSION",
                refused=(f"The installed CAD worker does not match this Studio server: it answers protocol {'none' if found_protocol is None else found_protocol} "
                         f"and kernel {short(found_kernel)}, and this server needs protocol {expected_protocol} and kernel "
                         f"{short(REVISION)}. " + WORKER_INSTALL),
                params={"reason": "worker", "protocol": found_protocol, "kernel": found_kernel,
                        "expected_protocol": expected_protocol, "expected_kernel": REVISION})


#: cad_document_v16.md section 10: the keys every solid of a version 16 listing carries (section 4.5's
#: ``measure_reliable``, section 4.4's ``open_kind``, section 4.9's ``acceptable``); with the reply's ``issues``
#: and ``tree``, a worker of protocol 10 without them is refused by name instead of read as reliable.
LISTING_SOLID_KEYS = ("measure_reliable", "open_kind", "acceptable")


def worker_lacks(feature, message):
    """CAD_VERSION ``worker_feature``: the installed worker answers but lacks ``feature`` ("plc", "edge_points" or
    "listing")."""
    return dict(ok=False, code="CAD_VERSION", refused=message + " " + WORKER_INSTALL,
                params={"reason": "worker_feature", "feature": feature})


def check_document(doc):
    """Refuse a newer document version without starting a worker; the worker validates the rest."""
    version = doc.get("version") if isinstance(doc, dict) else None
    if isinstance(version, int) and not isinstance(version, bool) and version > DOCUMENT_VERSION:
        return dict(ok=False, code="CAD_VERSION_NEWER", path="/version",
                    refused=f"This CAD document is version {version}, newer than this Studio reads "
                            f"(version {DOCUMENT_VERSION}). Open it in a newer Studio.")
    return None


def _check_sources(result):
    """Protocol 3 to 6: each reference is derived from the one source its face carries, over the faces
    of every body; a source on several faces is unresolved or names one face group (version 7
    section 5), whose faces all carry that one source and the same reference. In an assembly reply
    (protocol 9) the sources are those of each instance's part definition, so every instance's faces are
    checked apart, against its part definition's unresolved sources (cad_document_v13.md section 9)."""
    if result.get("kind") == "assembly":
        unresolved = {p["id"]: p["unresolved_sources"] for p in result["parts"]}
        for instance in dict.fromkeys(b["instance"] for b in result["bodies"]):
            bodies = [b for b in result["bodies"] if b["instance"] == instance]
            _check_sources(dict(bodies=bodies, unresolved_sources=unresolved[bodies[0]["part"]]))
        return
    table, unresolved = faces_of(result), result["unresolved_sources"]
    if not (isinstance(unresolved, list) and all(isinstance(s, str) for s in unresolved)):
        raise ValueError("Invalid unresolved CAD sources")
    carried = {}
    for face in table:
        sources = face["sources"]
        if not (isinstance(sources, list) and all(isinstance(s, str) for s in sources)
                and sources == sorted(set(sources))):
            raise ValueError("Invalid CAD face sources")
        for source in sources:
            carried[source] = carried.get(source, 0) + 1
        if face["reference"] is not None and (len(sources) != 1 or sources[0] in unresolved):
            raise ValueError("A CAD face reference lacks one unique source")
    # A source on several faces is unresolved, or it names a face group (cad_document_v7.md section 5):
    # every face that carries it has it as its one source and they share one reference.
    shared = {s for f in table if len(f["sources"]) > 1 for s in f["sources"]}
    for source in (shared | {s for s, n in carried.items() if n > 1}) - set(unresolved):
        holders = [f for f in table if source in f["sources"]]
        if not all(f["sources"] == [source] and f["reference"] is not None for f in holders) \
                or len({f["reference"] for f in holders}) != 1:
            raise ValueError("A shared CAD source is neither unresolved nor one face group")
    # and a reference names one source: the faces of one group, or one face
    named = {}
    for face in table:
        if face["reference"] is not None:
            named.setdefault(face["reference"], set()).update(face["sources"])
    if any(len(sources) != 1 for sources in named.values()):
        raise ValueError("A CAD face reference names faces of different sources")


def upgrade(doc):
    """The checked version 9 form of a version 1-9 document: {ok: True, document} or a refusal.

    The worker reads and upgrades the document exactly as Studio does (cad_document_v9.md section 9,
    cad_document_v8.md section 9, cad_document_v7.md sections 11 and 13) and writes every object's keys in the writer's order, which json.loads keeps. A
    document error is refused with its code and JSON pointer, as on replay."""
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    problem = check_document(doc)
    if problem:
        return problem
    raw, too_large = _encoded(doc)
    if too_large:
        return too_large
    worker = worker_path()
    if not worker:
        return worker_missing()
    memory_mb = cad_worker_memory.limit_mb()
    if not _slots.acquire(blocking=False):
        return refused("CAD_BUSY", "The CAD worker is busy. Try again.")
    try:
        job = run_process([worker, "--upgrade"], input=raw, timeout=time_limit(doc), env=worker_env(time_limit(doc)),
                          memory_mb=memory_mb)
        result = json.loads(job.stdout)
        if not result["ok"]:
            return result
        if result.get("protocol") != PROTOCOL or result.get("kernel_commit") != REVISION:
            return worker_mismatch(PROTOCOL, result)
        if not isinstance(result["document"], dict) or result["document"].get("version") != DOCUMENT_VERSION:
            raise ValueError("The CAD worker did not return a document of the current version")
        return dict(ok=True, document=result["document"])
    except subprocess.TimeoutExpired:
        return _timed_out()
    except Cancelled:
        return cancelled()
    except cad_worker_memory.OverMemory as error:
        return cad_worker_memory.refusal(error)
    except subprocess.CalledProcessError as error:
        return _stopped(error)
    except (OSError, ValueError, KeyError, TypeError):
        return refused("CAD_WORKER", "The SolidCore worker could not return a valid body.")
    finally:
        _slots.release()


#: version 16 section 5.2: the form of a body ID that a defeature survey names
_SURVEY_BODY = re.compile(r"[A-Za-z0-9_.-]{1,64}")


def replay(doc, *, for_mesh=False, h_mm=None, curve_tolerance_mm=None, edge_points=False, defeature_survey=None,
           face_geometry=None, contact_pairs=False, h_list=None):
    """Replay ``doc`` in the worker; with ``for_mesh``, ask for its PLC (version 6 section 8).

    ``h_mm`` is the run's target size and ``curve_tolerance_mm`` the optional chord tolerance on
    curved faces; both go to the worker's ``--plc`` request, which checks them. ``edge_points`` asks for the exact
    middle points of the curved faces' edges as well (cad_document_v16.md section 17.2). ``contact_pairs`` asks for each
    contact facet's pair of faces and each pair's area (the worker's ``--contact-pairs``, section 18.2.1).

    ``h_list`` (with ``for_mesh``, in place of ``h_mm``) is a list of 1 to 16 target sizes: the worker replays the
    document once and answers each size (``--h-list``), and the result is a list of one result per size, in the
    list's order, each what ``h_mm`` set to that size would return, or a size's own refusal. The request has the time
    limit of one size, ``plc_time_limit``. A refusal of the whole request (the worker busy, missing or stopped at that
    limit) stands on every size. A
    list that is not 1 to 16 numbers is refused with ``CAD_SCHEMA`` at ``/h_list`` before the worker runs.

    ``defeature_survey`` (version 16 section 5.2, "The sizes a body has") names a body whose holes, fillets and
    chamfers the replay lists without removing any (the worker's ``--defeature-survey``). A value that is not of a
    body ID's form is refused with ``CAD_SCHEMA`` at ``/defeature_survey`` before the worker runs.

    ``face_geometry`` (version 16 section 10, "Face geometry") true asks for each plane, cylinder, cone and sphere
    face-table row's ``geometry`` (the worker's ``--face-geometry``); false or None is a plain replay. Any other value
    is refused with ``CAD_SCHEMA`` at ``/face_geometry`` before the worker runs.
    """
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    if h_list is not None:
        listed = isinstance(h_list, (list, tuple)) and 1 <= len(h_list) <= 16 and all(
            isinstance(h, (int, float)) and not isinstance(h, bool) for h in h_list)
        if not (listed and for_mesh and h_mm is None):
            return [dict(ok=False, code="CAD_SCHEMA", path="/h_list",
                         refused="h_list is 1 to 16 sizes in mm, for a mesh, in place of h_mm.")] * (
                len(h_list) if listed else 1)
        return _replay_lines(doc, len(h_list), dict(
            for_mesh=True, h_list=h_list, curve_tolerance_mm=curve_tolerance_mm, edge_points=edge_points,
            defeature_survey=defeature_survey, face_geometry=face_geometry, contact_pairs=contact_pairs))
    return _replay_lines(doc, None, dict(
        for_mesh=for_mesh, h_mm=h_mm, curve_tolerance_mm=curve_tolerance_mm, edge_points=edge_points,
        defeature_survey=defeature_survey, face_geometry=face_geometry, contact_pairs=contact_pairs))


def _imports_of(doc):
    """What ``doc`` imports, a list for each part with an import: its files' SHA-256 by ID and its ``import`` commands with
    the ``repair`` commands on the bodies they make (an open or invalid solid is read for the repair that follows it); and
    whether the document has nothing else to replay."""
    if not isinstance(doc, dict):
        return [], False
    assembly = doc.get("kind") == "assembly"
    wanted, alone = [], not assembly
    for part in doc.get("parts") or [] if assembly else [doc]:
        commands = part.get("commands") if isinstance(part, dict) else None
        commands = [c for c in commands if isinstance(c, dict)] if isinstance(commands, list) else []
        bodies = [c.get("body") for c in commands if c.get("op") == "import"]
        kept = [c for c in commands if c.get("op") == "import" or c.get("op") == "repair" and c.get("body") in bodies]
        alone = alone and len(kept) == len(commands)
        if bodies:
            files = [f for x in (doc, part) for f in x.get("files") or [] if isinstance(f, dict)]
            wanted.append([{str(f.get("id")): f.get("sha256") for f in files}, kept])
    return wanted, alone


def _imports_mark(doc, wanted, worker):
    """The name of the file by which the worker says that the import cache holds what the imports of ``doc`` (``wanted``,
    ``_imports_of``) rest on: of the worker itself, so that an update asks anew, and of what they read. A request's
    fractions are read as ``Decimal``; the worker reads doubles, and so does the key."""
    info = os.stat(worker)
    key = [os.path.abspath(worker), info.st_size, info.st_mtime_ns, REVISION, doc.get("version"), doc.get("unit"), wanted]
    return hashlib.sha256(json.dumps(key, sort_keys=True, default=float).encode()).hexdigest() + ".imports.json"


def _imports_kept(where, mark):
    """Whether the cache still has every file the mark names."""
    try:
        with open(os.path.join(where, mark), encoding="utf-8") as f:
            names = json.load(f)
        return bool(names) and all(os.path.basename(n) == n and os.path.isfile(os.path.join(where, n)) for n in names)
    except (OSError, ValueError, TypeError):
        return False


def _imports_first(doc, raw, worker, limit, memory_mb, only_shown=False):
    """Before a request (``raw``) on a document with imports: where the import cache does not hold them, the worker first
    reads and checks them in a request of their own, with the same ``limit`` (s; cad_document_v7.md section 4), so that they
    and the rest of the request do not share one. Returns the mark for the request's own environment, or None. Nothing is
    sent for a document of imports alone that is ``only_shown``: that request is little more than its imports.

    What it answers is not used: a refused import is refused again by the request itself, in its own words and from the
    cache. Only its time limit and its memory limit (``memory_mb``) end the request too (``subprocess.TimeoutExpired``,
    ``cad_worker_memory.OverMemory``)."""
    where = cache_dir()
    wanted, alone = _imports_of(doc)
    if where is None or not wanted:
        return None
    mark = _imports_mark(doc, wanted, worker)
    if (alone and only_shown) or _imports_kept(where, mark):
        return mark
    with _reading_imports(mark, limit):
        if not _imports_kept(where, mark):          # another request may have read them meanwhile
            try:
                run_process([worker, "--imports-only"], input=raw, timeout=limit, env=worker_env(time_limit(doc), mark),
                            memory_mb=memory_mb)
            except subprocess.CalledProcessError:   # the request itself says what stopped the worker
                pass
            stop_if_cancelled()
    return mark


#: the marks (``_imports_mark``) whose imports a request is reading now
_reading = set()


@contextlib.contextmanager
def _reading_imports(mark, limit):
    """Holds ``mark``: of two requests on the same imports the second waits for the first, for ``limit`` s at most, instead of
    reading them too. A cancel ends the wait as it ends a process (``cancel``)."""
    task, end = current_task.get(), time.monotonic() + limit
    try:
        while True:
            with _tasks_lock:
                if task is not None and task in _cancelled_tasks:
                    raise Cancelled(task)
                if mark not in _reading or time.monotonic() > end:
                    mine = mark not in _reading
                    _reading.add(mark)
                    _waiting.discard(task)
                    break
                if task is not None:
                    _waiting.add(task)
            stop_if_cancelled()
            time.sleep(0.05)
    except Cancelled:
        with _tasks_lock:
            _cancelled_tasks.discard(task)
        raise
    finally:
        with _tasks_lock:
            _waiting.discard(task)
    try:
        yield
    finally:
        if mine:
            with _tasks_lock:
                _reading.discard(mark)


def _replay_lines(doc, sizes, options):
    """``replay`` itself: one result for a plain request (``sizes`` None), or a list of ``sizes`` results, one per
    line of the worker's ``--h-list`` reply; a refusal of the whole request stands on every size."""
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    def each(result):
        return result if sizes is None else [result] * sizes

    for_mesh, edge_points, contact_pairs = options["for_mesh"], options["edge_points"], options["contact_pairs"]
    h_mm, h_list, curve_tolerance_mm = options.get("h_mm"), options.get("h_list"), options["curve_tolerance_mm"]
    defeature_survey, face_geometry = options["defeature_survey"], options["face_geometry"]
    if defeature_survey is not None and not (isinstance(defeature_survey, str)
                                             and _SURVEY_BODY.fullmatch(defeature_survey)):
        return each(dict(ok=False, code="CAD_SCHEMA", path="/defeature_survey",
                         refused="A defeature survey names a body by its ID: 1 to 64 letters, digits, _, . or -."))
    if face_geometry is not None and not isinstance(face_geometry, bool):
        return each(dict(ok=False, code="CAD_SCHEMA", path="/face_geometry", refused="face_geometry is true or false."))
    problem = check_document(doc)
    if problem:
        return each(problem)
    raw, too_large = _encoded(doc)
    if too_large:
        return each(too_large)
    worker = worker_path()
    if not worker:
        return each(worker_missing())
    memory_mb = cad_worker_memory.limit_mb()
    if not _slots.acquire(blocking=False):
        return each(refused("CAD_BUSY", "The CAD worker is busy. Try again."))

    def checked(line):
        """One reply of the worker, checked as Studio reads it: the reply, or a refusal. ``line`` is the reply's bytes,
        or a list holding them, which is emptied so that the bytes are let go once read (``cad_reply``)."""
        try:
            if isinstance(line, list):
                raw = line.pop()
                result = None if for_mesh else cad_reply.loads(raw)
                result = json.loads(raw) if result is None else result
                del raw
            else:
                result = json.loads(line)
            if not result["ok"]:
                return result
            if result.get("protocol") != reply_protocol(doc) or result.get("kernel_commit") != REVISION:
                return worker_mismatch(reply_protocol(doc), result)
            if result.get("stage") not in ("empty", "sketch"):
                _check_sources(result)
            if for_mesh:
                if result.get("stage") in ("empty", "sketch"):
                    return refused("CAD_MESH", "Extrude a solid before meshing.")
                if result.get("plc", {}).get("version") != 2:
                    return worker_lacks("plc", "The installed CAD worker lacks the planar boundary adapter.")
                if edge_points and "edge_points" not in result["plc"]:
                    return worker_lacks("edge_points", "The installed CAD worker gives no points for curved edges.")
                if contact_pairs and "facet_pairs" not in result["plc"]:
                    return worker_lacks("contact_pairs", "The installed CAD worker gives no pairs of faces in its contacts.")
            elif result.get("stage") not in ("empty", "sketch"):
                result["display"] = _display(result)
            return result
        except (ValueError, KeyError, TypeError, IndexError):
            return refused("CAD_WORKER", "The SolidCore worker could not return a valid body.")

    try:
        args = [worker]
        if defeature_survey is not None:
            args.append(f"--defeature-survey={defeature_survey}")
        if face_geometry is True:
            args.append("--face-geometry")
        if for_mesh:
            args.append("--plc")
            if h_mm is not None:
                args.append(f"--h-mm={float(h_mm)!r}")
            if h_list is not None:
                args.append("--h-list=" + ",".join(repr(float(h)) for h in h_list))
            if curve_tolerance_mm is not None:
                args.append(f"--curve-tolerance-mm={float(curve_tolerance_mm)!r}")
            if edge_points:
                args.append("--edge-points")
            if contact_pairs:
                args.append("--contact-pairs")
        # a list of sizes has the one limit of a single size, which the worker gives its own steps too
        limit = plc_time_limit(doc) if for_mesh else time_limit(doc)
        mark = _imports_first(doc, raw, worker, limit, memory_mb, only_shown=not for_mesh)
        job = run_process(args, input=raw, timeout=limit,
                          env=worker_env(time_limit(doc), mark), memory_mb=memory_mb)
        if sizes is None:
            out, job = [job.stdout], None            # the reply's bytes go once read (cad_reply)
            return checked(out)
        lines = job.stdout.splitlines()
        # one line stands for every size: a refusal of the options, or one before the sampling
        if len(lines) == 1:
            lines = lines * sizes
        if len(lines) != sizes:
            raise ValueError("The CAD worker did not answer every size")
        return [checked(line) for line in lines]
    except subprocess.TimeoutExpired as error:
        return each(_timed_out(error))
    except Cancelled:
        return each(cancelled())
    except cad_worker_memory.OverMemory as error:
        return each(cad_worker_memory.refusal(error))
    except subprocess.CalledProcessError as error:
        return each(_stopped(error))
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return each(refused("CAD_WORKER", "The SolidCore worker could not return a valid body."))
    finally:
        _slots.release()


# ---- STEP files (cad_document_v7.md sections 3, 4, 9 and 10) ------------------------------------------

#: the STEP requests keep protocol 8 (cad_document_v9.md section 8): stage 7c changed only the model replies
STEP_PROTOCOL = 8
#: section 3: a C0 control character other than TAB, LF and CR (DEL is allowed); the JSON writers of
#: JavaScript and Python escape these differently, which would break byte stability
_CONTROL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def cache_dir():
    """The directory the server chooses for the worker's import cache (section 4), or None.

    ``OPENPHYSICS_CAD_CACHE`` names it (empty: no cache); otherwise ``$XDG_CACHE_HOME`` or
    ``~/.cache``, then ``openphysics/cad-import``. The directory is made private to this user; one
    that cannot be made, or that another user owns or can write, is not used. The owner and write
    check reads POSIX uid and mode bits only: on Windows it is not made (ACLs are not inspected). A
    missing cache only means reading again: no result depends on it."""
    chosen = os.environ.get("OPENPHYSICS_CAD_CACHE")
    if chosen == "":
        return None
    if chosen is None:
        base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
        chosen = os.path.join(base, "openphysics", "cad-import")
    try:
        os.makedirs(chosen, mode=0o700, exist_ok=True)
        info = os.stat(chosen)
        if hasattr(os, "getuid") and (info.st_uid != os.getuid() or info.st_mode & 0o022):
            return None
        return os.path.abspath(chosen)
    except OSError:
        return None


#: The worker keeps what a request read in the import cache only if the request ended within this many
#: seconds (``worker_env``'s ``budget``).
CACHE_BUDGET_ENV = "OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S"
#: The name of the file that lists what the request's imports rest on, written with them (``_imports_first``).
CACHE_MARK_ENV = "OPENPHYSICS_CAD_STEP_CACHE_MARK"


#: Variables the worker reads for tests alone: the test's own limit on a request's samplings (replay.rs), a switch
#: that leaves no time for a second sampling (sample.rs), the
#: number of kernel calls after which a defeature's removal stops as if out of time (defeature.rs), and the grouped
#: contact route made to fail as a kernel failure would (plc.rs). Tests run the worker directly with them; the server
#: never passes them on (``worker_env``).
WORKER_TEST_ONLY_ENV = ("OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S", "OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING",
                        "OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS", "OPENPHYSICS_CAD_FORCE_GROUP_FAILURE",
                        "OPENPHYSICS_CAD_TEST_SAMPLING_CACHE_OFF")


def worker_env(budget, mark=None):
    """The worker's environment: the server's, with ``OPENPHYSICS_CAD_STEP_CACHE`` set to the import
    cache directory (section 4) or removed when there is none, so the worker never uses a cache the
    server did not choose.

    ``budget`` (s) is the shortest time limit of any request on the same file text, ``time_limit(doc)``: the worker writes what a request read into the cache only when the
    request ended within it. A request the server stops at its limit, or one that only a longer limit let
    finish, so leaves the cache as it was, and a later request on the same text reads as this one did:
    its result does not depend on what the cache holds.

    ``mark`` names the file by which the worker says what the request's imports rest on (``_imports_first``).

    A variable that only tests give the worker (``WORKER_TEST_ONLY_ENV``) is never passed on, so a server whose
    environment happens to hold one answers as any other."""
    env = {k: v for k, v in os.environ.items()
           if k not in ("OPENPHYSICS_CAD_STEP_CACHE", CACHE_BUDGET_ENV, CACHE_MARK_ENV, *WORKER_TEST_ONLY_ENV)}
    where = cache_dir()
    if where is not None:
        env["OPENPHYSICS_CAD_STEP_CACHE"] = where
        env[CACHE_BUDGET_ENV] = repr(float(budget))
        if mark is not None:
            env[CACHE_MARK_ENV] = mark
    return env


def text_digest(text):
    """(sha256, bytes) of a file's text as section 3 defines them: of its UTF-8 encoding."""
    encoded = text.encode("utf-8")
    return hashlib.sha256(encoded).hexdigest(), len(encoded)


def _run_step(request, raw, seconds, doc=None):
    """Run one STEP request of protocol 7 in the worker: its reply, or a refusal. ``doc`` is the document a request replays,
    whose imports go first (``_imports_first``)."""
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    worker = worker_path()
    if not worker:
        return worker_missing()
    memory_mb = cad_worker_memory.limit_mb()
    if not _slots.acquire(blocking=False):
        return refused("CAD_BUSY", "The CAD worker is busy. Try again.")
    try:
        mark = None if doc is None else _imports_first(doc, raw, worker, seconds, memory_mb)
        job = run_process([worker, request], input=raw, timeout=seconds, env=worker_env(seconds, mark),
                          memory_mb=memory_mb)
        result = json.loads(job.stdout)
        if not isinstance(result, dict) or not isinstance(result.get("ok"), bool):
            raise ValueError("not a worker reply")
        if not result["ok"]:
            return result
        if result.get("protocol") != STEP_PROTOCOL or result.get("kernel_commit") != REVISION:
            return worker_mismatch(STEP_PROTOCOL, result)
        return result
    except subprocess.TimeoutExpired:
        return _timed_out()
    except Cancelled:
        return cancelled()
    except cad_worker_memory.OverMemory as error:
        return cad_worker_memory.refusal(error, listing=doc is None)
    except subprocess.CalledProcessError as error:
        return _stopped(error)
    except (OSError, ValueError, KeyError, TypeError):
        return refused("CAD_WORKER", "The SolidCore worker could not return a valid reply.")
    finally:
        _slots.release()


def is_iges(text):
    """Whether ``text`` is an IGES file (cad_document_v16.md section 3, as the worker's ``iges::is_iges``
    reads it): its first line has the Start section letter in column 73, ``S`` (Fixed ASCII), ``C``
    (Compressed ASCII) or ``B`` (Binary), and the sequence number 1 right-aligned in columns 74 to 80,
    led by blanks or zeros (``S      1`` and ``S0000001`` alike). The worker refuses the Compressed and
    Binary forms itself (``CAD_IMPORT`` ``format``)."""
    first = text.split("\n", 1)[0]
    if first.endswith("\r"):
        first = first[:-1]
    b = first.encode("utf-8")
    return (len(b) >= 80 and b[72:73] in (b"S", b"C", b"B") and set(b[73:79]) <= set(b" 0")
            and b[79:80] == b"1")


def step_list(name, text):
    """The solids of a STEP file (section 4, ``--step-list``), or of an IGES file (stage 8b,
    ``--iges-list``, chosen by its first line: :func:`is_iges`), with ``sha256`` and ``bytes`` of
    ``text``; or a refusal. ``name`` is for display only and does not reach the worker: the format
    is decided from the text, not from the file name (cad_document_v16.md section 3)."""
    del name
    try:
        text.encode("utf-8")
    except UnicodeEncodeError:
        return dict(ok=False, code="CAD_IMPORT", params=dict(reason="encoding"),
                    refused="The STEP file is not valid UTF-8 text.")
    if _CONTROL.search(text):
        return dict(ok=False, code="CAD_IMPORT", params=dict(reason="encoding"),
                    refused="The STEP file holds a control character (U+0000 to U+001F) other than CR, LF and TAB.")
    sha256, size = text_digest(text)
    if size > FILE_BYTES:
        return dict(ok=False, code="CAD_IMPORT", params=dict(reason="size", bytes=size, limit=FILE_BYTES),
                    refused=f"A STEP file is at most {FILE_BYTES} bytes.")
    raw = reader.dumps(dict(protocol=STEP_PROTOCOL, text=text), separators=(",", ":"),
                       ensure_ascii=False).encode()
    iges = is_iges(text)
    result = _run_step("--iges-list" if iges else "--step-list", raw, request_limit(size))
    if not result["ok"]:
        return result
    try:
        listed = {key: result[key] for key in ("schema", "system", "warnings", "solids")}
        if iges:
            listed["format"] = result["format"]
        if not isinstance(listed["solids"], list) or not isinstance(listed["warnings"], list):
            raise TypeError("solids and warnings are lists")
        if not all(isinstance(s, dict) for s in listed["solids"]):
            raise TypeError("each solid is an object")
        # cad_document_v16.md section 10: a worker of protocol 10 that lists without version 16's keys (the
        # structured issues, the product tree, each solid's measure_reliable, open_kind and acceptable) is
        # refused by name; Studio would otherwise read its solids' measures as reliable
        if "issues" not in result or "tree" not in result or not all(
                all(k in s for k in LISTING_SOLID_KEYS) for s in listed["solids"]):
            return worker_lacks("listing", "The installed CAD worker lists a file's solids without the keys of "
                                           "CAD document version 16.")
        # cad_document_v16.md section 4.2.1: a STEP file's product tree, null without an assembly
        if result["tree"] is not None and not (isinstance(result["tree"], dict)
                                               and isinstance(result["tree"].get("products"), list)
                                               and isinstance(result["tree"].get("occurrences"), list)):
            raise TypeError("tree is null or holds products and occurrences")
        listed["tree"] = result["tree"]
        # cad_document_v16.md section 4.5: the warnings as structured issues, beside version 7's strings
        if not isinstance(result["issues"], list):
            raise TypeError("issues are a list")
        listed["issues"] = result["issues"]
    except (KeyError, TypeError):
        return dict(ok=False, code="CAD_WORKER", refused="The SolidCore worker could not return a valid reply.")
    return dict(ok=True, **listed, sha256=sha256, bytes=size)


def step_export(doc):
    """One STEP file of the bodies of ``doc`` (section 9, ``--step-export``): ``{"ok", "text",
    "sha256", "bytes"}``, or the replay's own refusal or ``CAD_EXPORT``."""
    problem = check_document(doc)
    if problem:
        return problem
    if isinstance(doc, dict) and doc.get("kind") == "assembly":
        # cad_document_v13.md section 14: an assembly is not exported as STEP in this version; the same refusal
        # as the worker's --step-export and Studio, before any worker starts
        # Studio's words (workspace-cad-ko.mjs), one literal so that studio_model3d_korean.cjs checks it whole
        return dict(ok=False, code="CAD_EXPORT", refused="An assembly cannot be exported to STEP in this version. Export each part from a part document of its own; the mesh and results of the assembly export as usual.",  # noqa: E501
                    path="/kind", params=dict(reason="assembly"))
    raw, too_large = _encoded(doc)
    if too_large:
        return too_large
    result = _run_step("--step-export", raw, time_limit(doc), doc)
    if not result["ok"]:
        return result
    text = result.get("text")
    if not isinstance(text, str) or (result.get("sha256"), result.get("bytes")) != text_digest(text):
        return dict(ok=False, code="CAD_WORKER", refused="The SolidCore worker could not return a valid reply.")
    return dict(ok=True, text=text, sha256=result["sha256"], bytes=result["bytes"])
