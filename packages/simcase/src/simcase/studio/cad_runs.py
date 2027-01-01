# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD study runs as jobs (cad_document_v10.md section 10, draft): ``POST /api/model3d/cad/runs``,
``GET /api/model3d/cad/runs/<run>`` and ``POST /api/model3d/cad/runs/<run>/cancel``.

Starting a run answers the refusals of section 9 up to step 6 at once (no mesh is built for a run
that would be refused), then returns ``{run}``. A server thread meshes the model (``cad_mesh.mesh``,
the steady route's mesh and cache), checks ``CAD_RESULT_LIMIT``, takes the one compute slot and solves
in a child process (``python -m simcase.studio.cad_runs``), which writes one JSON line per phase and
per part of a transient grid and its answer last. Cancel ends the run's process at once, the worker, the
mesher or the solve child (``cad_replay.run_process`` and ``_attempt``), releases the slot,
saves no record and answers ``CAD_RUN_CANCELLED``; a run over ``TIME_LIMIT_S`` ends the same way with
``CAD_RUN_TIMEOUT``. A request without ``study`` is the version 6 steady heat run (``cad_heat.run``),
whose record is ``cad-steady-heat-v4`` (``-v3`` before version 13's rates of held faces).
"""
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
import uuid

from . import cad_heat, cad_limits, cad_measured, cad_memory, cad_mesh, cad_structure_p2, cad_study, cad_sweep

#: the server's time limit for a study run (section 10; the synchronous steady route keeps 180 s)
TIME_LIMIT_S = 900
#: finished runs kept for their answers (cad_stage7d2.md section 6): Studio reads a finished run once, when its
#: poll sees it done, and keeps the record itself; each kept record is outside the budget of kept results
#: (TR4's finest level: 43.8 MB), so only the last two are kept
MAX_FINISHED = 2
RUN_ID = "cad-"


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, **({"params": params} if params else {}))


#: how long a cancel waits for the run's thread to give the compute slot back, or a sweep's to end, once its
#: process is killed
SLOT_WAIT_S = 5
#: cad_stage7c.md sections 1.3 and 1.5: the statuses of a pair a run may use unconfirmed, and its states (with
#: `contact` of cad_document_v17.md section 11)
UNCONFIRMED_STATUSES = ("changed", "ambiguous", "inert")
UNCONFIRMED_STATES = ("bonded", "separated", "contact", "none")


def unconfirmed_pairs(pairs):
    """Whether ``pairs`` is the warning's list (cad_stage7c.md section 1.5): non-empty, each pair exactly
    ``{contact, status, state}`` with a contact tag ``~a|b``, a status and a state of section 1.3."""
    return (isinstance(pairs, list) and len(pairs) > 0 and all(
        isinstance(p, dict) and set(p) == {"contact", "status", "state"}
        and isinstance(p["contact"], str) and p["contact"].startswith("~") and "|" in p["contact"]
        and p["status"] in UNCONFIRMED_STATUSES and p["state"] in UNCONFIRMED_STATES for p in pairs))


def noted(answer, pairs):
    """``answer`` with its record's optional ``unconfirmed_contacts`` after ``versions`` (section 1.6), when
    the run was started with unconfirmed pairs; otherwise ``answer`` as it is."""
    record = answer.get("record") if isinstance(answer, dict) and answer.get("ok") else None
    if not pairs or not isinstance(record, dict) or "versions" not in record:
        return answer
    out = {}
    for key, value in record.items():
        if key != "unconfirmed_contacts":
            out[key] = value
        if key == "versions":
            out["unconfirmed_contacts"] = [dict(contact=p["contact"], status=p["status"], state=p["state"]) for p in pairs]
    return dict(answer, record=out)


class Run:
    def __init__(self, run_id, study, t0=None):
        self.id = run_id
        self.t0 = time.perf_counter() if t0 is None else t0     # measured: from the request
        self.study = study
        self.status = "running"
        self.phase = "mesh"
        self.interval = 0
        self.intervals = int(study["time"]["steps"]) if study is not None and cad_study.transient(study) else 0
        self.started = time.monotonic()
        self.phase_started = self.started
        self.answer = None
        self.process = None
        self.element_order = cad_heat.ABSENT    # a sweep of steady heat runs: its points' order (v16 section 28.1)
        self.cancelled = False
        self.lock = threading.Lock()
        self.slotless = threading.Event()                       # set while the run does not hold the compute slot
        self.slotless.set()
        self.ended = threading.Event()                          # set when the run's thread ends
        self.point = self.points = None                         # a sweep (cad_document_v12.md section 9)
        self.unconfirmed = None                                 # cad_stage7c.md section 1.6
        self.reuse = True                                       # cad_stage7d2.md section 6: False, a full recompute

    def out_of_time(self):
        return time.monotonic() - self.started >= TIME_LIMIT_S

    def view(self):
        with self.lock:
            if self.status == "running":
                elapsed = time.monotonic() - self.started
                estimate = None
                if self.phase == "heat" and self.intervals and self.interval:
                    spent = time.monotonic() - self.phase_started
                    estimate = spent * (self.intervals - self.interval) / self.interval
                out = dict(ok=True, status="running", phase=self.phase, interval=self.interval, intervals=self.intervals,
                           elapsed_s=elapsed, estimate_s=estimate)
                if self.points is not None:
                    out.update(point=self.point, points=self.points)
                return out
            if self.status == "done":
                return dict(ok=True, status="done", **{k: self.answer[k] for k in ("record", "amounts", "current_mesh") if k in self.answer})
            if self.status == "cancelled":
                return dict(status="cancelled", **_refused("CAD_RUN_CANCELLED", "Run cancelled; nothing kept."))
            return dict(status="refused", **{k: v for k, v in self.answer.items() if k != "status"})


def _of_run(run, target, *args):
    """``target(*args)`` with ``run`` as the run of this thread, whose processes its cancel ends."""
    from . import cad_replay
    cad_replay.current_run.set(run)                        # a thread starts with a context of its own
    try:
        target(*args)
    finally:
        run.ended.set()


class _RunSlot:
    """The compute slot as one run takes it: never once the run is cancelled. A cancelled run counts as ended
    while its thread goes on to its next step, so the slot it took then would refuse the run started meanwhile."""

    def __init__(self, jobs, run):
        self.jobs = jobs
        self.run = run

    def claim_slot(self, owner):
        # under the lock that cancel takes: a slot is claimed before the cancel (and seen by start), or not at all
        with self.run.lock:
            got = not self.run.cancelled and self.jobs.claim_slot(owner)
            if got:
                self.run.slotless.clear()
            return got

    def release_slot(self, owner):
        self.jobs.release_slot(owner)
        self.run.slotless.set()


class CadRuns:
    def __init__(self, jobs):
        self.jobs = jobs
        self.runs = {}
        self.lock = threading.Lock()

    def start(self, doc, study=None, h_mm=None, curve_tolerance_mm=None, unconfirmed_contacts=None, reuse=True,
              element_order=cad_heat.ABSENT):
        """Section 10: the refusals up to step 6, or ``{ok, run}`` with the run going on a thread. A run
        started with unconfirmed contact pairs (cad_stage7c.md section 1.6) keeps them in its record; one
        started with ``reuse`` false reuses nothing kept by earlier runs (cad_stage7d2.md section 6)."""
        t0 = time.perf_counter()
        if not isinstance(doc, dict):
            from . import cad_replay
            return cad_replay.replay(doc)
        if not isinstance(reuse, bool):
            return _refused("CAD_SCHEMA", "reuse is true or false.")
        if unconfirmed_contacts is not None and not unconfirmed_pairs(unconfirmed_contacts):
            return _refused("CAD_SCHEMA", "unconfirmed_contacts lists {contact, status, state} pairs.")
        # cad_document_v16.md section 28.1: the steady heat run's element order, never a study's (section 15.1)
        refusal = cad_heat.element_order_refusal(element_order)
        if refusal:
            return refusal
        entry = cad_study.find_study(doc, study) if study is not None else None
        if element_order is not cad_heat.ABSENT and study is not None and \
                (entry is None or entry.get("kind") != "sweep" or entry.get("study") is not None):
            return dict(ok=False, code="CAD_SCHEMA", path="/element_order",
                        refused="element_order is a setting of the steady heat run; a study gives its own.")
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()) or self.jobs.child_running():
                return _refused("CAD_HEAT_BUSY", "A 3D computation is running. Try again when it finishes.")
        if entry is not None and entry.get("kind") == "sweep":
            return self._start_sweep(doc, entry, h_mm, curve_tolerance_mm, t0, unconfirmed_contacts, reuse, element_order)
        if study is None:
            run = Run(RUN_ID + uuid.uuid4().hex[:12], None, t0)
            target = lambda: self._steady(run, doc, h_mm, curve_tolerance_mm, element_order)
        else:
            checked = cad_study.check(doc, study, h_mm, curve_tolerance_mm)
            if "refusal" in checked:
                return checked["refusal"]
            run = Run(RUN_ID + uuid.uuid4().hex[:12], cad_study.timed(checked), t0)
            target = lambda: self._study(run, doc, checked)
        run.unconfirmed = unconfirmed_contacts or None
        run.reuse = reuse
        with self.lock:
            self.runs[run.id] = run
            self._trim()
        threading.Thread(target=_of_run, args=(run, target), name=f"cad-run-{run.id}", daemon=True).start()
        return dict(ok=True, run=run.id)

    def _trim(self):
        """Keep the newest ``MAX_FINISHED`` finished runs (in start order, one run computes at a time); called
        when a run starts and when one finishes, so that no more are ever held."""
        finished = [r for r in self.runs.values() if r.status != "running"]
        for r in finished[:max(0, len(finished) - MAX_FINISHED)]:
            del self.runs[r.id]

    def status(self, run_id):
        run = self.runs.get(run_id)
        if run is None:
            return _refused("CAD_ID_UNKNOWN", f"No run {run_id} is kept on the server.")
        return run.view()

    def cancel(self, run_id):
        run = self.runs.get(run_id)
        if run is None:
            return _refused("CAD_ID_UNKNOWN", f"No run {run_id} is kept on the server.")
        with run.lock:
            if run.status == "running":
                run.cancelled = True
                if run.points is None:                     # a sweep ends on its thread, keeping finished points
                    run.status = "cancelled"
                if run.process is not None and run.process.poll() is None:
                    run.process.kill()
        # its thread gives the slot back, and a sweep's says that it ended: then the next run may start
        (run.slotless if run.points is None else run.ended).wait(SLOT_WAIT_S)
        return run.view()

    def _finish(self, run, answer):
        with run.lock:
            if run.status != "running":
                return
            run.answer = noted(answer, run.unconfirmed)
            run.status = "done" if answer.get("ok") else "refused"
        with self.lock:
            self._trim()

    def _steady(self, run, doc, h_mm, curve_tolerance_mm, element_order=cad_heat.ABSENT):
        try:
            answer = cad_heat.run(doc, h_mm, curve_tolerance_mm=curve_tolerance_mm,
                                  jobs=_RunSlot(self.jobs, run), t0=run.t0, reuse=run.reuse, element_order=element_order)
        except Exception as exc:                          # noqa: BLE001 - the run answers, the server goes on
            answer = _refused("CAD_HEAT", f"The steady heat run failed ({type(exc).__name__}).")
        self._finish(run, answer)

    def _study(self, run, doc, checked):
        try:
            self._finish(run, self._solve(run, doc, checked))
        except Exception as exc:                          # noqa: BLE001
            self._finish(run, _refused("CAD_HEAT", f"The study run failed ({type(exc).__name__})."))

    def _solve(self, run, doc, checked, t0=None):
        prepared, study = checked["prepared"], checked["study"]
        from . import cad_reuse
        slot = _RunSlot(self.jobs, run)
        meshed = cad_study.mesh_run(checked, slot, fresh=not run.reuse)
        if not meshed.get("ok", True):
            return meshed
        if run.cancelled:
            return _refused("CAD_RUN_CANCELLED", "Run cancelled; nothing kept.")
        built, inputs = meshed["built"], meshed["inputs"]
        plan = cad_reuse.plan(inputs, meshed, enabled=run.reuse)
        def payload_of(given):
            # with the run's time left when the child starts, which bounds its order 2 iteration
            left = max(0.0, TIME_LIMIT_S - (time.monotonic() - run.started))
            given = dict(given, **{cad_structure_p2.TIME_LEFT_KEY: left})
            return json.dumps([meshed["volume"], cad_study.plain(given), plan.child()]).encode()
        payload = payload_of(inputs)
        if not slot.claim_slot(run.id):
            return _refused("CAD_HEAT_BUSY", "A 3D computation is running. Try again when it finishes.")
        try:
            child_start = time.perf_counter()
            answer, stop = self._attempt(run, payload)
            if stop is not None:
                return stop
            if cad_structure_p2.retry_after_memory_stop(answer, inputs):
                # cad_document_v16.md section 15.4: an order 2 factorization stopped at the memory limit; the same
                # mesh and inputs are solved once more with the iteration alone, in the time that remains
                remaining = TIME_LIMIT_S - (time.monotonic() - run.started)
                if remaining < cad_structure_p2.RETRY_MIN_S:
                    answer.pop("measured", None)
                    return cad_structure_p2.without_retry(answer, remaining)
                first = answer
                retry = payload_of(dict(inputs, **{cad_structure_p2.RETRY_KEY: True}))
                answer, stop = self._attempt(run, retry)
                if stop is not None:
                    return stop
                answer = cad_structure_p2.with_memory_stop(answer, first)
            child = answer.pop("measured", None)
            if "refused" in answer:
                answer.pop("reuse", None)
                return answer
            reused = plan.finish(answer)
            record = cad_study.record(run.id, doc, study, built, answer, prepared["solid"], meshed["meshes"])
            record["measured"] = cad_measured.measured(run.t0 if t0 is None else t0, child_start, child)
            record["measured"]["reuse"] = reused
            from . import cad_amounts, cad_assembly, cad_current
            record = cad_assembly.with_accepted(record, cad_assembly.accepted_bodies(prepared["solid"]))
            return cad_current.beside(cad_amounts.beside(dict(ok=True, record=record), prepared["solid"]))
        finally:
            slot.release_slot(run.id)

    def _attempt(self, run, payload):
        """One solve child on ``payload``: ``(answer, None)``, or ``(None, refusal)`` when the run was cancelled,
        ran out of time or its child ended without answering."""
        with run.lock:
            if run.cancelled:
                return None, _refused("CAD_RUN_CANCELLED", "Run cancelled; nothing kept.")
            # the solve child runs under the study memory limit (cad_memory); its stderr goes to a file
            # (read only when it ends without answering), so that it cannot block on a full pipe
            errors = tempfile.TemporaryFile()
            limit = cad_limits.limit_mb()
            run.process = cad_memory.popen([sys.executable, "-m", __spec__.name], limit,
                                           stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=errors,
                                           env=cad_limits.child_environment(limit))
        proc = run.process
        feeder = threading.Thread(target=self._feed, args=(proc, payload), daemon=True)
        feeder.start()
        timer = threading.Timer(max(0.0, TIME_LIMIT_S - (time.monotonic() - run.started)), proc.kill)
        timer.start()
        answer = None
        try:
            for line in proc.stdout:
                message = json.loads(line)
                if "phase" in message:
                    with run.lock:
                        if message["phase"] != run.phase:
                            run.phase, run.phase_started = message["phase"], time.monotonic()
                        run.interval = message.get("interval", 0)
                else:
                    answer = message
        finally:
            timer.cancel()
            proc.wait()
        if run.cancelled:
            return None, _refused("CAD_RUN_CANCELLED", "Run cancelled; nothing kept.")
        if answer is None:
            if run.out_of_time():
                return None, cad_mesh.run_timeout()
            errors.seek(0)
            stderr = errors.read()
            failure = cad_memory.child_failure(proc.returncode, stderr, limit)
            if failure is not None:
                return failure, None
            return None, cad_memory.worker_refusal(stderr)
        return answer, None

    # ---- sweeps (cad_document_v12.md sections 9 and 10) ------------------------------------------------

    def _start_sweep(self, doc, sweep, h_mm, curve_tolerance_mm, t0, unconfirmed=None, reuse=True,
                     element_order=cad_heat.ABSENT):
        """A sweep's checks before its first point: the document (the worker's reader), the settings and
        each point's document; then ``{ok, run}`` with the points running in order on a thread."""
        from . import cad_replay
        read = cad_replay.replay(doc)
        if not read.get("ok"):
            return read
        _, refusal = cad_mesh.run_settings(h_mm, curve_tolerance_mm)
        if refusal:
            return refusal
        try:
            docs = [cad_sweep.sweep_point(doc, sweep, k) for k in range(len(sweep["values"]))]
        except (StopIteration, KeyError, TypeError, ValueError) as exc:
            return _refused("CAD_SCHEMA", f"The sweep's parameter does not name a value of the document ({exc}).")
        run = Run(RUN_ID + uuid.uuid4().hex[:12], None, t0)
        run.point, run.points = 0, len(docs)
        run.unconfirmed = unconfirmed or None
        run.reuse = reuse
        run.element_order = element_order
        with self.lock:
            self.runs[run.id] = run
            self._trim()
        threading.Thread(target=_of_run, args=(run, self._sweep, run, doc, sweep, docs, h_mm, curve_tolerance_mm),
                         name=f"cad-run-{run.id}", daemon=True).start()
        return dict(ok=True, run=run.id)

    def _sweep(self, run, doc, sweep, docs, h_mm, curve_tolerance_mm):
        try:
            answer = self._points(run, doc, sweep, docs, h_mm, curve_tolerance_mm)
        except Exception as exc:                          # noqa: BLE001
            answer = _refused("CAD_HEAT", f"The sweep failed ({type(exc).__name__}).")
        with run.lock:
            if answer.get("code") == "CAD_RUN_CANCELLED":
                run.status = "cancelled"
            else:
                run.answer, run.status = noted(answer, run.unconfirmed), "done" if answer.get("ok") else "refused"
        with self.lock:
            self._trim()

    def _points(self, run, doc, sweep, docs, h_mm, curve_tolerance_mm):
        """Each point in the order of ``values``: its checks, meshing (the mesh cache reuses a mesh of the same
        key), the size checks, the solve with its own time limit and its summary; a refused point is recorded
        and the next runs. Cancelling discards the running point and marks it and the rest cancelled."""
        base, points, measures, versions = sweep.get("study"), [], [], None
        accepted = []      # the bodies any point accepted (section 4.9), each once, as the points name them
        for k, point_doc in enumerate(docs):
            if run.cancelled:
                break
            start = time.perf_counter()
            with run.lock:
                run.point, run.phase, run.interval, run.intervals = k, "mesh", 0, 0
                run.started = run.phase_started = time.monotonic()       # each point has its own time limit
            if base is None:
                answer = cad_heat.run(point_doc, h_mm, curve_tolerance_mm=curve_tolerance_mm,
                                      jobs=_RunSlot(self.jobs, run), t0=start, reuse=run.reuse,
                                      element_order=run.element_order)
            else:
                checked = cad_study.check(point_doc, base, h_mm, curve_tolerance_mm)
                if "refusal" in checked:
                    answer = checked["refusal"]
                else:
                    timed = cad_study.timed(checked)
                    with run.lock:
                        run.intervals = int(timed["time"]["steps"]) if cad_study.transient(timed) else 0
                    answer = self._solve(run, point_doc, checked, t0=start)
            if run.cancelled:
                break
            value = sweep["values"][k]
            if answer.get("ok"):
                record = answer["record"]
                versions = versions or record["versions"]
                points.append(dict(value=value, status="done", mesh_key=record["mesh_key"],
                                   mesh=dict(nodes=record["mesh"]["nodes"], tetrahedra=record["mesh"]["tetrahedra"]),
                                   summary=[[name, x] for name, x in cad_sweep.record_summary(record)]))
                measures.append(record["measured"])
                accepted += [b for b in record.get("accepted_bodies", []) if b["body"] not in {a["body"] for a in accepted}]
            else:
                points.append(dict(value=value, status="refused", code=answer.get("code") or "CAD_HEAT",
                                   path=answer.get("path"), params=answer.get("params") or None))
                measures.append(cad_measured.measured(start, time.perf_counter(), None))
        if not points:
            return _refused("CAD_RUN_CANCELLED", "Run cancelled; nothing kept.")
        for k in range(len(points), len(docs)):
            points.append(dict(value=sweep["values"][k], status="cancelled"))
            measures.append(dict(elapsed_s=0.0, phases={}, max_rss_mb=None))
        settings = dict(h_mm=float(h_mm), **({} if curve_tolerance_mm is None
                                              else {"curve_tolerance_mm": float(curve_tolerance_mm)}))
        record = dict(result="cad-sweep-v2", run=run.id, document=doc, study=sweep["id"], settings=settings,
                      versions=versions or _versions(doc, base),
                      values=dict(parameter=sweep["parameter"], points=points),
                      measured=_sweep_measured(run.t0, measures))
        from . import cad_assembly
        return dict(ok=True, record=cad_assembly.with_accepted(cad_assembly.with_instances(record), accepted))

    @staticmethod
    def _feed(proc, payload):
        try:
            proc.stdin.write(payload)
            proc.stdin.close()
        except (BrokenPipeError, OSError):
            pass


def _versions(doc, base):
    """The versions of the base study's records when no point finished: the worker's, the PLC's, the
    adapter's, meshloom's and galerkin's as this server runs them (cad_document_v12.md section 10)."""
    import importlib.metadata
    import meshloom
    from . import cad_replay
    out = dict(cad_kernel=cad_replay.REVISION, cad_protocol=cad_replay.PROTOCOL, plc=2,
               adapter=cad_mesh.ADAPTER_VERSION, meshloom=meshloom.__version__, meshloom_kernel=meshloom.kernel_version(),
               galerkin=importlib.metadata.version("galerkin"))
    if base is None:
        out["heat_adapter"] = cad_heat.HEAT_ADAPTER_VERSION
    else:
        kind = cad_study.find_study(doc, base)["kind"]
        out["analysis_adapter"] = cad_study.STRUCTURAL_ADAPTER_VERSION if kind in cad_study.STRUCTURAL_KINDS \
            else cad_study.ANALYSIS_ADAPTER_VERSION
    return out


def _sweep_measured(t0, points):
    """A sweep's measured: its elapsed time, the seconds of each phase over its points, the largest peak
    memory a point reported, and one entry per point."""
    phases, peaks = {}, [m["max_rss_mb"] for m in points if m["max_rss_mb"] is not None]
    for m in points:
        for name, seconds in m["phases"].items():
            phases[name] = round(phases.get(name, 0.0) + seconds, 3)
    out = dict(elapsed_s=round(time.perf_counter() - t0, 3), phases=phases, max_rss_mb=max(peaks) if peaks else None)
    from . import cad_measured
    factors = cad_measured.combined_factors(points)
    if factors is not None:
        out["factors"] = factors          # cad_document_v14.md section 10: after max_rss_mb, before points
    out["points"] = points
    return out


def _child():
    clock = cad_measured.Clock()
    limit = cad_memory.enter_child(cad_memory.emit_refusal_line(int(os.environ.get(cad_memory.CAP_ENV) or 0),
                                                               measured=lambda: cad_measured.child_measured(clock)))
    volume_mesh, inputs, *share = json.load(sys.stdin)
    cad_structure_p2.take_time_left(inputs)

    def say(message):
        sys.stdout.write(json.dumps(message, separators=(",", ":"), allow_nan=False) + "\n")
        sys.stdout.flush()

    def report(phase, interval=0, timing_only=False):
        # timing_only: a coupled loop switching solves inside an interval; the clock follows it, the progress
        # (phase and interval shown to the user) does not, so that it does not flicker once per iterate
        clock.enter(phase)
        if not timing_only:
            say(dict(phase=phase, interval=interval))

    say(dict(phase="mesh", interval=0))
    from simcase import record_factorizations
    try:
        with record_factorizations(on_factor=clock.factored):
            answer = cad_study.solve(volume_mesh, inputs, report=report, reuse=share[0] if share else None)
    except MemoryError as exc:
        # the backstop's refusal; without a backstop (macOS) the watchdog did not fire: the generic failure
        answer = (cad_memory.memory_error_refusal(limit if limit is not None else cad_limits.limit_mb())
                  or dict(ok=False, code="CAD_HEAT", refused=f"The solve ran out of memory: {exc!r}"))
    except (ArithmeticError, RuntimeError, ValueError) as exc:
        answer = dict(ok=False, code="CAD_HEAT", refused=str(exc))
    answer["measured"] = cad_measured.child_measured(clock)
    say(answer)


if __name__ == "__main__":
    _child()
