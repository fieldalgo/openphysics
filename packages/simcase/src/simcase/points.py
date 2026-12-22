# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Run a list of document points, in this process or in worker processes.

``run_points(points, workers=None)`` runs each point as the optimizer and the uncertainty driver run
one: read the document, run it, and return its ``summary.json`` as data. With ``workers=None`` the
points run here, one after another. With ``workers=N`` they run in N worker processes:

- **Start method.** Workers are started with the ``spawn`` start method on every OS, so Linux
  behaves as macOS and Windows do.
- **No state in a worker.** It receives one point at a time and keeps nothing between points, so
  a result does not depend on which worker ran it or in which order.
- **One thread each.** Each worker starts with the BLAS and OpenMP thread variables
  (``BLAS_VARIABLES``) set to 1, so N workers use about N cores. The variables are set in this
  process's environment only while a worker starts, under a lock, and then restored.
- **A worker that ends without a result** (killed, out of memory, a crash in compiled code): its
  point runs once more in a fresh worker. If that worker also ends without a result, the point fails
  with the exit code in its words. The other points are not affected.
- **An exception in this process** (an interrupt, or one raised by ``on_result``) terminates every
  worker before it propagates.

The result is the same list, in point order, whatever the number of workers.
"""
from __future__ import annotations

import collections
import contextlib
import importlib
import os
import sys
import threading
import time

from .diagnostics import DocumentError

__all__ = ["run_points", "RunPointsError", "BLAS_VARIABLES", "ATTEMPTS"]

#: the variables that bound a worker's BLAS and OpenMP threads; each worker starts with them at 1
BLAS_VARIABLES = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
#: how many workers may end without a result on one point before it fails
ATTEMPTS = 2
#: the runner a worker calls on each point, as "module:function"
RUNNER = "simcase.optimization:_run_point"
#: seconds to wait for a terminated worker before it is killed
_STOP_WAIT = 5.0

_START_LOCK = threading.Lock()


class RunPointsError(DocumentError):
    """A ``run_points`` request that cannot run (its ``workers``, or a worker that cannot start)."""

    def __init__(self, path: str, message: str):
        super().__init__(f"{path}: {message}" if path else message)
        self.path = path


def check_workers(workers) -> int | None:
    """``workers`` as given, once it is None or a positive integer."""
    if workers is None:
        return None
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise RunPointsError("workers", f"must be a positive integer, or None to run in this process; got {workers!r}")
    return workers


def _words(exc: BaseException) -> str:
    return f"{type(exc).__name__}: {exc}"


def _ended_words(code) -> str:
    words = f"the worker process ended without a result {ATTEMPTS} times (exit code {code})"
    if code == -9:
        words += "; on Linux this is usually the out-of-memory killer: run with fewer workers"
    return words


def _resolve(runner: str):
    module, _, name = runner.partition(":")
    return getattr(importlib.import_module(module), name)


def run_points(points, *, workers=None, max_nodes=50_000, on_result=None, _runner: str | None = None) -> list[dict]:
    """Run each document tree of ``points``; one entry per point, in point order:
    ``{"index": i, "status": "ok", "summary": {...}}`` or ``{"index": i, "status": "failed",
    "error": "<ExceptionType>: <message>"}``.

    ``workers``: None runs here, one point after another; N runs in N worker processes.
    ``max_nodes``: the node limit of each region model's run, as the optimizer's (None: none).
    ``on_result(entry)``: called in this process as each point finishes, in the order they finish;
    an exception it raises stops the run. Raises ``RunPointsError`` for a ``workers`` it does not
    take, or a worker that cannot start."""
    workers = check_workers(workers)
    _runner = _runner or RUNNER                       # a test names its own runner, as "module:function"
    points = list(points)
    results: list = [None] * len(points)

    def finish(entry: dict) -> None:
        results[entry["index"]] = entry
        if on_result is not None:
            on_result(entry)

    if workers is None:
        run = _resolve(_runner)
        for i, point in enumerate(points):
            try:
                entry = {"index": i, "status": "ok", "summary": run(point, max_nodes)}
            except Exception as exc:                  # noqa: BLE001 - recorded and reported, never hidden
                entry = {"index": i, "status": "failed", "error": _words(exc)}
            finish(entry)
        return results
    if points:
        _Pool(min(workers, len(points)), _runner).run(points, max_nodes, finish)
    return results


# -- the worker --------------------------------------------------------------------------------------

def _worker(conn, runner: str) -> None:
    """A worker process: run each point it is sent and send back its summary or its words."""
    try:
        run = _resolve(runner)
        conn.send(("ready", os.getpid()))
        while True:
            message = conn.recv()
            if message is None:
                break
            i, point, max_nodes = message
            try:
                conn.send((i, "ok", run(point, max_nodes)))
            except Exception as exc:                  # noqa: BLE001 - recorded and reported, never hidden
                conn.send((i, "failed", _words(exc)))
    except (EOFError, KeyboardInterrupt, BrokenPipeError):
        pass


# -- the pool ----------------------------------------------------------------------------------------

@contextlib.contextmanager
def _one_thread_environment():
    """This process's environment with the BLAS variables at 1, while a worker starts."""
    with _START_LOCK:
        saved = {k: os.environ.get(k) for k in BLAS_VARIABLES}
        os.environ.update({k: "1" for k in BLAS_VARIABLES})
        try:
            yield
        finally:
            for k, v in saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v


def _main_has_no_file() -> str | None:
    """The main module's file when a spawned worker could not import it (``<stdin>``), else None."""
    main = sys.modules.get("__main__")
    path = getattr(main, "__file__", None)
    if path is None or os.path.exists(path):
        return None
    return path


class _Worker:
    def __init__(self, ctx, runner: str):
        parent, child = ctx.Pipe()
        self.process = ctx.Process(target=_worker, args=(child, runner), daemon=True)
        with _one_thread_environment():
            self.process.start()
        child.close()
        self.conn = parent
        self.index = None                             # the point it holds

    def stop(self) -> None:
        with contextlib.suppress(OSError, ValueError):
            self.conn.send(None)


class _Pool:
    def __init__(self, workers: int, runner: str):
        self.workers = workers
        self.runner = runner

    def _start(self, ctx) -> _Worker:
        """A started worker once it reports ready; refused in words when it ends first."""
        return self._ready(_Worker(ctx, self.runner))

    @staticmethod
    def _ready(w: _Worker) -> _Worker:
        from multiprocessing.connection import wait
        while True:
            ready = wait([w.conn, w.process.sentinel])
            if w.conn in ready:
                try:
                    if w.conn.recv()[0] == "ready":
                        return w
                except EOFError:
                    pass
            if w.process.sentinel in ready or not w.process.is_alive():
                w.process.join(_STOP_WAIT)
                raise RunPointsError("workers", f"a worker process could not start (exit code {w.process.exitcode}). "
                                     "A worker is started with the spawn start method and imports the main module "
                                     "of the program that called run_points; a script must run its work under "
                                     "if __name__ == \"__main__\":, or that import starts the work again")

    def run(self, points: list, max_nodes, finish) -> None:
        import multiprocessing
        from multiprocessing.connection import wait
        missing = _main_has_no_file()
        if missing is not None:
            raise RunPointsError("workers", f"the main module of this program has no file a worker process can "
                                 f"import ({missing!r}: code read from standard input); run it from a file, or "
                                 "with workers=None")
        ctx = multiprocessing.get_context("spawn")
        queue = collections.deque(range(len(points)))
        attempts = collections.Counter()
        pool: list[_Worker] = []
        done = 0
        try:
            started = []
            try:
                for _ in range(self.workers):             # all start together, then each reports ready
                    started.append(_Worker(ctx, self.runner))
                for w in started:
                    pool.append(self._ready(w))
            finally:
                for w in started:
                    if w not in pool:
                        pool.append(w)                    # shut down with the rest when one cannot start
            for w in pool:
                self._give(w, queue, points, max_nodes)
            while done < len(points):
                busy = [w for w in pool if w.index is not None]
                ready = wait([w.conn for w in busy] + [w.process.sentinel for w in busy])
                for w in busy:
                    got = None
                    if w.conn in ready:
                        try:
                            got = w.conn.recv()
                        except (EOFError, OSError):
                            got = None
                    elif w.process.sentinel not in ready:
                        continue
                    if got is not None:
                        i, status, value = got
                        w.index = None
                        done += 1
                        finish({"index": i, "status": status, ("summary" if status == "ok" else "error"): value})
                        self._give(w, queue, points, max_nodes)
                        continue
                    # the worker ended without a result: its point again, or failed after ATTEMPTS
                    i = w.index
                    w.process.join(_STOP_WAIT)
                    code = w.process.exitcode
                    attempts[i] += 1
                    pool.remove(w)
                    if attempts[i] >= ATTEMPTS:
                        done += 1
                        finish({"index": i, "status": "failed", "error": _ended_words(code)})
                    else:
                        queue.appendleft(i)
                    if queue:
                        fresh = self._start(ctx)
                        pool.append(fresh)
                        self._give(fresh, queue, points, max_nodes)
                # idle workers take points another worker's end put back
                for w in pool:
                    if w.index is None and queue:
                        self._give(w, queue, points, max_nodes)
        finally:
            self._shutdown(pool)

    @staticmethod
    def _give(w: _Worker, queue, points, max_nodes) -> None:
        if not queue:
            w.index = None
            return
        i = queue.popleft()
        w.index = i
        try:
            w.conn.send((i, points[i], max_nodes))
        except (OSError, ValueError):
            pass                                      # the worker has ended; its sentinel says so next

    @staticmethod
    def _shutdown(pool: list) -> None:
        for w in pool:
            if w.index is None:
                w.stop()
            else:
                w.process.terminate()
        deadline = time.monotonic() + _STOP_WAIT
        for w in pool:
            w.process.join(max(0.0, deadline - time.monotonic()))
            if w.process.is_alive():
                w.process.kill()
                w.process.join(_STOP_WAIT)
            with contextlib.suppress(OSError):
                w.conn.close()
