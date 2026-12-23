# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether an order 2 elastic system may be factored within the run's memory limit (cad_document_v16.md section
15.4): the smaller of two upper bounds of the factorization's peak memory.

- ``cad_limits.factor_mb_p2(n)``, 145 + 6.269e-7 n² MB, fitted on compact bodies. It is above every measured
  factorization but far above thin and slender ones (29 GB for a plate that factors in 1.7 GB).
- The referee: 145 + ``ENTRY_MB`` times ``simcase.factor_entries_estimate_p2`` (the one-unknown-per-node matrix
  of the same pattern, factored with galerkin's ordering, times 9). ``ENTRY_MB`` puts every measured
  factorization at or below 0.95 of it: 40 meshes from 10,668 to 263,016 unknowns, plates, beams, cylinders,
  packages, a NIST plate and deliberately awkward shapes (a bent plate, a U channel, a ring, a finned heat sink,
  a rod at 45 degrees, plates joined by bumps, a cube with a long arm; the cube, at 0.949, sets it).

Where the first bound already fits, nothing more is done. Otherwise the referee runs in a child process limited
to ``REFEREE_SHARE`` of the memory limit (``cad_memory``: the resident-memory watchdog on Linux, Windows and
macOS, and the backstop of Linux and Windows). Its own peak was at most 0.23 of the factorization's on every
measured mesh, so a referee stopped at that limit means a factorization over the run's limit: the answer is
then "does not fit" without a number. A referee that fails otherwise (an error, a timeout) also answers "does
not fit", with its reason; the iteration then solves alone, as above the guard.
"""
import io
import json
import os
import subprocess
import sys

#: MB per estimated factor entry (24.7 bytes): every measured order 2 factorization at most 0.95 of the referee
ENTRY_MB = 2.35e-5
#: the referee child's memory limit, as a share of the run's
REFEREE_SHARE = 0.3
#: s the referee may take (it took 0.03 to 16 s on the measured meshes, at most a tenth of the factorization)
REFEREE_TIMEOUT_S = 600


def referee_mb(entries):
    """The referee's bound of the factorization's peak memory in MB for ``entries`` estimated factor entries."""
    from . import cad_limits
    return cad_limits.ADVICE_BASE_MB + ENTRY_MB * float(entries)


def held_nodes(prescribed):
    """The nodes whose three components are all prescribed (``prescribed`` {(node, component): value})."""
    components = {}
    for node, component in prescribed:
        components.setdefault(int(node), set()).add(int(component))
    return sorted(node for node, held in components.items() if len(held) == 3)


def check(lifted, prescribed):
    """``{fits, factor_mb, method[, reason]}`` for the order 2 system of ``lifted`` (cad_structure_p2.Lifted) under
    ``prescribed``. ``method``: ``"n2"`` (the compact bound fits; no referee), ``"referee"`` (``factor_mb`` the
    smaller bound), ``"referee_capped"`` (the referee reached its own limit: over the run's limit, ``factor_mb``
    the compact bound) or ``"referee_failed"`` (``reason`` what went wrong; ``factor_mb`` the compact bound)."""
    from . import cad_limits
    unknowns, limit = lifted.unknowns, cad_limits.limit_mb()
    from .cad_structure_p2 import factor_fits
    compact = cad_limits.factor_mb_p2(unknowns)
    if factor_fits(unknowns):
        return dict(fits=True, factor_mb=compact, method="n2")
    answer = run_referee(len(lifted.nodes), lifted.tets, held_nodes(prescribed), int(REFEREE_SHARE * limit))
    if "entries" in answer:
        need = min(compact, referee_mb(answer["entries"]))
        return dict(fits=need <= limit, factor_mb=need, method="referee")
    if "capped" in answer:
        return dict(fits=False, factor_mb=compact, method="referee_capped")
    return dict(fits=False, factor_mb=compact, method="referee_failed", reason=answer.get("error", "unknown"))


def run_referee(num_nodes, tets, held, limit_mb, timeout=None):
    """``{"entries"}``, ``{"capped": mechanism}`` or ``{"error": text}`` from a referee child limited to
    ``limit_mb``."""
    import numpy as np
    from . import cad_memory
    buffer = io.BytesIO()
    np.savez(buffer, num_nodes=np.int64(num_nodes), tets=np.asarray(tets, dtype=np.int32),
             held=np.asarray(held, dtype=np.int64))
    try:
        proc = cad_memory.popen([sys.executable, "-m", __spec__.name], limit_mb, stdin=subprocess.PIPE,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        try:
            stdout, stderr = proc.communicate(buffer.getvalue(), timeout=REFEREE_TIMEOUT_S if timeout is None
                                              else timeout)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.communicate()
            return dict(error="the referee exceeded its time limit")
    except OSError as exc:
        return dict(error=f"{type(exc).__name__}: {exc}")
    lines = [line for line in stdout.decode(errors="replace").splitlines() if line.strip()]
    if lines:
        try:
            answer = json.loads(lines[-1])
        except ValueError:
            answer = None
        if isinstance(answer, dict) and ("entries" in answer or "capped" in answer or "error" in answer):
            return answer
    if cad_memory.child_failure(proc.returncode, stderr, limit_mb) is not None:
        return dict(capped="blas_allocation")
    tail = (stderr.decode(errors="replace").strip().splitlines() or [""])[-1][:160]
    return dict(error=f"the referee ended with code {proc.returncode}" + (f": {tail}" if tail else ""))


def _say(answer):
    sys.stdout.write(json.dumps(answer, separators=(",", ":")) + "\n")
    sys.stdout.flush()


def _child():
    from . import cad_memory
    cad_memory.enter_child(lambda mechanism=None: _say(dict(capped=mechanism or "watchdog")))
    import numpy as np
    data = np.load(io.BytesIO(sys.stdin.buffer.read()))
    from simcase import factor_entries_estimate_p2
    try:
        entries = factor_entries_estimate_p2(int(data["num_nodes"]), data["tets"], data["held"])
    except MemoryError:
        mechanism = cad_memory.BACKSTOPS.get(cad_memory.backend())
        _say(dict(capped=mechanism) if mechanism else dict(error="MemoryError"))
        return
    except Exception as exc:              # anything else the factorization raises is the referee's failure
        _say(dict(error=f"{type(exc).__name__}: {(str(exc).splitlines() or [''])[0][:160]}"))
        return
    _say(dict(entries=int(entries)))


if __name__ == "__main__":
    _child()
