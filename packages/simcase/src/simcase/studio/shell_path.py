# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's shells with large deflection (``mechanics.shell_large_displacement3d``) on the page of plates and shells.

``shell_runs`` starts, lists and serves the runs of this type with those of static plates and shells; this module holds what is
its own:

- **The child.** A path solves in a spawned process. It sends every converged state (its number and load factor) through
  ``simcase.run``'s ``on_event`` and reads a stop from the other direction, so a stop takes effect after the state being solved.
- **Ends.** ``"done"``: the path is complete. ``"stopped"``: ``E-PATH-STOPPED``, and the record holds the states so far, from
  the error's ``partial``. Who stopped it is ``record["path"]["stopped_by"]``: ``"user"``, ``"time"`` (``SECONDS``),
  ``"max_steps"`` or ``"failed"`` (a step without an equilibrium). A stop that arrives while the last state is solved changes
  nothing: the path is complete and the record says that the stop came too late. A path that is still at one state after
  ``HARD_SECONDS`` is ended from outside, and nothing is kept.
- **The record.** Load factor, stability, work and forces of the sides and the displacement of every state (float64); the
  forces and moments per width (float32) of every state that fits in ``RECORD_BYTES``, and always of the states of
  ``always_kept``. If those do not fit, the run is refused in size words.
"""
from __future__ import annotations

import time

import numpy as np

from .frame_large import kept_states, warned_states

PATH = "mechanics.shell_large_displacement3d"
#: Studio asks a path to stop after this time, and ends its process after the second one (s)
SECONDS, HARD_SECONDS = 600.0, 900.0
RECORD_BYTES = 128_000_000
#: seconds of one state = a (T / 1000) ** p for T triangles, and bytes of memory = b + c T: post hoc, on one machine and one
#: thread, over a roof that snaps (1.7 times this), a squeezed plate, a pressed panel and an arch; three other paths took 1.0 to
#: 1.4 times it
COST = {"a": 1.51, "p": 1.14, "b": 1.5e8, "c": 2.7e5}
MAX_STEPS = 200
#: per-triangle arrays of a state: name -> number of components
TRIANGLE = {"membrane_force_per_width": 3, "moment_per_width": 3, "shear_force_per_width": 2}
VALUES = ("engine", "mesh", "surface", "control", "load_factor_scales", "stable_while", "complete", "stopped", "state_count",
          "last_load_factor", "full_load_reached", "highest_stable_load_factor", "maximum_displacement", "critical_points",
          "critical_point_search", "temperature_critical_points", "unsure_steps", "came_back", "end_state", "load_above_limit",
          "bifurcation_below_full_load", "force_past_peak", "supports", "support_names", "imperfection", "pressure_load_note",
          "notes", "engine_warnings")


def state_bytes(vertices, triangles) -> tuple[int, int]:
    """The record's bytes of a state that is kept in full: what every state has, and the forces and moments (base64)."""
    coded = lambda n: 4 * ((n + 2) // 3)                                      # noqa: E731
    return coded(24 * vertices) + 250, sum(coded(4 * k * triangles) for k in TRIANGLE.values())


def estimate(triangles, vertices, max_steps=MAX_STEPS) -> dict:
    """What the page says before a run: seconds and bytes of memory a state takes, how many states ``SECONDS`` hold, and the
    record's bytes of the longest path (``max_steps``, but no more than the time allows)."""
    per = COST["a"] * (triangles / 1000.0) ** COST["p"]
    states = max(1, int(SECONDS / per))
    every, full = state_bytes(vertices, triangles)
    return {"per_state": per, "memory": COST["b"] + COST["c"] * triangles, "states_in_time": states, "seconds": SECONDS,
            "record_bytes": int(min(max_steps + 1, states) * (every + full))}


# ----------------------------------------------------------------------------- the child

def stop_words(by, state, load_factor, seconds=SECONDS) -> str:
    """The reason of a stop that Studio asked for, in the words of the frames' page."""
    who = "stopped by the user" if by == "user" else f"stopped by Studio after {seconds:.0f} s"
    return f"{who} at state {state}, λ = {load_factor:.6g}"


def child(doc, conn, seconds=SECONDS) -> None:
    """In a spawned process: solve the path; messages on ``conn``: ``progress`` for each state, then ``done``, ``stopped``,
    ``refused`` or ``failed``."""
    import traceback

    from simcase import DocumentError, run as simcase_run

    from . import shell_runs
    start, by = time.monotonic(), []

    def on_event(event):
        if event.get("event") != "state_converged":
            return None
        k, lam = int(event["state"]), float(event["load_factor"])
        conn.send(("progress", {"state": k, "load_factor": lam}))
        if conn.poll() and conn.recv() == "stop":
            by[:] = ["user"]
        elif time.monotonic() - start > seconds:
            by[:] = ["time"]
        else:
            by.clear()
        return stop_words(by[0], k, lam, seconds) if by else None
    try:
        document = shell_runs.read(doc)
        try:
            result, status = simcase_run(document, verbose=False, on_event=on_event), "done"
        except DocumentError as exc:
            if getattr(exc, "code", None) != "E-PATH-STOPPED" or getattr(exc, "partial", None) is None:
                raise
            result, status = exc.partial, "stopped"
        conn.send((status, {"body": record_body(result, by[0] if by and status == "stopped" else None),
                            "seconds": time.monotonic() - start}))
    except shell_runs.Refused as exc:
        conn.send(("refused", {"detail": exc.message, "code": exc.code, "path": exc.path}))
    except DocumentError as exc:
        conn.send(("refused", {"detail": str(exc), "code": getattr(exc, "code", None), "path": getattr(exc, "path", None)}))
    except MemoryError:
        conn.send(("failed", {"detail": NO_MEMORY, "code": None, "path": "mesh.subdivision_count"}))
    except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the type kept, the traceback logged
        conn.send(("failed", {"detail": "The run failed unexpectedly; see the server log.", "code": None, "path": None,
                              "type": type(exc).__name__, "traceback": traceback.format_exc()[-8000:]}))
    finally:
        conn.close()


NO_MEMORY = "The path ran out of memory and nothing of it is kept. Use fewer cells."
KILLED = ("The path's process was ended by the system, most likely for lack of memory; nothing of the path is kept. Use fewer "
          "cells.")
TOO_LONG = ("Studio ended the run after {seconds:.0f} s: the state being solved did not end in the time after Studio's stop at "
            "{asked:.0f} s. Nothing of the path is kept. Use fewer cells, or run the document with python -m simcase run.")


# ----------------------------------------------------------------------------- the record

def stopped_by(result, asked) -> str | None:
    """Who ended a path that is not complete: ``asked`` ("user", "time") when Studio's words did, else the engine's end."""
    if result.complete:
        return None
    return asked or {"step_limit": "max_steps", "not_converged": "failed"}[result.solved.end]


def always_kept(result, warnings) -> dict[int, list[str]]:
    """``{state: [why]}``: the states whose forces and moments the record always keeps."""
    s, count, why = result.solved, len(result.solved.load_factor), {}

    def add(k, reason):
        if 0 <= k < count and reason not in why.setdefault(k, []):
            why[k].append(reason)
    add(0, "first")
    add(count - 1, "last")
    for j, c in enumerate(s.critical_points):
        add(c.step, f"bracket {j}")
        add(c.step + 1, f"bracket {j}")
    peak = result.summary().get("force_past_peak")
    if peak is not None:
        ends = peak["bracket"]["load_factor"]["values"]
        for k in np.flatnonzero(np.isin(s.load_factor, ends)):
            add(int(k), "force peak")
    for k in s.unsure_steps:
        add(k - 1, "step in doubt")
        add(k, "step in doubt")
    for k in s.came_back or ():
        add(k, "came back")
    for k, codes in warned_states(warnings, count).items():
        for code in codes:
            add(k, code)
    return dict(sorted(why.items()))


def laminate_axis(result):
    """(T, 2) cosine and sine from each triangle's e1 to the document's material axis, or None for an isotropic section, whose
    axis is not the user's."""
    from galerkin.shell import ShellGeometry
    p = next(iter(result.doc.si["physics"].values()))
    if "material_axis" not in p:
        return None
    frame, axis = ShellGeometry(result.mesh).frame, np.asarray(p["material_axis"], dtype=float)
    along = np.einsum("tkc,c->tk", frame[:, :2], axis)
    return along / np.linalg.norm(along, axis=1)[:, None]


def record_body(result, asked=None, record_bytes=RECORD_BYTES) -> dict:
    """The body of a path's record; ``shell_runs`` adds the run's id, its document and its warnings."""
    from . import run_warnings
    from .shell_runs import Refused, b64
    a, s, summary, warnings = result.arrays(), result.solved, result.summary(), run_warnings.of(result)
    count, n, t = len(s.load_factor), len(result.mesh.nodes), len(result.mesh.triangles)
    always = always_kept(result, warnings)
    every, full = state_bytes(n, t)
    room = int((record_bytes - 200_000 - count * every - 60 * (n + t)) // full)
    if room < len(always):
        raise Refused(400, f"the record of this path does not fit: {len(always)} of its {count} states must be kept in full (the "
                           "first and last, those around its critical points and those its warnings name), with "
                           f"{t} triangles {full} bytes each, beside the displacement of every state; Studio keeps at most "
                           f"{record_bytes} bytes. Use fewer cells or fewer steps, or run the document with simcase.",
                      code="E-MESH-COUNT", path="mesh.subdivision_count")
    kept = kept_states(always, count, room)
    axis = laminate_axis(result)
    optional = {k: b64(a[k], "f8") for k in ("prescribed_value_work", "prescribed_value_stiffness") if k in a}
    return {
        "values": {k: summary[k] for k in VALUES if k in summary},
        "mesh": {"nodes": b64(a["node_coordinates"], "f8"), "dim": 3, "triangles": b64(a["triangles"], "u4"),
                 "node_count": n, "triangle_count": t},
        "path": {"state_count": count, "stopped_by": stopped_by(result, asked), "load_factor": b64(a["load_factor"], "f8"),
                 "negative_eigenvalue_count": b64(a["negative_eigenvalue_count"], "i4"),
                 "displacement": b64(a["displacement"][:, :n], "f8"),
                 "maximum_displacement": b64(a["maximum_displacement"], "f8"), "strain_energy": b64(a["strain_energy"], "f8"),
                 "support_names": list(result.support_names), "support_force": b64(a["support_force"], "f8"),
                 "support_moment": b64(a["support_moment"], "f8"), **optional},
        "states": {"kept": kept, "always": {str(k): v for k, v in always.items()},
                   **{k: b64(a[k][kept], "f4") for k in TRIANGLE}},
        "units": {k: summary["field_units"].get(k) for k in (*TRIANGLE, "displacement", "support_force", "support_moment")},
        "laminate_axis": None if axis is None else b64(axis, "f8"),
        **({"warnings": warnings} if warnings else {})}
