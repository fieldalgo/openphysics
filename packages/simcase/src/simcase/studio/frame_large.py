# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's large-displacement frames (``mechanics.frame_large_displacement3d``) on the 3D frames page.

``frame_runs`` runs this type with the other frame types; this module holds what is its own:

- **The bound.** A path's time is about t = c + S·a·(M/1000)^p seconds for S converged states of M galerkin members
  (``COST``, fitted post hoc through the route, one thread, on the machine of the fit). Under load control S is known
  (the load factors and the undeformed state), and a path over ``SECONDS`` is refused before solving. Under arc length
  S is not known: a path is refused only when ``ARC_STATES`` states alone would take longer; otherwise it starts, and
  the child ends it after ``SECONDS`` with the states so far ("stopped by Studio after 60 s at state k, λ = ...").
- **Progress.** The child sends each converged state (its number and λ) through ``simcase.run``'s ``on_event``.
- **Stopped paths.** A path that stops (``E-PATH-STOPPED``) is a result, not a refusal: the child builds the record
  from the error's ``partial`` with status ``"stopped"``, its reason and target.
- **The record.** Every state's λ, stability (the negative-eigenvalue count: 0 stable, > 0 unstable, -1 not
  determined), signed largest fibre stress and its place, and its displacement (S, N, 3) float64. The other per-state
  arrays (rotations, reactions, each galerkin part's end forces and moments and its corotational axes) are kept for
  some states: always the first and the last, both ends of every critical point's bracket, every state a warning
  names, and the states of the largest |σ| and the largest λ; other states evenly spaced while the record fits
  ``frame_runs.RECORD_BYTES``. A record whose always-kept states do not fit is refused in size words.
"""
from __future__ import annotations

import re
import time

import numpy as np

LARGE = "mechanics.frame_large_displacement3d"
#: Studio's time for one path, s (on the machine of the fit)
SECONDS = 60.0
#: under arc length, the states that must fit in SECONDS before a path starts
ARC_STATES = 10
#: t = c + S * a * (M / 1000) ** p seconds: fitted post hoc through the route (one thread, the machine of the fit) on
#: Lee's frame in 1, 2 and 4 parts per member and the space grid at 480 and 1,800 members (four load factors each)
COST = {"c": 1.60, "a": 7.44, "p": 1.73}
#: the per-state arrays kept for some states (float64), and their values per node (N) or per galerkin member (M)
STATE_NODAL = ("rotation", "reaction_force", "reaction_moment")
STATE_MEMBER = ("end_force", "end_moment", "frame_transform")
PER_NODE, PER_MEMBER = 3 * len(STATE_NODAL), 6 + 6 + 9


def states_of(document) -> tuple[str, int | None]:
    """``(control, S)``: S, the converged states of a load-controlled path (its load factors and the undeformed
    state); None under arc length."""
    p = next(iter(document.si["physics"].values()))
    spec = p["path"]
    if spec["control"] != "load":
        return spec["control"], None
    factors = spec["load_factors"]
    values = factors["values"] if isinstance(factors, dict) else factors
    return "load", len(values) + 1


def cost(members, states) -> float:
    return float(COST["c"] + states * COST["a"] * (members / 1000.0) ** COST["p"])


def estimate(document, members) -> dict:
    """The page's estimate: ``{"seconds", "states", "per_state", "control"}``; under arc length the states are
    unknown and ``seconds`` is the time of ``ARC_STATES`` states."""
    control, states = states_of(document)
    per = cost(members, 1) - COST["c"]
    return {"control": control, "states": states, "per_state": per,
            "seconds": cost(members, states if states is not None else ARC_STATES), "bound": SECONDS}


def refusal(document, members):
    """The size words of a path over Studio's time, or None (``(message, path)``)."""
    e = estimate(document, members)
    if e["seconds"] <= SECONDS:
        return None
    name = next(iter(document.si["physics"]))
    if e["control"] == "load":
        return (f"this path solves {e['states']} states of {members} galerkin members, about {e['seconds']:.0f} s; "
                f"Studio runs a path for up to {SECONDS:.0f} s (on the machine the estimate was measured on). Run it "
                "with python -m simcase run <document>, or give fewer load factors or fewer parts per member",
                f"physics.{name}.path.load_factors")
    return (f"{ARC_STATES} states of this path ({members} galerkin members) take about {e['seconds']:.0f} s; Studio "
            f"runs a path for up to {SECONDS:.0f} s (on the machine the estimate was measured on). Run it with "
            "python -m simcase run <document>, or use fewer parts per member", f"physics.{name}.path.arc_length")


def time_stop(send, start, seconds=SECONDS):
    """``on_event`` for ``simcase.run``: sends each converged state (``send("progress", {...})``) and ends the path
    once ``seconds`` have passed since ``start`` (time.monotonic)."""
    def on_event(event):
        if event.get("event") != "state_converged":
            return None
        k, lam = int(event["state"]), float(event["load_factor"])
        send("progress", {"state": k, "load_factor": lam})
        if time.monotonic() - start > seconds:
            return f"stopped by Studio after {seconds:.0f} s at state {k}, λ = {lam:.6g}"
        return None
    return on_event


# ----------------------------------------------------------------------------- the kept states

_STATE = re.compile(r"\bstates? (\d+)\b")
_LOAD_FACTOR_INDEX = re.compile(r"\.load_factors\[(\d+)\]$")


def warned_states(warnings, count) -> dict[int, list[str]]:
    """``{state: [codes]}``: the states a warning names, by its words ("state k", "after state k" and the state
    after it) or by its path (``path.load_factors[k]`` is state k + 1)."""
    out: dict[int, list[str]] = {}

    def add(k, code):
        if 0 <= k < count and code not in out.setdefault(k, []):
            out[k].append(code)
    for w in warnings:
        code, message, path = w.get("code"), w.get("message") or "", w.get("path") or ""
        found = _LOAD_FACTOR_INDEX.search(path)
        if found:
            add(int(found.group(1)) + 1, code)
        for m in _STATE.finditer(message):
            k = int(m.group(1))
            add(k, code)
            if message[max(0, m.start() - 6):m.start()].endswith("after "):
                add(k + 1, code)
    return out


def always_kept(result, warnings) -> dict[int, list[str]]:
    """``{state: [why]}``: the states the record always keeps."""
    s = result.solved
    count = len(s.load_factor)
    why: dict[int, list[str]] = {}

    def add(k, reason):
        if 0 <= k < count and reason not in why.setdefault(k, []):
            why[k].append(reason)
    add(0, "first")
    add(count - 1, "last")
    for j, c in enumerate(result.critical_points()):
        add(int(c.after_step), f"bracket {j}")
        add(int(c.after_step) + 1, f"bracket {j}")
    for k, codes in warned_states(warnings, count).items():
        for code in codes:
            add(k, code)
    sigma = result.fibre_stress()[0]
    if sigma is not None:
        add(int(np.argmax(np.abs(sigma))), "largest |σ|")
    add(int(np.argmax(np.asarray(s.load_factor))), "largest λ")
    return dict(sorted(why.items()))


def state_bytes(nodes, members) -> int:
    """The record bytes of one kept state's arrays (float64, base64)."""
    return 4 * ((8 * (PER_NODE * nodes + PER_MEMBER * members) + 2) // 3)


def kept_states(always, count, room) -> list[int]:
    """The kept states: every state when ``room`` (states) allows, else ``always`` and others evenly spaced."""
    if room >= count:
        return list(range(count))
    kept = set(always)
    for k in np.linspace(0, count - 1, room).round().astype(int):
        if len(kept) >= room:
            break
        kept.add(int(k))
    return sorted(kept)


def path_values(result) -> dict:
    """The path's own values for the page (summary words and per-state arrays)."""
    s = result.summary()
    keep = ("control", "complete", "stopped", "state_count", "last_load_factor", "full_load_reached",
            "critical_points", "critical_point_search", "end_state", "largest_fibre_stress",
            "largest_fibre_stress_not_available", "load_above_limit", "bifurcation_below_full_load", "path_jumps",
            "notes", "maximum_displacement", "reactions", "frame", "engine", "field_units")
    return {k: s[k] for k in keep if k in s}


def record_body(result, b64, drawn_model, drawn_loads, warnings, record_bytes, fixed_bytes=0) -> dict:
    """The body of a large-displacement record (``frame_runs.record_body`` adds the warnings); ``fixed_bytes``, the
    record's bytes other than the kept states' arrays (a first estimate is made here)."""
    from .frame_runs import Refused, BLOCK
    a = result.arrays()
    m, sv = result.model, result.solved
    count, nodes, members = len(sv.load_factor), len(m.nodes), len(m.members)
    always = always_kept(result, warnings)
    per = state_bytes(nodes, members)
    base = fixed_bytes or (4 * ((24 * count * nodes + 2) // 3) + 4 * ((24 * len(a["critical_point_load_factor"])
                                                                         * nodes + 2) // 3) + 200 * count)
    room = int((record_bytes - base) // per) if record_bytes > base else 0
    if room < len(always):
        name = next(iter(result.doc.si["physics"]))
        raise Refused(400, f"the path's record needs {len(always)} states kept in full (the first and last, the "
                           "brackets of its critical points, the states its warnings name, the largest |σ| and λ), "
                           f"{per} bytes each with {nodes} nodes and {members} galerkin members, and the "
                           f"displacement of all {count} states; Studio keeps at most {record_bytes} bytes. Use fewer "
                           f"parts per member or a coarser path (a larger physics.{name}.path.arc_length.maximum)",
                      code="E-DOMAIN", path=f"{BLOCK}.subdivision_count")
    kept = kept_states(always, count, room)
    sigma, where, _missing = result.fibre_stress()
    determined = sv.negative_eigenvalue_count_determined
    stability = np.asarray(a["negative_eigenvalue_count"], dtype=np.int64).copy()
    if determined is not None:
        stability[~np.asarray(determined, dtype=bool)] = -1
    place = np.array([[-1, -1, -1] if w is None else [w[0], 0 if w[1] == "start" else 1, w[2]] for w in where],
                     dtype=np.int64)
    points = result.critical_points()
    out = {"kind": LARGE, "values": path_values(result),
           "loads": drawn_loads(result.doc, m),
           "model": {**drawn_model(m, result.doc), "connectivity": b64(a["member_connectivity"], "i4"),
                     "member_of_element": b64(a["member_of_element"], "i4"),
                     "element_part": b64(np.array([m.element_part[i] for i in range(members)],
                                                  dtype=np.int64).reshape(-1, 2), "i4"),
                     "galerkin_members": members, "node_names_all": list(m.node_names)},
           "path": {"state_count": count, "load_factor": b64(a["load_factor"], "f8"),
                    "negative_eigenvalue_count": b64(stability, "i4"),
                    "maximum_normal_stress": None if sigma is None else b64(sigma, "f8"),
                    "stress_place": b64(place, "i4"),
                    "displacement": b64(a["displacement"], "f8"),
                    "critical_points": [{"kind": c.kind, "load_factor": float(c.load_factor),
                                         "after_step": int(c.after_step),
                                         "bracket_load_factor": [float(v) for v in c.bracket_load_factor],
                                         "refined": bool(c.refined)} for c in points],
                    "critical_point_displacement": b64(a["critical_point_displacement"], "f8"),
                    "stop_reason": sv.stop_reason},
           "states": {"kept": kept, "always": {str(k): v for k, v in always.items()},
                      **{k: b64(np.asarray(a[k])[kept], "f8") for k in STATE_NODAL + STATE_MEMBER}}}
    return out
