# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The transient study of a multiphysics document: a current switched on and off, its heat in time and the thermal stress.

    "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.1, 0.2, 0.5, 1]},
              "structure_time": {"unit": "s", "values": [0.2, 1]}}

The members are the types of the steady 3D chain with ``thermal.transient3d`` in place of ``thermal.steady3d``. No solver is
written here. The current is steady in every interval (``electric.steady3d``'s solve), the heat is ``thermal.transient3d``'s
backward Euler over ``study.time``, and the structure is quasi-static: ``mechanics.thermoelastic3d``'s operator, built once,
at the temperature of every time of ``study.structure_time`` (every study time by default). Where the temperature goes back
into the conductivity, each interval is iterated by the shared loop ``galerkin.coupling.picard.transient_joule`` with the
settings of ``study.loops``. Every field between two physics passes ``galerkin.coupling.transfer``.

``electric_potential_window`` of the electric entry, ``joule.transient3d``'s key, is read here and not by
``electric.steady3d``: it has a meaning in a transient study only.
"""
from __future__ import annotations

import copy
import math
import time

import numpy as np

from physmat import units
from physmat.units import Diagnostic

from .diagnostics import DocumentError

__all__ = ["check", "check_blocks", "is_transient", "run", "view_entry", "view_study"]

ELECTRIC, HEAT, STRUCTURE = "electric.steady3d", "thermal.transient3d", "mechanics.thermoelastic3d"
WINDOW, STRUCTURE_TIME = "electric_potential_window", "structure_time"
#: the keys of ``study`` that only a transient study has
KEYS = ("time", STRUCTURE_TIME)


def is_transient(study) -> bool:
    return isinstance(study, dict) and study.get("type") == "transient"


# -- reading -------------------------------------------------------------------------------------

def view_study(tree, name):
    """The ``study`` of the single-physics view of ``physics.<name>``: the times go to the heat entry, every other entry
    solves one state."""
    study = tree.get("study")
    if is_transient(study) and tree["physics"][name].get("type") == HEAT:
        return {"type": "transient", **({"time": copy.deepcopy(study["time"])} if "time" in study else {})}
    return {"type": "single"}


def view_entry(tree, name) -> dict:
    """The entry as its own kind reads it: without the key that the transient study reads for it."""
    entry = copy.deepcopy(tree["physics"][name])
    if is_transient(tree.get("study")) and entry.get("type") == ELECTRIC:
        entry.pop(WINDOW, None)
    return entry


def check_blocks(tree, checks) -> None:
    """What the study and the types of the entries must be to each other, before any entry is read."""
    study, types = tree.get("study"), {name: p["type"] for name, p in tree["physics"].items()}
    heats = [name for name, kind in types.items() if kind == HEAT]
    if not is_transient(study):
        for key in KEYS:
            if isinstance(study, dict) and key in study:
                checks.add("E-CONTRACT", ["study", key], f"study.{key} belongs to a transient study; "
                                                         'write "type": "transient"')
        for name in heats:
            checks.add("E-CONTRACT", ["physics", name, "type"], f'{HEAT} needs the times of a transient study: write '
                       '"study": {"type": "transient", "time": {"unit": "s", "values": [...]}}, or use thermal.steady3d')
        return
    if not heats:
        steady = [name for name, kind in types.items() if kind == "thermal.steady3d"]
        checks.add("E-CONTRACT", ["study", "type"], f"a transient study couples {ELECTRIC}, {HEAT} and {STRUCTURE} on one 3d "
                   f"component, and this document has no {HEAT}" + (
                       f": write that type for {steady[0]}, whose heat changes in time" if steady else ""))
        return
    for key in ("parameter", "values", "tracking"):
        if key in study:
            checks.add("E-CONTRACT", ["study", key], f"study.{key} belongs to a sweep; a transient study solves one history")
    if "time" not in study:
        checks.add("E-KEY-MISSING", ["study", "time"], "a transient study needs its times, such as "
                                                       '{"unit": "s", "values": [0, 0.5, 1]}')
    for name, kind in types.items():
        if kind not in (ELECTRIC, HEAT, STRUCTURE):
            checks.add("E-CONTRACT", ["physics", name, "type"], f"a transient study couples {ELECTRIC}, {HEAT} and {STRUCTURE} "
                       f"on one 3d component; {kind} takes no part in it")
    if len(heats) > 1 and not checks.diagnostics.errors:
        checks.add("E-CONTRACT", ["physics"], f"a transient study has one {HEAT} entry, which the others are coupled with; "
                                              f"this document has {len(heats)}")


def _times(value, path, checks):
    """The seconds of a tagged array of times, or None."""
    found = units.convert_array(value, "time", path=".".join(path))
    for d in found.diagnostics:
        checks.diagnostics.append(d)
    return None if any(d.severity == "error" for d in found.diagnostics) else [float(v) for v in found.values]


def check(tree, result, edges, checks) -> None:
    """The window, the times of the structure, the joins of the entries and the loop. What was read goes to ``result.si``."""
    from .multiphysics import solve_order
    study, si = tree["study"], result.si
    (heat,) = [name for name, p in tree["physics"].items() if p["type"] == HEAT]
    times = list(result.views[heat].si["study"]["time"])
    si["study"]["time"] = times
    chosen = times
    if STRUCTURE_TIME in study:
        path = ["study", STRUCTURE_TIME]
        chosen = _times(study[STRUCTURE_TIME], path, checks)
        if not any(p["type"] == STRUCTURE for p in tree["physics"].values()):
            checks.add("E-CONTRACT", path, f"the document has no {STRUCTURE} entry, so no structure is solved at these times")
        if chosen is not None:
            for i, t in enumerate(chosen):
                if t not in times:
                    checks.add("E-CONTRACT", path, f"{t:g} s is not a study time; the structure is solved at times of study.time")
                elif i and not t > chosen[i - 1]:
                    checks.add("E-CONTRACT", path, "expected increasing times")
            if not chosen:
                checks.add("E-VALUE-FORM", path, "give at least one time")
            si["study"][STRUCTURE_TIME] = chosen
    for name, entry in tree["physics"].items():
        if entry["type"] == STRUCTURE and entry.get("element_order") == 2:
            checks.add("E-CONTRACT", ["physics", name, "element_order"], "the structure of a transient study is solved on the "
                       "four-node tetrahedra of its heat; remove element_order")
        if entry["type"] != ELECTRIC or WINDOW not in entry:
            continue
        path = ["physics", name, WINDOW]
        window = _times(entry[WINDOW], path, checks)
        if window is None:
            continue
        if len(window) != 2 or not window[0] < window[1]:
            checks.add("E-VALUE-FORM", path, 'expected two increasing times, such as ["0 s", "1 s"]')
            continue
        for end in window:
            if end not in times:
                checks.add("E-CONTRACT", path, f"{end:g} s is not a study time; both ends of the window must be study times (an "
                                               "interval is on when its midpoint lies inside the window)")
        si["physics"][name][WINDOW] = window
    joined = {heat} | {e.target for e in edges if e.source == heat} | {e.source for e in edges if e.target == heat}
    for name, entry in tree["physics"].items():
        if name not in joined:
            checks.add("E-CONTRACT", ["physics", name], f"{name} is not coupled with {heat}, whose times this study has; couple "
                                                        "them, or solve it in a document of its own")
    looped = [g for g in solve_order(list(tree["physics"]), edges) if len(g) > 1]
    if looped and result.views[heat].si["physics"][heat].get("radiation"):
        checks.add("E-CONTRACT", ["physics", heat, "radiation"], "radiation is not taken in the loop of a transient study, whose "
                   "intervals are solved again and again with one matrix; use convection, or a constant electrical_conductivity")


# -- running -------------------------------------------------------------------------------------

def _off(potentials):
    return dict.fromkeys(potentials, 0.0)


class _Current:
    """The electric entry: one conduction solve for a conductivity, with the potentials on or off."""

    def __init__(self, doc, name):
        from . import joule3d as j
        from ._preconditioner import preconditioned
        self.name, self.state = name, j._coupling_prepare(doc, name)
        self.doc = self.state.document()
        preconditioned(self.doc)
        j.check_history_size(self.doc, self.state.mesh, len(doc.si["study"]["time"]) - 1)
        entry = self.doc.si["physics"][name]
        self.how = {"preconditioner": entry["preconditioner"]} if "preconditioner" in entry else {}
        from . import thermal3d as t3
        self.doc.diagnostics.extend(t3.mesh_diagnostics(self.doc, self.state.mesh, self.state.route, self.state.built))
        self.mesh, self.keywords, self.terminals = j.electric_inputs(self.doc, self.state.mesh, self.state.built)
        self.laws = self.keywords["electrical_conductivity"]
        self.potentials = self.keywords["prescribed_electric_potential"]
        self.window = doc.si["physics"][name].get(WINDOW)
        self.follows = j.coupled_temperature(self.doc)
        self.seconds = 0.0

    def on(self, midpoint) -> bool:
        return self.window is None or self.window[0] <= midpoint <= self.window[1]

    def conductivity(self, temperature):
        from .joule3d import _sigma_at
        return _sigma_at(self.doc, self.mesh, self.keywords, np.asarray(temperature, dtype=float))

    def solve(self, on, sigma=None):
        from galerkin.electric3d import solve_steady_electric_3d

        from .joule3d import solver_refusal
        t0 = time.perf_counter()
        try:
            return solve_steady_electric_3d(self.mesh, electrical_conductivity=self.laws if sigma is None else sigma,
                                            prescribed_electric_potential=self.potentials if on else _off(self.potentials),
                                            **self.how)
        except ValueError as exc:
            raise solver_refusal(self.doc, exc) from exc
        finally:
            self.seconds += time.perf_counter() - t0


class _Records:
    """The coupling records of a history: each transfer is checked, and the worst of them is what is recorded."""

    def __init__(self):
        self.records = {}

    def carry(self, edge, mesh, values, location, state):
        """``values`` on the receiver's mesh, by ``galerkin.coupling.transfer``."""
        from galerkin.coupling import Field

        from .multiphysics import _transfer
        received, record = _transfer(edge, Field(mesh, values, location=location, unit=edge.unit, name=edge.output), state)
        old = self.records.get(edge.name)
        if old is not None:
            worst = [v for v in (old["conservation_residual"], record["conservation_residual"]) if v is not None]
            record["conservation_residual"] = max(worst) if worst else None
            record["max_abs_difference"]["value"] = max(old["max_abs_difference"]["value"], record["max_abs_difference"]["value"])
        record["transfers"] = 1 + (old or {}).get("transfers", 0)
        self.records[edge.name] = record
        return received.values


def _heat_entry(doc, name):
    from . import thermal3d as t3
    state = t3.prepare_coupled(doc.views[name])
    return state, state.document()


def _in_time(exc, midpoints, times, interval):
    """``exc`` with the interval it was met in."""
    return DocumentError(f"{exc} (in the interval from {times[interval]:g} to {times[interval + 1]:g} s)", path=exc.path, code=exc.code)


def _solve_heat(doc, name, state, heat_doc, current, edges, loop, records, say, emit):
    """``(the heat result, the electric solution of every interval, its loop's history or None)``."""
    from . import thermal_transient3d as tt3
    times = np.asarray(doc.si["study"]["time"], dtype=float)
    midpoints = 0.5 * (times[:-1] + times[1:])
    count = len(midpoints)

    sent = None if current is None else next((e for e in edges if e.source == current.name and e.target == name), None)
    back = None if current is None else next((e for e in edges if e.source == name and e.target == current.name), None)

    def solved(**given):
        return tt3._solve(heat_doc, state.mesh, state.route, state.built, state.mesh_time, False, given=given,
                          switches=None if sent is None else tuple(current.window or ()))
    if sent is None:                                     # the current takes the temperature and gives nothing back
        return solved(), None, None

    def power(solution):
        return records.carry(sent, current.mesh, np.asarray(solution.joule_power_density, dtype=float), "element", state)
    if back is None:
        states = {}
        for on in dict.fromkeys(current.on(m) for m in midpoints.tolist()):
            solution = current.solve(on)
            states[on] = solution, np.array(power(solution))
        result = solved(heat_source_density=lambda midpoint: states[current.on(midpoint)][1])
        return result, [states[current.on(m)][0] for m in midpoints.tolist()], None

    from galerkin.coupling.picard import transient_joule

    from .multiphysics import LoopNotConverged
    tolerance = units.convert(loop["tolerance"]["value"], "temperature_difference").value
    at, kept, last = {"interval": 0}, [], {}

    def conductivity(temperature):
        try:
            return current.conductivity(records.carry(back, state.mesh, np.asarray(temperature, dtype=float), "node", current.state))
        except DocumentError as exc:
            raise _in_time(exc, midpoints, times, at["interval"]) from exc

    def electric(sigma):
        last["solution"] = current.solve(current.on(float(midpoints[at["interval"]])), sigma)
        return last["solution"], None

    def heat(interval):
        def each(index, start, attempt):
            at["interval"] = index
            trial = interval(index, start, attempt)
            kept.append(last["solution"])
            return trial
        last["heat"] = solved(interval_iteration=each)
        return last["heat"], None, ()

    def failed(iterations, change, _sigma_change, interval=None):
        a, b = times[interval - 1], times[interval]
        return LoopNotConverged(
            f"study.loops: the loop of {current.name}, {name} did not converge in {iterations} iterations in the interval from "
            f"{a:g} to {b:g} s: the temperature still changed by {change:.3e} K, above {tolerance:.3g} K; no result is returned. "
            "Use a shorter interval there: the temperature then changes less in it. Or raise max_iterations, or lower relaxation",
            [change], "K")

    def report(interval):
        emit({"event": "interval_finished", "physics": [current.name, name], "interval": int(interval), "intervals": count,
              "time": float(times[interval])})
    found = transient_joule(
        np.zeros(state.mesh.num_tets), conductivity=conductivity, solve_electric=electric,
        to_heat=lambda q: records.carry(sent, current.mesh, q, "element", state), run_heat=heat, tolerance_k=tolerance,
        conductivity_tolerance=math.inf, iterations=int(loop["max_iterations"]), relaxation=float(loop["relaxation"]), phase=None,
        report=report, error=failed)[3]
    return last["heat"], kept, found


def _loop_record(loop, group, found):
    return {"physics": list(group), "method": "fixed_point", "tolerance": copy.deepcopy(loop["tolerance"]),
            "relaxation": float(loop["relaxation"]), "converged": True, "iterations": int(max(found["iterations"])),
            "iterations_per_interval": [int(n) for n in found["iterations"]],
            "residuals": [{"value": float(r), "unit": "K"} for r in found["temperature_change_k"]]}


def run(doc, verbose=True, *, on_event=None, on_result=None):
    """Solve a validated transient document: a ``multiphysics.MultiphysicsRunResult`` whose results are histories."""
    from .engine_warnings import collecting
    from .multiphysics import MultiphysicsRunResult, _edges, _merge_diagnostics, solve_order, tell_preparing
    from . import transient_chain_results as results_, very_hot
    log, results, timings = [], {}, {}
    emit = on_event if on_event is not None else (lambda event: None)
    hand = on_result if on_result is not None else (lambda name, result: None)

    def say(msg):
        log.append(msg)
        if verbose:
            print(msg)
    edges, physics = _edges(doc), doc.si["physics"]
    times = np.asarray(doc.si["study"]["time"], dtype=float)
    order = solve_order(list(physics), edges)
    say(f"multiphysics run: {doc.si.get('name', 'untitled')}")
    say("solve order: " + " -> ".join("[" + ", ".join(g) + "]" if len(g) > 1 else g[0] for g in order))
    say(f"transient study: {len(times)} times, {times[0]:g} to {times[-1]:g} s")
    (heat,) = [n for n, p in physics.items() if p["type"] == HEAT]
    dc = next((n for n, p in physics.items() if p["type"] == ELECTRIC), None)
    records, loops = _Records(), []
    group = next(g for g in order if heat in g)
    loop = next((entry for entry in doc.si["study"].get("loops", []) if sorted(entry["physics"]) == sorted(group)), None)

    def told(name, result, seconds):
        results[name], timings[name] = result, seconds
        log.extend(f"  {line}" for line in result.log)
        if verbose:
            print("\n".join(f"  {line}" for line in result.log))
        very_hot.note_member(doc, name, result)
        hand(name, result)
        if loop is None or name not in group:            # the members of a loop are told by its own events
            emit({"event": "physics_finished", "physics": name, "seconds": seconds})
    fed = dc is not None and any(e.source == dc and e.target == heat for e in edges)
    emit({"event": "loop_started", "physics": list(group)} if loop else {"event": "physics_started", "physics": dc if fed else heat})
    chosen = doc.si["study"].get(STRUCTURE_TIME, doc.si["study"]["time"])
    at = [int(np.flatnonzero(times == t)[0]) for t in chosen]
    structures = {}                                      # what refuses a structure is found before anything is solved
    for name in (n for g in order for n in g if physics[n]["type"] == STRUCTURE):
        tell_preparing(name, emit, verbose)
        with collecting(doc.views[name], name):
            structures[name] = results_.Structure(doc, name, len(at))
    t0 = time.perf_counter()
    current = None
    if dc is not None:
        tell_preparing(dc, emit, verbose)
        with collecting(doc.views[dc], dc):
            current = _Current(doc, dc)
    tell_preparing(heat, emit, verbose)
    with collecting(doc.views[heat], heat):
        state, heat_doc = _heat_entry(doc, heat)
        from . import thermal_transient3d as tt3
        tt3.check_size(heat_doc, state.mesh)               # its refusals come before the current is solved for it
        tt3.solver_inputs(state.document(), state.mesh, state.built)
        heated, electric, found = _solve_heat(doc, heat, state, heat_doc, current, edges, loop, records, say, emit)
    if loop is not None:
        loops.append(_loop_record(loop, group, found))
    if electric is None and current is not None:         # the temperature alone sets the conductivity of every interval
        (back,) = [e for e in edges if e.source == heat and e.target == dc]
        with collecting(doc.views[dc], dc):
            electric = [current.solve(current.on(0.5 * (a + b)), current.conductivity(
                records.carry(back, state.mesh, np.asarray(T, dtype=float), "node", current.state)))
                for a, b, T in zip(times[:-1].tolist(), times[1:].tolist(), np.asarray(heated.temperature)[1:])]
    spent = time.perf_counter() - t0

    def current_result():
        made = results_.electric_history(current, times, electric, None if found is None else found["iterations"],
                                         heated.temperature if current.follows else None)
        told(dc, made, current.seconds)

    def heat_result():
        told(heat, heated, spent - (0.0 if current is None else current.seconds))
    first, second = (current_result, heat_result) if fed else (heat_result, current_result)
    first()
    if dc is not None:
        if loop is None:
            emit({"event": "physics_started", "physics": heat if fed else dc})
        second()
    if loop is not None:
        emit({"event": "loop_finished", "physics": list(group), "iterations": loops[0]["iterations"]})
    switches = tuple((current.window if fed else heat_doc.si["physics"][heat].get("heat_source_window")) or ())
    for name, solid in structures.items():
        emit({"event": "physics_started", "physics": name})
        t0 = time.perf_counter()
        (edge,) = [e for e in edges if e.target == name]
        with collecting(doc.views[name], name):
            made = results_.stress_history(
                solid, times, at,
                lambda k: records.carry(edge, state.mesh, np.asarray(heated.temperature[k], dtype=float), "node", solid.state),
                np.asarray(heated.temperature), switches)
        told(name, made, time.perf_counter() - t0)
    for name in physics:
        for one in (doc.views[name], results[name].doc):
            _merge_diagnostics(doc.diagnostics, one.diagnostics)
    ordered = {n: results[n] for g in order for n in g}
    made = MultiphysicsRunResult(doc, order, ordered, {c: records.records[c] for c in doc.si["couplings"]}, loops, timings, log)
    made.study = {"type": "transient", "time": times.tolist(), STRUCTURE_TIME: [float(times[k]) for k in at]}
    return made
