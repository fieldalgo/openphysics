# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The ``circuit`` block of a magnetic document: lumped elements at named nodes, joined to the document's coils,
windings and solid conductors (``galerkin.circuit_eddy_current.Circuit``).

``circuit: {"ground": "0", "elements": {name: {"element": kind, "nodes": [positive, negative], ...}}}`` with the kinds
of ``ELEMENTS``. A coil, winding or conductor enters the circuit by ``nodes`` in its own entry. An element's voltage is
v(positive) - v(negative) and its current flows through it from the positive to the negative node. The structure (a
path to ground, no loop of voltage sources, no cut set of current sources) is checked by the engine's ``Circuit``
before meshing.
"""

from __future__ import annotations

from . import em_axisymmetric as common

BLOCK = "circuit"
#: element kind: (required keys, optional keys)
ELEMENTS = {"resistor": (("resistance",), ()), "inductor": (("inductance",), ()),
            "capacitor": (("capacitance",), ("electric_potential",)), "voltage_source": (("electric_potential",), ()),
            "current_source": (("current",), ()),
            "diode": (("resistance", "blocking_resistance"), ("electric_potential",)),
            "switch": (("resistance", "blocking_resistance", "time"), ("closed",))}
KEYS = ("resistance", "blocking_resistance", "inductance", "capacitance", "electric_potential", "current", "time",
        "closed")
#: what a constant electric_potential of an element is
_CONSTANT = {"capacitor": "its voltage at the first time", "diode": "its forward threshold"}
#: a capacitor's voltage, an inductor's current or a flux linkage that changes by more than this part of its range over the
#: run in one step is not resolved: the step is longer than the time constant that limits the change
_IMPULSE = 0.5
#: ... with a current or voltage above this part of the circuit's largest (the rounding of an idle winding is no change)
_IDLE = 1e-9
#: a switch acts from an instant this close to one of the study's, in steps (the engine's own rule)
_ON_GRID = 1e-9


def _refuse(message, path, code="E-CONTRACT"):
    common.refuse(message, path, code)


def _a(kind):
    return ("an " if kind[0] in "aeiou" else "a ") + kind


def nodes_slots(prefix):
    return [{"pattern": f"{prefix}.nodes", "kind": "structural", "forms": ["LIST"]},
            {"pattern": f"{prefix}.nodes[]", "kind": "id"}]


def circuit_slots(p, drive_slots):
    """The slots of the block below the physics entry ``p``; ``drive_slots(prefix, key, quantity)`` gives a
    waveform's."""
    c = f"{p}.{BLOCK}"
    e = f"{c}.elements.*"
    out = [{"pattern": c, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{c}.ground", "kind": "id", "default": "0", "default_reason": "the node at 0 V is named 0"},
           {"pattern": f"{c}.elements", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": e, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{e}.element", "kind": "enum", "values": list(ELEMENTS), "required": True},
           *nodes_slots(e),
           {"pattern": f"{e}.time", "kind": "quantity", "quantity": "time", "forms": ["TA"]},
           {"pattern": f"{e}.closed", "kind": "bool"}]
    out += [{"pattern": f"{e}.{key}", "kind": "quantity", "quantity": key, "forms": ["QS", "AV"]}
            for key in ("resistance", "blocking_resistance", "inductance", "capacitance")]
    return out + drive_slots(e, "electric_potential", "electric_potential") + drive_slots(e, "current", "current")


def checked_nodes(spec, at, *, distinct):
    """The (positive, negative) node names of an entry."""
    nodes = spec.get("nodes")
    if nodes is None:
        _refuse(f"{at}.nodes: name the two circuit nodes [positive, negative] it joins (an otherwise unused node "
                "leaves it open)", f"{at}.nodes", "E-KEY-MISSING")
    if len(nodes) != 2:
        _refuse(f"{at}.nodes: two node names [positive, negative], not {len(nodes)}", f"{at}.nodes", "E-VALUE-FORM")
    if distinct and nodes[0] == nodes[1]:
        _refuse(f"{at}.nodes: both ends are on node {nodes[0]!r}", f"{at}.nodes")
    return tuple(nodes)


def _check_values(spec, kind, at, check_drive, times):
    """The values of one element, against its kind and the study's ``times``."""
    needed, optional = ELEMENTS[kind]
    for key in KEYS:
        if key in spec and key not in needed + optional:
            _refuse(f"{at}.{key}: {_a(kind)} takes {', '.join(needed + optional)}", f"{at}.{key}", "E-KEY-UNKNOWN")
    for key in needed:
        if key not in spec:
            _refuse(f"{at}.{key}: {_a(kind)} needs its {key}", f"{at}.{key}", "E-KEY-MISSING")
        if kind in ("voltage_source", "current_source"):
            check_drive(spec[key], f"{at}.{key}")
        elif key != "time" and not float(spec[key]) > 0:
            _refuse(f"{at}.{key}: above 0", f"{at}.{key}", "E-DOMAIN")
    if kind in _CONSTANT and "electric_potential" in spec:
        where = f"{at}.electric_potential"
        if isinstance(spec["electric_potential"], dict):
            _refuse(f"{where}: {_a(kind)}'s electric_potential is {_CONSTANT[kind]}, one number", where, "E-VALUE-FORM")
        if kind == "diode" and float(spec["electric_potential"]) < 0:
            _refuse(f"{where}: a forward threshold is not negative", where, "E-DOMAIN")
    if "blocking_resistance" in needed and not float(spec["resistance"]) < float(spec["blocking_resistance"]):
        _refuse(f"{at}.blocking_resistance: above the resistance ({float(spec['resistance']):g} Ohm)",
                f"{at}.blocking_resistance", "E-DOMAIN")
    if kind == "switch":
        _check_instants([float(v) for v in spec["time"]], f"{at}.time", times)


def _check_instants(instants, where, times):
    if not instants:
        _refuse(f"{where}: a switch gives at least one instant at which it turns over", where, "E-VALUE-FORM")
    if any(not b > a for a, b in zip(instants, instants[1:])):
        _refuse(f"{where}: the instants increase strictly", where, "E-DOMAIN")
    step = (times[-1] - times[0]) / (len(times) - 1)
    for instant in instants:
        k = round((instant - times[0]) / step)
        if not 0 <= k < len(times) or abs(instant - times[k]) > _ON_GRID * step:
            _refuse(f"{where}: {instant:.9g} s is not one of study.time's instants (steps of {step:.6g} s); choose the "
                    "step so that it divides them", where, "E-DOMAIN")


def check(p, path, branches, check_drive, times):
    """Refuse a block that cannot be solved; ``branches`` is ``{name: document path}`` of the field's sources and
    ``times`` the study's instants (s)."""
    block, where = p[BLOCK], f"{path}.{BLOCK}"
    elements = block["elements"]
    used = set()
    for name, spec in elements.items():
        at = f"{where}.elements.{name}"
        if name in branches:
            _refuse(f"{at}: {name!r} is also the name of {branches[name]}; every name is used once", at)
        used.update(checked_nodes(spec, at, distinct=True))
        _check_values(spec, spec["element"], at, check_drive, times)
    for name, at in branches.items():
        used.update(p_nodes(p, path, at))
    ground = block.get("ground", "0")
    if ground not in used:
        _refuse(f"{where}.ground: nothing is connected to the ground node {ground!r}", f"{where}.ground")
    try:
        build(p, branches, path, lambda spec: 0.0)
    except ValueError as exc:
        _refuse(f"{where}: {exc}", where)


def p_nodes(p, path, at):
    group, name = at[len(path) + 1:].split(".", 1)
    return checked_nodes(p[group][name], at, distinct=False)


def build(p, branches, path, signal):
    """The engine's ``Circuit``: the block's elements in document order, then the field's sources. ``signal`` turns a
    drive into a number or a callable t -> value."""
    from galerkin import circuit_eddy_current as engine
    out = []
    for name, spec in p[BLOCK]["elements"].items():
        a, b = spec["nodes"]
        kind = spec["element"]
        if kind == "resistor":
            out.append(engine.Resistor(name, a, b, resistance=float(spec["resistance"])))
        elif kind == "inductor":
            out.append(engine.Inductor(name, a, b, inductance=float(spec["inductance"])))
        elif kind == "capacitor":
            start = spec.get("electric_potential")
            out.append(engine.Capacitor(name, a, b, capacitance=float(spec["capacitance"]),
                                        electric_potential=None if start is None else float(start)))
        elif kind == "diode":
            start = spec.get("electric_potential")
            out.append(engine.Diode(name, a, b, resistance=float(spec["resistance"]),
                                    blocking_resistance=float(spec["blocking_resistance"]),
                                    electric_potential=None if start is None else float(start)))
        elif kind == "switch":
            out.append(engine.Switch(name, a, b, resistance=float(spec["resistance"]),
                                     blocking_resistance=float(spec["blocking_resistance"]),
                                     time=[float(v) for v in spec["time"]], closed=bool(spec.get("closed", False))))
        elif kind == "voltage_source":
            out.append(engine.VoltageSource(name, a, b, electric_potential=signal(spec["electric_potential"])))
        else:
            out.append(engine.CurrentSource(name, a, b, current=signal(spec["current"])))
    out += [engine.FieldBranch(name, *p_nodes(p, path, at)) for name, at in branches.items()]
    return engine.Circuit(out, ground=p[BLOCK].get("ground", "0"))


# ----------------------------------------------------------------------------- solving

def impulses(solved, elements):
    """``[(name, quantity, step index, part of the range, value)]`` of what follows the time step: the current of a
    capacitor whose voltage jumps, the voltage of an inductor or winding whose current or flux linkage jumps."""
    import numpy as np
    def of(kind, values):
        return {n: values[n] for n, spec in elements.items() if spec["element"] == kind}
    out = []
    for states, answer, quantity in ((of("capacitor", solved.electric_potential), solved.current, "current"),
                                     (of("inductor", solved.current), solved.electric_potential, "voltage"),
                                     (dict(solved.flux_linkage), solved.electric_potential, "voltage")):
        floor = _IDLE * max(float(np.abs(v).max()) for v in answer.values())
        for name, values in states.items():
            spread = float(np.ptp(values))
            if not spread > 0:
                continue
            jumps = np.abs(np.diff(values)) / spread
            k = int(np.argmax(jumps))
            if jumps[k] > _IMPULSE and abs(answer[name][k + 1]) > floor:
                out.append((name, quantity, k + 1, float(jumps[k]), float(answer[name][k + 1])))
    return out


def solve(call, doc, p, path, branches):
    """``call()``, an engine solve with a circuit, with its refusal of an interrupted current as
    ``E-INTERRUPTED-CURRENT`` and its warning about an alternating diode as ``W-DIODE-CHATTER``, each at the element it
    names, and ``W-CIRCUIT-IMPULSE`` at every element whose current or voltage follows the time step. Other errors and
    warnings pass. ``branches`` is ``{name: document path}`` of the field's sources."""
    import warnings

    from galerkin.circuit_eddy_current import CircuitChatterWarning, CircuitInterruptionError
    from physmat.units import Diagnostic
    elements = p[BLOCK]["elements"]

    def named(text, kind):
        """The path of the only element of a kind that the text names, else that of the elements."""
        found = [n for n, spec in elements.items() if spec["element"] == kind and repr(n) in text]
        return f"{path}.{BLOCK}.elements" + (f".{found[0]}" if len(found) == 1 else "")
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = call()
    except CircuitInterruptionError as exc:
        where = named(str(exc).split(" at t = ")[0], "switch")
        _refuse(f"{where}: {exc}", where, "E-INTERRUPTED-CURRENT")
    def add(code, where, message):
        if not any(d.code == code and d.path == where for d in doc.diagnostics):
            doc.diagnostics.append(Diagnostic(code, where, message))
    for name, quantity, k, part, value in impulses(result, elements):
        what = "voltage" if quantity == "current" else "current" if name in elements else "flux linkage"
        where = branches.get(name, f"{path}.{BLOCK}.elements.{name}")
        add("W-CIRCUIT-IMPULSE", where,
            f"the {what} of {name!r} changes by {100 * part:.3g} % of its range in the step to t = {result.time[k]:.6g} s, "
            f"faster than the step resolves: its {quantity} there ({value:.4g} {'A' if quantity == 'current' else 'V'}) "
            "is about the change over the step, and grows as the step shrinks; with BDF2 the next step has a false value of "
            "the opposite sign, and the energies of both are wrong. Ramp the source, add the resistance the real circuit has, or "
            "shorten the step below the time constant")
    for w in caught:
        if issubclass(w.category, CircuitChatterWarning):
            add("W-DIODE-CHATTER", named(str(w.message), "diode"), str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return result


# ----------------------------------------------------------------------------- results

#: array: (engine field, quantity, names of its columns)
SERIES = {"element_current": ("current", "element_current", "elements"),
          "element_electric_potential": ("electric_potential", "element_electric_potential", "elements"),
          "element_electric_power": ("electric_power", "element_electric_power", "elements"),
          "node_electric_potential": ("node_electric_potential", "node_electric_potential", "nodes"),
          "flux_linkage": ("flux_linkage", "flux_linkage", "windings"),
          "stored_energy": ("stored_energy", "stored_energy", "storages")}


def columns(solved):
    """``{"elements", "nodes", "windings", "storages": [names]}``: the order of each array's columns; with diodes or
    switches also ``"states"``."""
    states = {"states": [n for n in solved.current if n in solved.conducting]} if solved.conducting else {}
    return {"elements": list(solved.current), "nodes": list(solved.node_electric_potential),
            "windings": list(solved.flux_linkage), "storages": list(solved.stored_energy), **states}


def arrays(solved, stack):
    names, count = columns(solved), len(solved.time)
    out = {key: stack(getattr(solved, field), names[of], count) for key, (field, _q, of) in SERIES.items()}
    if solved.conducting:
        out["element_conducting"] = stack(solved.conducting, names["states"], count).astype("int64")
    out["numerical_dissipation"] = stack({"": solved.numerical_dissipation}, [""], count)[:, 0]
    return out


def field_specs(solved):
    names, count = columns(solved), len(solved.time)
    out = {key: {"quantity": quantity, "location": f"times_circuit_{of}", "shape": [count, len(names[of])],
                 "components": names[of]} for key, (_f, quantity, of) in SERIES.items()}
    if solved.conducting:
        out["element_conducting"] = {"quantity": None, "location": "times_circuit_states",
                                     "shape": [count, len(names["states"])], "components": names["states"]}
    out["numerical_dissipation"] = {"quantity": "numerical_dissipation", "location": "times", "shape": [count]}
    return out


def summary(solved, ground, value_object):
    """The ``circuit`` block of a summary: every element's last and largest values (magnitudes)."""
    import numpy as np

    def pair(values, quantity):
        return {f"{quantity}_at_end": value_object(float(values[-1]), quantity),
                f"largest_{quantity}": value_object(float(np.abs(values).max()), quantity)}
    names = columns(solved)
    elements = {n: {**pair(solved.current[n], "current"), **pair(solved.electric_potential[n], "electric_potential"),
                    **pair(solved.electric_power[n], "electric_power")} for n in names["elements"]}
    for n in names["windings"]:
        elements[n].update(pair(solved.flux_linkage[n], "flux_linkage"))
    for n in names["storages"]:
        elements[n].update(pair(solved.stored_energy[n], "stored_energy"))
    for n in names.get("states", ()):
        elements[n].update(conducting_at_end=bool(solved.conducting[n][-1]),
                           state_change_count=int(solved.state_change_count[n]))
    out = {"ground": ground, "nodes": names["nodes"], "elements": elements}
    lost = solved.numerical_dissipation
    # the first step within rounding of the largest |lost|: BDF2 gives back a step's loss at the next one, and which of
    # the two equal magnitudes rounds larger (and so the reported sign and time) depended on the BLAS's last digit
    size = np.abs(lost)
    if not len(size) or not np.isfinite(size).all():     # a NaN or inf is reported where it is, as before
        k = int(np.argmax(size)) if len(size) else 0
    else:
        k = int(np.flatnonzero(size >= size.max() * (1 - 64 * np.finfo(float).eps))[0])
    out["total_numerical_dissipation"] = value_object(float(lost.sum()), "numerical_dissipation")
    out["largest_numerical_dissipation"] = {**value_object(float(lost[k]), "numerical_dissipation"),
                                            "time": value_object(float(solved.time[k]), "time")}
    stored = solved.magnetic_energy + sum(solved.stored_energy.values(), np.zeros(len(lost)))
    out["largest_total_stored_energy"] = value_object(float(stored.max()), "stored_energy")
    return out
