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
#: element kind: (required value, optional value or None)
ELEMENTS = {"resistor": ("resistance", None), "inductor": ("inductance", None),
            "capacitor": ("capacitance", "electric_potential"), "voltage_source": ("electric_potential", None),
            "current_source": ("current", None)}
VALUES = ("resistance", "inductance", "capacitance", "electric_potential", "current")
_LATER = {kind: f"a circuit block takes {', '.join(ELEMENTS)}; a {kind} is not read from a document yet "
                "(galerkin.circuit_eddy_current has it)" for kind in ("diode", "switch")}


def _refuse(message, path, code="E-CONTRACT"):
    common.refuse(message, path, code)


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
           {"pattern": f"{e}.element", "kind": "enum", "values": list(ELEMENTS), "required": True,
            "refused_values": dict(_LATER)},
           *nodes_slots(e)]
    out += [{"pattern": f"{e}.{key}", "kind": "quantity", "quantity": key, "forms": ["QS", "AV"]}
            for key in ("resistance", "inductance", "capacitance")]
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


def check(p, path, branches, check_drive):
    """Refuse a block that cannot be solved; ``branches`` is ``{name: document path}`` of the field's sources."""
    block, where = p[BLOCK], f"{path}.{BLOCK}"
    elements = block["elements"]
    used = set()
    for name, spec in elements.items():
        at = f"{where}.elements.{name}"
        if name in branches:
            _refuse(f"{at}: {name!r} is also the name of {branches[name]}; every name is used once", at)
        used.update(checked_nodes(spec, at, distinct=True))
        kind = spec["element"]
        needed, optional = ELEMENTS[kind]
        for key in VALUES:
            if key in spec and key not in (needed, optional):
                _refuse(f"{at}.{key}: a {kind} takes {needed}" + (f" and {optional}" if optional else ""),
                        f"{at}.{key}", "E-KEY-UNKNOWN")
        if needed not in spec:
            _refuse(f"{at}.{needed}: a {kind} needs its {needed}", f"{at}.{needed}", "E-KEY-MISSING")
        if kind in ("voltage_source", "current_source"):
            check_drive(spec[needed], f"{at}.{needed}")
        elif not float(spec[needed]) > 0:
            _refuse(f"{at}.{needed}: above 0", f"{at}.{needed}", "E-DOMAIN")
        if optional in spec and isinstance(spec[optional], dict):
            _refuse(f"{at}.{optional}: a capacitor's {optional} is its voltage at the first time, one number",
                    f"{at}.{optional}", "E-VALUE-FORM")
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
        elif kind == "voltage_source":
            out.append(engine.VoltageSource(name, a, b, electric_potential=signal(spec["electric_potential"])))
        else:
            out.append(engine.CurrentSource(name, a, b, current=signal(spec["current"])))
    out += [engine.FieldBranch(name, *p_nodes(p, path, at)) for name, at in branches.items()]
    return engine.Circuit(out, ground=p[BLOCK].get("ground", "0"))


# ----------------------------------------------------------------------------- results

#: array: (engine field, quantity, names of its columns)
SERIES = {"element_current": ("current", "element_current", "elements"),
          "element_electric_potential": ("electric_potential", "element_electric_potential", "elements"),
          "element_electric_power": ("electric_power", "element_electric_power", "elements"),
          "node_electric_potential": ("node_electric_potential", "node_electric_potential", "nodes"),
          "flux_linkage": ("flux_linkage", "flux_linkage", "windings"),
          "stored_energy": ("stored_energy", "stored_energy", "storages")}


def columns(solved):
    """``{"elements", "nodes", "windings", "storages": [names]}``: the order of each array's columns."""
    return {"elements": list(solved.current), "nodes": list(solved.node_electric_potential),
            "windings": list(solved.flux_linkage), "storages": list(solved.stored_energy)}


def arrays(solved, stack):
    names, count = columns(solved), len(solved.time)
    return {key: stack(getattr(solved, field), names[of], count) for key, (field, _q, of) in SERIES.items()}


def field_specs(solved):
    names, count = columns(solved), len(solved.time)
    return {key: {"quantity": quantity, "location": f"times_circuit_{of}", "shape": [count, len(names[of])],
                  "components": names[of]} for key, (_f, quantity, of) in SERIES.items()}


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
    return {"ground": ground, "nodes": names["nodes"], "elements": elements}
