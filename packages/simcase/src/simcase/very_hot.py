# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``I-VERY-HOT``: a note after a heat solve whose hottest temperature almost no solid survives.

A voltage written in V for mV heats a bar to 1e8 K, and the linear equations answer without a word. The note says so and
names what heats the body in the document. It is no warning: the result stands, and ``run --strict`` does not stop on it."""
import numpy as np

CODE = "I-VERY-HOT"
#: K; tungsten, the last metal to melt, melts at 3695 K, and a few carbides near 4200 K
LIMIT = 4000.0
#: the types that solve the heat of solids; those with a fluid or a gas beside them are left out
FAMILIES = ("joule.", "thermoelectric.", "em.induction_heating", "thermal.", "mechanics.")
FLUIDS = ("thermal.buoyant2d", "thermal.transient_buoyant2d", "thermal.low_mach_buoyant2d", "thermal.conjugate2d", "thermal.conjugate3d",
          "thermal.participating_radiation2d")
#: the keys of an entry that heat the body
SOURCES = ("prescribed_electric_potential", "inward_current", "inward_current_density", "coils", "heat_source_density", "inward_heat_flux")


def _given(tree, inside=False):
    """The largest temperature that the resolved ``tree`` of the physics gives: a number under a key named after one."""
    if isinstance(tree, dict):
        return max((_given(v, inside or "temperature" in str(k)) for k, v in tree.items()), default=0.0)
    if isinstance(tree, (list, tuple)):
        return max((_given(v, inside) for v in tree), default=0.0)
    return float(tree) if inside and isinstance(tree, (int, float)) and not isinstance(tree, bool) else 0.0


def _temperature(result):
    """The result's temperatures (K), of every node and time, or None: each family of results keeps them in its own place."""
    # the solution first: a saved field of the result itself counts as read by whoever keeps the run (Studio reads each once)
    for holder in (getattr(result, "solution", None), result, getattr(result, "solved", None)):
        found = getattr(holder, "temperature", None)
        if found is not None:
            return np.asarray(found, dtype=float)
    fields = getattr(result, "fields", None)
    fields = fields() if callable(fields) else fields
    found = fields.get("temperature") if hasattr(fields, "get") else None
    return None if found is None else np.asarray(found, dtype=float)


def note(result) -> None:
    """``flag`` for a finished run, unless its kind has done so before it closed its summary."""
    doc = getattr(result, "doc", None)
    if getattr(doc, "si", None) is not None and not any(d.code == CODE for d in doc.diagnostics):
        flag(doc, lambda: _temperature(result))


def note_member(doc, name, result) -> None:
    """``flag`` for the solved entry ``name`` of a multiphysics document ``doc``, on the entry's own document: once, where the
    heat is solved (a structure that takes its temperature from another entry repeats nothing). What heats the body may
    stand in the entry a coupling comes from."""
    own = getattr(result, "doc", None)
    couplings = [c for c in (doc.si.get("couplings") or {}).values() if c["to"].partition(".")[0] == name]
    if getattr(own, "si", None) is None or any(c["to"].partition(".")[2] == "temperature" for c in couplings) or \
            any(d.code == CODE for d in own.diagnostics):
        return
    physics = doc.si["physics"]
    feeding = dict.fromkeys(c["from"].partition(".")[0] for c in couplings)
    flag(own, lambda: _temperature(result), physics,
         [f"physics.{other}.{key}" for other in feeding for key in SOURCES if physics[other].get(key)])


def flag(doc, temperature, given=None, carried=()) -> None:
    """Add ``I-VERY-HOT`` to ``doc`` when the hottest of its solved ``temperature`` (K; an array, or a function that gives it
    or None) is above ``LIMIT`` at any time, and no temperature that the document gives is. For an entry of a multiphysics
    document, ``given`` is the physics of that whole document and ``carried`` the paths of what heats it through a coupling."""
    physics = doc.si.get("physics")
    if not isinstance(physics, dict) or len(physics) != 1:
        return
    (name, entry), = physics.items()
    kind = str(entry.get("type"))
    if not kind.startswith(FAMILIES) or kind in FLUIDS:
        return
    temperature = temperature() if callable(temperature) else np.asarray(temperature, dtype=float)
    if temperature is None or temperature.size == 0:
        return
    hottest = float(np.max(temperature))
    if not hottest > LIMIT or _given(physics if given is None else given) > LIMIT:
        return
    from physmat.units import Diagnostic
    sources = [key for key in SOURCES if entry.get(key)] + list(carried)
    size = f"{hottest:.3g}" if hottest >= 1e6 else f"{hottest:,.0f}"
    doc.diagnostics.append(Diagnostic(CODE, f"physics.{name}", (
        f"the hottest temperature is {size} K: almost no solid stays solid there (tungsten melts at 3695 K). Check the size and the unit of "
        "what heats the body" + (f": {', '.join(sources)}" if sources else "")
        + ("" if "phase_change" in kind else ". The model does not melt or boil"))))
