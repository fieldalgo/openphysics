# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Warnings that the documents with a static prestress share, whatever solves them.

A buckling or vibration document can hold the body differently in the static solve that gives its stress. Two things can
then go wrong without an error, and each has one code and one sentence for every type: a hold of the static solve that is
released afterwards (``W-PRESTRESS-SUPPORT-RELEASED``), and a static state that has already buckled on its own supports
(``W-PRESTRESS-UNSTABLE``).
"""
from __future__ import annotations

SUPPORT_RELEASED = "W-PRESTRESS-SUPPORT-RELEASED"
UNSTABLE = "W-PRESTRESS-UNSTABLE"


def warn(doc, name, key, code, message) -> None:
    """The warning ``code`` at ``physics.<name>.<key>``, once, acknowledged by the entry's ``accept``."""
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    if any(d.code == code and d.message == message for d in doc.diagnostics):
        return
    found = Diagnostic(code, f"physics.{name}.{key}", message)
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(code)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def warn_released(doc, name, static_key, key, released) -> None:
    """Warn of ``released``, {boundary: words for the components} that the supports ``static_key`` of the static solve
    hold and the supports ``key`` do not; nothing for an empty one. Each is a key of the entry or a list of keys."""
    static_key, key = ([k] if isinstance(k, str) else list(k) for k in (static_key, key))
    listed = "; ".join(f"{boundary}: {', '.join(words)}" for boundary, words in released.items() if words)
    if listed:
        warn(doc, name, static_key[0], SUPPORT_RELEASED, (
            f"{' and '.join(static_key)} {'hold' if len(static_key) > 1 else 'holds'} {listed} and {' and '.join(key)} "
            f"{'do' if len(key) > 1 else 'does'} not: the reaction of the static solution there is taken to "
            "stay on as a constant load when that hold is released; without such a load the prestress would change and "
            "this result does not apply"))


def warn_unstable(doc, name, static_key, count) -> None:
    """Warn that the static state has ``count`` unstable modes on the supports ``static_key``, a key of the entry or a
    list of keys; nothing for 0."""
    keys = [static_key] if isinstance(static_key, str) else list(static_key)
    if count:
        given = " and ".join(keys)
        advice = (f"mechanics.buckling3d with {given} as its supports gives the buckling load" if len(keys) == 1
                  and keys[0] != "prestress_displacement" else "mechanics.buckling3d takes no supports by component, so "
                  "raise the loads in steps to find where this begins")
        warn(doc, name, keys[0], UNSTABLE, (
            f"the static loads buckle the body on {given} alone, with {count} unstable mode{'s' * (count > 1)}: the "
            "linear static stress is not a state that it can keep, so this result belongs to no real one. Lower the "
            f"loads, or give in {given} everything that holds the body while it is loaded; {advice}"))
