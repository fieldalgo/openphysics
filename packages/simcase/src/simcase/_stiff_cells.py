# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of a static solve on linear cells, from its own stress (``galerkin.stress_recovery``)."""
from __future__ import annotations

import numpy as np

CODE = "W-P1-LOCKING"
#: the estimated computed over true deflection below which a body is reported
LEAST_RATIO = 0.9
#: a stress below this part of E alpha dT belongs to a body that expands freely
FREE_EXPANSION = 1e-3
#: from this Poisson ratio on, the message names the incompressibility
NEARLY_INCOMPRESSIBLE = 0.45


def thermal_stress(inputs, temperature):
    """The stress E alpha dT (Pa) of a held body, the scale of ``FREE_EXPANSION``."""
    largest = lambda v: max(abs(float(x)) for x in (v.values() if isinstance(v, dict) else (v,)))     # noqa: E731
    change = np.abs(np.asarray(temperature, dtype=float) - float(inputs["stress_free_temperature"])).max()
    return largest(inputs["youngs_modulus"])*largest(inputs["linear_expansion_coefficient"])*float(change)


def note(doc, mesh, stress, inputs, where, instead, *, plane=None, scale=0.0) -> None:
    """Append the diagnostic at ``where`` for the stiffest body of ``mesh``, unless the document has the code already.

    inputs: the solver's arguments with youngs_modulus and poisson_ratio; instead: what solves it without the error;
    scale: a stress of which ``FREE_EXPANSION`` counts as none."""
    from galerkin.stress_recovery import linear_cell_stiffness
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    if any(d.code == CODE for d in doc.diagnostics):
        return
    bodies = [b for b in linear_cell_stiffness(mesh, stress, plane=plane, youngs_modulus=inputs["youngs_modulus"],
                                               poisson_ratio=inputs["poisson_ratio"])
              if b.deflection_ratio < LEAST_RATIO and b.stress > FREE_EXPANSION*scale]
    if not bodies:
        return
    worst = bodies[0]
    cells = "triangles" if plane else "tetrahedra"
    short = 100*(1 - worst.deflection_ratio)
    others = "" if len(bodies) == 1 else f" ({len(bodies)} separate bodies are; this is the worst)"
    wrong = (f"Deflections come out about {short:.0f} % too small, or the reactions to a prescribed displacement too large in the "
             "same proportion") if scale == 0 else (
             f"The elastic energy of the thermal stress is about {short:.0f} % off, and a bending comes out too small")
    said = (f"the stress jumps between neighbouring linear {cells} are large{others}: they are too stiff for this load. {wrong}. "
            f"Use {instead}, or a smaller element size, at least 8 cells through a wall that bends")
    if worst.largest_poisson_ratio >= NEARLY_INCOMPRESSIBLE:
        said += (f". The material is nearly incompressible (poisson_ratio {worst.largest_poisson_ratio:g}), where linear "
                 f"{cells} stay too stiff on much finer meshes")
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(CODE)
    found = Diagnostic(CODE, where, said)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))
