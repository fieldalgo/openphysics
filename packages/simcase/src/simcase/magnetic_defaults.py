# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The line of a document's summary that names the materials solved with relative_permeability 1 because none is given.

The value is right for copper and air, so it is no warning; iron without its permeability solves as air, and nothing else on the
screen would say so.
"""
from __future__ import annotations

#: the kinds whose field is the magnetic one of given currents and magnets (waves and cavities have their own)
TYPES = frozenset({
    "em.magnetostatics2d", "em.transient_eddy2d", "em.eddy_current2d", "em.eddy_current_axisymmetric",
    "em.induction_heating_axisymmetric", "em.rotating_machine2d", "em.rotating_machine_static2d", "em.magnetostatics3d",
    "em.eddy_current3d", "em.transient_eddy3d", "em.moving_conductor3d", "em.induction_heating3d"})
GIVEN = ("relative_permeability", "bh_model")


def unstated_line(doc) -> str | None:
    """``None`` for another kind, and when every material record gives its permeability or a B-H curve."""
    physics = doc.data.get("physics")
    if not isinstance(physics, dict) or not any(isinstance(p, dict) and p.get("type") in TYPES for p in physics.values()):
        return None
    materials = doc.data.get("materials") or {}
    names = [name for name, record in materials.items() if isinstance(record, dict) and not any(key in record for key in GIVEN)]
    if not names:
        return None
    return (f"  relative_permeability is not given for {', '.join(names)}: solved with 1, as copper or air. Iron and other magnetic materials "
            "need their own")
