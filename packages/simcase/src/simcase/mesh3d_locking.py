# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` and ``W-P2-THIN-PLATE`` of the 3D structure kinds (internal): galerkin's ``slender_solids`` as a
diagnostic of the document, raised before the solve and acknowledged by the physics entry's ``accept``."""
from __future__ import annotations

import functools

LINEAR, QUADRATIC = "W-P1-LOCKING", "W-P2-THIN-PLATE"


def reported(solve):
    """Decorator of a kind's solve: galerkin's own warning of the same solid is not raised a second time."""
    @functools.wraps(solve)
    def quiet(*args, **kwargs):
        from galerkin.slender_solid3d import slender_solids_reported
        with slender_solids_reported():
            return solve(*args, **kwargs)
    return quiet


def warn(doc, mesh, fixed, instead=None, note=None) -> None:
    """Append the warning at ``mesh.element_size`` for the worst slender solid of ``mesh`` (``Mesh3D`` or
    ``QuadraticMesh3D``). ``instead`` names what solves the same problem without the error; ``note`` ends the message."""
    from galerkin.slender_solid3d import MIN_ACROSS, slender_solids
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    found = slender_solids(mesh, prescribed_displacement=fixed)
    if not found:
        return
    solid = found[0]
    comp = doc.component
    unit = 1e-12 * float(comp.pm_per_unit)

    def length(value):
        return f"{value / unit:.4g} {comp.length_unit}"

    said = (f"the body is {length(solid.thickness)} thick along {'xyz'[solid.axis]} and reaches {length(solid.reach)} from "
            "its supports")
    others = "" if len(found) == 1 else f" ({len(found)} separate bodies are; this is the worst)"
    if solid.element_order == 1:
        code = LINEAR
        said += (f", with about {solid.elements_across:.2g} elements across the thickness (fewer than {MIN_ACROSS}){others}; "
                 "linear tetrahedra lock in bending: deflections come out too small (about 45 % at 2 elements, 20 % at 4) "
                 "and frequencies too high")
    else:
        code = QUADRATIC
        said += (f", on elements of about {length(solid.element_extent)}{others}; ten-node tetrahedra this long are too "
                 "stiff in a thin plate held on its sides: deflections come out 8 to 18 % too small at 1.25 times the advised size "
                 "and 22 to 37 % at 1.8 times")
    said += f". Use a mesh.element_size of at most {length(solid.advised_extent)}" + (f", or {instead}" if instead else "")
    said += ". A body that does not bend is not affected" + (f". {note}" if note else "")
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(code)
    diagnostic = Diagnostic(code, "mesh.element_size", said)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))
