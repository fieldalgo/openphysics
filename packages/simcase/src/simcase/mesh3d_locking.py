# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` and ``W-P2-THIN-PLATE`` of the 3D structure kinds (internal): galerkin's ``slender_solids`` as a
diagnostic of the document, raised before the solve and acknowledged by the physics entry's ``accept``."""
from __future__ import annotations

import contextlib
import functools
from fractions import Fraction

from . import mesh_file
import warnings

LINEAR, QUADRATIC = "W-P1-LOCKING", "W-P2-THIN-PLATE"
#: galerkin's words of a nearly incompressible body: a smaller element_size is then no advice
FINER_HELPS_LITTLE = "more cells help little"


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
    from galerkin.slender_solid3d import slender_solids
    report(doc, slender_solids(mesh, prescribed_displacement=fixed), instead, note)


@contextlib.contextmanager
def from_solver(doc, instead=None):
    """``warn`` for a solve whose supports only galerkin knows, those that links and springs make: the solver's own finding
    is appended after it."""
    from galerkin.slender_solid3d import slender_solids_reported
    found = []
    with slender_solids_reported(found):
        yield
    report(doc, [solid for i, solid in enumerate(found) if solid not in found[:i]], instead,   # one a solid, not one a solve
           "Parts that a bolt or a rigid link joins count as one body where that is worse")


@contextlib.contextmanager
def with_solution(doc, mesh, fixed, where, instead):
    """``warn`` around a solve that judges linear tetrahedra by its own result too (galerkin's ``LockingWarning``): one
    ``W-P1-LOCKING`` for both, at ``mesh.element_size``, with what each found. When the shape of the body gives none, the solver's
    stands at ``where`` as ``_stiff_cells.engine_locking`` writes it. A solve that fails leaves the finding on the shape."""
    from galerkin.slender_solid3d import slender_solids

    from ._stiff_cells import engine_locking
    found = slender_solids(mesh, prescribed_displacement=fixed)
    if not found or found[0].element_order != 1:                      # the solvers judge ten-node tetrahedra by their shape only
        report(doc, found, instead)
        with engine_locking(doc, where):
            yield
        return
    told = []
    try:
        with warnings.catch_warnings(record=True) as told:
            warnings.simplefilter("always")
            yield
    finally:
        texts = [str(w.message) for w in told if w.category.__name__ == "LockingWarning"]
        report(doc, found, instead, measured=list(dict.fromkeys(texts)))
        for w in told:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)


def report(doc, found, instead=None, note=None, measured=()) -> None:
    """Append the warning for the first of ``found``, galerkin's ``slender_solids``; nothing when it is empty. ``measured``: the
    texts of the solver's ``LockingWarning`` of the same solve, whose findings join the message."""
    from galerkin.slender_solid3d import MIN_ACROSS
    from physmat import units
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    if not found:
        return
    solid = found[0]
    comp = doc.component
    from_file = mesh_file.is_file(comp)
    length_unit = mesh_file.of(doc).about["length_unit"] if from_file else comp.length_unit
    unit = float(Fraction(units.length_to_pm(1, length_unit).picometres, 10 ** 12)) if from_file else 1e-12 * float(comp.pm_per_unit)

    def length(value):
        return f"{value / unit:.4g} {length_unit}"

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
                 "stiff in a thin plate held on its sides: deflections come out 8 to 18 % too small at 1.9 times the advised size "
                 "and 22 to 37 % at 2.7 times")
    if measured:                                                      # their advice is this message's own
        said += ". Judged by the solution too: " + "; ".join(text.split(" Use a QuadraticMesh3D")[0].rstrip(". ") for text in measured)
    if any(FINER_HELPS_LITTLE in text for text in measured):
        said += f". {instead[0].upper()}{instead[1:]}"
    else:
        size = "Write the file with elements" if from_file else "Use a mesh.element_size"
        said += f". {size} of at most {length(solid.advised_extent)}" + (f", or {instead}" if instead else "")
    said += ("" if measured else ". A body that does not bend is not affected") + (f". {note}" if note else "")
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(code)
    diagnostic = Diagnostic(code, mesh_file.WHERE if from_file else "mesh.element_size", said)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))
