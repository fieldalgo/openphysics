# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of a static solve on linear cells, from its own stress (``galerkin.stress_recovery``)."""
from __future__ import annotations

import re
import warnings
from contextlib import contextmanager

import numpy as np

CODE = "W-P1-LOCKING"
#: the estimated computed over true deflection below which a body is reported
LEAST_RATIO = 0.9
#: a stress below this part of E alpha dT belongs to a body that expands freely
FREE_EXPANSION = 1e-3
#: from this Poisson ratio on, the estimate is too mild: the limit is stricter and the message names the incompressibility
NEARLY_INCOMPRESSIBLE, LEAST_RATIO_THERE = 0.45, 0.95
#: the engine's advice in ``LockingWarning``; a document reaches that mesh by its element_order
_QUADRATIC = re.compile(r"Use a QuadraticMesh3D(?: \(solve_prestressed_modes_3d without a load takes one\))?")


def thermal_stress(inputs, temperature):
    """The stress E alpha dT (Pa) of a held body, the scale of ``FREE_EXPANSION``; 0 with an elasticity tensor, which ``note``
    does not judge."""
    if "elasticity_tensor" in inputs:
        return 0.0
    largest = lambda v: max(abs(float(x)) for x in (v.values() if isinstance(v, dict) else (v,)))     # noqa: E731
    change = np.abs(np.asarray(temperature, dtype=float) - float(inputs["stress_free_temperature"])).max()
    return largest(inputs["youngs_modulus"])*largest(inputs["linear_expansion_coefficient"])*float(change)


def too_stiff_bodies(mesh, stress, young, poisson, displacement, *, plane=None, scale=0.0) -> list:
    """The connected bodies of ``mesh`` below their limit, the stiffest first (``galerkin.LinearCellStiffness``).

    Below ``LEAST_RATIO``, or ``LEAST_RATIO_THERE`` from Poisson's ratio ``NEARLY_INCOMPRESSIBLE`` on. scale: a stress of
    which ``FREE_EXPANSION`` counts as none."""
    from galerkin.stress_recovery import linear_cell_stiffness

    return [b for b in linear_cell_stiffness(mesh, stress=stress, plane=plane, youngs_modulus=young, poisson_ratio=poisson,
                                             displacement=displacement)
            if b.deflection_ratio < (LEAST_RATIO if b.largest_poisson_ratio < NEARLY_INCOMPRESSIBLE else LEAST_RATIO_THERE)
            and b.stress > FREE_EXPANSION*scale]


@contextmanager
def engine_locking(doc, where):
    """Record the engine's ``LockingWarning`` raised inside as the diagnostic at ``where``, with the document's key for the engine's
    quadratic mesh, and give every warning again as it came."""
    from . import _small_strain
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            yield
        finally:
            told = list(caught)
    for w in told:
        if w.category.__name__ == "LockingWarning":
            _small_strain.add(doc, CODE, where, _QUADRATIC.sub("Set element_order to 2", str(w.message)))
        warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)


def note(doc, mesh, solved, inputs, where, instead, *, plane=None, scale=0.0) -> None:
    """Append the diagnostic at ``where`` for the stiffest body of ``mesh``, unless the document has the code already or the
    solver took an elasticity tensor (an orthotropic material): the estimate is of isotropic ones.

    solved: its result; inputs: the solver's arguments with youngs_modulus and poisson_ratio; instead: what solves it without the error,
    None when only a finer mesh does;
    scale: a stress of which ``FREE_EXPANSION`` counts as none."""
    from . import _small_strain
    if "elasticity_tensor" in inputs or any(d.code == CODE for d in doc.diagnostics):
        return
    bodies = too_stiff_bodies(mesh, solved.stress, inputs["youngs_modulus"], inputs["poisson_ratio"], solved.displacement,
                              plane=plane, scale=scale)
    if not bodies:
        return
    worst = bodies[0]
    cells = "triangles" if plane else "tetrahedra"
    mild = worst.largest_poisson_ratio >= NEARLY_INCOMPRESSIBLE
    short = f"{'at least' if mild else 'about'} {100*(1 - worst.deflection_ratio):.0f} %"
    others = "" if len(bodies) == 1 else f" ({len(bodies)} separate bodies are; this is the worst)"
    wrong = (f"Deflections come out {short} too small, or the reactions to a prescribed displacement too large in the "
             "same proportion") if scale == 0 else (
             f"The elastic energy of the thermal stress is {short} off, and a bending can come out wrong in either direction")
    said = (f"the stress jumps between neighbouring linear {cells} are large{others}: they are too stiff for this load. {wrong}. "
            f"Use {'' if instead is None else instead + ', or '}a smaller element size, at least 8 cells through a wall that bends")
    if mild:
        said += (f". The material is nearly incompressible (poisson_ratio {worst.largest_poisson_ratio:g}), where linear "
                 f"{cells} stay too stiff on much finer meshes")
    _small_strain.add(doc, CODE, where, said)
