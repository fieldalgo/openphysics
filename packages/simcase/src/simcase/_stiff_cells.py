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
#: an orthotropic material this many times stiffer against its stiffest strain than against the next one is named like that
ONE_STIFF_STRAIN = 30.0


def thermal_stress(inputs, temperature):
    """The stress E alpha dT (Pa) of a held body, the scale of ``FREE_EXPANSION``; with an elasticity tensor the largest
    component of C alpha dT."""
    if "elasticity_tensor" in inputs:
        change = np.abs(np.asarray(temperature, dtype=float) - float(inputs["stress_free_temperature"])).max()
        return held_stress(inputs, inputs["linear_expansion_coefficient"])*float(change)
    largest = lambda v: max(abs(float(x)) for x in (v.values() if isinstance(v, dict) else (v,)))     # noqa: E731
    change = np.abs(np.asarray(temperature, dtype=float) - float(inputs["stress_free_temperature"])).max()
    return largest(inputs["youngs_modulus"])*largest(inputs["linear_expansion_coefficient"])*float(change)


def too_stiff_bodies(mesh, stress, young, poisson, displacement, *, plane=None, scale=0.0, elasticity_tensor=None) -> list:
    """The connected bodies of ``mesh`` below their limit, the stiffest first (``galerkin.LinearCellStiffness``).

    Below ``LEAST_RATIO``, or ``LEAST_RATIO_THERE`` from Poisson's ratio ``NEARLY_INCOMPRESSIBLE`` on. scale: a stress of
    which ``FREE_EXPANSION`` counts as none. elasticity_tensor: ``young`` and ``poisson`` are then not read, and the stricter
    limit holds for every body."""
    from galerkin.stress_recovery import linear_cell_stiffness

    law = ({"youngs_modulus": young, "poisson_ratio": poisson} if elasticity_tensor is None else
           {"elasticity_tensor": elasticity_tensor})
    return [b for b in linear_cell_stiffness(mesh, stress=stress, plane=plane, displacement=displacement, **law)
            if b.deflection_ratio < (LEAST_RATIO if b.largest_poisson_ratio < NEARLY_INCOMPRESSIBLE else LEAST_RATIO_THERE)
            and b.stress > FREE_EXPANSION*scale]                 # NaN, an orthotropic body, takes the stricter limit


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


def held_stress(inputs, strain) -> float:
    """The largest stress component (Pa) that keeps the free ``strain`` ({region: six components or one}) from showing."""
    from galerkin.anisotropic_material import isotropic_elasticity_tensor
    largest = 0.0
    for region, value in strain.items():
        tensor = (inputs["elasticity_tensor"][region] if "elasticity_tensor" in inputs else isotropic_elasticity_tensor(
            youngs_modulus=inputs["youngs_modulus"][region], poisson_ratio=inputs["poisson_ratio"][region]))
        value = np.asarray(value, dtype=float)
        largest = max(largest, float(np.abs(tensor @ (value if value.ndim else value*np.array([1., 1, 1, 0, 0, 0]))).max()))
    return largest


def _one_stiff_strain(tensors) -> float:
    """How many times stiffer a material is against its stiffest strain than against the next one, the largest of ``tensors``."""
    scale = np.sqrt([1, 1, 1, 2, 2, 2])
    values = [np.linalg.eigvalsh(np.asarray(t)*np.outer(scale, scale)) for t in tensors]
    return max(float(v[-1]/v[-2]) for v in values)


def note(doc, mesh, solved, inputs, where, instead, *, plane=None, scale=0.0) -> None:
    """Append the diagnostic at ``where`` for the stiffest body of ``mesh``, unless the document has the code already. The
    stricter limit holds for every body when the solver took an elasticity tensor (an orthotropic material).

    solved: its result; inputs: the solver's arguments with youngs_modulus and poisson_ratio; instead: what solves it without the error,
    None when only a finer mesh does;
    scale: a stress of which ``FREE_EXPANSION`` counts as none."""
    from . import _small_strain
    if any(d.code == CODE for d in doc.diagnostics):
        return
    tensor = inputs.get("elasticity_tensor")
    bodies = too_stiff_bodies(mesh, solved.stress, inputs.get("youngs_modulus"), inputs.get("poisson_ratio"), solved.displacement,
                              plane=plane, scale=scale, elasticity_tensor=tensor)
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
    if tensor is not None and (stiff := _one_stiff_strain(tensor.values())) >= ONE_STIFF_STRAIN:
        said += (f". An orthotropic material here is {stiff:.2g} times stiffer against one strain than against any other, and linear "
                 f"{cells} stay too stiff for that on much finer meshes")
    _small_strain.add(doc, CODE, where, said)
