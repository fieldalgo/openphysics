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
#: a bending or a weak section hidden in an evenly spread strain: reported when ``uneven_ratio`` is below the first number and the jumps hold more than
#: the second of the whole energy. Bars pulled between held ends, which are right, stay below the second one
LEAST_UNEVEN_RATIO, LEAST_JUMPS = 0.92, 0.005
#: the limit of the whole energy under loads or prescribed displacements, for every material: a plate with ribs at 0.945 was 54 % off, because a push in
#: its plane bends it and that bending holds little of the energy
LEAST_RATIO_LOADED = 0.96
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
    quadratic mesh, and give every warning again as it came. A second one at ``where`` (a kind that solves twice) is
    left out."""
    from . import _small_strain
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            yield
        finally:
            told = list(caught)
    for w in told:
        if w.category.__name__ == "LockingWarning":
            if any(d.code == CODE and d.path == where for d in doc.diagnostics):
                continue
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


def _held_nodes(mesh, inputs, dimensions):
    """Whether each node has every displacement component prescribed, None when no node has."""
    fixed = inputs.get("prescribed_displacement")
    if not fixed:
        return None
    held = np.zeros((len(mesh.nodes), dimensions), dtype=bool)
    held[tuple(np.array(list(fixed), dtype=np.int64).T)] = True
    held = held.all(axis=1)
    return held if held.any() else None


def _loaded(mesh, solved, cells, plane) -> bool:
    """Whether a force acts on the nodes of ``cells``: held nodes take it without any stress."""
    force = getattr(solved, "applied_force_per_depth" if plane else "applied_force", None)
    corners = np.asarray(mesh.triangles if plane else mesh.tets)[cells]
    return force is not None and bool(np.any(np.asarray(force)[corners]))


def note(doc, mesh, solved, inputs, where, instead, *, plane=None, scale=0.0, loaded=LEAST_RATIO_LOADED) -> None:
    """Append the diagnostic at ``where`` for the stiffest body of ``mesh``, unless the document has the code already. The
    stricter limit holds for every body when the solver took an elasticity tensor (an orthotropic material).

    solved: its result; inputs: the solver's arguments with youngs_modulus and poisson_ratio; instead: what solves it without the error,
    None when only a finer mesh does;
    scale: a stress of which ``FREE_EXPANSION`` counts as none; when given, ``LEAST_UNEVEN_RATIO`` and ``loaded`` do not apply;
    loaded: the limit of the whole ratio under loads. Cells whose every node ``inputs["prescribed_displacement"]`` holds in
    every direction are left out of the estimate; a body with more of its energy in them than the limit allows as an error is told."""
    from galerkin.stress_recovery import linear_cell_stiffness

    from . import _small_strain
    if any(d.code == CODE for d in doc.diagnostics):
        return
    tensor = inputs.get("elasticity_tensor")
    law = ({"elasticity_tensor": tensor} if tensor is not None else
           {"youngs_modulus": inputs["youngs_modulus"], "poisson_ratio": inputs["poisson_ratio"]})
    least = lambda b: LEAST_RATIO if b.largest_poisson_ratio < NEARLY_INCOMPRESSIBLE else LEAST_RATIO_THERE     # noqa: E731
    found = [b for b in linear_cell_stiffness(mesh, stress=solved.stress, plane=plane, displacement=solved.displacement,
                                              held_nodes=_held_nodes(mesh, inputs, 2 if plane else 3), **law)
             if b.stress > FREE_EXPANSION*scale or b.stress == 0 and _loaded(mesh, solved, b.cells, plane)]
    bodies = [b for b in found if b.deflection_ratio < least(b)]  # NaN, an orthotropic body, takes the stricter limit
    near = [b for b in found if b.deflection_ratio < loaded] if scale == 0 else []
    cells = "triangles" if plane else "tetrahedra"
    unseen = max((b.held_share for b in found if b.held_share > 1 - least(b)), default=0.0)
    idle = any(b.stress == 0 for b in found)
    where_held = "held by the supports or prescribed displacements"
    left_out = (f"the loads on a body act only on nodes {where_held}, and its linear {cells} show no stress" if idle else
                f"{'all' if unseen == 1 else f'{100*unseen:.0f} % of'} the elastic energy of a body is in linear {cells} with every "
                f"node {where_held}")
    left_out += (". A cell whose nodes are all held cannot follow the true deformation between them, and nothing in the solution shows "
                 "how wrong it is: reactions and stresses can come out far too large, deflections too small. Use a smaller element size "
                 f"there, at least 4 cells between the held faces; second-order {cells} alone do not cure it")
    remedy = (f"Use {'' if instead is None else instead + ', or '}a smaller element size, at least {8 if scale or loaded < LEAST_RATIO_LOADED else 10} cells through a wall that bends")
    hidden = [b for b in found if b.uneven_ratio < LEAST_UNEVEN_RATIO and 1 - b.deflection_ratio > LEAST_JUMPS] if scale == 0 else []
    if not bodies and (hidden or near):
        if hidden:
            short = 100*(1 - min(b.uneven_ratio for b in hidden))
            said = (f"the stress jumps between neighbouring linear {cells} hold {short:.0f} % of the energy of the uneven part of the strain, and an even "
                    "strain, which is right, hides them in the energy of the whole body. A bending, or the stretching of a weak section, can come out too "
                    "small by about that share; where the even strain moves the body most, the largest deflection can be much less wrong")
        else:
            said = (f"the stress jumps between neighbouring linear {cells} hold {100*(1 - near[0].deflection_ratio):.0f} % of the elastic energy of a body. "
                    "Its deflection along the loads comes out about that much too small, and a bending to another side, which holds little of the energy, "
                    "can be much more wrong")
        said += f". {remedy}"
        _small_strain.add(doc, CODE, where, said + (f". That leaves out what cannot be judged: {left_out}" if unseen or idle else ""))
        return
    if not bodies:
        if unseen or idle:
            _small_strain.add(doc, CODE, where, left_out)
        return
    worst = bodies[0]
    mild = worst.largest_poisson_ratio >= NEARLY_INCOMPRESSIBLE
    short = f"{'at least' if mild else 'about'} {100*(1 - worst.deflection_ratio):.0f} %"
    others = "" if len(bodies) == 1 else f" ({len(bodies)} separate bodies are; this is the worst)"
    wrong = (f"Deflections come out {short} too small, or the reactions to a prescribed displacement too large in the "
             "same proportion") if scale == 0 else (
             f"The elastic energy of the thermal stress is {short} off, and a bending can come out wrong in either direction")
    said = (f"the stress jumps between neighbouring linear {cells} are large{others}: they are too stiff for this load. {wrong}. "
            f"{remedy}")
    if mild:
        said += (f". The material is nearly incompressible (poisson_ratio {worst.largest_poisson_ratio:g}), where linear "
                 f"{cells} stay too stiff on much finer meshes")
    if tensor is not None and (stiff := _one_stiff_strain(tensor.values())) >= ONE_STIFF_STRAIN:
        said += (f". An orthotropic material here is {stiff:.2g} times stiffer against one strain than against any other, and linear "
                 f"{cells} stay too stiff for that on much finer meshes")
    if unseen or idle:
        said += f". That leaves out what cannot be judged: {left_out}"
    _small_strain.add(doc, CODE, where, said)
