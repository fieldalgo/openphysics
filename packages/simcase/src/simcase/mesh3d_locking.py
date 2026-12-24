# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` and ``W-P2-THIN-PLATE`` of the 3D structure kinds (internal): galerkin's ``slender_solids`` as a
diagnostic of the document, raised before the solve and acknowledged by the physics entry's ``accept``. ``warn_unresolved``
reads a solution on linear tetrahedra instead: it sees the load, and locking near a Poisson ratio of 0.5."""
from __future__ import annotations

import functools

import numpy as np

LINEAR, QUADRATIC = "W-P1-LOCKING", "W-P2-THIN-PLATE"
#: a solution on linear tetrahedra is reported from this share of ``unresolved_share`` on
LARGEST_SHARE = 0.04
#: from this Poisson ratio on linear tetrahedra lock and a finer mesh helps little; the smaller share is reported there
NEARLY_INCOMPRESSIBLE, SHARE_NEARLY_INCOMPRESSIBLE = 0.45, 0.02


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
                 "stiff in a thin plate held on its sides: deflections come out 8 to 18 % too small at 1.9 times the advised size "
                 "and 22 to 37 % at 2.7 times")
    said += f". Use a mesh.element_size of at most {length(solid.advised_extent)}" + (f", or {instead}" if instead else "")
    said += ". A body that does not bend is not affected" + (f". {note}" if note else "")
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(code)
    diagnostic = Diagnostic(code, "mesh.element_size", said)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))


def unresolved_share(nodes, tetrahedra, regions, stress, youngs_modulus, poisson_ratio) -> float:
    """The elastic energy of (smoothed stress - stress), over itself plus that of the stress, on linear tetrahedra.

    The stress (T, 3, 3) is constant in a tetrahedron; its volume-weighted nodal average within each region is linear. The
    two agree where the stress is uniform, whatever the Poisson ratio. Moduli are per tetrahedron. 0 without a stress."""
    corners = np.asarray(tetrahedra)[:, :4]
    x = np.asarray(nodes, dtype=float)[corners]
    volume = np.abs(np.linalg.det(x[:, 1:] - x[:, :1])) / 6.0
    s = np.asarray(stress, dtype=float)
    largest = float(np.max(np.abs(s), initial=0.0))
    if not 0.0 < largest < np.inf:
        return 0.0
    s = s / largest
    pressure = np.trace(s, axis1=1, axis2=2) / 3.0
    deviator = s - pressure[:, None, None] * np.eye(3)
    softest = float(np.min(youngs_modulus))
    e = np.asarray(youngs_modulus, dtype=float) / softest
    # twice the energy density is p^2 / K + dev:dev / (2 mu)
    parts = [(pressure, 3.0 * (1.0 - 2.0 * poisson_ratio) / e)]
    parts += [(deviator[:, i, j], (1.0 + poisson_ratio) / e) for i in range(3) for j in range(3)]
    stored = sum(float(np.sum(volume * c * q * q)) for q, c in parts)
    missed, count = 0.0, len(nodes)
    for region in np.unique(regions):
        mine = np.asarray(regions) == region
        at, v = corners[mine], volume[mine]
        weight = np.bincount(at.ravel(), np.repeat(v, 4), count)
        for q, c in parts:
            smooth = np.bincount(at.ravel(), np.repeat(v * q[mine], 4), count)[at] / weight[at]
            gap = smooth - q[mine][:, None]                 # at the corners: linear in between
            missed += float(np.sum(v * c[mine] / 20.0 * (np.sum(gap * gap, axis=1) + np.sum(gap, axis=1) ** 2)))
    return missed / (stored + missed) if stored + missed > 0 else 0.0


def warn_unresolved(doc, result, instead) -> None:
    """``W-P1-LOCKING`` of a static solution on linear tetrahedra whose stress jumps too much between them. Nothing where
    the mesh has been reported already. ``instead`` names what solves the same problem without the error."""
    from physmat.units import Diagnostic

    from . import thermal3d as t3
    from .diagnostics import acknowledge
    if any(d.code == LINEAR for d in doc.diagnostics):
        return
    materials, table, names = doc.si["materials"], t3._region_materials(doc, result.mesh), list(result.mesh.region_names)
    regions = np.asarray(result.mesh.regions)
    e, nu = (np.array([float(materials[table[n]][key]) for n in names])[regions] for key in ("youngs_modulus", "poisson_ratio"))
    stress = np.asarray(result.arrays()["stress"], dtype=float)
    steps = stress if stress.ndim == 4 else stress[None]
    worst = steps[int(np.argmax([np.max(np.abs(s), initial=0.0) for s in steps]))]        # the most loaded step
    share = unresolved_share(result.mesh.nodes, result.mesh.tets, regions, worst, e, nu)
    largest = float(np.max(nu))
    limit = SHARE_NEARLY_INCOMPRESSIBLE if largest >= NEARLY_INCOMPRESSIBLE else LARGEST_SHARE
    if not share >= limit:
        return
    said = (f"the stress jumps between the linear tetrahedra: the jumps hold {100 * share:.2g} % of the strain energy (more than "
            f"{100 * limit:g} %), so deflections come out too small, in the tested cases by more than 5 %, and the "
            "stress is wrong too")
    if largest >= NEARLY_INCOMPRESSIBLE:
        said += (f". With a poisson_ratio of {largest:g} linear tetrahedra lock, and a finer mesh helps little: {instead}, "
                 "with 3 elements or more across the thinnest part")
    else:
        said += f". Use a smaller mesh.element_size, or {instead}"
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(LINEAR)
    diagnostic = Diagnostic(LINEAR, "mesh.element_size", said)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))
