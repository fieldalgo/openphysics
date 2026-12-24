# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``preview_mesh2d(doc)``: the mesh a 2D document is solved on, before the solve.

For a caller that looks at a mesh, or refuses one for its size, before it runs the document (Studio's 2D physics page). One
function covers the types in ``TYPES``: a version 1 component of dimension ``2d`` or ``axisymmetric``, solved on its region
mesh. A homogenization document is solved on the full cell, mirrored from a quarter when the document says so, or meshed again with paired sides where the run does. A flow document is
solved on this mesh after its corner split.
"""
from __future__ import annotations

from .diagnostics import DocumentError

HOMOGENIZATION = ("mechanics.homogenization2d", "thermal.homogenization2d")
FLOW = ("flow.stokes2d", "flow.navier_stokes2d")
TYPES = (*FLOW, *HOMOGENIZATION, "mechanics.topology2d", "em.electrostatic_actuation2d", "em.electrostatics2d",
         "em.magnetostatics2d", "em.eddy_current2d", "em.eddy_current_axisymmetric", "em.induction_heating_axisymmetric",
         "em.transient_eddy2d")


def preview_mesh2d(doc):
    """``(mesh, {region: material})`` of a document (``Document`` or its tree) of a type in ``preview.TYPES``: the mesh its
    run solves on. The document is validated and not changed; another type is refused by name (``E-CONTRACT``)."""
    from . import em_axisymmetric as common
    from .schema import Document
    doc = doc.copy() if isinstance(doc, Document) else Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    kind = p["type"]
    if kind not in TYPES:
        raise DocumentError(f"{path}.type: preview_mesh2d meshes {', '.join(TYPES)}, not {kind}", path=f"{path}.type",
                            code="E-CONTRACT")
    if kind in FLOW:
        from .flow2d import flow2d_mesh
        return flow2d_mesh(doc)
    if kind in HOMOGENIZATION:
        from .homogenization import meshed_cell
        return meshed_cell(doc)[:2]
    mesh, region_materials, _seconds = common.mesh(doc)
    return mesh, region_materials
