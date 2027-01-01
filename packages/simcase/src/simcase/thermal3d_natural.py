# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The natural boundary conditions of the 3D heat kinds (``inward_heat_flux``, ``convection``), in one place.

- ``selection_faces``: the exterior faces a boundary name selects, by ``thermal.steady3d``'s selector
  rules, on the route the mesh was made by (extrude tags; builder tags, part names and a feature id's
  parts; meshloom's boundary resolution).
- ``face_keys``: a face set as sorted node triples, so faces compare whatever their node order.
- ``tagged``: the mesh with each claimed name as a face tag of exactly its faces.
- ``check``: the checks, in this order for each name in document order: a name that selects no mesh
  face, a name on faces a fixed temperature holds, two names sharing a face. One name in both maps acts
  on its faces twice, as a tag does.
- ``natural``: ``check``, then the re-tag (``tagged``).
"""

from __future__ import annotations

import numpy as np

from .diagnostics import DocumentError

__all__ = ["NATURAL", "selection_faces", "face_keys", "tagged", "check", "natural", "refuse_held", "refuse_shared"]

#: the natural-condition maps and the words a refusal uses for each
NATURAL = {"inward_heat_flux": "Heat flux", "convection": "Convection"}


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def refuse_held(key, held, label, where):
    """Refuse a natural condition (``label``: a value of ``NATURAL``) on faces that ``held`` fixes the temperature of."""
    _refuse(f"{where}: {key} names faces that {held} holds at a fixed temperature; a {label.lower()} "
            "cannot act on a fully prescribed-temperature face", where)


def refuse_shared(other, key, where):
    """Refuse two names of natural conditions on one face."""
    _refuse(f"{other} and {key} share faces; give each outer face one heat flux or convection key.", where)


def selection_faces(doc, mesh, built, key, where=None) -> np.ndarray:
    """The (F, 3) exterior faces a boundary name selects, on the route the mesh was made by: ``built``
    is None on the extrude route, a ``Mesh3DResult`` otherwise (builder route when it has no complex).
    ``where`` labels a meshloom-route name that resolves to nothing (default: the name itself)."""
    named = getattr(built, "named_faces", None)
    if named is not None:                                   # the solid part of a mesh (mechanics3d.SolidPart)
        return named[key]
    if built is None:                                        # extrude route: its tags
        return np.asarray(mesh.tagged_faces.get(key, np.zeros((0, 3))), dtype=int).reshape(-1, 3)
    if built.complex is None or getattr(built.complex, "curved", False):  # builder or general curved route:
        # tags and part names
        if key in mesh.tagged_faces:
            return np.asarray(mesh.tagged_faces[key], dtype=int).reshape(-1, 3)
        if key in built.provenance_faces:
            return np.asarray(built.provenance_faces[key], dtype=int).reshape(-1, 3)
        faces = [np.asarray(v).reshape(-1, 3) for part, v in built.provenance_faces.items()
                 if part.split(".", 1)[0] == key]
        return np.concatenate(faces).astype(int) if faces else np.zeros((0, 3), dtype=int)
    from .geometry_engine3d import _resolve_boundary
    chosen = _resolve_boundary(built.complex, doc.component, key, key if where is None else where, ())
    faces = [np.asarray(built.facet_faces[fi]).reshape(-1, 3) for fi, fidx in enumerate(built.face_of_facet)
             if fidx in chosen]
    return np.concatenate(faces).astype(int) if faces else np.zeros((0, 3), dtype=int)


def face_keys(faces) -> set:
    """The faces as a set of sorted node triples."""
    return {tuple(f) for f in np.sort(faces, axis=1).tolist()}


def tagged(mesh, claims):
    """``mesh`` itself when every claimed name is a tag of exactly its faces; otherwise a copy (the same
    nodes, tetrahedra and regions) whose exterior faces are retagged so that each claimed name is a tag:
    a claimed face moves from its tag to the name, every other face keeps its tag."""
    from galerkin.mesh3d import Mesh3D
    if all(k in mesh.tagged_faces and face_keys(f) == face_keys(mesh.tagged_faces[k]) for k, f in claims.items()):
        return mesh
    owner = {}
    for key, faces in claims.items():
        for f in face_keys(faces):
            owner[f] = key
    out = {t: [] for t in mesh.tagged_faces}
    out.update({k: [] for k in claims})
    for tag, faces in mesh.tagged_faces.items():
        faces = np.asarray(faces, dtype=int).reshape(-1, 3)
        for row, f in zip(faces.tolist(), np.sort(faces, axis=1).tolist()):
            out[owner.get(tuple(f), tag)].append(row)
    return Mesh3D(np.array(mesh.nodes, dtype=float), np.array(mesh.tets, dtype=int), regions=mesh.regions,
                  region_names=mesh.region_names,
                  tagged_faces={t: np.asarray(v, dtype=int).reshape(-1, 3) for t, v in out.items()},
                  interior_faces=mesh.interior_faces)


def check(doc, mesh, built, fixed="prescribed_temperature", groups=NATURAL) -> dict:
    """``{(group, name): faces}`` of the natural-condition names of the document's sole physics, in
    document order, the faces those of ``mesh``, after the checks:

    1. a name that selects no mesh face: ``E-SELECTION-UNKNOWN`` at ``physics.<n>.<group>.<name>``;
    2. a name on faces, all or some, that a ``fixed`` name holds: ``E-CONTRACT`` at that path, naming the
       first such fixed name in document order;
    3. two names sharing a face: ``E-CONTRACT`` at the second name's path, naming the first name read before
       it (heat-flux names in document order, then convection names) that shares one of its faces."""
    name, p = next(iter(doc.si["physics"].items()))
    held_by = {}
    for key in p.get(fixed) or {}:
        for f in face_keys(selection_faces(doc, mesh, built, key, f"{fixed}.{key}")):
            held_by.setdefault(f, key)
    claims, owner = {}, {}
    for group, label in groups.items():
        for key in p.get(group) or {}:
            where = f"physics.{name}.{group}.{key}"
            faces = selection_faces(doc, mesh, built, key)
            if not len(faces):
                _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
            keys = face_keys(faces)
            holders = {held_by[f] for f in keys if f in held_by}
            held = next((k for k in p.get(fixed) or {} if k in holders), None)     # the first in document order
            if held is not None:
                refuse_held(key, held, label, where)
            sharers = {owner[f] for f in keys if f in owner} - {key}
            other = next((k for _g, k in claims if k in sharers), None)        # the first name read before
            if other is not None:
                refuse_shared(other, key, where)
            for f in keys:
                owner.setdefault(f, key)
            claims[(group, key)] = faces
    return claims


def natural(doc, mesh, built, fixed="prescribed_temperature", groups=NATURAL):
    """``(solver mesh, {(group, name): faces})``: ``check``, then the solver mesh, which carries each name
    as a face tag of exactly its faces (``tagged``); the faces returned are the solver mesh's."""
    claims = check(doc, mesh, built, fixed, groups)
    solver_mesh = tagged(mesh, {key: faces for (_group, key), faces in claims.items()})
    return solver_mesh, {k: np.asarray(solver_mesh.tagged_faces[k[1]], dtype=int).reshape(-1, 3) for k in claims}
