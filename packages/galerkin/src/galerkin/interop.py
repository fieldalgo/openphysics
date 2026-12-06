# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Adapter for meshes produced elsewhere.

External meshers hand back the same five things, whatever built them:

    nodes           (N, 2) or (N, 3)
    triangles       (T, 3)      2D          | tetrahedra (T, 4)   3D
    regions         (T,)  index into        | region_names        the names
    boundary_edges  {name: (E, 2)}          | boundary_faces {name: (F, 3)}
    boundary_nodes  {name: (n,)}            | the same, when the mesher supplies it
                                            | interfaces {(a, b): (F, 3)}, optional
                                            | or interior_faces {"a|b": (F, 3)}

so one duck-typed adapter takes any of them. The 3D shape is the format of
docs/packages/galerkin/mesh3d_format.md (``gmshio.FemMesh3D``, ``meshine.TetMesh``):
the faces are kept on ``Mesh3D.tagged_faces`` and checked (every exterior face
tagged once, outward winding). gmshio's ``interior_faces`` (surface groups inside
the mesh) become ``Mesh3D.interfaces``, keyed by the regions on either side of the
faces (sorted by name) and wound from the first to the second, with the group's name
in ``Mesh3D.interface_names``; a group that lies
between no single pair of regions, or shares its pair with another group, is refused. Region ids must be valid: gmshio marks
tetrahedra outside every physical volume with -1, and those are refused here. Verified against
`meshine` (pure numpy/scipy, planar) and `gmshio` (drives the Gmsh executable
as a separate process, planar and volumetric); neither is imported here, and
neither is a dependency of the engine — the adapter only reads attributes.

    from meshine import shapes, generate
    from galerkin import from_mesher
    d, namer = shapes.rib_waveguide(slab_thickness=0.3)
    mesh = from_mesher(generate(d, namer))
    eps = mesh.by_region({"core": 3.44 ** 2, "box": 3.40 ** 2, "clad": 1.0})
"""

from __future__ import annotations

import numpy as np

from .mesh import Mesh
from .mesh3d import Mesh3D, MeshCheckError, split_interfaces

__all__ = ["from_mesher"]

_CELLS_2D = ("triangles", "cells", "elements")
_CELLS_3D = ("tetrahedra", "tets", "cells", "elements")


def _first(obj, names, width):
    for name in names:
        value = getattr(obj, name, None)
        if value is None and isinstance(obj, dict):
            value = obj.get(name)
        if value is not None:
            value = np.asarray(value)
            if value.ndim == 2 and value.shape[1] == width:
                return value.astype(int)
    return None


def _get(obj, name, default=None):
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


_SHOWN_TAGS = 5


def _non_exterior_tags(mesh):
    """Sorted names of the face tags holding at least one face that is not an exterior face."""
    exterior = {tuple(f) for f in np.sort(mesh.outward_boundary_faces(), axis=1).tolist()}
    return sorted(tag for tag, faces in mesh.tagged_faces.items()
                  if any(tuple(f) not in exterior for f in np.sort(faces, axis=1).tolist()))


def _check_naming_tags(mesh):
    """``mesh.check()``, with the tags of faces that are not exterior named in the refusal."""
    problems = mesh.validate()
    if not problems:
        return
    tags = _non_exterior_tags(mesh)
    if tags:
        shown = ", ".join(repr(t) for t in tags[:_SHOWN_TAGS])
        if len(tags) > _SHOWN_TAGS:
            shown += f" and {len(tags) - _SHOWN_TAGS} more"
        note = f"; they are in boundary_faces tag(s) {shown}"
        marker = "tagged faces are not exterior faces"
        for i, problem in enumerate(problems):
            if marker in problem:
                problems[i] = problem + note
                break
        else:
            problems.append(f"some tagged faces are not exterior faces{note}")
    raise MeshCheckError(problems)


def from_mesher(source) -> Mesh | Mesh3D:
    """Convert a foreign mesh object (or a dict of arrays) into a galerkin mesh.

    Dimensionality is decided by the cells, not by the node array, because a
    planar mesh is sometimes carried with a zero z column.
    """
    if isinstance(source, (Mesh, Mesh3D)):
        return source
    nodes = np.asarray(_get(source, "nodes"), dtype=float)
    if nodes is None or nodes.ndim != 2:
        raise TypeError("source has no (N, d) 'nodes' array")

    tets = _first(source, _CELLS_3D, 4)
    tris = None if tets is not None else _first(source, _CELLS_2D, 3)
    if tets is None and tris is None:
        raise TypeError("source has neither (T, 4) tetrahedra nor (T, 3) triangles")

    regions = _get(source, "regions")
    regions = None if regions is None else np.asarray(regions, dtype=int)
    names = _get(source, "region_names")
    names = None if names is None else [str(n) for n in names]
    if regions is not None:
        cells = tets if tets is not None else tris
        if len(regions) != len(cells):
            raise ValueError(
                f"regions has {len(regions)} entries for {len(cells)} cells")
        if names is not None and regions.max(initial=-1) >= len(names):
            raise ValueError("a region index points past the end of region_names")
        negative = int(np.count_nonzero(regions < 0))
        if negative:
            raise ValueError(
                f"{negative} of {len(cells)} cells carry region id -1: they lie outside every "
                "named region (gmshio gives -1 to tetrahedra outside every physical volume). "
                "Tag every volume in the mesher, or drop those cells, before from_mesher")

    # Prefer the mesher's own node sets when it supplies them; otherwise derive
    # them from the tagged facets, which is the same set for a watertight mesh.
    given_nodes = _get(source, "boundary_nodes")
    given_nodes = given_nodes if isinstance(given_nodes, dict) else None

    def _boundary(facets):
        derived = {k: np.unique(np.asarray(v, dtype=int)) for k, v in facets.items()}
        if given_nodes is None:
            return derived
        out = {}
        for k, v in given_nodes.items():
            v = np.unique(np.asarray(v, dtype=int))
            if k in derived and not np.array_equal(v, derived[k]):
                raise ValueError(
                    f"boundary_nodes['{k}'] disagrees with the tagged facets — "
                    "the source mesh is not watertight on that tag")
            out[k] = v
        return out or derived

    if tets is not None:
        if nodes.shape[1] != 3:
            raise ValueError("a tetrahedral mesh needs (N, 3) nodes")
        faces = _get(source, "boundary_faces") or {}
        faces = {str(k): np.asarray(v, dtype=int).reshape(-1, 3) for k, v in faces.items()}
        interfaces = _get(source, "interfaces") or {}
        mesh = Mesh3D(nodes, tets, _boundary(faces), regions=regions, region_names=names,
                      tagged_faces=faces or None, interfaces=interfaces)
        interior = _get(source, "interior_faces") or {}
        if interior:
            # gmshio's surface groups inside the mesh: interfaces keyed by region pair
            try:
                kept, derived, derived_names = split_interfaces(mesh, interior)
            except ValueError as exc:
                raise ValueError(f"from_mesher: interior_faces: {exc}") from None
            for name in kept:
                raise ValueError(f"from_mesher: interior_faces[{name!r}] holds faces that are not "
                                 f"shared by two tetrahedra, so it is not a surface inside the mesh")
            for key, value in derived.items():
                if key in mesh.interfaces:
                    raise ValueError(f"from_mesher: the interface {key!r} is given both in "
                                     f"interfaces and in interior_faces")
                mesh.interfaces[key] = value
                mesh.interface_names[key] = derived_names[key]
        if faces:
            _check_naming_tags(mesh)
        return mesh

    edges = _get(source, "boundary_edges") or {}
    boundary_edges = {k: np.asarray(v, dtype=int) for k, v in edges.items()}
    provenance = _get(source, "provenance_edges")
    selections = _get(source, "selection_edges")
    curves = _get(source, "boundary_curves")
    return Mesh(nodes[:, :2], tris, _boundary(boundary_edges), boundary_edges,
                regions=regions, region_names=names,
                provenance_edges=provenance if isinstance(provenance, dict) else None,
                selection_edges=selections if isinstance(selections, dict) else None,
                boundary_curves=curves if isinstance(curves, dict) and curves else None)
