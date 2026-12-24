# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.cavity3d`` on a version 1 ``3d`` component meshed by ``mesh.element_size`` (the mesh route).

A cavity document whose geometry is one ``3d`` component, with ``mesh.element_size`` and no
``mesh.subdivision_count``, is meshed as ``thermal.steady3d`` meshes it (``thermal3d.build``: meshloom
for boxes, ``meshine.extrude`` for a lone stack of slab layers) and solved on that mesh:

- ``galerkin.solve_cavity`` when the cavity is empty (a ``physmat:vacuum`` background, no features)
  and every wall is a perfect conductor, with ``magnetic_walls`` as the faces left out of ``pec_faces``;
- ``galerkin.solve_material_cavity`` otherwise, with the materials by region and the conducting walls
  by face tag (every other outer face a perfect conductor).

The walls are named by the route's boundary names (``x0`` ... ``z1`` on meshloom, ``left`` ... ``z1``
on the extrude route, named selections and provenance names). A name that is not a face tag of the mesh
is passed under its own tag on a shallow copy, its triangles taken out of the tags they overlap
(``mechanics3d.with_face_tags``): the solvers tag each outer face once. Before any solve the free edges (every
edge not on a wall face; a magnetic wall's edges stay free) are bounded per solver by QE9's measurement:
``MAXIMUM_FREE_EDGES``. The result is ``cavity.CavityRunResult`` with the same field layouts; its
``mesh_route`` holds the route, the tags and the walls.
"""

from __future__ import annotations

import time

import numpy as np

from .diagnostics import DocumentError

#: free edges per solver, the largest count QE9 measured under 4 GB peak and 10 min (four cores, 15 GB),
#: rounded down: docs/packages/simcase/cavity3d.md ("3d component with mesh.element_size")
MAXIMUM_FREE_EDGES = {"real": 85_000, "complex": 45_000}
_WHICH = {"real": "an empty perfect-walled cavity", "complex": "a cavity with materials or lossy walls"}
_MAGNETIC = ("a magnetic wall is available only in an empty cavity with perfect walls; this model has "
             "materials or lossy walls")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def is_mesh_route_tree(tree) -> bool:
    """True for a document tree with one version 1 ``3d`` component and ``mesh.element_size``: the reader
    keeps its component (``PhysicsKind.geometry_3d``) and the kind meshes it."""
    if not isinstance(tree, dict):
        return False
    geometry, mesh = tree.get("geometry"), tree.get("mesh")
    comps = geometry.get("components") if isinstance(geometry, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1 or not isinstance(mesh, dict):
        return False
    comp = next(iter(comps.values()))
    return isinstance(comp, dict) and comp.get("dimension") == "3d" and "element_size" in mesh


def is_mesh_route(doc) -> bool:
    return is_mesh_route_tree(doc.data)


def _entry(doc):
    from .cavity import entry
    return entry(doc)


def _background(doc):
    comp = doc.component
    return comp.background.get("material") if isinstance(comp.background, dict) else None


def material_solver(doc) -> bool:
    """The box route's rule on this route: any feature, a background other than ``physmat:vacuum`` or a
    conducting wall takes the material solver."""
    _name, p, _path = _entry(doc)
    return bool(doc.component.features) or _background(doc) != "physmat:vacuum" or p["boundary"] != "pec"


def _conductivity(doc, plan, comp, p, path):
    """None (every wall PEC), or {boundary name or None for every face: S/m}, its names checked."""
    from .mechanics3d import _check_name
    boundary = p["boundary"]
    if boundary == "pec":
        return None
    where = f"{path}.boundary.electrical_conductivity"
    value = boundary.get("electrical_conductivity") if isinstance(boundary, dict) else None
    if value is None:
        _refuse(f"{path}.boundary: give \"pec\" or {{\"electrical_conductivity\": value or {{boundary: value}}}}",
                f"{path}.boundary", "E-KEY-MISSING")
    if isinstance(value, dict):
        if not value:
            _refuse(f"{where}: name at least one wall", where, "E-KEY-MISSING")
        for name, sigma in value.items():
            _check_name(plan, comp, name, f"{where}.{name}", "A wall")
            if not float(sigma) > 0:
                _refuse(f"{where}.{name}: a conducting wall needs electrical_conductivity > 0 (omit the wall for "
                        "PEC)", f"{where}.{name}", "E-DOMAIN")
        return {name: float(sigma) for name, sigma in value.items()}
    if not float(value) > 0:
        _refuse(f"{where}: conducting walls need electrical_conductivity > 0 (write boundary \"pec\" for PEC)",
                where, "E-DOMAIN")
    return {None: float(value)}


def validate(doc) -> None:
    from . import thermal3d as t3
    from .mechanics3d import _check_name
    from . import geometry_builders3d as builders
    name, p, path = _entry(doc)
    if p["mode_count"] < 1:
        _refuse(f"{path}.mode_count: a search returns at least one mode", f"{path}.mode_count", "E-DOMAIN")
    mesh_keys = doc.data.get("mesh") or {}
    if "subdivision_count" in mesh_keys:
        _refuse("mesh.subdivision_count: a cavity meshed by mesh.element_size takes no subdivision_count; give one "
                "of the two", "mesh.subdivision_count")
    for key in ("minimum_angle", "grading"):
        if key in mesh_keys:
            _refuse(f"mesh.{key}: a cavity meshed by mesh.element_size does not take {key}; use "
                    "mesh.controls to refine the mesh somewhere", f"mesh.{key}", "E-KEY-UNKNOWN")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    if builders.has_curved(comp):
        _refuse(f"{where}: a cavity meshed by mesh.element_size takes boxes and slab layers; cylinders and spheres "
                "are not taken yet", where)
    background = _background(doc)
    if background is None:
        _refuse("a cavity names its background: \"physmat:vacuum\" or a local material",
                f"{where}.background.material", "E-KEY-MISSING")
    materials = doc.si["materials"]
    used = [background]
    for i, feature in enumerate(comp.features):
        named = [lay.get("material") for lay in feature.data.get("layers", [])] if feature.type == "layers" \
            else [feature.material]
        if any(m is None for m in named):
            _refuse(f"{where}.features[{i}].material: a cavity meshed by mesh.element_size takes no void (material "
                    "null) yet", f"{where}.features[{i}].material")
        used += named
    for mname in dict.fromkeys(used):
        if mname != "physmat:vacuum" and mname not in materials:
            _refuse(f"{where}: material {mname!r} is not \"physmat:vacuum\" or a name of materials",
                    f"{where}.background.material", "E-MATERIAL-UNKNOWN")
    for mname, record in materials.items():
        for key in ("relative_permittivity", "relative_permeability"):
            value = complex(record.get(key, 1))
            if not value.real > 0:
                authored = ((doc.data.get("materials") or {}).get(mname) or {}).get(key)
                at = f"materials.{mname}.{key}" + (".re" if isinstance(authored, dict) else "")
                _refuse(f"{at}: the cavity solvers take a real part > 0 (got {value.real:g})", at, "E-DOMAIN")
    plan = t3._plan(doc, "em.cavity3d")
    sigma = _conductivity(doc, plan, comp, p, path)
    magnetic = p.get("magnetic_walls") or []
    for i, boundary in enumerate(magnetic):
        _check_name(plan, comp, boundary, f"{path}.magnetic_walls[{i}]", "A magnetic wall")
        if sigma and boundary in sigma:
            _refuse(f"{path}.magnetic_walls[{i}]: {boundary!r} is also a conducting wall; give each face one kind of "
                    "wall", f"{path}.magnetic_walls[{i}]")
    if magnetic and material_solver(doc):
        _refuse(f"{path}.magnetic_walls: {_MAGNETIC}", f"{path}.magnetic_walls")
    if doc.si["study"] != {"type": "single"}:
        _refuse("study: em.cavity3d supports only {\"type\": \"single\"} (no sweeps)", "study.type")
    if doc.si["results"].get("plots"):
        _refuse("results.plots: em.cavity3d plotting is not supported; set results.plots to false", "results.plots")


def _edges(tets):
    return np.unique(np.sort(np.asarray(tets)[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2),
                             axis=1), axis=0)


def free_edges(mesh, magnetic_tags=()) -> int:
    """Every edge of the mesh not on a wall face (a face of any tag but ``magnetic_tags``)."""
    walls = [np.asarray(f, dtype=int).reshape(-1, 3) for tag, f in mesh.tagged_faces.items() if tag not in magnetic_tags]
    faces = np.concatenate(walls) if walls else np.zeros((0, 3), dtype=int)
    held = np.unique(np.sort(faces[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2), axis=1), axis=0)
    return int(len(_edges(mesh.tets)) - len(held))


def check_size(mesh, which, magnetic_tags=()):
    free = free_edges(mesh, magnetic_tags)
    limit = MAXIMUM_FREE_EDGES[which]
    other = "complex" if which == "real" else "real"
    if free > limit:
        _refuse(f"mesh.element_size: {free:,} free edges; the limit is {limit:,} for {_WHICH[which]} "
                f"({MAXIMUM_FREE_EDGES[other]:,} for {_WHICH[other]}). Use a larger mesh.element_size.",
                "mesh.element_size", "E-MESH-COUNT")
    return free


def tagged_mesh(doc, mesh, built, names):
    """``(mesh, {name: tag})``: a name that is a face tag keeps it; any other name's triangles go under
    ``selection:<name>`` on a shallow copy, taken out of the tags they overlap. A face that two of the names hold
    stays with the first (a face tag before a selection), and a name left with no face has the tag of that one."""
    from . import thermal3d_natural
    from .mechanics3d import with_face_tags
    extra, tags, owner = {}, {}, {}
    for name in names:
        if name in mesh.tagged_faces:
            owner.update(dict.fromkeys(thermal3d_natural.face_keys(mesh.tagged_faces[name]), name))
    for name in names:
        if name in mesh.tagged_faces:
            tags[name] = name
            continue
        faces = thermal3d_natural.selection_faces(doc, mesh, built, name)
        if not len(faces):
            _refuse("selects no mesh face", f"physics.{_entry(doc)[0]}.boundary", "E-SELECTION-UNKNOWN")
        rows = [tuple(f) for f in np.sort(np.asarray(faces, dtype=int), axis=1).tolist()]
        own = np.array([f not in owner for f in rows])
        if not own.any():
            tags[name] = owner[rows[0]]
            continue
        tags[name] = f"selection:{name}"
        extra[tags[name]] = faces if own.all() else np.asarray(faces)[own]
        owner.update({f: tags[name] for f, mine in zip(rows, own) if mine})
    return with_face_tags(mesh, extra), tags


def _refuse_shared_walls(doc, mesh, built, conductivity, path):
    """Refuse two names of ``conductivity`` ({name: S/m}) that share a mesh face and give it different values."""
    from . import thermal3d_natural
    owner = {}
    for name, value in conductivity.items():
        where = f"{path}.boundary.electrical_conductivity.{name}"
        keys = thermal3d_natural.face_keys(thermal3d_natural.selection_faces(doc, mesh, built, name))
        other = next((owner[f] for f in keys if f in owner and conductivity[owner[f]] != value), None)
        if other is not None:
            _refuse(f"{where}: {name!r} shares mesh faces with {other!r}; give each face one conductivity", where)
        for f in keys:
            owner.setdefault(f, name)


def solver_call(doc, mesh, built):
    """``(which, the solver's name, its mesh, its keyword arguments, the magnetic walls' tags)`` of a
    validated mesh-route document on its mesh: the walls tagged and the materials by region. Nothing is
    solved."""
    from . import thermal3d as t3
    from .cavity import _materials
    _name, p, path = _entry(doc)
    magnetic = list(p.get("magnetic_walls") or [])
    sigma = None if p["boundary"] == "pec" else p["boundary"]["electrical_conductivity"]
    walls = sigma if isinstance(sigma, dict) else {}
    _refuse_shared_walls(doc, mesh, built, walls, path)
    named = magnetic + list(walls)
    mesh, tags = tagged_mesh(doc, mesh, built, named)
    common = {"mode_count": int(p["mode_count"]), "target_frequency": float(p["target_frequency"])}
    if not material_solver(doc):
        pec = None if not magnetic else sorted(t for t in mesh.tagged_faces if t not in {tags[m] for m in magnetic})
        return "real", "solve_cavity", mesh, {"pec_faces": pec, **common}, {tags[m] for m in magnetic}
    local = _materials(doc)
    table = t3._region_materials(doc, mesh)

    def value(material, i):
        return complex(1.0) if material == "physmat:vacuum" else local[material][i]
    eps = {r: value(m, 0) for r, m in table.items()}
    mu = {r: value(m, 1) for r, m in table.items()}
    if sigma is None:
        conductivity = None
    elif isinstance(sigma, dict):
        conductivity = {tags[n]: float(v) for n, v in sigma.items()}
    else:
        conductivity = {tag: float(sigma) for tag in mesh.tagged_faces}
    kwargs = {"relative_permittivity": eps, "relative_permeability": mu, "electrical_conductivity": conductivity,
              **common}
    return "complex", "solve_material_cavity", mesh, kwargs, set()


def run(doc, verbose=True):
    import galerkin
    from . import results_common, thermal3d as t3
    from .cavity import CavityRunResult, warn_wavelength
    from .geometry_document import GeometryError
    doc.validate()
    start = time.perf_counter()
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    t3.add_mesh_warnings(doc, mesh, route, built)
    which, solver, solve_mesh, kwargs, magnetic_tags = solver_call(doc, mesh, built)
    free = check_size(solve_mesh, which, magnetic_tags)
    name, _p, _path = _entry(doc)
    try:
        cavity = getattr(galerkin, solver)(solve_mesh, **kwargs)
    except ValueError as exc:
        raise DocumentError(f"physics.{name}: the cavity solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    timings = {"mesh_and_solve": time.perf_counter() - start}
    walls = _walls(doc, solve_mesh, kwargs, magnetic_tags)
    warn_wavelength(doc, cavity, float(doc.si["mesh"]["element_size"]))
    result = CavityRunResult(doc, cavity, timings, [], np.asarray(solve_mesh.nodes, dtype=float),
                             mesh_route={"route": route, "tags": sorted(solve_mesh.tagged_faces), "walls": walls,
                                         "free_edges": free})
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _walls(doc, mesh, kwargs, magnetic_tags):
    """{tag: "pec" | "pmc" | S/m} over the mesh's tags."""
    sigma = kwargs.get("electrical_conductivity") or {}
    return {tag: "pmc" if tag in magnetic_tags else (float(sigma[tag]) if sigma.get(tag) is not None else "pec")
            for tag in sorted(mesh.tagged_faces)}


def summary_text(doc) -> str:
    from .cavity import _shown
    from . import thermal3d as t3
    doc.validate()
    name, p, path = _entry(doc)
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom"
    if p["boundary"] == "pec":
        walls = "all faces PEC"
    else:
        walls = f"conducting walls {_shown(doc, f'{path}.boundary.electrical_conductivity')}"
    magnetic = p.get("magnetic_walls") or []
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: em.cavity3d on a 3d component, background {_background(doc)}, {walls}"
            + (f", magnetic walls {list(magnetic)}" if magnetic else "") + "\n"
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_shown(doc, 'mesh.element_size')}\n"
            f"  search: near_target {_shown(doc, f'{path}.target_frequency')}, {p['mode_count']} mode(s)")
