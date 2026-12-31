# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.cyclic_modes3d``: the natural frequencies of a wheel from one of its equal sectors (format 0.3).

The sector is a ``3d`` component whose layers take a ``2d`` footprint (``cyclic_sector`` finds and meshes its two cut faces). The run solves
every harmonic index with ``galerkin.cyclic_symmetry3d.solve_cyclic_modes_3d``, at rest or at a list of speeds, under loads and a temperature
rise that repeat in every sector. The Coriolis force is not in the frequencies; the result says how much it would change them.
See docs/packages/simcase/mechanics_cyclic3d.md.
"""

from __future__ import annotations

import math
import time
import warnings
from types import SimpleNamespace

import numpy as np

from . import cyclic_sector, mesh_file, prestress_notes
from . import mechanics3d as m3
from . import mechanics_dynamics3d as md
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME, MODES = "cyclic_wheel3d", "mechanics.cyclic_modes3d"
RESULT_FORMAT = "mechanics.cyclic_modes3d-result-v1"
LAYOUTS = ("cyclic-modes3d-p1-node-regions-v1", "cyclic-modes3d-p2-node-regions-v1")
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio", "mass_density")
EXPANSION = "linear_expansion_coefficient"
SECTOR_TAGS = ("z0", "z1", "void")
MAXIMUM_SECTORS = 2000
CORIOLIS, NEAR_BUCKLING, SPEED_REFUSED = "W-CORIOLIS-LEFT-OUT", "W-NEAR-BUCKLING", "W-SPEED-REFUSED"
#: the mode must hold this share of its motion in one number of nodal diameters, or it is given none
SHARE = 0.8
#: a frequency row of the summary per speed, harmonic index and mode
MAXIMUM_ROWS = 100_000
#: the most nodes of a sector: 12,467 took 4.4 GB, and 15,000 are expected to take about 6
MAXIMUM_NODES = 15_000
#: seconds for each factorization and squared number of nodes, measured on sectors of 4,600 to 12,500 nodes with one thread, and the most of
#: them. Each speed takes one factorization for every index of the wheel, to see that it has not buckled, and about 2.5 more for an index asked for
SECONDS, MAXIMUM_SECONDS = 1.2e-7, 3600.0

LOADS_TURN = "the loads and the supports repeat in every sector and turn with it: a vector of the document holds for the sector that is drawn"
NO_CORIOLIS = ("the frequencies are those in the frame that turns with the wheel, without the Coriolis force; coriolis_shift is the change that it makes to "
               "first order in the speed. with_rotation is the wave whose nodal diameters run around the wheel in the sense of the rotation. A mode without one "
               "number of nodal diameters has phase_with_rotation instead: the wave in which each sector follows the one behind it, 360 n / N degrees later")
INDEX_NOTE = ("a harmonic index is not a number of nodal diameters: index n holds n, N - n, N + n and so on; nodal_diameters is the number that "
              "dominates the shape")
SPEED_NOTE = "each speed is sorted on its own, so the same place at two speeds need not be the same mode"

#: saved array -> (registry quantity or None, location, components)
FIELDS = {
    "angular_velocity": ("angular_velocity", "speeds", None),
    "harmonic_index": ("harmonic_index", "harmonic_indices", None),
    "multiplicity": (None, "harmonic_indices", None),
    "frequency": ("frequency", "speeds_indices_modes", None),
    "coriolis_shift": ("coriolis_shift", "speeds_indices_modes", ["phase_with_rotation", "phase_against_rotation"]),
    "relative_coriolis_size": ("relative_coriolis_size", "speeds_indices_modes", None),
    "nodal_diameters": (None, "speeds_indices_modes", None),
    "nodal_diameter_share": (None, "speeds_indices_modes", None),
}
SHAPE_FIELDS = {
    "mass_normalized_displacement": ("mass_normalized_displacement", "indices_modes_nodes", list(md.AXES)),
    "relative_residual": ("relative_residual", "indices_modes", None),
    "displacement": ("displacement", "nodes", list(md.AXES)),
}


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _slots():
    p = "physics.*{" + MODES + "}"

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    supports = {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [MODES], "required": True},
           q("sector_count", "sector_count", ("BC",), required=True),
           q("rotation_axis", "rotation_axis", ("SL",), required=True),
           q("position", "position", ("SL", "TA"), required=True),
           obj("supports", default={}, default_reason="absent: the wheel is free"), supports,
           obj("prestress_supports"), {**supports, "pattern": f"{p}.prestress_supports.*"},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None, default_reason="absent: no body force (no value is assumed)"),
           q("angular_velocity", "angular_velocity", ("QS", "AV", "TA"), default=None, default_reason="absent: the wheel is at rest"),
           q("temperature_rise", "temperature_rise", default=None, default_reason="absent: the wheel has the temperature at which it is free of stress"),
           q("mode_count", "mode_count", ("BC",), required=True),
           {"pattern": f"{p}.harmonic_indices", "kind": "structural", "forms": ["LIST"], "default": None,
            "default_reason": "absent: every index from 0 to half the number of sectors"},
           q("harmonic_indices[]", "harmonic_index", ("BC",)),
           q("mode_shape_speed", "angular_velocity", default=None, default_reason="absent: with one speed its shapes are saved, with a list none"),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS), "required": True},
           refused("cut_faces", "the two cut faces are found from the geometry: the solid must fill 360/sector_count degrees about the axis"),
           refused("rotation", f"{MODES} takes rotation_axis, position and angular_velocity on the entry"),
           refused("prescribed_displacement", f"{MODES} takes supports and prestress_supports: {{boundary: \"fixed\" | \"roller\"}}; a support holds its "
                   "components at zero"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("gravitational_acceleration", "gravity across the axis does not repeat in every sector, so it needs the whole wheel; along the axis give "
                   "the weight as body_force_density"),
           refused("critical_speed_count", "critical speeds need the Coriolis force; mechanics.rotating_modes3d finds them on the whole wheel"),
           refused("plane", f"{MODES} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{MODES} takes it from materials.<m>") for key in (*MATERIAL_KEYS, EXPANSION)]
    out += [refused(key, f"{MODES} takes one uniform temperature_rise above the temperature at which the wheel is free of stress; heat conduction in the "
                    "sector is not taken yet") for key in ("stress_free_temperature", *m3.BUCKLING_HEAT_KEYS, "outward_heat_flux")]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none", "reads": {MODES: [*MATERIAL_KEYS, EXPANSION]}})
    out += [{"pattern": "name", "kind": "override", "default": "untitled", "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"}, "default_reason": "structural default: one solve"}]
    return tuple(out)


def refuse_03(tree, kind=MODES):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    words = (f"{kind} takes a version 1 geometry block with two components: the sector's footprint, of dimension 2d, and a 3d component of one layers "
             "feature that names it in every layer")
    if not isinstance(comps, dict) or len(comps) != 2:
        return ("geometry", words)
    kinds = sorted(str(c.get("dimension")) for c in comps.values() if isinstance(c, dict))
    return None if kinds == ["2d", "3d"] else ("geometry.components", words)


# ----------------------------------------------------------------------------- validation

def speeds_of(p) -> list:
    """The angular velocities in rad/s, in document order; [0.0] without any."""
    return [0.0] if p.get("angular_velocity") is None else md.rotation_speeds(p)


def indices_of(p) -> list:
    """The harmonic indices to solve, in document order."""
    given = p.get("harmonic_indices")
    return list(range(int(p["sector_count"]) // 2 + 1)) if given is None else [int(n) for n in given]


def shape_speed(p):
    """The speed whose shapes are saved, or None."""
    speeds = speeds_of(p)
    if p.get("mode_shape_speed") is not None:
        return float(p["mode_shape_speed"])
    return speeds[0] if len(speeds) == 1 else None


def _stack(doc):
    from .geometry_document import GeometryError, layer_stack
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    if len(comp.features) != 1 or comp.features[0].type != "layers" or any("footprint" not in lay for lay in comp.features[0].data["layers"]):
        _refuse(f"{where}.features: the sector is one layers feature, and each of its layers has a footprint", f"{where}.features")
    if comp.background.get("material") is not None:
        _refuse(f"{where}.background.material: the space around a sector is empty; give null", f"{where}.background.material")
    for key in ("selections", "boundary_tags"):
        if getattr(comp, key):
            _refuse(f"{where}.{key}: name the sides of the sector by boundary_tags of the footprint; the levels are z0, z1 and void", f"{where}.{key}")
    try:
        return layer_stack(doc.geometry_model, comp.name)
    except GeometryError as exc:
        _refuse(str(exc), exc.path or where, exc.code)


def side_names(doc, stack) -> set:
    """The names that a support or a load can take."""
    tags = {str(row["tag"]) for row in doc.geometry_model.components[stack.footprint].boundary_tags}
    return {*SECTOR_TAGS, "outer", *tags}


def _check_names(doc, p, path, stack, loads):
    names = side_names(doc, stack)
    for key in loads:
        for boundary in p.get(key) or {}:
            where = f"{path}.{key}.{boundary}"
            if boundary in cyclic_sector.CUT:
                _refuse(f"{where}: the next sector joins there, so a cut face takes no support and no load", where)
            if boundary not in names:
                _refuse(f"{where}: no such face; expected one of {sorted(names)}. The footprint's boundary_tags give its sides names", where,
                        "E-SELECTION-UNKNOWN")


def check_sector(doc, kind, keys, loads):
    """The checks that the cyclic types share, but for the geometry of the cut: ``(name, entry, path, check of the cut)``."""
    if doc.si is None:
        _refuse(f"{kind} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    from_file = mesh_file.is_file(doc.component)
    if "element_size" not in (doc.si.get("mesh") or {}) and not from_file:
        _refuse(f'mesh.element_size: required by {kind} (for example "5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in (doc.data.get("mesh") or {}):
        if key not in ("element_size", "element_count_limit"):
            _refuse(f"mesh.{key}: {kind} takes element_size only", f"mesh.{key}", "E-KEY-UNKNOWN")
    count, where = int(p["sector_count"]), f"{path}.sector_count"
    if not 2 <= count <= MAXIMUM_SECTORS:
        _refuse(f"{where}: give 2 to {MAXIMUM_SECTORS} sectors; a whole body has no cut faces", where, "E-DOMAIN")
    axis = m3._vector3(p["rotation_axis"], f"{path}.rotation_axis", "rotation_axis")
    sense = None if from_file else cyclic_sector.sense_of(axis, f"{path}.rotation_axis")
    if not any(axis):
        _refuse(f"{path}.rotation_axis: the direction is zero", f"{path}.rotation_axis", "E-DOMAIN")
    position = m3._vector3(p["position"], f"{path}.position", "position (a point on the axis)")
    if from_file:
        table = mesh_file.of(doc).materials
        m3.check_materials(doc, SimpleNamespace(regions=table), tuple(keys), kind)
        _check_file_names(doc, p, path, loads)
        _check_rest(doc, kind)
        return name, p, path, lambda: _cut_of_file(doc)
    stack = _stack(doc)
    used = {n for row in stack.table.values() for n in row if n is not None}
    m3.check_materials(doc, SimpleNamespace(regions={r: m for r, m in stack.materials.items() if r in used}), tuple(keys), kind)
    _check_names(doc, p, path, stack, loads)
    _check_rest(doc, kind)
    return name, p, path, lambda: cyclic_sector.sector_footprint(doc.geometry_model, doc.component, position, count, sense, path)


def _check_rest(doc, kind):
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study.type: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


def _check_file_names(doc, p, path, loads):
    faces, cut = set(mesh_file.of(doc).mesh.tagged_faces), _cut_of_file(doc)
    for key in loads:
        for boundary in p.get(key) or {}:
            where = f"{path}.{key}.{boundary}"
            if boundary in cut:
                _refuse(f"{where}: the next sector joins there, so a cut face takes no support and no load", where)
            if boundary not in faces:
                _refuse(f"{where}: the mesh file has no face of that name; its faces are {sorted(faces)}", where, "E-SELECTION-UNKNOWN")


def _cut_of_file(doc) -> list:
    """The names of the two cut faces in the file."""
    cut, where = doc.si["geometry"]["mesh_file"]["cut_faces"], f"{mesh_file.WHERE}.cut_faces"
    faces = mesh_file.of(doc).mesh.tagged_faces
    if len(cut) != 2 or cut[0] == cut[1]:
        _refuse(f"{where}: give two different names, [low, high]", where)
    for name in cut:
        if name not in faces:
            _refuse(f"{where}: the mesh file has no face {name!r}; its faces are {sorted(faces)}", where, "E-SELECTION-UNKNOWN")
    taken = [name for name in cyclic_sector.CUT if name in faces and name not in cut]
    if taken:
        _refuse(f"{where}: the file has another face named {taken[0]!r}, a name of the sector's own cut; rename it", where)
    return cut


def validate_cyclic(doc) -> None:
    given = next(iter(((doc.si or {}).get("physics") or {}).values()), {})
    name, p, path, check_cut = check_sector(doc, MODES, MATERIAL_KEYS + ((EXPANSION,) if given.get("temperature_rise") is not None else ()),
                                             ("supports", "prestress_supports", "traction", "gauge_pressure"))
    count = int(p["sector_count"])
    m3._validate_loads(p, path)
    if "prestress_supports" in p and not p["prestress_supports"]:
        where = f"{path}.prestress_supports"
        _refuse(f"{where}: name the supports of the static solve, or leave the key out to use supports", where, "E-KEY-MISSING")
    if "prestress_supports" in p and not _loaded(p):
        where = f"{path}.prestress_supports"
        _refuse(f"{where}: there is no static load; give an angular_velocity, a temperature_rise or a load", where)
    _check_speeds(p, path)
    where, given = f"{path}.harmonic_indices", indices_of(p)
    if not given or len(set(given)) != len(given) or not all(0 <= n <= count // 2 for n in given):
        _refuse(f"{where}: give different indices from 0 to {count // 2} for {count} sectors; the index N - n has the frequencies of n", where, "E-DOMAIN")
    if not 1 <= int(p["mode_count"]) <= m3.MAXIMUM_MODES:
        _refuse(f"{path}.mode_count: give 1 to {m3.MAXIMUM_MODES} modes for each harmonic index", f"{path}.mode_count", "E-DOMAIN")
    rows = len(speeds_of(p)) * len(given) * int(p["mode_count"])
    if rows > MAXIMUM_ROWS:
        _refuse(f"{path}: {len(speeds_of(p))} speeds x {len(given)} harmonic indices x {int(p['mode_count'])} modes are {rows:,} frequencies, more than "
                f"{MAXIMUM_ROWS:,}; ask for fewer of one of them", path, "E-DOMAIN")
    check_cut()
    if _loaded(p):
        released = md.released_supports({"supports": p.get("supports") or {}, "prestress_supports": p.get("prestress_supports")})
        prestress_notes.warn_released(doc, name, "prestress_supports", "supports", released)


def _loaded(p) -> bool:
    return any(speeds_of(p)) or p.get("temperature_rise") is not None or m3._mechanical_load(p)


def _check_speeds(p, path):
    speeds, where = speeds_of(p), f"{path}.angular_velocity"
    if not 1 <= len(speeds) <= md.MAXIMUM_SPEEDS:
        _refuse(f"{where}: give 1 to {md.MAXIMUM_SPEEDS} speeds (found {len(speeds)})", where, "E-DOMAIN")
    if any(not (v >= 0 and math.isfinite(v)) for v in speeds):
        _refuse(f"{where}: every speed is finite and at least 0; to turn the other way, reverse rotation_axis", where, "E-DOMAIN")
    if len(set(speeds)) != len(speeds):
        _refuse(f"{where}: each speed once (a value is repeated)", where, "E-DOMAIN")
    where, shown = f"{path}.mode_shape_speed", p.get("mode_shape_speed")
    if shown is not None and float(shown) not in speeds:
        _refuse(f"{where}: {float(shown):.9g} rad/s is not one of the angular_velocity values; give one of them", where, "E-DOMAIN")


# ----------------------------------------------------------------------------- running

def build_cyclic_sector(doc):
    """The ``galerkin.Mesh3D`` (m) of the sector that a ``mechanics.cyclic_modes3d`` or ``mechanics.cyclic_elasticity3d`` document describes, with the exterior face tags ``cut_low`` and
    ``cut_high``: the rotation by 360/N degrees about rotation_axis takes the first to the second, node for node."""
    return build(accepted(doc, (MODES, "mechanics.cyclic_elasticity3d")))


def accepted(document, kinds):
    import copy
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    if doc.sole_physics()[1].get("type") not in kinds:
        raise DocumentError(f"a {' or '.join(kinds)} document is needed", path="physics", code="E-CONTRACT")
    return doc


def build(doc):
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    if mesh_file.is_file(doc.component):
        import copy
        source, names = mesh_file.of(doc).mesh, dict(zip(_cut_of_file(doc), cyclic_sector.CUT))
        mesh = copy.copy(source)
        mesh.tagged_faces = {names.get(tag, tag): faces for tag, faces in source.tagged_faces.items()}
        mesh.boundary = {names.get(tag, tag): nodes for tag, nodes in source.boundary.items()}
        return mesh
    limit = 10 * MAXIMUM_NODES                                  # far more than a mesh with so few nodes can have; more would be refused once it is built
    return cyclic_sector.sector_mesh(doc.geometry_model, doc.component, float(doc.si["mesh"]["element_size"]), [float(v) for v in p["position"]],
                                     int(p["sector_count"]), cyclic_sector.sense_of(p["rotation_axis"], path), path, limit)[0]


def given_mesh(document, mesh, kind):
    """A copy of the document that owns its diagnostics, checked against the mesh it is to be solved on."""
    doc = accepted(document, (kind,)).copy()
    doc.validate()
    for tag in cyclic_sector.CUT:
        if tag not in mesh.tagged_faces:
            _refuse(f"the mesh has no faces {tag!r}; give the mesh of build_cyclic_sector", "geometry")
    if mesh_file.is_file(doc.component):
        own = mesh_file.of(doc).mesh
        if not (np.array_equal(own.nodes, mesh.nodes) and np.array_equal(own.tets, mesh.tets)):
            _refuse(f"{mesh_file.WHERE}: a document with a mesh file is solved on that mesh (build_cyclic_sector, or simcase.run)", mesh_file.WHERE)
    else:
        from . import mesh_fit3d
        name, p = next(iter(doc.si["physics"].items()))
        stack, rc, cut = cyclic_sector.sector_footprint(doc.geometry_model, doc.component, [float(v) for v in p["position"]], int(p["sector_count"]),
                                                        cyclic_sector.sense_of(p["rotation_axis"], f"physics.{name}"), f"physics.{name}")
        mesh_fit3d.sector(mesh, stack, rc, cut, f"geometry.components.{doc.component.name}",
                          "Solve on the mesh build_cyclic_sector makes for this document, or on one of the same sector with another element size")
    return doc


def solve_cyclic_modes3d(document, mesh, verbose=True):
    """Solve a ``mechanics.cyclic_modes3d`` document on its mesh (``build_cyclic_sector``'s result): ``simcase.run``'s result, bit for bit, with no
    mesh time."""
    doc = given_mesh(document, mesh, MODES)
    return _solve(doc, mesh, 0.0, verbose)


def run_cyclic(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh = build(doc)
    return _solve(doc, mesh, time.perf_counter() - t0, verbose)


def check_nodes(nodes):
    if nodes > MAXIMUM_NODES:
        _refuse(f"mesh.element_size: the sector has {nodes:,} nodes; the limit is {MAXIMUM_NODES:,}, for about 6 GB of memory. Use a larger mesh.element_size",
                "mesh.element_size", "E-MESH-COUNT")


def _check_size(p, nodes):
    """Refuse a sector or a list of speeds and indices that would take too long, before any solve."""
    check_nodes(nodes)
    speeds, asked = len(speeds_of(p)), len(indices_of(p))
    times = speeds * (int(p["sector_count"]) // 2 + 1) * _loaded(p) + 2.5 * speeds * asked
    seconds = SECONDS * times * nodes ** 2
    if seconds > MAXIMUM_SECONDS:
        fits = int(math.sqrt(MAXIMUM_SECONDS / SECONDS / times))
        _refuse(f"mesh.element_size: {speeds} speed(s), {asked} harmonic indices and {nodes:,} nodes would take about {seconds / 3600:.1f} hours; the limit is "
                f"{MAXIMUM_SECONDS / 3600:.0f}. A mesh of {fits:,} nodes would pass, or fewer speeds or indices", "mesh.element_size", "E-MESH-COUNT")


def solver_inputs(doc, mesh):
    """``(ten-node mesh or None, the solve's mesh, keyword arguments of solve_cyclic_modes_3d without the speed, {support: held (node, component)},
    the same of the static supports)``."""
    _name, p = next(iter(doc.si["physics"].items()))
    quadratic = None
    if m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
    _check_size(p, int((mesh if quadratic is None else quadratic).num_nodes))
    group = "prestress_supports" if "prestress_supports" in p else "supports"          # the supports of the static solve
    held, held_by, axes = m3.support_inputs(doc, mesh, None, quadratic, group)
    fixed, supports, _axes = m3.support_inputs(doc, mesh, None, quadratic)
    traction, load_mesh = m3._load_inputs(doc, mesh, None, axes)
    body, rise = p.get("body_force_density"), p.get("temperature_rise")
    kwargs = {**m3.modes_inputs(doc, mesh, fixed), "cut_faces": cyclic_sector.CUT, "sector_count": int(p["sector_count"]),
              "rotation_axis": [float(v) for v in p["rotation_axis"]], "position": [float(v) for v in p["position"]],
              "harmonic_indices": indices_of(p), "traction": traction or None,
              "body_force_density": None if body is None else [float(v) for v in body]}
    if group != "supports":
        kwargs["prestress_displacement"] = held
    solve_mesh = load_mesh
    if quadratic is not None:
        solve_mesh = quadratic if load_mesh is mesh else QuadraticMesh3D(load_mesh)
    if rise is not None:
        table = t3._region_materials(doc, mesh)
        kwargs.update(temperature=np.full(solve_mesh.num_nodes, float(rise)), stress_free_temperature=0.0,
                      linear_expansion_coefficient={r: float(doc.si["materials"][m][EXPANSION]) for r, m in table.items()})
    return quadratic, solve_mesh, kwargs, supports, held_by


def _engine_words(text):
    return (text.replace("solve_rotating_modes_3d", "mechanics.rotating_modes3d").replace("solve_prestressed_modes_3d", "mechanics.prestressed_modes3d")
            .replace("coriolis_shift is nan", "coriolis_shift is null"))


def _refusal(path, exc):
    """The engine's refusals that hold at every speed, at the key at fault."""
    text = _engine_words(str(exc))
    keys = {"across its axis or to tilt": "supports", "move the wheel as a whole": "supports", "rigid motions where a connected wheel": "supports",
            "mode_count must not exceed": "mode_count"}
    key = next((k for words, k in keys.items() if words in text), None)
    where = path if key is None else f"{path}.{key}"
    raise DocumentError(f"{where}: {text}", path=where, code="E-DOMAIN" if key == "mode_count" else "E-CONTRACT") from exc


class _Notes:
    """The engine's warnings of all speeds: one diagnostic for each class, in the words of the speed that says most."""

    def __init__(self):
        self.found = {}

    def take(self, speed, caught):
        for w in caught:
            self.found.setdefault(w.category.__name__, []).append((speed, w))

    def give(self, doc, name, speeds):
        p = next(iter(doc.si["physics"].values()))
        spin = "angular_velocity" if p.get("angular_velocity") is not None else "sector_count"
        codes = {"CoriolisWarning": (CORIOLIS, spin), "NearBucklingWarning": (NEAR_BUCKLING, spin), "LargeStaticDeformationWarning": (md.LARGE_STATIC, spin),
                 "LockingWarning": ("W-P1-LOCKING", "element_order"), "FrequencyRoundingWarning": ("W-FREQUENCY-ROUNDING", "sector_count")}
        for category, rows in self.found.items():
            if category not in codes:                   # the run's own collection gives it a code
                for _speed, w in rows:
                    warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
                continue
            code, key = codes[category]
            groups = {}
            for speed, w in rows:                        # "is not determined" is a finding of its own
                groups.setdefault("not determined" in str(w.message), []).append((speed, str(w.message)))
            for found in groups.values():
                speed, text = max(found, key=lambda row: row[0])
                text = _engine_words(text)
                if code == "W-P1-LOCKING":
                    text = text.split(" Use a QuadraticMesh3D")[0].rstrip(".:, ") + ". Use element_order 2, which removes this"
                if len(speeds) > 1:
                    text = f"at {speed:.6g} rad/s, and at {len({v for v, _t in found})} of the {len(speeds)} speeds in all: {text}"
                prestress_notes.warn(doc, name, key, code, text)


def _solve(doc, mesh, t_mesh, verbose):
    from galerkin.cyclic_symmetry3d import solve_cyclic_modes_3d
    name, p = next(iter(doc.si["physics"].items()))
    path, t0 = f"physics.{name}", time.perf_counter()
    quadratic, solve_mesh, kwargs, supports, held_by = solver_inputs(doc, mesh)
    speeds, indices, modes = speeds_of(p), kwargs["harmonic_indices"], kwargs["mode_count"]
    md._check_modal_size(SimpleNamespace(si={"physics": {name: {"mode_count": modes}}}), mesh, 6 * len(indices) * int(solve_mesh.num_nodes))
    t_mesh += time.perf_counter() - t0
    t0, shown, shapes = time.perf_counter(), shape_speed(p), None
    shape = (len(speeds), len(indices), modes)
    out = SimpleNamespace(angular_velocity=np.array(speeds), harmonic_index=np.array(indices), multiplicity=None, frequency=np.full(shape, np.nan),
                          coriolis_shift=np.full((*shape, 2), np.nan), relative_coriolis_size=np.full(shape, np.nan),
                          nodal_diameters=np.full(shape, -1), nodal_diameter_share=np.full(shape, np.nan), rigid_mode_count=np.zeros(shape[:2], dtype=int),
                          rounding=np.full(shape, np.nan))
    refused, notes = {}, _Notes()
    for s, speed in enumerate(speeds):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                found = solve_cyclic_modes_3d(solve_mesh, angular_velocity=speed or None, **kwargs)
            except ValueError as exc:
                text = _engine_words(str(exc))
                if not any(words in text for words in ("have buckled the wheel", "is above a critical speed of harmonic index")):
                    _refusal(path, exc)
                refused[s] = text
                continue
        notes.take(speed, caught)
        out.multiplicity = found.multiplicity
        out.frequency[s], out.rigid_mode_count[s], out.rounding[s] = found.frequency, found.rigid_mode_count, found.relative_rounding_estimate
        out.nodal_diameters[s], out.nodal_diameter_share[s] = found.nodal_diameters()
        if speed:
            out.coriolis_shift[s], out.relative_coriolis_size[s] = found.coriolis_shift, found.relative_coriolis_size
        if speed == shown:
            shapes = found
    if len(refused) == len(speeds):
        where = f"{path}.angular_velocity" if any(speeds) else path
        _refuse(f"{where}: {refused[0]}", where, "E-DOMAIN")
    notes.give(doc, name, speeds)
    if refused:
        first = min(refused, key=lambda s: speeds[s])
        prestress_notes.warn(doc, name, "angular_velocity", SPEED_REFUSED, (
            f"{len(refused)} of the {len(speeds)} speeds have no result, the lowest at {speeds[first]:.6g} rad/s: {refused[first]}. Their rows are null"))
    result = CyclicModes3DRunResult(doc, mesh, out, "file" if mesh_file.is_file(doc.component) else "extrude", supports, {"mesh": t_mesh, "solve": time.perf_counter() - t0}, held_by, quadratic, shapes, refused)
    return md._finish(doc, result, result.report(), verbose)


def wheel_entries(doc, mesh, p) -> dict:
    """The summary's entries on the sector, its cut and the wheel's mass."""
    from . import results_common
    vo, ta = results_common.value_object, results_common.tagged_array
    count = int(p["sector_count"])
    density = {name: doc.si["materials"][m].get("mass_density") for name, m in t3._region_materials(doc, mesh).items()}
    mass = None                                                 # a static type without a spin does not need the density
    if None not in density.values():
        mass = float(mesh.volumes() @ np.array([float(density[n]) for n in mesh.region_names])[mesh.regions])
    low = np.asarray(mesh.tagged_faces[cyclic_sector.CUT[0]])
    corner = np.asarray(mesh.nodes)[low]
    angle = cells = None                                        # of a mesh file the axis may point anywhere, and the cut may be curved
    if not mesh_file.is_file(doc.component):
        start = (corner[..., :2] - [float(v) for v in p["position"][:2]]).reshape(-1, 2)
        radius = np.hypot(*start.T)
        start = start[np.argmax(radius)]
        angle = math.degrees(math.atan2(start[1], start[0]))
        cells = int(np.count_nonzero(np.diff(np.sort(radius)) > 1e-6 * radius.max()))
    return {"sector_count": count, "rotation_axis": ta(p["rotation_axis"], "rotation_axis"), "position": ta(p["position"], "position"),
            "cut": {"start_degrees": angle, "nodes": int(len(np.unique(low))), "cells_along_radius": cells,
                    "area": vo(float(np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1).sum() / 2), "area")},
            "mass": None if mass is None else {"sector": vo(mass, "effective_mass"), "wheel": vo(count * mass, "effective_mass")}}


def possible_diameters(index, count) -> list:
    """The numbers of nodal diameters that a harmonic index holds, up to 3 N / 2."""
    return sorted({abs(index + j * count) for j in (-1, 0, 1)} - {m for m in (index + count, count - index) if m > 1.5 * count})


class CyclicModes3DRunResult(md._PrestressResult):
    """The result of a ``mechanics.cyclic_modes3d`` run. ``response`` holds the arrays over all speeds, ``shapes`` galerkin's ``CyclicModes3DResult`` at
    ``mode_shape_speed`` (or at the only speed; None otherwise), ``refused`` {place of a speed without a result: why}. ``wheel()`` gives the whole wheel."""

    result_format = RESULT_FORMAT
    layouts = LAYOUTS
    #: nan where a speed has no result, at rest (the Coriolis arrays) and where the change by the Coriolis force is not determined
    unbounded_arrays = ("frequency", "coriolis_shift", "relative_coriolis_size", "nodal_diameter_share")

    def __init__(self, doc, mesh, response, route, supports, timings, prestress_supports, quadratic, shapes, refused):
        super().__init__(doc, mesh, response, route, supports, timings, None, None, prestress_supports, quadratic, None)
        self.shapes, self.refused = shapes, refused

    def __getattr__(self, name):
        if name.startswith("_") or "refused" not in self.__dict__:
            raise AttributeError(name)
        if name in FIELDS:
            return getattr(self.response, name)
        if name in SHAPE_FIELDS and self.shapes is not None:
            return getattr(self.shapes, name)
        raise AttributeError(name)

    def engine_fields(self) -> dict:
        out = {key: (key, *spec) for key, spec in FIELDS.items()}
        if self.shapes is not None:
            out.update({key: (key, *spec) for key, spec in SHAPE_FIELDS.items() if getattr(self.shapes, key) is not None})
        return out

    def wheel(self):
        """The whole wheel with its real modes at ``mode_shape_speed`` (``galerkin``'s ``CyclicWheel3D``)."""
        if self.shapes is None:
            raise ValueError("this run saved no shapes; give mode_shape_speed")
        return self.shapes.wheel()

    def report(self) -> list:
        r, out = self.response, []
        for s, speed in enumerate(r.angular_velocity):
            turning = f"{speed:.9g} rad/s ({speed * 30 / math.pi:.6g} rpm)" if speed else "at rest"
            if s in self.refused:
                out.append(f"{turning}: no result: {self.refused[s]}")
                continue
            out.append(f"{turning}: frequencies (Hz) by harmonic index")
            out += [f"  {n}: " + ", ".join(f"{f:.9g}" for f in r.frequency[s, i]) for i, n in enumerate(r.harmonic_index)]
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        result, p = self._common_summary(MODES)
        self._static_echo(result, p)
        r, count = self.response, int(p["sector_count"])
        result.update(wheel_entries(self.doc, self.mesh, p), harmonic_indices=[int(n) for n in r.harmonic_index],
                      notes=[LOADS_TURN, INDEX_NOTE] + ([NO_CORIOLIS] if np.any(r.angular_velocity) else []) + ([SPEED_NOTE] if len(r.angular_velocity) > 1 else []))
        if p.get("temperature_rise") is not None:
            result["temperature_rise"] = vo(p["temperature_rise"], "temperature_rise")

        def shift(s, i, k):
            if not r.angular_velocity[s]:
                return None
            pair = r.coriolis_shift[s, i, k]
            if np.isnan(pair).any():
                return "not determined"
            keys = FIELDS["coriolis_shift"][2]
            if r.nodal_diameter_share[s, i, k] >= SHARE:         # N - n diameters run against the phase
                keys = [key.removeprefix("phase_") for key in keys]
                if (r.nodal_diameters[s, i, k] - r.harmonic_index[i]) % count:
                    pair = pair[::-1]
            return {key: vo(v, "coriolis_shift") for key, v in zip(keys, pair)}
        rows = []
        for s, speed in enumerate(r.angular_velocity):
            row = {"angular_velocity": vo(speed, "angular_velocity"), "refused": self.refused.get(s), "harmonic_indices": None}
            if s not in self.refused:
                row["harmonic_indices"] = [
                    {"harmonic_index": int(n), "multiplicity": int(r.multiplicity[i]), "possible_nodal_diameters": possible_diameters(int(n), count),
                     "rigid_mode_count": int(r.rigid_mode_count[s, i]),
                     "modes": [{"index": k + 1, "frequency": vo(r.frequency[s, i, k], "frequency"),
                                "nodal_diameters": int(r.nodal_diameters[s, i, k]) if r.nodal_diameter_share[s, i, k] >= SHARE else None,
                                "nodal_diameter_share": float(r.nodal_diameter_share[s, i, k]), "coriolis_shift": shift(s, i, k),
                                "relative_coriolis_size": None if not speed else float(r.relative_coriolis_size[s, i, k])}
                               for k in range(r.frequency.shape[2])]} for i, n in enumerate(r.harmonic_index)]
            rows.append(row)
        result["speeds"] = rows
        shown = shape_speed(p)
        result["mode_shape_speed"] = None if self.shapes is None else vo(shown, "angular_velocity")
        if self.shapes is not None:
            result["maximum_relative_residual"] = float(np.max(self.shapes.relative_residual))
        result["maximum_relative_rounding_estimate"] = float(np.nanmax(r.rounding))
        results_common.dumps_summary(result)
        return result


def sector_line(doc) -> str:
    """The summary's line on the sector: the footprint and its layers, or the mesh file."""
    comp = doc.component
    if mesh_file.is_file(comp):
        return mesh_file.line(doc)
    from .thermal import _authored
    return (f"  component {comp.name}: footprint {next(iter(comp.footprints))} in {len(comp.features[0].data['layers'])} layer(s), extruded; element_size "
            f"{_authored(doc, 'mesh.element_size')}")


def summary_cyclic(doc) -> str:
    doc.validate()
    name, p = next(iter(doc.si["physics"].items()))
    speeds, given = speeds_of(p), indices_of(p)
    loads = [key for key in (*m3.BUCKLING_LOADS, "temperature_rise") if p.get(key) is not None]
    turned = "at rest" if not any(speeds) else f"at {speeds[0]:.6g} rad/s" if len(speeds) == 1 else (
        f"at {len(speeds)} speeds from {min(speeds):.6g} to {max(speeds):.6g} rad/s")
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: {p['mode_count']} mode(s) in each of {len(given)} harmonic indices of a wheel of {p['sector_count']} equal sectors, {turned}",
        f"{sector_line(doc)}; element_order {p['element_order']}",
        f"  axis {[float(v) for v in p['rotation_axis']]} through {[float(v) for v in p['position']]} m; supports in every sector: {dict(p.get('supports') or {}) or 'none'}",
        f"  static loads in every sector: {', '.join((['centrifugal force'] if any(speeds) else []) + loads) or 'none'}",
        f"  result: {RESULT_FORMAT}; layout: {LAYOUTS[m3.element_order(doc) - 1]}"])


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({MODES}), precedence=113, validate=validate_cyclic, run=run_cyclic, summary=summary_cyclic,
    result_types=(CyclicModes3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for cyclic wheel documents",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=refuse_03, geometry_3d=True))
