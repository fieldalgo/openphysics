# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.steady3d``: steady heat on a ``3d`` geometry component (format 0.3).

A thin document kind on the 3D geometry routes of the geometry document contract
(``docs/packages/simcase/geometry_document.md``, stage 5):

- a ``3d`` component holding only one ``layers`` feature of slab layers takes the
  ``meshine.extrude`` route (``geometry_document.layer_stack``): its footprint is the domain
  rectangle, meshed by meshine at ``mesh.element_size``, with the footprint's side tags
  ``left``, ``right``, ``bottom``, ``top`` and the stack's ``z0`` and ``z1``;
- every other ``3d`` component takes ``simcase.build_mesh3d`` (meshloom; experimental), with the
  tags ``x0``-``z1`` and ``void``, ``boundary_tags`` and the selections of the component.

The physics entry takes the keys of ``thermal.steady2d`` on regions that apply here:
``prescribed_temperature`` ({boundary name: temperature}; a tag, a named boundary selection,
a provenance name or a feature id on the meshloom route) and ``heat_source_density`` (one value
or {region: value}); every other exterior face is insulated. Each region's
``thermal_conductivity`` comes from ``materials.<m>``. The solve is
``galerkin.solve_steady_heat_3d``; the result is saved as ``summary.json``, ``fields.npz``,
``model.json`` and ``log.txt``, as the 2D kind saves its results.
"""

from __future__ import annotations

import dataclasses
import math
import re
import time
import warnings
from fractions import Fraction

import numpy as np

from . import _solve_store
from . import mesh_file
from ._preconditioner import PRECONDITIONERS, preconditioned, solver_lines, solver_report
from . import anisotropic3d
from .diagnostics import DocumentError
from .mesh_limits import MESH_ORDER
from .thermal_nonlinear import NATURAL_KEYS, anchoring, check_values, newton_refusal, nonlinear_inputs
from .registry import PhysicsKind, register

PHYSICS = "thermal.steady3d"
RESULT_FORMAT_03 = "thermal.steady3d-result-v2"     # v2: reaction_heat_rate_by_boundary splits shared nodes
#: the format of a result with convection: v2 plus the convection inputs and the convective heat rate
RESULT_FORMAT_CONVECTION = "thermal.steady3d-result-v3"
#: the format of a result with radiation or natural convection: v3 plus their inputs and outward heat rates
RESULT_FORMAT_NONLINEAR = "thermal.steady3d-result-v4"
FIELD_LAYOUT_03 = "thermal3d-p1-node-tet-regions-v1"
ALLOWED_KEYS = frozenset({"type", "prescribed_temperature", "convection", "radiation", "natural_convection",
                          "enclosure_radiation", "heat_source_density", "preconditioner", "material_axes",
                          "check_resolution"})
#: galerkin's limit on the faces enclosure_radiation lists (refused before any view factor)
MAXIMUM_ENCLOSURE_FACES = 3000

EXTRUDE_TAGS = ("left", "right", "bottom", "top", "z0", "z1")
REACTION_SIGN = ("reaction_heat_rate: heat the prescribed-temperature constraint injects into the body; "
                 "outward_reaction_heat_rate = -sum(reaction_heat_rate)")
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "temperature": ("temperature", "nodes", None),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", ["x", "y", "z"]),
    "generated_heat_rate": ("generated_heat_rate", "nodes", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None),
    "residual_heat_rate": ("residual_heat_rate", "nodes", None),
    "prescribed_node_ids": (None, "prescribed_nodes", None),
    "prescribed_temperature": ("prescribed_temperature", "prescribed_nodes", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None),     # with convection only
    "outward_radiative_heat_rate": ("outward_radiative_heat_rate", "nodes", None),       # with radiation only
    "outward_natural_convective_heat_rate": ("outward_natural_convective_heat_rate", "nodes", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


#: the words of a material property in a refusal
PROPERTY_WORDS = {"thermal_conductivity": "Thermal conductivity",
                  "volumetric_heat_capacity": "Volumetric heat capacity",
                  "electrical_conductivity": "Electrical conductivity",
                  "seebeck_coefficient": "Seebeck coefficient"}


def plain(names) -> str:
    """Names for a message or a summary line: separated by commas, no quotes or brackets."""
    return ", ".join(str(n) for n in names) or "none"


def property_missing(key, material, region, kind, advice=None) -> str:
    """The one form of a missing material property: "<Property> is missing for <material>; <kind> needs
    it." The region follows the material when its name differs; ``advice`` goes in parentheses."""
    where = material if region == material else f"{material} (region {region})"
    return (f"{PROPERTY_WORDS[key]} is missing for {where}; {kind} needs it"
            + (f" ({advice})" if advice else "") + ".")


def authored_entry(doc, base, key, unit="") -> str:
    """The authored text of ``<base>.<key>`` for a message or a summary line; a key holding a dot
    (``domain.x0``) is looked up in its quoted path form."""
    from .reader import display_path, split_path
    from .thermal import _authored
    return _authored(doc, display_path(split_path(base) + [key]), unit)


def selection_message(exc, where, key=None) -> str:
    """A selector's message without the path the renderer prints in front of it, and with the name it
    could not resolve written plainly rather than as a Python repr."""
    text = str(exc)
    text = text[len(where) + 2:] if text.startswith(f"{where}: ") else text
    if key is not None and text.startswith(f"{key!r} "):
        text = f"{key} " + text[len(repr(key)) + 1:]
    return text


# ----------------------------------------------------------------------------- reading

def _slots():
    from .steady_boundary_contract import heat_slots
    keep = []
    for e in heat_slots(PHYSICS):
        if ".inward_heat_flux" in e["pattern"]:
            continue
        keep.append(e)
    keep.append({"pattern": f"physics.*{{{PHYSICS}}}.preconditioner", "kind": "enum", "values": list(PRECONDITIONERS)})
    keep.append({"pattern": f"physics.*{{{PHYSICS}}}.check_resolution", "kind": "bool"})
    return tuple(keep + anisotropic3d.physics_slots("physics.*{" + PHYSICS + "}"))


def _refuse_03(tree):
    """A thermal.steady3d document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "thermal.steady3d takes a version 1 geometry block with exactly one component, of "
                "dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                "thermal.steady3d takes a 3d component; 2d and axisymmetric regions take thermal.steady2d")
    return None


def is_extrude_route(comp) -> bool:
    """A component holding only one ``layers`` feature keeps the ``meshine.extrude`` route."""
    return len(comp.features) == 1 and comp.features[0].type == "layers" and not comp.matched_layer


def _mesh_route(comp) -> str:
    """``build_thermal3d_mesh``'s route for a parsed ``3d`` component: ``extrude`` (``meshine.extrude``,
    a lone slab ``layers`` feature), ``builder`` (cylinders and spheres in meshloom's builder shapes) or
    ``meshloom`` (also general cylinders and spheres, outside the builder shapes). The one route decision:
    the check, the mesh estimate and the run ask it, through ``mesh3d_estimate.route_of``."""
    from .mesh3d_estimate import route_of
    return route_of(comp)


def thermal3d_mesh_route(document, component: str | None = None) -> str:
    """The route ``build_thermal3d_mesh`` meshes a document's ``3d`` component on, without meshing:
    ``"extrude"`` (``meshine.extrude``: a component holding only one slab ``layers`` feature),
    ``"builder"`` (cylinders and spheres in meshloom's builder shapes) or ``"meshloom"``. ``document`` is a
    format 0.3 document (a dict or a ``simcase.Document``) with a version 1 geometry block; ``component``
    is picked as ``build_thermal3d_mesh`` picks it. It reads the geometry only (no mesh block needed), so
    it answers also where the mesh estimate refuses the element size."""
    from .geometry_document import _pick, parse
    comp = _pick(parse(getattr(document, "data", document)), component)
    if comp.dimension != "3d":
        from .geometry_document import GeometryError
        raise GeometryError(f"component {comp.name!r} is {comp.dimension}: the 3D mesh routes take 3d components")
    return _mesh_route(comp)


def thermal3d_takes_selections(document, component: str | None = None) -> bool:
    """Whether the run takes named selections and boundary tags on a document's ``3d`` component: not when it
    holds a cylinder or a sphere (a sampled surface), in a builder shape or not, where the run refuses them
    (``geometry_builders3d.takes_selections``, the rule of that refusal). ``document`` and ``component`` as in
    ``thermal3d_mesh_route``; it reads the geometry only."""
    from .geometry_builders3d import takes_selections
    from .geometry_document import _pick, parse
    return takes_selections(_pick(parse(getattr(document, "data", document)), component))


def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    if "thermal_conductivity" in p:
        _refuse(f"{path}.thermal_conductivity: thermal.steady3d takes thermal_conductivity from materials.<m>",
                f"{path}.thermal_conductivity")
    extra = sorted(set(p) - ALLOWED_KEYS)
    if extra:
        _refuse(f"thermal.steady3d does not take {extra[0]} yet; it takes prescribed_temperature, convection, "
                "radiation, natural_convection and heat_source_density, and every other exterior face is "
                "insulated", f"{path}.{extra[0]}",
                "E-KEY-UNKNOWN")
    if "check_resolution" in p and not isinstance(p["check_resolution"], bool):
        _refuse(f"{path}.check_resolution: expected true or false, got {p['check_resolution']!r}",
                f"{path}.check_resolution", "E-VALUE-FORM")
    return name, p, path


class _Plan:
    """What validation found: the route, the region -> material table, the boundary names and, on the
    meshloom route, the 3D complex."""

    def __init__(self, route, regions, tags, complex_=None, stack=None, handoff=None):
        self.route = route
        self.regions = regions              # region name -> material name (non-void regions)
        self.tags = tags                    # default and boundary_tags tags present on the exterior
        self.complex = complex_
        self.stack = stack
        self.handoff = handoff              # builder route: geometry_builders3d.Handoff


def _plan(doc, kind=PHYSICS) -> _Plan:
    from .geometry_document import GeometryError, layer_stack
    comp = doc.component
    if mesh_file.is_file(comp):
        read = mesh_file.of(doc)
        return _Plan("file", dict(read.materials), set(read.mesh.tagged_faces))
    if is_extrude_route(comp):
        f = comp.features[0]
        where = f"geometry.components.{comp.name}"
        if any("footprint" in lay for lay in f.data["layers"]):
            _refuse(f"{where}.features[0]: layers {f.name} has footprint layers; {kind} takes a lone "
                    "layers feature of slab layers on the extrude route (footprint layers are not taken yet)",
                    f"{where}.features[0]")
        if comp.selections or comp.boundary_tags:
            key = "selections" if comp.selections else "boundary_tags"
            _refuse(f"{where}.{key}: a lone layers feature takes the meshine.extrude route, whose faces carry its "
                    "tags only (z0, z1, left, right, bottom, top); selections and boundary_tags need the meshloom "
                    "route", f"{where}.{key}")
        try:
            stack = layer_stack(doc.geometry_model, comp.name)
        except GeometryError as exc:
            _refuse(str(exc), where)
        regions = dict(stack.materials)
        return _Plan("extrude", regions, set(EXTRUDE_TAGS), stack=stack)
    from . import geometry_builders3d as builders
    if builders.has_curved(comp):
        from .geometry_engine3d import _prepare
        try:
            cx, _comp, ho, _info = _prepare(doc.data, comp.name)
        except GeometryError as exc:
            raise DocumentError(str(exc), path=exc.path, code=exc.code) from None
        tags = {next((p.split(".", 1)[1] for p in parts if p.startswith("domain.")), "void")
                for parts in ho.exterior.values()}
        if cx is not None:                      # general cylinders and spheres (geometry_curved3d)
            regions = {r: m for r, m in _curved_regions(comp).items() if r in cx._meshed}
            return _Plan("curved", regions, tags, complex_=cx, handoff=ho)
        return _Plan("builder", builder_regions(comp), tags, handoff=ho)
    from .geometry_engine3d import _evaluate
    try:
        cx = _evaluate(comp, through_meshloom=False)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from None
    regions = {}
    for c in cx.cells:
        if not c.void:
            regions.setdefault(c.region, c.material)
    tags = {f.tag for f in cx.faces if f.exterior}
    return _Plan("meshloom", regions, tags, complex_=cx)


def _curved_regions(comp) -> dict:
    from .geometry_curved3d import region_materials
    return region_materials(comp)


def builder_regions(comp) -> dict:
    """Region -> material of a builder-shaped component (the background's when it has a material, and
    each cylinder's or sphere's that has one), in the builders' region names."""
    out = {}
    bg = comp.background.get("material")
    if bg is not None:
        out["background"] = bg
    for f in comp.features:
        if f.material is not None:
            out[f.region] = f.material
    return out


def _builder_parts(plan):
    """(exterior part names, interior part names) of the builder route."""
    ho = plan.handoff
    exterior = {p for parts in ho.exterior.values() for p in parts}
    return exterior, set(ho.interior.values())


def _builder_names(plan, comp, key, where, label="Fixed temperature", end="."):
    """The part names a ``prescribed_temperature`` key names on the builder route: a tag, a part, or a
    feature id (all its parts); an interior part is refused."""
    exterior, interior = _builder_parts(plan)
    if key in plan.tags or key in exterior:
        return {key}
    if key in interior:
        _refuse(f"{label} needs an outer face; {key} is inside{end}", where)
    if any(f.id == key for f in comp.features):
        mine = {p for p in exterior | interior if p.split(".", 1)[0] == key}
        inside = sorted(mine & interior)
        if inside:
            _refuse(f"{label} needs an outer face; {key} is inside{end}", where)
        return mine
    _refuse(f"{key} is not a tag, a part or a feature id of this component; expected one of "
            f"{plain(sorted(plan.tags | exterior))}", where, "E-SELECTION-UNKNOWN")


def _outer_names(cx, comp, most=12) -> str:
    """The names that select outer faces: boundary selections and tags first, then the faces of features."""
    outer = [f for f in cx.faces if f.exterior]
    first = [name for name, entry in (comp.selections or {}).items() if "boundary" in entry]
    first += sorted({f.tag for f in outer if f.tag} - set(first))
    names = first + sorted(p for p in {p for f in outer for p in f.provenance} - set(first) if "domain." not in p)
    return plain(names[:most]) + (f" and {len(names) - most} more" if len(names) > most else "")


def _boundary_faces(plan, comp, key, where, label="Fixed temperature", end="."):
    """The complex faces a ``prescribed_temperature`` key names (meshloom route)."""
    from .geometry_document import GeometryError
    from .geometry_engine3d import _resolve_boundary
    cx = plan.complex
    try:
        chosen = _resolve_boundary(cx, comp, key, where, ())
    except GeometryError as exc:
        said = selection_message(exc, where, key)
        if said.endswith("or a feature id"):
            said += f"; expected one of {_outer_names(cx, comp)}"
        _refuse(said, where, "E-SELECTION-UNKNOWN")
    if not chosen:
        _refuse(f"{key} selects no face", where, "E-SELECTION-UNKNOWN")
    inside = [i for i in chosen if not cx.faces[i].exterior]
    if inside:
        _refuse(f"{label} needs an outer face; {key} is inside{end}", where)
    return chosen


def source_keys(comp, route, regions, cx, source, path) -> dict:
    """``{key: region names}`` of a ``heat_source_density`` dict, by the contract's region-string
    order: a named region selection, then a region name, then a feature id (the cells it owns).
    ``regions`` are the meshed region names. Every key names whole regions. A key that is unknown,
    ambiguous, empty, split or overlapping another is refused by name. An ambiguous key is reported
    as boundary keys are (``_boundary_faces``): E-SELECTION-UNKNOWN at the key, the engine's words."""
    if route == "file":
        for key in source:
            if key not in regions:
                _unknown(key, regions, f"{path}.heat_source_density.{key}")
        return {key: [key] for key in source}
    from .geometry_document import GeometryError
    out = {}
    for key in source:
        where = f"{path}.heat_source_density.{key}"
        feature = next((f for f in comp.features if f.id == key), None)
        selection = (comp.selections.get(key) or {}).get("region") if comp.selections else None
        if route == "meshloom":
            from .geometry_engine3d import _regions, _resolve_region
            if selection is None and key not in _regions(cx, comp) and feature is None:
                _unknown(key, regions, where)
            try:
                chosen = _resolve_region(cx, comp, key, where, ())
            except GeometryError as exc:
                _refuse(str(exc), where, "E-SELECTION-UNKNOWN")
            cells = {i for i in chosen if not cx.cells[i].void}
            if not cells:
                _covered(key, where)
            names = {cx.cells[i].region for i in cells}
            for r in sorted(names):
                left = sorted({c.feature for c in cx.cells if not c.void and c.region == r and c.index not in cells})
                if left:
                    _split(key, r, left[0], where, feature is not None and selection is None)
            out[key] = frozenset(names)
            continue
        if key in regions:
            out[key] = frozenset({key})
        elif selection is not None:
            _refuse(f"the {route} route takes a region name or a feature id here; a named selection needs "
                    "the meshloom route", where, "E-SELECTION-UNKNOWN")
        elif feature is not None:
            if route == "extrude":                  # the layers, not a background that fills the rest of the height
                from .geometry_document import clipped_layers
                kept = clipped_layers(comp)[0]
                out[key] = frozenset({lay.get("region") or lay.get("material") for _a, _b, lay in kept}) & regions
                if not out[key]:
                    _covered(key, where)
                continue
            shared = [g.id for g in comp.features if g is not feature and g.region == feature.region]
            if shared:
                _split(key, feature.region, shared[0], where, True)
            if feature.region not in regions:
                _covered(key, where)
            out[key] = frozenset({feature.region})
        else:
            _unknown(key, regions, where)
    keys = list(out)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            if out[a] & out[b]:
                where = f"{path}.heat_source_density.{b}"
                _refuse(f"{a!r} and {b!r} select the same region {sorted(out[a] & out[b])[0]!r}; give each "
                        "region one source", where, "E-SELECTION-UNKNOWN")
    return out


def _unknown(key, regions, where):
    _refuse(f"no meshed region of that name; expected one of {plain(sorted(regions))}", where,
            "E-SELECTION-UNKNOWN")


def _covered(key, where):
    _refuse(f"{key!r} selects no meshed cell: later features cover it, or it is void", where,
            "E-SELECTION-UNKNOWN")


def _split(key, region, other, where, is_feature):
    who = f"feature {key!r} shares it with {other!r}" if is_feature else f"{other!r} holds the rest of it"
    _refuse(f"{key!r} selects part of region {region!r} ({who}); a heat source key names whole regions",
            where, "E-SELECTION-UNKNOWN")


def source_route(doc, built) -> tuple:
    """``(route, complex)`` of a built mesh, for ``source_keys``."""
    if mesh_file.is_file(doc.component):
        return "file", None
    if built is None:
        return "extrude", None
    if _builder_route(doc.component):
        return "builder", None
    if getattr(built.complex, "curved", False):
        return "curved", built.complex
    return "meshloom", built.complex


def source_density(doc, mesh, built, source, path) -> dict:
    """The solver's ``heat_source_density`` of a {key: Q} dict: {region: Q} over every mesh region,
    built as before region keys (a region no key names gets 0)."""
    route, cx = source_route(doc, built)
    by_region = {}
    for key, names in source_keys(doc.component, route, set(mesh.region_names), cx, source, path).items():
        for r in names:
            by_region[r] = source[key]
    return {r: float(by_region.get(r, 0.0)) for r in mesh.region_names}


def _check_preconditioner(p, where, materials):
    """Refuse the key on a document whose temperature solve is a Newton solve: galerkin factorizes each of its steps."""
    from .thermal_conductivity_table import is_table
    found = [key for key in ("radiation", "natural_convection", "enclosure_radiation") if p.get(key)]
    found += [f"materials.{m}.thermal_conductivity as a temperature table" for m, spec in materials.items()
              if is_table(spec["thermal_conductivity"])]
    if found:
        _refuse(f"{where}: a document with {' and '.join(found)} is solved by Newton steps that are factorized; it does not take "
                "preconditioner", where)


def validate_thermal3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse("thermal.steady3d reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics",
                "E-FORMAT")
    name, p, path = _entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh and not mesh_file.is_file(doc.component):
        _refuse('required by thermal.steady3d (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"thermal.steady3d does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = _plan(doc)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        if "thermal_conductivity" not in materials[mname]:
            _refuse(property_missing("thermal_conductivity", mname, region, PHYSICS), f"{where}.thermal_conductivity",
                    "E-PROPERTY-MISSING")
    anisotropic3d.check_axes(doc, plan, path, directional=anisotropic3d.check_conductivity(doc, plan, path),
                             records=False, turns="a thermal_conductivity of three values")
    prescribed = p.get("prescribed_temperature") or {}
    convection = p.get("convection") or {}
    radiation = p.get("radiation") or {}
    natural = p.get("natural_convection") or {}
    if not prescribed and not anchoring(p):
        if radiation or natural:
            _refuse("a steady heat document needs a prescribed temperature on at least one outer face, a "
                    "convection or natural_convection with a positive heat_transfer_coefficient or a radiation "
                    "with a positive emissivity; pure Neumann is unsupported", f"{path}.prescribed_temperature",
                    "E-KEY-MISSING")
        _refuse("a steady heat document needs a prescribed temperature on at least one outer face or a "
                "convection with a positive heat_transfer_coefficient; pure Neumann is unsupported",
                f"{path}.prescribed_temperature", "E-KEY-MISSING")
    check_values(p, path, _refuse)
    from .thermal_nonlinear import check_enclosure
    check_enclosure(p, path, _refuse)
    if "preconditioner" in p:
        _check_preconditioner(p, f"{path}.preconditioner", {m: materials[m] for m in sorted(set(plan.regions.values()))})
    groups = [("prescribed_temperature", k) for k in prescribed] + [
        (group, k) for group in NATURAL_KEYS for k in (p.get(group) or {})]
    for group, key in groups:
        where = f"{path}.{group}.{key}"
        if group != "prescribed_temperature" and key in prescribed:
            _refuse(f"{where}: {key} has a fixed temperature; a {NATURAL_KEYS[group].lower()} cannot act on a "
                    "fully prescribed-temperature face", where)
        if plan.route == "extrude":
            if key not in EXTRUDE_TAGS:
                _refuse(f"no tag of that name on the extrude route; expected one of {plain(EXTRUDE_TAGS)}",
                        where, "E-SELECTION-UNKNOWN")
        elif plan.route == "file":
            file_face(plan, key, where)
        elif plan.route in ("builder", "curved"):
            _builder_names(plan, comp, key, where)
        else:
            _boundary_faces(plan, comp, key, where)
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source_keys(comp, plan.route, set(plan.regions), plan.complex, source, path)
    enclosure = p.get("enclosure_radiation") or {}
    for tag, what in open_tags(plan, comp, set(prescribed) | set(convection) | set(radiation) | set(natural) | set(enclosure), path):
        where = f"{path}.prescribed_temperature.{tag}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"{what} has no condition: it is insulated")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    if doc.si["study"] != {"type": "single"}:
        _refuse('study: thermal.steady3d supports only {"type": "single"}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse("results.plots: thermal.steady3d is headless; plots=true is not supported", "results.plots")
    from . import solid_mesh_check
    solid_mesh_check.validate(doc)


# ----------------------------------------------------------------------------- meshing and solving

def _metres(k) -> float:
    return float(Fraction(k, 10 ** 12))


def refuse_extrude_controls(data) -> None:
    """Refuse every ``mesh.controls`` entry on the ``meshine.extrude`` route, by name.

    The route meshes a lone ``layers`` feature from ``mesh.element_size`` and the feature's
    ``element_size`` and reads no ``mesh.controls`` entry: not a size, not a distance grading, and
    it resolves no selection. An entry it cannot honour is refused on every entry point of the
    route (``estimate_mesh3d``, ``build_thermal3d_mesh`` and the kinds' ``build``), so that it is
    never ignored. The first entry is the one named; a grading keeps its own words."""
    from .geometry_document import GeometryError
    from .geometry_engine3d import GRADING_KEYS
    mesh = data.get("mesh") if isinstance(data.get("mesh"), dict) else {}
    controls = mesh.get("controls")
    remedy = "set mesh.element_size or the layers feature's element_size, or add a feature"
    for i, entry in enumerate(controls if isinstance(controls, list) else []):
        where = f"mesh.controls[{i}]"
        if isinstance(entry, dict) and set(entry) & set(GRADING_KEYS):
            raise GeometryError(f"{where}: a distance grading (near, far, refinement_distance) is not taken for a "
                                f"3d component that holds only a layers feature; {remedy}",
                                path=where, code="E-CONTRACT")
        raise GeometryError(f"{where}: a 3d component that holds only a layers feature takes no mesh.controls "
                            f"entry; {remedy}", path=where, code="E-CONTRACT")


def extrude_mesh(doc):
    """The ``meshine.extrude`` mesh of a lone slab ``layers`` component, as a ``galerkin.Mesh3D`` in metres:
    the domain rectangle meshed by meshine at the size, extruded through the layer levels with
    sub-layers at most that size thick. ``mesh.element_count_limit`` (the document's value, else
    ``geometry_engine3d.DEFAULT_ELEMENT_COUNT_LIMIT``) is checked against the exact count after the
    footprint mesh and before the extrusion, as ``build_thermal3d_mesh`` checks it."""
    from .geometry_engine3d import _mesh_options
    refuse_extrude_controls(doc.data)
    return _extrude(doc.geometry_model, doc.component, doc.si["mesh"]["element_size"],
                    limit=_mesh_options(doc.data, doc.component)["element_count_limit"])


#: the largest footprint triangle meshine's refinement leaves: circumradius <= 0.6 h (``generate``'s
#: size_factor), so its area is at most that of the equilateral triangle of that circumradius
FOOTPRINT_TRIANGLE_AREA = 3 * math.sqrt(3) / 4 * 0.6 ** 2
#: up to this lower bound of footprint triangles the extrude count is made exact by meshing the footprint
EXACT_FOOTPRINT_TRIANGLES = 10_000


def _background_part(comp) -> bool:
    """Whether the component's background fills height that the layers leave (``layer_stack``)."""
    from .geometry_document import clipped_layers
    _kept, below, above = clipped_layers(comp)
    return bool(below or above)


def _extrude_size(comp, element_size) -> float:
    """The one size of the extruded mesh: the layers' (the feature's, else ``mesh.element_size``), or the
    background's when that is smaller and the background is meshed."""
    f = comp.features[0]
    size = _metres(f.mesh_size) if f.mesh_size is not None else float(element_size)
    if _background_part(comp):
        own = comp.background.get("mesh_size")
        if own is not None or element_size is not None:
            size = min(size, _metres(own) if own is not None else float(element_size))
    return size


def _footprint(comp, h):
    """The 2D footprint mesh at size h. The mesher's own errors become coded refusals (``E-CONTRACT``): its
    point limit and a refinement that does not converge at ``mesh.element_size``, an invalid footprint at
    the component's path. Other exceptions, MemoryError included, pass through."""
    import re
    import meshine
    from meshine import MeshInputError, MeshingError, MeshSizeLimitError
    from .geometry_document import GeometryError
    d = comp.domain
    x0, x1, y0, y1 = (_metres(d[k]) for k in ("xmin", "xmax", "ymin", "ymax"))
    try:
        plate = meshine.Domain(size=h)
        plate.add_region("plate", meshine.rectangle(x0, y0, x1, y1))
        return meshine.generate(plate, meshine.box_sides(x0, x1, y0, y1), candidate_order=MESH_ORDER)
    except MeshInputError as exc:
        where = f"geometry.components.{comp.name}"
        raise GeometryError(f"{where}: the footprint of component {comp.name} is not a valid mesh input ({exc}).",
                            path=where, code="E-CONTRACT") from None
    except MeshingError as exc:
        if not isinstance(exc, MeshSizeLimitError):
            raise GeometryError(f"mesh.element_size: the footprint mesh of component {comp.name} could not be built "
                                f"at this element size ({exc}); try another mesh.element_size.",
                                path="mesh.element_size", code="E-CONTRACT") from None
        found = re.match(r"more than (\d+) points", str(exc))
        points = f"more than {int(found.group(1)):,} points, the mesher's limit" if found else \
            "more points than the mesher's limit"
        raise GeometryError(f"mesh.element_size: at this element size the footprint mesh of component {comp.name} "
                            f"needs {points}; use a larger mesh.element_size.",
                            path="mesh.element_size", code="E-CONTRACT") from None


def _sub_layers(model, comp, h) -> tuple[list, dict, int]:
    """``(levels in m, the extrude table, solid sub-layers)``: meshine.extrude's ``size`` rule, the
    fewest sub-layers at most h thick, counted over the layers with a material."""
    from .geometry_document import GeometryError, layer_stack
    stack = layer_stack(model, comp.name)
    if stack.footprint is not None:                     # this route extrudes the whole domain rectangle, not a footprint
        index = next(i for i, lay in enumerate(comp.features[0].data["layers"]) if "footprint" in lay)
        path = f"geometry.components.{comp.name}.features[0].layers[{index}].footprint"
        raise GeometryError(f"{path}: a component made of one 'layers' feature alone is meshed as slabs over its whole domain, "
                            f"which would lose the outline of {stack.footprint!r}; layers with a footprint are not taken there "
                            "yet. Write each region of the footprint as an 'extrude' feature with its profile, zmin and zmax.", path=path, code="E-CONTRACT")
    levels = [_metres(z) for z in stack.levels]
    table = stack.table_for(["plate"])
    counts = np.maximum(1, np.ceil(np.diff(np.asarray(levels, dtype=float)) / float(h) * (1 - 1e-12))).astype(np.int64)
    solid = int(sum(int(n) for n, m in zip(counts, table["plate"]) if m is not None))
    return levels, stack, solid


def extrude_count(model, comp, element_size) -> dict:
    """The tetrahedra of the extrude route without extruding: 3 per prism, footprint triangles T2 times
    solid sub-layers. Exact (the footprint meshed) when the lower bound A / (0.468 h^2) of T2 is at most
    ``EXACT_FOOTPRINT_TRIANGLES``; otherwise that lower bound. ``{"tetrahedra", "exact",
    "footprint_triangles", "sub_layers"}``."""
    h = _extrude_size(comp, element_size)
    d = comp.domain
    area = (_metres(d["xmax"]) - _metres(d["xmin"])) * (_metres(d["ymax"]) - _metres(d["ymin"]))
    lower = max(1, math.ceil(area / (FOOTPRINT_TRIANGLE_AREA * h * h) * (1 - 1e-12)))
    _, _, solid = _sub_layers(model, comp, h)
    if lower <= EXACT_FOOTPRINT_TRIANGLES:
        t2 = len(_footprint(comp, h).triangles)
        return {"tetrahedra": 3 * t2 * solid, "exact": True, "footprint_triangles": t2, "sub_layers": solid}
    return {"tetrahedra": 3 * lower * solid, "exact": False, "footprint_triangles": lower, "sub_layers": solid}


def extrude_limit_error(comp, count: int, limit: int, *, exact: bool):
    from .geometry_document import GeometryError
    what = f"{count:,} tetrahedra" if exact else f"at least {count:,} tetrahedra"
    return GeometryError(f"component {comp.name}: {what} on the extrude route (3 x footprint triangles x "
                         f"sub-layers); the limit is {limit:,}. Use a larger mesh.element_size or raise "
                         "mesh.element_count_limit.",
                         path="mesh.element_count_limit", code="E-MESH-ESTIMATE")


def _extrude(model, comp, element_size, *, limit: int | None = None):
    """The extrude mesh; with ``limit``, its exact count is checked after the footprint mesh and before
    the extrusion (``E-MESH-ESTIMATE``), so nothing over the limit is built."""
    from galerkin import from_mesher
    from meshine import extrude
    h = _extrude_size(comp, element_size)
    footprint = _footprint(comp, h)
    levels, stack, solid = _sub_layers(model, comp, h)
    if limit is not None and 3 * len(footprint.triangles) * solid > limit:
        raise extrude_limit_error(comp, 3 * len(footprint.triangles) * solid, limit, exact=True)
    mesh = extrude(footprint, levels, stack.table_for(footprint.region_names), size=h)
    return from_mesher(mesh)


def build_thermal3d_mesh(document, component: str | None = None):
    """The mesh ``thermal.steady3d`` solves a document's ``3d`` component on, by the kind's own route
    choice: for a component holding only one slab ``layers`` feature the ``meshine.extrude`` mesh
    (a ``galerkin.Mesh3D`` in metres), otherwise ``build_mesh3d``'s ``Mesh3DResult`` (meshloom, or
    meshloom's builder shapes). ``document`` is a format 0.3 document (a dict or a
    ``simcase.Document``) with a version 1 geometry block and a ``mesh`` block; it needs no physics
    block. ``solve_thermal3d`` solves on the result; ``mesh3d_to_arrays`` writes it as arrays."""
    from .geometry_document import _pick, parse
    from .geometry_engine3d import _mesh_options, build_mesh3d
    data = getattr(document, "data", document)
    model = parse(data)
    comp = _pick(model, component)
    if comp.dimension != "3d" or _mesh_route(comp) != "extrude":
        return build_mesh3d(data, component)
    refuse_extrude_controls(data)
    return _extrude(model, comp, _element_size(data, comp),
                    limit=_mesh_options(data, comp)["element_count_limit"])


def _element_size(data, comp):
    """``mesh.element_size`` in m, as the document reader converts it (None when the feature gives one and no
    background is meshed that needs it)."""
    from .geometry_document import GeometryError
    size = None
    mesh = data.get("mesh") if isinstance(data.get("mesh"), dict) else {}
    needed = comp.features[0].mesh_size is None
    if needed or ("element_size" in mesh and _background_part(comp)):
        if "element_size" not in mesh:
            raise GeometryError("mesh.element_size: the meshine.extrude route needs an element size",
                                path="mesh.element_size", code="E-CONTRACT")
        from physmat import units
        given, path = mesh["element_size"], "mesh.element_size"
        if isinstance(given, dict) and "value" in given:            # {"value", "accept"}
            given, path = given["value"], path + ".value"
        if given is None or isinstance(given, (dict, list, bool)):          # a document that no reader has checked
            raise GeometryError(f"{path}: an element size is a quantity string such as \"0.5 um\"", path=path,
                                code="E-VALUE-FORM")
        c = units.convert(given, "element_size", path=path)
        if not c.ok:
            raise GeometryError(c.diagnostics[0].message if c.diagnostics else "not a size", path=path, code="E-VALUE-FORM")
        size = c.value
    return size


def file_face(plan, key, where):
    if key not in plan.tags:
        _refuse(f"{where}: the mesh file has no face of that name; its faces are {plain(sorted(plan.tags))}", where, "E-SELECTION-UNKNOWN")


def component_line(doc, route_text=None) -> str:
    """The summary's line on the geometry: a component and how it is meshed (``route_text(doc)`` when given), or the mesh file."""
    comp = doc.component
    if mesh_file.is_file(comp):
        return mesh_file.line(doc)
    from .thermal import _authored
    route = route_text(doc) if route_text else "meshine.extrude" if is_extrude_route(comp) else "meshloom (experimental)"
    return f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size {_authored(doc, 'mesh.element_size')}"


def build(doc):
    """``(galerkin.Mesh3D, route, Mesh3DResult or None)`` of a validated document."""
    if mesh_file.is_file(doc.component):
        return mesh_file.of(doc).mesh, "file", None
    if is_extrude_route(doc.component):
        return extrude_mesh(doc), "extrude", None
    from .geometry_engine3d import build_mesh3d
    # the mesh of one entry of a sweep's document, again where the entry's whole text is the same
    physics = doc.data.get("physics") or {}
    built = _solve_store.once(f"mesh of {', '.join(physics)}", doc.canonical_json(), lambda: build_mesh3d(doc.data))
    built = dataclasses.replace(built, diagnostics=list(built.diagnostics))
    from .mesh3d_estimate import route_of
    return built.mesh, route_of(doc.component), built


def _builder_route(comp) -> bool:
    """A component meshed by a meshloom builder shape (general cylinders and spheres take the meshloom
    route through ``geometry_curved3d``)."""
    from . import geometry_builders3d as builders
    return builders.has_curved(comp) and builders.builder_shape(comp) is not None


def prescribed_nodes(doc, mesh, built):
    """``{node: temperature}`` of the ``prescribed_temperature`` keys in document order, and
    ``{key: node ids}`` (a node fixed by two keys must get one temperature)."""
    name, p = next(iter(doc.si["physics"].items()))
    out, by_key, holder = {}, {}, {}
    for key, value in (p.get("prescribed_temperature") or {}).items():
        if built is None:
            nodes = np.asarray(mesh.boundary.get(key, []), dtype=int)
        else:
            nodes = _selection_nodes(doc, built, key)
        nodes = np.unique(nodes)
        if not len(nodes):
            _refuse("selects no mesh node",
                    f"physics.{name}.prescribed_temperature.{key}", "E-SELECTION-UNKNOWN")
        for node in nodes.tolist():
            if node in out and out[node] != value:
                first, base = holder[node], f"physics.{name}.prescribed_temperature"
                where = f"{base}.{key}"
                _refuse(f"{where}: {first} and {key} share nodes and fix them at "
                        f"{authored_entry(doc, base, first, 'K')} and {authored_entry(doc, base, key, 'K')}; choose "
                        "faces that do not touch, or give both the same temperature.", where)
            out[node] = value
            holder.setdefault(node, key)
        by_key[key] = nodes
    return dict(sorted(out.items())), by_key


def _selection_nodes(doc, built, key):
    """The nodes of the faces a fixed-temperature name selects, face by face (thermal3d_natural's walk);
    a meshloom-route name that resolves to nothing is labelled ``prescribed_temperature.<key>``."""
    from .thermal3d_natural import selection_faces
    return selection_faces(doc, built.mesh, built, key, f"prescribed_temperature.{key}").ravel()


#: how ``heat_rates_by_boundary`` reads a name's heat: each 3D heat result's ``heat_rate_rule``, which
#: Studio's run values name (runs saved before have none)
HEAT_RATE_RULE = "boundary-flux"


def prescribed_faces(doc, mesh, built) -> dict:
    """``{key: (F, 3) faces}`` of the ``prescribed_temperature`` keys in document order, numbered as the
    nodes ``prescribed_nodes`` returns (the mesh's own on the extrude route, ``built.mesh``'s otherwise)."""
    from .thermal3d_natural import selection_faces
    _name, p = next(iter(doc.si["physics"].items()))
    if built is None:
        return {key: selection_faces(doc, mesh, None, key) for key in (p.get("prescribed_temperature") or {})}
    return {key: selection_faces(doc, built.mesh, built, key, f"prescribed_temperature.{key}")
            for key in (p.get("prescribed_temperature") or {})}


def heat_rates_by_name(points, faces_by_key, nodes_by_key, reaction, weight=None) -> dict:
    """W per fixed-temperature name, in the order of ``nodes_by_key``, from the nodal reaction heat rate.

    A name that shares no node with another name gets the sum of the reaction over its nodes (the
    heat through its faces as the discrete solution carries it; unchanged from before, bit for bit).
    The names that share nodes (an edge or a corner where two fixed faces meet) are read through the
    consistent boundary heat flux: the P1 field q on their faces whose boundary mass matrix gives the
    nodal reaction, M q = r, and each name gets the integral of q over its own faces. The result does
    not depend on the order of the names, and the names of one group sum to the group's reaction
    (sum of the hat functions = 1), so the total is kept. A face that two names select is in both.

    ``reaction`` is (N,), giving a float per name, or (S, N) (one row per time), giving an (S,) array. ``weight`` (N,)
    gives the integral of w q instead (the sum of w r over the nodes of a name on its own), w linear on each face: a
    coordinate, for a moment (one row only).
    """
    reaction = np.asarray(reaction, dtype=float)
    series = reaction.ndim == 2
    rows = reaction if series else reaction[None]                # (S, N)
    points = np.asarray(points, dtype=float)
    nodes = {k: np.unique(np.asarray(v, dtype=int)) for k, v in nodes_by_key.items()}
    faces = {k: np.unique(np.sort(np.asarray(faces_by_key[k], dtype=int).reshape(-1, 3), axis=1), axis=0)
             for k in nodes}
    for key in nodes:
        if not np.array_equal(np.unique(faces[key]), nodes[key]):
            raise RuntimeError(f"prescribed_temperature.{key}: its faces and its nodes differ")
    count = np.zeros(rows.shape[1], dtype=int)
    for v in nodes.values():
        count[v] += 1
    out = {}
    shared = [k for k, v in nodes.items() if np.any(count[v] > 1)]
    for key, v in nodes.items():
        if key not in shared:
            out[key] = rows[:, v].sum(axis=1) if weight is None else (rows[:, v] * weight[v]).sum(axis=1)
    if shared:
        from scipy.sparse import coo_matrix
        from galerkin.kernels import spsolve
        tri = np.unique(np.concatenate([faces[k] for k in shared]), axis=0)
        ids, local = np.unique(tri, return_inverse=True)
        local = local.reshape(-1, 3)
        p = points[tri]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        block = (np.ones((3, 3)) + np.eye(3)) / 12.0
        mass = coo_matrix(((area[:, None, None] * block[None]).ravel(),
                           (np.repeat(local, 3, axis=1).ravel(), np.tile(local, (1, 3)).ravel())),
                          shape=(len(ids), len(ids))).tocsc()
        q = np.zeros(rows.shape)
        if series:
            q[:, ids] = np.asarray(spsolve(mass, rows[:, ids].T)).reshape(len(ids), -1).T
        else:
            q[0, ids] = spsolve(mass, rows[0, ids])
        for key in shared:
            f = faces[key]
            p = points[f]
            a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
            out[key] = (q[:, f].sum(axis=2) * (a / 3.0)).sum(axis=1) if weight is None else np.array(
                [(a * np.einsum("fi,ij,fj->f", weight[f], block, row[f])).sum() for row in q])
    return {key: (out[key] if series else float(out[key][0])) for key in nodes}


#: a straight six-node triangle per unit area: the integrals of phi_i phi_j (vertices, then the edges
#: (v0 v1), (v1 v2), (v2 v0)) and of phi_i, the ten-node face of ``galerkin.QuadraticMesh3D``
FACE_MASS_P2 = np.array([[6, -1, -1, 0, -4, 0], [-1, 6, -1, 0, 0, -4], [-1, -1, 6, -4, 0, 0],
                         [0, 0, -4, 32, 16, 16], [-4, 0, 0, 16, 32, 16], [0, -4, 0, 16, 16, 32]]) / 180.0
FACE_LOAD_P2 = np.array([0.0, 0.0, 0.0, 1 / 3, 1 / 3, 1 / 3])


def heat_rates_by_name_p2(points, faces_by_key, reaction, curved=None, weight=None) -> dict:
    """``heat_rates_by_name`` on ten-node tetrahedra: ``faces_by_key`` holds (F, 6) six-node faces (three
    vertices, then the nodes of edges (v0 v1), (v1 v2), (v2 v0)) numbered as ``points`` and ``reaction``
    (every ten-node dof). A name that shares no dof with another gets the reaction summed over the dofs of
    its faces; names that share dofs are read through the consistent boundary flux, the six-node field q
    on their faces whose boundary mass matrix gives the reaction (M q = r), integrated over each name's
    faces. As on linear tetrahedra the result does not depend on the order of the names and the names of
    one group sum to its reaction (the six basis functions sum to one). ``curved``, a ``curved_mesh3d`` of these
    points, integrates over its curved faces. ``weight`` as there, on every ten-node dof (not with ``curved``)."""
    reaction = np.asarray(reaction, dtype=float)
    points = np.asarray(points, dtype=float)

    def unique_faces(f):
        f = np.asarray(f, dtype=int).reshape(-1, 6)
        _, first = np.unique(np.sort(f[:, :3], axis=1), axis=0, return_index=True)
        return f[first]                     # one row per triangle, ordered by its sorted vertices

    def areas(f):
        p = points[f[:, :3]]
        return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)

    faces = {k: unique_faces(v) for k, v in faces_by_key.items()}
    nodes = {k: np.unique(f) for k, f in faces.items()}
    count = np.zeros(len(reaction), dtype=int)
    for v in nodes.values():
        count[v] += 1
    out = {}
    shared = [k for k, v in nodes.items() if np.any(count[v] > 1)]
    for key, v in nodes.items():
        if key not in shared:
            out[key] = float(reaction[v].sum() if weight is None else (weight[v] * reaction[v]).sum())
    if shared:
        from scipy.sparse import coo_matrix
        from galerkin.kernels import spsolve
        tri = unique_faces(np.concatenate([faces[k] for k in shared]))
        ids, local = np.unique(tri, return_inverse=True)
        local = local.reshape(-1, 6)
        products = areas(tri)[:, None, None] * FACE_MASS_P2[None] if curved is None else curved.face_shape_products(tri)
        mass = coo_matrix((products.ravel(),
                           (np.repeat(local, 6, axis=1).ravel(), np.tile(local, (1, 6)).ravel())),
                          shape=(len(ids), len(ids))).tocsc()
        q = np.zeros(len(reaction))
        q[ids] = spsolve(mass, reaction[ids])
        for key in shared:
            f = faces[key]
            if weight is not None:
                out[key] = float((areas(f) * np.einsum("fi,ij,fj->f", weight[f], FACE_MASS_P2, q[f])).sum())
                continue
            out[key] = float((areas(f) * (q[f] @ FACE_LOAD_P2)).sum()) if curved is None else \
                float((q[f] * curved.face_shape_areas(f)).sum())
    return {key: out[key] for key in faces}


def mesh3d_from_mesher(arrays):
    """The ``galerkin`` 3D mesh of a mesher's arrays: ``nodes`` (metres), ``tetrahedra``, ``regions``,
    ``region_names`` and ``boundary_faces`` ({name: triangles}), as ``meshloom.generate3d`` returns them.
    Studio's CAD routes check their volume mesh on it and solve on it."""
    from galerkin import from_mesher
    return from_mesher(arrays)


def solve_fixed_temperature_heat3d(mesh, fixed: dict, conductivity, heat_source_density=0.0):
    """Steady heat on ``mesh`` (``mesh3d_from_mesher``) with one thermal conductivity in W/(m K), a
    uniform heat source density in W/m³ and a fixed temperature in K on each boundary name of
    ``fixed``. Two names that share a node must give it the same temperature (``ValueError``).

    Returns ``(solution, rates, solver_version)``: galerkin's steady solution (``temperature``,
    ``reaction_heat_rate``, ``generated_heat_rate``), the heat rate into the solid per name of
    ``fixed`` by ``heat_rates_by_name``, and galerkin's version."""
    from galerkin import __version__ as solver_version
    from galerkin.thermal3d import solve_steady_heat_3d
    prescribed = {}
    for name, kelvin in fixed.items():
        for node in mesh.boundary[name]:
            if node in prescribed and prescribed[node] != kelvin:
                raise ValueError("Fixed faces that share a node must prescribe the same temperature.")
            prescribed[node] = kelvin
    solution = solve_steady_heat_3d(mesh, thermal_conductivity=conductivity, prescribed_temperature=prescribed,
                                    heat_source_density=heat_source_density)
    rates = heat_rates_by_name(mesh.nodes, mesh.tagged_faces, {name: mesh.boundary[name] for name in fixed},
                               solution.reaction_heat_rate)
    return solution, rates, solver_version


def solve_steady_heat3d(mesh, prescribed_temperature, thermal_conductivity, heat_source_density=None,
                        inward_heat_flux=None, convection=None):
    """Steady heat on ``mesh`` (``mesh3d_from_mesher``) with a conductivity per region in W/(m K),
    an optional heat source density per region in W/m³, a fixed temperature in K per node, and an
    optional inward heat flux in W/m² and convection (h in W/(m² K), ambient in K) per boundary name;
    faces without data are insulated. Returns ``(solution, solver_version)``: galerkin's steady
    solution (``temperature``, ``reaction_heat_rate``, ``generated_heat_rate``) and galerkin's
    version. Studio's CAD heat route solves several bodies with this.

    A solve refused at the heat balance raises ``ValueError`` with a ``balance_error`` attribute:
    the normalized balance that failed (galerkin's |sum of the nodal heat rates| / sum of their
    magnitudes, refused above 1e-10). Other refusals have no such attribute."""
    from galerkin import __version__ as solver_version
    from galerkin.thermal3d import solve_steady_heat_3d
    solution = solve_steady_heat_3d(mesh, thermal_conductivity=thermal_conductivity,
                                    prescribed_temperature=prescribed_temperature,
                                    heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux,
                                    convection=convection)
    return solution, solver_version


def fixed_heat_rates(doc, mesh, built, by_key, reaction) -> dict:
    """``heat_rates_by_name`` of a 3D run: its ``prescribed_temperature`` names' faces on its mesh."""
    return heat_rates_by_name(mesh.nodes, prescribed_faces(doc, mesh, built), by_key, reaction)


def solver_inputs(doc, mesh, built):
    """The keyword arguments of ``galerkin.solve_steady_heat_3d`` for this document."""
    name, p = next(iter(doc.si["physics"].items()))
    kappa = anisotropic3d.conductivities(doc, _region_materials(doc, mesh))
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source = source_density(doc, mesh, built, source, f"physics.{name}")
    elif source is not None:
        source = float(source)
    fixed, by_key = prescribed_nodes(doc, mesh, built)
    return {"thermal_conductivity": kappa, "prescribed_temperature": fixed, "heat_source_density": source}, by_key


def _region_materials(doc, mesh):
    comp = doc.component
    if mesh_file.is_file(comp):
        return dict(mesh_file.of(doc).materials)
    if is_extrude_route(comp):
        from .geometry_document import layer_stack
        mats = layer_stack(doc.geometry_model, comp.name).materials
        return {r: mats[r] for r in mesh.region_names}
    from . import geometry_builders3d as builders
    if builders.has_curved(comp):
        table = builder_regions(comp) if _builder_route(comp) else _curved_regions(comp)
        return {r: table[r] for r in mesh.region_names}
    from .geometry_engine3d import _evaluate
    cx = _evaluate(comp, through_meshloom=False)
    table = {}
    for c in cx.cells:
        if not c.void:
            table.setdefault(c.region, c.material)
    return {r: table[r] for r in mesh.region_names}


def run_thermal3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    preconditioned(doc)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_thermal3d(doc, mesh, verbose=True):
    """Solve a ``thermal.steady3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result
    for the document (a ``Mesh3DResult``, or the ``galerkin.Mesh3D`` of the ``meshine.extrude``
    route), or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s,
    bit for bit, with no mesh time. A mesh of the other route, and one of another body than the component's, is refused
    (``_accept``)."""
    doc.validate()
    if doc.sole_physics()[1].get("type") != PHYSICS:
        raise DocumentError(f"solve_thermal3d takes a {PHYSICS} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = _accept(doc, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


#: a mesh given to a solve on the ``meshine.extrude`` route fits the component within this: a coordinate within this
#: fraction of the longest edge of the component's box, a region's volume within this fraction of its own. The
#: document's own mesh is off by rounding alone (nothing in the box and at most 5e-15 of a volume on the meshes
#: measured, thin layers far from the origin among them); a mesh of another body is off by much more.
MESH_FIT = 1e-9
_FIT_BLOCK = 16384     # tetrahedra per block of _fit_layers' pass: its arrays stay in the cache


def _layer_slabs(doc):
    """``((x0, x1), (y0, y1), {cell name: [(z0, z1), ...]})`` in metres, or None: the domain rectangle of a
    component on the ``meshine.extrude`` route and the slabs each cell of its layers fills (``background`` where the
    background fills height; a void layer fills none). Touching layers of one cell are one slab: nothing in the
    body lies between them, so a mesh needs no level there. (A kind that reads the heights of one such layer, as
    ``thermal.conjugate3d`` does for a boundary named by a layer's side, needs that level, and refuses a mesh without it.)
    The background is a cell of its own, also where it has the material of the layer beside it. None for layers
    with a footprint, which this route does not mesh."""
    from .geometry_document import layer_stack
    comp = doc.component
    stack = layer_stack(doc.geometry_model, comp.name)
    if stack.footprint is not None:
        return None
    levels = [_metres(z) for z in stack.levels]
    slabs = {}
    for low, high, cell in zip(levels, levels[1:], stack.table_for(["plate"])["plate"]):
        if cell is None:
            continue
        mine = slabs.setdefault(cell, [])
        if mine and mine[-1][1] == low:
            mine[-1] = (mine[-1][0], high)
        else:
            mine.append((low, high))
    d = comp.domain
    return (_metres(d["xmin"]), _metres(d["xmax"])), (_metres(d["ymin"]), _metres(d["ymax"])), slabs


def _span(pairs) -> str:
    return ", ".join(f"{axis} {low:.9g} to {high:.9g} m" for axis, (low, high) in zip("xyz", pairs))


def _apart(value, limit) -> tuple:
    """``value`` and ``limit`` as text, in as few digits as tell them apart: three, else six, nine or seventeen."""
    for digits in (3, 6, 9, 17):
        shown = f"{value:.{digits}g}", f"{limit:.{digits}g}"
        if shown[0] != shown[1]:
            break
    return shown


def _fit_layers(doc, mesh, where, builder) -> None:
    """Refuse a ``galerkin.Mesh3D`` that does not fit the layers of the document's component (``E-CONTRACT`` at
    ``where``). A component in which nothing fills height, and a mesh without tetrahedra in named regions, are
    refused first. Then the box of the nodes against the component's (the domain rectangle over the height of
    the layers with a material and of the background where it fills height), then a region the layers do not
    make, then, region by region from the bottom, a region the mesh does not have, its tetrahedra outside its
    layers' height and its volume. On this route every region is a slab over the whole rectangle, so the
    document gives each volume exactly. Lengths within ``MESH_FIT`` of the longest edge and volumes within
    ``MESH_FIT`` of their own count as equal; the refusals of the box, a height and a volume give both values, the
    difference and the limit. Not compared: the element size, the nodes inside the box and the names of the
    faces, so a mesh of the same box and slabs made otherwise is taken. A region's volume is the sum of its
    tetrahedra's: tetrahedra that overlap or are listed twice are not noticed."""
    shape = _layer_slabs(doc)
    if shape is None:
        return
    (x0, x1), (y0, y1), slabs = shape
    if not slabs:
        _refuse(f"{where}: no layer of this component has a material and its background fills no height: it has "
                f"no body to solve on a mesh", where)
    z0, z1 = min(a for cell in slabs.values() for a, _b in cell), max(b for cell in slabs.values() for _a, b in cell)
    want = ((x0, x1), (y0, y1), (z0, z1))
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
    instead = f"Solve on the mesh {builder} makes for this document, or on another mesh of this box and these regions"
    names = list(mesh.region_names or [])
    if nodes.ndim != 2 or nodes.shape[1] != 3 or not len(nodes) or not len(tets) or mesh.regions is None or not names:
        _refuse(f"{where}: the mesh has no tetrahedra in named regions; the layers of this component make "
                f"{', '.join(sorted(slabs))}. {instead}.", where)
    xs, ys, zs = (np.ascontiguousarray(nodes[:, axis]) for axis in range(3))
    have = tuple((float(q.min()), float(q.max())) for q in (xs, ys, zs))
    slack = MESH_FIT * max(high - low for low, high in want)
    off = [abs(a - b) for got, asked in zip(have, want) for a, b in zip(got, asked)]
    if not all(d <= slack for d in off):                              # a node that is not a number is refused
        differ, limit = _apart(float(np.max(off)), slack)
        _refuse(f"{where}: the mesh does not fit this component: its nodes span {_span(have)}, and the component's "
                f"layers span {_span(want)}; they differ by up to {differ} m, and the limit is {limit} m. "
                f"{instead}.", where)
    regions = np.asarray(mesh.regions)
    for index, name in enumerate(names):
        if name not in slabs:
            _refuse(f"{where}: the mesh has {int((regions == index).sum())} tetrahedra in region {name!r}, which the "
                    f"layers of this component do not make; they make {', '.join(sorted(slabs))}. {instead}.", where)
    # one pass over the tetrahedra, in blocks that stay in the cache: the height each spans and its volume. The
    # height is settled at once where every tetrahedron lies within the first slab of its region.
    low, high, filled, settled = np.empty(len(tets)), np.empty(len(tets)), np.zeros(len(names)), True
    floor, ceiling = (np.array([slabs[name][0][end] for name in names]) + sign * slack for end, sign in ((0, -1), (1, 1)))
    for start in range(0, len(tets), _FIT_BLOCK):
        part = slice(start, start + _FIT_BLOCK)
        x, y, z = ([q[tets[part, k]] for k in range(4)] for q in (xs, ys, zs))
        bottom = np.minimum(np.minimum(z[0], z[1]), np.minimum(z[2], z[3]), out=low[part])
        top = np.maximum(np.maximum(z[0], z[1]), np.maximum(z[2], z[3]), out=high[part])
        (ax, bx, cx), (ay, by, cy), (az, bz, cz) = ([q[k] - q[0] for k in (1, 2, 3)] for q in (x, y, z))
        six = np.abs(ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx))
        mine = regions[part]
        filled += np.bincount(mine, weights=six, minlength=len(names))
        settled = settled and bool(np.all((bottom >= floor[mine]) & (top <= ceiling[mine])))
    filled /= 6.0
    area = (x1 - x0) * (y1 - y0)
    for name, cell in slabs.items():
        if not settled and name in names:
            mine = regions == names.index(name)
            inside = np.zeros(int(mine.sum()), dtype=bool)
            for a, b in cell:
                inside |= (low[mine] >= a - slack) & (high[mine] <= b + slack)
            if not inside.all():
                put = " and ".join(f"z {a:.9g} to {b:.9g} m" for a, b in cell)
                out = float(np.min([np.maximum(a - low[mine], high[mine] - b) for a, b in cell], axis=0).max())
                differ, limit = _apart(out, slack)
                _refuse(f"{where}: region {name!r} of the mesh spans z {float(low[mine].min()):.9g} to "
                        f"{float(high[mine].max()):.9g} m, and the layers of this component put it at {put}; it is "
                        f"outside by up to {differ} m, and the limit is {limit} m. {instead}.", where)
        thickness = sum(b - a for a, b in cell)
        asked = area * thickness
        body = f"{asked:.9g} m^3 ({area:.9g} m^2 of the domain times {thickness:.6g} m of layers)"
        if name not in names:
            _refuse(f"{where}: the mesh has no region {name!r}, which in this component has {body}. {instead}.", where)
        got = float(filled[names.index(name)])
        if not abs(got - asked) <= MESH_FIT * asked:
            differ, limit = _apart(abs(got - asked) / asked, MESH_FIT)
            _refuse(f"{where}: region {name!r} of the mesh has a volume of {got:.9g} m^3, and in this component it has "
                    f"{body}; they differ by {differ} of it, and the limit is {limit}. {instead}.", where)


def _accept(doc, mesh, builder="build_thermal3d_mesh"):
    """``(galerkin mesh, route, Mesh3DResult or None)`` of a given mesh, checked against the route
    ``build`` would take for the document. ``builder`` is the mesh function the calling kind exports,
    named in the refusals. On the ``meshine.extrude`` route the mesh is also compared with the component's
    layers (``_fit_layers``): its box, its region names, and the height and volume of each region. That is not
    a test that the mesh is the document's own: a mesh of the same box and slabs is taken whatever its element
    size, as a hand-made one is. On the other routes ``mesh_fit3d`` compares the body: on the meshloom routes
    (general curved shapes among them) the exact geometry the mesh was made from, on the builder route the box,
    the regions and the nodes of the curved faces."""
    from galerkin.mesh3d import Mesh3D
    from . import geometry_builders3d as builders
    from .geometry_engine3d import Mesh3DResult
    comp = doc.component
    if mesh_file.is_file(comp):
        if mesh is not mesh_file.of(doc).mesh:
            _refuse(f"{mesh_file.WHERE}: a document with a mesh file is solved on that mesh ({builder}, or simcase.run)", mesh_file.WHERE)
        return mesh, "file", None
    where = f"geometry.components.{comp.name}"
    if is_extrude_route(comp):
        if not isinstance(mesh, Mesh3D):
            _refuse(f"{where}: a component holding only one layers feature is solved on its meshine.extrude mesh "
                    f"({builder}), not on a build_mesh3d result", where)
        _fit_layers(doc, mesh, where, builder)
        return mesh, "extrude", None
    curved = _builder_route(comp)
    route = "builder" if curved else "meshloom"
    if not isinstance(mesh, Mesh3DResult) or (mesh.complex is None) != curved or \
            getattr(mesh.complex, "curved", False) != (builders.has_curved(comp) and not curved):
        _refuse(f"{where}: this component takes the {route} route; solve it on its build_mesh3d result "
                f"({builder}), not on a meshine.extrude mesh or another route's", where)
    if mesh.complex is not None and mesh.complex.component != comp.name:
        _refuse(f"{where}: the mesh is of component {mesh.complex.component}", where)
    from . import mesh_fit3d
    instead = f"Solve on the mesh {builder} makes for this document, or on one of the same body with another element size"
    if curved:
        mesh_fit3d.builder(comp, mesh, where, instead)
    else:
        from .geometry_engine3d import _evaluate
        mesh_fit3d.body(_evaluate(comp, through_meshloom=False), mesh.complex, where, instead)
    return mesh.mesh, route, mesh


def default_boundaries(plan, comp, keys, where) -> dict:
    """``{tag: (unclaimed, total)}`` for every tag of the plan: how many of the tag's faces no key in
    ``keys`` selects, whatever the key is called (a tag, a provenance name, a selection, a builder part or
    an extrude side), out of the tag's faces. Faces are the plan's: complex faces on the meshloom route,
    the hand-off's parts on the builder route, the tag itself on the extrude route (where a tag is claimed
    only by its own name). ``keys`` are validated names; ``where`` is only a path for the selector rules."""
    keys = list(keys)
    if plan.route in ("extrude", "file"):
        return {tag: (0 if tag in keys else 1, 1) for tag in plan.tags}
    if plan.route == "builder":
        exterior = plan.handoff.exterior

        def faces(name):
            if name in plan.tags:
                return set(exterior.get(name, ())) or {name}
            return set(_builder_names(plan, comp, name, where))
    else:
        def faces(name):
            return set(_boundary_faces(plan, comp, name, where))
    claimed = set().union(*(faces(k) for k in keys)) if keys else set()
    out = {}
    for tag in plan.tags:
        mine = faces(tag)
        out[tag] = (len(mine - claimed), len(mine))
    return out


def open_tags(plan, comp, keys, where) -> list:
    """``[(tag, "boundary <tag>" or "a part of boundary <tag>")]``, sorted, of the tags with faces no key selects."""
    return [(tag, f"boundary {tag}" if free == total else f"a part of boundary {tag}")
            for tag, (free, total) in sorted(default_boundaries(plan, comp, keys, where).items()) if tag not in keys and (free or not total)]


def bodies(mesh):
    """The separate bodies of a mesh: the label of each node's body (tetrahedra joined by a shared node are
    one body, as galerkin's heat solve groups them) and the body of each tetrahedron."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets = np.asarray(mesh.tets)
    rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, tets[:, 1:].ravel())), shape=(mesh.num_nodes, mesh.num_nodes))
    _, labels = connected_components(graph, directed=False)
    return labels, labels[tets[:, 0]]


def _names(names) -> str:
    names = list(names)
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def body_label(doc, mesh, route, which) -> str:
    """A body's name for a message, from the tetrahedra it holds (a boolean mask or indices): its region
    names (meshloom and builder routes) or, on the extrude route, where a region is named by its material
    and two bodies can share it, the names of the layers its tetrahedra lie in; "the body of a, b and c"
    for several."""
    if route == "extrude":
        from .geometry_document import clipped_layers, layer_stack
        stack = layer_stack(doc.geometry_model, doc.component.name)
        kept, below, above = clipped_layers(doc.component)
        layers = [lay.get("name") or lay.get("region") or lay.get("material") for _a, _b, lay in kept]
        layers = ["background"] * bool(below) + layers + ["background"] * bool(above)
        levels = np.asarray(stack.levels, dtype=float) * 1e-12          # pm -> m, as the mesh
        z = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)[which]][:, :, 2].mean(axis=1)
        index = np.clip(np.searchsorted(levels, z) - 1, 0, len(layers) - 1)
        names = [layers[k] for k in np.unique(index)]
    else:
        table = list(mesh.region_names)
        names = [table[r] for r in np.unique(np.asarray(mesh.regions)[which])]
    return names[0] if len(names) == 1 else f"the body of {_names(names)}"


def unanchored_bodies(doc, mesh, route, prescribed, convection, faces_of, masks=False) -> list:
    """The labels (``body_label``) of the bodies whose temperature nothing sets: no node of a prescribed
    temperature and no face of a convection with a positive heat transfer coefficient. galerkin's steady
    heat solve refuses such a mesh with bare text; a 3D heat kind calls this first, before any solve.
    ``prescribed`` is ``{node: T}``; ``convection`` ``{tag: (h, T_ambient)}``; ``faces_of(tag)`` the
    tag's triangles (node index triples). Thermal contact between bodies is not counted (the caller
    takes none). ``masks=True`` returns each such body's tetrahedra as a boolean mask instead."""
    labels, of_tet = bodies(mesh)
    anchored = np.zeros(int(labels.max(initial=-1)) + 1, dtype=bool)
    if prescribed:
        anchored[labels[np.fromiter(prescribed, dtype=np.int64)]] = True
    for tag, (h, _ambient) in (convection or {}).items():
        triangles = np.asarray(faces_of(tag), dtype=np.int64).reshape(-1, 3)
        if h > 0 and len(triangles):
            anchored[labels[triangles[:, 0]]] = True
    used = np.unique(of_tet)
    loose = [of_tet == b for b in used if not anchored[b]]
    if masks:
        return loose
    return [body_label(doc, mesh, route, which) for which in loose]


def check_anchors(doc, heat_mesh, route, heat_kwargs):
    """Refuse, before any solve, a separate body whose temperature nothing sets (``unanchored_bodies``):
    E-CONTRACT at ``physics.<name>.prescribed_temperature``, naming the bodies by their regions. The
    steady 3D heat kinds (thermal.steady3d, joule.steady3d, thermoelastic3d) call it; the transient kinds
    do not, since a separate body's capacity sets its temperature from the initial one."""
    name = next(iter(doc.si["physics"]))
    # a positive radiation emissivity or natural convection coefficient holds a body as a convection does
    holding = dict(heat_kwargs.get("convection") or {})
    for key in ("radiation", "natural_convection"):
        for tag, value in (heat_kwargs.get(key) or {}).items():
            if value[0] > 0:
                holding.setdefault(tag, (value[0], value[1]))
    which = unanchored_bodies(doc, heat_mesh, route, heat_kwargs["prescribed_temperature"],
                              holding or heat_kwargs.get("convection"), lambda tag: heat_mesh.tagged_faces[tag],
                              masks=True)
    if not which:
        return
    loose = [body_label(doc, heat_mesh, route, mask) for mask in which]
    where = f"physics.{name}.prescribed_temperature"
    if len(loose) == 1:
        message = (f"{where}: {loose[0]} is a separate body with no fixed temperature and no convection, so its "
                   "temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it "
                   "by a face to a body that has one.")
    else:
        message = (f"{where}: {_names(loose)} are separate bodies with no fixed temperature and no convection, so "
                   "their temperature is not set; give each one a face with a prescribed_temperature or a convection, "
                   "or join each by a face to a body that has one.")
    error = DocumentError(message, path=where, code="E-CONTRACT")
    # each body's mesh region names, for Studio's words (studio.heat3d_runs)
    table = list(heat_mesh.region_names or ())
    error.unanchored_regions = [sorted({table[r] for r in np.unique(np.asarray(heat_mesh.regions)[mask])})
                                for mask in which] if table else None
    raise error


#: the galerkin sentences that a test reaches through the real solver, each with the words of its class
#: (E-DOMAIN); any other sentence is E-CONTRACT. tests/simcase/test_thermal3d_run_refusals.py lists them.
_DOMAIN = (
    (re.compile(r"electrical_conductivity\[[^\]]*\] must be a finite positive number"),
     "needs a finite positive value here", "check the material values"),
    (re.compile(r"electric solution or Joule power exceeds floating-point range"),
     "goes beyond the floating-point range with these values",
     "check the material and boundary values for very large or very small numbers"),
    # "transient heat solve failed the free residual tolerance on interval <i>" is not here: since
    # galerkin floors that test's scale at the smallest normal double, no test reaches it through the
    # real solver (the 1e-300 W/m^3 source that did now runs), so it is E-CONTRACT.
    (re.compile(r"heat solve failed the normalized heat balance tolerance"
                r"|electric solve failed discrete power balance"),
     "does not balance within its tolerance with these values",
     "check the material and boundary values for numbers far apart in size"),
)


def solver_refusal(name, kind, exc) -> DocumentError:
    """The refusal of a ``ValueError`` the galerkin solve of physics ``name`` (of ``kind``) raised: at
    ``physics.<name>``, our sentence first and galerkin's after it, as galerkin gives it (it may name the
    solver's arguments and regions). ``E-DOMAIN``, in the words of its class, for a sentence in
    ``_DOMAIN`` (a value that must be finite and positive; a value beyond the floating-point range; a
    failed balance or tolerance); ``E-CONTRACT`` for any other."""
    where = f"physics.{name}"
    for sentence, what, advice in _DOMAIN:
        if sentence.fullmatch(str(exc)):
            return DocumentError(f"the {kind} solve {what} ({exc}); {advice}.", path=where, code="E-DOMAIN")
    return DocumentError(f"{where}: the {kind} solve cannot use these inputs ({exc}).", path=where, code="E-CONTRACT")


def mesh_diagnostics(doc, mesh, route, built, curved_holes=False) -> list:
    """The diagnostics of the mesh a 3D heat kind solves on (thermal.steady3d, thermal.transient3d,
    joule.steady3d): a build_mesh3d result's own (I-MESH-ESTIMATE, I-SURFACE-SAMPLED, W-CURVED-VOLUME, I-THIN-LAYER), a
    warning acknowledged by the component's ``accept``; W-CURVED-VOLUME for the document's physics, and for a solve that
    curves the faces of its spherical holes (``curved_holes``);
    on the extrude route, I-THIN-LAYER of its slab layers."""
    if built is not None:
        from .checks import _accepted
        from .curved_volume import judged
        resolution, owner = getattr(doc, "_resolution", None), f"geometry.components.{doc.component.name}"
        found = judged(doc, built.diagnostics, built.provenance_faces, mesh, curved_holes)
        return [d if resolution is None else _accepted(resolution, owner, d) for d in found]
    if route == "extrude":
        from . import mesh3d_thin
        h = _extrude_size(doc.component, doc.si["mesh"]["element_size"])
        return mesh3d_thin.extrude_route(doc.geometry_model, doc.component, mesh, h)
    return []


def add_mesh_warnings(doc, mesh, route, built) -> None:
    """The warnings among ``mesh_diagnostics``, once each, for a kind that does not report the mesher's notes."""
    seen = {(d.code, d.path) for d in doc.diagnostics}
    doc.diagnostics.extend(d for d in mesh_diagnostics(doc, mesh, route, built)
                           if d.severity == "warning" and (d.code, d.path) not in seen)


def _check_enclosure_size(name, solver_mesh, enclosure) -> None:
    """Refuse, before any view factor, more listed enclosure faces than galerkin takes (E-DOMAIN)."""
    from .thermal3d_natural import face_keys
    faces = set()
    for key in enclosure:
        faces.update(face_keys(solver_mesh.tagged_faces[key]))
    if len(faces) > MAXIMUM_ENCLOSURE_FACES:
        where = f"physics.{name}.enclosure_radiation"
        _refuse(f"{where}: the listed boundaries have {len(faces):,} mesh faces; radiation exchange takes at most "
                f"{MAXIMUM_ENCLOSURE_FACES:,} (the view factors grow as the square of the count); use a larger "
                "mesh.element_size on those boundaries or list fewer of them", where, "E-DOMAIN")


def _solve_noting(doc, name, solve):
    """``solve()``; galerkin's ``EnclosureBalanceWarning`` becomes the document's ``W-ENCLOSURE-BALANCE`` and every
    other warning is given again."""
    from galerkin.thermal3d import EnclosureBalanceWarning
    from physmat.units import Diagnostic
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solution = solve()
    for w in caught:
        if not issubclass(w.category, EnclosureBalanceWarning):
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
            continue
        where = f"physics.{name}.enclosure_radiation"
        doc.diagnostics.append(Diagnostic("W-ENCLOSURE-BALANCE", where, str(w.message)))
    return solution


def _checked_inputs(doc, mesh, route, built, element_source=None):
    """``(solver mesh, keyword arguments, fixed nodes by key, the preconditioner's arguments)`` of the steady solve, after every
    refusal that the mesh decides."""
    name, _p = doc.sole_physics()
    kwargs, by_key = solver_inputs(doc, mesh, built)
    if element_source is not None:
        kwargs["heat_source_density"] = np.asarray(element_source, dtype=float)
    solver_mesh = mesh
    entry = doc.si["physics"][name]
    convection = entry.get("convection")
    groups = {key: words for key, words in NATURAL_KEYS.items() if entry.get(key)}
    if groups:
        # each natural face name becomes a face tag of exactly its faces, as joule.steady3d passes them
        from . import thermal3d_natural
        solver_mesh, _claims = thermal3d_natural.natural(doc, mesh, built, groups=groups)
    if convection:
        kwargs["convection"] = {key: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                                for key, c in convection.items()}
    kwargs.update(nonlinear_inputs(entry))
    how = preconditioned(doc)
    if entry.get("enclosure_radiation"):
        _check_enclosure_size(name, solver_mesh, entry["enclosure_radiation"])
    check_anchors(doc, solver_mesh, route, kwargs)
    return solver_mesh, kwargs, by_key, how


def _solve(doc, mesh, route, built, t_mesh, verbose, direct=True, element_source=None, looped=False, checked=True):
    """``direct`` False: the linear solve may not factorise (``solid_mesh_check``'s second solve). ``element_source``: the heat
    source density of each tetrahedron in W/m^3, which a coupling carried here (``simcase.multiphysics``); it takes the place
    of an authored ``heat_source_density``."""
    from galerkin.thermal3d import solve_steady_heat_3d
    from .diagnostics import forget
    name, _p = doc.sole_physics()
    forget(doc, "W-ENCLOSURE-BALANCE")                  # of an earlier run of this document
    doc.diagnostics.extend(mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    solver_mesh, kwargs, by_key, how = _checked_inputs(doc, mesh, route, built, element_source)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    from galerkin.thermal3d import HeatNewtonError
    from .thermal_conductivity_table import input_refusal
    refusal = input_refusal(kwargs, _region_materials(doc, solver_mesh), doc.si.get("materials") or {}, solver_mesh)
    if refusal is not None:
        raise refusal
    try:
        if kwargs.get("enclosure_radiation"):
            solution = _solve_noting(doc, name, lambda: solve_steady_heat_3d(solver_mesh, **kwargs))
        else:
            solution = solve_steady_heat_3d(solver_mesh, **kwargs, **how, **({} if direct else {"direct_fallback": False}))
    except HeatNewtonError as exc:
        from .thermal_conductivity_table import bound_words, is_table, range_refusal
        refusal = range_refusal(exc, _region_materials(doc, solver_mesh), doc.si["materials"], solver_mesh,
                                **bound_words(doc, name, PHYSICS, element_source is not None))
        tables = any(is_table(r.get("thermal_conductivity")) for r in (doc.si.get("materials") or {}).values()
                     if isinstance(r, dict))
        raise (refusal or newton_refusal(name, PHYSICS, exc, tables=tables)) from exc
    except ValueError as exc:
        from .thermal_conductivity_table import bound_words, range_refusal
        refusal = range_refusal(exc, _region_materials(doc, solver_mesh), doc.si.get("materials") or {},
                                solver_mesh, **bound_words(doc, name, PHYSICS, element_source is not None))
        raise (refusal or solver_refusal(name, PHYSICS, exc)) from exc
    t_solve = time.perf_counter() - t0
    from . import conductivity_resolution, heat_contact, source_resolution

    def contact(into):
        heat_contact.Watch(solver_mesh, prescribed_faces(doc, mesh, built), solution.thermal_conductivity, kwargs).steady(into, solution, how)
    if not looped:                         # a loop is told once, when it has converged (``_coupling_settled``)
        contact(doc)
    source_resolution.flag(doc, solver_mesh, kwargs, solution.temperature)
    if element_source is not None:
        _flag_coupled_source(doc, mesh, solver_mesh, built, kwargs, solution.temperature, looped)
    conductivity_resolution.flag(doc, solver_mesh, kwargs, solution.temperature, _region_materials(doc, solver_mesh))
    from . import convection_corner
    convection_corner.flag(doc, solver_mesh, kwargs, solution.temperature)
    if checked and not looped:                            # a loop is told once, when it has converged (``_coupling_settled``)
        _check_resolution(doc, mesh, solver_mesh, built, kwargs, solution.temperature)
    result = Thermal3DRunResult(doc, mesh, solution, route, kwargs, by_key,
                                {"mesh": t_mesh, "solve": t_solve}, built)
    result.look_at_contacts = contact if looped else None
    from .thermal import hottest_lines, in_celsius, source_lines
    printed = [doc.summary(),
               f"temperature: {solution.temperature.min():.6g} K to {solution.temperature.max():.6g} K"
               + in_celsius(doc, solution.temperature), *hottest_lines(doc, result.hottest_by_region()),
               *source_lines(mesh, mesh.tets, kwargs.get("heat_source_density")),
               f"generated_heat_rate {float(solution.generated_heat_rate.sum()):.6g} W; "
               f"outward_reaction_heat_rate {-float(solution.reaction_heat_rate.sum()):.6g} W",
               *solver_lines(solver_report(doc, solution), "heat")]
    _finish(doc, result, printed, verbose, lambda d, m, b, direct: _solve(d, m, route, b, 0.0, False, direct, checked=False))
    result.summary()                    # validate complete output even without saving raw fields
    return result


def _check_resolution(doc, mesh, solver_mesh, built, kwargs, temperature) -> None:
    """``W-HEAT-RESOLUTION`` of a solve: its heat source may be written or one per element, which a coupling brought."""
    from . import heat_resolution3d
    name, _authored = doc.sole_physics()
    entry = doc.si["physics"][name]
    heat_resolution3d.flag(doc, solver_mesh, kwargs, temperature, lambda: prescribed_faces(doc, mesh, built),
                           dict(entry.get("prescribed_temperature") or {}), entry.get("check_resolution", True))


def _flag_coupled_source(doc, mesh, solver_mesh, built, kwargs, temperature, looped=False) -> None:
    """``W-SOURCE-RESOLUTION`` for a heat source per element that came through a coupling: the check ``joule.steady3d`` makes
    of its own heat (``edge_curvature``), which knows a conductivity of one value, convection and a heat flux. It does not
    know the heat through a face with radiation, natural convection or radiation exchange: the edges on those faces are
    left out, as the edges on a face of given temperature are. With a conductivity that depends on the direction the
    check is not made."""
    from collections.abc import Mapping

    from . import edge_curvature
    conductivity = kwargs["thermal_conductivity"]
    if any(np.ndim(k) for k in (conductivity.values() if isinstance(conductivity, Mapping) else [conductivity])):
        return
    held = list(prescribed_faces(doc, mesh, built).values())
    held += [solver_mesh.tagged_faces[tag] for key in NATURAL_KEYS if key != "convection" for tag in kwargs.get(key) or {}]
    edge_curvature.flag(doc, solver_mesh, kwargs, temperature, kwargs["heat_source_density"], held, coupled=True,
                        looped=looped)


class CoupledSolid:
    """What a physics entry of a multiphysics document on a ``3d`` component is solved on: its single-physics view, the mesh
    its kind builds for the view (four-node tetrahedra, metres), the route, the mesher's result and the region name of each
    tetrahedron. A coupling's field lives on ``mesh`` (``simcase.multiphysics``)."""

    triangle_regions = None

    def __init__(self, view, mesh, route, built, mesh_time):
        self.view = view
        self.mesh = mesh
        self.route = route
        self.built = built
        self.mesh_time = mesh_time
        self.looped = False                 # whether an accepted loop solves the entry (its hook's ``start``)
        self.element_regions = np.asarray(mesh.region_names, dtype=object)[np.asarray(mesh.regions)]

    def document(self):
        """A copy of the view to solve, validated as ``simcase.run`` validates its copy."""
        doc = self.view.copy()
        doc.validate()
        return doc


def prepare_coupled(view) -> CoupledSolid:
    """The mesh of a view of a multiphysics document, built as ``simcase.run`` builds the mesh of that view alone."""
    from .geometry_document import GeometryError
    t0 = time.perf_counter()
    try:
        mesh, route, built = build(view)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return CoupledSolid(view, mesh, route, built, time.perf_counter() - t0)


def _coupling_prepare(doc, name):
    return prepare_coupled(doc.views[name])


def _coupling_start(state):
    """No start of its own: the heat entry of a loop takes the source of the current solved before it."""
    state.looped = True
    return {}


def _coupling_solve(state, inputs, verbose):
    """The view's steady heat solve, as a single run solves it, with the coupled source of each tetrahedron when one
    comes in; the ``temperature`` output is the node temperature on the view's mesh (K)."""
    from galerkin.coupling import Field
    doc = state.document()
    preconditioned(doc)
    source = inputs.get("heat_source_density")
    result = _solve(doc, state.mesh, state.route, state.built, state.mesh_time, verbose,
                    element_source=None if source is None else source.values, looped=state.looped)
    return result, {"temperature": Field(state.mesh, np.asarray(result.temperature, dtype=float), location="node",
                                         unit="K", name="temperature")}


def _coupling_before(state):
    _checked_inputs(state.document(), state.mesh, state.route, state.built)


def _coupling_settled(result, _feeding, _history, _tolerance, _relaxation):
    """What the last heat solve of a converged loop shows, told once: heat over contacts without an area, then
    ``W-HEAT-RESOLUTION``, which says nothing beside it."""
    doc = result.doc
    result.look_at_contacts(doc)
    _name, entry = doc.sole_physics()
    groups = {key: words for key, words in NATURAL_KEYS.items() if entry.get(key)}
    solver_mesh = result.mesh
    if groups:
        from . import thermal3d_natural
        solver_mesh, _claims = thermal3d_natural.natural(doc, result.mesh, result.built, groups=groups)
    _check_resolution(doc, result.mesh, solver_mesh, result.built, result.inputs, result.temperature)


def _coupling_check(view, name, coupled, materials):
    from physmat.units import Diagnostic

    from .multiphysics import table_refusal
    from .thermal_conductivity_table import is_table
    for material, record in (view.si.get("materials") or {}).items():       # a table given by reference is read into the view
        if isinstance(record, dict) and is_table(record.get("thermal_conductivity")):
            yield Diagnostic("E-CONTRACT", f"materials.{material}.thermal_conductivity", table_refusal(material))
    if "heat_source_density" in coupled and view.si["physics"][name].get("heat_source_density") is not None:
        yield Diagnostic("E-CONTRACT", f"physics.{name}.heat_source_density",
                         "choose one heat source: the coupling into heat_source_density or an authored "
                         "heat_source_density")


def _coupling():
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=_coupling_prepare, solve=_coupling_solve, check=_coupling_check,
                        outputs=frozenset({"temperature"}),
                        # the heat of a current is not relaxed in a loop: the temperature is, so that the heat solve
                        # is always given the heat of the last electric solve
                        as_sent=frozenset({"heat_source_density"}), start=_coupling_start, settled=_coupling_settled,
                        before=_coupling_before)


def _finish(doc, result, printed, verbose, again):
    """Print and log the lines of a run, with its mesh check when the document asks for one."""
    from . import solid_mesh_check
    from .thermal import log_lines_03
    if verbose:
        print("\n".join(printed))
    if solid_mesh_check.asked(doc):
        def say(line):
            printed.append(line)
            if verbose:
                print(line, flush=True)
        result.mesh_check = solid_mesh_check.run(doc, result, again, say=say)
        say("mesh check: " + result.mesh_check.statement())
    result.log = log_lines_03(doc, printed)


# ----------------------------------------------------------------------------- the result

class Thermal3DRunResult:
    """The result of a ``thermal.steady3d`` run: the mesh (``galerkin.Mesh3D``, metres), the solution
    (``galerkin`` ``SteadyHeat3DResult``) and the route it was meshed on."""

    field_layout = FIELD_LAYOUT_03
    #: how ``heat_rates_by_boundary`` reads a name that shares an edge with another (``heat_rates_by_name``)
    heat_rate_rule = HEAT_RATE_RULE
    #: the ``rectangle_mesh_check.FieldCheck`` of ``results.mesh_check``
    mesh_check = None
    #: ``f(document)``: the check of ``heat_contact``, left for the end of a loop
    look_at_contacts = None

    def __init__(self, doc, mesh, solution, route, inputs, by_key, timings, built=None):
        self.doc = doc
        self.mesh = mesh
        self.solution = solution
        self.route = route
        self.inputs = inputs
        self.by_key = by_key
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def temperature(self):
        return self.solution.temperature

    @property
    def heat_flux(self):
        return self.solution.heat_flux

    @property
    def reaction_heat_rate(self):
        return self.solution.reaction_heat_rate

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    @property
    def convective(self) -> bool:
        """Whether the document gives a convection (the result is then ``RESULT_FORMAT_CONVECTION``)."""
        return "convection" in self.inputs

    @property
    def nonlinear(self) -> bool:
        """Whether the document gives a radiation or natural convection (``RESULT_FORMAT_NONLINEAR``)."""
        return "radiation" in self.inputs or "natural_convection" in self.inputs

    @property
    def result_format(self):
        if self.nonlinear:
            return RESULT_FORMAT_NONLINEAR
        return RESULT_FORMAT_CONVECTION if self.convective else RESULT_FORMAT_03

    def arrays(self) -> dict:
        fixed = self.inputs["prescribed_temperature"]
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "temperature": np.asarray(self.solution.temperature, dtype=float),
                "heat_flux": np.asarray(self.solution.heat_flux, dtype=float),
                "generated_heat_rate": np.asarray(self.solution.generated_heat_rate, dtype=float),
                "reaction_heat_rate": np.asarray(self.solution.reaction_heat_rate, dtype=float),
                "residual_heat_rate": np.asarray(self.solution.residual_heat_rate, dtype=float),
                "prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float)}
        if self.convective:
            out["outward_convective_heat_rate"] = np.asarray(self.solution.outward_convective_heat_rate, dtype=float)
        for key, field in (("radiation", "outward_radiative_heat_rate"),
                           ("natural_convection", "outward_natural_convective_heat_rate")):
            if key in self.inputs:
                out[field] = np.asarray(getattr(self.solution, field), dtype=float)
        return out

    def heat_rates_by_boundary(self) -> dict:
        """W per ``prescribed_temperature`` key, in document order, positive into the body: the heat
        through the key's faces (``heat_rates_by_name``: names that share an edge are split by the
        consistent boundary heat flux, so the order of the keys does not matter)."""
        if getattr(self, "_heat_rates", None) is None:
            self._heat_rates = fixed_heat_rates(self.doc, self.mesh, self.built, self.by_key,
                                                self.solution.reaction_heat_rate)
        return dict(self._heat_rates)

    def hottest_by_region(self) -> dict:
        from .thermal import hottest_by_region
        return hottest_by_region(self.solution.temperature, self.mesh.tets, self.mesh.regions, self.mesh.region_names)

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = _region_materials(doc, self.mesh)
        p_ = self.mesh.nodes[self.mesh.tets]
        vol = np.abs(np.einsum("ti,ti->t", p_[:, 1] - p_[:, 0],
                               np.cross(p_[:, 2] - p_[:, 0], p_[:, 3] - p_[:, 0]))) / 6
        load = np.asarray(self.solution.generated_heat_rate)
        reaction = np.asarray(self.solution.reaction_heat_rate)
        source_heat, outward = float(load.sum()), -float(reaction.sum())
        scale = max(float(np.abs(load).sum() + np.abs(reaction).sum()), np.finfo(float).tiny)
        convective = None
        if self.convective:
            convective = np.asarray(self.solution.outward_convective_heat_rate)
            scale = max(scale + float(np.abs(convective).sum()), np.finfo(float).tiny)
        nonlinear = {}
        for key, field in (("radiation", "outward_radiative_heat_rate"),
                           ("natural_convection", "outward_natural_convective_heat_rate"),
                           ("enclosure_radiation", "outward_enclosure_radiative_heat_rate")):
            if key in self.inputs:
                nonlinear[key] = (field, np.asarray(getattr(self.solution, field)))
                scale = max(scale + float(np.abs(nonlinear[key][1]).sum()), np.finfo(float).tiny)
        lowest, highest = anisotropic3d.principal_range(self.solution.thermal_conductivity)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "reaction_sign": REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        source = p.get("heat_source_density")
        if isinstance(source, dict):
            result["heat_source_density"] = {r: vo(v, "heat_source_density") for r, v in source.items()}
        elif source is not None:
            result["heat_source_density"] = vo(source, "heat_source_density")
        result["prescribed_temperature"] = {t: vo(v, "prescribed_temperature")
                                            for t, v in (p.get("prescribed_temperature") or {}).items()}
        result["prescribed_nodes"] = len(arrays["prescribed_node_ids"])
        if "preconditioner" in p:
            result["solver"] = solver_report(doc, self.solution)
        result["reaction_heat_rate_by_boundary"] = {key: vo(v, "reaction_heat_rate")
                                                    for key, v in self.heat_rates_by_boundary().items()}
        result["minimum_thermal_conductivity"] = vo(lowest, "minimum_thermal_conductivity")
        result["maximum_thermal_conductivity"] = vo(highest, "maximum_thermal_conductivity")
        from .thermal_conductivity_table import describe, is_table
        tables = {m: describe(materials[m]["thermal_conductivity"]) for m in sorted(set(table.values()))
                  if is_table(materials[m].get("thermal_conductivity"))}
        if tables:
            result["thermal_conductivity_model"] = tables
            result["newton_residuals"] = [float(v) for v in (self.solution.newton_residuals or ())]
        result.update(anisotropic3d.summary_entries(
            doc, table, anisotropic3d.directional_regions(doc, table, "thermal_conductivity")))
        result["minimum_temperature"] = vo(self.solution.temperature.min(), "minimum_temperature")
        result["maximum_temperature"] = vo(self.solution.temperature.max(), "maximum_temperature")
        result["maximum_temperature_by_region"] = {r: vo(v, "maximum_temperature") for r, v in self.hottest_by_region().items()}
        result["generated_heat_rate"] = vo(source_heat, "generated_heat_rate")
        result["outward_reaction_heat_rate"] = vo(outward, "outward_reaction_heat_rate")
        if convective is not None:
            result["convection"] = {t: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                        "heat_transfer_coefficient"),
                                        "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                    for t, c in p["convection"].items()}
            result["outward_convective_heat_rate"] = vo(float(convective.sum()), "outward_convective_heat_rate")
            outward += float(convective.sum())
        from .thermal_nonlinear import summary_inputs
        result.update(summary_inputs(p, vo))
        for field, rate in nonlinear.values():
            result[field] = vo(float(rate.sum()), field)
            outward += float(rate.sum())

        result["heat_rate_imbalance"] = vo(outward - source_heat, "heat_rate_imbalance")
        result["relative_conservation_residual"] = vo(abs(outward - source_heat) / scale,
                                                      "relative_conservation_residual")
        if self.mesh_check is not None:
            result["mesh_check"] = self.mesh_check.summary()
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as the 2D heat kind writes them."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete thermal result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=self.result_format, field_layout=self.field_layout,
                              metadata_json=results_common.metadata_json(summary))
                for key, value in arrays.items():
                    a = np.asarray(value)
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all():
                        raise ValueError(f"thermal raw array {key} must be finite")
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_thermal3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    where = f"physics.{name}"
    out = [f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: steady heat on a 3d component",
           component_line(doc)]
    temperatures = plain(f"{t} {authored_entry(doc, f'{where}.prescribed_temperature', t)}"
                         for t in (p.get("prescribed_temperature") or {}))
    for key in ("radiation", "natural_convection"):
        if p.get(key):
            out.append(f"  {key} on {plain(p[key])}")
    if p.get("convection"):
        out.append(f"  prescribed_temperature {temperatures}; convection on {plain(p['convection'])}; "
                   "other exterior faces insulated")
    else:
        out.append(f"  prescribed_temperature {temperatures}; other exterior faces insulated")
    source = p.get("heat_source_density")
    if doc._resolution is not None and "heat_source_density" in doc._resolution.coupled_inputs:
        out.append("  heat_source_density from a coupling")
    else:
        out.append("  no heat_source_density" if source is None else "  heat_source_density given")
    out += anisotropic3d.conductivity_lines(doc)
    form = (RESULT_FORMAT_NONLINEAR if p.get("radiation") or p.get("natural_convection")
            else RESULT_FORMAT_CONVECTION if p.get("convection") else RESULT_FORMAT_03)
    out.append(f"  result: {form}; layout: {FIELD_LAYOUT_03}")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=35,
    validate=validate_thermal3d, run=run_thermal3d, summary=summary_thermal3d,
    result_types=(Thermal3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for thermal.steady3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True, coupling=_coupling()))
