# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What the two axisymmetric electromagnetic kinds share: the component, boundary names and materials.

``em.eddy_current_axisymmetric`` (``simcase.em_eddy_axisymmetric``) and ``em.tm0_axisymmetric``
(``simcase.em_tm0_axisymmetric``) read a format 0.3 document with one version 1 ``axisymmetric``
component meshed by ``mesh.element_size``, the region route of ``thermal.steady2d`` on a body of
revolution: the component's (x, y) are (r, z) and the mesh is built by the stage 2 engine and meshine
(``thermal_regions.build_region_mesh_03``). A boundary name is a side of the domain other than the
symmetry axis, a ``boundary_tags`` tag, ``outer`` or an exterior boundary selection: the mesh tags its
edges under that name, which is the tag the solver receives. Materials are local records or
``"physmat:vacuum"``. See docs/packages/simcase/em_axisymmetric.md.
"""

from __future__ import annotations

from physmat.kernels import told_apart

from . import velocity_profile
from .diagnostics import DocumentError

VACUUM = "physmat:vacuum"


def refuse(message, path=None, code="E-CONTRACT"):
    """A coded refusal. An E-CONTRACT message names its own path; any other code does not repeat it."""
    if code != "E-CONTRACT" and path and message.startswith(path + ": "):
        message = message[len(path) + 2:]
    raise DocumentError(message, path=path, code=code)


def entry(doc):
    """``(name, SI entry, path)`` of the one physics entry."""
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        refuse("physics: name must be an identifier", f"physics.{name}")
    return name, p, f"physics.{name}"


def common_slots(type_name, save_fields):
    """The document-level overrides both kinds share (``simcase.slots``), data only."""
    results = {"save_fields": save_fields, "plots": False}
    reason = f"structural default of {type_name} documents"
    return [{"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results, "default_reason": reason},
            {"pattern": "results.save_fields", "kind": "override", "default": save_fields, "default_reason": reason},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": reason + " (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: the frequencies are physics values"}]


def validate_component(doc, type_name, *, void_background):
    """The format, component, mesh and geometry checks of an axisymmetric EM document. Returns its
    region hand-off (``thermal_regions.handoff_03``) and the names of its material regions."""
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        refuse(f'{type_name} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    entry(doc)
    if not doc.is_version_1:
        refuse(f"{type_name} takes a version 1 geometry block with one axisymmetric component", "geometry")
    components = doc.data["geometry"].get("components") or {}
    if len(components) != 1:
        refuse(f"geometry.components: a {type_name} document has exactly one component", "geometry.components")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    if comp.dimension != "axisymmetric":
        refuse(f"{where}.dimension: {type_name} solves a body of revolution; write \"axisymmetric\" "
               f"(got {comp.dimension!r})", f"{where}.dimension")
    region_mesh_settings_03(doc, f"a {type_name} document")
    h = handoff_03(doc)
    background = h.background.get("material")
    if background is None and not void_background:
        refuse(f"{where}.background.material: {type_name} needs a background material (a void background "
               "is not taken)", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        refuse(" ".join(dropped) + f" A {type_name} document refuses a feature that contributes no material.",
               f"{where}.features")
    mesh_controls_03(doc, h)
    names = {r["name"] for r in h.regions() if r["material"] is not None}
    if background is not None:
        names.add("background")
    if not names:
        refuse(f"{where}: no region holds a material; {type_name} needs a medium to solve in", f"{where}.features")
    _check_materials(doc, h, where)
    if doc.si["study"] != {"type": "single"}:
        refuse(f"study: {type_name} supports only {{\"type\": \"single\"}}; give several frequencies as a tagged "
               "array in the physics entry", "study.type")
    if doc.si["results"].get("plots"):
        refuse(f"results.plots: {type_name} is headless; set results.plots to false", "results.plots")
    return h, names


def _check_materials(doc, h, where):
    """Every material a region uses is ``"physmat:vacuum"`` or a local record."""
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname != VACUUM and mname not in materials:
            refuse(f"{where}: material {mname!r} is not \"{VACUUM}\" or a name of materials (the other library "
                   "materials give no constant electromagnetic properties here)", "materials", "E-MATERIAL-UNKNOWN")


def boundary_choices(h):
    """``(names a physics key may give, the symmetry axis tag or None)`` of a hand-off: the domain sides but
    the axis, the declared exterior tags (``boundary_tags``, ``outer``) and the exterior selections."""
    from .thermal_regions import boundary_names, exterior_sides
    sides = set(exterior_sides(h)[0])
    axis = "axis" if "axis" in sides else None
    tags, outside, _inside = boundary_names(h)
    return (sides - {"axis"}) | tags | outside, axis


def check_boundary_list(p, key, path, allowed, axis, *, what, interior=frozenset()):
    """Each name of the list ``p[key]`` is a boundary name of the component, once. Returns the list."""
    names = list(p.get(key) or [])
    seen = set()
    for i, name in enumerate(names):
        at = f"{path}.{key}[{i}]"
        check_boundary_name(name, at, allowed, axis, what=what, interior=interior)
        if name in seen:
            refuse(f"{at}: {name!r} is listed twice", at)
        seen.add(name)
    return names


def _border_advice(name, features) -> str:
    """How to name the border of the shape ``name`` where a boundary name is asked for; "" when there is no such shape."""
    shape = next((f for f in features if f.name == name), None)
    if shape is None:
        return ""
    return (f'. {name!r} is a shape: name its border in the component, "selections": {{"{name}_border": {{"boundary": "{name}"}}}}, '
            "and write that name here" + ("" if shape.material is None else
                                          '. A shape with a material is part of the body, and has no border to hold: draw it with "material": null'))


def check_boundary_name(name, at, allowed, axis, *, what, interior=frozenset(), features=()):
    if axis is not None and name == axis:
        refuse(f"{at}: {name!r} is the symmetry axis r = 0, which takes no boundary condition; {what} names "
               "another boundary", at)
    if name in interior:
        refuse(f"{at}: selection {name!r} holds an interface between two regions; {what} names an exterior "
               "boundary", at)
    if name not in allowed:
        refuse(f"{at}: {name!r} is not a boundary name of the component (its names: {sorted(allowed)})"
               + _border_advice(name, features), at,
               "E-SELECTION-UNKNOWN")


def interior_selections(h):
    from .thermal_regions import boundary_names
    return frozenset(boundary_names(h)[2])


def disjoint(groups, path):
    """No boundary name in two of ``groups`` ({key: [names]}): each boundary takes one condition."""
    owner = {}
    for key, names in groups.items():
        for i, name in enumerate(names):
            if name in owner:
                refuse(f"{path}.{key}[{i}]: {name!r} is also in {owner[name]}; give each boundary one condition",
                       f"{path}.{key}[{i}]")
            owner[name] = key


def material_value(doc, material, key, default):
    """The SI value of ``key`` of a region's material (``default`` for vacuum or an absent key)."""
    if material == VACUUM:
        return default
    record = (doc.si.get("materials") or {}).get(material) or {}
    return record.get(key, default)


def region_table(doc, region_materials, key, default):
    """``{region name: value}`` over the meshed regions."""
    return {region: material_value(doc, m, key, default) for region, m in region_materials.items()}


def authored_is_complex(doc, material, key):
    """True when the document writes ``materials.<material>.<key>`` as ``{re, im}``."""
    record = ((doc.data.get("materials") or {}).get(material) or {})
    return isinstance(record.get(key), dict)


def frequencies(p):
    """The physics entry's frequencies in Hz as a list (one value or a tagged array)."""
    f = p["frequency"]
    if isinstance(f, dict):                                        # {"bands": ...}, of the acoustic kinds
        from ._acoustic_bands import frequencies as band_frequencies
        return band_frequencies(p)
    return [float(v) for v in f] if isinstance(f, list) else [float(f)]


def domain_text(doc):
    """``"r a..b, z c..d (unit)"`` of the component's domain, as written."""
    d = doc.domain
    return (f"r {float(d['xmin']):g}..{float(d['xmax']):g}, z {float(d['ymin']):g}..{float(d['ymax']):g} "
            f"({doc.component.length_unit})")


def mesh(doc):
    """``(galerkin mesh in metres, {region: material}, seconds)`` of a validated document."""
    import time
    from .thermal_regions import build_region_mesh_03
    from .geometry_document import GeometryError
    start = time.perf_counter()
    try:
        out, region_materials, _tri = build_region_mesh_03(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return out, region_materials, time.perf_counter() - start


def solver_refusal(exc, path):
    """A solver ValueError as ``E-CONTRACT`` at the physics entry (the solver names the document's own
    boundary and region names, which are its mesh tags)."""
    raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc


def meeting_potentials(held):
    """``[(first name, later name)]`` of ``{name: (points, volts)}``: the names that hold a common point at different
    potentials (or concentrations), each pair in the order written. A point is anything hashable: a mesh node, or a mesh edge in 3D."""
    names = [(name, set(points), float(volts)) for name, (points, volts) in held.items()]
    return [(a, b) for k, (b, at_b, vb) in enumerate(names) for a, at_a, va in names[:k]
            if abs(va - vb) > 1e-12 * max(abs(va), abs(vb)) and not at_a.isdisjoint(at_b)]


def warn_potential_jump(doc, path, pairs, volts, grows, results,
                        advice="use a value from a boundary away from the corner"):
    """``W-POTENTIAL-JUMP`` at ``path.<later name>`` for each pair of ``meeting_potentials``. Beside the common point
    the field is the jump over (angle x distance), so ``grows`` (the charge, the current) is logarithmic in the
    element size, and the field itself goes as its inverse: ``results`` are numbers of the mesh. Nothing is refused or changed."""
    from physmat.units import Diagnostic
    for a, b in pairs:
        told = told_apart(volts[a], volts[b])
        found = Diagnostic(
            "W-POTENTIAL-JUMP", f"{path}.{b}",
            f"{a!r} ({told[0]} V) and {b!r} ({told[1]} V), {abs(volts[a] - volts[b]):.6g} V apart, meet with no "
            "gap between them: near the corner "
            f"the {grows} grows without bound as the elements shrink, so {results} are values of this mesh, not of "
            f"the problem. Leave a gap between the two boundaries, or {advice}")
        if not any(d.code == found.code and d.path == found.path and d.message == found.message
                   for d in doc.diagnostics):
            doc.diagnostics.append(found)


def warn_concentration_jump(doc, given, results):
    """``W-CONCENTRATION-JUMP`` where two boundaries fix a species at different concentrations and share a node.
    ``given`` is ``{species: {boundary: (path, nodes, mol/m^3)}}``. Beside the corner the diffusive flux is D x jump /
    (angle x distance), so what diffuses in through one boundary and out through the other (``results``) is
    logarithmic in the element size; their sum is not. One warning per pair of boundaries; nothing is refused."""
    from physmat.units import Diagnostic
    pairs = {}
    for species, held in given.items():
        for a, b in meeting_potentials({t: (nodes, c) for t, (_path, nodes, c) in held.items()}):
            told = told_apart(held[a][2], held[b][2])
            pairs.setdefault((a, b, held[b][0]), []).append(f"{species}: {told[0]} and {told[1]} mol/m^3")
    for (a, b, path), values in pairs.items():
        found = Diagnostic(
            "W-CONCENTRATION-JUMP", path,
            f"{a!r} and {b!r} fix different concentrations ({'; '.join(values)}) and meet with no gap between them: near "
            f"the corner the diffusive flux grows without bound as the elements shrink, so {results} are values of this "
            "mesh, not of the problem. Their sum and the concentration field are not affected and can be used as they "
            "are; for a value of each boundary, leave a gap between the two")
        if not any(d.code == found.code and d.path == found.path and d.message == found.message
                   for d in doc.diagnostics):
            doc.diagnostics.append(found)


def shown(doc, where):
    """The authored text of a value for the summary (an annotated value's value)."""
    value = doc.authored(where)
    if value is None:                                                # no quantity itself: a velocity profile
        found = doc.data
        for key in where.split("."):
            found = found.get(key) if isinstance(found, dict) else None
        if velocity_profile.is_profile(found):
            return velocity_profile.text(found)
    if isinstance(value, dict) and "value" in value:
        value = value["value"]
    if isinstance(value, dict) and "values" in value:                 # a tagged array
        return ", ".join(str(v) for v in value["values"]) + f" {value.get('unit', '')}".rstrip()
    return value if isinstance(value, str) else repr(value)
