# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.mhd_duct2d`` and ``flow.mhd2d``: liquid metals in a magnetic field, at low magnetic Reynolds number.

Both take one version 1 ``2d`` component, meshed by ``mesh.element_size`` and ``mesh.controls`` as ``flow.stokes2d``.

- ``flow.mhd_duct2d``: the component is the section of a straight duct and the liquid flows along z = x cross y,
  fully developed (``galerkin.mhd_duct``). A boundary is an insulating wall without slip unless a key names it.
- ``flow.mhd2d``: plane flow in the component (``galerkin.mhd``) in a uniform field that lies in the plane or is normal
  to it. A boundary without ``prescribed_velocity`` or ``traction`` is stress-free, as in the other flow documents.

The layer warning of the engine becomes a diagnostic that writes out the ``mesh.controls`` entry that is missing, where the
solved velocity shows that the mesh is too coarse for it (``velocity_recovery_share``).
See docs/packages/simcase/mhd2d.md.
"""
from __future__ import annotations

import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import _contact_currents, _mhd_contact
from . import em_axisymmetric as common
from . import flow2d, results_common
from ._shared_boundaries import refuse_contradictions
from .registry import PhysicsKind, register
from .schema import Document

DUCT = "flow.mhd_duct2d"
PLANE = "flow.mhd2d"
RESULT_FORMATS = {DUCT: f"{DUCT}-result-v1", PLANE: f"{PLANE}-result-v1"}
FIELD_LAYOUTS = {DUCT: f"{DUCT}-p2-v1", PLANE: f"{PLANE}-taylor-hood-p2p1-v1"}
LAYER_CODES = {"hartmann": "W-MHD-HARTMANN-LAYER", "side": "W-MHD-SIDE-LAYER"}
TURBULENT = "W-MHD-TURBULENT"
WALL, ENGINE = "W-MHD-WALL", "W-MHD-ENGINE"
IDLE, ALONG = "I-MHD-FIELD-IDLE", "I-MHD-FIELD-ALONG-FLOW"
#: below this share (root mean square) of the velocity across a field in the plane, the flow runs along the field
ALONG_LIMIT = 0.1
#: a net flow below this share of the largest is round-off on a wall
FLOW_FLOOR = 1e-9
#: laminar flow is not certain above the larger of REYNOLDS_LIMIT and this many Ha, both on the hydraulic diameter
REYNOLDS_PER_HARTMANN_LIMIT = 200.0
REYNOLDS_LIMIT = 2000.0
#: of the mesh.controls entry a layer warning writes: cells per layer at the wall and the growth of the size per length
CONTROL_CELLS = {"hartmann": 2.0, "side": 4.0}
CONTROL_SLOPE = 0.3
#: a layer with too few cells is told where ``velocity_recovery_share`` is above this: chosen on 341 documents, judged on others
RECOVERY_LIMIT = 0.02


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _slots(kind):
    p = "physics.*{"+kind+"}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def table(key, quantity, forms=("QS", "AV"), **extra):
        return [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra},
                q(f"{key}.*", quantity, forms)]

    def names(key):
        return [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"]},
                {"pattern": f"{p}.{key}[]", "kind": "string"}]

    vector = ("SL", "TA")
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           q("magnetic_flux_density", "magnetic_flux_density", vector, required=True),
           *table("wall_sheet_conductance", "wall_sheet_conductance"),
           *table("prescribed_electric_potential", "prescribed_electric_potential"),
           {"pattern": f"{p}.floating_electrodes", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.floating_electrodes[]", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.floating_electrodes[][]", "kind": "string"}]
    if kind != PLANE:
        out += [q("pressure_gradient", "pressure_gradient"), q("volumetric_flow_rate", "volumetric_flow_rate"),
                *names("velocity_symmetry"), *names("solid_regions")]
    else:
        out += [{"pattern": f"{p}.inertia", "kind": "bool", "required": True},
                *table("prescribed_velocity", "velocity", vector, required=True),
                *table("traction", "traction", vector),
                q("body_force_density", "body_force_density", vector, default=None,
                  default_reason="absent: no body force (no value is assumed)"),
                q("spanwise_electric_field", "spanwise_electric_field", default=None,
                  default_reason="absent: the field for which no net current flows out of the plane")]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none",
                "reads": {kind: ["dynamic_viscosity", "electrical_conductivity", "mass_density"]}})
    return tuple(out+common.common_slots("flow", True))


def _refuse_03(kind):
    def refuse(tree):
        g = tree.get("geometry") if isinstance(tree, dict) else None
        comps = g.get("components") if isinstance(g, dict) else None
        if not isinstance(comps, dict) or len(comps) != 1:
            return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component of dimension 2d")
        (cname, comp), = comps.items()
        if not isinstance(comp, dict) or comp.get("dimension") != "2d":
            return (f"geometry.components.{cname}.dimension",
                    f"{kind} takes a 2d component; axisymmetric and 3d components are not supported")
        return None
    return refuse


# ----------------------------------------------------------------------------- validation

def _note(doc, code, where, message):
    from physmat.units import Diagnostic
    if not any((d.code, d.path, d.message) == (code, where, message) for d in doc.diagnostics):
        doc.diagnostics.append(Diagnostic(code, where, message))


def _vector(p, key, path, size):
    value = [float(v) for v in p[key]]
    if len(value) != size:
        _refuse(f"{path}.{key}: a vector of {size} entries ({'[Bx, By, Bz]' if size == 3 else '[Bx, By]'})",
                f"{path}.{key}", "E-VALUE-FORM")
    return value


def _hand_off(doc, kind):
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    where = f"geometry.components.{doc.component.name}"
    region_mesh_settings_03(doc, f"a {kind} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {kind} needs a background material; an obstacle or a hole is a void "
                "feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped)+f" A {kind} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    return h


def _region_materials(h):
    out = {"background": h.background["material"]}
    out.update({r["name"]: r["material"] for r in h.regions() if r["material"] is not None})
    return out


def _check_materials(doc, h, kind, p, path, needed=("electrical_conductivity",)):
    from .thermal_regions import region_materials_table_03
    region_materials_table_03(doc, h, needed, kind, "flow and electric properties")
    regions, materials = _region_materials(h), doc.si["materials"]
    solid = list(p.get("solid_regions") or [])
    for i, name in enumerate(solid):
        at = f"{path}.solid_regions[{i}]"
        if name not in regions:
            _refuse(f"{at}: {name!r} is not a region (the regions: {sorted(regions)})", at, "E-SELECTION-UNKNOWN")
        if name in solid[:i]:
            _refuse(f"{at}: {name!r} is listed twice", at)
    liquid = [r for r in regions if r not in solid]
    if not liquid:
        _refuse(f"{path}.solid_regions: no region is left for the liquid", f"{path}.solid_regions")
    for region, mname in regions.items():
        m, where = materials[mname], f"materials.{mname}"
        if isinstance(m["electrical_conductivity"], dict):
            _refuse(f"{where}.electrical_conductivity: {kind} takes a constant", f"{where}.electrical_conductivity")
        if not float(m["electrical_conductivity"]) > 0:
            _refuse(f"{where}.electrical_conductivity: must be > 0", f"{where}.electrical_conductivity", "E-DOMAIN")
        if region in solid:
            if "dynamic_viscosity" in m:
                _refuse(f"{where}.dynamic_viscosity: region {region!r} is in solid_regions and does not flow; give the "
                        "wall a material without dynamic_viscosity", f"{where}.dynamic_viscosity")
            continue
        if "dynamic_viscosity" not in m:
            hint = "" if kind == PLANE else "; a wall region is listed in solid_regions"
            _refuse(f"{where}.dynamic_viscosity: required by {kind} for the liquid region {region!r}{hint}",
                    f"{where}.dynamic_viscosity", "E-PROPERTY-MISSING")
        for key in ("dynamic_viscosity", "mass_density"):
            if key in m and not float(m[key]) > 0:
                _refuse(f"{where}.{key}: must be > 0", f"{where}.{key}", "E-DOMAIN")
    with_density = [r for r in liquid if "mass_density" in materials[regions[r]]]
    first = {True: None, False: None}
    for r in liquid:
        first[r in with_density] = first[r in with_density] or f"materials.{regions[r]}.mass_density"
    if kind == PLANE and p["inertia"] and first[False]:
        _refuse(f"{first[False]}: required with \"inertia\": true", first[False], "E-PROPERTY-MISSING")
    if kind == PLANE and not p["inertia"] and first[True]:
        _refuse(f"{first[True]}: \"inertia\": false leaves the density out of the flow; remove one of the two",
                first[True])
    if kind != PLANE and first[True] and first[False]:
        _refuse(f"{first[False]}: give mass_density for every liquid region or for none (it is read for the Reynolds "
                "number and the friction factor)", first[False], "E-PROPERTY-MISSING")


def _check_electric(p, path, allowed, axis, interior):
    owner = {}

    def claim(name, key, at):
        common.check_boundary_name(name, at, allowed, axis, what=key, interior=interior)
        if name in owner:
            _refuse(f"{at}: {name!r} is also in {owner[name]}; give each boundary one electric condition", at)
        owner[name] = key

    for key in ("wall_sheet_conductance", "prescribed_electric_potential"):
        for name in p.get(key) or {}:
            claim(name, key, f"{path}.{key}.{name}")
    for name, value in (p.get("wall_sheet_conductance") or {}).items():
        if not float(value) >= 0:
            at = f"{path}.wall_sheet_conductance.{name}"
            _refuse(f"{at}: must not be negative (0 S insulates)", at, "E-DOMAIN")
    for i, group in enumerate(p.get("floating_electrodes") or []):
        at = f"{path}.floating_electrodes[{i}]"
        if not group:
            _refuse(f"{at}: an empty group; list the boundaries of one floating conductor", at)
        for j, name in enumerate(group):
            claim(name, "floating_electrodes", f"{at}[{j}]")


def _check_duct(p, path, allowed, axis, interior):
    _vector(p, "magnetic_flux_density", path, 2)
    given = [k for k in ("pressure_gradient", "volumetric_flow_rate") if p.get(k) is not None]
    if not given:
        _refuse(f"{path}.pressure_gradient: give pressure_gradient (-dp/dz, positive along z = x cross y) or "
                "volumetric_flow_rate", f"{path}.pressure_gradient", "E-KEY-MISSING")
    if len(given) == 2:
        _refuse(f"{path}.volumetric_flow_rate: give pressure_gradient or volumetric_flow_rate, not both",
                f"{path}.volumetric_flow_rate")
    sides = common.check_boundary_list(p, "velocity_symmetry", path, allowed, axis, what="velocity_symmetry",
                                       interior=interior)
    for i, name in enumerate(sides):
        if name in (p.get("wall_sheet_conductance") or {}):
            at = f"{path}.velocity_symmetry[{i}]"
            _refuse(f"{at}: {name!r} is also in wall_sheet_conductance; a symmetry side is not a wall", at)


def _check_plane(doc, name, p, path, h, allowed, axis, interior):
    field = _vector(p, "magnetic_flux_density", path, 3)
    in_plane, normal = any(field[:2]), bool(field[2])
    at = f"{path}.magnetic_flux_density"
    if in_plane and normal:
        _refuse(f"{at}: the field lies in the plane (Bz = 0) or is normal to it (Bx = By = 0); with both, the current "
                "pushes the liquid out of the plane", at)
    if normal and p.get("spanwise_electric_field") is not None:
        at = f"{path}.spanwise_electric_field"
        _refuse(f"{at}: belongs to a field in the plane, whose current flows out of the plane", at)
    for key in ("prescribed_electric_potential", "floating_electrodes"):
        if in_plane and p.get(key):
            _refuse(f"{path}.{key}: belongs to a field normal to the plane; with the field in the plane the current "
                    "flows out of the plane and spanwise_electric_field replaces it", f"{path}.{key}")
    owner = {}
    for key in flow2d.BOUNDARY_KEYS:
        for bname, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, axis, what=key, interior=interior)
            if bname in owner:
                _refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key
            if len(value) != 2:
                _refuse(f"{at}: {key} is a global vector of two entries [x, y]", at, "E-VALUE-FORM")
    if not p.get("prescribed_velocity"):
        _refuse(f"{path}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall is [0, 0] "
                "m/s)", f"{path}.prescribed_velocity", "E-KEY-MISSING")
    if p.get("body_force_density") is not None and len(p["body_force_density"]) != 2:
        _refuse(f"{path}.body_force_density: a global vector of two entries [x, y]", f"{path}.body_force_density",
                "E-VALUE-FORM")
    if normal and _no_circuit(p):
        _note_idle(doc, path)
    from .thermal_regions import boundary_names, exterior_sides
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    for side in [s for s in exterior_sides(h)[1] if s != axis]+tags:
        if side not in owner:
            _note(doc, "I-DEFAULT-BOUNDARY", f"physics.{name}.traction.{side}",
                  f"boundary {side!r} has no condition: it is stress-free (traction 0 Pa), so liquid may cross it; "
                  "give a wall prescribed_velocity [0, 0] m/s")


def _note_idle(doc, path):
    _note(doc, IDLE, f"{path}.magnetic_flux_density",
          "this field does nothing here: it is normal to the plane and no electric circuit is closed, so a potential "
          "builds up that stops every current. The flow is the one without a field at any Hartmann number; a field of "
          "0 T gives it without the mesh error of the cancelling forces. Conducting walls (wall_sheet_conductance) and "
          "electrodes on one wall do not close the circuit; electrodes on both sides of the flow do: "
          "floating_electrodes that join two walls, or a prescribed_electric_potential on each")


def _no_circuit(p, mesh=None) -> bool:
    """Whether a field normal to the plane drives no current, whatever the flow.

    With u = curl(psi) the potential B psi cancels u x B everywhere. It meets the condition of an insulating boundary,
    and that of a thin wall or an electrode in one piece at rest too, on which psi and so the potential are constant.
    An electrode in several pieces, several at given potentials, or a conducting boundary that liquid crosses or that
    moves can close a circuit. Whether an electrode is in one piece shows on the ``mesh`` alone: without one, any
    electrode may close a circuit.
    """
    given, floating = p.get("prescribed_electric_potential") or {}, p.get("floating_electrodes") or []
    if mesh is None and (given or floating):
        return False
    at_rest = {tag for tag, u in p["prescribed_velocity"].items() if not any(float(v) for v in u)}
    walls = [tag for tag, s in (p.get("wall_sheet_conductance") or {}).items() if float(s) != 0]
    electrodes = [*floating, *([list(given)] if given else [])]
    return (all(tag in at_rest for tag in [*walls, *sum(map(list, electrodes), [])])
            and len({float(v) for v in given.values()}) <= 1
            and all(_in_one_piece(mesh, group) for group in electrodes))


def _in_one_piece(mesh, tags) -> bool:
    from scipy.sparse import coo_array
    from scipy.sparse.csgraph import connected_components
    ends = np.unique(np.concatenate([np.asarray(mesh.boundary_edges[tag]) for tag in tags]), return_inverse=True)
    a, b = ends[1].reshape(-1, 2).T
    size = len(ends[0])
    return connected_components(coo_array((np.ones(len(a)), (a, b)), shape=(size, size)), directed=False)[0] == 1


def validate(doc) -> None:
    if doc.si is None:
        _refuse('MHD flow reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    kind = p["type"]
    if not doc.is_version_1:
        _refuse(f"{kind} takes a version 1 geometry block with one 2d component", "geometry")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} is steady; it takes {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")
    h = _hand_off(doc, kind)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    if kind == DUCT:
        _check_duct(p, path, allowed, axis, interior)
    else:
        _check_plane(doc, name, p, path, h, allowed, axis, interior)
    _check_electric(p, path, allowed, axis, interior)
    _check_materials(doc, h, kind, p, path)


# ----------------------------------------------------------------------------- solving

def _named_boundaries(p):
    """Every (key path, boundary) of a physics entry."""
    for key in ("wall_sheet_conductance", "prescribed_electric_potential", *flow2d.BOUNDARY_KEYS):
        for name in p.get(key) or {}:
            yield f"{key}.{name}", name
    for i, name in enumerate(p.get("velocity_symmetry") or []):
        yield f"velocity_symmetry[{i}]", name
    for i, group in enumerate(p.get("floating_electrodes") or []):
        for j, name in enumerate(group):
            yield f"floating_electrodes[{i}][{j}]", name


def _check_mesh(doc, mesh):
    """What needs the mesh: edges on every named boundary, and one electric condition on each edge."""
    _name, p, path = common.entry(doc)
    electric = {}
    solid = np.isin(np.asarray(mesh.regions), [k for k, r in enumerate(mesh.region_names)
                                               if r in (p.get("solid_regions") or [])])
    dry = {tuple(sorted(e)) for t in np.asarray(mesh.triangles)[solid].tolist()
           for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))}
    for key, name in _named_boundaries(p):
        at = f"{path}.{key}"
        if name not in mesh.boundary_edges:
            _refuse(f"{at}: no mesh edge lies on {name!r}", at, "E-SELECTION-UNKNOWN")
        if key.startswith("velocity_symmetry") and all(
                tuple(sorted(e)) in dry for e in np.asarray(mesh.boundary_edges[name]).reshape(-1, 2).tolist()):
            _refuse(f"{at}: {name!r} touches solid regions only, which have no velocity", at)
        if key.startswith((*flow2d.BOUNDARY_KEYS, "velocity_symmetry")):
            continue
        for edge in np.sort(np.asarray(mesh.boundary_edges[name]).reshape(-1, 2), axis=1).tolist():
            other = electric.setdefault(tuple(edge), name)
            if other != name:
                _refuse(f"{at}: {name!r} and {other!r} share an edge; each part of the boundary takes one electric "
                        "condition", at)


def solver_arguments(doc, mesh, region_materials):
    """``(keyword arguments of the engine, corner points taken)`` in SI."""
    _name, p, path = common.entry(doc)
    materials = doc.si["materials"]
    solid = set(p.get("solid_regions") or [])

    def table(key, regions):
        return {r: float(materials[region_materials[r]][key]) for r in regions}
    liquid = [r for r in region_materials if r not in solid]
    out = {"dynamic_viscosity": table("dynamic_viscosity", liquid),
           "electrical_conductivity": table("electrical_conductivity", region_materials),
           "magnetic_flux_density": tuple(float(v) for v in p["magnetic_flux_density"])}
    density = None
    if all("mass_density" in materials[region_materials[r]] for r in liquid):
        density = table("mass_density", liquid)
    for key in ("wall_sheet_conductance", "prescribed_electric_potential"):
        if p.get(key):
            out[key] = {tag: float(v) for tag, v in p[key].items()}
    if p.get("floating_electrodes"):
        out["floating_electrodes"] = tuple(tuple(group) for group in p["floating_electrodes"])
    if p["type"] != PLANE:
        for key in ("pressure_gradient", "volumetric_flow_rate"):
            if p.get(key) is not None:
                out[key] = float(p[key])
        if density:
            weights = np.bincount(np.asarray(mesh.regions), mesh.areas(), len(mesh.region_names))
            area = {r: weights[list(mesh.region_names).index(r)] for r in liquid}
            out["mass_density"] = (density[liquid[0]] if len(set(density.values())) == 1 else
                                   sum(density[r]*area[r] for r in liquid)/sum(area.values()))
        if p.get("velocity_symmetry"):
            out["velocity_symmetry"] = tuple(p["velocity_symmetry"])
        if solid:
            out["solid_regions"] = tuple(p["solid_regions"])
        return out, {}
    velocities = flow2d.document_velocities(doc, mesh)
    refuse_contradictions(mesh.boundary_edges.__getitem__, velocities, f"{path}.prescribed_velocity")
    prescribed, taken, _flow = flow2d.boundary_values(mesh, velocities)
    out.update(mass_density=density if p["inertia"] else 0.0, prescribed_velocity=prescribed)
    if p.get("traction"):
        out["traction"] = {tag: tuple(float(c) for c in v) for tag, v in p["traction"].items()}
    if p.get("body_force_density") is not None:
        out["body_force_density"] = tuple(float(c) for c in p["body_force_density"])
    if p.get("spanwise_electric_field") is not None:
        out["spanwise_electric_field"] = float(p["spanwise_electric_field"])
    return out, taken


def mhd2d_mesh(doc):
    """``(mesh, {region: material})`` of a document: the region mesh of ``run``, before ``flow.mhd2d`` splits its
    corner triangles."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = common.mesh(doc)
    _check_mesh(doc, mesh)
    return mesh, region_materials


def _liquid_means(mesh, kwargs):
    """Area means of the viscosity and the conductivity over the liquid."""
    names, area = list(mesh.region_names), np.bincount(np.asarray(mesh.regions), mesh.areas(), len(mesh.region_names))
    liquid = kwargs["dynamic_viscosity"]
    total = sum(area[names.index(r)] for r in liquid)
    return tuple(sum(kwargs[key][r]*area[names.index(r)] for r in liquid)/total
                 for key in ("dynamic_viscosity", "electrical_conductivity"))


INTERFACE = "interface with "


def layer_control(doc, layer, tag, thickness):
    """The ``mesh.controls`` entry that resolves a ``layer`` ("hartmann" or "side") of this ``thickness`` in m.

    ``tag`` is the engine's name of the wall: a boundary, or the interface with a solid region. The edges get the
    height that the layer rule asks of the cells, a fraction of the layer at the wall, and grow by ``CONTROL_SLOPE``
    per length up to ``element_size``.
    """
    select = tag
    if tag.startswith(INTERFACE):
        solid = common.entry(doc)[1].get("solid_regions") or []
        liquid = [r for r in _region_materials(_hand_off(doc, DUCT)) if r not in solid]
        select = {"between": [tag[len(INTERFACE):], liquid[0] if len(liquid) == 1 else {"any": liquid}]}
    near = float(f"{thickness/CONTROL_CELLS[layer]:.2g}")
    far = max(float(doc.si["mesh"]["element_size"]), near)
    return {"select": select, "near": f"{near*1e3:.6g} mm", "far": f"{far*1e3:.6g} mm",
            "refinement_distance": f"{max(far-near, near)/CONTROL_SLOPE*1e3:.3g} mm"}


def velocity_recovery_share(mesh, edges, velocity, liquid):
    """int |grad u - its average|^2 / int |grad u|^2 over the ``liquid`` (T,) triangles of a P2 field (N + E, ...).

    The gradient is linear in each triangle and jumps between them; averaged at the vertices by area it is continuous and,
    where the field is smooth, closer to the exact one (Zienkiewicz and Zhu 1987). 0 for a liquid at rest.
    """
    points, triangles, edges = np.asarray(mesh.nodes), np.asarray(mesh.triangles)[liquid], np.sort(edges, axis=1)
    count, key = len(points), lambda pairs: pairs[..., 0]*len(points)+pairs[..., 1]
    order = np.argsort(key(edges))
    sides = np.sort(np.stack([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]], axis=1), axis=2)
    middles = count+order[np.searchsorted(key(edges), key(sides), sorter=order)]
    values = np.asarray(velocity, dtype=float).reshape(len(velocity), -1)
    corner, middle = values[triangles], values[middles]
    a, b = (points[triangles[:, k]]-points[triangles[:, 0]] for k in (1, 2))
    twice = a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0]
    g1, g2 = (np.stack(c, axis=1)/twice[:, None] for c in ((b[:, 1], -b[:, 0]), (-a[:, 1], a[:, 0])))
    slopes = np.stack([-g1-g2, g1, g2], axis=1)                          # (T, 3, 2) of the barycentric coordinates
    gradient = np.repeat(-np.einsum("tkd,tkc->tcd", slopes, corner)[:, None], 3, axis=1)      # at the three corners
    for v in range(3):
        after, before = (v+1) % 3, (v+2) % 3
        gradient[:, v] += 4*(np.einsum("td,tc->tcd", slopes[:, v], corner[:, v])
                             + np.einsum("td,tc->tcd", slopes[:, after], middle[:, v])
                             + np.einsum("td,tc->tcd", slopes[:, before], middle[:, before]))
    area = np.abs(twice)/2
    total, weight = np.zeros((count, *gradient.shape[2:])), np.zeros(count)
    for v in range(3):
        np.add.at(total, triangles[:, v], area[:, None, None]*gradient[:, v])
        np.add.at(weight, triangles[:, v], area)
    rest = gradient-(total/np.where(weight > 0, weight, 1.0)[:, None, None])[triangles]
    mass = (np.ones((3, 3))+np.eye(3))/12

    def energy(field):
        return float(np.einsum("t,vw,tvcd,twcd->", area, mass, field, field, optimize=True))
    size = energy(gradient)
    return energy(rest)/size if size > 0 else 0.0


def _recovery_share(mesh, solved, kwargs):
    names = np.array([name not in kwargs.get("solid_regions", ()) for name in mesh.region_names])
    velocity = solved.axial_velocity if hasattr(solved, "axial_velocity") else solved.velocity
    return velocity_recovery_share(mesh, solved.edges, velocity, names[np.asarray(mesh.regions)])


def _diagnose(doc, path, caught, engine, spoils="", share=None):
    """Every warning of the solve as a diagnostic of the document; only notices to developers are passed on.

    ``spoils`` is what a coarse layer makes wrong besides the flow; ``share`` the ``velocity_recovery_share`` of the solution, None where
    the solve failed."""
    import json
    for w in caught:
        m = w.message
        if isinstance(m, engine.MhdLayerWarning):
            if share is not None and not share > RECOVERY_LIMIT:
                continue
            text = str(m).split("; make the cells")[0]
            entry = json.dumps(layer_control(doc, m.layer, m.tag, m.thickness))
            _note(doc, LAYER_CODES[m.layer], path, f"{text}{spoils}; add to mesh.controls: {entry}")
        elif isinstance(m, getattr(engine, "MhdWallWarning", ())):
            _note(doc, WALL, f"{path}.wall_sheet_conductance.{m.tag}", str(m))
        elif isinstance(m, (DeprecationWarning, PendingDeprecationWarning, FutureWarning, ResourceWarning)):
            warnings.warn_explicit(m, w.category, w.filename, w.lineno)
        else:
            _note(doc, ENGINE, path, str(m))


def _caution(doc, path, solved, mesh, kwargs):
    """``W-MHD-TURBULENT`` of a duct whose density is known."""
    if solved.mass_density is None:
        return
    reynolds = solved.reynolds_number()
    mu, sigma = _liquid_means(mesh, kwargs)
    hartmann = float(np.hypot(*kwargs["magnetic_flux_density"]))*solved.hydraulic_diameter*np.sqrt(sigma/mu)
    if REYNOLDS_PER_HARTMANN_LIMIT*hartmann <= REYNOLDS_LIMIT:
        if reynolds > REYNOLDS_LIMIT:
            _note(doc, TURBULENT, path, "laminar flow is not certain above a Reynolds number of about "
                  f"{REYNOLDS_LIMIT:g} in a field this weak; this duct has {reynolds:.4g}, on its hydraulic diameter")
    elif reynolds > REYNOLDS_PER_HARTMANN_LIMIT*hartmann:
        _note(doc, TURBULENT, path, "laminar flow is not certain above Re/Ha of about "
              f"{REYNOLDS_PER_HARTMANN_LIMIT:g} (insulating ducts: transition between 200 and 500, Smolentsev et al. "
              f"2015); this duct has {reynolds/hartmann:.4g}, both numbers on its hydraulic diameter. Flow between "
              "conducting walls may become unstable far earlier")


def _flag_flow(doc, path, mesh, solved):
    """``W-PRESCRIBED-FLOW`` of a boundary whose solved flow rate is off its prescribed one, as in ``flow2d``."""
    flow = flow2d.boundary_values(mesh, flow2d.document_velocities(doc, mesh))[2]
    for tag, asked in flow.items():
        actual, requested = float(solved.volumetric_flow_rate_per_depth[tag]), asked["requested"]
        off = actual/requested-1
        if abs(off) > flow2d.FLOW_RATE_LIMIT:
            _note(doc, "W-PRESCRIBED-FLOW", f"{path}.prescribed_velocity.{tag}",
                  f"the solved flow rate through {tag!r} is {actual:.6g} m^2/s, {100*abs(off):.3g} % "
                  f"{'below' if off < 0 else 'above'} the {requested:.6g} m^2/s of its prescribed velocity: a corner "
                  "point keeps another name's velocity and the boundary has too few elements to make up for it; use a "
                  "smaller element_size")


def _flag_field_along_flow(doc, path, result):
    """``I-MHD-FIELD-ALONG-FLOW``: the Hartmann number uses a length along the flow and measures no brake."""
    share = result.velocity_share_across_field()
    if share is not None and share < ALONG_LIMIT:
        _note(doc, ALONG, f"{path}.magnetic_flux_density",
              f"the flow runs along the field ({100*share:.2g} % of the velocity is across it, root mean square), and "
              "a field brakes only the velocity across it. The Hartmann number uses half the extent along the field, "
              f"{result.hartmann_length():.4g} m, which is a length along the flow here and not across it: do not "
              "read it as the strength of a brake")


def solve(doc, mesh, region_materials):
    """``(engine result, keyword arguments, corner points taken, mesh solved on, split triangles)``."""
    _name, p, path = common.entry(doc)
    split = 0
    if p["type"] == DUCT:
        from galerkin import mhd_duct as engine
        call, failure = engine.solve_mhd_duct, ()
    else:
        from galerkin import mhd as engine
        call, failure = engine.solve_mhd_flow, (engine.MhdConvergenceError,)
        mesh, split = flow2d.split_corner_triangles(mesh, list(p["prescribed_velocity"]))
    kwargs, taken = solver_arguments(doc, mesh, region_materials)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solved = refused = None
        try:
            solved = call(mesh, **kwargs)
        except (*failure, ValueError) as exc:
            refused = exc
    share = None if solved is None else _recovery_share(mesh, solved, kwargs)
    _diagnose(doc, path, caught, engine, share=share)                        # of a failed solve too
    if isinstance(refused, failure):
        _refuse(f"{path}: {refused} ({len(refused.history)} steps)", path, "E-DOMAIN")
    if refused is not None:
        common.solver_refusal(refused, path)
    if p["type"] == DUCT:
        _caution(doc, path, solved, mesh, kwargs)
        _contact_currents.flag_duct(doc, mesh, kwargs, solved)
    else:
        _flag_flow(doc, path, mesh, solved)
        _mhd_contact.flag(doc, mesh, kwargs, solved)
    return solved, kwargs, taken, mesh, split


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _check_mesh(doc, mesh)
    _name, p, path = common.entry(doc)
    if p["type"] == PLANE and any(p["magnetic_flux_density"][2:]) and _no_circuit(p, mesh):
        _note_idle(doc, path)
    start = time.perf_counter()
    solved, kwargs, taken, mesh, split = solve(doc, mesh, region_materials)
    _name, p, path = common.entry(doc)
    note = flow2d.velocity_jump_note(taken, p.get("prescribed_velocity") or {}, f"{path}.prescribed_velocity")
    if note is not None and not getattr(solved, "is_duct", False):
        _note(doc, note.code, note.path, note.message)
    result = MhdRunResult(doc, mesh, region_materials, kwargs, taken, solved,
                          {"mesh": mesh_seconds, "solve": time.perf_counter()-start}, [], split)
    if not result.is_duct:
        _flag_field_along_flow(doc, common.entry(doc)[2], result)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class MhdRunResult:
    """A result in SI: ``solved`` is the engine's result. ``flow.mhd_duct2d`` is per metre of duct, ``flow.mhd2d``
    per metre of depth."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    corner_points_taken_from: dict
    solved: object
    timings: dict
    log: list
    split_corner_triangles: int = 0

    @property
    def physics_type(self) -> str:
        return common.entry(self.doc)[1]["type"]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.physics_type]

    @property
    def is_duct(self) -> bool:
        return self.physics_type != PLANE

    def hartmann_number(self) -> float:
        """The engine's for a duct. For plane flow |B| H sqrt(sigma/mu), H half the extent of the plane along the
        field, or half its shorter side for a field normal to it."""
        if self.is_duct:
            return float(self.solved.hartmann_number)
        field = np.array(self.solver_arguments["magnetic_flux_density"])
        size, nodes = float(np.linalg.norm(field)), np.asarray(self.mesh.nodes)
        if size == 0:
            return 0.0
        extent = np.ptp(nodes, axis=0).min() if field[2] else np.ptp(nodes@field[:2])/size
        mu, sigma = _liquid_means(self.mesh, self.solver_arguments)
        return float(size*extent/2*np.sqrt(sigma/mu))

    def hartmann_length(self) -> float | None:
        """The length H of the Hartmann number in m; None without a field."""
        size = float(np.linalg.norm(self.solver_arguments["magnetic_flux_density"]))
        if size == 0:
            return None
        mu, sigma = _liquid_means(self.mesh, self.solver_arguments)
        return self.hartmann_number()/float(size*np.sqrt(sigma/mu))

    def velocity_share_across_field(self) -> float | None:
        """Plane flow: root mean square velocity across a field in the plane over that of the whole velocity (by its
        values at the nodes, area weighted). None for a duct, a field normal to the plane, no field and no flow."""
        if self.is_duct:
            return None
        field, triangles = np.array(self.solver_arguments["magnetic_flux_density"]), np.asarray(self.mesh.triangles)
        u, area = np.asarray(self.solved.velocity)[triangles], self.mesh.areas()
        total = float(area@np.sum(u**2, axis=(1, 2)))
        if field[2] or not field.any() or total == 0:
            return None
        across = (u[..., 0]*field[1]-u[..., 1]*field[0])/np.linalg.norm(field)
        return float(np.sqrt(area@np.sum(across**2, axis=1)/total))

    def mean_pressure(self) -> dict:
        """Plane flow: {boundary: mean pressure in Pa along it} for the boundaries that carry a net flow."""
        flows = self.solved.volumetric_flow_rate_per_depth
        floor = FLOW_FLOOR*max((abs(float(v)) for v in flows.values()), default=0.0)
        nodes, pressure, out = np.asarray(self.mesh.nodes), np.asarray(self.solved.pressure), {}
        for tag, flow in flows.items():
            if abs(float(flow)) > floor:
                ends = np.asarray(self.mesh.boundary_edges[tag])
                length = np.linalg.norm(nodes[ends[:, 1]]-nodes[ends[:, 0]], axis=1)
                out[tag] = float(length@pressure[ends].mean(axis=1)/length.sum())
        return out

    def velocity_jumps(self) -> list:
        """The flow boundaries of :meth:`mean_pressure` with a prescribed velocity that is another one at a shared
        corner (an inlet beside a wall). The pressure there goes as one over the distance to the corner, so the mean
        along the boundary has no limit as the mesh is refined."""
        given = common.entry(self.doc)[1]["prescribed_velocity"]
        pairs = [(a, b) for a, owners in self.corner_points_taken_from.items() for b in owners]
        jumps = {t for a, b in pairs if [float(v) for v in given[a]] != [float(v) for v in given[b]] for t in (a, b)}
        return [t for t in self.mean_pressure() if t in jumps]

    def pressure_drop(self) -> float | None:
        """Plane flow: mean pressure of the inflow boundaries minus that of the outflow boundaries, weighted by their
        flow rates; None where no boundary carries a net flow."""
        flows, means = self.solved.volumetric_flow_rate_per_depth, []
        pressure = self.mean_pressure()
        for sign in (-1, 1):
            group = {t: abs(float(flows[t])) for t in pressure if sign*float(flows[t]) > 0}
            if not group:
                return None
            means.append(sum(q*pressure[t] for t, q in group.items())/sum(group.values()))
        return means[0]-means[1]

    def power_imbalance(self) -> float:
        s = self.solved
        if not self.is_duct:
            return float(s.power_imbalance)
        terms = (s.pressure_gradient*s.volumetric_flow_rate, s.inward_electric_power_per_depth,
                 -s.viscous_dissipation_per_depth, -s.joule_power_per_depth, -s.wall_joule_power_per_depth)
        largest = max(map(abs, terms))
        return abs(sum(terms))/largest if largest > 0 else 0.0

    def arrays(self) -> dict:
        s = self.solved
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "edges": np.asarray(s.edges, dtype=np.int64), "current_density": np.asarray(s.current_density),
               "electric_potential": np.asarray(s.electric_potential)}
        if self.is_duct:
            out.update(axial_velocity=np.asarray(s.axial_velocity), wall_edges=np.asarray(s.wall_edges, dtype=np.int64),
                       wall_sheet_current_density=np.asarray(s.wall_sheet_current_density))
        else:
            out.update(velocity=np.asarray(s.velocity), pressure=np.asarray(s.pressure))
        return out

    def _flow_specs(self) -> dict:
        p2, components = "p2_nodes_then_edge_midpoints", ["x", "y"]
        a = self.arrays()
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "components": components},
                 "triangles": {"quantity": None, "location": "triangle_connectivity"},
                 "triangle_regions": {"quantity": None, "location": "triangles"},
                 "edges": {"quantity": None, "location": "edge_connectivity"},
                 "current_density": {"quantity": "current_density", "location": "triangles",
                                     "components": components if self.is_duct else ["x", "y", "z"]},
                 "electric_potential": {"quantity": "electric_potential",
                                        "location": p2 if self.is_duct else "triangles"},
                 "axial_velocity": {"quantity": "axial_velocity", "location": p2},
                 "wall_edges": {"quantity": None, "location": "edge_connectivity"},
                 "wall_sheet_current_density": {"quantity": "wall_sheet_current_density", "location": "wall_edges"},
                 "velocity": {"quantity": "velocity", "location": p2, "components": components},
                 "pressure": {"quantity": "pressure", "location": "nodes"}}
        return {name: {**specs[name], "shape": list(a[name].shape)} for name in a if name in specs}

    def field_specs(self) -> dict:
        return self._flow_specs()

    def result_lines(self) -> list:
        s, length = self.solved, self.hartmann_length()
        normal = any(self.solver_arguments["magnetic_flux_density"][2:])            # to the plane; no duct has it
        where = "half the shorter side of the plane" if normal else "half the extent along the field"
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles, {len(s.edges)} edges; "
                 f"Hartmann number {self.hartmann_number():.6g}"+(
                     "" if length is None else f" on a length of {length:.6g} m ({where})")]
        if self.is_duct:
            lines.append(f"pressure gradient {s.pressure_gradient:.8g} Pa/m, flow rate "
                         f"{s.volumetric_flow_rate:.8g} m^3/s, mean velocity {s.mean_axial_velocity:.8g} m/s")
            if s.mass_density is not None and s.mean_axial_velocity != 0:
                lines.append(f"Reynolds number {s.reynolds_number():.6g}, Darcy friction factor "
                             f"{s.friction_factor():.6g}")
        else:
            lines.append("outward volumetric flow rate: "+", ".join(
                f"{tag} {float(v):.8g} m^2/s" for tag, v in s.volumetric_flow_rate_per_depth.items()))
            means, drop = self.mean_pressure(), self.pressure_drop()
            if means:
                lines.append("mean pressure: "+", ".join(f"{tag} {v:.8g} Pa" for tag, v in means.items())+(
                    "" if drop is None else f"; pressure drop {drop:.8g} Pa"))
            jumps = self.velocity_jumps()
            if jumps:
                lines.append(f"the mean pressure at {', '.join(jumps)}, and so the pressure drop, does not "
                             "converge as the mesh is refined: the prescribed velocity jumps at a corner; take a "
                             "pressure gradient from the pressure of fields.npz away from it")
            lines.append(f"{s.iteration_count} iteration steps; spanwise electric field "
                         f"{s.spanwise_electric_field:.8g} V/m")
        lines.append(f"viscous {s.viscous_dissipation_per_depth:.6g} W/m, Joule {s.joule_power_per_depth:.6g} W/m, "
                     f"walls {s.wall_joule_power_per_depth:.6g} W/m, from the electrodes "
                     f"{s.inward_electric_power_per_depth:.6g} W/m; relative imbalance {self.power_imbalance():.2g}")
        lines += [f"{d.code} {d.path}: {d.message}" for d in self.doc.diagnostics if d.code.startswith("W-MHD")]
        return lines

    def summary(self) -> dict:
        vo = results_common.value_object
        doc, s, kwargs, length = self.doc, self.solved, self.solver_arguments, self.hartmann_length()
        name, _p, _path = common.entry(doc)
        regions, names = np.asarray(self.mesh.regions), list(self.mesh.region_names)
        solid = set(kwargs.get("solid_regions", ()))
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": self.physics_type,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian", "region_names": names,
               "regions": {r: {"material": self.region_materials[r], "solid": r in solid,
                               "triangles": int(np.sum(regions == i))} for i, r in enumerate(names)},
               "mesh": {"nodes": len(self.mesh.nodes), "triangles": len(self.mesh.triangles), "edges": len(s.edges),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "hartmann_number": vo(self.hartmann_number(), "hartmann_number"),
               "hartmann_length": None if length is None else vo(length, "length"),
               "hartmann_layer_cells": {k: float(v) for k, v in s.hartmann_layer_cells.items()},
               "side_layer_cells": {k: float(v) for k, v in s.side_layer_cells.items()},
               "velocity_recovery_share": _recovery_share(self.mesh, s, kwargs),
               "reaction_current_per_depth": {
                   k if isinstance(k, str) else "+".join(k): vo(v, "reaction_current_per_depth")
                   for k, v in s.reaction_current_per_depth.items()},
               **{key: vo(float(getattr(s, key)), key) for key in (
                   "viscous_dissipation_per_depth", "joule_power_per_depth", "wall_joule_power_per_depth",
                   "inward_electric_power_per_depth")},
               "relative_power_imbalance": self.power_imbalance()}
        if self.is_duct:
            flowing = s.mass_density is not None and s.mean_axial_velocity != 0
            out.update({key: vo(float(getattr(s, key)), key) for key in (
                "pressure_gradient", "volumetric_flow_rate", "mean_axial_velocity", "hydraulic_diameter")})
            out["axial_velocity_range"] = [vo(float(f(s.axial_velocity)), "axial_velocity") for f in (np.min, np.max)]
            out["reynolds_number"] = s.reynolds_number() if flowing else None
            out["darcy_friction_factor"] = s.friction_factor() if flowing else None
        else:
            drop = self.pressure_drop()
            out.update(
                inertia=bool(common.entry(doc)[1]["inertia"]),
                corner_points_taken_from=self.corner_points_taken_from,
                split_corner_triangles=self.split_corner_triangles,
                volumetric_flow_rate_per_depth={t: vo(float(v), "volumetric_flow_rate_per_depth")
                                                for t, v in s.volumetric_flow_rate_per_depth.items()},
                spanwise_electric_field=vo(float(s.spanwise_electric_field), "spanwise_electric_field"),
                velocity_share_across_field=self.velocity_share_across_field(),
                mean_pressure={t: vo(v, "pressure") for t, v in self.mean_pressure().items()},
                mesh_dependent_mean_pressure=self.velocity_jumps(),
                pressure_drop=None if drop is None else vo(drop, "pressure"),
                minimum_pressure=vo(float(s.pressure.min()), "pressure"),
                maximum_pressure=vo(float(s.pressure.max()), "pressure"),
                relative_charge_imbalance=float(s.charge_imbalance),
                newton_residuals=[float(r) for r in s.newton_residuals], iteration_count=int(s.iteration_count))
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        existing = [n for n in ("summary.json", "model.json", "log.txt", "fields.npz")
                    if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{self.physics_type} output already contains result paths: {', '.join(existing)}; "
                                  "choose a fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log)+"\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(self.result_format),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    kind = p["type"]
    what = ("fully developed flow along a duct with this section" if kind != PLANE else
            f"steady plane flow {'with' if p['inertia'] else 'without'} inertia")
    lines = [f"{doc.si['name']} (openphysics 0.3)", f"  physics {name}: {kind}, liquid metal, {what}, laminar",
             f"  magnetic_flux_density {shown(doc, f'{path}.magnetic_flux_density')} (uniform, not changed by the "
             "currents)"]
    for key in ("pressure_gradient", "volumetric_flow_rate", "body_force_density", "spanwise_electric_field"):
        if p.get(key) is not None:
            lines.append(f"  {key} {shown(doc, f'{path}.{key}')}")
    for key in ("prescribed_velocity", "traction", "wall_sheet_conductance", "prescribed_electric_potential"):
        if p.get(key):
            lines.append(f"  {key}: "+", ".join(f"{t} {shown(doc, f'{path}.{key}.{t}')}" for t in p[key]))
    if p.get("floating_electrodes"):
        lines.append("  floating conductors: "+"; ".join("+".join(g) for g in p["floating_electrodes"]))
    if p.get("solid_regions"):
        lines.append("  solid regions: "+", ".join(p["solid_regions"]))
    if kind != PLANE:
        lines.append("  every other boundary is an insulating wall without slip")
    else:
        prefix = f"{path}.traction."
        free = [d.path[len(prefix):] for d in doc.diagnostics
                if d.code == "I-DEFAULT-BOUNDARY" and str(d.path).startswith(prefix)]
        if free:
            lines.append(f"  open, not walls (no velocity or traction given, so stress-free): {', '.join(free)}")
        lines.append("  a boundary without an electric condition insulates, inlets and outlets too")
    lines.append(f"  element_size {shown(doc, 'mesh.element_size')}")
    return "\n".join(lines)


def _kind(kind, precedence):
    return register(PhysicsKind(
        name=kind.split(".")[1], types=frozenset({kind}), precedence=precedence, validate=validate, run=run,
        summary=summary_text, result_types=(MhdRunResult,), fresh_output=True, slots=_slots(kind),
        stage_refusal=f"{{stage}} is an EM 2D stage; use run(document) for {kind}", forms_03=frozenset({"v1"}),
        refuse_03=_refuse_03(kind)))


#: the kinds this module registers; the built-in provider openphysics-fem reads them here
KINDS = (_kind(DUCT, 92), _kind(PLANE, 93))
KIND = KINDS[0]
