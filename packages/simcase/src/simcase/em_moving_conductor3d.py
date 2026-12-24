# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.moving_conductor3d``: steady motion of conductors through a static magnetic field on a ``3d`` component
(format 0.3, headless).

On the mesh of ``thermal.steady3d`` (``simcase.thermal3d``: the same routes, boundary names and selectors, as
``em.eddy_current3d``) the kind runs ``galerkin.eddy_current3d.solve_eddy_current_3d`` at ``angular_frequency=0``
with ``motion=``: conductors translate or rotate through the field of DC coils or of an applied uniform field, with
the sources at rest, and J = sigma (E + v x B).

- ``motion: {name: {"region": r, "translation": {"velocity": [vx, vy, vz]}}}`` or ``{"region": r, "rotation":
  {"axis_point": [x, y, z], "axis_direction": [dx, dy, dz], "angular_velocity": w}}``, 1 to 8 entries; a translating
  body runs through the domain boundary with a constant cross-section, a rotating body is of revolution about its
  axis (the engine checks both and refuses a sliding contact);
- ``coils``: stranded solenoids as ``em.eddy_current3d``'s, each with a constant ``current``; or
  ``applied_flux_density: [Bx, By, Bz]``, a uniform field imposed on the flux walls (A = B x (x - c) / 2, c the
  component's bounding-box centre); one of the two;
- ``flux_walls``: boundary names where n x A is given; every other outer face is natural (n x H = 0);
- ``accept_peclet``: run although an element magnetic Peclet number exceeds 1 (default false: refused).

The force and torque are the Lorentz part int J x B only: with mu_r != 1 in a moving body they are not the total
(``W-MOVING-LORENTZ-ONLY``). The summary's ``motion`` block holds the engine's ``motion_info`` (the largest Peclet
number, the flux-wall exits, the skin cells, the walls' image) whether or not a warning fired. See
``docs/packages/simcase/em_moving_conductor3d.md``.
"""

from __future__ import annotations

import math
import re
import time
import warnings as _warnings
from types import SimpleNamespace

import numpy as np

from . import em_magnetic3d as em3
from . import thermal3d as t3
from . import thermal3d_natural
from .coils3d import check_coil, coil_current_densities, coil_slots
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "em.moving_conductor3d"
RESULT_FORMAT = "em.moving_conductor3d-result-v1"
FIELD_LAYOUT = "em-moving-conductor3d-p1-tet-v1"
#: the most motion entries a document gives
MAXIMUM_MOTIONS = 8
#: the tag the kind gives the union of the flux walls on the solver mesh (one face set, in one order)
WALL_TAG = "em.moving_conductor3d.flux_walls"
ENTRY_KEYS = frozenset({"type", "motion", "coils", "applied_flux_density", "flux_walls", "accept_peclet", "accept"})
LORENTZ_NOTE = "J × B; not the total force when μr ≠ 1"
#: the force normal to a translation's velocity is not resolved at the drag's accuracy (a registered study found no
#: rule: on 5 mm meshes -13 % to -22 % against an exact slab, and the wrong sign on a structured mesh at low speed)
NORMAL_FORCE_NOTE = ("the force normal to the velocity (a plate's lift) is not resolved at the drag's accuracy: against an "
                     "exact slab it was 13 to 22 % low on 5 mm meshes, and on a structured 5 mm mesh at low speed, where "
                     "it is 3 % of the drag, it had the wrong sign")
#: what the per-body numbers cover
SCOPE_NOTE = ("of the meshed bodies: a model of part of a body (cut on a symmetry plane) gives that part's force, "
              "torque and loss, not the whole body's")
_REFUSED = {
    "frequency": f"{TYPE} is steady; time-harmonic motion is not in this kind",
    "conductors": f"{TYPE} takes no voltage-driven conductors (the engine refuses them at steady state); drive coils "
                  "or give applied_flux_density",
    "bh_model": f"{TYPE} is linear; a bh_model is not taken",
    "remanent_flux_density": "the engine has no magnet input: a magnet is its equivalent current curl M, which this "
                             "kind does not build",
    "element_order": f"{TYPE} solves on linear tetrahedra (lowest-order Nedelec edges); element_order is not taken",
    "prescribed_temperature": f"{TYPE} has no heat",
    "electrical_conductivity": f"{TYPE} takes electrical_conductivity from materials.<m>",
    "relative_permeability": f"{TYPE} takes relative_permeability from materials.<m>",
}
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "relative_permeability": ("relative_permeability", "tetrahedron_centroids", None),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None),
    "magnetic_flux_density": ("magnetic_flux_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "magnetic_field": ("magnetic_field", "tetrahedron_centroids", ["x", "y", "z"]),
    "current_density": ("current_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "velocity": ("velocity", "tetrahedron_centroids", ["x", "y", "z"]),
    "joule_power_density": ("joule_power_density", "tetrahedron_centroids", None),
    "magnetic_peclet_number": ("magnetic_peclet_number", "tetrahedron_centroids", None),
}
#: W-MOVING-RESOLUTION above this element Peclet number or below this many skin cells (amendment: the plate at
#: Pe 0.70 with 2.24 skin cells had its drag 21.5 % high without a warning)
RESOLUTION_PECLET = 0.25
RESOLUTION_SKIN_CELLS = 4.0
#: W-MOVING-AXIAL-FIELD when the loss that the mesh makes of the field along the axis is above this share of the rest
AXIAL_FIELD_SHARE = 0.05
#: W-MOVING-THIN: fewer elements than this through a motion region's thinnest axis. The smallest count that kept the
#: drag within 5 % on the development plates (4 mm copper under a coil, 5 mm cells in the plane, 0.01 and 1 m/s:
#: +12.2 % and +12.9 % with one element through, +3.6 % and +3.7 % with two, +1.7 % with three)
THIN_MIN_THROUGH = 2
#: W-MOVING-THIN also fires, for a body in applied_flux_density alone, where the part of the loss that a quadratic
#: potential removes from the discrete current (moving_conductor_potential) exceeds this share of the rest
POTENTIAL_ERROR_LIMIT = 0.05
#: a natural face may carry the applied field only if |n_hat x B0_hat| is at most this
APPLIED_FIELD_TOLERANCE = 1e-6
#: the engine's warnings, by their first words, and the codes they become (anything else: W-MOVING-ENGINE)
WARNING_CODES = (("moving conductor: the element Peclet number", "W-MOVING-PECLET"),
                 ("a moving conductor crosses a flux wall", "W-MOVING-FLUX-WALL-EXIT"),
                 ("a moving conductor's skin layer", "W-MOVING-SKIN-CELLS"),
                 ("a moving permeable body is close to the flux walls", "W-MOVING-WALL-IMAGE"))


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def all_slots():
    """The physics slots of em.moving_conductor3d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    m = f"{p}.motion.*"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": key, "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.motion", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": m, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{m}.region", "kind": "string", "required": True},
           {"pattern": f"{m}.translation", "kind": "structural", "forms": ["OBJECT"]},
           q(f"{m}.translation.velocity", "velocity", ("SL",), required=True),
           {"pattern": f"{m}.rotation", "kind": "structural", "forms": ["OBJECT"]},
           q(f"{m}.rotation.axis_point", "position", ("SL",), required=True),
           q(f"{m}.rotation.axis_direction", "axis_direction", ("SL",), required=True),
           q(f"{m}.rotation.angular_velocity", "angular_velocity", required=True),
           *coil_slots(p, required=False),
           q(f"{p}.applied_flux_density", "magnetic_flux_density", ("SL",)),
           {"pattern": f"{p}.flux_walls", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.flux_walls[]", "kind": "string"},
           {"pattern": f"{p}.accept_peclet", "kind": "bool", "default": False,
            "default_reason": "an element magnetic Peclet number above 1 is refused"},
           {"pattern": "mesh.cylinder_rings", "kind": "enum", "values": ["staggered", "aligned"],
            "default": "staggered", "default_reason": "meshloom's rings rotated by half a step (strictly Delaunay); "
                                                      "aligned only when the document writes it"}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of 3d documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of 3d documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of 3d documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _three(value, where, what):
    """Three finite floats, or refused at ``where``."""
    v = [float(x) for x in value]
    if len(v) != 3 or not all(math.isfinite(x) for x in v):
        _refuse(f"give {what} as three finite components [x, y, z]", where)
    return v


def _plan(doc):
    """thermal3d's plan of the document, with ``layer_names`` (the ``layers`` feature's layer names in order on the
    extrude route, else None)."""
    plan = t3._plan(doc, TYPE)
    plan.layer_names = None
    if plan.route == "extrude":
        plan.layer_names = [lay.get("name") for lay in doc.component.features[0].data["layers"]]
    return plan


def layer_ranges(plan) -> dict:
    """``{layer: (material, z_low, z_high)}`` (m) of a ``layers`` component on the extrude route; ``{}`` otherwise."""
    if plan.route != "extrude" or plan.stack is None or plan.layer_names is None:
        return {}
    levels = [v * 1e-12 for v in plan.stack.levels]
    materials = plan.stack.table[None]
    return {name: (materials[i], levels[i], levels[i + 1]) for i, name in enumerate(plan.layer_names)
            if name is not None}


def body_count(tets, mask) -> int:
    """The number of face-connected sets of the tetrahedra where ``mask`` is true."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    ids = np.flatnonzero(mask)
    if not len(ids):
        return 0
    faces = np.sort(tets[ids][:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    owner = np.repeat(np.arange(len(ids)), 4)
    _, inverse = np.unique(faces, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    order = np.argsort(inverse, kind="stable")
    same = inverse[order][1:] == inverse[order][:-1]
    a, b = owner[order][:-1][same], owner[order][1:][same]
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(ids), len(ids)))
    return int(connected_components(graph, directed=False)[0])


def _motions(p, path, plan, materials):
    """``[(name, region, kind, values)]`` of the motion entries, checked."""
    entries = p.get("motion") or {}
    if not entries:
        _refuse(f"{TYPE} moves at least one conductor: give a motion entry", f"{path}.motion", "E-KEY-MISSING")
    if len(entries) > MAXIMUM_MOTIONS:
        _refuse(f"at most {MAXIMUM_MOTIONS} motion entries", f"{path}.motion", "E-DOMAIN")
    out, seen = [], {}
    layers = layer_ranges(plan)
    for mname, spec in entries.items():
        where = f"{path}.motion.{mname}"
        region = spec["region"]
        if region in layers and region in plan.regions:
            _refuse(f"{region} names both a layer and a material region; rename the layer to move it alone",
                    f"{where}.region")
        if region not in plan.regions and region not in layers:
            _refuse(f"no region of that name; the regions are {t3.plain(sorted(plan.regions))}"
                    + (f" and the layers {t3.plain(sorted(layers))}" if layers else ""), f"{where}.region",
                    "E-SELECTION-UNKNOWN")
        material = layers[region][0] if region in layers else plan.regions[region]
        if region in seen:
            _refuse(f"region {region} is also moved by motion.{seen[region]}: the two entries overlap; give each "
                    "region one motion", f"{where}.region")
        if region in layers and material in seen or region not in layers and any(
                layers.get(r, (None,))[0] == region for r in seen):
            other = next(r for r in seen if r == material or layers.get(r, (None,))[0] == region)
            _refuse(f"{region} overlaps {other}, moved by motion.{seen[other]}: give each body one motion",
                    f"{where}.region")
        seen[region] = mname
        mat = materials.get(material) or {}
        if not float(mat.get("electrical_conductivity", 0.0)) > 0:
            _refuse(f"region {region} does not conduct (its material {material} has no "
                    "electrical_conductivity above 0): only conductors move", f"{where}.region")
        given = [k for k in ("translation", "rotation") if k in spec]
        if len(given) != 1:
            _refuse("give one of translation and rotation" + (", not both" if given else ""),
                    f"{where}.{given[1] if len(given) > 1 else 'translation'}",
                    "E-CONTRACT" if given else "E-KEY-MISSING")
        if given[0] == "translation":
            v = _three(spec["translation"]["velocity"], f"{where}.translation.velocity", "the velocity")
            out.append((mname, region, "translation", {"velocity": v}))
        else:
            r = spec["rotation"]
            x0 = _three(r["axis_point"], f"{where}.rotation.axis_point", "the axis point")
            axis = _three(r["axis_direction"], f"{where}.rotation.axis_direction", "the axis direction")
            if not math.hypot(*axis) > 0:
                _refuse("the axis direction has zero length", f"{where}.rotation.axis_direction", "E-DOMAIN")
            w = float(r["angular_velocity"])
            if not math.isfinite(w):
                _refuse("must be finite", f"{where}.rotation.angular_velocity", "E-DOMAIN")
            out.append((mname, region, "rotation", {"axis_point": x0, "axis_direction": axis,
                                                    "angular_velocity": w}))
    return out


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    extra = sorted(set(p) - ENTRY_KEYS)
    if extra:
        _refuse(f"{TYPE} does not take {extra[0]}; it takes {t3.plain(sorted(ENTRY_KEYS - {'type'}))}",
                f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'required by {TYPE} (for example "5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = _plan(doc)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        m = materials[mname]
        for key in ("remanent_flux_density", "bh_model"):
            if key in m:
                _refuse(f"{TYPE} does not take {key}: {_REFUSED[key]}", f"{where}.{key}")
        mu = complex(m.get("relative_permeability", 1.0))
        if mu.imag != 0:
            _refuse(f"{TYPE} takes a real relative_permeability; a magnetic loss is not taken",
                    f"{where}.relative_permeability")
        if not mu.real > 0:
            _refuse("must be positive", f"{where}.relative_permeability", "E-DOMAIN")
        sigma = m.get("electrical_conductivity", 0.0)
        if isinstance(sigma, dict):
            _refuse(f"{TYPE} takes a constant electrical_conductivity; a model is not taken",
                    f"{where}.electrical_conductivity")
        if float(sigma) < 0:
            _refuse("must not be negative", f"{where}.electrical_conductivity", "E-DOMAIN")
    _motions(p, path, plan, materials)
    coils = list((p.get("coils") or {}).items())
    applied = p.get("applied_flux_density")
    if coils and applied is not None:
        _refuse("give coils or applied_flux_density, not both: the engine solves each source as its own excitation "
                "and their forces do not add", f"{path}.applied_flux_density")
    if not coils and applied is None:
        _refuse(f"{TYPE} needs a source: give coils or applied_flux_density", f"{path}.coils", "E-KEY-MISSING")
    for coil, spec in coils:
        check_coil(f"{path}.coils.{coil}", spec, signed=True)
    walls = list(p.get("flux_walls") or [])
    for k, key in enumerate(walls):
        if key in walls[:k]:
            _refuse(f"flux wall {key} is named twice; name each boundary once", f"{path}.flux_walls[{k}]")
        em3._check_key(plan, comp, key, f"{path}.flux_walls", "Flux wall")
    if applied is not None:
        _three(applied, f"{path}.applied_flux_density", "the applied flux density")
        if not walls:
            _refuse("an applied field is imposed on the flux walls; give flux_walls", f"{path}.flux_walls",
                    "E-KEY-MISSING")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} is one steady solve, {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- solver inputs

def _wall_faces(doc, mesh, built, keys, path):
    """The union of the flux walls' faces, each once (its first row), in the order of their sorted node triples."""
    rows = {}
    for k, key in enumerate(keys):
        faces = np.asarray(thermal3d_natural.selection_faces(doc, mesh, built, key), dtype=int).reshape(-1, 3)
        if not len(faces):
            _refuse("selects no mesh face", f"{path}.flux_walls[{k}]", "E-SELECTION-UNKNOWN")
        for row, f in zip(faces.tolist(), np.sort(faces, axis=1).tolist()):
            rows.setdefault(tuple(f), row)
    return np.asarray([rows[f] for f in sorted(rows)], dtype=int).reshape(-1, 3)


def _applied_field_boundary(mesh, walls, B0, path):
    """Refuse an applied field that the boundary cannot carry: a uniform B0 meets the flux walls' n x A = n x A0
    everywhere, but a natural face (n x H = 0) only where its normal is parallel to B0. With a natural face at an
    angle to B0 the field at rest is not B0 (the solution is unique, so this is the same as solving at rest)."""
    norm = float(np.linalg.norm(B0))
    if not norm > 0:
        return
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets)
    faces = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    keys, count = np.unique(faces, axis=0, return_counts=True)
    exterior = keys[count == 1]
    if walls is not None and len(walls):
        wall = {tuple(f) for f in np.sort(walls, axis=1).tolist()}
        exterior = np.asarray([f for f in exterior.tolist() if tuple(f) not in wall], dtype=int).reshape(-1, 3)
    if not len(exterior):
        return
    p = nodes[exterior]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    off = np.linalg.norm(np.cross(n, B0 / norm), axis=1) > APPLIED_FIELD_TOLERANCE
    if not off.any():
        return
    directions = sorted({tuple(abs(round(v, 3)) + 0.0 for v in row) for row in n[off].tolist()})
    shown = ", ".join("(" + ", ".join(f"{v:g}" for v in d) + ")" for d in directions[:4])
    _refuse(f"{int(off.sum())} exterior face(s) that are not flux walls are at an angle to applied_flux_density "
            f"(normals along {shown}{', ...' if len(directions) > 4 else ''}): a natural face holds n x H = 0, which "
            "a uniform field meets only on faces normal to it, so the field would not be the one written. Make "
            "those faces flux walls, or turn the field normal to them, or drive the field with coils",
            f"{path}.flux_walls")


def _check_regions(doc, mesh):
    """Refuse tetrahedra whose region the document does not name (never a silent zero conductivity)."""
    plan = _plan(doc)
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    known = np.array([n in plan.regions for n in names] + [False], dtype=bool)
    ids = np.where((regions >= 0) & (regions < len(names)), regions, len(names))
    bad = ~known[ids]
    if bad.any():
        found = sorted({int(r) for r in regions[bad].tolist()})
        labels = [f"{r} ({names[r]})" if 0 <= r < len(names) else str(r) for r in found]
        _refuse(f"{int(bad.sum())} tetrahedra have regions the document does not name: {', '.join(labels)}; the "
                f"regions are {t3.plain(sorted(plan.regions))}. Every tetrahedron needs a region with a material",
                f"geometry.components.{doc.component.name}")


def _entry_masks(mesh, entries, layers):
    """Per motion entry, the (T,) mask of its tetrahedra: its region's, or, for a layer, its material's whose
    centroids lie in the layer's z range."""
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    z = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)][:, :, 2].mean(axis=1)
    out = []
    for _name, region, _kind, _values in entries:
        if region in layers:
            material, low, high = layers[region]
            out.append((regions == names.index(material)) & (z > low) & (z < high))
        else:
            out.append(regions == names.index(region))
    return out


def elements_through(nodes, tets, mask):
    """``(n, n_min, t, axis)`` of the tetrahedra ``mask``: t is the smallest extent of their nodes' bounding box and
    axis (0, 1, 2) its direction; n = t / l with l the median, over the tetrahedra, of their extent along that axis
    (one layer of tetrahedra gives n = 1), n_min = t / their largest extent along it. It does not see a region thin
    only in part or thin along a direction that is not an axis."""
    sel = tets[mask]
    if not len(sel):
        return None
    pts = nodes[np.unique(sel)]
    extent = pts.max(axis=0) - pts.min(axis=0)
    axis = int(np.argmin(extent))
    t = float(extent[axis])
    along = nodes[sel][:, :, axis]
    each = along.max(axis=1) - along.min(axis=1)
    return t / float(np.median(each)), t / float(each.max()), t, axis


def count_below_limit(n) -> bool:
    """The count rule of W-MOVING-THIN, with its rule for ties: n is rounded to two decimals first, so a mesh made
    for two elements through (n of 1.995 to 2.004 by the median, as unstructured meshes give) does not warn."""
    return round(float(n), 2) < THIN_MIN_THROUGH


def _spin_across(kind, values, B0) -> str:
    """The words W-MOVING-THIN adds for a body that rotates in applied_flux_density across its axis, which errs far
    more than a plate: v x B then points through a disc and the charge's potential is bilinear in it."""
    if kind != "rotation" or B0 is None or not np.any(B0):
        return ""
    a = np.asarray(values["axis_direction"], dtype=float)
    a = a / np.linalg.norm(a)
    if np.linalg.norm(np.cross(B0, a)) <= 1e-6 * np.linalg.norm(B0):
        return ""
    return (". This body rotates in applied_flux_density across its axis, where the error is far larger: a copper "
            "disc 10 mm thick (r 60 mm) spinning slowly in a field across its axis had its loss +285 % with one "
            "element through its thickness, +74 % with two and +31 % with three, against an exact solution; it needs "
            "about 8 to be within 5 %, and this warning does not fire from two elements on")


def _thin_warnings(doc, mesh, entries, masks, path):
    """``W-MOVING-THIN`` at a motion entry whose region has fewer than ``THIN_MIN_THROUGH`` elements through its
    thinnest axis (``elements_through``)."""
    from physmat.units import Diagnostic
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
    comp = doc.component
    unit_m = comp.pm_per_unit * 1e-12
    p = next(iter(doc.si["physics"].values()))
    applied = p.get("applied_flux_density")
    B0 = None if applied is None else np.asarray([float(v) for v in applied], dtype=float)
    for (mname, region, kind, values), mask in zip(entries, masks):
        found = elements_through(nodes, tets, mask)
        if found is None:
            continue
        n, _n_min, t, axis = found
        if not count_below_limit(n):
            continue
        thick = f"{t / unit_m:.4g} {comp.length_unit}"
        note = Diagnostic("W-MOVING-THIN", f"{path}.motion.{mname}",
                          f"{region!r} is {thick} thick along {'xyz'[axis]} and the mesh has about {n:.2g} element(s) "
                          f"through its thickness (fewer than {THIN_MIN_THROUGH}): the drag may be too high. On a 4 mm copper "
                          "plate under a coil, with 5 mm cells in the plane, it was up to +12.2 % with one element "
                          "through and +3.6 % with two. Give the region more elements through its thickness (a "
                          "smaller mesh.element_size, or split the layer)" + _spin_across(kind, values, B0))
        note = accepted(doc, note)
        if not any(d.code == note.code and d.path == note.path for d in doc.diagnostics):
            doc.diagnostics.append(note)


def _body_warnings(doc, mesh, entries, masks, path):
    """``W-MOVING-BODIES`` at a motion entry whose tetrahedra form more than one face-connected body."""
    from physmat.units import Diagnostic
    tets = np.asarray(mesh.tets)
    for (mname, region, _kind, _values), mask in zip(entries, masks):
        n = body_count(tets, mask)
        if n > 1:
            where = f"{path}.motion.{mname}.region"
            found = Diagnostic("W-MOVING-BODIES", where,
                               f"{region} is {n} separate bodies, and motion.{mname} moves them all with one motion "
                               "(on the layers route a material's layers are one region); name a layer to move it "
                               "alone, or give each body its own region")
            found = accepted(doc, found)
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)


def _layer_regions(smesh, entries, masks):
    """The solver mesh with each layer entry's tetrahedra in a region of the layer's name (the others unchanged)."""
    from galerkin.mesh3d import Mesh3D
    layered = [(region, mask) for (_n, region, _k, _v), mask in zip(entries, masks)
               if region not in smesh.region_names]
    if not layered:
        return smesh
    regions = np.array(smesh.regions, dtype=int)
    names = list(smesh.region_names)
    for region, mask in layered:
        regions[mask] = len(names)
        names.append(region)
    return Mesh3D(np.array(smesh.nodes, dtype=float), np.array(smesh.tets, dtype=int), regions=regions,
                  region_names=names, tagged_faces=dict(smesh.tagged_faces))


def _vertex_velocity(mesh, entries, masks):
    """(T, 4, 3) m/s at the vertices of every tetrahedron (0 at rest): v, or Omega a_hat x (x - x0)."""
    vel = np.zeros((mesh.num_tets, 4, 3))
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)]
    for (_name, region, kind, values), mask in zip(entries, masks):
        if kind == "translation":
            vel[mask] = np.asarray(values["velocity"], dtype=float)
        else:
            axis = np.asarray(values["axis_direction"], dtype=float)
            w = float(values["angular_velocity"]) * axis / np.linalg.norm(axis)
            vel[mask] = np.cross(w, x[mask] - np.asarray(values["axis_point"], dtype=float))
    return vel


def solver_inputs(doc, mesh, built) -> SimpleNamespace:
    """The engine's arguments for a validated document on its mesh: the solver mesh (the flux walls under one tag),
    the per-tetrahedron conductivity and permeability, one stranded excitation (the coils at their currents) or the
    applied field's wall potential, the galerkin ``Translation``/``Rotation`` entries and the vertex velocities."""
    from galerkin.eddy_current3d import Rotation, StrandedCoil, Translation
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    _check_regions(doc, mesh)
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    regions = np.asarray(mesh.regions)
    sigma = np.zeros(mesh.num_tets)
    mur = np.ones(mesh.num_tets)
    for i, r in enumerate(mesh.region_names):
        m = materials[table[r]]
        mur[regions == i] = complex(m.get("relative_permeability", 1.0)).real
        sigma[regions == i] = float(m.get("electrical_conductivity", 0.0))
    plan = _plan(doc)
    entries = _motions(p, path, plan, materials)
    masks = _entry_masks(mesh, entries, layer_ranges(plan))
    _body_warnings(doc, mesh, entries, masks, path)
    _thin_warnings(doc, mesh, entries, masks, path)
    densities, space = coil_current_densities(doc, mesh, sigma)
    stranded = []
    if densities:
        coils = p.get("coils") or {}
        total = sum(float(coils[c]["current"]) * densities[c] for c in densities)
        stranded = [StrandedCoil(total, 0.0)]
    keys = list(p.get("flux_walls") or [])
    walls = _wall_faces(doc, mesh, built, keys, path) if keys else None
    smesh = thermal3d_natural.tagged(mesh, {WALL_TAG: walls}) if keys else mesh
    wall = None
    centre = None
    if p.get("applied_flux_density") is not None:
        B0 = np.asarray([float(v) for v in p["applied_flux_density"]], dtype=float)
        _applied_field_boundary(mesh, walls, B0, path)
        nodes = np.asarray(mesh.nodes, dtype=float)
        centre = 0.5 * (nodes.min(axis=0) + nodes.max(axis=0))

        def wall(P, B0=B0, c=centre):
            return 0.5 * np.cross(B0, np.asarray(P, dtype=float) - c) + 0j
    smesh = _layer_regions(smesh, entries, masks)
    motion = [Translation(region, tuple(values["velocity"])) if kind == "translation" else
              Rotation(region, tuple(values["axis_point"]), tuple(values["axis_direction"]),
                       float(values["angular_velocity"]))
              for _n, region, kind, values in entries]
    return SimpleNamespace(mesh=smesh, flux_walls=[WALL_TAG] if keys else [], relative_permeability=mur,
                           electrical_conductivity=sigma, stranded_coils=stranded, wall_vector_potential=wall, masks=masks,
                           wall_centre=centre, motion=motion, entries=entries,
                           accept_peclet=bool(p.get("accept_peclet", False)),
                           space=space if smesh is mesh else None,
                           vertex_velocity=_vertex_velocity(mesh, entries, masks))


def solve_engine(inputs):
    """galerkin's ``EddyCurrent3DResult`` for ``solver_inputs`` (steady, with motion)."""
    from galerkin.eddy_current3d import solve_eddy_current_3d
    kw = {"angular_frequency": 0.0, "electrical_conductivity": inputs.electrical_conductivity,
          "relative_permeability": inputs.relative_permeability, "flux_walls": inputs.flux_walls,
          "stranded_coils": inputs.stranded_coils, "wall_vector_potential": inputs.wall_vector_potential,
          "motion": inputs.motion, "accept_peclet": inputs.accept_peclet}
    if inputs.space is not None:
        kw["space"] = inputs.space
    return solve_eddy_current_3d(inputs.mesh, **kw)


def accepted(doc, diagnostic):
    """The diagnostic, acknowledged with the reason when the physics entry's ``accept`` names it
    (``run --strict`` then lets it pass)."""
    from .diagnostics import DiagnosticList
    found = DiagnosticList()
    found.accepts = doc.diagnostics.accepts
    found.append(diagnostic)
    return next(iter(found))


def warning_code(text):
    """The code of one engine warning: by its first words, else ``W-MOVING-ENGINE`` (the text is kept)."""
    for prefix, code in WARNING_CODES:
        if text.startswith(prefix):
            return code
    if text.startswith("motion[") and "relative permeability != 1" in text:
        return "W-MOVING-LORENTZ-ONLY"
    if re.match(r"\d+ boundary faces lie on other boundary faces without sharing their nodes", text):
        return "W-MOVING-COINCIDENT-FACES"
    return "W-MOVING-ENGINE"


# ----------------------------------------------------------------------------- running

def _build(doc):
    from .geometry_document import GeometryError
    try:
        return t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def build_moving_conductor3d_mesh(document, component: str | None = None):
    """The mesh ``em.moving_conductor3d`` solves a document's ``3d`` component on: ``build_thermal3d_mesh``'s."""
    return t3.build_thermal3d_mesh(document, component)


def solve_moving_conductor3d(doc, mesh, verbose=False):
    """Solve an ``em.moving_conductor3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result for the
    document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for bit, with no
    mesh time."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    name, p = doc.sole_physics()
    if p.get("type") != TYPE:
        raise DocumentError(f"solve_moving_conductor3d solves {TYPE} documents, not {p.get('type')}",
                            path=f"physics.{name}.type", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh, builder="build_moving_conductor3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _acknowledged(doc, found):
    """The run's warnings as the document holds them: acknowledged where ``accept`` names their code."""
    held = {(d.code, d.path, d.message): d for d in doc.diagnostics}
    return [held.get((w.code, w.path, w.message), w) for w in found]


def _resolution_warning(info, inputs):
    """``[W-MOVING-RESOLUTION]`` when the largest element Peclet number is above ``RESOLUTION_PECLET`` or the
    motional skin layer has fewer than ``RESOLUTION_SKIN_CELLS`` cells (not at rest); else ``[]``."""
    from physmat.units import Diagnostic
    if info is None or not np.any(inputs.vertex_velocity):
        return []
    pe, cells = float(info["peclet_max"]), float(info["skin_cells"])
    if not (pe > RESOLUTION_PECLET or cells < RESOLUTION_SKIN_CELLS):
        return []
    return [Diagnostic("W-MOVING-RESOLUTION", "mesh.element_size",
                       f"the motion is not resolved on this mesh (largest element Peclet number {pe:.3g}, above "
                       f"{RESOLUTION_PECLET:g}, or {cells:.3g} cells across the motional skin layer, below "
                       f"{RESOLUTION_SKIN_CELLS:g}): the drag may be too high (measured on a plate under a coil with 5 mm "
                       "cells: +10.8 % at Peclet 0.38, +21.5 % at Peclet 0.70). Refine the mesh along the motion")]


def axial_field_loss(mesh, mask, sigma, rate, axis, field) -> float:
    """W: the loss that the mesh alone gives a body of revolution (the tetrahedra ``mask``) spinning at ``rate`` (rad/s)
    about ``axis`` (a unit vector) in the uniform ``field`` (T) along it.

    There v x B = rate field r, r the vector from the axis, is the gradient of rate field r^2 / 2: the charges cancel it and
    no current flows, whatever the shape. The linear potential of the mesh cannot follow r^2, so what is left is
    min over phi of int sigma |v x B - grad phi|^2. Adding a constant vector to r changes nothing."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    corner = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)[mask]]
    edges = corner[:, 1:] - corner[:, :1]
    volume = np.abs(np.linalg.det(edges)) / 6.0
    gradient = np.linalg.inv(edges).transpose(0, 2, 1)
    gradient = np.concatenate([-gradient.sum(axis=1)[:, None], gradient], axis=1)
    radius = corner - corner.reshape(-1, 3).mean(axis=0)
    driven = rate * field * (radius - (radius @ axis)[..., None] * axis)                       # v x B at the corners
    weight = np.asarray(sigma, dtype=float)[mask] * volume
    used, local = np.unique(np.asarray(mesh.tets)[mask], return_inverse=True)
    local = local.reshape(-1, 4)
    rows, cols = np.repeat(local, 4, axis=1).ravel(), np.tile(local, 4).ravel()
    matrix = sp.csr_matrix((np.einsum("t,tai,tbi->tab", weight, gradient, gradient).ravel(), (rows, cols)),
                           shape=(len(used),) * 2)
    load = np.bincount(local.ravel(), np.einsum("t,tai,ti->ta", weight, gradient, driven.mean(axis=1)).ravel())
    # one constant per connected piece of the body
    from scipy.sparse.csgraph import connected_components
    _, piece = connected_components(matrix, directed=False)
    free = np.ones(len(used), dtype=bool)
    free[np.unique(piece, return_index=True)[1]] = False
    potential = np.zeros(len(used))
    potential[free] = spsolve(matrix[free][:, free].tocsc(), load[free])
    whole = np.sum(weight / 20.0 * (np.sum(driven ** 2, axis=(1, 2)) + np.sum(driven.sum(axis=1) ** 2, axis=1)))
    return max(float(whole - load @ potential), 0.0)


def _axial_field_in_body(mesh, mask, sigma, axis, solved) -> float:
    """The part along ``axis`` (T) of the solved field in the tetrahedra ``mask``, averaged with sigma r^2, as it enters the loss: in
    a body of high permeability it is up to three times the applied one (a sphere)."""
    centre = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)[mask]].mean(axis=1)
    weight = np.asarray(sigma, dtype=float)[mask] * np.asarray(mesh.volumes())[mask]
    centre = centre - np.average(centre, axis=0, weights=weight)
    radius = centre - np.outer(centre @ axis, axis)
    flux = np.real(np.asarray(solved.magnetic_flux_density).reshape(len(mask), 3, -1)[mask, :, 0]) @ axis
    return float(np.average(flux, weights=weight * np.sum(radius ** 2, axis=1)))


def _axial_field_warnings(doc, mesh, inputs, solved) -> list:
    """``W-MOVING-AXIAL-FIELD`` at each rotating entry whose loss in ``applied_flux_density`` is to more than
    ``AXIAL_FIELD_SHARE`` of the rest that of ``axial_field_loss`` in the solved field of the body."""
    from physmat.units import Diagnostic
    name, p = next(iter(doc.si["physics"].items()))
    if p.get("applied_flux_density") is None:
        return []
    out = []
    applied = np.asarray([float(v) for v in p["applied_flux_density"]], dtype=float)
    for k, ((entry, _region, kind, values), mask) in enumerate(zip(inputs.entries, inputs.masks)):
        if kind != "rotation" or not float(values["angular_velocity"]):
            continue
        axis = np.asarray(values["axis_direction"], dtype=float)
        axis = axis / np.linalg.norm(axis)
        given = float(applied @ axis)
        total = float(np.real(np.ravel(np.asarray(solved.body_loss)[k])[0]))
        if not given or not total > 0:
            continue
        field = _axial_field_in_body(mesh, mask, inputs.electrical_conductivity, axis, solved)
        false = axial_field_loss(mesh, mask, inputs.electrical_conductivity, float(values["angular_velocity"]), axis, field)
        rest = max(total - false, 0.0)
        if false > AXIAL_FIELD_SHARE * rest:
            size = float(doc.si["mesh"]["element_size"]) * math.sqrt(0.8 * AXIAL_FIELD_SHARE * rest / false)
            advice = f", or try an element_size of {size:.2g} m or less" if rest > 0.01 * total else ""
            out.append(Diagnostic("W-MOVING-AXIAL-FIELD", f"physics.{name}.motion.{entry}", (
                f"{min(false / total, 1.0):.0%} of the loss and of the torque about the axis comes from the mesh: the part of "
                f"the applied field along the axis, {abs(given):.3g} T, drives no current in a body of revolution, but gives "
                f"{false:.3g} W on these elements. Leave that part out of applied_flux_density (it changes neither "
                f"of the two){advice}")))
    return out


def _potential_error(doc, inputs, solved) -> dict:
    """``{entry: moving_conductor_potential.potential_error(...)}`` for a document driven by applied_flux_density
    alone (no coils), for each moving entry; ``{}`` otherwise. Stored on ``inputs.potential_error``."""
    from galerkin.eddy_current3d import electric_field_at_centroids
    from .moving_conductor_potential import potential_error
    _name, p = next(iter(doc.si["physics"].items()))
    if p.get("applied_flux_density") is None or p.get("coils"):
        return {}
    mesh = inputs.mesh
    B = np.ascontiguousarray(np.real(np.asarray(solved.magnetic_flux_density)[:, :, 0]))
    E = np.real(electric_field_at_centroids(solved)[:, :, 0])
    sigma = inputs.electrical_conductivity
    vc = inputs.vertex_velocity.mean(axis=1)
    J = sigma[:, None] * (E + np.cross(vc, B))
    walls = np.asarray(mesh.tagged_faces[WALL_TAG]).reshape(-1, 3) if inputs.flux_walls else None
    out = {}
    for (entry, _region, _kind, values), mask in zip(inputs.entries, inputs.masks):
        if not np.any(inputs.vertex_velocity[mask]):
            continue
        out[entry] = potential_error(mesh.nodes, mesh.tets, mask, J, B, sigma, inputs.vertex_velocity, walls)
    return out


def _potential_error_notes(doc, inputs, path, early) -> list:
    """W-MOVING-THIN where gamma > POTENTIAL_ERROR_LIMIT or gamma is not usable, at each entry the count rule has not
    already warned (``early``; the diagnostics are append-only, and the summary carries gamma either way)."""
    from physmat.units import Diagnostic
    notes = []
    for entry, r in (getattr(inputs, "potential_error", None) or {}).items():
        where = f"{path}.motion.{entry}"
        if any(d.code == "W-MOVING-THIN" and d.path == where for d in early):
            continue
        gamma = r["gamma"]
        if r["status"] == "not usable":
            words = ("The loss that a quadratic potential removes from the discrete current is not below the loss "
                     "itself, so its estimate of the error cannot be used here: refine the mesh through the body")
        elif gamma is not None and gamma > POTENTIAL_ERROR_LIMIT:
            share = (f"most of the reported loss is error ({r['G'] / r['P']:.0%} of it comes from the potential)"
                     if gamma > 1 else f"the loss (and the drag or torque) may be about {gamma:.0%} too high")
            words = (f"A quadratic potential removes {r['G']:.3g} W of the discrete current's {r['P']:.3g} W in this "
                     f"body, so {share}, and {r['P'] - r['G']:.3g} W "
                     "is the estimate without that part. It is an estimate of the potential's error only, not of the "
                     "field per element or of a faceted surface, and it is for the shape that is meshed: flat faces make "
                     "a coarse round body smaller, so a round body's loss can lie above it. Measured: a copper disc 10 mm thick spinning in a field "
                     "across its axis was +285 %, +74 % and +31 % with one, two and three elements through its "
                     "thickness, and needs about 8 to be within 5 %. Give the body more elements through its thickness "
                     "until this warning goes")
        else:
            continue
        notes.append(Diagnostic("W-MOVING-THIN", where, words))
    return notes


def _refusal_path(path, message, entries):
    """Where an engine refusal belongs: the motion entry it names, accept_peclet for the Peclet refusal."""
    if message.startswith("motion[") and "]" in message:
        k = message[len("motion["):message.index("]")]
        if k.isdigit() and int(k) < len(entries):
            return f"{path}.motion.{entries[int(k)][0]}"
    if message.startswith("moving conductor: the element Peclet number"):
        return f"{path}.accept_peclet"
    return path


def _rings_hint(doc, message, entries):
    """The next step when a translation along z is refused for a face on a cylinder side sampled with
    staggered rings (meshloom's default): ``mesh.cylinder_rings: "aligned"``. Never chosen for the document."""
    if "the body's shape changes under the motion" not in message or not message.startswith("motion["):
        return ""
    k = message[len("motion["):message.index("]")]
    if not k.isdigit() or int(k) >= len(entries) or entries[int(k)][2] != "translation":
        return ""
    if (doc.data.get("mesh") or {}).get("cylinder_rings") == "aligned":
        return ""
    v = np.asarray(entries[int(k)][3]["velocity"], dtype=float)
    if not np.hypot(v[0], v[1]) <= 1e-9 * np.linalg.norm(v):
        return ""
    found = re.search(r"the face at \[([^\]]+)\]", message)
    if found is None:
        return ""
    try:
        x, y, z = (float(t) for t in found.group(1).split())
    except ValueError:
        return ""
    for f in doc.component.features:
        if f.type != "cylinder":
            continue
        d = f.data
        r = d["r"] * 1e-12
        on_side = abs(math.hypot(x - d["cx"] * 1e-12, y - d["cy"] * 1e-12) - r) <= 0.05 * r
        if on_side and d["zmin"] * 1e-12 - 0.05 * r <= z <= d["zmax"] * 1e-12 + 0.05 * r:
            stop = "" if message.rstrip().endswith((".", ":")) else "."
            return (f"{stop} The face lies on the side of cylinder {f.name!r}, sampled with rings rotated by half a "
                    'step (mesh.cylinder_rings "staggered", the default), so no side triangle is parallel to the '
                    'axis. Write mesh.cylinder_rings: "aligned" to sample every side triangle parallel to the axis '
                    "(tetrahedra near the side are then less well shaped).")
    return ""


def _check_saturation(doc, mesh, inputs, result) -> None:
    """``W-SATURATION`` (``saturation``) of the regions; every material here has a constant permeability."""
    from .saturation import OWN_CONSTANT, saturation_notes
    regions, names = np.asarray(mesh.regions), list(mesh.region_names)
    constant = {r: float(inputs.relative_permeability[np.argmax(regions == i)]) for i, r in enumerate(names) if np.any(regions == i)}
    doc.diagnostics.extend(saturation_notes(
        result.magnetic_flux_density, constant, np.asarray(mesh.volumes()), np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1),
        regions, names, t3._region_materials(doc, mesh), axes=("x", "y", "z"), advice=f"{TYPE} takes no B-H curve: {OWN_CONSTANT}"))


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from physmat.units import Diagnostic
    name, _p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    before = len(list(doc.diagnostics))
    inputs = solver_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    # the warnings the inputs added (W-COIL-RESOLUTION): the result lists them before the engine's
    early = [d for d in list(doc.diagnostics)[before:] if d.code.startswith("W-")]
    t0 = time.perf_counter()
    with _warnings.catch_warnings(record=True) as caught:
        _warnings.simplefilter("always")
        try:
            solved = solve_engine(inputs)
        except ValueError as exc:
            where = _refusal_path(path, str(exc), inputs.entries)
            raise DocumentError(f"{where}: the {TYPE} solve refused the document: {exc}"
                                f"{_rings_hint(doc, str(exc), inputs.entries)}", path=where,
                                code="E-CONTRACT") from exc
    notes = []
    for w in caught:
        text = str(w.message)
        code = warning_code(text)
        where = {"W-MOVING-PECLET": f"{path}.accept_peclet", "W-MOVING-FLUX-WALL-EXIT": f"{path}.flux_walls",
                 "W-MOVING-SKIN-CELLS": "mesh.element_size", "W-MOVING-WALL-IMAGE": f"{path}.flux_walls"}.get(code, path)
        if code == "W-MOVING-LORENTZ-ONLY":
            k = text[len("motion["):text.index("]")]
            if k.isdigit() and int(k) < len(inputs.entries):
                where = f"{path}.motion.{inputs.entries[int(k)][0]}"
        if code == "W-MOVING-FLUX-WALL-EXIT" and inputs.wall_vector_potential is not None:
            text += (" With applied_flux_density the exit faces can be natural only where they are normal to the "
                     "applied field (otherwise the field is refused); keep the walls and read the result with this "
                     "warning, or drive the field with coils.")
        notes.append(Diagnostic(code, where, text))
    late = _resolution_warning(solved.motion_info, inputs)
    notes.extend(late)
    notes.extend(_axial_field_warnings(doc, mesh, inputs, solved))
    inputs.potential_error = _potential_error(doc, inputs, solved)
    notes.extend(_potential_error_notes(doc, inputs, path, early))
    notes = [accepted(doc, n) for n in notes]
    doc.diagnostics.extend(notes)
    result = MovingConductor3DRunResult(doc, mesh, inputs, solved, route,
                                        {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built,
                                        _acknowledged(doc, [*early, *notes]))
    _check_saturation(doc, mesh, inputs, result)
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

def _plain(value):
    """A JSON-able copy of the engine's motion_info."""
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value)
    return value


class MovingConductor3DRunResult:
    """An em.moving_conductor3d result in SI: ``solved`` is galerkin's ``EddyCurrent3DResult`` (one steady
    excitation, column 0); per motion entry the Lorentz force and torque and the loss; the fields at the tetrahedra."""

    field_layout = FIELD_LAYOUT
    result_format = RESULT_FORMAT
    physics_type = TYPE

    def __init__(self, doc, mesh, inputs, solved, route, timings, built=None, warnings=()):
        self.doc = doc
        self.mesh = mesh
        self.inputs = inputs
        self.solved = solved
        self.route = route
        self.timings = timings
        self.built = built
        self.warnings = list(warnings)
        self.log = []
        self._cache = {}

    def _rings_report(self) -> dict:
        """With mesh.cylinder_rings "aligned" only: the key and meshloom's count of slivers left (smallest
        dihedral angle below 15 degrees), so a default summary is unchanged."""
        if (self.doc.data.get("mesh") or {}).get("cylinder_rings") != "aligned":
            return {}
        raw = getattr(self.built, "raw", None) or {}
        return {"cylinder_rings": "aligned", "slivers": int((raw.get("stats") or {}).get("slivers_left", 0))}

    @property
    def motion_names(self) -> list:
        return [e[0] for e in self.inputs.entries]

    @property
    def motion_info(self) -> dict:
        """The engine's ``motion_info``, unchanged."""
        return dict(self.solved.motion_info)

    @property
    def at_rest(self) -> bool:
        """Every velocity is zero: the engine solved without motion (no motional current, so no force or loss)."""
        return self.solved.lorentz_force is None

    @property
    def lorentz_force(self) -> np.ndarray:
        """(entries, 3) N: int J x B over each moving body (not the total force when mu_r != 1); 0 at rest."""
        if self.at_rest:
            return np.zeros((len(self.inputs.entries), 3))
        return np.real(np.asarray(self.solved.lorentz_force)[:, :, 0])

    @property
    def lorentz_torque(self) -> np.ndarray:
        """(entries, 3) N m about the axis point (rotation) or the origin (translation); 0 at rest."""
        if self.at_rest:
            return np.zeros((len(self.inputs.entries), 3))
        return np.real(np.asarray(self.solved.lorentz_torque)[:, :, 0])

    @property
    def body_loss(self) -> np.ndarray:
        """(entries,) W: the loss in each moving body; 0 at rest."""
        if self.at_rest:
            return np.zeros(len(self.inputs.entries))
        return np.real(np.asarray(self.solved.body_loss)[:, 0])

    @property
    def conductor_loss(self) -> float:
        """W: the loss in every conductor."""
        return float(np.real(np.asarray(self.solved.dissipated_power)[0]))

    @property
    def magnetic_flux_density(self) -> np.ndarray:
        """(T, 3) T per tetrahedron."""
        return np.ascontiguousarray(np.real(np.asarray(self.solved.magnetic_flux_density)[:, :, 0]))

    def magnetic_field(self) -> np.ndarray:
        from scipy.constants import mu_0
        return self.magnetic_flux_density / (mu_0 * self.inputs.relative_permeability[:, None])

    @property
    def velocity(self) -> np.ndarray:
        """(T, 3) m/s at the centroids (0 at rest)."""
        return self.inputs.vertex_velocity.mean(axis=1)

    @property
    def current_density(self) -> np.ndarray:
        """(T, 3) A/m^2: sigma (E + v x B) at the centroids (stranded coil currents not included)."""
        if "J" not in self._cache:
            from galerkin.eddy_current3d import electric_field_at_centroids
            E = np.real(electric_field_at_centroids(self.solved)[:, :, 0])
            sigma = self.inputs.electrical_conductivity
            self._cache["J"] = sigma[:, None] * (E + np.cross(self.velocity, self.magnetic_flux_density))
        return self._cache["J"]

    @property
    def joule_power_density(self) -> np.ndarray:
        """(T,) W/m^3: |J|^2 / sigma at the centroids (0 where sigma = 0)."""
        sigma = self.inputs.electrical_conductivity
        J2 = np.einsum("td,td->t", self.current_density, self.current_density)
        return np.divide(J2, sigma, out=np.zeros_like(J2), where=sigma > 0)

    @property
    def magnetic_peclet_number(self) -> np.ndarray:
        """(T,) mu sigma |v| h / 2 per tetrahedron, h its extent along the fastest vertex's velocity (0 at rest)."""
        from scipy.constants import mu_0
        v = self.inputs.vertex_velocity
        speed = np.linalg.norm(v, axis=2)
        k = np.argmax(speed, axis=1)
        idx = np.arange(len(k))
        vmax = speed[idx, k]
        direction = np.divide(v[idx, k], vmax[:, None], out=np.zeros((len(k), 3)), where=vmax[:, None] > 0)
        x = np.asarray(self.mesh.nodes, dtype=float)[np.asarray(self.mesh.tets)]
        proj = np.einsum("tkd,td->tk", x, direction)
        h = proj.max(axis=1) - proj.min(axis=1)
        mu = mu_0 * self.inputs.relative_permeability
        return mu * self.inputs.electrical_conductivity * vmax * h / 2.0

    def arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "relative_permeability": np.asarray(self.inputs.relative_permeability, dtype=float),
                "electrical_conductivity": np.asarray(self.inputs.electrical_conductivity, dtype=float),
                "magnetic_flux_density": np.ascontiguousarray(self.magnetic_flux_density, dtype=float),
                "magnetic_field": np.ascontiguousarray(self.magnetic_field(), dtype=float),
                "current_density": np.ascontiguousarray(self.current_density, dtype=float),
                "velocity": np.ascontiguousarray(self.velocity, dtype=float),
                "joule_power_density": np.asarray(self.joule_power_density, dtype=float),
                "magnetic_peclet_number": np.asarray(self.magnetic_peclet_number, dtype=float)}

    def result_lines(self) -> list:
        info = self.solved.motion_info
        lines = [f"mesh: {self.mesh.num_nodes} nodes, {self.mesh.num_tets} tetrahedra, "
                 f"{self.solved.space.num_edges} edges; steady ({info['formulation']})"]
        for b, mname in enumerate(self.motion_names):
            F, T = self.lorentz_force[b], self.lorentz_torque[b]
            lines.append(f"{mname}: Lorentz force ({LORENTZ_NOTE}) [{F[0]:.8g}, {F[1]:.8g}, {F[2]:.8g}] N; "
                         f"Lorentz torque ({LORENTZ_NOTE.replace('force', 'torque')}) [{T[0]:.8g}, {T[1]:.8g}, "
                         f"{T[2]:.8g}] N m; loss {float(self.body_loss[b]):.8g} W")
        lines.append(f"forces, torques and losses are those {SCOPE_NOTE}")
        if any(kind == "translation" for _n, _r, kind, _v in self.inputs.entries):
            lines.append(f"note: {NORMAL_FORCE_NOTE}")
        if self.at_rest:
            lines.append(f"conductor loss {self.conductor_loss:.8g} W; every velocity is zero: solved at rest")
        else:
            lines.append(f"conductor loss {self.conductor_loss:.8g} W; largest element Peclet number "
                         f"{float(info['peclet_max']):.4g}; skin cells {float(info['skin_cells']):.4g}; flux-wall "
                         f"exits {int(info['flux_wall_exits'])}; wall image {float(info['wall_image']):.4g}")
        return lines

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        maps.pop("field_time_axes", None)
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        motions = {}
        for b, (mname, region, kind, values) in enumerate(self.inputs.entries):
            row = {"region": region, "kind": kind}
            if kind == "translation":
                row["velocity"] = ta(values["velocity"], "velocity")
            else:
                row.update({"axis_point": ta(values["axis_point"], "position"),
                            "axis_direction": [float(v) for v in values["axis_direction"]],
                            "angular_velocity": vo(values["angular_velocity"], "angular_velocity")})
            row.update({"lorentz_force": ta(self.lorentz_force[b], "lorentz_force"),
                        "lorentz_torque": ta(self.lorentz_torque[b], "lorentz_torque"),
                        "lorentz_note": LORENTZ_NOTE,
                        "scope_note": SCOPE_NOTE,
                        **({"normal_force_note": NORMAL_FORCE_NOTE} if kind == "translation" else {}),
                        "loss": vo(float(self.body_loss[b]), "joule_power")})
            pe = (getattr(self.inputs, "potential_error", None) or {}).get(mname)
            if pe is not None:
                row["potential_error"] = {"removed_loss": vo(pe["G"], "joule_power"),
                                          "relative_excess": pe["gamma"], "status": pe["status"]}
            motions[mname] = row
        coils = p.get("coils") or {}
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                               "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                           for i, r in enumerate(self.mesh.region_names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                        "edges": int(self.solved.space.num_edges), "boundary_tags": sorted(self.mesh.tagged_faces),
                        **self._rings_report()},
               "study": {"type": "single"},
               "flux_walls": list(p.get("flux_walls") or []),
               "other_boundaries": "natural (n x H = 0)",
               "sources": ({"coils": {c: {"type": s["type"], "turns": int(s["turns"]),
                                          "current": vo(float(s["current"]), "current")} for c, s in coils.items()}}
                           if coils else
                           {"applied_flux_density": ta(p["applied_flux_density"], "magnetic_flux_density")}),
               "motions": motions,
               "conductor_loss": vo(self.conductor_loss, "joule_power"),
               "motion": _plain(self.solved.motion_info),
               "accept_peclet": bool(p.get("accept_peclet", False)),
               "warnings": [d.code for d in self.warnings],
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, written as ``em.eddy_current3d`` writes
        them."""
        return em3._Magnetic3DResult.save(self, outdir)

    def _array_items(self):
        yield from self.arrays().items()


def summary_text(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: 3D steady moving conductors, on a 3d component",
           (f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}")]
    for mname, spec in (p.get("motion") or {}).items():
        if "translation" in spec:
            text = f"translation, velocity {_authored(doc, f'{where}.motion.{mname}.translation.velocity')}"
        else:
            text = ("rotation, angular_velocity "
                    f"{_authored(doc, f'{where}.motion.{mname}.rotation.angular_velocity')} about "
                    f"{_authored(doc, f'{where}.motion.{mname}.rotation.axis_direction')} through "
                    f"{_authored(doc, f'{where}.motion.{mname}.rotation.axis_point')}")
        out.append(f"  motion {mname}: {spec['region']}, {text}")
    coils = p.get("coils") or {}
    if coils:
        out.append("  coils " + "; ".join(f"{c}: {int(s['turns'])} turn(s), current "
                                          f"{_authored(doc, f'{where}.coils.{c}.current')}" for c, s in coils.items()))
    else:
        out.append(f"  applied_flux_density {_authored(doc, f'{where}.applied_flux_density')}")
    if p.get("flux_walls"):
        out.append(f"  flux_walls {t3.plain(p['flux_walls'])}; other outer faces natural (n x H = 0)")
    else:
        out.append("  outer faces natural (n x H = 0)")
    if p.get("accept_peclet"):
        out.append("  accept_peclet: an element Peclet number above 1 is run with a warning")
    out.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=96,
    validate=validate, run=run, summary=summary_text, result_types=(MovingConductor3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of em.moving_conductor3d; use run(document)",
    slots=all_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
