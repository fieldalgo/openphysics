# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.driven3d``: a driven time-harmonic electric field in a 3D guide with rectangular TE10 ports.

A format 0.3 document with one version 1 ``3d`` component meshed by ``mesh.element_size`` (the route of
``thermal.steady3d`` and ``em.cavity3d``'s mesh route) is solved with ``galerkin.maxwell3d``: the TE10
scattering matrix of the ports (``scattering_matrix_3d``) and, when fields are saved, the driven field
of each port in turn (``solve_time_harmonic_electric_field_3d``). Ports and absorbing faces are boundary
names of the component (box tags, named selections, provenance names); every other outer face is a
perfect electric conductor. A box, slab layer or extrude with ``"material": null`` is a perfect conductor inside
the guide: it is not meshed, its faces hold E_t = 0, and the mesh is graded to its sharp edges
(``conductor_edges``; ``mesh.conductor_edge_size``). Materials give ``relative_permittivity`` (real, or {re, im} with Im >= 0
under exp(-i omega t)); the solver takes mu_r = 1, so ``relative_permeability`` is refused.

Refused before meshing: no port, a name given twice or as both a port and an absorbing face, a name that
is not a boundary name, an element_order other than 1 or 2, a gain material or a permeability. Refused
after meshing, before any solve (``E-CONTRACT``, naming the port): a port that is not a planar rectangle
perpendicular to an axis, a square port, a port or absorbing face touching a non-vacuum region, and a
frequency outside the single-mode band of a port (both cutoffs printed). The solver's own checks make
these refusals; the kind names the boundary they concern.

``pml.pml_thickness`` puts a perfectly matched layer inside sides of the domain (``matched_layer``). Such a run solves again
with a stronger layer and reports the largest change of the scattering matrix, ``layer_return``: how much came back.
"""

from __future__ import annotations

import copy
import re
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import conductor_edges, matched_layer, results_common
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.driven3d"
RESULT_FORMAT = "simcase-em-driven3d-result/1"
#: the scattering layout: scattering.json and scattering.csv (``write_scattering``)
S_LAYOUT = "em-driven3d-s-v1"
#: the field layout of fields.npz when fields are saved (``simcase.export``: centroid VTU)
FIELD_LAYOUT = "em-driven3d-centroid-v1"
#: a port name becomes part of the VTU array names E_re_<port> and E_im_<port>
_PORT_NAME = re.compile(r"[A-Za-z0-9_.-]+")

# Free unknowns per element order above which a document is refused after meshing and before the solve
# (E-MESH-COUNT). The rule is the cavity kind's: 0.8 x the count at a 4 GiB peak. The peaks are from
# tests/simcase/em_driven3d_memory.py, measured on a toy guide (its docstring holds the table;
# Linux x86_64, numpy 2.5.4, scipy 1.18.1, scipy-openblas 0.3.34.106.0, one thread). 4 GiB lies
# between two measured points per order; linear interpolation gives
#   order 1: 31,682 (3.714 GiB) .. 38,543 (4.622 GiB) -> 33,844 at 4 GiB, x 0.8 = 27,076 -> 27,000;
#   order 2: 100,764 (3.770 GiB) .. 145,920 (7.244 GiB) -> 103,756 at 4 GiB, x 0.8 = 83,005 -> 83,000.
# The registered validation levels are inside: order 1 at m = 8 has 24,772 free unknowns, the limit is 9 %
# above it (a narrow margin); order 2 at m = 4 has 20,822. Order 2 at m = 8 (140,750) is not a registered
# level and is outside the limit. Peak memory depends on the mesh's shape and the BLAS build, so the limit
# is a guard, not a guarantee.
MAXIMUM_UNKNOWNS = {1: 27_000, 2: 83_000}
#: C of ``mesh_error_estimate`` per element order: chosen, not derived. On 80 hollow guides the measured phase error over
#: the estimate without C had the median 0.0046 (order 1) and 2.1e-4 (order 2), the largest 0.030 and 3.5e-4
PHASE_ERROR = {1: 0.02, 2: 3e-4}
#: the estimated error of the scattering parameters above which the mesh is reported (W-WAVELENGTH-MESH)
PHASE_ERROR_LIMIT = 0.05
#: the sum over the ports of the solver's ``higher_mode_error`` above which a port is too near (W-PORT-NEAR)
HIGHER_MODE_LIMIT = 0.02
#: the cutoff wavenumber, in pi / a, up to which the solver's ports absorb their modes (``higher_modes=True``)
ABSORBED_MODES = 5.5
#: the largest error of the scattering parameters with element_order 1 beside sharp conductor edges in the registered
#: cases, meshed by default at an element size of 1/5 of the guide's width (W-EDGE-ORDER)
ORDER_1_EDGE_ERROR = 0.14
_CSV_HEADER = ("frequency_hz", "port_out", "port_in", "magnitude", "phase_degrees", "re", "im")
_PERMEABILITY = ("em.driven3d takes non-magnetic materials (relative_permeability 1): the guide solver has no "
                 "permeability; remove relative_permeability")
_GAIN = ("the guide solver is passive: give Im relative_permittivity >= 0 (loss) under exp(-i omega t)")


def driven_slots():
    """The physics slots of em.driven3d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV"],
            "required": True},
           {"pattern": f"{p}.element_order", "kind": "enum", "values": [1, 2], "default": 1,
            "default_reason": "structural default: Whitney edge elements (element_order 1)"},
           {"pattern": f"{p}.ports", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.ports[]", "kind": "string"},
           {"pattern": f"{p}.absorbing", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.absorbing[]", "kind": "string"},
           {"pattern": f"{p}.pml", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.pml.pml_thickness", "kind": "structural", "forms": ["OBJECT"], "required": True},
           *({"pattern": f"{p}.pml.pml_thickness.{side}", "kind": "quantity", "quantity": "pml_thickness",
              "forms": ["QS", "AV"]} for side in matched_layer.SIDES),
           {"pattern": conductor_edges.KEY, "kind": "quantity", "quantity": "element_size", "forms": ["QS", "AV"]}]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["relative_permittivity"]}},
            {"pattern": "materials.*.relative_permittivity", "kind": "override", "required": True},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of driven guide documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of driven guide documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of driven guide documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one frequency"}]
    return tuple(out)


def _refuse(message, path=None, code="E-CONTRACT"):
    if code != "E-CONTRACT" and path and message.startswith(path + ": "):
        message = message[len(path) + 2:]
    raise DocumentError(message, path=path, code=code)


def entry(doc):
    """``(name, SI entry, path)`` of the one physics entry."""
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    return name, p, f"physics.{name}"


def _reads_3d(tree) -> bool:
    from .cavity_mesh import is_mesh_route_tree
    return is_mesh_route_tree(tree)


def _names(p, key):
    return list(p.get(key) or [])


def validate(doc) -> None:
    from . import geometry_builders3d as builders
    from . import thermal3d as t3
    from .mechanics3d import _check_name
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    name, p, path = entry(doc)
    if not _reads_3d(doc.data):
        _refuse(f"{TYPE} takes one version 1 3d geometry component meshed by mesh.element_size", "geometry")
    if "subdivision_count" in (doc.data.get("mesh") or {}):
        _refuse(f"mesh.subdivision_count: {TYPE} is meshed by mesh.element_size only", "mesh.subdivision_count")
    for key in ("minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}; use mesh.controls to refine the mesh "
                    "somewhere", f"mesh.{key}", "E-KEY-UNKNOWN")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    if builders.has_curved(comp):
        _refuse(f"{where}: {TYPE} takes boxes and slab layers; cylinders and spheres are not taken yet", where)
    background = comp.background.get("material") if isinstance(comp.background, dict) else None
    if background is None:
        _refuse(f"{TYPE} names its background: \"physmat:vacuum\" or a local material",
                f"{where}.background.material", "E-KEY-MISSING")
    materials = doc.si["materials"]
    used = [background]
    for i, feature in enumerate(comp.features):
        layers = feature.data.get("layers", []) if feature.type == "layers" else []
        if any("footprint" in lay for lay in layers):
            _refuse(f"{where}.features[{i}]: {TYPE} takes no footprint layers yet", f"{where}.features[{i}]")
        named = [lay.get("material") for lay in layers] if feature.type == "layers" else [feature.material]
        used += [m for m in named if m is not None]         # null: a perfect conductor, not meshed
    for mname in dict.fromkeys(used):
        if mname != "physmat:vacuum" and mname not in materials:
            _refuse(f"{where}: material {mname!r} is not \"physmat:vacuum\" or a name of materials",
                    f"{where}.background.material", "E-MATERIAL-UNKNOWN")
    authored_materials = doc.data.get("materials") or {}
    for mname, record in materials.items():
        if "relative_permeability" in ((authored_materials.get(mname) or {})):
            _refuse(f"materials.{mname}.relative_permeability: {_PERMEABILITY}",
                    f"materials.{mname}.relative_permeability")
        eps = complex(record.get("relative_permittivity", 1))
        authored = (authored_materials.get(mname) or {}).get("relative_permittivity")
        at = f"materials.{mname}.relative_permittivity"
        if eps.imag < 0:
            _refuse(f"{at}: {_GAIN}", at + (".im" if isinstance(authored, dict) else ""), "E-DOMAIN")
        if not eps.real > 0:
            _refuse(f"{at}: the guide solver takes a real part > 0 (got {eps.real:g})",
                    at + (".re" if isinstance(authored, dict) else ""), "E-DOMAIN")
    ports, absorbing = _names(p, "ports"), _names(p, "absorbing")
    if not ports:
        _refuse(f"{path}.ports: name at least one port (a boundary name)", f"{path}.ports", "E-KEY-MISSING")
    for key, names in (("ports", ports), ("absorbing", absorbing)):
        seen = set()
        for i, boundary in enumerate(names):
            if boundary in seen:
                _refuse(f"{path}.{key}[{i}]: {boundary!r} is listed twice", f"{path}.{key}[{i}]")
            seen.add(boundary)
    from ._csv_names import check
    for i, boundary in enumerate(ports):
        check(boundary, f"{path}.ports[{i}]")
        if not _PORT_NAME.fullmatch(boundary):
            _refuse(f"{path}.ports[{i}]: {boundary!r} names a VTU array of the driven field (E_re_<port>); use "
                    "letters, digits, \"_\", \"-\" and \".\" only", f"{path}.ports[{i}]")
    for i, boundary in enumerate(absorbing):
        if boundary in ports:
            _refuse(f"{path}.absorbing[{i}]: {boundary!r} is also a port; give each face one condition",
                    f"{path}.absorbing[{i}]")
    plan = t3._plan(doc, TYPE)
    for key, names in (("ports", ports), ("absorbing", absorbing)):
        for i, boundary in enumerate(names):
            _check_name(plan, comp, boundary, f"{path}.{key}[{i}]", "A port" if key == "ports" else "An absorbing face")
    _check_conductors(doc, comp, plan)
    _check_layer(doc, comp, plan)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}} (one frequency per document)", "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} plotting is not supported; set results.plots to false", "results.plots")


def _permittivity(doc, material) -> complex:
    return complex(1.0) if material == "physmat:vacuum" else complex(doc.si["materials"][material]["relative_permittivity"])


def _check_layer(doc, comp, plan) -> None:
    """The matched layer: ``matched_layer.check`` on the exact complex."""
    from .geometry_document import GeometryError
    _name, p, path = entry(doc)
    if "pml" in p and not comp.matched_layer:
        _refuse(f"{path}.pml.pml_thickness: name at least one side of the domain ({', '.join(matched_layer.SIDES)}) and its "
                "layer's thickness", f"{path}.pml.pml_thickness", "E-KEY-MISSING")
    if not comp.matched_layer:
        return
    faces = {f"{path}.{key}[{i}]": (name, conductor_edges.open_faces(plan.complex, comp, [name]))
             for key in ("ports", "absorbing") for i, name in enumerate(_names(p, key))}
    try:
        matched_layer.check(comp, plan.complex, doc.data, path, faces, lambda m: _permittivity(doc, m) == 1.0)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from None


def _check_conductors(doc, comp, plan) -> None:
    """The perfect conductors inside the guide: ``mesh.conductor_edge_size`` needs one, and each has sides along the
    axes (``conductor_edges.sharp_edges``)."""
    from .geometry_document import GeometryError
    cx = plan.complex
    if cx is None or not any(c.void for c in cx.cells):
        if "conductor_edge_size" in (doc.data.get("mesh") or {}):
            _refuse(f"{conductor_edges.KEY}: the component has no perfect conductor (a feature with \"material\": null) "
                    "to grade the mesh to; remove it", conductor_edges.KEY)
        return
    try:
        conductors(doc, cx)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from None


def conductors(doc, cx) -> dict | None:
    """``{"sharp_edges": count, "edge_size": metres or None}`` of the perfect conductors in the complex ``cx`` of a
    document, ``edge_size`` the smallest size the mesh is graded to there (None: not graded); None without a conductor."""
    from .geometry_engine3d import _mesh_options, _metres, region_sizes
    if cx is None or not any(c.void for c in cx.cells):
        return None
    comp = doc.component
    opts = _mesh_options(doc.data, comp)
    region_h, spec = region_sizes(cx, comp, opts)[0], opts["conductor_edges"]
    if not region_h:                                        # nothing is meshed: refused by the mesher, in its words
        return {"sharp_edges": 0, "edge_size": None}
    edges = conductor_edges.sharp_edges(cx, region_h, conductor_edges.open_faces(cx, comp, spec["open"]))
    sizes = [n for n in (conductor_edges.edge_size(e.size, spec["size"]) for e in edges) if n is not None]
    return {"sharp_edges": len(edges), "edge_size": _metres(min(sizes)) if sizes else None}


def _report_conductors(doc, built, order) -> dict | None:
    """``conductors`` of a solved document, with ``I-MESH-CONDUCTOR-EDGES`` of the mesh, and ``W-EDGE-ORDER`` for element_order 1 beside sharp edges."""
    from physmat.units import Diagnostic
    from .diagnostics import report_late
    found = None if built is None else conductors(doc, built.complex)
    if found is None:
        return None
    for d in built.diagnostics:
        if d.code == conductor_edges.NOTE:
            report_late(doc, d)
    if order == 1 and found["sharp_edges"]:
        report_late(doc, Diagnostic("W-EDGE-ORDER", f"{entry(doc)[2]}.element_order", (
            f"the field is unbounded at a sharp conductor edge, and element_order 1 was off by up to "
            f"{ORDER_1_EDGE_ERROR:.2g} in the scattering parameters of the checked cases; use element_order 2")))
    return found


def tagged_mesh(doc, mesh, built, names):
    """``(mesh, {name: tag})`` of ``names`` ({name: its document path}): a name that is a face tag keeps it; any
    other name's triangles go under ``selection:<name>`` on a shallow copy, taken out of the tags they overlap.
    Refused: two names sharing a mesh face."""
    from . import thermal3d_natural
    from .mechanics3d import with_face_tags
    extra, tags, owner = {}, {}, {}
    for name, where in names.items():
        faces = thermal3d_natural.selection_faces(doc, mesh, built, name)
        if not len(faces):
            _refuse(f"{name!r} selects no mesh face", where, "E-SELECTION-UNKNOWN")
        keys = thermal3d_natural.face_keys(faces)
        other = next((owner[f] for f in keys if f in owner), None)
        if other is not None:
            _refuse(f"{where}: {name!r} shares mesh faces with {other!r}; give each face one condition", where)
        owner.update(dict.fromkeys(keys, name))
        tags[name] = name if name in mesh.tagged_faces else f"selection:{name}"
        if name not in mesh.tagged_faces:
            extra[tags[name]] = faces
    return with_face_tags(mesh, extra), tags


def solver_call(doc, mesh, built):
    """``(its mesh, the keyword arguments of scattering_matrix_3d, {name: tag})`` of a validated document on
    its mesh. Nothing is solved."""
    from . import thermal3d as t3
    _name, p, path = entry(doc)
    ports, absorbing = _names(p, "ports"), _names(p, "absorbing")
    mesh, tags = tagged_mesh(doc, mesh, built, {
        name: f"{path}.{key}[{i}]" for key, names in (("ports", ports), ("absorbing", absorbing))
        for i, name in enumerate(names)})
    table = t3._region_materials(doc, mesh)
    values = {region: _permittivity(doc, m) for region, m in table.items()}
    permittivity = next(iter(values.values())) if len(set(values.values())) == 1 else values
    kwargs = {"frequency": float(p["frequency"]), "relative_permittivity": permittivity,
              "port_faces": [tags[n] for n in ports], "absorbing_faces": [tags[n] for n in absorbing] or None,
              "element_order": int(p.get("element_order", 1)), "higher_modes": True}
    if doc.component.matched_layer:
        from .geometry_engine3d import _metres
        kwargs["pml"] = matched_layer.solver_layer(doc.component, _metres)
    return mesh, kwargs, tags


def _edge_keys(pairs, n):
    pairs = np.sort(np.asarray(pairs, dtype=np.int64), axis=1)
    return np.unique(pairs[:, 0] * n + pairs[:, 1])


def free_unknowns(mesh, open_tags, element_order) -> int:
    """The solver's free unknowns of ``mesh``, counted from the mesh alone: every boundary face not under
    ``open_tags`` (ports and absorbing faces) is a perfect conductor. Order 1 (Whitney): one per edge not on
    such a face. Order 2: two per such edge and two per face (interior or open boundary)."""
    n = mesh.num_nodes
    tets = np.asarray(mesh.tets[:, :4], dtype=np.int64)
    edges = _edge_keys(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), n)
    faces = np.unique(np.sort(tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3), axis=1), axis=0)
    boundary = np.sort(np.asarray(mesh.boundary_faces(), dtype=np.int64).reshape(-1, 3), axis=1)
    opened = [np.sort(np.asarray(mesh.tagged_faces[t], dtype=np.int64).reshape(-1, 3), axis=1) for t in open_tags]
    opened = np.unique(np.concatenate(opened), axis=0) if opened else np.zeros((0, 3), dtype=np.int64)

    def keys(f):
        return (f[:, 0] * n + f[:, 1]) * n + f[:, 2]
    pec = boundary[~np.isin(keys(boundary), keys(opened))]
    held = _edge_keys(pec[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2), n) if len(pec) else np.zeros(0, np.int64)
    free_edges = len(edges) - len(held)
    if element_order == 1:
        return int(free_edges)
    return int(2 * free_edges + 2 * (len(faces) - len(pec)))


def _without_edge_grading(doc, order) -> tuple:
    """``(free unknowns without the grading to the conductor edges, the size there in m)``, or None without one."""
    from . import thermal3d as t3
    from .geometry_engine3d import _mesh_options, region_sizes
    cx = t3._plan(doc, TYPE).complex
    found = conductors(doc, cx)
    if found is None or found["edge_size"] is None:
        return None
    largest = max(region_sizes(cx, doc.component, _mesh_options(doc.data, doc.component))[0].values())
    data = copy.deepcopy(doc.data)
    data["mesh"]["conductor_edge_size"] = f"{largest}e-12 m"             # at the element size: not graded
    plain = Document.from_dict(data)
    plain.validate()
    mesh, _route, built = t3.build(plain)
    mesh, kwargs, _tags = solver_call(plain, mesh, built)
    return free_unknowns(mesh, list(kwargs["port_faces"]) + list(kwargs["absorbing_faces"] or []), order), found["edge_size"]


def _thin_layer_words(doc, order) -> str:
    from .geometry_engine3d import _mesh_options
    comp = doc.component
    return matched_layer.thin_words(comp, order, _mesh_options(doc.data, comp)["size"])


def check_size(mesh, kwargs, doc=None) -> int:
    """``E-MESH-COUNT`` when the free unknowns exceed ``MAXIMUM_UNKNOWNS`` of the element order; the count. With ``doc``,
    the refusal of a mesh graded to conductor edges says what the grading adds (the document is meshed without it)."""
    order = int(kwargs["element_order"])
    count = free_unknowns(mesh, list(kwargs["port_faces"]) + list(kwargs["absorbing_faces"] or []), order)
    limit = MAXIMUM_UNKNOWNS[order]
    if count > limit:
        thin = "" if doc is None else _thin_layer_words(doc, order)
        if thin:
            _refuse(f"mesh.element_size: {count:,} free unknowns at element_order {order}; the limit is {limit:,}.{thin}, or use a "
                    "larger mesh.element_size if that is not enough.", "mesh.element_size", "E-MESH-COUNT")
        graded = None if doc is None else _without_edge_grading(doc, order)
        if graded is not None:
            plain, near = graded
            _refuse(f"mesh.element_size: {count:,} free unknowns at element_order {order}; the limit is {limit:,}. The mesh "
                    f"is graded to {near:.3g} m at the sharp conductor edges; without that it has {plain:,}. "
                    + (f"Use a larger {conductor_edges.KEY} or a larger mesh.element_size." if plain <= limit else
                       "Use a larger mesh.element_size."), "mesh.element_size", "E-MESH-COUNT")
        _refuse(f"mesh.element_size: {count:,} free unknowns at element_order {order}; the limit is {limit:,} "
                f"({MAXIMUM_UNKNOWNS[3 - order]:,} at element_order {3 - order}). Use a larger mesh.element_size; "
                "the factorization's memory grows quickly with the count.", "mesh.element_size", "E-MESH-COUNT")
    return count


def mesh_error_estimate(mesh, kwargs) -> tuple:
    """``(E, region, elements per wavelength there, mean element size)``: the phase error of a wave that crosses the guide once, from the
    mesh alone, and the region with the largest part of it.

    A wave of wavenumber k on tetrahedra of size h is off by a fraction C (k h)^(2p) of k^2, so its phase along a length
    dl is off by C (k h)^(2p) k^2 dl / (2 beta), beta the TE10 constant of the region. The length is the region's volume
    over the port's area, shortened to the decay length where the material is lossy. ``PHASE_ERROR`` is C. A matched layer is
    left out, and a domain that opens beside the port is no longer than its diagonal."""
    from scipy.constants import speed_of_light
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)[:, :4]
    regions, names, volume = np.asarray(mesh.regions), list(mesh.region_names), np.asarray(mesh.volumes())
    order, k0 = int(kwargs["element_order"]), 2.0 * np.pi * float(kwargs["frequency"]) / speed_of_light
    area = side = 0.0
    for tag in kwargs["port_faces"]:
        corner = nodes[np.asarray(mesh.tagged_faces[tag], dtype=int)]
        here = 0.5 * float(np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1).sum())
        if here > area:
            area, side = here, float(np.ptp(corner.reshape(-1, 3), axis=0).max())
    size = np.mean([np.linalg.norm(nodes[tets[:, i]] - nodes[tets[:, j]], axis=1) for i in range(4) for j in range(i)],
                   axis=0)
    given = kwargs["relative_permittivity"]
    parts, shorter = {}, 1.0
    if kwargs.get("pml") is not None:
        layered = np.isin(regions, [i for i, name in enumerate(names) if name.startswith(matched_layer.PREFIX)])
        regions = np.where(layered, -1, regions)
        box = np.subtract(kwargs["pml"].upper_corner_position, kwargs["pml"].lower_corner_position)
        shorter = min(1.0, float(np.linalg.norm(box)) * area / float(volume[~layered].sum()))
    for i, name in enumerate(names):
        mine = regions == i
        if not mine.any():
            continue
        eps = complex(given[name] if isinstance(given, dict) else given)
        k = k0 * np.sqrt(eps.real)
        beta = np.sqrt(eps * k0 ** 2 - (np.pi / side) ** 2 + 0j)
        decay = 2.0 * abs(beta.imag) * float(volume[mine].sum()) / area
        share = -np.expm1(-decay) / decay if decay > 0 else 1.0
        part = float(np.sum(volume[mine] * (k * size[mine]) ** (2 * order))) / area * shorter
        parts[name] = (PHASE_ERROR[order] * k * k * part * share / (2.0 * max(abs(beta), 1e-3 * k0)),
                       2.0 * np.pi / (k * float(np.average(size[mine], weights=volume[mine]))))
    worst = max(parts, key=lambda name: parts[name][0])
    return sum(v[0] for v in parts.values()), worst, parts[worst][1], float(np.average(size, weights=volume))


def warn_wavelength(doc, mesh, kwargs) -> None:
    """``W-WAVELENGTH-MESH``, once for a document, when ``mesh_error_estimate`` is above ``PHASE_ERROR_LIMIT``."""
    from physmat.units import Diagnostic
    from .diagnostics import report_late
    error, region, count, mean = mesh_error_estimate(mesh, kwargs)
    if error <= PHASE_ERROR_LIMIT:
        return
    order, size = int(kwargs["element_order"]), float(doc.si["mesh"]["element_size"])
    tags = list(kwargs["port_faces"]) + list(kwargs["absorbing_faces"] or [])
    advice = []
    for p in range(order, 3):
        there = mesh_error_estimate(mesh, {**kwargs, "element_order": p})[0]
        needed = min(size, mean) * min((0.8 * PHASE_ERROR_LIMIT / there) ** (1.0 / (2 * p)), 1.0)
        # the unknowns grow as the cube of the refinement; a mesh over the kind's limit would be refused
        if free_unknowns(mesh, tags, p) * (min(size, mean) / needed) ** 3 <= MAXIMUM_UNKNOWNS[p]:
            length = f"{needed:.2g} m or less"
            advice.append(length if p == order else f"element_order 2 with {length}")
    path = "mesh.element_size"
    found = Diagnostic("W-WAVELENGTH-MESH", path, (
        f"the elements are too long for the wavelength: region {region!r} has {count:.2g} per wavelength in its material, "
        f"and the scattering parameters may be off by about {min(error, 1.0):.2g} or more at element_order {order}. The "
        f"element_size is {size:.3g} m; "
        + (f"try {' or '.join(advice)}, which aims below {PHASE_ERROR_LIMIT:g}, and compare" if advice else
           "a mesh fine enough is over this kind's limit of unknowns: shorten the guide or lower the frequency")))
    report_late(doc, found)


def warn_near_ports(doc, mesh, kwargs, error) -> None:
    """``W-PORT-NEAR`` when the ports' ``higher_mode_error`` (P, P) of the solve adds up to more than ``HIGHER_MODE_LIMIT`` for
    a driven port. It falls as exp(-2 alpha d) with the distance d, alpha the decay of the slowest mode that the ports leave out,
    which gives the length to add at each port that has more than its share of half the limit."""
    from physmat.units import Diagnostic
    from scipy.constants import speed_of_light
    from .diagnostics import report_late
    total = float(np.sum(error, axis=0).max())
    if total <= HIGHER_MODE_LIMIT:
        return
    names, share = _names(entry(doc)[1], "ports"), 0.5 * HIGHER_MODE_LIMIT / len(error)
    k0, near = 2.0 * np.pi * float(kwargs["frequency"]) / speed_of_light, []
    for name, tag, worst in zip(names, kwargs["port_faces"], np.max(error, axis=1)):
        if worst > share:
            corner = np.asarray(mesh.nodes, dtype=float)[np.unique(mesh.tagged_faces[tag])]
            alpha = np.sqrt((ABSORBED_MODES * np.pi / np.ptp(corner, axis=0).max()) ** 2 - k0 ** 2)
            near.append(f"{name!r} by {np.log(worst / share) / (2.0 * alpha):.2g} m")
    report_late(doc, Diagnostic("W-PORT-NEAR", f"{entry(doc)[2]}.ports", (
        "a port is too near a discontinuity: it does not absorb the highest modes that reach it, so the scattering "
        f"parameters may be off by about {min(total, 1.0):.2g} however fine the mesh is. Lengthen the empty guide at "
        f"{' and '.join(near)} or more, and compare (the phase reference moves with the port)")))


def _returned(mesh, kwargs, matrix) -> float:
    """How much of the wave came back from the matched layer, estimated: the largest change of the scattering matrix with a
    stronger layer (``matched_layer.PROBES``) on the same mesh. A wave that returns from the layer's end or from its elements
    returns differently from the stronger layer; one that the layer takes in returns from neither."""
    from galerkin import maxwell3d
    first, change = np.asarray(matrix.scattering_parameter), 0.0
    for factor in matched_layer.PROBES:
        other = maxwell3d.scattering_matrix_3d(mesh, **{**kwargs, "pml": matched_layer.stronger(kwargs["pml"], factor)})
        change = max(change, float(np.max(np.abs(np.asarray(other.scattering_parameter) - first))))
    return change


def warn_returned(doc, returned) -> None:
    """``W-LAYER-RETURN`` when ``returned`` is above ``matched_layer.RETURN_LIMIT``."""
    from physmat.units import Diagnostic
    from .diagnostics import report_late
    if returned is None or returned <= matched_layer.RETURN_LIMIT:
        return
    report_late(doc, Diagnostic("W-LAYER-RETURN", f"{entry(doc)[2]}.pml.pml_thickness", (
        f"part of the wave comes back from the matched layer: a stronger layer changes the scattering parameters by "
        f"{min(returned, 1.0):.2g}. Make the layer thicker, use element_order 2 or smaller elements, or put the layer farther from "
        "the obstacle. Close to the cutoff of a guide that ends in the layer no layer absorbs well: raise the frequency or "
        "make the guide wider")))


def _geometry_refusal(exc, doc, tags):
    """A solver ValueError about a face, as the kind refusal E-CONTRACT naming the boundary name it concerns."""
    _name, _p, path = entry(doc)
    message = str(exc)
    for name, tag in tags.items():
        message = message.replace(repr(tag), repr(name))
    raise DocumentError(f"{path}: {message}", path=f"{path}.ports", code="E-CONTRACT") from exc


def run(doc, verbose=True):
    from . import thermal3d as t3
    from .geometry_document import GeometryError
    doc.validate()
    start = time.perf_counter()
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, start, verbose)


def _accepted(doc, mesh, caller):
    """``(validated copy, galerkin mesh, route, Mesh3DResult or None)`` of a document and a given mesh."""
    from . import thermal3d as t3
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    if doc.sole_physics()[1].get("type") != TYPE:
        raise DocumentError(f"{caller} takes an {TYPE} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh, builder="build_thermal3d_mesh")
    return doc, mesh, route, built


def solve_em_driven3d(doc, mesh, verbose=True):
    """Solve an ``em.driven3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result for the document,
    or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for bit, with no mesh
    time."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_em_driven3d")
    return _solve(doc, mesh, route, built, None, verbose)


def check_em_driven3d(document, mesh) -> None:
    """Refuse an ``em.driven3d`` document on a mesh as ``run`` refuses it before any solve: every port and absorbing
    face must select mesh faces, and the free unknowns must be within ``MAXIMUM_UNKNOWNS``. Nothing is solved; the
    solver's own port checks (a planar, non-square rectangle in vacuum, inside the single-mode band) come with the
    solve."""
    doc, mesh, _route, built = _accepted(document, mesh, "check_em_driven3d")
    solve_mesh, kwargs, _tags = solver_call(doc, mesh, built)
    check_size(solve_mesh, kwargs, doc)


def _solve(doc, mesh, route, built, start, verbose):
    """The solve of ``run`` on a meshed document. ``start`` is the time meshing began (``run``), or None for a
    given mesh, whose mesh time is 0."""
    from galerkin import maxwell3d
    given = start is None
    if given:
        start = time.perf_counter()
    from . import thermal3d
    thermal3d.add_mesh_warnings(doc, mesh, route, built)
    solve_mesh, kwargs, tags = solver_call(doc, mesh, built)
    check_size(solve_mesh, kwargs, doc)                  # E-MESH-COUNT, before any assembly
    meshed = start if given else time.perf_counter()
    from ._late_notes import GUIDE, noted
    fields = []
    with noted(doc, maxwell3d.AbsorbingFaceWarning, GUIDE, f"{entry(doc)[2]}.absorbing", names=tags):
        warnings.filterwarnings("ignore", category=maxwell3d.AbsorbingLayerWarning)     # ``_returned`` measures it
        try:
            matrix = maxwell3d.scattering_matrix_3d(solve_mesh, **kwargs)
        except ValueError as exc:
            _geometry_refusal(exc, doc, tags)
        returned = None if kwargs.get("pml") is None else _returned(solve_mesh, kwargs, matrix)
        if doc.si["results"]["save_fields"]:
            for tag in kwargs["port_faces"]:
                fields.append(maxwell3d.solve_time_harmonic_electric_field_3d(solve_mesh, driven_port=tag, **kwargs))
    found = _report_conductors(doc, built, int(kwargs["element_order"]))
    warn_wavelength(doc, solve_mesh, kwargs)
    warn_near_ports(doc, solve_mesh, kwargs, matrix.higher_mode_error)
    warn_returned(doc, returned)
    timings = {"mesh": meshed - start, "solve": time.perf_counter() - meshed}
    result = DrivenRunResult(doc, solve_mesh, route, kwargs, tags, np.asarray(matrix.scattering_parameter),
                             fields, timings, [], found, returned)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


@dataclass
class DrivenRunResult:
    """An em.driven3d result in SI under exp(-i omega t).

    ``scattering_parameter`` is the (P, P) TE10 scattering matrix of ``ports`` (in the document's order):
    S[q, d] is the power wave leaving at port q for unit incident power at port d. ``fields`` holds, when saved, galerkin's
    driven result for each port d in turn (edge line integrals in V, centroid field in V/m).
    """
    doc: Document
    mesh: object
    route: str
    solver_arguments: dict
    tags: dict
    scattering_parameter: np.ndarray
    fields: list
    timings: dict
    log: list
    #: ``conductors`` of the document: the sharp edges of its perfect conductors and the size the mesh has there
    conductors: dict | None = None
    #: how much came back from the matched layer, estimated (``_returned``); None without a layer
    layer_return: float | None = None

    @property
    def ports(self) -> list:
        return _names(entry(self.doc)[1], "ports")

    @property
    def frequency(self) -> float:
        return float(self.solver_arguments["frequency"])

    @property
    def element_order(self) -> int:
        return int(self.solver_arguments["element_order"])

    def result_lines(self) -> list:
        s = self.scattering_parameter
        lines = [f"frequency (Hz): {self.frequency:.12g}; element_order {self.element_order}; ports {self.ports}",
                 "time convention exp(-i omega t); S[q, d] = TE10 power wave at port q for unit incident power at port d"]
        if self.conductors is not None:
            size = self.conductors["edge_size"]
            lines.append(f"sharp conductor edges: {self.conductors['sharp_edges']}; the mesh is "
                         + ("not graded to them" if size is None else f"graded to {size:.6g} m there"))
        if self.layer_return is not None:
            lines.append(f"came back from the matched layer: about {self.layer_return:.2g} (the largest change of S with a "
                         "stronger layer; an estimate, not a bound)")
        for q, out in enumerate(self.ports):
            for d, inc in enumerate(self.ports):
                z = s[q, d]
                lines.append(f"S[{out}, {inc}] = {z.real:.12g}{z.imag:+.12g}i (|S| {abs(z):.8g})")
        return lines

    def arrays(self) -> dict:
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "scattering_parameter": self.scattering_parameter, "ports": np.array(self.ports, dtype=str),
               "frequency": np.float64(self.frequency), "element_order": np.int64(self.element_order),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "region_names": np.array(list(self.mesh.region_names), dtype=str)}
        if self.fields:
            out["field_layout"] = np.array(FIELD_LAYOUT)
            out["electric_field"] = np.stack([np.asarray(f.electric_field) for f in self.fields])
            out["electric_field_line_integral"] = np.stack([np.asarray(f.electric_field_line_integral)
                                                            for f in self.fields])
        return out

    def summary(self) -> dict:
        doc = self.doc
        name, p, path = entry(doc)
        s = self.scattering_parameter
        out = {"result_format": RESULT_FORMAT, "name": doc.si["name"], "physics_type": TYPE,
               "time_convention": results_common.TIME_CONVENTION,
               "diagnostics": [d.as_dict() for d in doc.diagnostics],
               "defaults_applied": list(doc.defaults_applied), "resolved_inputs": doc.resolved_inputs(),
               "timing": results_common.timing(self.timings["mesh"], self.timings["solve"]),
               "frequency": results_common.value_object(self.frequency, "frequency"),
               "element_order": self.element_order, "ports": self.ports,
               "absorbing": _names(p, "absorbing"), "other_faces": "pec",
               "mesh_route": self.route, "region_names": list(self.mesh.region_names),
               "mesh": {"nodes": int(len(self.mesh.nodes)), "tetrahedra": int(len(self.mesh.tets))},
               "scattering_parameter": [[{"re": float(z.real), "im": float(z.imag)} for z in row] for row in s],
               "scattering_parameter_layout": "S[q][d]: port q of ports, driven at port d of ports",
               "fields_saved": bool(self.fields)}
        if self.conductors is not None:
            size = self.conductors["edge_size"]
            out["mesh"]["conductor_edges"] = {
                "sharp_edges": self.conductors["sharp_edges"],
                "edge_size": None if size is None else results_common.value_object(size, "element_size")}
        if self.layer_return is not None:
            out["layer_return"] = self.layer_return
        out["field_units"] = {"node_coordinates": "m", "scattering_parameter": "1", "frequency": "Hz"}
        if self.fields:
            out["field_units"].update({"electric_field": "V/m", "electric_field_line_integral": "V"})
            out.update({"electric_field_location": "tetrahedron_centroid",
                        "edge_orientation": "low_node_index_to_high_node_index",
                        "field_driven_ports": self.ports})
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz", "scattering.json", "scattering.csv")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        np.savez_compressed(outdir / "fields.npz", **self.arrays(), metadata_json=results_common.metadata_json(summary))
        write_scattering(outdir, self.ports, [self.frequency], [self.scattering_parameter], self.element_order)
        return outdir


def write_scattering(outdir, ports, frequencies, matrices, element_order):
    """Write the ``em-driven3d-s-v1`` layout: ``scattering.json`` (ports, frequencies in Hz and, per
    frequency, S[q][d] as {re, im}) and ``scattering.csv`` (one row per frequency and port pair: the
    frequency, the output and input ports, |S|, its phase in degrees, re and im). Every number is written
    with ``repr`` so that reading it back gives the same float. Returns the two paths."""
    import csv
    import json
    import math
    outdir = Path(outdir)
    ports = [str(p) for p in ports]
    frequencies = [float(f) for f in frequencies]
    matrices = [np.asarray(m, dtype=complex) for m in matrices]
    if len(matrices) != len(frequencies) or any(m.shape != (len(ports), len(ports)) for m in matrices):
        raise ValueError("one (P, P) matrix per frequency, P the number of ports")
    record = {"layout": S_LAYOUT, "time_convention": results_common.TIME_CONVENTION,
              "element_order": int(element_order), "ports": ports, "frequency_unit": "Hz",
              "frequencies": frequencies, "matrix_index": "S[q][d]: port q of ports, driven at port d",
              "scattering_parameter": [[[{"re": float(z.real), "im": float(z.imag)} for z in row] for row in m]
                                       for m in matrices]}
    json_path, csv_path = outdir / "scattering.json", outdir / "scattering.csv"
    json_path.write_text(json.dumps(record, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(_CSV_HEADER)
        for f, m in zip(frequencies, matrices):
            for q, out in enumerate(ports):
                for d, inc in enumerate(ports):
                    z = complex(m[q, d])
                    writer.writerow([repr(f), out, inc, repr(abs(z)), repr(math.degrees(math.atan2(z.imag, z.real))),
                                     repr(z.real), repr(z.imag)])
    return json_path, csv_path


def read_scattering_json(path):
    """``(ports, frequencies, [matrix per frequency], element_order)`` of a ``scattering.json``."""
    import json
    record = json.loads(Path(path).read_text(encoding="utf-8"))
    if record.get("layout") != S_LAYOUT:
        raise ValueError(f"{path}: not an {S_LAYOUT} file")
    matrices = [np.array([[complex(z["re"], z["im"]) for z in row] for row in m]) for m in record["scattering_parameter"]]
    return record["ports"], record["frequencies"], matrices, record["element_order"]


def read_scattering_csv(path, ports):
    """``(frequencies, [matrix per frequency])`` of a ``scattering.csv``, ports in the given order."""
    import csv
    index = {p: i for i, p in enumerate(ports)}
    frequencies, matrices = [], {}
    with Path(path).open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if tuple(rows[0]) != _CSV_HEADER:
        raise ValueError(f"{path}: unexpected header {rows[0]}")
    for f, out, inc, _mag, _phase, re, im in rows[1:]:
        f = float(f)
        if f not in matrices:
            frequencies.append(f)
            matrices[f] = np.zeros((len(ports), len(ports)), dtype=complex)
        matrices[f][index[out], index[inc]] = complex(float(re), float(im))
    return frequencies, [matrices[f] for f in frequencies]


def summary_text(doc) -> str:
    from .cavity import _shown
    from . import thermal3d as t3
    doc.validate()
    name, p, path = entry(doc)
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom"
    absorbing = _names(p, "absorbing")
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE} on a 3d component, background {comp.background.get('material')}; "
            f"ports {_names(p, 'ports')}" + (f", absorbing {absorbing}" if absorbing else "")
            + (f", a matched layer on {list(comp.matched_layer)}" if comp.matched_layer else "")
            + "; every other outer face PEC\n"
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_shown(doc, 'mesh.element_size')}\n"
            f"  frequency {_shown(doc, f'{path}.frequency')}, element_order {int(p.get('element_order', 1))}")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=41,
    validate=validate, run=run, summary=summary_text, result_types=(DrivenRunResult,), fresh_output=True,
    stage_refusal="{stage} is a 2D stage; use run(document) for em.driven3d", slots=driven_slots(),
    geometry_3d=_reads_3d))
