# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.participating_radiation2d``: steady conduction and grey radiation in the same medium (headless).

Format 0.3 documents for ``galerkin.participating_radiation.solve_conduction_radiation``, planar, per metre of
depth, on one version 1 ``2d`` component meshed by ``mesh.element_size``. Every material gives a
``thermal_conductivity`` and an ``absorption_coefficient`` and may give a ``scattering_coefficient``. The physics
entry names the ``method`` ("p1" or "discrete-ordinates", the latter with ``angular_quadrature``) and the thermal
conditions of ``thermal.steady2d``. Every exterior edge is either a wall in ``wall_radiation``, with its emissivity, or
a line in ``symmetry``: no emissivity is assumed.

``radiation`` (a surface to its surroundings) and ``enclosure_radiation`` (surfaces across a gap) are other models and
are refused by name. The engine's warnings are carried into the document's diagnostics and the summary.
"""

from __future__ import annotations

import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import _radiation_error, em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

PHYSICS = "thermal.participating_radiation2d"
RESULT_FORMAT = f"{PHYSICS}-result-v1"
FIELD_LAYOUT = f"{PHYSICS}-p1-v1"
METHODS = ("p1", "discrete-ordinates")
#: triangles times directions: about 1 kB each with symmetry lines, whose directions are factorized together
MAXIMUM_CELL_DIRECTIONS = 8_000_000
BYTES_PER_CELL_DIRECTION = 1000
MATERIAL_KEYS = ("thermal_conductivity", "absorption_coefficient")
OPTIONAL_MATERIAL_KEYS = ("scattering_coefficient",)
WARNING_CODES = {"thin": "W-RADIATION-THIN", "layer": "W-RADIATION-LAYER", "negative": "W-RADIATION-NEGATIVE"}
BALANCE_KEYS = ("generated_heat_rate_per_depth", "reaction_heat_rate_per_depth", "outward_prescribed_heat_rate_per_depth",
                "outward_convective_heat_rate_per_depth")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + PHYSICS + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    structural = "structural default of heat documents"
    return (
        {"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
        {"pattern": f"{p}.method", "kind": "enum", "values": list(METHODS), "required": True},
        obj("angular_quadrature"),
        q("angular_quadrature.polar", "polar_direction_count", ("BC",), required=True),
        q("angular_quadrature.azimuthal", "azimuthal_direction_count", ("BC",), required=True),
        obj("wall_radiation", required=True), obj("wall_radiation.*"),
        q("wall_radiation.*.emissivity", "emissivity", ("BD", "AV"), required=True),
        {"pattern": f"{p}.symmetry", "kind": "structural", "forms": ["LIST"]},
        {"pattern": f"{p}.symmetry[]", "kind": "string"},
        obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
        obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
        obj("convection"), obj("convection.*"),
        q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
        q("convection.*.ambient_temperature", "ambient_temperature", required=True),
        q("heat_source_density", "heat_source_density", ("QS", "AV", "OBJECT"), default=None,
          default_reason="absent: no heat source (no value is assumed)"),
        q("heat_source_density.*", "heat_source_density"),
        refused("radiation", f"radiation is a surface's exchange with its surroundings; {PHYSICS} takes the walls of its "
                             "medium in wall_radiation"),
        refused("enclosure_radiation", f"enclosure_radiation is the exchange of surfaces across an empty gap; {PHYSICS} "
                                       "takes the walls of its medium in wall_radiation"),
        refused("natural_convection", f"{PHYSICS} takes convection with a constant coefficient only"),
        refused("thermal_conductivity", f"{PHYSICS} reads the medium's properties from materials.<m>"),
        refused("absorption_coefficient", f"{PHYSICS} reads the medium's properties from materials.<m>"),
        refused("scattering_coefficient", f"{PHYSICS} reads the medium's properties from materials.<m>"),
        {"pattern": "materials.*", "kind": "override", "library": "none",
         "reads": {PHYSICS: [*MATERIAL_KEYS, *OPTIONAL_MATERIAL_KEYS]}},
        {"pattern": "name", "kind": "override", "default": "untitled",
         "default_reason": "structural default: the document has no name"},
        {"pattern": "study", "kind": "override", "default": {"type": "single"},
         "default_reason": "structural default: one steady solve"},
        {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
         "default_reason": structural},
        {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": structural},
        {"pattern": "results.plots", "kind": "override", "default": False,
         "default_reason": structural + " (headless)"})


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if comps is None:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry with one component of dimension 2d and "
                            "mesh.element_size")
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes one version 1 component of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{PHYSICS} is planar; axisymmetric and 3d components are not "
                                                          "supported")
    return None


# ----------------------------------------------------------------------------- the document

def _note(doc, code, where, message):
    from physmat.units import Diagnostic
    found = Diagnostic(code, where, message)
    if not any(d.code == code and d.path == where and d.message == found.message for d in doc.diagnostics):
        doc.diagnostics.append(found)


def _hand_off(doc):
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    where = f"geometry.components.{doc.component.name}"
    region_mesh_settings_03(doc, f"a {PHYSICS} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {PHYSICS} needs a background material (the medium)",
                f"{where}.background.material", "E-KEY-MISSING")
    void = [r["name"] for r in h.regions() if r["material"] is None]
    if void:
        _refuse(f"{where}.features: {void[0]!r} is a void feature; {PHYSICS} has no radiation across a gap or around a "
                "body inside the medium", f"{where}.features")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {PHYSICS} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    return h


def _region_materials(h):
    return {"background": h.background["material"], **{r["name"]: r["material"] for r in h.regions()}}


def _check_materials(doc, h, method):
    materials = doc.si.get("materials") or {}
    for mname in dict.fromkeys(_region_materials(h).values()):
        where = f"materials.{mname}"
        if mname not in materials:
            _refuse(f"materials: {mname!r} is not a name of materials; a library material gives no "
                    "absorption_coefficient", "materials", "E-MATERIAL-UNKNOWN")
        values = materials[mname]
        for key in MATERIAL_KEYS:
            if key not in values:
                _refuse(f"{where}.{key}: {PHYSICS} needs {key}", f"{where}.{key}", "E-PROPERTY-MISSING")
        if isinstance(values["thermal_conductivity"], dict):
            _refuse(f"{where}.thermal_conductivity: {PHYSICS} takes a constant, not a temperature table",
                    f"{where}.thermal_conductivity")
        if not float(values["thermal_conductivity"]) > 0:
            _refuse(f"{where}.thermal_conductivity: must be > 0", f"{where}.thermal_conductivity", "E-DOMAIN")
        kappa, sigma = float(values["absorption_coefficient"]), float(values.get("scattering_coefficient", 0.0))
        for key, value in (("absorption_coefficient", kappa), ("scattering_coefficient", sigma)):
            if not value >= 0:
                _refuse(f"{where}.{key}: must not be negative", f"{where}.{key}", "E-DOMAIN")
        if method == "p1" and kappa+sigma == 0:
            _refuse(f"{where}.absorption_coefficient: method \"p1\" needs absorption or scattering in every region; a "
                    "transparent region takes \"discrete-ordinates\"", f"{where}.absorption_coefficient", "E-DOMAIN")


def _check_method(p, path):
    method, angles = p["method"], p.get("angular_quadrature")
    at = f"{path}.angular_quadrature"
    if method == "p1":
        if angles is not None:
            _refuse(f"{at}: directions belong to \"discrete-ordinates\"; method \"p1\" has none", at)
        return method
    if angles is None:
        _refuse(f"{at}: \"discrete-ordinates\" needs its directions, for example {{\"polar\": 4, \"azimuthal\": 16}}", at,
                "E-KEY-MISSING")
    if int(angles["azimuthal"]) % 4:
        _refuse(f"{at}.azimuthal: a multiple of 4", f"{at}.azimuthal", "E-DOMAIN")
    return method


def _check_boundaries(doc, h, p, path):
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for key in ("wall_radiation", "prescribed_temperature", "inward_heat_flux", "convection"):
        for tag in p.get(key) or {}:
            common.check_boundary_name(tag, f"{path}.{key}.{tag}", allowed, axis, what=key, interior=interior)
    mirror = common.check_boundary_list(p, "symmetry", path, allowed, axis, what="symmetry", interior=interior)
    for key in ("wall_radiation", "prescribed_temperature", "inward_heat_flux", "convection"):
        for i, tag in enumerate(mirror):
            if tag in (p.get(key) or {}):
                _refuse(f"{path}.symmetry[{i}]: {tag!r} is also in {key}; a symmetry line takes no other condition",
                        f"{path}.symmetry[{i}]")
    held = p.get("prescribed_temperature") or {}
    for tag, value in held.items():
        if not float(value) > 0:
            _refuse(f"{path}.prescribed_temperature.{tag}: an absolute temperature above 0 K",
                    f"{path}.prescribed_temperature.{tag}", "E-DOMAIN")
    for tag, value in (p["wall_radiation"]).items():
        if not 0 <= float(value["emissivity"]) <= 1:
            _refuse(f"{path}.wall_radiation.{tag}.emissivity: must lie in [0, 1]",
                    f"{path}.wall_radiation.{tag}.emissivity", "E-DOMAIN")
    for tag, value in (p.get("convection") or {}).items():
        at = f"{path}.convection.{tag}"
        if not float(value["heat_transfer_coefficient"]) >= 0:
            _refuse(f"{at}.heat_transfer_coefficient: must not be negative", f"{at}.heat_transfer_coefficient",
                    "E-DOMAIN")
        if not float(value["ambient_temperature"]) > 0:
            _refuse(f"{at}.ambient_temperature: an absolute temperature above 0 K", f"{at}.ambient_temperature",
                    "E-DOMAIN")
    for key in ("inward_heat_flux", "convection"):
        both = sorted(set(held) & set(p.get(key) or {}))
        if both:
            _refuse(f"{path}.{key}.{both[0]}: {both[0]!r} also has a prescribed_temperature", f"{path}.{key}.{both[0]}")
    if not held and not any(float(c["heat_transfer_coefficient"]) > 0 for c in (p.get("convection") or {}).values()):
        _refuse(f"{path}.prescribed_temperature: a steady document needs a prescribed temperature or a positive "
                "convection coefficient", f"{path}.prescribed_temperature", "E-KEY-MISSING")


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {PHYSICS} is steady; it takes {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; set results.plots to false", "results.plots")
    method = _check_method(p, path)
    h = _hand_off(doc)
    _check_materials(doc, h, method)
    names = set(_region_materials(h))
    source = p.get("heat_source_density")
    for region in source if isinstance(source, dict) else ():
        if region not in names:
            _refuse(f"{path}.heat_source_density.{region}: {region!r} is not a region (the regions: {sorted(names)})",
                    f"{path}.heat_source_density.{region}", "E-SELECTION-UNKNOWN")
    _check_boundaries(doc, h, p, path)
    if method == "p1" and len(names) == 1:
        # the engine's own measure, exact for one material on the rectangle; regions are measured when solved
        base = f"geometry.components.{doc.component.name}.domain"
        width, height = ((doc.pm(f"{base}.{a}max")-doc.pm(f"{base}.{a}min"))*1e-12 for a in "xy")
        m = (doc.si["materials"])[_region_materials(h)["background"]]
        beta = float(m["absorption_coefficient"])+float(m.get("scattering_coefficient", 0.0))
        thickness = beta*2*width*height/(width+height)
        if thickness < 1:
            _note(doc, WARNING_CODES["thin"], f"{path}.method",
                  f"method \"p1\" in a thin medium: the extinction times the mean beam length is {thickness:.2g}, below 1, "
                  "where the P1 approximation is poor; compare with \"discrete-ordinates\"")


# ----------------------------------------------------------------------------- solving

def solver_arguments(doc, region_materials) -> dict:
    """The keyword arguments of the engine call, in SI."""
    from galerkin.participating_radiation import AngularQuadrature
    _name, p, _path = common.entry(doc)
    materials = doc.si["materials"]

    def table(key, default=None):
        return {region: float(materials[m].get(key, default)) for region, m in region_materials.items()}
    out = {key: table(key) for key in MATERIAL_KEYS}
    if any("scattering_coefficient" in materials[m] for m in region_materials.values()):
        out["scattering_coefficient"] = table("scattering_coefficient", 0.0)
    out["method"] = p["method"]
    if p.get("angular_quadrature") is not None:
        out["quadrature"] = AngularQuadrature(polar=int(p["angular_quadrature"]["polar"]),
                                              azimuthal=int(p["angular_quadrature"]["azimuthal"]))
    out["wall_radiation"] = {tag: float(v["emissivity"]) for tag, v in p["wall_radiation"].items()}
    out["symmetry"] = tuple(p.get("symmetry") or ())
    out["prescribed_temperature"] = {tag: float(v) for tag, v in (p.get("prescribed_temperature") or {}).items()}
    if p.get("inward_heat_flux"):
        out["inward_heat_flux"] = {tag: float(v) for tag, v in p["inward_heat_flux"].items()}
    if p.get("convection"):
        out["convection"] = {tag: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                             for tag, c in p["convection"].items()}
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        out["heat_source_density"] = {r: float(source.get(r, 0.0)) for r in region_materials}
    elif source is not None:
        out["heat_source_density"] = float(source)
    return out


def _check_mesh(doc, mesh):
    """What needs the mesh: every exterior edge in one wall or symmetry name, and the size of the solve."""
    _name, p, path = common.entry(doc)
    owner = {}
    entries = ([(tag, f"{path}.wall_radiation.{tag}") for tag in p["wall_radiation"]]
               + [(tag, f"{path}.symmetry[{i}]") for i, tag in enumerate(p.get("symmetry") or ())])
    for key in ("prescribed_temperature", "inward_heat_flux", "convection"):
        for tag in p.get(key) or {}:
            if tag not in mesh.boundary_edges:
                _refuse(f"{path}.{key}.{tag}: no mesh edge lies on {tag!r}", f"{path}.{key}.{tag}", "E-SELECTION-UNKNOWN")
    for tag, at in entries:
        if tag not in mesh.boundary_edges:
            _refuse(f"{at}: no mesh edge lies on {tag!r}", at, "E-SELECTION-UNKNOWN")
        for edge in np.sort(np.asarray(mesh.boundary_edges[tag]), axis=1).tolist():
            other = owner.setdefault(tuple(edge), tag)
            if other != tag:
                _refuse(f"{at}: {tag!r} and {other!r} share an edge; each part of the boundary takes one entry in "
                        "wall_radiation or symmetry", at)
    mirror = set(p.get("symmetry") or ())
    for key in ("prescribed_temperature", "inward_heat_flux", "convection"):
        for tag in p.get(key) or {}:
            for edge in np.sort(np.asarray(mesh.boundary_edges[tag]), axis=1).tolist():
                if owner.get(tuple(edge)) in mirror:
                    _refuse(f"{path}.{key}.{tag}: {tag!r} shares an edge with the symmetry line {owner[tuple(edge)]!r}, "
                            "which no heat crosses", f"{path}.{key}.{tag}")
    t = np.asarray(mesh.triangles)
    edges, count = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0,
                             return_counts=True)
    missing = {tuple(e) for e in edges[count == 1].tolist()} - set(owner)
    if missing:
        left = sorted(tag for tag, rows in mesh.boundary_edges.items()
                      if missing & {tuple(e) for e in np.sort(np.asarray(rows), axis=1).tolist()})
        _refuse(f"{path}.wall_radiation: every exterior edge needs an emissivity in wall_radiation or a place in symmetry; "
                f"missing on {', '.join(map(repr, left))}", f"{path}.wall_radiation")
    angles = p.get("angular_quadrature")
    if angles is not None:
        directions = int(angles["polar"])*int(angles["azimuthal"])
        size = len(t)*directions
        if size > MAXIMUM_CELL_DIRECTIONS:
            told = told_apart(size, MAXIMUM_CELL_DIRECTIONS, spec=".3g")
            _refuse(f"{path}.angular_quadrature: {len(t)} triangles times {directions} directions is {told[0]}, above "
                    f"{told[1]} (up to {size*BYTES_PER_CELL_DIRECTION/1e9:.0f} GB of memory); use "
                    "fewer directions or a larger mesh.element_size", f"{path}.angular_quadrature", "E-DOMAIN")


def solve(doc, mesh, region_materials):
    """``(engine result, keyword arguments)``; the engine's warnings become the document's diagnostics."""
    from galerkin import participating_radiation as engine
    _name, p, path = common.entry(doc)
    _check_mesh(doc, mesh)
    kwargs = solver_arguments(doc, region_materials)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = engine.solve_conduction_radiation(mesh, **kwargs)
        except engine.HeatNewtonError as exc:
            _refuse(f"{path}: {exc}", path, "E-DOMAIN")
        except ValueError as exc:
            common.solver_refusal(exc, path)
    for w in caught:
        if not isinstance(w.message, engine.ParticipatingRadiationWarning):
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
            continue
        code = WARNING_CODES.get(w.message.topic, "W-RADIATION-ENGINE")
        where = f"{path}.method" if code == WARNING_CODES["thin"] else path
        if code == WARNING_CODES["thin"] and any(d.code == code for d in doc.diagnostics):
            continue                                                   # validate has given it
        _note(doc, code, where, str(w.message))
    return solved, kwargs


def participating_radiation2d_mesh(doc):
    """``(mesh, {region: material})`` of a document: the mesh ``run`` solves on."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = common.mesh(doc)
    return mesh, region_materials


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    start = time.perf_counter()
    solved, kwargs = solve(doc, mesh, region_materials)
    seconds = time.perf_counter()-start
    _radiation_error.after_solve(doc, mesh, kwargs, solved, common.entry(doc)[2], MAXIMUM_CELL_DIRECTIONS)
    result = ParticipatingRadiationRunResult(doc, mesh, region_materials, kwargs, solved,
                                             {"mesh": mesh_seconds, "solve": seconds}, [])
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class ParticipatingRadiationRunResult:
    """A result in SI, per metre of depth: ``solved`` is galerkin's ``ConductionRadiationResult``."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: object
    timings: dict
    log: list

    physics_type = PHYSICS
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def arrays(self) -> dict:
        s = self.solved
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "temperature": np.asarray(s.temperature), "incident_radiation": np.asarray(s.incident_radiation),
                "heat_flux": np.asarray(s.conductive_heat_flux),
                "radiative_heat_flux": np.asarray(s.radiative_heat_flux),
                "radiative_heat_source_density": np.asarray(s.radiative_heat_source_density)}

    def field_specs(self) -> dict:
        a = self.arrays()
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity"},
               "triangle_regions": {"quantity": None, "location": "triangles"},
               "temperature": {"quantity": "temperature", "location": "nodes"},
               "incident_radiation": {"quantity": "incident_radiation", "location": "nodes"},
               "heat_flux": {"quantity": "heat_flux", "location": "triangles", "components": ["x", "y"]},
               "radiative_heat_flux": {"quantity": "radiative_heat_flux", "location": "triangles",
                                       "components": ["x", "y"]},
               "radiative_heat_source_density": {"quantity": "radiative_heat_source_density", "location": "triangles"}}
        return {name: {**spec, "shape": list(a[name].shape)} for name, spec in out.items()}

    def wall_rates(self) -> dict:
        """``{wall: W/m}`` the net radiation into each wall of ``wall_radiation``, positive into the wall."""
        return {tag: self.solved.wall_rate(tag) for tag in self.solver_arguments["wall_radiation"]}

    def heat_rates(self) -> dict:
        """The totals of the engine's nodal heat rates, in W/m."""
        return {key: float(getattr(self.solved, key).sum()) for key in BALANCE_KEYS}

    def balances(self) -> dict:
        """Relative imbalances over the sum of magnitudes: of all heat, and of the radiation."""
        s, r = self.solved, self.heat_rates()
        parts = [np.asarray(getattr(s, key)) for key in BALANCE_KEYS]
        heat = (r[BALANCE_KEYS[0]]+r[BALANCE_KEYS[1]]-r[BALANCE_KEYS[2]]-r[BALANCE_KEYS[3]],
                sum(float(np.abs(a).sum()) for a in parts))
        a, b, c = (self.mesh.nodes[np.asarray(self.mesh.triangles)[:, i]] for i in range(3))
        area = ((b-a)[:, 0]*(c-a)[:, 1]-(b-a)[:, 1]*(c-a)[:, 0])/2
        medium, wall = s.radiative_heat_source_density*area, s.wall_radiative_heat_rate_per_depth
        radiation = (float(medium.sum()-wall.sum()), float(np.abs(medium).sum()+np.abs(wall).sum()))
        return {name: abs(top)/bottom if bottom else 0.0
                for name, (top, bottom) in (("heat", heat), ("radiation", radiation))}

    def result_lines(self) -> list:
        s = self.solved
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles",
                 f"temperature {float(s.temperature.min()):.6g} to {float(s.temperature.max()):.6g} K; "
                 f"{len(s.newton_residuals)-1} Newton steps, {s.gmres_iterations} transport sweeps"]
        lines += [f"{tag}: net radiation into the wall {rate:.8g} W/m" for tag, rate in self.wall_rates().items()]
        b = self.balances()
        lines.append(f"relative imbalance: heat {b['heat']:.2g}, radiation {b['radiation']:.2g}")
        lines += [f"{d.code} {d.path}: {d.message}" for d in self.doc.diagnostics if d.code.startswith("W-RADIATION")]
        return lines

    def summary(self) -> dict:
        vo = results_common.value_object
        doc, s, kwargs = self.doc, self.solved, self.solver_arguments
        name, _p, _path = common.entry(doc)
        regions, names = np.asarray(self.mesh.regions), list(self.mesh.region_names)
        q, b = kwargs.get("quadrature"), self.balances()
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian", "region_names": names,
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(names)},
               "mesh": {"nodes": len(self.mesh.nodes), "triangles": len(self.mesh.triangles),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "method": kwargs["method"],
               "angular_quadrature": None if q is None else {"polar": q.polar, "azimuthal": q.azimuthal},
               "refractive_index": 1, "symmetry": list(kwargs["symmetry"]),
               "wall_emissivity": dict(kwargs["wall_radiation"]),
               "minimum_temperature": vo(float(s.temperature.min()), "temperature"),
               "maximum_temperature": vo(float(s.temperature.max()), "temperature"),
               "wall_radiative_heat_rate_per_depth": {tag: vo(v, "wall_radiative_heat_rate_per_depth")
                                                      for tag, v in self.wall_rates().items()},
               **{key: vo(v, key) for key, v in self.heat_rates().items()},
               "relative_heat_imbalance": b["heat"], "relative_radiation_imbalance": b["radiation"],
               "newton_residuals": [float(v) for v in s.newton_residuals],
               "newton_steps": len(s.newton_residuals)-1, "transport_sweeps": int(s.gmres_iterations),
               "minimum_incident_radiation": vo(s.minimum_incident_radiation, "incident_radiation"),
               "negative_node_count": int(s.negative_node_count),
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        existing = [n for n in ("summary.json", "model.json", "log.txt", "fields.npz")
                    if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{PHYSICS} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    how = ("P1 approximation" if p["method"] == "p1" else
           f"discrete ordinates, {p['angular_quadrature']['polar']} x {p['angular_quadrature']['azimuthal']} directions")
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {PHYSICS}, steady conduction and grey radiation in the medium, per metre of depth",
             f"  {how}; refractive index 1, isotropic scattering"]
    for mname, m in doc.si["materials"].items():
        lines.append(f"  material {mname}: " + ", ".join(
            f"{key} {shown(doc, f'materials.{mname}.{key}')}" for key in (*MATERIAL_KEYS, *OPTIONAL_MATERIAL_KEYS)
            if key in m))
    lines.append("  walls: " + ", ".join(f"{tag} (emissivity {float(v['emissivity']):g})"
                                         for tag, v in p["wall_radiation"].items())
                 + ("; symmetry: " + ", ".join(p["symmetry"]) if p.get("symmetry") else ""))
    for key in ("prescribed_temperature", "inward_heat_flux", "convection"):
        if p.get(key):
            lines.append(f"  {key} on " + ", ".join(p[key]))
    if p.get("heat_source_density") is not None:
        lines.append(f"  heat_source_density {shown(doc, f'{path}.heat_source_density')}")
    lines.append(f"  walls without a thermal condition are insulated; element_size {shown(doc, 'mesh.element_size')}")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="participating_radiation2d", types=frozenset({PHYSICS}), precedence=89,
    validate=validate, run=run, summary=summary_text, result_types=(ParticipatingRadiationRunResult,),
    fresh_output=True, stage_refusal=f"{{stage}} is an EM 2D stage; use run(document) for {PHYSICS}", slots=_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
