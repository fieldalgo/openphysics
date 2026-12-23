# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.thin_film2d``: a thin liquid or gas film by the Reynolds equation, as a document (format 0.3).

A format 0.3 document with one version 1 component of dimension ``2d`` (the film seen from above, or a bearing surface
unrolled along its circumference; ``depth`` null, because the film's thickness is the gap), meshed by
``mesh.element_size`` on the region route of ``flow.stokes2d``, is solved by ``galerkin.thin_film``: ``film`` ``"liquid"``
(``solve_liquid_film``), ``"gas"`` (``solve_gas_film``) or ``"squeeze"`` (``solve_squeeze_film``). Forces are totals in N.

The materials name the regions and give ``dynamic_viscosity`` and, for the engine's inertia checks only,
``mass_density``. The physics entry gives the ``gap`` as a record (uniform, per region, linear or journal) and the keys
of its film (``FILM_KEYS``); a key of another film is refused at its path. A boundary no key names is sealed
(``I-DEFAULT-BOUNDARY``). A journal gap adds the bearing numbers: load, attitude angle, friction torque and Sommerfeld
number. Headless (Python and the CLI). See docs/packages/simcase/thin_film2d.md.
"""
from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register

PHYSICS = "flow.thin_film2d"
KIND_NAME = "thin_film2d"
RESULT_FORMAT = "flow.thin_film2d-result-v1"
FIELD_LAYOUT = "thin-film2d-p1-v1"
FILMS = ("liquid", "gas", "squeeze")
CAVITATIONS = ("mass-conserving", "reynolds", "none")
SLIP_MODELS = ("none", "first-order", "veijola")
_SLIP_KEYS = ("slip_model", "mean_free_path", "accommodation_coefficient")
#: film -> (keys it needs, keys it may take), besides ``type``, ``film`` and ``gap``
FILM_KEYS = {
    "liquid": (("prescribed_pressure",), ("wall_velocity", "cavitation", "cavitation_pressure", "prescribed_film_fraction")),
    "gas": (("prescribed_pressure", "absolute_pressure"), ("wall_velocity", *_SLIP_KEYS)),
    "squeeze": (("absolute_pressure", "displacement", "frequency", "vented_boundaries"), _SLIP_KEYS)}
#: gap type -> the keys of its record besides ``type``, all required
GAP_KEYS = {"uniform": ("gap",), "per_region": ("gap_per_region",), "linear": ("gap", "gradient"),
            "journal": ("radius", "radial_clearance", "eccentricity_ratio", "smallest_gap_at")}
#: a vented mesh edge longer than this share of the edge layer warns; at 0.5 the damping is up to about 2 % low
EDGE_LAYER_SHARE = 0.3
#: relative slack on 2 pi R, for circumferences typed as decimals, and the largest shortfall that warns
CLOSED_SLACK, NEARLY_CLOSED = 1e-6, 1e-2
#: a mesh of the region route has about this many nodes per (area / element size^2); seconds of one solve per film,
#: a n^b, fitted on five meshes (docs/packages/simcase/thin_film2d.md, "Cost")
NODES_PER_CELL = 2.1
SECONDS = {"liquid": (9.6e-6, 1.21), "gas": (4.4e-5, 0.96), "squeeze": (2.8e-6, 1.21)}

#: what the engine takes and a document does not, refused by name
_REFUSED = {
    "film_gap_rate": "a document's gap does not change in time (galerkin.thin_film takes film_gap_rate)",
    "gap_moves_with": "a document's gap is fixed in space (galerkin.thin_film takes gap_moves_with)",
    "periodic_boundaries": "edges are not joined in documents: a full bearing has a groove line, whose pressure both ends "
                           "of the rectangle carry (galerkin.thin_film takes periodic_tags)",
    "initial_film_fraction": "the film is steady in documents (galerkin.thin_film.solve_transient_liquid_film solves it in "
                             "time)",
}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def film_slots():
    """The physics slots of ``flow.thin_film2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + PHYSICS + "}"
    obj = lambda pattern, **extra: {"pattern": pattern, "kind": "structural", "forms": ["OBJECT"], **extra}
    q = lambda pattern, quantity, forms=("QS", "AV"), **extra: {"pattern": pattern, "kind": "quantity", "quantity": quantity,
                                                                "forms": list(forms), **extra}
    enum = lambda pattern, values, **extra: {"pattern": pattern, "kind": "enum", "values": list(values), **extra}
    out = [enum(f"{p}.type", [PHYSICS], required=True), enum(f"{p}.film", FILMS, required=True),
           obj(f"{p}.gap", required=True), enum(f"{p}.gap.type", GAP_KEYS, required=True),
           q(f"{p}.gap.gap", "gap"), obj(f"{p}.gap.gap_per_region"), q(f"{p}.gap.gap_per_region.*", "gap"),
           q(f"{p}.gap.gradient", "gap_gradient", ("SL",)),
           q(f"{p}.gap.radius", "radius"), q(f"{p}.gap.radial_clearance", "radial_clearance"),
           q(f"{p}.gap.eccentricity_ratio", "eccentricity_ratio", ("BD", "AV")),
           q(f"{p}.gap.smallest_gap_at", "length"),
           obj(f"{p}.prescribed_pressure"), q(f"{p}.prescribed_pressure.*", "prescribed_pressure"),
           obj(f"{p}.wall_velocity"), q(f"{p}.wall_velocity.*", "wall_velocity", ("SL", "TA")),
           enum(f"{p}.cavitation", CAVITATIONS), q(f"{p}.cavitation_pressure", "cavitation_pressure"),
           obj(f"{p}.prescribed_film_fraction"),
           q(f"{p}.prescribed_film_fraction.*", "prescribed_film_fraction", ("BD", "AV")),
           q(f"{p}.absolute_pressure", "absolute_pressure"),
           enum(f"{p}.slip_model", SLIP_MODELS), q(f"{p}.mean_free_path", "mean_free_path"),
           q(f"{p}.accommodation_coefficient", "accommodation_coefficient", ("BD", "AV")),
           q(f"{p}.displacement", "displacement"), q(f"{p}.frequency", "frequency"),
           {"pattern": f"{p}.vented_boundaries", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.vented_boundaries[]", "kind": "string"}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PHYSICS: ["dynamic_viscosity", "mass_density"]}}]
    return tuple(out + common.common_slots("thin film documents", True))


def _refuse_03(tree):
    """A thin film document has a version 1 block with one ``2d`` component."""
    message = f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 2d (the film's plane)"
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", message)
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", message)
    return None


# ----------------------------------------------------------------------------- validation

def _domain(doc):
    """``(xmin, xmax, ymin, ymax)`` of the component's domain in metres."""
    return tuple(int(doc.component.domain[k]) / 10**12 for k in ("xmin", "xmax", "ymin", "ymax"))              # exact, in pm


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_materials_table_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"{PHYSICS} takes a version 1 geometry block with exactly one 2d component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    if comp.depth is not None:
        _refuse(f"{where}.depth: write null: a film's thickness is its gap (physics.<name>.gap), and forces are totals "
                "over the component's area", f"{where}.depth")
    region_mesh_settings_03(doc, f"a {PHYSICS} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {PHYSICS} needs a background material (the fluid); a hole is a void feature",
                f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {PHYSICS} document refuses a feature that contributes nothing.", f"{where}.features")
    mesh_controls_03(doc, h)
    region_materials_table_03(doc, h, ("dynamic_viscosity",), PHYSICS, "flow properties")
    _check_materials(doc, h)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {PHYSICS} takes {{"type": "single"}} (steady, or harmonic at the entry\'s frequency)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; set results.plots to false", "results.plots")
    _check_keys(p, path)
    regions = {"background"} | {r["name"] for r in h.regions() if r["material"] is not None}
    _check_gap(doc, p["gap"], f"{path}.gap", regions)
    _check_values(p, path)
    _check_boundaries(doc, h, p, path)


def _check_materials(doc, h):
    materials = doc.si.get("materials") or {}
    used = list(dict.fromkeys([h.background["material"]] + [r["material"] for r in h.regions() if r["material"] is not None]))
    densities = {}
    for m in used:
        for key in ("dynamic_viscosity", "mass_density"):
            if key in materials[m] and not isinstance(materials[m][key], (int, float)):
                _refuse(f"materials.{m}.{key}: {PHYSICS} takes one constant value", f"materials.{m}.{key}")
        densities[m] = materials[m].get("mass_density")
    if len(set(densities.values())) > 1:
        m = next(m for m in used if densities[m] != densities[used[0]])
        _refuse(f"materials.{m}.mass_density: give the same mass_density in every region's material, or in none: it feeds one "
                "inertia check of the whole film", f"materials.{m}.mass_density")


def _check_keys(p, path):
    film = p["film"]
    needed, optional = FILM_KEYS[film]
    for key in p:
        if key not in ("type", "film", "gap", *needed, *optional):
            takers = [f for f, (a, b) in FILM_KEYS.items() if key in a or key in b]
            _refuse(f"{path}.{key}: film {film!r} does not take {key}" + (f" (film {' or '.join(map(repr, takers))} does)"
                                                                         if takers else ""), f"{path}.{key}")
    for key in needed:
        if key not in p or (isinstance(p[key], (dict, list)) and not p[key]):
            why = {"prescribed_pressure": ": name at least one boundary; without a pressure level the film is not determined",
                   "vented_boundaries": ": name at least one boundary at the ambient pressure"}.get(key, "")
            _refuse(f"{path}.{key}: film {film!r} needs {key}{why}", f"{path}.{key}", "E-KEY-MISSING")
    if film == "liquid":
        model = p.get("cavitation", CAVITATIONS[0])
        if model == "none" and "cavitation_pressure" in p:
            _refuse(f'{path}.cavitation_pressure: it has no meaning with cavitation "none"', f"{path}.cavitation_pressure")
        if model != "none" and "cavitation_pressure" not in p:
            _refuse(f"{path}.cavitation_pressure: cavitation {model!r} needs the pressure at which the film breaks up, on the "
                    "scale of prescribed_pressure", f"{path}.cavitation_pressure", "E-KEY-MISSING")
        if model != "mass-conserving" and "prescribed_film_fraction" in p:
            _refuse(f'{path}.prescribed_film_fraction: only cavitation "mass-conserving" knows a film fraction (got {model!r})',
                    f"{path}.prescribed_film_fraction")
    else:
        slip = p.get("slip_model", "none")
        if slip != "none" and "mean_free_path" not in p:
            _refuse(f"{path}.mean_free_path: slip_model {slip!r} needs the mean free path at the ambient pressure",
                    f"{path}.mean_free_path", "E-KEY-MISSING")
        if slip == "none" and "mean_free_path" in p:
            _refuse(f"{path}.mean_free_path: give a slip_model with it", f"{path}.mean_free_path")
        if slip != "first-order" and "accommodation_coefficient" in p:
            _refuse(f'{path}.accommodation_coefficient: only slip_model "first-order" takes it (got {slip!r})',
                    f"{path}.accommodation_coefficient")


def _check_gap(doc, gap, at, regions):
    kind = gap["type"]
    for key in gap:
        if key != "type" and key not in GAP_KEYS[kind]:
            _refuse(f"{at}.{key}: a {kind!r} gap takes {', '.join(GAP_KEYS[kind])}", f"{at}.{key}", "E-KEY-UNKNOWN")
    for key in GAP_KEYS[kind]:
        if key not in gap:
            _refuse(f"{at}.{key}: a {kind!r} gap needs {key}", f"{at}.{key}", "E-KEY-MISSING")
    x0, x1, y0, y1 = _domain(doc)
    if kind == "per_region":
        table = gap["gap_per_region"]
        if set(table) != regions:
            odd = sorted(set(table) ^ regions)[0]
            _refuse(f"{at}.gap_per_region: give one gap for each material region {sorted(regions)} (got {sorted(table)})",
                    f"{at}.gap_per_region.{odd}" if odd in table else f"{at}.gap_per_region", "E-SELECTION-UNKNOWN")
        for region, value in table.items():
            if not float(value) > 0:
                _refuse(f"{at}.gap_per_region.{region}: a gap must be > 0", f"{at}.gap_per_region.{region}", "E-DOMAIN")
    elif kind in ("uniform", "linear"):
        lowest = float(gap["gap"])
        if kind == "linear":
            if len(gap["gradient"]) != 2:
                _refuse(f"{at}.gradient: two numbers [along x, along y]", f"{at}.gradient", "E-VALUE-FORM")
            gx, gy = (float(g) for g in gap["gradient"])
            lowest += min(gx * (x1 - x0), 0.0) + min(gy * (y1 - y0), 0.0)
        if not lowest > 0:
            _refuse(f"{at}.gap: the gap must be > 0 over the whole domain (its smallest value is {lowest:.6g} m)", f"{at}.gap",
                    "E-DOMAIN")
    else:
        around, length = 2 * math.pi * float(gap["radius"]), x1 - x0
        if length > around * (1 + CLOSED_SLACK):
            told = told_apart(length, around, spec=".9g")
            _refuse(f"{at}.radius: the component is {told[0]} m long in x, more than the circumference 2 pi R = {told[1]} m",
                    f"{at}.radius", "E-DOMAIN")


def nearly_closed(doc):
    """The warning of a journal whose rectangle ends less than 1 % of the circumference short of closing, or None."""
    _name, p, path = common.entry(doc)
    if p["gap"]["type"] != "journal":
        return None
    x0, x1, _y0, _y1 = _domain(doc)
    around = 2 * math.pi * float(p["gap"]["radius"])
    short = 1 - (x1 - x0) / around
    if CLOSED_SLACK < short < NEARLY_CLOSED:
        return (f"{path}.gap.radius: the component is {x1 - x0:.9g} m long in x, {100 * short:.3g} % short of the circumference 2 pi R "
                f"= {around:.9g} m: the strip left out is a groove that nearly closes; write the full length for a groove line")
    return None


def _check_values(p, path):
    for key in ("wall_velocity",):
        for wall, value in (p.get(key) or {}).items():
            if wall not in ("lower", "upper"):
                _refuse(f'{path}.{key}.{wall}: the walls are "lower" and "upper"', f"{path}.{key}.{wall}", "E-KEY-UNKNOWN")
            if len(value) != 2:
                _refuse(f"{path}.{key}.{wall}: two components [x, y]", f"{path}.{key}.{wall}", "E-VALUE-FORM")
    if p["film"] == "gas":
        for tag, value in p["prescribed_pressure"].items():
            if not float(value) > 0:
                _refuse(f"{path}.prescribed_pressure.{tag}: a gas film takes absolute pressures > 0", f"{path}.prescribed_pressure.{tag}",
                        "E-DOMAIN")
    if p["film"] == "liquid" and p.get("cavitation") != "none":
        for tag, value in p["prescribed_pressure"].items():
            if float(value) < float(p["cavitation_pressure"]):
                _refuse(f"{path}.prescribed_pressure.{tag}: it lies below the cavitation_pressure", f"{path}.prescribed_pressure.{tag}",
                        "E-DOMAIN")
        for tag, value in (p.get("prescribed_film_fraction") or {}).items():
            if float(value) < 1.0 and float(p["prescribed_pressure"].get(tag, "-inf")) > float(p["cavitation_pressure"]):
                _refuse(f"{path}.prescribed_film_fraction.{tag}: the pressure there is above the cavitation_pressure, so the film is full",
                        f"{path}.prescribed_film_fraction.{tag}")
    if p["film"] == "squeeze":
        for key in ("displacement", "frequency"):
            if not float(p[key]) > 0:
                _refuse(f"{path}.{key}: it must be > 0", f"{path}.{key}", "E-DOMAIN")


def _held(p):
    """``(key, [boundary names])`` of the film's pressure boundaries, in the order written."""
    key = "vented_boundaries" if p["film"] == "squeeze" else "prescribed_pressure"
    return key, list(p[key])


def _at(path, key, name, position):
    return f"{path}.{key}[{position}]" if key == "vented_boundaries" else f"{path}.{key}.{name}"


def _check_boundaries(doc, h, p, path):
    from physmat.units import Diagnostic
    from ._unheld_boundaries import unheld_boundaries
    allowed, _axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    key, held = _held(p)
    seen = set()
    for i, name in enumerate(held):
        common.check_boundary_name(name, _at(path, key, name, i), allowed, None, what=key, interior=interior)
        if name in seen:
            _refuse(f"{path}.{key}[{i}]: {name!r} is listed twice", f"{path}.{key}[{i}]")
        seen.add(name)
    for name in p.get("prescribed_film_fraction") or {}:
        at = f"{path}.prescribed_film_fraction.{name}"
        common.check_boundary_name(name, at, allowed, None, what="prescribed_film_fraction", interior=interior)
        if name not in seen:
            _refuse(f"{at}: name a boundary of prescribed_pressure: a sealed boundary supplies nothing", at)
    for side, whole in unheld_boundaries(h, seen):
        note = Diagnostic("I-DEFAULT-BOUNDARY", f"{path}.{key}.{side}",
                          f"boundary {side!r} has no pressure: it is sealed (no flow through it)" if whole else
                          f"a part of boundary {side!r} has no pressure: that part is sealed (no flow through it)")
        if not any(d.code == note.code and d.path == note.path for d in doc.diagnostics):
            doc.diagnostics.append(note)


# ----------------------------------------------------------------------------- the engine's arguments

def _check_edges(mesh, p, path):
    """Every named boundary has mesh edges, and no edge has two of them."""
    key, held = _held(p)
    owner = {}
    for i, name in enumerate(held):
        at = _at(path, key, name, i)
        edges = np.asarray((mesh.boundary_edges or {}).get(name, ()), dtype=int).reshape(-1, 2)
        if not len(edges):
            _refuse(f"{at}: no mesh edge lies on {name!r} (a side that borders a void only, or a selection without mesh edges)", at,
                    "E-SELECTION-UNKNOWN")
        for a, b in edges.tolist():
            other = owner.setdefault((min(a, b), max(a, b)), name)
            if other != name:
                _refuse(f"{at}: {name!r} and {other!r} hold the same mesh edge; give each edge one condition", at)


def film_mesh(doc):
    """``(mesh, {region: material})`` of a ``flow.thin_film2d`` document: the region mesh ``run`` solves on."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    mesh, region_materials, _seconds = common.mesh(doc)
    _check_edges(mesh, p, path)
    return mesh, region_materials


def journal_angle(doc, mesh):
    """theta = (x - x0)/R at the nodes of a journal document: 0 at the smallest gap, growing with x."""
    gap = common.entry(doc)[1]["gap"]
    return (np.asarray(mesh.nodes)[:, 0] - float(gap["smallest_gap_at"])) / float(gap["radius"])


def gap_argument(doc, mesh):
    """The engine's ``gap``: nodal values, or the region table of a ``per_region`` record."""
    gap = common.entry(doc)[1]["gap"]
    kind, n = gap["type"], len(mesh.nodes)
    if kind == "per_region":
        return {name: float(gap["gap_per_region"][name]) for name in mesh.region_names}
    if kind == "uniform":
        return np.full(n, float(gap["gap"]))
    if kind == "linear":
        x0, _x1, y0, _y1 = _domain(doc)
        gx, gy = (float(g) for g in gap["gradient"])
        return float(gap["gap"]) + gx * (mesh.nodes[:, 0] - x0) + gy * (mesh.nodes[:, 1] - y0)
    return float(gap["radial_clearance"]) * (1.0 - float(gap["eccentricity_ratio"]) * np.cos(journal_angle(doc, mesh)))


def solver_arguments(doc, mesh, region_materials):
    """``(function name of galerkin.thin_film, keyword arguments)`` of a validated document on its mesh."""
    _name, p, _path = common.entry(doc)
    materials = doc.si.get("materials") or {}
    density = materials[next(iter(region_materials.values()))].get("mass_density")
    kwargs = {"gap": gap_argument(doc, mesh),
              "dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              "mass_density": None if density is None else float(density)}
    if p["film"] != "squeeze":
        kwargs["prescribed_pressure"] = {tag: float(v) for tag, v in p["prescribed_pressure"].items()}
        kwargs["wall_velocity"] = {w: tuple(float(c) for c in v) for w, v in (p.get("wall_velocity") or {}).items()}
    if p["film"] == "liquid":
        kwargs["cavitation"] = p.get("cavitation", CAVITATIONS[0])
        kwargs["cavitation_pressure"] = float(p["cavitation_pressure"]) if "cavitation_pressure" in p else None
        given = p.get("prescribed_film_fraction")
        kwargs["prescribed_film_fraction"] = {t: float(v) for t, v in given.items()} if given else None
        return "solve_liquid_film", kwargs
    kwargs["absolute_pressure"] = float(p["absolute_pressure"])
    kwargs["slip_model"] = p.get("slip_model", "none")
    for key in ("mean_free_path", "accommodation_coefficient"):
        kwargs[key] = float(p[key]) if key in p else None
    if p["film"] == "gas":
        return "solve_gas_film", kwargs
    kwargs.update(displacement=float(p["displacement"]), frequency=float(p["frequency"]),
                  vented_tags=tuple(p["vented_boundaries"]))
    return "solve_squeeze_film", kwargs


def slip_factor(model, knudsen, accommodation):
    """Q(Kn), the flow factor of the engine's slip laws, for the edge layer's thickness only (a test compares it with the engine's)."""
    if model == "first-order":
        a = 1.0 if accommodation is None else accommodation
        return 1.0 + 6.0 * (2.0 - a) / a * knudsen
    return 1.0 + 9.638 * knudsen**1.159 if model == "veijola" else np.ones_like(knudsen)


def edge_layer(mesh, region_materials, doc, kwargs):
    """``(largest share, thickness there in m)`` of a vented mesh edge over the pressure's edge layer
    delta = sqrt(p_a h^2 Q/(12 mu omega)) of a squeezed gas (the plate width over the root of the squeeze number)."""
    pa, gap = kwargs["absolute_pressure"], kwargs["gap"]
    owner = {}
    for t, triangle in enumerate(np.asarray(mesh.triangles).tolist()):
        for a, b in ((0, 1), (1, 2), (2, 0)):
            owner[tuple(sorted((triangle[a], triangle[b])))] = t
    worst, layer = 0.0, math.inf
    for tag in kwargs["vented_tags"]:
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        regions = np.asarray(mesh.regions)[[owner[tuple(sorted(e))] for e in edges.tolist()]]
        names = [mesh.region_names[r] for r in regions]
        mu = np.array([kwargs["dynamic_viscosity"][n] for n in names])
        h = np.array([gap[n] for n in names]) if isinstance(gap, dict) else gap[edges].mean(axis=1)
        factor = slip_factor(kwargs["slip_model"], (kwargs["mean_free_path"] or 0.0) / h, kwargs["accommodation_coefficient"])
        delta = np.sqrt(pa * h**2 * factor / (12 * mu * 2 * math.pi * kwargs["frequency"]))
        share = np.linalg.norm(mesh.nodes[edges[:, 0]] - mesh.nodes[edges[:, 1]], axis=1) / delta
        i = int(np.argmax(share))
        if share[i] > worst:
            worst, layer = float(share[i]), float(delta[i])
    return worst, layer


def estimate(doc):
    """``{"nodes", "seconds"}`` expected of a document before it is meshed: advice, not a limit. The nodes follow from the area of
    each region and its element size; the seconds are one solve on one thread of the machine the law was fitted on."""
    from .schema import Document
    from .thermal_regions import handoff_03
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    cells = handoff_03(doc).complex()
    size = float(doc.si["mesh"]["element_size"])
    sizes = {}
    for entry in doc.si["mesh"].get("controls") or []:
        if "element_size" in entry:
            for i in cells.select(entry["select"])[1]:
                sizes[i] = min(sizes.get(i, math.inf), float(entry["element_size"]))
    count = sum(float(c.area) / 1e24 / min(size, sizes.get(i, math.inf)) ** 2 for i, c in enumerate(cells.cells) if not c.void)
    nodes = max(3, int(round(NODES_PER_CELL * count)))
    a, b = SECONDS[common.entry(doc)[1]["film"]]
    return {"nodes": nodes, "seconds": a * nodes**b}


def run(doc, verbose=True):
    from physmat.units import Diagnostic
    from galerkin import thin_film as tf
    doc.validate()
    _name, p, path = common.entry(doc)
    expected = estimate(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _check_edges(mesh, p, path)
    function, kwargs = solver_arguments(doc, mesh, region_materials)
    found = [("nearly_closed", m) for m in (nearly_closed(doc),) if m]
    if function == "solve_squeeze_film":
        share, layer = edge_layer(mesh, region_materials, doc, kwargs)
        if share > EDGE_LAYER_SHARE:
            found.append(("edge_layer", f"{path}.vented_boundaries: a mesh edge there is {share:.2g} times the pressure's edge layer ({layer:.3g} m), "
                            f"above {EDGE_LAYER_SHARE:g}: the damping comes out low, by up to about 2 % at 0.5; give a rim region along the "
                            "vented edges a smaller element_size in mesh.controls"))
    for _code, message in found:
        warnings.warn(message, tf.ThinFilmWarning, stacklevel=2)
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = getattr(tf, function)(mesh, **kwargs)
        except tf.ThinFilmConvergenceError as exc:
            _refuse(f"{path}: the film solve did not converge ({exc})", path, "E-DOMAIN")
        except ValueError as exc:
            common.solver_refusal(exc, path)
    seconds = time.perf_counter() - start
    for w in caught:
        if issubclass(w.category, tf.ThinFilmWarning):
            found.append((w.message.code, str(w.message)))
        warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    result = FilmRunResult(doc, mesh, region_materials, kwargs, solved, {"mesh": mesh_seconds, "solve": seconds}, expected, [m for _code, m in found],
                           [code for code, _m in found])
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    for code, message in found:                       # after the log, whose result lines already name each warning
        where = f"{path}.vented_boundaries" if code == "edge_layer" else path
        doc.diagnostics.append(Diagnostic("W-THIN-FILM", where, f"{code}: {message}"))
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class FilmRunResult:
    """A ``flow.thin_film2d`` result in SI: ``solved`` is galerkin's ``LiquidFilmResult``, ``GasFilmResult`` or
    ``SqueezeFilmResult``; ``film_warnings`` the warnings of the run, the engine's included, and ``film_warning_codes``
    the code of each."""
    doc: object
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: object
    timings: dict
    expected: dict
    film_warnings: list
    film_warning_codes: list
    log: list = field(default_factory=list)

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def film(self) -> str:
        return common.entry(self.doc)[1]["film"]

    @property
    def pressure(self):
        """(N,) Pa at the nodes; the complex amplitude, exp(-i omega t), of a squeezed film."""
        return self.solved.pressure

    def bearing(self) -> dict | None:
        """The journal's numbers in SI, or None for another gap or a squeezed film. The load is the film's push on the bearing, which the shaft
        carries: along the line of centres (towards the smallest gap) and across it (towards larger x)."""
        from galerkin.thin_film import film_resultant
        p = common.entry(self.doc)[1]
        if p["gap"]["type"] != "journal" or self.film == "squeeze":
            return None
        gap, k = p["gap"], self.solver_arguments
        radius, clearance = float(gap["radius"]), float(gap["radial_clearance"])
        theta = journal_angle(self.doc, self.mesh)
        relative = np.asarray(self.pressure) - k.get("absolute_pressure", 0.0)
        along, across = (float(v) for v in film_resultant(self.mesh, pressure=relative,
                                                          direction=np.column_stack([np.cos(theta), np.sin(theta)])))
        load = math.hypot(along, across)
        floor = self._smallest_load(relative, radius / clearance)
        if load <= floor:                                                       # rounding of pressures that balance: no load, no direction
            load = along = across = 0.0
        speed = sum(float(v[0]) for v in k["wall_velocity"].values())
        attitude = None if speed == 0 or load == 0 else math.copysign(1.0, speed) * -math.atan2(across, along)
        _x0, _x1, y0, y1 = _domain(self.doc)
        viscosities = set(k["dynamic_viscosity"].values())
        number = None
        if len(viscosities) == 1 and load > 0:
            turns = abs(speed) / (2 * math.pi * radius)                                                  # rev/s
            number = viscosities.pop() * turns * 2 * radius * (y1 - y0) / load * (radius / clearance) ** 2
        friction = self.solved.film_friction_force
        torque = None if friction is None else {w: radius * float(friction[w][0]) for w in ("lower", "upper")}
        return {"load": load, "load_along": along, "load_across": across, "attitude_angle": attitude, "sommerfeld_number": number,
                "torque": torque, "eccentricity_ratio": float(gap["eccentricity_ratio"])}

    def _smallest_load(self, pressure, slenderness) -> float:
        """What rounding can leave of a balanced load: 1e-9 of the pressure's push on the area, or of the push that viscosity can build up."""
        k = self.solver_arguments
        area = self.mesh.areas()
        push = float(np.sum(area * np.abs(np.asarray(pressure))[self.mesh.triangles].mean(axis=1)))
        speed = max((math.hypot(*map(float, v)) for v in k["wall_velocity"].values()), default=0.0)
        radius = float(common.entry(self.doc)[1]["gap"]["radius"])
        return 1e-9 * max(push, max(k["dynamic_viscosity"].values()) * speed / radius * slenderness**2 * float(np.sum(area)))

    def ruptured_share(self) -> float | None:
        """The share of the area whose control volumes are held at the cavitation pressure (liquid films)."""
        if self.film != "liquid":
            return None
        area = self.mesh.areas()
        held = np.asarray(self.solved.cavitated)[self.mesh.triangles].mean(axis=1)
        return float(np.sum(area * held) / np.sum(area))

    def result_lines(self) -> list:
        s = self.solved
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1); expected "
                 f"{self.expected['nodes']} nodes, {self.expected['seconds']:.2g} s"]
        if self.film == "squeeze":
            lines.append(f"stiffness {s.film_stiffness:.8g} N/m; damping {s.film_damping_coefficient:.8g} N s/m at {s.frequency:.8g} Hz")
        else:
            lines.append(f"force {s.force:.8g} N; pressure {float(np.min(s.pressure)):.8g} to {float(np.max(s.pressure)):.8g} Pa; flow "
                         "balance " + f"{s.balance_residual:.3g}")
        if self.film == "liquid":
            lines.append(f"cavitation {s.cavitation}: {100 * self.ruptured_share():.3g} % of the area ruptured")
        b = self.bearing()
        if b is not None:
            angle = "none" if b["attitude_angle"] is None else f"{math.degrees(b['attitude_angle']):.6g} deg"
            lines.append(f"bearing: load {b['load']:.8g} N, attitude angle {angle}, Sommerfeld number "
                         + ("none" if b["sommerfeld_number"] is None else f"{b['sommerfeld_number']:.6g}"))
        lines += [f"warning: {m}" for m in self.film_warnings]
        return lines

    def arrays(self) -> dict:
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64), "pressure": np.asarray(self.pressure)}
        if self.film == "liquid":
            out["film_fraction"] = np.asarray(self.solved.film_fraction)
            out["cavitated"] = np.asarray(self.solved.cavitated, dtype=np.int64)
        return out

    def field_specs(self) -> dict:
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2], "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
               "pressure": {"quantity": "pressure", "location": "nodes", "shape": [n]}}
        if self.film == "liquid":
            out["film_fraction"] = {"quantity": "film_fraction", "location": "nodes", "shape": [n]}
            out["cavitated"] = {"quantity": None, "location": "nodes", "shape": [n]}
        return out

    def summary(self) -> dict:
        vo, cv = results_common.value_object, results_common.complex_value
        doc, s = self.doc, self.solved
        name, p, _path = common.entry(doc)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "engine": {"liquid": "galerkin.thin_film.solve_liquid_film", "gas": "galerkin.thin_film.solve_gas_film",
                          "squeeze": "galerkin.thin_film.solve_squeeze_film"}[self.film],
               "film": self.film, "gap_type": p["gap"]["type"],
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "expected": {"nodes": int(self.expected["nodes"]), "seconds": float(self.expected["seconds"])}}
        if self.film == "squeeze":
            out.update(frequency=vo(float(s.frequency), "frequency"), force=cv(complex(s.force), "force"),
                       film_stiffness=vo(float(s.film_stiffness), "film_stiffness"),
                       film_damping_coefficient=vo(float(s.film_damping_coefficient), "film_damping_coefficient"))
        else:
            friction = s.film_friction_force
            out.update(force=vo(float(s.force), "force"), moment=[vo(float(v), "moment") for v in s.moment],
                       film_friction_force=None if friction is None else
                       {w: [vo(float(v), "film_friction_force") for v in friction[w]] for w in ("lower", "upper")},
                       outward_volumetric_flow_rate={t: vo(float(v), "volumetric_flow_rate") for t, v in s.outward_volumetric_flow_rate.items()},
                       balance_residual=float(s.balance_residual), iterations=int(s.iterations),
                       smallest_pressure=vo(float(np.min(s.pressure)), "pressure"), largest_pressure=vo(float(np.max(s.pressure)), "pressure"))
        if self.film == "liquid":
            out.update(cavitation=s.cavitation, ruptured_area_share=self.ruptured_share())
        b = self.bearing()
        if b is not None:
            opt = lambda v, quantity: None if v is None else vo(v, quantity)
            out["bearing"] = {
                "load": vo(b["load"], "force"), "load_along_line_of_centres": vo(b["load_along"], "force"),
                "load_across_line_of_centres": vo(b["load_across"], "force"), "attitude_angle": opt(b["attitude_angle"], "attitude_angle"),
                "sommerfeld_number": opt(b["sommerfeld_number"], "sommerfeld_number"),
                "eccentricity_ratio": vo(b["eccentricity_ratio"], "eccentricity_ratio"),
                "torque": None if b["torque"] is None else {w: vo(v, "torque") for w, v in b["torque"].items()},
                "conventions": "the attitude angle runs from the load on the shaft to the smallest gap, positive in the direction of motion "
                               "(the sign of the walls' summed x velocity); S = mu N D L/W (R/C)^2 with N in rev/s, D = 2 R, L the "
                               "component's extent in y and W its load; a torque is positive towards larger x"}
        out["validity"] = {k: None if v is None else float(v) for k, v in s.validity.items()}
        out["film_warnings"] = [{"code": c, "message": m} for c, m in zip(self.film_warning_codes, self.film_warnings)]
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{PHYSICS} output already contains result paths: {', '.join(existing)}; choose a fresh output "
                                  "directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(self.field_layout), metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    """``Document.summary``: what the document solves, before it runs."""
    doc.validate()
    name, p, path = common.entry(doc)
    shown = common.shown
    key, held = _held(p)
    gap = p["gap"]
    from decimal import Decimal

    def written(at):
        value = doc.authored(at)
        if isinstance(value, (list, tuple)):
            return "[" + ", ".join(f"{float(v):g}" if isinstance(v, (int, float, Decimal)) else str(v) for v in value) + "]"
        return f"{float(value):g}" if isinstance(value, (int, float, Decimal)) else shown(doc, at)
    record = ", ".join(f"{k} " + ("; ".join(f"{r} {written(f'{path}.gap.{k}.{r}')}" for r in gap[k]) if isinstance(gap[k], dict)
                                  else written(f"{path}.gap.{k}")) for k in GAP_KEYS[gap["type"]])
    x0, x1, y0, y1 = _domain(doc)
    lines = [f"{doc.si['name']} (openphysics 0.3)", f"  domain x {x0:g}..{x1:g} m, y {y0:g}..{y1:g} m",
             f"  physics {name}: {PHYSICS}, a {p['film']} film; gap {gap['type']}: {record}",
             f"  {key} on " + ", ".join(held) + "; other boundaries sealed"]
    if p["film"] == "liquid":
        lines.append(f"  cavitation {p.get('cavitation', CAVITATIONS[0])}")
    else:
        lines.append(f"  slip_model {p.get('slip_model', 'none')}")
    e = estimate(doc)
    lines += [f"  element_size {shown(doc, 'mesh.element_size')}; expected about {e['nodes']} nodes and {e['seconds']:.2g} s",
              f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=74, validate=validate, run=run, summary=summary_text,
    result_types=(FilmRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a thin film stage; use run(document) for flow.thin_film2d", slots=film_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
