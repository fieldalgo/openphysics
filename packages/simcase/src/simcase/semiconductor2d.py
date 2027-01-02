# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``semiconductor.steady2d``: steady 2D drift–diffusion (headless).

Format 0.3 documents for ``galerkin.semiconductor.solve_drift_diffusion`` (Poisson with electron and hole
continuity, Boltzmann statistics, Scharfetter–Gummel box method), per metre of depth. Only the engine's public
function, its result classes and ``galerkin.mesh`` are used.

The geometry is one version 1 ``2d`` component whose regions are axis-aligned ``rect`` features (later ones win
where they overlap) and whose contacts are its sides or ``segment`` features on its sides, named by
``boundary_tags``. The engine refuses a mesh that is not Delaunay for its box method, and the region mesher's
meshes are not (its validation records them as refused), so this kind meshes a **tensor grid**: the lines of the
domain's sides, of every rect edge and of every segment end, with each interval divided equally into
``ceil(length / h)`` parts, ``h`` the smallest ``element_size`` of the regions that span it (counted in exact
rationals from the document's picometre grid). Each cell is split along one diagonal as in
``galerkin.mesh.rectangle_mesh``, which is Delaunay for the box method.
"""
from __future__ import annotations

import csv
import io
import math
import re
import time
import warnings
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "semiconductor.steady2d"
NAME = "semiconductor documents"
RESULT_FORMAT = f"{TYPE}-result-v1"
FIELD_LAYOUT = f"{TYPE}-p1-nodes-v1"
SIDES = ("left", "right", "bottom", "top")
#: the properties a semiconductor region's material gives, and each recombination mechanism's
SEMICONDUCTOR_KEYS = ("relative_permittivity", "intrinsic_carrier_concentration", "electron_mobility",
                      "hole_mobility")
MECHANISM_KEYS = {"srh": ("electron_lifetime", "hole_lifetime"),
                  "auger": ("electron_auger_coefficient", "hole_auger_coefficient")}
#: impact ionisation's material keys (Chynoweth's alpha = a exp(-b / E) per carrier) and the engine's names for them
IONISATION_KEYS = {"electron_impact_ionisation_coefficient": "electron_a",
                   "electron_impact_ionisation_critical_field": "electron_b",
                   "hole_impact_ionisation_coefficient": "hole_a",
                   "hole_impact_ionisation_critical_field": "hole_b"}
#: the material keys each region list asks for: the recombination mechanisms and impact ionisation
MATERIAL_KEYS = {**MECHANISM_KEYS, "impact_ionisation": tuple(IONISATION_KEYS)}
#: the keys a material may give that may be 0 (the rest must be positive)
MAY_BE_ZERO = ("electron_auger_coefficient", "hole_auger_coefficient", "electron_impact_ionisation_coefficient",
               "hole_impact_ionisation_coefficient")
CARRIER_KEYS = SEMICONDUCTOR_KEYS[1:] + MECHANISM_KEYS["srh"] + MECHANISM_KEYS["auger"] + tuple(IONISATION_KEYS)
STATISTICS = ("boltzmann", "fermi_dirac")
METHODS = ("newton", "gummel")
#: Boltzmann statistics are not valid near and above this doping in silicon near 300 K (m^-3)
DEGENERATE_DOPING = 1e25
#: the measured current error of a symmetric abrupt silicon pn diode (SRH, 2 um long, -0.5, 0.3 and 0.6 V) against a
#: 0.5 nm grid, quoted by ``W-DEBYE-MESH``: (cell spacing over L_D, the largest error in per cent)
DEBYE_MESH_ERRORS = ((1.2, 1.5), (2.4, 21), (12, 280), (120, 3700))
#: the most grid nodes a document meshes (the optimizer's region limit)
MAX_NODES = 50_000
IV_FILE = "iv.csv"
PM = 10 ** 12                                         # picometres per metre
FIELDS = ("electric_potential", "electron_concentration", "hole_concentration", "electron_quasi_fermi_potential",
          "hole_quasi_fermi_potential", "recombination_rate")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _type_slots():
    p = "physics.*{" + TYPE + "}"

    def obj(pattern, **extra):
        return {"pattern": pattern, "kind": "structural", "forms": ["OBJECT"], **extra}

    def lst(pattern, **extra):
        return {"pattern": pattern, "kind": "structural", "forms": ["LIST"], **extra}

    def q(pattern, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    c = f"{p}.contacts.*"
    d = f"{p}.doping_profile"
    return [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
            q(f"{p}.temperature", "temperature", required=True),
            {"pattern": f"{p}.statistics", "kind": "enum", "values": list(STATISTICS), "required": True},
            lst(f"{p}.insulator_regions", default=[], default_reason="absent: every region is a semiconductor"),
            {"pattern": f"{p}.insulator_regions[]", "kind": "string"},
            {"pattern": f"{p}.recombination", "kind": "structural", "forms": ["LIST", "OBJECT"], "required": True},
            {"pattern": f"{p}.recombination[]", "kind": "enum", "values": list(MECHANISM_KEYS)},
            lst(f"{p}.recombination.srh"), {"pattern": f"{p}.recombination.srh[]", "kind": "string"},
            lst(f"{p}.recombination.auger"), {"pattern": f"{p}.recombination.auger[]", "kind": "string"},
            lst(f"{p}.impact_ionisation", default=[], default_reason="absent: no impact ionisation"),
            {"pattern": f"{p}.impact_ionisation[]", "kind": "string"},
            obj(f"{p}.doping"), obj(f"{p}.doping.*"),
            q(f"{p}.doping.*.donor_concentration", "donor_concentration", required=True),
            q(f"{p}.doping.*.acceptor_concentration", "acceptor_concentration", required=True),
            obj(d),
            {"pattern": f"{d}.type", "kind": "enum", "values": ["erf_junction"], "required": True},
            q(f"{d}.peak_net_concentration", "donor_concentration", required=True),
            q(f"{d}.junction", "length", required=True),
            q(f"{d}.transition_length", "length", required=True),
            {"pattern": f"{d}.axis", "kind": "enum", "values": ["x", "y"], "required": True},
            {"pattern": f"{d}.donors", "kind": "enum", "values": ["above", "below"], "required": True},
            obj(f"{p}.contacts", required=True), obj(c),
            {"pattern": f"{c}.type", "kind": "enum", "values": ["ohmic", "gate"], "required": True},
            {"pattern": f"{c}.boundary", "kind": "string", "required": True},
            q(f"{c}.voltage", "electrode_potential", ("QS", "AV", "TA"), required=True),
            q(f"{c}.gate_work_function_from_midgap", "gate_work_function_from_midgap"),
            {"pattern": f"{c}.work_function_difference", "kind": "refused", "code": "E-KEY-UNKNOWN",
             "message": "work_function_difference is not read: its meaning was ambiguous; the key is gate_work_function_from_midgap, the gate work function minus the semiconductor's intrinsic level (over q), so that the flat band is at V_g = gate_work_function_from_midgap + psi_bulk. From a textbook phi_ms (flat band at V_g = phi_ms): gate_work_function_from_midgap = phi_ms - psi_bulk, with psi_bulk = (kT/q) asinh((N_D - N_A) / (2 ni)) of the body (negative for a p body)"},
            {"pattern": f"{p}.method", "kind": "enum", "values": list(METHODS), "default": "newton",
             "default_reason": "full Newton on psi, n and p (the engine's default)"},
            q(f"{p}.bias_step", "bias_step", default="0.05 V",
              default_reason="the engine's continuation step: at most 0.05 V per step (a numerical setting)"),
            {"pattern": f"{p}.electron_current_density", "kind": "refused", "code": "E-CONTRACT",
             "message": "current densities are not an output of the engine (its result holds contact currents)"},
            {"pattern": f"{p}.hole_current_density", "kind": "refused", "code": "E-CONTRACT",
             "message": "current densities are not an output of the engine (its result holds contact currents)"}]


def semiconductor_slots():
    """The physics slots of the kind (``simcase.slots``), data only."""
    reads = {TYPE: list(SEMICONDUCTOR_KEYS) + list(CARRIER_KEYS[3:])}
    return tuple(_type_slots() + [{"pattern": "materials.*", "kind": "override", "reads": reads}]
                 + common.common_slots(NAME, True))


def _refuse_03(tree):
    message = (f"{NAME} take a version 1 geometry block with exactly one component, of dimension 2d (planar, per "
               "metre of depth)")
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", message)
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", message)
    return None


# ----------------------------------------------------------------------------- the grid

@dataclass
class Grid:
    """The tensor grid of a document: line positions (picometres and SI doubles), the region of each cell
    (``cells[j, i]`` for row j, column i), the region names, the boundary tags' node spans and the unit's
    picometres (for messages)."""
    x_pm: list
    y_pm: list
    x: np.ndarray
    y: np.ndarray
    cells: np.ndarray
    names: list
    spans: dict
    unit: str
    pm_per_unit: Fraction

    @property
    def nodes(self) -> int:
        return len(self.x) * len(self.y)

    def shown(self, pm) -> str:
        return f"{float(Fraction(pm) / self.pm_per_unit):g}"

    def node_at(self, i, j) -> str:
        """Node (column i, row j) in the document's length unit, for messages."""
        per = float(self.pm_per_unit) / PM                      # metres per unit
        return f"({self.x[i] / per:.6g} {self.unit}, {self.y[j] / per:.6g} {self.unit})"


def _component(doc):
    comps = doc.data["geometry"]["components"]
    (cname, comp), = comps.items()
    return cname, comp, f"geometry.components.{cname}"


def _sizes(doc, base, comp):
    """``(default h, background h or None, {feature index: h})`` as exact metres."""
    mesh = doc.data.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f"mesh.element_size: {NAME} need an element size (the grid's largest spacing)", "mesh.element_size",
                "E-KEY-MISSING")
    extra = sorted(set(mesh) - {"element_size"})
    if extra:
        _refuse(f"mesh.{extra[0]}: the tensor grid of {NAME} reads element_size only (and an element_size on the "
                "background or a rect)", f"mesh.{extra[0]}", "E-UNREAD")
    default = Fraction(doc.exact("mesh.element_size"))
    bg = comp.get("background") or {}
    background = Fraction(doc.exact(f"{base}.background.element_size")) if "element_size" in bg else None
    per = {}
    for k, f in enumerate(comp.get("features") or []):
        if "element_size" in f:
            per[k] = Fraction(doc.exact(f"{base}.features[{k}].element_size"))
    for h, at in [(default, "mesh.element_size"), (background, f"{base}.background.element_size"),
                  *[(v, f"{base}.features[{k}].element_size") for k, v in per.items()]]:
        if h is not None and not h > 0:
            _refuse(f"{at}: an element size is positive", at, "E-DOMAIN")
    return default, background, per


def _divisions(a, b, h) -> int:
    """Equal divisions of [a, b] (picometres) at a spacing of at most h (exact metres): exact rationals."""
    return max(1, math.ceil(Fraction(b - a, PM) / h))


def _coordinates(lines, counts):
    """SI doubles of the grid's nodes along one axis, as galerkin's layered meshes place them."""
    ends = [float(Fraction(v, PM)) for v in lines]
    coords, prev = [ends[0]], ends[0]
    for end, m in zip(ends[1:], counts):
        coords.extend(np.linspace(prev, end, m + 1)[1:])
        prev = end
    coords = np.asarray(coords, dtype=float)
    coords[np.cumsum(np.r_[0, counts])] = ends                    # every line lands exactly
    return coords


def grid(doc) -> Grid:
    """The tensor grid of a validated document's geometry (cached on the document while its tree is unchanged)."""
    key = doc.canonical_json()
    cached = getattr(doc, "_semiconductor_grid", None)
    if cached is not None and cached[0] == key:
        return cached[1]
    from physmat.units import convert
    cname, comp, base = _component(doc)
    unit = comp["length_unit"]
    pm_per_unit = Fraction(convert(f"1 {unit}", "length").exact) * PM
    dom = {k: doc.pm(f"{base}.domain.{k}") for k in ("xmin", "xmax", "ymin", "ymax")}
    if not (dom["xmin"] < dom["xmax"] and dom["ymin"] < dom["ymax"]):
        _refuse(f"{base}.domain: expected xmin < xmax and ymin < ymax", f"{base}.domain", "E-DOMAIN")
    if (comp.get("background") or {}).get("material") is None:
        _refuse(f"{base}.background.material: {NAME} need a background material (a void is not taken: the box "
                "method has no inner boundary)", f"{base}.background.material", "E-KEY-MISSING")
    default, background, per = _sizes(doc, base, comp)
    rects, segments = [], {}
    for k, f in enumerate(comp.get("features") or []):
        at = f"{base}.features[{k}]"
        kind = f.get("type")
        if kind == "rect":
            if f.get("material") is None:
                _refuse(f"{at}.material: a void is not taken by {NAME} (the box method has no inner boundary); "
                        "give the rect a material", f"{at}.material", "E-SHAPE")
            x0, y0 = doc.pm(f"{at}.x"), doc.pm(f"{at}.y")
            x1, y1 = x0 + doc.pm(f"{at}.w"), y0 + doc.pm(f"{at}.h")
            if not (x0 < x1 and y0 < y1):
                _refuse(f"{at}: a rect has a positive width and height", at, "E-SHAPE")
            if x0 < dom["xmin"] or x1 > dom["xmax"] or y0 < dom["ymin"] or y1 > dom["ymax"]:
                _refuse(f"{at}: rect {f.get('name')!r} leaves the domain", at, "E-SHAPE")
            rects.append((k, f.get("name"), x0, x1, y0, y1))
        elif kind == "segment":
            pts = f.get("points") or []
            if len(pts) != 2:
                _refuse(f"{at}.points: a contact segment has two points", f"{at}.points", "E-SHAPE")
            (ax, ay), (bx, by) = [(doc.pm(f"{at}.points[{i}][0]"), doc.pm(f"{at}.points[{i}][1]")) for i in (0, 1)]
            side = None
            if ay == by and ay in (dom["ymin"], dom["ymax"]):
                side, lo, hi = ("bottom" if ay == dom["ymin"] else "top"), min(ax, bx), max(ax, bx)
                if lo < dom["xmin"] or hi > dom["xmax"]:
                    side = None
            elif ax == bx and ax in (dom["xmin"], dom["xmax"]):
                side, lo, hi = ("left" if ax == dom["xmin"] else "right"), min(ay, by), max(ay, by)
                if lo < dom["ymin"] or hi > dom["ymax"]:
                    side = None
            if side is None or not lo < hi:
                _refuse(f"{at}: segment {f.get('name')!r} is not a part of one side of the domain; a contact "
                        "segment lies on a side", at, "E-CONTACT-SPAN")
            segments[f.get("name")] = (side, lo, hi)
        else:
            _refuse(f"{at}.type: {NAME} take rect regions and segment contacts only ({kind!r} cannot be meshed by "
                    "the tensor grid the box method needs)", f"{at}.type", "E-SHAPE")
    # lines
    xs = {dom["xmin"], dom["xmax"]} | {v for r in rects for v in r[2:4]}
    ys = {dom["ymin"], dom["ymax"]} | {v for r in rects for v in r[4:6]}
    for side, lo, hi in segments.values():
        (xs if side in ("bottom", "top") else ys).update((lo, hi))
    xs, ys = sorted(xs), sorted(ys)

    def counts(lines, axis):
        out = []
        for a, b in zip(lines, lines[1:]):
            hs = [default] + ([background] if background is not None else [])
            for k, _name, x0, x1, y0, y1 in rects:
                lo, hi = (x0, x1) if axis == "x" else (y0, y1)
                if k in per and lo <= a and b <= hi:
                    hs.append(per[k])
            out.append(_divisions(a, b, min(hs)))
        return out
    nx, ny = counts(xs, "x"), counts(ys, "y")
    total = (sum(nx) + 1) * (sum(ny) + 1)
    if total > MAX_NODES:
        _refuse(f"mesh.element_size: the tensor grid would have {total} nodes; {NAME} take at most {MAX_NODES}",
                "mesh.element_size", "E-DOMAIN")
    x, y = _coordinates(xs, nx), _coordinates(ys, ny)
    # each line's grid index, and the cell regions (later rects win)
    xi = dict(zip(xs, np.cumsum([0] + nx).tolist()))
    yi = dict(zip(ys, np.cumsum([0] + ny).tolist()))
    names = ["background"] + [r[1] for r in rects]
    cells = np.zeros((sum(ny), sum(nx)), dtype=np.int64)
    for code, (_k, _name, x0, x1, y0, y1) in enumerate(rects, start=1):
        cells[yi[y0]:yi[y1], xi[x0]:xi[x1]] = code
    spans = {"left": ("left", 0, len(y) - 1), "right": ("right", 0, len(y) - 1),
             "bottom": ("bottom", 0, len(x) - 1), "top": ("top", 0, len(x) - 1)}
    tagged = {}
    for tag in comp.get("boundary_tags") or []:
        name = tag.get("tag")
        sel = tag.get("select") or {}
        feature = (sel.get("boundary") or {}).get("feature") if isinstance(sel, dict) else None
        if feature not in segments or set(sel) != {"boundary"}:
            _refuse(f"{base}.boundary_tags: tag {name!r} selects {sel!r}; {NAME} tag a contact segment only "
                    '({"boundary": {"feature": <segment name>}})', f"{base}.boundary_tags", "E-CONTACT-SPAN")
        side, lo, hi = segments[feature]
        index = xi if side in ("bottom", "top") else yi
        span = (side, index[lo], index[hi])
        if name in tagged:
            _refuse(f"{base}.boundary_tags: tag {name!r} is given to segments {tagged[name]!r} and {feature!r}; a tag "
                    "names one segment (give each its own tag and contact)", f"{base}.boundary_tags",
                    "E-CONTACT-SPAN")
        if name in SIDES and span != spans[name]:
            _refuse(f"{base}.boundary_tags: tag {name!r} is the name of a whole side, but segment {feature!r} is "
                    f"{'not that side' if side != name else 'only a part of it'}; the mesh would put the contact on "
                    "the whole side. Give the segment another tag", f"{base}.boundary_tags", "E-CONTACT-SPAN")
        tagged[name] = feature
        spans[name] = span
    result = Grid(xs, ys, x, y, cells, names, spans, unit, pm_per_unit)
    doc._semiconductor_grid = (key, result)
    return result


def _span_nodes(g: Grid, span) -> np.ndarray:
    """Node numbers (``j * len(x) + i``) of a side span, in order along it."""
    side, a, b = span
    nxp, nyp = len(g.x), len(g.y)
    k = np.arange(a, b + 1)
    if side == "bottom":
        return k
    if side == "top":
        return (nyp - 1) * nxp + k
    if side == "left":
        return k * nxp
    return k * nxp + nxp - 1


def build_mesh(doc):
    """``(galerkin Mesh in metres, Grid)``: the tensor grid, each cell split as ``rectangle_mesh`` splits it."""
    from galerkin.mesh import Mesh, rectangle_mesh
    g = grid(doc)
    nx, ny = len(g.x) - 1, len(g.y) - 1
    base = rectangle_mesh(1.0, 1.0, nx, ny)
    column = np.rint(base.nodes[:, 0] * nx).astype(int)
    row = np.rint(base.nodes[:, 1] * ny).astype(int)
    nodes = np.column_stack([g.x[column], g.y[row]])
    tri_column = np.min(column[base.triangles], axis=1)
    tri_row = np.min(row[base.triangles], axis=1)
    regions = g.cells[tri_row, tri_column]
    boundary, edges = {}, {}
    for tag, span in g.spans.items():
        if tag in SIDES:
            boundary[tag] = np.asarray(base.boundary[tag])
            edges[tag] = np.asarray(base.boundary_edges[tag])
            continue
        run = _span_nodes(g, span)
        boundary[tag] = run
        edges[tag] = np.column_stack([run[:-1], run[1:]])
    return Mesh(nodes, base.triangles, boundary, edges, regions, list(g.names)), g


# ----------------------------------------------------------------------------- the document

def _entry(doc):
    return common.entry(doc)


def _regions(doc):
    """``{region: material}`` of the grid's regions, and the insulator and semiconductor region names."""
    cname, comp, base = _component(doc)
    out = {"background": comp["background"]["material"]}
    for f in comp.get("features") or []:
        if f.get("type") == "rect":
            out[f["name"]] = f["material"]
    _name, p, path = _entry(doc)
    insulators = list(p.get("insulator_regions") or [])
    for k, r in enumerate(insulators):
        if r not in out:
            _refuse(f"{path}.insulator_regions[{k}]: {r!r} is not a region (the regions: {sorted(out)})",
                    f"{path}.insulator_regions[{k}]", "E-SELECTION-UNKNOWN")
    semis = [r for r in out if r not in insulators]
    if not semis:
        _refuse(f"{path}.insulator_regions: every region is an insulator; there is no semiconductor",
                f"{path}.insulator_regions", "E-CONTRACT")
    return out, insulators, semis


def _mechanisms(doc, regions, insulators, semis) -> dict:
    """``{mechanism: [semiconductor regions]}``: a recombination list applies to every semiconductor region, an
    object names them; ``impact_ionisation`` (when it names regions) is listed under its own name."""
    _name, p, path = _entry(doc)
    spec = p["recombination"]
    out = {m: list(semis) for m in dict.fromkeys(spec)} if isinstance(spec, list) else _named(path, spec, regions, insulators)
    names = p.get("impact_ionisation") or []
    for k, r in enumerate(names):
        at = f"{path}.impact_ionisation[{k}]"
        if r not in regions:
            _refuse(f"{at}: {r!r} is not a region (the regions: {sorted(regions)})", at, "E-SELECTION-UNKNOWN")
        if r in insulators:
            _refuse(f"{at}: {r!r} is an insulator region; it carries no current to ionise", at, "E-UNREAD")
    if names:
        out["impact_ionisation"] = list(dict.fromkeys(names))
    return out


def _named(path, spec, regions, insulators):
    out = {}
    for mech, names in spec.items():
        for k, r in enumerate(names):
            at = f"{path}.recombination.{mech}[{k}]"
            if r not in regions:
                _refuse(f"{at}: {r!r} is not a region (the regions: {sorted(regions)})", at, "E-SELECTION-UNKNOWN")
            if r in insulators:
                _refuse(f"{at}: {r!r} is an insulator region; it has no carriers to recombine", at, "E-UNREAD")
        out[mech] = list(dict.fromkeys(names))
    return out


def _materials(doc, regions, insulators, semis, mechanisms):
    _name, p, path = _entry(doc)
    materials = doc.si.get("materials") or {}
    roles = {}
    for r, m in regions.items():
        if m not in materials:
            _refuse(f"materials: material {m!r} of region {r!r} is not a name of materials", "materials",
                    "E-MATERIAL-UNKNOWN")
        roles.setdefault(m, set()).add("insulator" if r in insulators else "semiconductor")
    for m, role in roles.items():
        if len(role) > 1:
            _refuse(f"materials.{m}: it is the material of an insulator region and of a semiconductor region; give "
                    "the oxide its own material", f"materials.{m}", "E-CONTRACT")
        values = materials[m]
        if "relative_permittivity" not in values:
            _refuse(f"materials.{m}.relative_permittivity: {TYPE} needs it in every material",
                    f"materials.{m}.relative_permittivity", "E-KEY-MISSING")
        eps = values["relative_permittivity"]
        if isinstance(eps, complex) and eps.imag != 0:
            _refuse(f"materials.{m}.relative_permittivity: a static solve reads a real permittivity; the loss part "
                    f"{eps.imag:g} would not be read", f"materials.{m}.relative_permittivity", "E-UNREAD")
        if not _real(eps) > 0:
            _refuse(f"materials.{m}.relative_permittivity: must be positive", f"materials.{m}.relative_permittivity",
                    "E-DOMAIN")
        if "insulator" in role:
            for key in CARRIER_KEYS:
                if key in values:
                    _refuse(f"materials.{m}.{key}: {m!r} is the material of an insulator region, which carries no "
                            "carriers; the value would not be read", f"materials.{m}.{key}", "E-UNREAD")
            continue
        used_by = {r for r, mm in regions.items() if mm == m}
        applies = [mech for mech, names in mechanisms.items() if used_by & set(names)]
        needed = list(SEMICONDUCTOR_KEYS[1:]) + [k for mech in applies for k in MATERIAL_KEYS[mech]]
        for key in needed:
            if key not in values:
                why = ("" if key in SEMICONDUCTOR_KEYS else " (impact_ionisation lists a region of it)"
                       if key in IONISATION_KEYS else " (recombination lists its mechanism for a region of it)")
                _refuse(f"materials.{m}.{key}: a semiconductor material needs {key}{why}", f"materials.{m}.{key}",
                        "E-KEY-MISSING")
        for mech, keys in MATERIAL_KEYS.items():
            if mech not in applies:
                for key in keys:
                    if key in values:
                        where = ("impact_ionisation does not list a region" if mech == "impact_ionisation"
                                 else f"recombination does not list {mech!r} for a region")
                        _refuse(f"materials.{m}.{key}: {where} of {m!r}, so the value would not be read",
                                f"materials.{m}.{key}", "E-UNREAD")
        for key in needed:
            v = float(values[key])
            if not (v >= 0 if key in MAY_BE_ZERO else v > 0):
                _refuse(f"materials.{m}.{key}: must be {'0 or more' if key in MAY_BE_ZERO else 'positive'}",
                        f"materials.{m}.{key}", "E-DOMAIN")


def _doping(doc, regions, insulators, semis):
    _name, p, path = _entry(doc)
    table, profile = p.get("doping"), p.get("doping_profile")
    if table is None and profile is None:
        _refuse(f"{path}.doping: give the doping of every semiconductor region (or a doping_profile); no doping is "
                "assumed", f"{path}.doping", "E-KEY-MISSING")
    if table is not None and profile is not None:
        _refuse(f"{path}.doping_profile: give doping or doping_profile, not both", f"{path}.doping_profile")
    peak = 0.0
    if table is not None:
        for r in table:
            if r not in regions:
                _refuse(f"{path}.doping.{r}: {r!r} is not a region (the regions: {sorted(regions)})",
                        f"{path}.doping.{r}", "E-SELECTION-UNKNOWN")
            if r in insulators:
                _refuse(f"{path}.doping.{r}: {r!r} is an insulator region; its doping would not be read",
                        f"{path}.doping.{r}", "E-UNREAD")
        for r in semis:
            if r not in table:
                _refuse(f"{path}.doping.{r}: give the doping of semiconductor region {r!r} (no zero is assumed; write "
                        '"0 1/cm^3")', f"{path}.doping.{r}", "E-KEY-MISSING")
            peak = max(peak, float(table[r]["donor_concentration"]), float(table[r]["acceptor_concentration"]))
    else:
        if not float(profile["transition_length"]) > 0:
            _refuse(f"{path}.doping_profile.transition_length: must be positive",
                    f"{path}.doping_profile.transition_length", "E-DOMAIN")
        if not float(profile["peak_net_concentration"]) >= 0:
            _refuse(f"{path}.doping_profile.peak_net_concentration: must not be negative",
                    f"{path}.doping_profile.peak_net_concentration", "E-DOMAIN")
        peak = float(profile["peak_net_concentration"])
    return peak


def _contacts(doc, g: Grid, regions, insulators):
    """``{contact name: (type, boundary tag, [volts], phi_ms or None)}``, checked against the grid."""
    _name, p, path = _entry(doc)
    out, owner, lengths = {}, {}, {}
    contacts = p.get("contacts") or {}
    if not any(c.get("type") == "ohmic" for c in contacts.values()):
        _refuse(f"{path}.contacts: name at least one ohmic contact", f"{path}.contacts", "E-KEY-MISSING")
    insulator_codes = {g.names.index(r) for r in insulators}
    from ._csv_names import check
    for cname, c in contacts.items():
        at = f"{path}.contacts.{cname}"
        check(cname, at)
        tag = c["boundary"]
        if tag not in g.spans:
            _refuse(f"{at}.boundary: {tag!r} is not a side or a boundary tag (they are {sorted(g.spans)})",
                    f"{at}.boundary", "E-SELECTION-UNKNOWN")
        if tag in owner:
            _refuse(f"{at}.boundary: contacts {owner[tag]!r} and {cname!r} name the same boundary {tag!r}",
                    f"{at}.boundary", "E-CONTACT-SPAN")
        owner[tag] = cname
        kind = c["type"]
        phi = c.get("gate_work_function_from_midgap")
        if kind == "gate" and phi is None:
            _refuse(f"{at}.gate_work_function_from_midgap: a gate needs its work function from the semiconductor's "
                    'intrinsic level (no default; "0 V" is a midgap gate)', f"{at}.gate_work_function_from_midgap",
                    "E-KEY-MISSING")
        if kind == "ohmic" and phi is not None:
            _refuse(f"{at}.gate_work_function_from_midgap: an ohmic contact holds charge neutrality; the value would "
                    "not be read", f"{at}.gate_work_function_from_midgap", "E-UNREAD")
        volts = c["voltage"]
        volts = [float(v) for v in volts] if isinstance(volts, (list, tuple)) else [float(volts)]
        if not volts:
            _refuse(f"{at}.voltage: an empty list of voltages names no bias point; write one voltage or a list of "
                    "them", f"{at}.voltage", "E-VALUE-FORM")
        if len(volts) > 1:
            lengths[cname] = len(volts)
        # the materials next to the span: the cells on the boundary along it
        side, a, b = g.spans[tag]
        if side in ("bottom", "top"):
            row = 0 if side == "bottom" else g.cells.shape[0] - 1
            near = [set(g.cells[row, max(i - 1, 0):i + 1].tolist()) for i in range(a, b + 1)]
        else:
            col = 0 if side == "left" else g.cells.shape[1] - 1
            near = [set(g.cells[max(j - 1, 0):j + 1, col].tolist()) for j in range(a, b + 1)]
        if kind == "ohmic" and any(s <= insulator_codes for s in near):
            _refuse(f"{at}.boundary: ohmic contact {cname!r} on {tag!r} has a node on no semiconductor (an ohmic "
                    "contact lies on the semiconductor)", f"{at}.boundary", "E-CONTACT-MATERIAL")
        if kind == "gate" and any(s - insulator_codes for s in near):
            _refuse(f"{at}.boundary: gate {cname!r} on {tag!r} touches a semiconductor region (a gate lies on an "
                    "insulator)", f"{at}.boundary", "E-CONTACT-MATERIAL")
        out[cname] = (kind, tag, volts, None if phi is None else float(phi))
    if len(set(lengths.values())) > 1:
        _refuse(f"{path}.contacts: the contacts' voltage lists have different lengths "
                f"({', '.join(f'{k}: {v}' for k, v in sorted(lengths.items()))})", f"{path}.contacts",
                "E-BIAS-LENGTHS")
    nodes = {}
    for cname, (_kind, tag, _v, _phi) in out.items():
        for n in _span_nodes(g, g.spans[tag]).tolist():
            if n in nodes and nodes[n] != cname:
                i, j = n % len(g.x), n // len(g.x)
                _refuse(f"{path}.contacts.{cname}.boundary: contacts {nodes[n]!r} and {cname!r} share the node at "
                        f"{g.node_at(i, j)}; two contacts need a grid node between them",
                        f"{path}.contacts.{cname}.boundary", "E-CONTACT-SPAN")
            nodes[n] = cname
    _corner_joints(g, insulator_codes, path)
    _floating_parts(g, insulator_codes, out, path)
    return out


def _corner_joints(g: Grid, insulator_codes, path):
    """Refuse semiconductor cells that meet at a grid node only by their corners (the two diagonal cells
    semiconductor, the other two insulator): the mesh would join them through that one node."""
    semi = ~np.isin(g.cells, sorted(insulator_codes))
    a, b, c, d = semi[:-1, :-1], semi[:-1, 1:], semi[1:, :-1], semi[1:, 1:]      # around each interior node
    bad = np.argwhere((a & d & ~b & ~c) | (b & c & ~a & ~d))
    if len(bad):
        j, i = (int(v) + 1 for v in bad[0])
        cells = g.cells[j - 1:j + 1, i - 1:i + 1]
        names = sorted({g.names[int(k)] for k in cells.ravel() if int(k) not in insulator_codes})
        _refuse(f"{path}: semiconductor region(s) {names} meet only at a corner, at {g.node_at(i, j)}; the mesh would "
                "conduct through that one node. Join them across an edge (a neck) or separate them (a gap)",
                path, "E-CONTACT-MATERIAL")


def _floating_parts(g: Grid, insulator_codes, contacts, path):
    """Refuse a connected semiconductor part (cells joined across edges, not corners) that no ohmic contact
    touches: its carriers have no reference, and the answer would depend on the bias path."""
    from scipy.ndimage import label
    semi = ~np.isin(g.cells, sorted(insulator_codes))
    parts, count = label(semi)                       # 4-connected: across shared edges only
    touched = set()
    rows, cols = g.cells.shape
    for kind, tag, _v, _phi in contacts.values():
        if kind != "ohmic":
            continue
        for n in _span_nodes(g, g.spans[tag]).tolist():
            i, j = n % len(g.x), n // len(g.x)
            for jj in (j - 1, j):
                for ii in (i - 1, i):
                    if 0 <= jj < rows and 0 <= ii < cols and parts[jj, ii]:
                        touched.add(int(parts[jj, ii]))
    for k in range(1, count + 1):
        if k not in touched:
            names = sorted({g.names[c] for c in np.unique(g.cells[parts == k]).tolist()})
            _refuse(f"{path}.contacts: the semiconductor part made of region(s) {names} touches no ohmic contact; "
                    "its carriers would have no reference and the result would depend on the bias path (a floating "
                    "region is not taken). Give it an ohmic contact or make it an insulator", f"{path}.contacts",
                    "E-CONTACT-MATERIAL")


def _heterojunction(doc, g: Grid, regions, insulators):
    """Two semiconductor regions with different ni that share a grid node, a corner included."""
    materials = doc.si["materials"]
    ni = {}
    for code, r in enumerate(g.names):
        if r not in insulators:
            ni[code] = float(materials[regions[r]]["intrinsic_carrier_concentration"])
    c = g.cells
    rows, cols = c.shape
    # the four cells around each interior or boundary node, padded with -1 off the grid
    padded = np.full((rows + 2, cols + 2), -1, dtype=np.int64)
    padded[1:-1, 1:-1] = c
    around = np.stack([padded[:-1, :-1], padded[:-1, 1:], padded[1:, :-1], padded[1:, 1:]])
    value = np.vectorize(lambda k: ni.get(int(k), np.nan))(around)
    hi = np.nanmax(np.where(np.isnan(value), -np.inf, value), axis=0)
    lo = np.nanmin(np.where(np.isnan(value), np.inf, value), axis=0)
    bad = np.argwhere(np.isfinite(hi) & np.isfinite(lo) & (hi != lo))
    if len(bad):
        j, i = (int(v) for v in bad[0])
        here = [int(k) for k in around[:, j, i] if int(k) in ni]
        a, b = sorted({g.names[k] for k in here if ni[k] == lo[j, i]})[0], \
            sorted({g.names[k] for k in here if ni[k] == hi[j, i]})[0]
        _refuse(f"semiconductor regions {a!r} and {b!r} have different intrinsic_carrier_concentration "
                f"and meet at {g.node_at(i, j)}; heterojunctions are not covered by the engine",
                f"materials.{regions[b]}.intrinsic_carrier_concentration", "E-HETEROJUNCTION")


def validate(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f'{NAME} read format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    if not doc.is_version_1:
        _refuse(f"{NAME} take a version 1 geometry block with exactly one component, of dimension 2d", "geometry")
    if p["statistics"] != "boltzmann":
        _refuse(f"{path}.statistics: the engine solves Boltzmann statistics only; {p['statistics']!r} is not "
                "covered", f"{path}.statistics", "E-STATISTICS")
    if not float(p["temperature"]) > 0:
        _refuse(f"{path}.temperature: must be positive", f"{path}.temperature", "E-DOMAIN")
    if not float(p.get("bias_step", 0.05)) > 0:
        _refuse(f"{path}.bias_step: must be positive", f"{path}.bias_step", "E-DOMAIN")
    g = grid(doc)                                   # the geometry first: the region checks below rely on it
    regions, insulators, semis = _regions(doc)
    mechanisms = _mechanisms(doc, regions, insulators, semis)
    _materials(doc, regions, insulators, semis, mechanisms)
    peak = _doping(doc, regions, insulators, semis)
    _heterojunction(doc, g, regions, insulators)
    contacts = _contacts(doc, g, regions, insulators)
    gates = sorted(c for c, (kind, *_rest) in contacts.items() if kind == "gate")
    if mechanisms.get("impact_ionisation") and gates:
        from galerkin.semiconductor import IONISATION_GATE_LIMIT
        _refuse(f"{path}.impact_ionisation: with the gate(s) {gates}: {IONISATION_GATE_LIMIT}",
                f"{path}.impact_ionisation", "E-CONTRACT")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} takes {{"type": "single"}}; a bias sweep is a voltage list on each contact',
                "study.type")
    if peak >= DEGENERATE_DOPING:
        doc.diagnostics.append(Diagnostic("W-DEGENERATE", f"{path}.doping", (
            f"a doping of {peak:.3g} m^-3 is at or above {DEGENERATE_DOPING:g} m^-3, where Boltzmann statistics "
            "are not valid in silicon near 300 K; the engine has no density-of-states input to check other "
            "materials")))
    _debye_mesh(doc, g, regions, semis)


def _net_doping(doc, g: Grid, regions, semis) -> dict:
    """``{region: N}``, the largest |N_D - N_A| of each semiconductor region that has cells: its table value, or a
    doping_profile's largest |net| at the corner nodes of the region's cells."""
    _name, p, _path = _entry(doc)
    out = {}
    for r in semis:
        mask = np.isin(g.cells, [c for c, name in enumerate(g.names) if name == r])
        if not mask.any():
            continue
        if p.get("doping") is not None:
            out[r] = abs(float(p["doping"][r]["donor_concentration"]) - float(p["doping"][r]["acceptor_concentration"]))
            continue
        corners = np.zeros((len(g.y), len(g.x)), dtype=bool)
        for dj in (0, 1):
            for di in (0, 1):
                corners[dj:dj + mask.shape[0], di:di + mask.shape[1]] |= mask
        jj, ii = np.nonzero(corners)
        x, y = g.x[ii], g.y[jj]
        net = _profile(p["doping_profile"], 1.0)(x, y) - _profile(p["doping_profile"], -1.0)(x, y)
        out[r] = float(np.max(np.abs(net)))
    return out


def _debye_mesh(doc, g: Grid, regions, semis) -> None:
    """``W-DEBYE-MESH``: a semiconductor region whose largest cell spacing, along x or y over the cells it holds,
    exceeds the extrinsic Debye length L_D = sqrt(eps kT / (q^2 N)) of its doping, N the largest |N_D - N_A| in it
    (at least 2 ni, the intrinsic Debye length's density). The rule takes the largest spacing in either direction,
    not the one normal to a junction: a document's element sizes are the same along x and y, and a junction's
    direction is not known before the solve."""
    from physmat.units import Diagnostic
    from scipy.constants import e, epsilon_0, k
    _name, p, _path = _entry(doc)
    kt = k * float(p["temperature"])
    materials = doc.si["materials"]
    per = float(g.pm_per_unit) / PM                                  # metres per unit
    dx, dy = np.diff(g.x), np.diff(g.y)
    fix = _element_size_paths(doc)
    for r, net in _net_doping(doc, g, regions, semis).items():
        material = materials[regions[r]]
        n = max(net, 2.0 * float(material["intrinsic_carrier_concentration"]))
        debye = math.sqrt(_real(material["relative_permittivity"]) * epsilon_0 * kt / (e * e * n))
        mask = np.isin(g.cells, [c for c, cname in enumerate(g.names) if cname == r])
        h = max(float(dx[mask.any(axis=0)].max()), float(dy[mask.any(axis=1)].max()))
        if not h > debye:
            continue
        doc.diagnostics.append(Diagnostic("W-DEBYE-MESH", fix.get(r, "mesh.element_size"), (
            f"region {r!r}: its largest cell spacing, {h / per:.4g} {g.unit}, exceeds the extrinsic Debye length "
            f"L_D = sqrt(eps kT / (q^2 N)) = {debye / per:.4g} {g.unit} of its doping N = {n:.3g} m^-3 "
            f"({h / debye:.3g} L_D), so the potential and the currents are not resolved there. Against a 0.5 nm grid, "
            "a symmetric abrupt silicon pn diode's contact currents were off by up to "
            + ", ".join(f"{err} % at {ratio:g} L_D" for ratio, err in DEBYE_MESH_ERRORS)
            + f"; give the region an element size of at most {debye / per:.3g} {g.unit} and compare the currents")))


# ----------------------------------------------------------------------------- solving

def _real(value) -> float:
    """A material value as a double; the permittivity is read as complex, and only a real one is taken."""
    return float(value.real) if isinstance(value, complex) else float(value)


def _table(doc, regions, names, key):
    materials = doc.si["materials"]
    return {r: _real(materials[regions[r]][key]) for r in names}


def _profile(profile, sign):
    """``(x, y) -> donors or acceptors`` of an erf junction, N erf((s - s_j)/a), donors where positive."""
    from scipy.special import erf
    peak, junction, a = (float(profile[k]) for k in ("peak_net_concentration", "junction", "transition_length"))
    axis = 0 if profile["axis"] == "x" else 1
    above = profile["donors"] == "above"

    def part(x, y):
        s = (x, y)[axis]
        net = peak * erf((s - junction) / a)
        net = net if above else -net
        return np.clip(sign * net, 0.0, None)
    return part


def solver_arguments(doc, mesh) -> dict:
    """The keyword arguments of the engine call (SI)."""
    _name, p, _path = _entry(doc)
    regions, insulators, semis = _regions(doc)
    g = grid(doc)
    contacts = _contacts(doc, g, regions, insulators)
    mechanisms = _mechanisms(doc, regions, insulators, semis)
    out = {"relative_permittivity": _table(doc, regions, list(regions), "relative_permittivity"),
           "temperature": float(p["temperature"]),
           "intrinsic_carrier_concentration": _table(doc, regions, semis, "intrinsic_carrier_concentration"),
           "electron_mobility": _table(doc, regions, semis, "electron_mobility"),
           "hole_mobility": _table(doc, regions, semis, "hole_mobility")}
    if p.get("doping") is not None:
        out["donor_concentration"] = {r: float(p["doping"][r]["donor_concentration"]) for r in semis}
        out["acceptor_concentration"] = {r: float(p["doping"][r]["acceptor_concentration"]) for r in semis}
    else:
        out["donor_concentration"] = _profile(p["doping_profile"], 1.0)
        out["acceptor_concentration"] = _profile(p["doping_profile"], -1.0)
    if mechanisms.get("srh"):
        out["electron_lifetime"] = _table(doc, regions, mechanisms["srh"], "electron_lifetime")
        out["hole_lifetime"] = _table(doc, regions, mechanisms["srh"], "hole_lifetime")
    if mechanisms.get("auger"):
        # the engine takes an Auger coefficient on every semiconductor region; a region recombination does not list
        # for auger has none (0), as written
        for key in MECHANISM_KEYS["auger"]:
            listed = _table(doc, regions, mechanisms["auger"], key)
            out[key] = {r: listed.get(r, 0.0) for r in semis}
    if mechanisms.get("impact_ionisation"):
        # the engine takes the coefficients on every semiconductor region; a region impact_ionisation does not list
        # has none (a = 0), and its b is then not read (an edge's alpha is the mean of its two sides' alphas)
        table = {}
        for key, name in IONISATION_KEYS.items():
            listed = _table(doc, regions, mechanisms["impact_ionisation"], key)
            table[name] = {r: listed.get(r, 0.0 if name.endswith("_a") else 1.0) for r in semis}
        out["impact_ionisation"] = table
    if insulators:
        out["insulator_regions"] = tuple(insulators)

    def volts(v):
        return v if len(v) > 1 else v[0]
    out["ohmic_contacts"] = {tag: volts(v) for kind, tag, v, _phi in contacts.values() if kind == "ohmic"}
    gates = {tag: volts(v) for kind, tag, v, _phi in contacts.values() if kind == "gate"}
    if gates:
        out["gate_contacts"] = gates
        out["work_function_difference"] = {tag: phi for kind, tag, _v, phi in contacts.values() if kind == "gate"}
    out["method"] = p.get("method", "newton")
    out["bias_step"] = float(p.get("bias_step", 0.05))
    return out


_POINT = re.compile(r"point (\d+) of (\d+)")


def _stopped(doc, contacts, exc):
    """``E-SOLVE-STOPPED``: the failing bias point, the last converged one and the engine's words."""
    _name, _p, path = _entry(doc)
    words = str(exc)
    found = _POINT.search(words)
    if found is None:
        where = "the engine did not name the point"
    else:
        k = int(found.group(1))

        def at(i):
            return ", ".join(f"{c} {v[i if len(v) > 1 else 0]:g} V" for c, (_t, _tag, v, _phi) in contacts.items())
        last = "the equilibrium (every contact at 0 V)" if k == 1 else f"point {k - 1} ({at(k - 2)})"
        where = f"bias point {k} of {found.group(2)} ({at(k - 1)}) did not converge; the last point that did is {last}"
    _refuse(f"{path}.contacts: the bias sweep stopped: {where}. No result is returned. The engine: {words}",
            f"{path}.contacts", "E-SOLVE-STOPPED")


def solve(doc, mesh):
    """``(engine sweep, keyword arguments)`` for a validated document on its mesh."""
    from galerkin.semiconductor import DriftDiffusionConvergenceError, solve_drift_diffusion
    _name, _p, path = _entry(doc)
    kwargs = solver_arguments(doc, mesh)
    regions, insulators, _semis = _regions(doc)
    contacts = _contacts(doc, grid(doc), regions, insulators)
    try:
        with warnings.catch_warnings():        # the engine's own words become W-DEBYE-MESH, W-AVALANCHE-BREAKDOWN
            warnings.filterwarnings("ignore", message="the cells across an inversion or accumulation layer",
                                    category=RuntimeWarning)
            warnings.filterwarnings("ignore", message=r"bias point \d+ of \d+ .* is past avalanche breakdown",
                                    category=RuntimeWarning)
            warnings.filterwarnings("ignore", message=r"bias point \d+ of \d+ .*: (impact ionisation is left out|the "
                                    r"mesh has .* cells across the ionisation length)", category=RuntimeWarning)
            sweep = solve_drift_diffusion(mesh, **kwargs)
        _debye_layer(doc, mesh, sweep)
        _avalanche_breakdown(doc, contacts, sweep)
        _avalanche_resolution(doc, contacts, sweep)
        _avalanche_corner(doc, contacts, sweep, kwargs, mesh)
        return sweep, kwargs
    except DriftDiffusionConvergenceError as exc:
        _stopped(doc, contacts, exc)
    except ValueError as exc:
        _refuse(f"{path}: the engine refused the document: {exc}", path, "E-VALUE")


def _element_size_paths(doc) -> dict:
    """``{region name: path}``: the element size that sets a region's cells (the rect's, the background's, or
    ``mesh.element_size``)."""
    _cname, comp, base = _component(doc)
    out = {"background": f"{base}.background.element_size" if "element_size" in (comp.get("background") or {})
           else "mesh.element_size"}
    for idx, f in enumerate(comp.get("features") or []):
        if f.get("type") == "rect":
            out[f.get("name")] = f"{base}.features[{idx}].element_size" if "element_size" in f else "mesh.element_size"
    return out


def _debye_layer(doc, mesh, sweep) -> None:
    """``W-DEBYE-MESH`` from the solved densities: the engine's check (``solver["debye_cell_ratio"]``, the cell width
    along the potential gradient against the local Debye length of n + p, where the bias has made a layer), once
    per run, at the element size of the region of the first coarse point's node."""
    from galerkin.semiconductor import DEBYE_CELL_LIMIT
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    name, _p, _path = _entry(doc)
    points = [("the equilibrium", sweep.equilibrium)] + [(f"bias point {k + 1} of {len(sweep.results)}", r)
                                                       for k, r in enumerate(sweep.results)]
    warned = [(label, r) for label, r in points if r.solver["debye_cell_ratio"] > DEBYE_CELL_LIMIT]
    if not warned:
        return
    label, first = warned[0]
    g = grid(doc)
    per = float(g.pm_per_unit) / PM
    node = first.solver["debye_cell_node"]
    x, y = mesh.nodes[node]
    i, j = node % len(g.x), node // len(g.x)
    _regions_, _insulators, semis = _regions(doc)
    near = {g.names[c] for c in np.unique(g.cells[max(j - 1, 0):j + 1, max(i - 1, 0):i + 1])} & set(semis)
    paths = _element_size_paths(doc)
    path = next((paths[r] for r in sorted(near) if r in paths and r != "background"),
                paths.get("background", "mesh.element_size"))
    smallest = min(r.solver["debye_length_min"] for _, r in warned)
    found = Diagnostic("W-DEBYE-MESH", path, (
        f"the cells across the inversion or accumulation layer that the bias makes are wider than "
        f"{DEBYE_CELL_LIMIT:g} of the local Debye length of the solved carrier density at {len(warned)} of "
        f"{len(points)} points, first at {label} ({first.solver['debye_cell_ratio']:.3g} of it at "
        f"({x / per:.4g}, {y / per:.4g}) {g.unit}). In the engine's MOS checks every surface potential off by more "
        f"than 1 mV was above this; give the cells there a size of at most {DEBYE_CELL_LIMIT * smallest / per:.3g} "
        f"{g.unit} across the layer and compare the results"))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get("W-DEBYE-MESH")
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _avalanche_breakdown(doc, contacts, sweep) -> None:
    """``W-AVALANCHE-BREAKDOWN`` (late): a bias point whose multiplication estimate (``solver``) exceeds the engine's
    BREAKDOWN_MULTIPLICATION, once per run, naming the first such point and the last one below."""
    from galerkin.semiconductor import BREAKDOWN_MULTIPLICATION
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    name, _p, path = _entry(doc)
    estimates = [r.solver.get("multiplication_estimate", np.nan) for r in sweep.results]
    past = [k for k, m in enumerate(estimates) if m > BREAKDOWN_MULTIPLICATION]
    if not past:
        return
    tags = {tag: c for c, (_kind, tag, _v, _phi) in contacts.items()}

    def at(k):
        volts = sweep.results[k].electrode_potential
        return ", ".join(f"{tags.get(t, t)} {volts[t]:.6g} V" for t in volts)
    first = past[0]
    below = [k for k in range(first) if estimates[k] <= BREAKDOWN_MULTIPLICATION]
    before = (f"the last point below it is bias point {below[-1] + 1} ({at(below[-1])}, estimate "
              f"{estimates[below[-1]]:.4g})" if below else "no bias point before it is below it")
    found = Diagnostic("W-AVALANCHE-BREAKDOWN", f"{path}.impact_ionisation", (
        f"bias point {first + 1} of {len(estimates)} ({at(first)}) is past avalanche breakdown: its multiplication "
        f"estimate is {estimates[first]:.4g}, above {BREAKDOWN_MULTIPLICATION:g} ({len(past)} point(s) in all); "
        f"{before}. There the current is limited by the series resistance and space charge, and Chynoweth's local "
        f"model is outside its range"))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get("W-AVALANCHE-BREAKDOWN")
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _avalanche_resolution(doc, contacts, sweep) -> None:
    """``W-AVALANCHE-CONTACT`` and ``W-AVALANCHE-MESH`` (late): the engine's two resolution checks of the element
    generation (``solver["contact_ionisation"]``, ``solver["ionisation_cells"]``), each once per run at its first point."""
    from galerkin.semiconductor import CONTACT_IONISATION_LIMIT, IONISATION_CELLS_LIMIT
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    name, _p, path = _entry(doc)
    tags = {tag: c for c, (_kind, tag, _v, _phi) in contacts.items()}

    def at(r):
        return ", ".join(f"{tags.get(t, t)} {r.electrode_potential[t]:.6g} V" for t in r.electrode_potential)
    accept = (doc.data.get("physics") or {}).get(name, {}).get("accept") or {}
    checks = (("W-AVALANCHE-CONTACT", f"{path}.contacts", "contact_ionisation",
               lambda v: v > CONTACT_IONISATION_LIMIT,
               lambda v: f"impact ionisation is left out in the elements next to an ohmic contact, and there alpha h is "
                         f"{v:.3g} (above {CONTACT_IONISATION_LIMIT:g}): the depleted region reaches the contact "
                         f"(reach-through), so the multiplication in those cells is not counted; move the contact "
                         f"away from the depleted region or refine the cells next to it"),
              ("W-AVALANCHE-MESH", "mesh.element_size", "ionisation_cells", lambda v: v < IONISATION_CELLS_LIMIT,
               lambda v: f"the mesh has {v:.3g} cells across the ionisation length 1 / alpha at the peak field (fewer "
                         f"than {IONISATION_CELLS_LIMIT:g}), so the multiplication is not resolved; refine the cells "
                         f"across the high-field region"))
    for code, where, key, bad, words in checks:
        flagged = [k for k, r in enumerate(sweep.results) if r.solver.get(key) is not None and bad(r.solver[key])]
        if not flagged:
            continue
        r = sweep.results[flagged[0]]
        found = Diagnostic(code, where, f"bias point {flagged[0] + 1} of {len(sweep.results)} ({at(r)}): "
                                        + words(r.solver[key]))
        doc.diagnostics.append(found if accept.get(code) is None else acknowledge(found, accept[code]))


#: the corner check (registered): a point counts once its multiplication estimate is at least this, and a corner
#: ionises there when its elements' alpha is at least this share of the device's largest alpha
CORNER_MULTIPLICATION = 1.1
CORNER_ALPHA_SHARE = 0.5
#: a corner whose cells are larger than its Debye length counts from this share (its coarse elements average the
#: peak field away, so its alpha reads low against a refined corner's)
CORNER_COARSE_SHARE = 0.1


def junction_corners(g: Grid, net, insulator_codes) -> list:
    """The grid nodes where the junction turns a corner: interior nodes whose four cells are semiconductor and where
    the cells of one net-doping sign (donors above acceptors, or acceptors above donors; undoped cells have neither)
    make a 1-against-3 or a diagonal 2-against-2 pattern (two cells beside two, a straight edge, is no corner). The
    rule is the same for either sign, so a corner and its mirror image (n and p exchanged) are both corners.
    ``net[j, i]`` is the net doping of cell (j, i). Returns ``[(j, i)]`` (node row and column)."""
    ny, nx = g.cells.shape
    out = []
    for j in range(1, ny):
        for i in range(1, nx):
            around = [(j - 1, i - 1), (j - 1, i), (j, i), (j, i - 1)]          # counter-clockwise
            if any(int(g.cells[c]) in insulator_codes for c in around):
                continue
            for signs in ([net[c] > 0 for c in around], [net[c] < 0 for c in around]):
                count = sum(signs)
                if count in (1, 3) or (count == 2 and signs[0] == signs[2]):
                    out.append((j, i))
                    break
    return out


def _cell_net_doping(doc, g: Grid, kwargs) -> np.ndarray:
    """Net doping (donors minus acceptors, 1/m^3) at each cell's centre; NaN in insulator cells."""
    xc, yc = (g.x[1:] + g.x[:-1]) / 2, (g.y[1:] + g.y[:-1]) / 2
    X, Y = np.meshgrid(xc, yc, indexing="xy")
    out = np.full(g.cells.shape, np.nan)
    donors, acceptors = kwargs["donor_concentration"], kwargs["acceptor_concentration"]
    for code, name in enumerate(g.names):
        mask = g.cells == code
        if not mask.any():
            continue
        if isinstance(donors, dict):
            if name not in donors:
                continue
            out[mask] = donors[name] - acceptors[name]
        else:
            out[mask] = donors(X[mask], Y[mask]) - acceptors(X[mask], Y[mask])
    return out


def _element_alpha(mesh, psi, table, semis) -> np.ndarray:
    """alpha at |E| of each triangle (the larger carrier's, as the engine's mesh check), 0 outside the semiconductor."""
    tri = np.asarray(mesh.triangles)
    x = np.asarray(mesh.nodes)[tri]
    cross = (x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1]) - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1])
    p = np.asarray(psi)[tri]
    gx = (p[:, 0] * (x[:, 1, 1] - x[:, 2, 1]) + p[:, 1] * (x[:, 2, 1] - x[:, 0, 1]) + p[:, 2] * (x[:, 0, 1] - x[:, 1, 1])) / cross
    gy = (p[:, 0] * (x[:, 2, 0] - x[:, 1, 0]) + p[:, 1] * (x[:, 0, 0] - x[:, 2, 0]) + p[:, 2] * (x[:, 1, 0] - x[:, 0, 0])) / cross
    field = np.hypot(gx, gy)
    names = list(mesh.region_names)
    region = np.asarray(mesh.regions)
    alpha = np.zeros(len(tri))
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        for code, name in enumerate(names):
            if name not in semis:
                continue
            m = (region == code) & (field > 0)
            coef = {k: table[k][name] for k in ("electron_a", "electron_b", "hole_a", "hole_b")}
            alpha[m] = np.maximum(coef["electron_a"] * np.exp(-coef["electron_b"] / field[m]),
                                  coef["hole_a"] * np.exp(-coef["hole_b"] / field[m]))
    return alpha


def cells_beyond_debye(cell, debye) -> bool:
    """The corner check's comparison: True (W-) when the corner's cells are larger than the Debye length."""
    return cell > debye


def _corner_debye(doc, g: Grid, kwargs, net, j, i):
    """The Debye length of a corner's lighter side (the cell of the smallest net doping round node (j, i)), with the
    density at least 2 ni as the mesh check's (an undoped cell has the intrinsic Debye length). Returns
    (debye, density, region)."""
    from scipy.constants import Boltzmann, e, epsilon_0
    around = [(j - 1, i - 1), (j - 1, i), (j, i), (j, i - 1)]
    lighter = min(around, key=lambda c: abs(net[c]))
    region = g.names[int(g.cells[lighter])]
    density = max(abs(float(net[lighter])), 2.0 * float(kwargs["intrinsic_carrier_concentration"][region]))
    eps = float(kwargs["relative_permittivity"][region]) * epsilon_0
    vt = Boltzmann * float(kwargs["temperature"]) / e
    return float(np.sqrt(eps * vt / (e * density))), density, region


def corner_finding(doc, sweep, kwargs, mesh):
    """The corner check's finding (registered): a junction corner counts at a bias point whose multiplication
    estimate is at least CORNER_MULTIPLICATION when its elements hold at least CORNER_ALPHA_SHARE of the device's
    largest alpha there. W- (``cells_beyond_debye``) when any counted corner, at any point, has cells larger than the
    Debye length of its lighter side: the first such point, and its corner of the largest share. Otherwise I-: the
    first point that counts a corner, and its corner of the largest share. None when no corner counts. Returns a
    dict: code, point (index), corner (x, y), share, estimate, cell, debye, net doping (at least 2 ni) and region of
    the lighter side, undoped (the lighter side has no net doping) and counted (the corners counted at that point).
    A corner counts from CORNER_ALPHA_SHARE, or from CORNER_COARSE_SHARE when its cells are beyond its Debye length."""
    table = kwargs.get("impact_ionisation")
    if not table:
        return None
    g = grid(doc)
    regions, insulators, semis = _regions(doc)
    insulator_codes = {g.names.index(r) for r in insulators if r in g.names}
    net = _cell_net_doping(doc, g, kwargs)
    corners = junction_corners(g, net, insulator_codes)
    if not corners:
        return None
    nxp = len(g.x)
    tri = np.asarray(mesh.triangles)
    touching = {c: np.flatnonzero((tri == c[0] * nxp + c[1]).any(axis=1)) for c in corners}
    debye, cell = {}, {}
    for j, i in corners:
        debye[(j, i)] = _corner_debye(doc, g, kwargs, net, j, i)
        cell[(j, i)] = float(max(g.x[i] - g.x[i - 1], g.x[i + 1] - g.x[i], g.y[j] - g.y[j - 1], g.y[j + 1] - g.y[j]))
    first = coarse = None
    for k, point in enumerate(sweep.results):
        estimate = point.solver.get("multiplication_estimate", np.nan)
        if not estimate >= CORNER_MULTIPLICATION:
            continue
        alpha = _element_alpha(mesh, point.electric_potential, table, semis)
        peak = float(alpha.max())
        if peak <= 0:
            continue
        share = {c: float(alpha[touching[c]].max()) / peak for c in corners}
        beyond = [c for c in corners if cells_beyond_debye(cell[c], debye[c][0]) and share[c] >= CORNER_COARSE_SHARE]
        live = [c for c in corners if share[c] >= CORNER_ALPHA_SHARE or c in beyond]
        if not live:
            continue
        if first is None:
            first = (k, max(live, key=lambda c: share[c]), share, estimate, len(live))
        if beyond:
            coarse = (k, max(beyond, key=lambda c: share[c]), share, estimate, len(live))
            break
    if first is None:
        return None
    k, (j, i), share, estimate, counted = coarse or first
    length, density, region = debye[(j, i)]
    around = [(j - 1, i - 1), (j - 1, i), (j, i), (j, i - 1)]
    code = "W-AVALANCHE-SHARP-CORNER" if coarse else "I-AVALANCHE-SHARP-CORNER"
    return {"code": code, "point": k, "corner": (float(g.x[i]), float(g.y[j])), "share": share[(j, i)],
            "estimate": float(estimate), "cell": cell[(j, i)], "debye": length, "net_doping": density, "region": region,
            "undoped": bool(min(abs(float(net[c])) for c in around) == 0.0), "counted": counted}


def corner_words(found, volts, points) -> str:
    """The corner check's message for a finding of ``corner_finding`` at a point of ``points`` whose electrode
    potentials read ``volts``."""
    x, y = found["corner"]
    counted = found.get("counted", 1)
    where = (f"bias point {found['point'] + 1} of {points} ({volts}): the junction turns a corner at "
             f"({x:.6g}, {y:.6g}) m, where alpha is {found['share']:.3g} of the device's largest (multiplication "
             f"estimate {found['estimate']:.4g}); its cells are {found['cell']:.3g} m and the Debye length of its "
             f"lighter side is {found['debye']:.3g} m (net doping {found['net_doping']:.3g} m^-3, at least 2 ni, of "
             f"region {found['region']!r} next to the corner)")
    if counted > 1:
        where += f"; {counted} corners of the doping ionise at that point"
    if found["code"].startswith("W-"):
        return (f"{where}. The cells there are larger than the Debye length, so the breakdown voltage depends on "
                f"them: {CORNER_MEASURED}; refine the corner")
    if found.get("undoped"):
        return (f"{where}. The cells at this corner were not judged: its lighter side is undoped, and the intrinsic "
                f"Debye length says nothing of the field at the corner")
    if counted > 1:
        return (f"{where}. If these corners are the steps of a rounding drawn with rects, the value is that of the "
                f"steps, not of a smooth junction")
    return (f"{where}. A real junction corner is rounded, and its breakdown voltage is higher than this sharp "
            f"corner's: the sharp value is a pessimistic model of the device")


#: what the corner check's W- text says was measured (K4, the K1 document)
CORNER_MEASURED = "MEASURED-LATER"


def _avalanche_corner(doc, contacts, sweep, kwargs, mesh) -> None:
    """``W-AVALANCHE-SHARP-CORNER`` / ``I-AVALANCHE-SHARP-CORNER`` (late, registered; ``corner_finding``), once per
    run, at its first point; ``W-AVALANCHE-CORNER-UNCHECKED`` when the check itself fails (it never loses the run)."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    name, _p, path = _entry(doc)
    accept = (doc.data.get("physics") or {}).get(name, {}).get("accept") or {}
    try:
        found = corner_finding(doc, sweep, kwargs, mesh)
        if found is None:
            return
        tags = {tag: cn for cn, (_kind, tag, _v, _phi) in contacts.items()}
        point = sweep.results[found["point"]]
        volts = ", ".join(f"{tags.get(t, t)} {point.electrode_potential[t]:.6g} V" for t in point.electrode_potential)
        code, words = found["code"], corner_words(found, volts, len(sweep.results))
    except Exception as exc:                                 # the check must not lose a finished run
        code = "W-AVALANCHE-CORNER-UNCHECKED"
        words = (f"the junction corners could not be checked for their cells ({type(exc).__name__}: {exc}); the "
                 f"solved results are kept")
    diagnostic = Diagnostic(code, f"{path}.impact_ionisation", words)
    reason = accept.get(code)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))


def semiconductor2d_mesh(doc):
    """``(mesh, Grid)`` of a semiconductor document: the mesh ``run`` solves on."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    return build_mesh(doc)


def solve_semiconductor2d(doc, meshed, verbose=False):
    """Solve a semiconductor document on ``meshed`` = ``semiconductor2d_mesh(doc)``: the engine's sweep and the
    result, as ``run`` does on the same mesh (equal arrays and summary but for the timing)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, g = meshed
    start = time.perf_counter()
    sweep, kwargs = solve(doc, mesh)
    result = SemiconductorRunResult(doc, mesh, g, kwargs, sweep, {"mesh": 0.0, "solve": time.perf_counter() - start},
                                    [])
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def run(doc, verbose=True):
    doc.validate()
    start = time.perf_counter()
    mesh, g = build_mesh(doc)
    mesh_seconds = time.perf_counter() - start
    start = time.perf_counter()
    sweep, kwargs = solve(doc, mesh)
    result = SemiconductorRunResult(doc, mesh, g, kwargs, sweep,
                                    {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class SemiconductorRunResult:
    """A semiconductor result in SI: ``sweep`` is galerkin's ``DriftDiffusionSweep``. Point 0 of every per-point
    array is the equilibrium (every contact at 0 V), point k the k-th bias point. Currents are per metre of depth,
    or through the device's depth when ``geometry...depth`` is given."""
    doc: Document
    mesh: object
    grid: Grid
    solver_arguments: dict
    sweep: object
    timings: dict
    log: list
    result_format: str = RESULT_FORMAT
    field_layout: str = FIELD_LAYOUT
    #: written next to the common files (the CLI lists them)
    extra_files: tuple = field(default=(IV_FILE,))

    @property
    def physics_type(self) -> str:
        return TYPE

    @property
    def points(self) -> list:
        """The equilibrium, then each bias point (galerkin ``DriftDiffusionResult``)."""
        return [self.sweep.equilibrium, *self.sweep.results]

    def _depth(self):
        _cname, comp, base = _component(self.doc)
        d = self.doc.si["geometry"]["components"][_cname].get("depth")
        return None if d is None else float(d)

    def contacts(self) -> dict:
        regions, insulators, _semis = _regions(self.doc)
        return _contacts(self.doc, self.grid, regions, insulators)

    def arrays(self) -> dict:
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "semiconductor_nodes": np.asarray(self.sweep.equilibrium.semiconductor_nodes, dtype=bool)}
        for key in FIELDS:
            out[key] = np.stack([np.asarray(getattr(r, key), dtype=float) for r in self.points])
        return out

    def field_specs(self) -> dict:
        a = self.arrays()
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes",
                                    "shape": list(a["node_coordinates"].shape), "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": list(a["triangles"].shape)},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": list(a["triangle_regions"].shape)},
               "semiconductor_nodes": {"quantity": None, "location": "nodes", "shape": list(a["semiconductor_nodes"].shape)}}
        for key in FIELDS:
            out[key] = {"quantity": key, "location": "points_nodes", "shape": list(a[key].shape)}
        return out

    def currents(self) -> dict:
        """``{contact: {"voltage", "inward_current", "inward_electron_current", "inward_hole_current",
        "rounding_bound", "below_rounding"}}``, one value per point (A/m, or A with a depth)."""
        depth = self._depth()
        scale = 1.0 if depth is None else depth
        out = {}
        for cname, (_kind, tag, _v, _phi) in self.contacts().items():
            rows = {"voltage": [], "inward_current": [], "inward_electron_current": [], "inward_hole_current": [],
                    "rounding_bound": [], "below_rounding": []}
            for r in self.points:
                total = float(r.inward_current_per_depth[tag]) * scale
                bound = float(r.solver["current_rounding_scale_per_depth"][tag]) * scale
                rows["voltage"].append(float(r.electrode_potential[tag]))
                rows["inward_current"].append(total)
                rows["inward_electron_current"].append(float(r.inward_electron_current_per_depth[tag]) * scale)
                rows["inward_hole_current"].append(float(r.inward_hole_current_per_depth[tag]) * scale)
                rows["rounding_bound"].append(bound)
                # below rounding: |I| <= the bound, or every ohmic contact at the same applied voltage (the exact
                # terminal currents are then zero, so any computed value is error)
                rows["below_rounding"].append(bool(abs(total) <= bound or r.solver["equal_ohmic_voltages"]))
            out[cname] = rows
        return out

    def result_lines(self) -> list:
        lines = [f"mesh: tensor grid {len(self.grid.x) - 1} x {len(self.grid.y) - 1} cells, {len(self.mesh.nodes)} "
                 f"nodes, {len(self.mesh.triangles)} triangles",
                 f"points: the equilibrium and {len(self.sweep.results)} bias point(s)"]
        unit = "A/m" if self._depth() is None else "A"
        for cname, rows in self.currents().items():
            last = rows["inward_current"][-1]
            flag = " (below its rounding bound)" if rows["below_rounding"][-1] else ""
            lines.append(f"{cname}: {rows['voltage'][-1]:g} V, inward current {last:.6g} {unit}{flag} at the last point")
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, _p, _path = _entry(doc)
        depth = self._depth()
        per = "_per_depth" if depth is None else ""
        regions, insulators, _semis = _regions(doc)
        names = list(self.mesh.region_names)
        codes = np.asarray(self.mesh.regions)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "region_names": names,
               "regions": {r: {"material": regions[r], "insulator": r in insulators,
                               "triangles": int(np.sum(codes == i))} for i, r in enumerate(names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "grid": [len(self.grid.x) - 1, len(self.grid.y) - 1],
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "points": 1 + len(self.sweep.results),
               "statistics": "boltzmann", "other_boundaries": "insulated"}
        contacts = {}
        for cname, rows in self.currents().items():
            kind, tag, _v, phi = self.contacts()[cname]
            entry = {"type": kind, "boundary": tag, "voltage": ta(rows["voltage"], "electrode_potential"),
                     f"inward_current{per}": ta(rows["inward_current"], f"inward_current{per}"),
                     f"inward_electron_current{per}": ta(rows["inward_electron_current"],
                                                         f"inward_electron_current{per}" if per else
                                                         "inward_current"),
                     f"inward_hole_current{per}": ta(rows["inward_hole_current"],
                                                     f"inward_hole_current{per}" if per else "inward_current"),
                     "rounding_bound": ta(rows["rounding_bound"], f"inward_current{per}"),
                     "below_rounding": rows["below_rounding"]}
            if phi is not None:
                entry["work_function_difference"] = vo(phi, "work_function_difference")
            contacts[cname] = entry
        out["contacts"] = contacts
        scale = 1.0 if depth is None else depth
        imbalance = [float(r.current_imbalance_per_depth) * scale for r in self.points]
        bound = [sum(float(v) for v in r.solver["current_rounding_scale_per_depth"].values()) * scale +
                 1e-12 * max([abs(float(v)) * scale for v in r.inward_current_per_depth.values()] or [0.0])
                 for r in self.points]
        out[f"current_imbalance{per}"] = ta(imbalance, f"current_imbalance{per}")
        out["current_imbalance_bound"] = ta(bound, f"current_imbalance{per}")
        out["maximum_electric_potential"] = vo(float(np.max(self.arrays()["electric_potential"])), "electric_potential")
        out["minimum_electric_potential"] = vo(float(np.min(self.arrays()["electric_potential"])), "electric_potential")
        out["iterations"] = [int(r.solver["iterations"]) for r in self.points]
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def iv_csv(self) -> str:
        unit = "A_per_m" if self._depth() is None else "A"
        currents = self.currents()
        header = ["point"]
        for c in currents:
            header += [f"{c}_voltage_V", f"{c}_current_{unit}", f"{c}_rounding", f"{c}_below_rounding"]
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(header)
        for k in range(len(self.points)):
            row = ["equilibrium" if k == 0 else k]
            for rows in currents.values():
                row += [repr(rows["voltage"][k]), repr(rows["inward_current"][k]), repr(rows["rounding_bound"][k]),
                        str(rows["below_rounding"][k]).lower()]
            w.writerow(row)
        return buf.getvalue()

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz", IV_FILE)
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a fresh "
                                  "output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        (outdir / IV_FILE).write_text(self.iv_csv(), encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT), metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = _entry(doc)
    regions, insulators, semis = _regions(doc)
    g = grid(doc)
    contacts = _contacts(doc, g, regions, insulators)
    points = max([len(v) for _k, _t, v, _p in contacts.values()] + [1])
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {TYPE}, steady drift-diffusion (Boltzmann), per metre of depth",
             f"  regions: semiconductor {', '.join(semis)}" + (f"; insulator {', '.join(insulators)}" if insulators else ""),
             "  contacts: " + ", ".join(f"{c} ({k} on {t})" for c, (k, t, _v, _p) in contacts.items()),
             f"  the equilibrium and {points} bias point(s); recombination {p['recombination'] or 'none'}",
             f"  mesh: tensor grid {len(g.x) - 1} x {len(g.y) - 1} cells ({g.nodes} nodes)"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="semiconductor2d", types=frozenset({TYPE}), precedence=68,
    validate=validate, run=run, summary=summary_text, result_types=(SemiconductorRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of the semiconductor kind; use run(document)",
    slots=semiconductor_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
