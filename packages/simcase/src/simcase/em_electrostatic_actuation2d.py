# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.electrostatic_actuation2d``: an elastic electrode pulled towards a grounded one, up to the voltage it survives.

A format 0.3 document with one version 1 component of dimension ``2d``, meshed by ``mesh.element_size`` on the region
route of ``em.electrostatics2d``, is solved with ``galerkin.electrostatic_actuation``: the regions of ``solid_regions``
are one conducting plane-strain St. Venant-Kirchhoff solid at the voltage, every other region is the gap, the boundaries
of ``ground`` are at 0 V.

Every run follows the curve from V = 0 to find where the solid stops being stable. That voltage comes first in the
summary, ``stability.usable_limit``, with the reason: ``pull_in`` (the voltage has its maximum there) or
``another_mode_before_the_voltage_maximum`` (surface ripples of a soft, thick layer). The maximum of the voltage is called
``voltage_maximum``, never a pull-in voltage unless the two are the same state. Each voltage of
``prescribed_electric_potential`` then gets a ``status``; only ``stable`` ones carry a displacement, a force and a charge.

The error of locating the limit on the curve (``located_within_travel``) is kept apart from the error of the mesh, which a
run cannot know. The engine judges ripples shorter than the mesh resolves point by point; the limit over all motions of the
mesh is given next to the usable one. A coarse mesh can still put the limit too high, so the summary says so whenever the
gap or the solid has few element layers or the elements at the surface are long (``RIPPLE_LAYERS``, ``SOLID_LAYERS``,
``SURFACE_EDGE``), whether or not ripples were found.

With ``mode_count`` the natural frequencies of small vibration at each stable voltage are given too, with the voltage held
(``solve_electrostatic_actuation_modes_2d``). A voltage at which the solid is stable but the mesh is not (single elements
give way first) gets no frequency: its lowest modes would be errors of the mesh.

See docs/packages/simcase/em_electrostatic_actuation2d.md.
"""

from __future__ import annotations

import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import results_common
from .diagnostics import DocumentError
from .mechanics import CLAMPS
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.electrostatic_actuation2d"
RESULT_FORMAT = "em.electrostatic_actuation2d-result-v1"
FIELD_LAYOUT = "em-electrostatic-actuation2d-p2-v1"
VOLTAGE = "prescribed_electric_potential"
SUPPORTS = "prescribed_displacement"
COMPONENTS = ("x", "y")
#: the curve ends at this surface displacement over the gap unless the document says otherwise
MAXIMUM_TRAVEL = 0.6
#: the engine locates a loss of stability to this travel (galerkin.electrostatic_actuation, _LIMIT_WIDTH)
LOCATED_WITHIN = 1e-6
#: relative voltage step of the sensitivity d ln(travel) / d ln(V)
SENSITIVITY_STEP = 1e-6
#: above this sensitivity a voltage is flagged as near the limit
SENSITIVITY_LIMIT = 10.0
#: the mesh is called coarse with fewer element layers across the gap, fewer in the solid, or longer elements at the surface
#: (over the gap); any of them can hide or delay ripples
RIPPLE_LAYERS = 8
SOLID_LAYERS = 4
SURFACE_EDGE = 0.5
MESH_NOTE = ("{findings}; a coarse mesh can put this limit too high (on the unsafe side), or miss an earlier loss of "
             "stability. Refine the mesh and compare two meshes")
ALL_MOTIONS_NOTE = ("the limit when single-element motions count too, which no mesh resolves: its distance from the usable "
                    "limit is a mesh error that refining need not reduce")
#: the most natural frequencies a document may ask for
MAXIMUM_MODES = 20
#: the share of a mode in motions of single elements above which it is reported (galerkin's own bound)
UNRESOLVED = 0.1
VIBRATION_NOTE = ("small undamped vibration about the static state with the voltage held by the source; at a fixed charge the "
                  "frequencies differ. No damping and no dynamic pull-in: a voltage applied at once can pull the electrode in "
                  "below the static limit")
RIPPLES_NOTE = ("short ripples are not judged on {edges} of {all} surface edges, which are near corners; the ripple limit was checked "
                "against an independent reference in uniform states only")
NO_LIMIT_NOTE = ("not included: no limit was found on this mesh, which does not show that the solid is stable: a finer mesh can find "
                 "one at a lower voltage; compare two meshes")
NO_RIPPLES_NOTE = "short ripples are not judged at all: all {all} surface edges are near corners"
CORNER_NOTE = ("the field at a corner of a soft solid grows as the mesh is refined, so this limit can be too high (on the unsafe "
               "side) by an unknown amount; halve the element size and compare, and do not use the limit when the two disagree")
#: the pressure eps V^2/(2 gap^2) over Young's modulus above which the singular field at a corner matters for a soft solid
SOFT = 1e-3
_REFUSED = {
    "traction": "mechanical loads are not taken; the electric force is the only load",
    "gauge_pressure": "mechanical loads are not taken; the electric force is the only load",
    "body_force_density": "mechanical loads are not taken; the electric force is the only load",
    "free_charge_density": "free charge is not taken; the gap is a charge-free dielectric",
    "plane": "the solid is always in plane strain",
    "pull_in_electric_potential": "the limit is a result (stability.usable_limit of the summary), not an input",
}


# ----------------------------------------------------------------------------- reading

def actuation_slots():
    """The physics slots of em.electrostatic_actuation2d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"

    def names(key, **extra):
        return [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"], **extra},
                {"pattern": f"{p}.{key}[]", "kind": "string"}]
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           *names("solid_regions", required=True), *names("ground", required=True), *names("sliding_boundary"),
           {"pattern": f"{p}.{SUPPORTS}", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.{SUPPORTS}.*", "kind": "quantity", "quantity": "prescribed_displacement", "forms": ["CO"],
            "components": list(COMPONENTS)},
           {"pattern": f"{p}.{VOLTAGE}", "kind": "quantity", "quantity": "prescribed_electric_potential",
            "forms": ["QS", "AV", "TA"], "default": None,
            "default_reason": "absent: the curve and the limit only, no state at a voltage"},
           {"pattern": f"{p}.maximum_travel", "kind": "quantity", "quantity": "maximum_travel", "forms": ["BD", "AV"],
            "default": MAXIMUM_TRAVEL,
            "default_reason": "structural default: the curve ends when the surface has moved 0.6 of the gap"},
           {"pattern": f"{p}.mode_count", "kind": "quantity", "quantity": "mode_count", "forms": ["BC"]}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["relative_permittivity", "youngs_modulus", "poisson_ratio", "mass_density"]}}]
    return tuple(out + common.common_slots(TYPE, True))


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 2d component")
    return None


def voltages(p) -> list:
    """The requested voltages in V, in the document's order (empty when there are none)."""
    given = p.get(VOLTAGE)
    if given is None:
        return []
    return [float(v) for v in np.atleast_1d(np.asarray(given, dtype=float))]


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        common.refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if not doc.is_version_1:
        common.refuse(f"{TYPE} takes a version 1 geometry block with one 2d component", "geometry")
    where = f"geometry.components.{doc.component.name}"
    region_mesh_settings_03(doc, f"a {TYPE} document")
    h = handoff_03(doc)
    dropped = dropped_features(h)
    if dropped:
        common.refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.",
                      f"{where}.features")
    mesh_controls_03(doc, h)
    regions = {r["name"]: r["material"] for r in h.regions() if r["material"] is not None}
    if h.background.get("material") is not None:
        regions["background"] = h.background["material"]
    solid = _solid_regions(p, path, regions)
    count = p.get("mode_count")
    if count is not None and not 1 <= count <= MAXIMUM_MODES:
        common.refuse(f"{path}.mode_count: 1 to {MAXIMUM_MODES} natural frequencies (got {count})", f"{path}.mode_count",
                      "E-DOMAIN")
    _check_materials(doc, regions, solid, where, vibrates=count is not None)
    _check_boundaries(doc, h, p, path)
    volts = voltages(p)
    if any(not np.isfinite(v) or v < 0 for v in volts) or any(b <= a for a, b in zip(volts, volts[1:])):
        common.refuse(f"{path}.{VOLTAGE}: give voltages >= 0 in increasing order (the force depends on the square of "
                      "the voltage)", f"{path}.{VOLTAGE}", "E-DOMAIN")
    travel = p.get("maximum_travel")
    if isinstance(travel, bool) or not 0.0 < float(travel) < 1.0:
        common.refuse(f"{path}.maximum_travel: a fraction of the gap between 0 and 1 (got {travel})",
                      f"{path}.maximum_travel", "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}}; give several voltages as "
                      f"{VOLTAGE}: {{\"unit\": \"V\", \"values\": [..]}}", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


def _solid_regions(p, path, regions):
    names = list(p.get("solid_regions") or [])
    if not names:
        common.refuse(f"{path}.solid_regions: name the region(s) of the elastic electrode", f"{path}.solid_regions",
                      "E-KEY-MISSING")
    for i, name in enumerate(names):
        at = f"{path}.solid_regions[{i}]"
        if name not in regions:
            common.refuse(f"{at}: {name!r} is not a region with a material (its names: {sorted(regions)})", at,
                          "E-SELECTION-UNKNOWN")
        if name in names[:i]:
            common.refuse(f"{at}: {name!r} is listed twice", at)
    if set(names) == set(regions):
        common.refuse(f"{path}.solid_regions: every region is solid; the gap needs a region of its own",
                      f"{path}.solid_regions")
    return set(names)


def _check_materials(doc, regions, solid, where, vibrates=False):
    """The solid's regions share one local material with E and nu, and a density when it vibrates; the gap's share one real
    permittivity."""
    materials = doc.si.get("materials") or {}
    for mname in dict.fromkeys(regions.values()):
        if mname != common.VACUUM and mname not in materials:
            common.refuse(f"{where}: material {mname!r} is not \"{common.VACUUM}\" or a name of materials", "materials",
                          "E-MATERIAL-UNKNOWN")
    elastic = set()
    for region in sorted(solid):
        mname = regions[region]
        if mname == common.VACUUM:
            common.refuse(f"{where}: the solid region {region!r} is \"{common.VACUUM}\"; give it a material with "
                          "youngs_modulus and poisson_ratio", "materials", "E-PROPERTY-MISSING")
        for key in ("youngs_modulus", "poisson_ratio", *(("mass_density",) if vibrates else ())):
            if materials[mname].get(key) is None:
                common.refuse(f"materials.{mname}.{key}: the solid region {region!r} needs it"
                              + (" for mode_count" if key == "mass_density" else ""), f"materials.{mname}.{key}",
                              "E-PROPERTY-MISSING")
        modulus, ratio = float(materials[mname]["youngs_modulus"]), float(materials[mname]["poisson_ratio"])
        if not modulus > 0:
            common.refuse(f"materials.{mname}.youngs_modulus: must be > 0", f"materials.{mname}.youngs_modulus", "E-DOMAIN")
        if not -1.0 < ratio < 0.5:
            common.refuse(f"materials.{mname}.poisson_ratio: must lie in (-1, 0.5)", f"materials.{mname}.poisson_ratio",
                          "E-DOMAIN")
        elastic.add((modulus, ratio, float(materials[mname]["mass_density"]) if vibrates else None))
    if len(elastic) > 1:
        common.refuse("materials: the solid regions need the same youngs_modulus and poisson_ratio"
                      + (" and mass_density" if vibrates else "") + " (one uniform solid)", "materials")
    gap = set()
    for region in sorted(set(regions) - solid):
        mname = regions[region]
        eps = 1.0 if mname == common.VACUUM else materials[mname].get("relative_permittivity", 1.0)
        at = f"materials.{mname}.relative_permittivity"
        if common.authored_is_complex(doc, mname, "relative_permittivity") or np.imag(eps) != 0:
            common.refuse(f"{at}: {TYPE} takes a real relative_permittivity (a static, lossless gap)", at, "E-VALUE-FORM")
        eps = float(np.real(eps))                      # the reader holds every permittivity as a complex number
        if not eps > 0:
            common.refuse(f"{at}: must be > 0 (got {eps:g})", at, "E-DOMAIN")
        gap.add(eps)
    if len(gap) > 1:
        common.refuse("materials: the regions of the gap need the same relative_permittivity (a layered gap is not "
                      "supported)", "materials")


def _check_boundaries(doc, h, p, path):
    from .thermal_regions import boundary_names, exterior_sides
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for key in ("ground", "sliding_boundary"):
        common.check_boundary_list(p, key, path, allowed, axis, what=key, interior=interior)
    if not p.get("ground"):
        common.refuse(f"{path}.ground: name the boundary of the grounded electrode", f"{path}.ground", "E-KEY-MISSING")
    common.disjoint({k: list(p.get(k) or []) for k in ("ground", "sliding_boundary")}, path)
    supports = p.get(SUPPORTS) or {}
    for bname, value in supports.items():
        at = f"{path}.{SUPPORTS}.{bname}"
        common.check_boundary_name(bname, at, allowed, axis, what=SUPPORTS, interior=interior)
        if not value or not set(value) <= set(COMPONENTS):
            common.refuse(f"{at}: expected x and/or y", at, "E-KEY-MISSING")
        for c, v in value.items():
            if float(v) != 0.0:
                common.refuse(f"{at}.{c}: only 0 is taken (a support); a moved support is not supported", f"{at}.{c}",
                              "E-DOMAIN")
    if {c for value in supports.values() for c in value} != set(COMPONENTS):
        common.refuse(f"{path}.{SUPPORTS}: the supports leave a rigid-body motion free; hold x and y somewhere, and block "
                      f"rotation{CLAMPS}", f"{path}.{SUPPORTS}")
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    named = set(supports) | set(p["ground"]) | set(p.get("sliding_boundary") or [])
    name = path.split(".", 1)[1]
    from physmat.units import Diagnostic
    for side in [*exterior_sides(h)[1], *tags]:
        if side in named:
            continue
        found = Diagnostic("I-DEFAULT-BOUNDARY", f"physics.{name}.{SUPPORTS}.{side}",
                           f"boundary {side!r} has no entry: where it borders the solid it is free of traction, where it "
                           "borders the gap it is insulated and stays in place")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- the model on its mesh

def solver_arguments(doc, mesh, region_materials):
    """``(two-region mesh, keyword arguments both engine functions share, (gap, solid) element layers)``."""
    from galerkin.mesh import Mesh
    _name, p, path = common.entry(doc)
    nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    names = list(mesh.region_names)
    missing = [r for r in p["solid_regions"] if r not in names]
    if missing:
        common.refuse(f"{path}.solid_regions: no triangle lies in {missing[0]!r}", f"{path}.solid_regions",
                      "E-SELECTION-UNKNOWN")
    solid = np.isin(np.asarray(mesh.regions), [names.index(r) for r in p["solid_regions"]])
    if np.all(solid) or not np.any(solid):
        common.refuse(f"{path}.solid_regions: the mesh needs both a solid and a gap", f"{path}.solid_regions")
    corners = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    owner = np.tile(solid, 3)
    of_solid = {tuple(e) for e in corners[owner].tolist()}

    def split(tag, at):
        if tag not in mesh.boundary_edges:
            common.refuse(f"{at}: no mesh edge lies on {tag!r}", at, "E-SELECTION-UNKNOWN")
        edges = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
        mine = np.array([tuple(e) in of_solid for e in edges.tolist()], dtype=bool)
        return edges[mine], edges[~mine]
    edges, held = {}, {}
    for tag, value in p[SUPPORTS].items():
        at = f"{path}.{SUPPORTS}.{tag}"
        on_solid, _gap = split(tag, at)
        if not len(on_solid):
            common.refuse(f"{at}: {tag!r} does not touch the solid", at, "E-SELECTION-UNKNOWN")
        edges[f"support:{tag}"] = on_solid
        held[f"support:{tag}"] = tuple(0.0 if c in value else None for c in COMPONENTS)
    ground = []
    for i, tag in enumerate(p["ground"]):
        at = f"{path}.ground[{i}]"
        on_solid, on_gap = split(tag, at)
        if len(on_solid) or not len(on_gap):
            common.refuse(f"{at}: {tag!r} touches the solid; the grounded electrode borders the gap only", at)
        ground.append(on_gap)
    sliding = []
    for i, tag in enumerate(p.get("sliding_boundary") or []):
        at = f"{path}.sliding_boundary[{i}]"
        _solid, on_gap = split(tag, at)
        if not len(on_gap):
            common.refuse(f"{at}: {tag!r} does not touch the gap", at, "E-SELECTION-UNKNOWN")
        edges[f"sliding:{tag}"] = on_gap
        sliding.append(f"sliding:{tag}")
    ground = np.unique(np.concatenate(ground))
    two = Mesh(nodes, tri, {k: np.unique(e) for k, e in edges.items()}, edges, np.where(solid, 0, 1), ("solid", "gap"))
    record = doc.si["materials"][region_materials[p["solid_regions"][0]]]
    gap_region = next(names[i] for i in np.unique(np.asarray(mesh.regions)[~solid]))
    eps = common.material_value(doc, region_materials[gap_region], "relative_permittivity", 1.0)
    kwargs = {"youngs_modulus": float(record["youngs_modulus"]), "poisson_ratio": float(record["poisson_ratio"]),
              "relative_permittivity": float(np.real(eps)), "ground": ground, "prescribed_displacement": held,
              "sliding_boundary": tuple(sliding)}
    surface = np.intersect1d(tri[solid], tri[~solid])
    return two, kwargs, (gap_layers(tri[~solid], np.unique(tri[solid]), ground, len(nodes)),
                         solid_layers(tri[solid], surface, len(nodes)))


def solid_layers(cells, surface, n) -> int:
    """The number of element layers of ``cells`` from the surface to the solid's deepest node."""
    reached = np.zeros(n, dtype=bool)
    reached[surface] = True
    for layer in range(len(cells) + 1):
        if np.all(reached[cells]):
            return layer
        new = reached.copy()
        new[cells[np.any(reached[cells], axis=1)]] = True
        if np.array_equal(new, reached):                    # a part of the solid without a surface on the gap
            return layer
        reached = new
    return 0


def gap_layers(cells, start, ground, n) -> int:
    """The smallest number of element layers of ``cells`` between the solid's nodes and the ground's."""
    reached, target = np.zeros(n, dtype=bool), np.zeros(n, dtype=bool)
    reached[start], target[ground] = True, True
    for layer in range(1, len(cells) + 2):
        new = reached.copy()
        new[cells[np.any(reached[cells], axis=1)]] = True
        if np.any(new & target):
            return layer
        if np.array_equal(new, reached):
            break
        reached = new
    return 0


# ----------------------------------------------------------------------------- solving

def run(doc, verbose=True):
    from galerkin.electrostatic_actuation import (ActuationConvergenceError, UnjudgedMotionWarning, electrostatic_actuation_path_2d,
                                                  solve_electrostatic_actuation_2d)
    doc.validate()
    _name, p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    model, kwargs, layers = solver_arguments(doc, mesh, region_materials)
    start = time.perf_counter()
    try:
        with warnings.catch_warnings():
            # the early loss of stability and a motion that is not judged are reported by this kind's own diagnostics
            warnings.simplefilter("ignore", UnjudgedMotionWarning)
            warnings.filterwarnings("ignore", message="the solid loses its stability", category=RuntimeWarning)
            stopped = None
            try:
                curve = electrostatic_actuation_path_2d(model, maximum_travel=float(p["maximum_travel"]), **kwargs)
            except ActuationConvergenceError as exc:
                # a curve that stopped beyond the limit has answered the question
                if exc.path is None or exc.path.stability_limit_index is None:
                    raise
                curve, stopped = exc.path, str(exc)
        limit = curve.stability_limit_electric_potential
        end = float(curve.electric_potential[-1]) if limit is None else limit
        asked = voltages(p)
        inside = [v for v in asked if v < end]
        wanted = sorted({v for v in inside} | {v*(1.0 - SENSITIVITY_STEP) for v in inside if v > 0})
        states = solve_electrostatic_actuation_2d(model, electric_potential=wanted, **kwargs) if wanted else None
        modes, mode_index = _modes(doc, p, path, model, kwargs, region_materials, curve, inside)
    except DocumentError:
        raise
    except (ValueError, ActuationConvergenceError) as exc:
        common.solver_refusal(exc, path)
    result = ElectrostaticActuation2DRunResult(
        doc, mesh, model, region_materials, kwargs, *layers, curve, states,
        {v: wanted.index(v) for v in inside}, {v: wanted.index(v*(1.0 - SENSITIVITY_STEP)) for v in inside if v > 0},
        {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, stopped=stopped,
        modes=modes, mode_index=mode_index)
    result.flag()
    from . import actuation_mesh
    actuation_mesh.flag(result, float(p["maximum_travel"]))
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _modes(doc, p, path, model, kwargs, region_materials, curve, inside):
    """(galerkin's modes or None, {volts: row}): for the voltages below both the usable limit and that of all mesh motions."""
    from galerkin.electrostatic_actuation import solve_electrostatic_actuation_modes_2d
    if p.get("mode_count") is None:
        return None, {}
    on_mesh = curve.mesh_stability_limit_electric_potential
    asked = [v for v in inside if on_mesh is None or v < on_mesh]
    density = float(doc.si["materials"][region_materials[p["solid_regions"][0]]]["mass_density"])
    with warnings.catch_warnings():
        # modes of single elements are reported by this kind's own diagnostic
        warnings.filterwarnings("ignore", message=r"mode \d+ at .* moves single elements", category=RuntimeWarning)
        try:
            modes = solve_electrostatic_actuation_modes_2d(model, mass_density=density, electric_potential=asked or 0.0,
                                                           mode_count=int(p["mode_count"]), **kwargs)
        except ValueError as exc:
            if "mode_count must not exceed" not in str(exc):
                raise
            common.refuse(f"{path}.mode_count: more modes than the mesh has motions: {exc}", f"{path}.mode_count", "E-DOMAIN")
    return modes, {v: k for k, v in enumerate(asked)}


# ----------------------------------------------------------------------------- results

def _value(value, quantity) -> dict:
    """``{"value": SI double or null, "unit": ..}``: null where the curve or the voltage gives no number."""
    if value is None:
        return {**results_common.value_object(0.0, quantity), "value": None}
    return results_common.value_object(value, quantity)


@dataclass
class ElectrostaticActuation2DRunResult:
    """A run in SI: ``curve`` is galerkin's ElectrostaticActuation2DResult of the path from V = 0, ``states`` the one of
    the requested voltages below the limit (None when there are none), ``state_index`` {volts: its index there}."""
    doc: Document
    mesh: object
    model_mesh: object
    region_materials: dict
    solver_arguments: dict
    gap_element_layers: int
    solid_element_layers: int
    curve: object
    states: object
    state_index: dict
    lower_index: dict
    timings: dict
    log: list = field(default_factory=list)
    #: why the curve could not be followed to maximum_travel, when it stopped after the limit had been found
    stopped: str = None
    #: with mode_count: galerkin's ElectrostaticActuationModes2DResult and {volts: its row there}
    modes: object = None
    mode_index: dict = field(default_factory=dict)

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    # -- the limit

    @property
    def usable_limit(self):
        """The voltage (V) up to which the solid is stable, or None when the curve ended before it was found."""
        return self.curve.stability_limit_electric_potential

    @property
    def limit_reason(self):
        c = self.curve
        if c.stability_limit_index is None:
            return None
        return "pull_in" if c.stability_limit_index == c.pull_in_index else "another_mode_before_the_voltage_maximum"

    @property
    def curve_end_reason(self):
        return "maximum_travel" if self.stopped is None else "solver_stopped"

    @property
    def pressure_over_modulus(self) -> float:
        """eps V^2/(2 gap^2) over Young's modulus at the limit, or at the end of the curve without one."""
        from scipy.constants import epsilon_0
        volts = float(self.curve.electric_potential[-1]) if self.usable_limit is None else self.usable_limit
        a = self.solver_arguments
        return epsilon_0*a["relative_permittivity"]*(volts/self.curve.gap)**2/2/a["youngs_modulus"]

    def mesh_note(self):
        found = []
        if self.gap_element_layers < RIPPLE_LAYERS:
            found.append(f"the gap has {self.gap_element_layers} element layer(s) at its narrowest (fewer than {RIPPLE_LAYERS})")
        if self.solid_element_layers < SOLID_LAYERS:
            found.append(f"the solid has {self.solid_element_layers} element layer(s) behind its surface (fewer than {SOLID_LAYERS})")
        if self.surface_edge_over_gap > SURFACE_EDGE:
            found.append(f"elements at the surface are up to {self.surface_edge_over_gap:.2g} of the gap long (more than "
                         f"{SURFACE_EDGE:g})")
        note = MESH_NOTE.format(findings="; ".join(found)) if found else None
        if self.soft_with_corners:
            note = CORNER_NOTE if note is None else f"{note}. {CORNER_NOTE[0].upper()}{CORNER_NOTE[1:]}"
        return note

    @property
    def soft_with_corners(self) -> bool:
        return bool(self.curve.surface_edges_near_corners) and self.pressure_over_modulus > SOFT

    @property
    def surface_edge_over_gap(self) -> float:
        return float(self.curve.longest_surface_element_edge/self.curve.gap)

    # -- the requested voltages

    def voltage_rows(self) -> list:
        """One dict per requested voltage: status, travel, sensitivity and the state's index (SI floats)."""
        _name, p, _path = common.entry(self.doc)
        rows = []
        for v in voltages(p):
            i = self.state_index.get(v)
            if i is None:
                status = "no_stable_equilibrium" if self.usable_limit is not None else "beyond_the_end_of_the_curve"
                rows.append({"volts": v, "status": status, "index": None, "sensitivity": None})
                continue
            low = self.lower_index.get(v)
            sensitivity = None
            if low is not None:
                a, b = float(self.states.travel[low]), float(self.states.travel[i])
                sensitivity = (np.log(b) - np.log(a))/-np.log1p(-SENSITIVITY_STEP) if a > 0 else None
            rows.append({"volts": v, "status": "stable", "index": i, "sensitivity": sensitivity})
        return rows

    @property
    def unjudged_volts(self):
        """The voltage from which a motion that the mesh resolves too poorly to judge has lost its stiffness (V), or None."""
        seen = [r.unjudged_motion_electric_potential for r in (self.curve, self.states) if r is not None]
        seen = [v for v in seen if v is not None]
        on_mesh = self.curve.mesh_stability_limit_electric_potential
        return None if not seen else min(seen + ([] if on_mesh is None else [on_mesh]))

    def frequency_row(self, row) -> tuple:
        """(status, row of ``modes`` or None) of one of ``voltage_rows``."""
        if row["index"] is None:
            return row["status"], None
        k = self.mode_index.get(row["volts"])
        return ("mesh_unstable", None) if k is None else ("computed", k)

    def flag(self):
        """The run's own diagnostics, added to the document's."""
        from physmat.units import Diagnostic
        name, _p, path = common.entry(self.doc)

        def add(found):
            if not any(d.code == found.code and d.path == found.path for d in self.doc.diagnostics):
                self.doc.diagnostics.append(found)
        note = self.mesh_note()
        limit, top = self.usable_limit, self.curve.pull_in_electric_potential
        if self.limit_reason == "another_mode_before_the_voltage_maximum":
            where = (f", {limit/top:.4g} of the voltage maximum {top:.6g} V" if top is not None else "")
            add(Diagnostic("W-ACTUATION-EARLY-INSTABILITY", path,
                           f"the solid loses its stability at {limit:.6g} V{where}: another mode, such as a tilt or surface ripples, "
                           "gives way before pull-in; the voltage maximum is not a safe limit"
                           + (f"; {note}" if note else "")))
        if self.unjudged_volts is not None:
            add(Diagnostic("W-ACTUATION-UNJUDGED-MOTION", path,
                           f"from {self.unjudged_volts:.6g} V on a motion has lost its stiffness that this mesh resolves too poorly to judge: it may "
                           "be a tilt of the solid. States above that voltage are called stable and the limit may be too high, on the unsafe "
                           "side; give each overhang at least two elements along it, shorten long elements beside the solid, and avoid distorted ones"))
        if self.soft_with_corners:
            add(Diagnostic("W-ACTUATION-CORNERS", path,
                           f"the surface has corners and the solid is soft (electric pressure over Young's modulus "
                           f"{self.pressure_over_modulus:.2g}): {CORNER_NOTE}"))
        for k, row in enumerate(self.voltage_rows()):
            at = f"{path}.{VOLTAGE}" + (f".values[{k}]" if isinstance(self.doc.si["physics"][name][VOLTAGE], (list, tuple,
                                                                                                          np.ndarray)) else "")
            if row["status"] == "no_stable_equilibrium":
                told = told_apart(row['volts'], limit)
                add(Diagnostic("W-ACTUATION-ABOVE-LIMIT", at,
                               f"{told[0]} V is at or above the usable limit {told[1]} V: no stable equilibrium, "
                               "no displacement is given"))
            elif row["status"] == "beyond_the_end_of_the_curve":
                told = told_apart(row['volts'], float(self.curve.electric_potential[-1]))
                add(Diagnostic("W-ACTUATION-ABOVE-LIMIT", at,
                               f"{told[0]} V is above {told[1]} V, where the "
                               "curve ended at maximum_travel; no displacement is given: raise maximum_travel"))
            elif row["sensitivity"] is not None and row["sensitivity"] > SENSITIVITY_LIMIT:
                add(Diagnostic("W-ACTUATION-NEAR-LIMIT", at,
                               f"at {row['volts']:.6g} V a relative change of the voltage changes the displacement "
                               f"{row['sensitivity']:.3g} times as much; small errors of the mesh, the gap or the material "
                               "are amplified likewise"))
            if self.modes is None:
                continue
            status, m = self.frequency_row(row)
            if status == "mesh_unstable":
                add(Diagnostic("W-ACTUATION-MESH-MODES", at,
                               f"no natural frequencies at {row['volts']:.6g} V: the solid is stable, but single elements of "
                               f"this mesh give way from {self.curve.mesh_stability_limit_electric_potential:.6g} V on, so its "
                               "lowest modes would be errors of the mesh"))
            elif m is not None and np.max(self.modes.unresolved_fraction[m]) > UNRESOLVED:
                worst = int(np.argmax(self.modes.unresolved_fraction[m] > UNRESOLVED))
                add(Diagnostic("W-ACTUATION-MESH-MODES", at,
                               f"mode {worst + 1} at {row['volts']:.6g} V moves single elements of the surface "
                               f"(unresolved_fraction {self.modes.unresolved_fraction[m][worst]:.2g}): its frequency is an "
                               "error of the mesh"))

    # -- output

    def displacement(self, index) -> np.ndarray:
        """(N, 2) m at the mesh nodes of state ``index`` of ``states`` (in the gap, the motion of the mesh)."""
        return np.asarray(self.states.displacement[index])[:len(self.mesh.nodes)]

    def limit_line(self) -> str:
        limit, top = self.usable_limit, self.curve.pull_in_electric_potential
        if limit is None:
            return (f"usable limit: not found on this mesh up to travel {float(self.curve.travel[-1]):.4g} "
                    f"({float(self.curve.electric_potential[-1]):.8g} V), where the curve ended; a finer mesh can find one at a lower voltage")
        if self.limit_reason == "pull_in":
            return f"usable limit {limit:.8g} V: pull-in, the voltage has its maximum there"
        rest = "" if top is None else f"; the voltage maximum {top:.8g} V is not a safe limit"
        return f"usable limit {limit:.8g} V: another mode loses its stability before pull-in{rest}"

    def result_lines(self) -> list:
        lines = [self.limit_line()]
        if self.mesh_note():
            lines.append(f"note: {self.mesh_note()}")
        if self.curve.symmetry_note:
            lines.append(f"symmetry: {self.curve.symmetry_note}")
        lines.append(f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P2), "
                     f"{self.gap_element_layers} element layer(s) across the gap {self.curve.gap:.6g} m, {self.solid_element_layers} in the "
                     f"solid; the mesh error is not "
                     "part of any number here")
        for row in self.voltage_rows():
            if row["index"] is None:
                lines.append(f"{row['volts']:.8g} V: {row['status'].replace('_', ' ')}")
                continue
            i, s = row["index"], self.states
            fx, fy = -np.asarray(s.reaction_force_per_depth[i])
            lines.append(f"{row['volts']:.8g} V: largest surface displacement {float(s.travel[i])*s.gap:.8g} m "
                         f"({float(s.travel[i]):.4g} of the gap), electric force ({fx:.6g}, {fy:.6g}) N/m, charge "
                         f"{float(s.charge_per_depth[i]):.6g} C/m")
        if self.modes is not None:
            lines.append("natural frequencies at 0 V: " + ", ".join(f"{f:.8g}" for f in self.modes.unbiased_frequency) + " Hz")
            for row in self.voltage_rows():
                status, k = self.frequency_row(row)
                lines.append(f"natural frequencies at {row['volts']:.8g} V: " + (
                    status.replace("_", " ") if k is None else
                    ", ".join(f"{f:.8g}" for f in self.modes.frequency[k]) + " Hz"))
        return lines

    def arrays(self) -> dict:
        c = self.curve
        rows = [r for r in self.voltage_rows() if r["index"] is not None]
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "curve_electric_potential": np.asarray(c.electric_potential), "curve_travel": np.asarray(c.travel),
               "curve_charge_per_depth": np.asarray(c.charge_per_depth),
               "curve_electric_force_per_depth": 0.0 - np.asarray(c.reaction_force_per_depth),
               "curve_unstable_modes": np.asarray(c.unstable_modes, dtype=np.int64),
               "curve_stable": np.asarray(c.stable, dtype=bool)}
        if rows:
            out["electric_potential"] = np.array([r["volts"] for r in rows])
            out["displacement"] = np.stack([self.displacement(r["index"]) for r in rows])
        if self.modes is not None:
            out["unbiased_frequency"] = np.asarray(self.modes.unbiased_frequency)
            if self.mode_index:
                n = len(self.mesh.nodes)
                out["modal_electric_potential"] = np.array(list(self.mode_index))
                out["modal_frequency"] = np.asarray(self.modes.frequency)
                out["mode_shape"] = np.asarray(self.modes.mode_shapes)[:, :, :n]
        return out

    def field_specs(self) -> dict:
        n, m, s = len(self.mesh.nodes), len(self.mesh.triangles), len(self.curve.travel)
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                    "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
               "curve_electric_potential": {"quantity": "curve_electric_potential", "location": "curve", "shape": [s]},
               "curve_travel": {"quantity": "curve_travel", "location": "curve", "shape": [s]},
               "curve_charge_per_depth": {"quantity": "curve_charge_per_depth", "location": "curve", "shape": [s]},
               "curve_electric_force_per_depth": {"quantity": "curve_electric_force_per_depth", "location": "curve", "shape": [s, 2],
                                                  "components": ["x", "y"]},
               "curve_unstable_modes": {"quantity": None, "location": "curve", "shape": [s]},
               "curve_stable": {"quantity": None, "location": "curve", "shape": [s]}}
        k = sum(r["index"] is not None for r in self.voltage_rows())
        if k:
            out["electric_potential"] = {"quantity": "electric_potential", "location": "states", "shape": [k]}
            out["displacement"] = {"quantity": "displacement", "location": "nodes", "shape": [k, n, 2],
                                   "components": ["x", "y"]}
        if self.modes is not None:
            c, k = len(self.modes.unbiased_frequency), len(self.mode_index)
            out["unbiased_frequency"] = {"quantity": "unbiased_frequency", "location": "modes", "shape": [c]}
            if k:
                out["modal_electric_potential"] = {"quantity": "modal_electric_potential", "location": "states", "shape": [k]}
                out["modal_frequency"] = {"quantity": "modal_frequency", "location": "states_modes", "shape": [k, c]}
                out["mode_shape"] = {"quantity": None, "location": "nodes", "shape": [k, c, n, 2], "components": ["x", "y"]}
        return out

    def stability(self) -> dict:
        """The ``stability`` block of the summary: what limits the voltage, and how far that is known."""
        vo = _value
        c, limit, top = self.curve, self.usable_limit, self.curve.pull_in_electric_potential
        k = c.stability_limit_index
        out = {"usable_limit": {"electric_potential": vo(limit, "electric_potential"), "reason": self.limit_reason,
                                "travel": None if k is None else float(c.travel[k])},
               "voltage_maximum": vo(top, "electric_potential"),
               "usable_limit_over_voltage_maximum": None if limit is None or top is None else float(limit/top),
               "stable_up_to_the_voltage_maximum": None if limit is None else self.limit_reason == "pull_in"}
        if self.limit_reason == "pull_in":
            out["pull_in_electric_potential"] = vo(top, "electric_potential")
        out["located_within_travel"] = None if limit is None else LOCATED_WITHIN
        out["mesh_error"] = (NO_LIMIT_NOTE if limit is None else "not included: located_within_travel is the error of finding the limit on this mesh's curve; "
                             "compare two meshes")
        mesh = c.mesh_stability_limit_electric_potential
        out["limited_by"] = c.stability_limit_reason
        out["limit_of_all_mesh_motions"] = {
            "electric_potential": vo(mesh, "electric_potential"),
            "over_usable_limit": None if mesh is None or limit is None else float(mesh/limit),
            "note": ALL_MOTIONS_NOTE}
        out["surface_edge_count"] = c.surface_edge_count
        out["surface_edges_near_corners"] = c.surface_edges_near_corners
        out["ripples_note"] = (NO_RIPPLES_NOTE if c.surface_edges_near_corners == c.surface_edge_count else RIPPLES_NOTE).format(
            edges=c.surface_edges_near_corners, all=c.surface_edge_count)
        out["symmetry_note"] = c.symmetry_note
        out["unjudged_motion_electric_potential"] = vo(self.unjudged_volts, "electric_potential")
        out["gap_element_layers"] = self.gap_element_layers
        out["solid_element_layers"] = self.solid_element_layers
        out["surface_element_edge_over_gap"] = self.surface_edge_over_gap
        out["mesh_note"] = self.mesh_note()
        out["curve_end"] = {"travel": float(c.travel[-1]), "electric_potential": vo(float(c.electric_potential[-1]),
                                                                                    "electric_potential"),
                            "reason": self.curve_end_reason, "detail": self.stopped}
        return out

    def _state(self, row, depth) -> dict:
        vo = _value
        i, s = row["index"], self.states
        known = i is not None
        limit = self.usable_limit
        force = [None, None] if not known else (0.0 - np.asarray(s.reaction_force_per_depth[i])).tolist()
        out = {"electric_potential": vo(row["volts"], "electric_potential"), "status": row["status"],
               "voltage_over_usable_limit": None if limit is None else float(row["volts"]/limit),
               "maximum_displacement": vo(float(s.travel[i])*s.gap if known else None, "maximum_displacement"),
               "travel": float(s.travel[i]) if known else None,
               "travel_sensitivity": None if row["sensitivity"] is None else float(row["sensitivity"]),
               "electric_force_per_depth": {"x": vo(force[0], "force_per_depth"), "y": vo(force[1], "force_per_depth")},
               "charge_per_depth": vo(float(s.charge_per_depth[i]) if known else None, "charge_per_depth")}
        if depth is not None:
            out["electric_force"] = {c: vo(None if f is None else f*depth, "force") for c, f in zip(COMPONENTS, force)}
            out["charge"] = vo(float(s.charge_per_depth[i])*depth if known else None, "charge")
        if self.modes is not None:
            status, k = self.frequency_row(row)
            f = None if k is None else self.modes.frequency[k]
            out["frequency_status"] = status
            out["natural_frequencies"] = None if k is None else [vo(float(v), "frequency") for v in f]
            out["frequency_over_unbiased"] = None if k is None else float(f[0]/self.modes.unbiased_frequency[0])
            out["unresolved_fraction"] = None if k is None else [float(v) for v in self.modes.unresolved_fraction[k]]
        return out

    def vibration(self) -> dict:
        """The ``vibration`` block of the summary, only with ``mode_count``."""
        if self.modes is None:
            return {}
        return {"vibration": {"mode_count": len(self.modes.unbiased_frequency), "electrical_condition": "fixed_voltage",
                              "unbiased_natural_frequencies": [_value(float(f), "frequency")
                                                               for f in self.modes.unbiased_frequency],
                              "note": VIBRATION_NOTE}}

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo = _value
        doc = self.doc
        name, p, _path = common.entry(doc)
        depth = depth_03(doc)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               "stability": self.stability(),
               "voltages": [self._state(row, depth) for row in self.voltage_rows()],
               **self.vibration(),
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "gap": vo(self.curve.gap, "gap"),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], "role": "solid" if r in p["solid_regions"] else "gap",
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "solid_model": "plane strain, St. Venant-Kirchhoff (large displacements, linear material law)",
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(self.result_format),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    asked = common.shown(doc, f"{path}.{VOLTAGE}") if p.get(VOLTAGE) is not None else "none (the curve and the limit only)"
    held = ", ".join(f"{t} ({', '.join(v)})" for t, v in p[SUPPORTS].items())
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, an elastic electrode over a grounded one (planar, per depth), P2\n"
            f"  solid {', '.join(p['solid_regions'])}; ground {', '.join(p['ground'])}; supports {held}\n"
            f"  voltages: {asked}; the curve is followed to a travel of {float(p['maximum_travel']):g} of the gap\n"
            f"  element_size {common.shown(doc, 'mesh.element_size')}\n"
            "  output: the usable voltage limit and its reason; per voltage displacement (m), electric force (N/m) and "
            "charge (C/m)"
            + ("" if p.get("mode_count") is None else f", {p['mode_count']} natural frequencies (Hz) with the voltage held"))


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=80,
    validate=validate, run=run, summary=summary_text, result_types=(ElectrostaticActuation2DRunResult,),
    fresh_output=True, stage_refusal="{stage} is not an actuation stage; use run(document) for " + TYPE,
    slots=actuation_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
