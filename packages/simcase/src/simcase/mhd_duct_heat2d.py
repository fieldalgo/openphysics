# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.mhd_duct2d``: the temperature of a liquid metal that flows along a duct in a magnetic field.

The component is the section of the duct, as in ``flow.mhd_duct2d``, whose keys, materials and mesh this kind shares
(``simcase.mhd2d``). What the document gives besides the heating decides the state:

- ``developed``: far from the inlet (``galerkin.duct_heat.solve_duct_heat``);
- ``entry``: with ``inlet_temperature`` and ``positions``, from the inlet on (``solve_duct_heat_entry``). The kind adds
  the places that the steps of that solver need; ``positions`` only say where the result is wanted;
- ``buoyant``: with ``axial_gravitational_acceleration``, a vertical duct whose flow the heating changes
  (``galerkin.duct_buoyancy``). Heating at which the duct loses its one developed flow is refused.

See docs/packages/simcase/mhd_duct_heat2d.md.
"""
from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass, field

import numpy as np

from . import em_axisymmetric as common
from . import _contact_currents, mhd2d, results_common
from .registry import PhysicsKind, register

KIND_TYPE = "thermal.mhd_duct2d"
RESULT_FORMAT = f"{KIND_TYPE}-result-v1"
FIELD_LAYOUT = f"{KIND_TYPE}-p2-v1"
DEVELOPED, ENTRY, BUOYANT = "developed", "entry", "buoyant"
GRAVITY, EXPANSION = "axial_gravitational_acceleration", "isobaric_expansion_coefficient"
CONDUCTIVITY, CAPACITY = "thermal_conductivity", "volumetric_heat_capacity"
CRITICAL, NEAR_CRITICAL = "E-MHD-CRITICAL-HEATING", "W-MHD-NEAR-CRITICAL"
AXIAL, OWN_HEAT = "W-MHD-AXIAL-CONDUCTION", "W-MHD-OWN-HEAT"
NOT_DEVELOPED, ENTRY_MESH = "W-MHD-NOT-DEVELOPED", "W-MHD-ENTRY-MESH"
NON_BOUSSINESQ = "W-NON-BOUSSINESQ"
#: the kind's own places of a march: per factor of ten, from this share of D Pe on, and the longest interval in D Pe
PLACES_PER_DECADE, FIRST_PLACE, LONGEST_INTERVAL = 8, 1e-4, 0.02
#: beyond this many D Pe nothing of the inlet is left, and the intervals grow in the same geometric row again
FAR = 3.0
#: conduction along the duct changes the Nusselt number by about 0.25 D/(Pe z): 5 % at this many D/Pe from the inlet
CONDUCTION_DISTANCE = 5.0
#: a wall's Nusselt number that changes by more than this share per unit of ln z is not developed; compared with that
#: at the outlet's distance over UPSTREAM
NUSSELT_SLOPE, UPSTREAM = 0.05, 1.25
#: wall cells across the heated layer at the first asked position
LAYER_CELLS = 1.0
#: beta times the largest temperature difference to the bulk (the limit of ``thermal.buoyant2d``)
BOUSSINESQ = 0.1


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{"+KIND_TYPE+"}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, forms=("OBJECT",)):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": list(forms)}
    shared = [slot for slot in mhd2d._slots(KIND_TYPE) if slot["pattern"] != "materials.*"]
    return (*shared,
            obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
            obj("axially_uniform_heat", ("LIST",)), obj("axially_uniform_heat[]"),
            {"pattern": f"{p}.axially_uniform_heat[].boundaries", "kind": "structural", "forms": ["LIST"],
             "required": True},
            {"pattern": f"{p}.axially_uniform_heat[].boundaries[]", "kind": "string"},
            q("axially_uniform_heat[].heat_rate_per_depth", "heat_rate_per_depth", required=True),
            q("heat_source_density", "heat_source_density", ("QS", "AV", "OBJECT"), default=None,
              default_reason="absent: no heat source besides the flow's own (no value is assumed)"),
            q("heat_source_density.*", "heat_source_density"),
            obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
            {"pattern": f"{p}.flow_heat", "kind": "bool", "required": True},
            q("inlet_temperature", "inlet_temperature"), q("positions", "position", ("SL", "TA")),
            q(GRAVITY, GRAVITY),
            {"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {KIND_TYPE: ["dynamic_viscosity", "electrical_conductivity", "mass_density", CONDUCTIVITY,
                                   CAPACITY, EXPANSION]}})


# ----------------------------------------------------------------------------- validation

def thermal_state(p) -> str:
    """The state that a physics entry asks for."""
    if p.get(GRAVITY) is not None:
        return BUOYANT
    return ENTRY if p.get("inlet_temperature") is not None or p.get("positions") is not None else DEVELOPED


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


def _check_state(p, path):
    entry_keys = [k for k in ("inlet_temperature", "positions") if p.get(k) is not None]
    if p.get(GRAVITY) is not None:
        if entry_keys:
            at = f"{path}.{entry_keys[0]}"
            _refuse(f"{at}: the entry length with buoyancy is not solved: near the inlet the velocity changes along "
                    f"the duct. Remove {GRAVITY} (no buoyancy) or inlet_temperature and positions (developed)", at)
        if p["flow_heat"]:
            at = f"{path}.flow_heat"
            _refuse(f"{at}: buoyancy leaves out the flow's own Joule and viscous heat; write false. The result "
                    f"compares it with the heating, and {OWN_HEAT} names it above 5 %", at)
        if p.get("pressure_gradient") is not None:
            at = f"{path}.pressure_gradient"
            _refuse(f"{at}: with buoyancy give volumetric_flow_rate: a pressure gradient holds the weight of the "
                    "liquid too, whose size depends on the temperature that it is taken at", at)
        if float(p["volumetric_flow_rate"]) == 0:
            at = f"{path}.volumetric_flow_rate"
            _refuse(f"{at}: must not be 0: without a net flow no temperature is fully developed", at, "E-DOMAIN")
    elif len(entry_keys) == 1:
        missing = "positions" if entry_keys[0] == "inlet_temperature" else "inlet_temperature"
        _refuse(f"{path}.{missing}: inlet_temperature and positions go together: the temperature from the inlet on, at "
                "these distances", f"{path}.{missing}", "E-KEY-MISSING")
    if p.get("prescribed_temperature") and thermal_state(p) != ENTRY:
        at = f"{path}.prescribed_temperature"
        _refuse(f"{at}: a wall of given temperature takes inlet_temperature and positions: far downstream the liquid "
                "has its temperature, and nothing is left to solve", at)
    if thermal_state(p) == ENTRY:
        at, places = f"{path}.positions", [float(v) for v in p["positions"]]
        if not places or places[0] < 0 or places[-1] <= 0 or any(b <= a for a, b in zip(places, places[1:])):
            _refuse(f"{at}: distances from the inlet along the flow, increasing, none negative and the last above 0", at,
                    "E-DOMAIN")
        if not float(p["inlet_temperature"]) > 0:
            _refuse(f"{path}.inlet_temperature: must be above 0 K", f"{path}.inlet_temperature", "E-DOMAIN")


def _thermal_boundaries(p):
    """Every (key path, boundary, the group it shares its temperature with) of the thermal conditions."""
    for key in ("inward_heat_flux", "prescribed_temperature"):
        for name in p.get(key) or {}:
            yield f"{key}.{name}", name, key
    for i, group in enumerate(p.get("axially_uniform_heat") or []):
        for j, name in enumerate(group["boundaries"]):
            yield f"axially_uniform_heat[{i}].boundaries[{j}]", name, f"axially_uniform_heat[{i}]"


def _check_heat(p, path, h, allowed, axis, interior):
    owner, sides = {}, p.get("velocity_symmetry") or []
    for i, group in enumerate(p.get("axially_uniform_heat") or []):
        if not group["boundaries"]:
            at = f"{path}.axially_uniform_heat[{i}].boundaries"
            _refuse(f"{at}: an empty group; list the boundaries of one temperature", at)
    for key, name, group in _thermal_boundaries(p):
        at = f"{path}.{key}"
        common.check_boundary_name(name, at, allowed, axis, what=key.split(".")[0].split("[")[0], interior=interior)
        if name in sides:
            _refuse(f"{at}: {name!r} is a symmetry side (velocity_symmetry); no heat crosses it", at)
        if name in owner:
            _refuse(f"{at}: {name!r} is also in {owner[name]}; give each boundary one thermal condition", at)
        owner[name] = group
    for name, value in (p.get("prescribed_temperature") or {}).items():
        if not float(value) > 0:
            at = f"{path}.prescribed_temperature.{name}"
            _refuse(f"{at}: must be above 0 K", at, "E-DOMAIN")
    from .thermal_regions import region_source_03
    region_source_03(p, {r["name"] for r in h.regions()}, path)
    if not owner and p.get("heat_source_density") is None and not p["flow_heat"]:
        _refuse(f"{path}.inward_heat_flux: nothing heats or cools the liquid; give inward_heat_flux, "
                "axially_uniform_heat, prescribed_temperature (with an inlet) or heat_source_density, or set flow_heat "
                "to true", f"{path}.inward_heat_flux", "E-KEY-MISSING")


def _check_thermal_materials(doc, h, p):
    materials, solid = doc.si["materials"], p.get("solid_regions") or []
    regions = mhd2d._region_materials(h)
    buoyant, seen = thermal_state(p) == BUOYANT, {}
    for region, mname in regions.items():
        m, where = materials[mname], f"materials.{mname}"
        wet = region not in solid
        needed = [CONDUCTIVITY, *((CAPACITY,) if wet else ()),
                  *(("mass_density", EXPANSION) if wet and buoyant else ())]
        for key in needed:
            if key not in m:
                _refuse(f"{where}.{key}: required by {KIND_TYPE} for the {'liquid' if wet else 'solid'} region "
                        f"{region!r}"+(f" with {GRAVITY}" if key in ("mass_density", EXPANSION) else ""),
                        f"{where}.{key}", "E-PROPERTY-MISSING")
            if isinstance(m[key], dict):
                _refuse(f"{where}.{key}: {KIND_TYPE} takes a constant", f"{where}.{key}")
            if not (float(m[key]) > 0 or (key == EXPANSION and float(m[key]) == 0)):
                _refuse(f"{where}.{key}: must {'not be negative' if key == EXPANSION else 'be > 0'}", f"{where}.{key}",
                        "E-DOMAIN")
        if not wet and CAPACITY in m:
            _refuse(f"{where}.{CAPACITY}: region {region!r} is in solid_regions, and a wall at rest carries no heat "
                    "along the duct: the value would change nothing", f"{where}.{CAPACITY}")
        if EXPANSION in m and not (wet and buoyant):
            why = (f"buoyancy is left out without {GRAVITY}" if not buoyant else f"region {region!r} does not flow")
            _refuse(f"{where}.{EXPANSION}: {why}; the value would change nothing", f"{where}.{EXPANSION}")
        if wet and buoyant:
            for key in ("mass_density", EXPANSION, CAPACITY):
                first = seen.setdefault(key, (float(m[key]), mname))
                if abs(first[0]-float(m[key])) > 1e-12*abs(first[0]):
                    _refuse(f"{where}.{key}: with {GRAVITY} every liquid has one value, and materials.{first[1]} has "
                            "another", f"{where}.{key}")


def validate(doc) -> None:
    if doc.si is None:
        _refuse('MHD flow reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"{KIND_TYPE} takes a version 1 geometry block with one 2d component", "geometry")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {KIND_TYPE} is steady; it takes {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {KIND_TYPE} is headless; set results.plots to false", "results.plots")
    h = mhd2d._hand_off(doc, KIND_TYPE)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    mhd2d._check_duct(p, path, allowed, axis, interior)
    mhd2d._check_electric(p, path, allowed, axis, interior)
    _check_state(p, path)
    _check_heat(p, path, h, allowed, axis, interior)
    mhd2d._check_materials(doc, h, KIND_TYPE, p, path)
    _check_thermal_materials(doc, h, p)


# ----------------------------------------------------------------------------- solving

def _check_mesh(doc, mesh):
    """What needs the mesh: edges on every named boundary, and one thermal condition on each edge."""
    mhd2d._check_mesh(doc, mesh)
    _name, p, path = common.entry(doc)
    owner = {}
    for key, name, group in _thermal_boundaries(p):
        at = f"{path}.{key}"
        if name not in mesh.boundary_edges:
            _refuse(f"{at}: no mesh edge lies on {name!r}", at, "E-SELECTION-UNKNOWN")
        group = group if group.startswith("axially") else name
        for edge in np.sort(np.asarray(mesh.boundary_edges[name]).reshape(-1, 2), axis=1).tolist():
            other = owner.setdefault(tuple(edge), (group, name))
            if other[0] != group:
                _refuse(f"{at}: {name!r} and {other[1]!r} share an edge; each part of the boundary takes one thermal "
                        "condition", at)


def heat_arguments(doc, region_materials) -> dict:
    """The keyword arguments of the thermal solvers in SI, without those of one state only."""
    _name, p, _path = common.entry(doc)
    materials, solid = doc.si["materials"], p.get("solid_regions") or []
    out = {CONDUCTIVITY: {r: float(materials[m][CONDUCTIVITY]) for r, m in region_materials.items()},
           CAPACITY: {r: float(materials[m][CAPACITY]) for r, m in region_materials.items() if r not in solid}}
    if p.get("inward_heat_flux"):
        out["inward_heat_flux"] = {tag: float(v) for tag, v in p["inward_heat_flux"].items()}
    if p.get("axially_uniform_heat"):
        out["axially_uniform_heat"] = {tuple(g["boundaries"]): float(g["heat_rate_per_depth"])
                                       for g in p["axially_uniform_heat"]}
    source = p.get("heat_source_density")
    if source is not None:
        out["heat_source_density"] = ({r: float(source.get(r, 0.0)) for r in region_materials}
                                      if isinstance(source, dict) else float(source))
    return out


def marching_places(asked, scale) -> np.ndarray:
    """The asked places and those that the march needs, increasing; ``scale`` is D Pe in m.

    A geometric row from ``FIRST_PLACE`` D Pe, or a tenth of the first asked place behind the inlet if that is smaller,
    no interval above ``LONGEST_INTERVAL`` D Pe up to ``FAR`` D Pe, and the place that the outlet is compared with.
    """
    asked = np.asarray(asked, dtype=float)
    behind, last = asked[asked > 0], asked[-1]
    ratio, z = 10**(1/PLACES_PER_DECADE), min(FIRST_PLACE*scale, behind[0]/10)
    row = []
    while z < last:
        row.append(z)
        z = z*ratio if z > FAR*scale else min(z*ratio, z+LONGEST_INTERVAL*scale)
    places = np.union1d(asked, [last/UPSTREAM])
    near = np.abs(np.subtract.outer(np.array(row), places)).min(axis=1) <= 1e-9*last
    return np.union1d(places, np.array(row)[~near])


def _heated_tags(p) -> list:
    """The boundaries with a thermal condition that moves heat."""
    return [*(t for t, v in (p.get("inward_heat_flux") or {}).items() if float(v) != 0),
            *(t for g in p.get("axially_uniform_heat") or [] if float(g["heat_rate_per_depth"]) != 0
              for t in g["boundaries"]),
            *(p.get("prescribed_temperature") or {})]


def heated_layer_cells(flow, tags, conductivity, capacity, z) -> tuple:
    """``(cells, thickness in m)`` of the heated layer at the distance ``z`` from the inlet, medians over the wall.

    The layer d fulfils d^2 = k z/(rho_c u(d)), u the velocity at the distance d from the wall. The cells are the heights
    of the triangles at the wall. Behind a solid wall it is the liquid's side of the interface.
    """
    from scipy.interpolate import LinearNDInterpolator
    mesh = flow.mesh
    nodes, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    names, regions = list(mesh.region_names), np.asarray(mesh.regions)
    wet = np.isin(regions, [i for i, name in enumerate(names) if name in capacity])
    sides = np.sort(np.concatenate([triangles[wet][:, pair] for pair in ((0, 1), (1, 2), (2, 0))]), axis=1)
    apex = np.concatenate([triangles[wet][:, k] for k in (2, 0, 1)])
    of = np.tile(np.flatnonzero(wet), 3)
    rows = {tuple(e): i for i, e in enumerate(sides.tolist())}
    wanted = [rows.get(tuple(e)) for tag in tags
              for e in np.sort(np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2), axis=1).tolist()]
    if None in wanted:                                                     # a solid wall lies between
        dry = np.sort(np.concatenate([triangles[~wet][:, pair] for pair in ((0, 1), (1, 2), (2, 0))]), axis=1)
        wanted += [rows.get(tuple(e)) for e in dry.tolist()]
    at = np.unique([i for i in wanted if i is not None]).astype(int)
    a, b, c = nodes[sides[at, 0]], nodes[sides[at, 1]], nodes[apex[at]]
    along = b-a
    length = np.linalg.norm(along, axis=1)
    normal = np.column_stack([-along[:, 1], along[:, 0]])/length[:, None]
    height = np.sum((c-a)*normal, axis=1)
    normal, height = normal*np.sign(height)[:, None], abs(height)
    points = np.concatenate([nodes, nodes[np.asarray(flow.edges)].mean(axis=1)])
    speed = LinearNDInterpolator(points, abs(np.asarray(flow.axial_velocity)), fill_value=0.0)
    spread = np.geomspace(1e-2*height.min(), np.ptp(nodes, axis=0).max(), 80)
    middle = (a+b)/2
    u = speed((middle[:, None]+spread[None, :, None]*normal[:, None]).reshape(-1, 2)).reshape(len(at), -1)
    k = np.array([conductivity[names[regions[of[i]]]] for i in at])
    rho_c = np.array([capacity[names[regions[of[i]]]] for i in at])
    reached = u*spread**2 >= (k*z/rho_c)[:, None]
    thick = np.where(reached.any(axis=1), spread[reached.argmax(axis=1)], spread[-1])
    order = np.argsort(thick/height)
    half = np.searchsorted(np.cumsum(length[order]), length.sum()/2)
    return float((thick/height)[order[half]]), float(np.median(thick))


def _good_from(flow, tags, conductivity, capacity, z, far) -> float | None:
    """The distance from the inlet from which the heated layer holds ``LAYER_CELLS`` wall cells; None beyond ``far``."""
    def cells(place):
        return heated_layer_cells(flow, tags, conductivity, capacity, place)[0]
    if cells(far) < LAYER_CELLS:
        return None
    low, high = z, far
    for _ in range(20):
        middle = math.sqrt(low*high)
        low, high = (low, middle) if cells(middle) >= LAYER_CELLS else (middle, high)
    return high


def _solve_state(doc, mesh, region_materials):
    """``(state, flow, thermal result, buoyant result or None, arguments of the flow, places asked)``."""
    from galerkin import duct_buoyancy, duct_heat, mhd_duct
    _name, p, _path = common.entry(doc)
    state = thermal_state(p)
    flow_arguments, _taken = mhd2d.solver_arguments(doc, mesh, region_materials)
    heat = heat_arguments(doc, region_materials)
    if state == BUOYANT:
        liquid = next(iter(heat[CAPACITY]))
        expansion = float(doc.si["materials"][region_materials[liquid]][EXPANSION])
        solved = duct_buoyancy.solve_buoyant_mhd_duct(
            mesh, **flow_arguments, **heat, **{EXPANSION: expansion, GRAVITY: float(p[GRAVITY])})
        return state, solved.flow, solved.heat, solved, flow_arguments, None
    flow = mhd_duct.solve_mhd_duct(mesh, **flow_arguments)
    own = dict(joule_heating=bool(p["flow_heat"]), viscous_heating=bool(p["flow_heat"]))
    if state == DEVELOPED:
        return state, flow, duct_heat.solve_duct_heat(flow, **heat, **own), None, flow_arguments, None
    if p.get("prescribed_temperature"):
        heat["prescribed_temperature"] = {tag: float(v) for tag, v in p["prescribed_temperature"].items()}
    asked = np.array([float(v) for v in p["positions"]])
    marched = duct_heat.solve_duct_heat_entry(
        flow, positions=marching_places(asked, _length_scale(flow, heat)),
        inlet_temperature=float(p["inlet_temperature"]), **heat, **own)
    return state, flow, marched, None, flow_arguments, asked


def _length_scale(flow, heat) -> float:
    """D Pe = rho_c U D^2/k in m, with the area means of the liquid."""
    names, area = list(flow.mesh.region_names), flow.mesh.areas()
    size = np.bincount(np.asarray(flow.mesh.regions), area, len(names))
    wet = list(heat[CAPACITY])
    total = sum(size[names.index(r)] for r in wet)
    k, rho_c = (sum(heat[key][r]*size[names.index(r)] for r in wet)/total for key in (CONDUCTIVITY, CAPACITY))
    return max(abs(flow.mean_axial_velocity)*rho_c*flow.hydraulic_diameter**2/k, 1e-300)


def _refuse_critical(path, share):
    """``share`` is the heating over the critical one of the whole duct, for a half or a quarter too."""
    unit = 10.0**(math.floor(math.log10(1/share))-3)
    admissible = f"{math.floor(1/share/unit*(1+1e-12))*unit:.4g}"                       # four digits, rounded down
    _refuse(f"{path}.{GRAVITY}: the heating holds the flow back too much: it is {share:.6g} times that at which the "
            "whole duct loses its one developed flow, and warm liquid turns over from side to side. Give less than "
            f"{admissible} times the heating, or a larger flow rate", f"{path}.{GRAVITY}", CRITICAL)


def solve(doc, mesh, region_materials):
    """``_solve_state`` with every warning and refusal of the solvers as a diagnostic or refusal of the document."""
    from galerkin import duct_buoyancy, duct_heat, mhd_duct
    _name, p, path = common.entry(doc)
    out = refused = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            out = _solve_state(doc, mesh, region_materials)
        except ValueError as exc:
            refused = exc
    own = {duct_buoyancy.NearCriticalHeatingWarning: (NEAR_CRITICAL, f"{path}.{GRAVITY}"),
           duct_buoyancy.OwnHeatWarning: (OWN_HEAT, f"{path}.flow_heat"),
           duct_buoyancy.SymmetricOnlyWarning: None, duct_heat.AxialConductionWarning: None}     # said below
    rest = []
    for w in caught:
        if type(w.message) not in own:
            rest.append(w)
        elif own[type(w.message)]:
            mhd2d._note(doc, *own[type(w.message)], str(w.message))
    mhd2d._diagnose(doc, path, rest, mhd_duct, ". The velocity there is off, and with it the wall temperature and the "
                    "Nusselt number, by more than 1 % at a high Hartmann number")
    if isinstance(refused, duct_buoyancy.CriticalHeatingError):
        _refuse_critical(path, refused.share)
    if refused is not None:
        common.solver_refusal(refused, path)
    state, flow, heat, buoyant, flow_arguments, asked = out
    if state == BUOYANT and buoyant.whole_critical_heating_share >= 1:
        _refuse_critical(path, buoyant.whole_critical_heating_share)
    mhd2d._caution(doc, path, flow, mesh, flow_arguments)
    _contact_currents.flag_duct(doc, mesh, flow_arguments, flow)
    if state == ENTRY:
        _caution_entry(doc, path, p, flow, heat, heat_arguments(doc, region_materials), asked)
    if state == BUOYANT:
        _caution_density(doc, region_materials, heat)
    return out


def _caution_density(doc, region_materials, heat):
    solid = common.entry(doc)[1].get("solid_regions") or []
    mesh, liquid = heat.mesh, [r for r in region_materials if r not in solid]
    wet = np.isin(np.asarray(mesh.regions), [list(mesh.region_names).index(r) for r in liquid])
    largest = float(abs(heat.temperature_rise[np.unique(np.asarray(mesh.triangles)[wet])]).max())
    mname = region_materials[liquid[0]]
    change = float(doc.si["materials"][mname][EXPANSION])*largest
    if change > BOUSSINESQ:
        mhd2d._note(doc, NON_BOUSSINESQ, f"materials.{mname}.{EXPANSION}",
                    f"the density changes by {100*change:.3g} % (the liquid is up to {largest:.4g} K from the bulk "
                    f"temperature): above {100*BOUSSINESQ:g} % the model, whose density changes in the weight only, is "
                    "not enough")


def _caution_entry(doc, path, p, flow, heat, arguments, asked):
    at, behind = f"{path}.positions", asked[asked > 0]
    pe, diameter = heat.peclet_number, flow.hydraulic_diameter
    near = CONDUCTION_DISTANCE*diameter/pe
    if pe < 50:
        mhd2d._note(doc, AXIAL, at, f"the Peclet number is {pe:.4g}, below 50: heat conducted along the duct is left "
                    "out and is not small within some hydraulic diameters of the inlet")
    elif behind[0] < near:
        mhd2d._note(doc, AXIAL, at, f"heat conducted along the duct is left out, which changes the Nusselt number by "
                    f"more than about 5 % closer to the inlet than {near:.4g} m ({CONDUCTION_DISTANCE:g} D/Pe); the "
                    f"first position is at {behind[0]:.4g} m")
    tags = _heated_tags(p)
    if tags:
        k, rho_c = arguments[CONDUCTIVITY], arguments[CAPACITY]
        (cells, thick), tag = min((heated_layer_cells(flow, [tag], k, rho_c, behind[0]), tag) for tag in tags)
        if cells < LAYER_CELLS:                                          # the wall with the fewest
            good = _good_from(flow, [tag], k, rho_c, behind[0], max(asked[-1], _length_scale(flow, arguments)))
            mhd2d._note(doc, ENTRY_MESH, at, f"at {behind[0]:.4g} m the heated layer at the wall {tag!r} is about "
                        f"{thick:.3g} m thick, {cells:.2g} of the mesh's wall cells: the wall temperature and the "
                        "Nusselt number there are not resolved. "+("" if good is None else f"This mesh is good from about {good:.4g} "
                                                    "m on; ")+"for less, give that wall a mesh.controls entry "
                        f"with a smaller near, at most {thick/LAYER_CELLS:.2g} m")
    _caution_outlet(doc, at, p, flow, heat, tags)


def _caution_outlet(doc, at, p, flow, heat, tags):
    """``W-MHD-NOT-DEVELOPED``: the outlet still depends on its distance from the inlet."""
    held, last = p.get("prescribed_temperature") or {}, float(heat.positions[-1])
    more = "; give a later last position if the developed state is wanted, or remove inlet_temperature and positions"
    if not held:
        if heat.developed_length is None:
            mhd2d._note(doc, NOT_DEVELOPED, at, f"the temperature is not yet developed at the last position, {last:.4g} "
                        "m: a heated wall is still more than 5 % from its final temperature above the bulk"+more)
        return
    levels = {float(v) for v in held.values()}
    if len(levels) == 1 and not (p.get("inward_heat_flux") or p.get("axially_uniform_heat")
                                 or p.get("heat_source_density") is not None or p["flow_heat"]):
        level, start = levels.pop(), float(p["inlet_temperature"])
        if abs(heat.temperature[-1]-level).max() <= 1e-6*abs(start-level):
            return                                                     # the liquid has the temperature of the walls
    before = int(np.argmin(abs(heat.positions-last/UPSTREAM)))
    for tag in tags:
        end, up = (float(heat.wall_nusselt_number[tag][i]) for i in (-1, before))
        slope = abs(end-up)/math.log(last/float(heat.positions[before]))
        if not (math.isfinite(end) and math.isfinite(up)) or end*up <= 0:
            how = "has no Nusselt number or one that changes its sign there"
        elif slope > NUSSELT_SLOPE*abs(end):
            how = f"has a Nusselt number that still changes: {up:.5g} at {last/UPSTREAM:.4g} m and {end:.5g} at the end"
        else:
            continue
        mhd2d._note(doc, NOT_DEVELOPED, at, f"the temperature is not yet developed at the last position, {last:.4g} m: "
                    f"the wall {tag!r} {how}"+more)


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _check_mesh(doc, mesh)
    start = time.perf_counter()
    state, flow, heat, buoyant, flow_arguments, asked = solve(doc, mesh, region_materials)
    result = MhdDuctHeatResult(doc, mesh, region_materials, flow_arguments, {}, flow,
                               {"mesh": mesh_seconds, "solve": time.perf_counter()-start}, [], 0,
                               state, heat, buoyant, asked)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

def _or_null(values) -> list:
    return [None if not math.isfinite(v) else float(v) for v in values]


@dataclass
class MhdDuctHeatResult(mhd2d.MhdRunResult):
    """The flow (``solved``, as of ``flow.mhd_duct2d``) and ``heat``, the engine's thermal result, in SI.

    ``buoyant`` is the engine's result of the buoyant state. ``asked`` are the positions of the document; ``heat`` of
    the entry holds the kind's own places as well, and everything that is written holds the asked ones only."""
    state: str = DEVELOPED
    heat: object = None
    buoyant: object = None
    asked: np.ndarray | None = field(default=None)

    @property
    def result_format(self) -> str:
        return RESULT_FORMAT

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUT

    def rows(self) -> np.ndarray:
        """Of the entry: the rows of ``heat`` at the asked positions."""
        return np.searchsorted(self.heat.positions, self.asked)

    def arrays(self) -> dict:
        out = super().arrays()
        if self.state == ENTRY:
            out.update(position=np.asarray(self.asked), temperature=np.asarray(self.heat.temperature)[self.rows()])
        else:
            out.update(temperature_rise=np.asarray(self.heat.temperature_rise))
        return out

    def field_specs(self) -> dict:
        p2 = "p2_nodes_then_edge_midpoints"
        own = {"position": {"quantity": "position", "location": "positions"},
               "temperature": {"quantity": "temperature", "location": f"positions_by_{p2}"},
               "temperature_rise": {"quantity": "temperature_rise", "location": p2}}
        arrays = self.arrays()
        flow = {name: spec for name, spec in self._flow_specs().items() if name in arrays}
        return {**flow, **{n: {**s, "shape": list(arrays[n].shape)} for n, s in own.items() if n in arrays}}

    def result_lines(self) -> list:
        heat = self.heat
        lines = [f"thermal state: {self.state}", *super().result_lines()]
        codes = [i for i, line in enumerate(lines) if line.startswith("W-")]
        own = []
        if self.state == ENTRY:
            rows, length = self.rows(), heat.developed_length
            own.append(f"Peclet number {heat.peclet_number:.6g}; "+(
                "developed length not reached or not defined" if length is None else
                f"developed from {length:.6g} m on"))
            for i, z in zip(rows, self.asked):
                number = heat.nusselt_number[i]
                own.append(f"at {z:.6g} m: bulk {heat.bulk_temperature[i]:.8g} K, hottest wall point "
                           f"{heat.maximum_wall_temperature[i]:.8g} K"+(
                               f", Nusselt number {number:.6g}" if math.isfinite(number) else ""))
        else:
            own.append(f"bulk temperature rises by {heat.axial_temperature_gradient:.8g} K/m; hottest wall point "
                       f"{heat.maximum_wall_temperature_rise:.8g} K above the bulk"+(
                           "" if heat.nusselt_number is None else f"; Nusselt number {heat.nusselt_number:.6g}"))
            own.append("wall above the bulk: "+", ".join(
                f"{tag} {v:.6g} K" for tag, v in heat.wall_temperature_rise.items()))
        if self.buoyant is not None:
            own.append(f"heating over the critical heating {self.buoyant.whole_critical_heating_share:.6g} (whole "
                       f"duct), own heat over the heating {self.buoyant.own_heat_share:.3g}")
        own.append(f"relative gap of the heat balance {heat.relative_energy_balance:.2g}")
        own += [f"{d.code} {d.path}: {d.message}" for d in self.doc.diagnostics if d.code == NON_BOUSSINESQ]
        first = codes[0] if codes else len(lines)
        return lines[:first]+own+lines[first:]

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        heat, out = self.heat, super().summary()
        out["thermal_state"] = self.state
        out["flow_heat"] = bool(common.entry(self.doc)[1]["flow_heat"])
        if self.state == ENTRY:
            rows, length = self.rows(), heat.developed_length
            out.update(
                position=ta(self.asked, "position"), marching_places=len(heat.positions),
                bulk_temperature=ta(heat.bulk_temperature[rows], "bulk_temperature"),
                wall_temperature={t: ta(v[rows], "wall_temperature") for t, v in heat.wall_temperature.items()},
                maximum_wall_temperature=ta(heat.maximum_wall_temperature[rows], "maximum_wall_temperature"),
                maximum_temperature=ta(heat.maximum_temperature[rows], "maximum_temperature"),
                nusselt_number=_or_null(heat.nusselt_number[rows]),
                wall_nusselt_number={t: _or_null(v[rows]) for t, v in heat.wall_nusselt_number.items()},
                peclet_number=float(heat.peclet_number),
                developed_length=None if length is None else vo(float(length), "developed_length"))
        else:
            out.update(
                axial_temperature_gradient=vo(float(heat.axial_temperature_gradient), "axial_temperature_gradient"),
                wall_temperature_rise={t: vo(float(v), "wall_temperature_rise")
                                       for t, v in heat.wall_temperature_rise.items()},
                maximum_wall_temperature_rise=vo(float(heat.maximum_wall_temperature_rise),
                                                 "maximum_wall_temperature_rise"),
                maximum_temperature_rise=vo(float(heat.maximum_temperature_rise), "maximum_temperature_rise"),
                nusselt_number=None if heat.nusselt_number is None else float(heat.nusselt_number),
                wall_nusselt_number={t: None if v is None else float(v) for t, v in heat.wall_nusselt_number.items()},
                heat_rate_per_depth={t: vo(float(v), "heat_rate_per_depth")
                                     for t, v in heat.heat_rate_per_depth.items()})
        if self.buoyant is not None:
            out.update({key: float(getattr(self.buoyant, key)) for key in (
                "critical_heating_share", "whole_critical_heating_share", "own_heat_share", "relative_force_balance")})
        out["relative_energy_balance"] = float(heat.relative_energy_balance)
        results_common.dumps_summary(out)
        return out


def summary_text(doc) -> str:
    shown = common.shown
    lines = mhd2d.summary_text(doc).split("\n")
    _name, p, path = common.entry(doc)
    state = thermal_state(p)
    what = {DEVELOPED: "developed temperature, far from the inlet, not changed by buoyancy",
            ENTRY: "temperature from the inlet on, buoyancy and conduction along the duct left out",
            BUOYANT: "developed velocity and temperature of a vertical duct, with buoyancy"}[state]
    own = [f"  thermal state {state}: {what}",
           f"  the flow's own Joule and viscous heat {'counts' if p['flow_heat'] else 'is left out'}"]
    if state == BUOYANT:
        own.append(f"  {GRAVITY} {shown(doc, f'{path}.{GRAVITY}')} along +z = x cross y")
    if state == ENTRY:
        own.append(f"  inlet_temperature {shown(doc, f'{path}.inlet_temperature')}; results at {len(p['positions'])} "
                   "positions, with further places for the march")
    for key in ("inward_heat_flux", "prescribed_temperature"):
        if p.get(key):
            own.append(f"  {key}: "+", ".join(f"{t} {shown(doc, f'{path}.{key}.{t}')}" for t in p[key]))
    for i, group in enumerate(p.get("axially_uniform_heat") or []):
        own.append(f"  one temperature on {'+'.join(group['boundaries'])}: "
                   f"{shown(doc, f'{path}.axially_uniform_heat[{i}].heat_rate_per_depth')}")
    source = p.get("heat_source_density")
    if source is not None:
        own.append("  heat_source_density: "+(", ".join(
            f"{r} {shown(doc, f'{path}.heat_source_density.{r}')}" for r in source) if isinstance(source, dict) else
            shown(doc, f"{path}.heat_source_density")))
    own.append("  every other boundary is insulated")
    return "\n".join([*lines[:-1], *own, lines[-1]])


KIND = register(PhysicsKind(
    name="mhd_duct_heat2d", types=frozenset({KIND_TYPE}), precedence=117, validate=validate, run=run,
    summary=summary_text, result_types=(MhdDuctHeatResult,), fresh_output=True, slots=_slots(),
    stage_refusal=f"{{stage}} is an EM 2D stage; use run(document) for {KIND_TYPE}", forms_03=frozenset({"v1"}),
    refuse_03=mhd2d._refuse_03(KIND_TYPE)))
