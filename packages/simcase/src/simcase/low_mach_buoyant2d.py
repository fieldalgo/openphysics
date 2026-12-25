# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.low_mach_buoyant2d``: steady laminar natural convection of an ideal gas whose density changes with temperature
by more than the Boussinesq model allows, in enclosed regions, with heat conduction in solid regions.

The document form of ``galerkin.low_mach_buoyant_flow.solve_low_mach_buoyant_flow``: rho = P / (R T) with one thermodynamic
pressure P per enclosed part, fixed by the part's mass. The geometry, the mesh, the walls, the heat keys and the solids are
those of ``thermal.buoyant2d``.

A material that gives ``dynamic_viscosity`` is the gas; it needs ``specific_gas_constant``, ``specific_heat_capacity`` and either
``prandtl_number`` (k = mu c_p / Pr) or a constant ``thermal_conductivity``. ``dynamic_viscosity`` is a constant, a physmat
temperature table or ``{"model": "sutherland", ...}``; a table or a law is evaluated at the solved temperature. The density and
the expansion coefficient follow from the ideal gas and are refused.

The entry gives the state at which the gas was sealed, ``fill_absolute_pressure`` and ``fill_temperature``, or
``thermodynamic_pressure`` with ``reference_temperature`` for a vented enclosure. See docs/packages/simcase/low_mach_buoyant_flow.md.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import buoyant2d as steady
from . import conjugate_heat2d as heat2d
from . import em_axisymmetric as common
from . import flow2d
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.low_mach_buoyant2d"
RESULT_FORMAT = "thermal.low_mach_buoyant2d-result-v1"
FIELD_LAYOUT = "low-mach-buoyant2d-p2-temperature-taylor-hood-flow-v1"
#: the largest ratio of heat capacities of an ideal gas (a monatomic one), and the tolerance for rounded data
MONATOMIC_RATIO, RATIO_TOLERANCE = 5.0 / 3.0, 0.01
STEFAN_BOLTZMANN = 5.670374419e-8
FILL_KEYS = ("fill_absolute_pressure", "fill_temperature")
VENTED_KEYS = ("thermodynamic_pressure", "reference_temperature")
#: what the ideal gas fixes, with the reason a document may not give it
GAS_FIXED = {
    "mass_density": "the density is that of the ideal gas, P / (R T): give specific_gas_constant, and the pressure in the physics "
                    "entry",
    "volumetric_heat_capacity": "the density is not constant, so there is no one rho c_p: give specific_heat_capacity",
    steady.BETA_KEY: "an ideal gas expands with 1/T, which the kind uses at every point",
}
LIMITS = ("an ideal gas in enclosed regions, laminar, steady, planar 2d (thermal.low_mach_buoyant2d solves the flow, the "
          "temperature and the pressure together)")
REFUSED = {**{k: v for k, v in steady.REFUSED.items() if k != "model"},
           "model": "the flow is always the low-Mach ideal gas; there is no flow model to choose"}
TRACTION_REFUSED = ("flow.traction: every part of the gas must be enclosed here (walls, or lids that move along themselves); the "
                    f"pressure of an open part would not follow from its mass; {LIMITS}")

#: the engine's warnings, by their first words, and the codes and places they get
WARNING_CODES = (("low-Mach assumption", "W-LOW-MACH-SPEED", "gravitational_acceleration"),
                 ("hydrostatic compressibility", "W-LOW-MACH-HYDROSTATIC", "gravitational_acceleration"),
                 ("beyond the validated range", "W-LOW-MACH-RANGE", "prescribed_temperature"),
                 ("gas density", "W-LOW-MACH-GAS-DENSITY", None),
                 ("heat balance", "W-LOW-MACH-HEAT-BALANCE", "mesh.element_size"),
                 ("turbulence likely", "W-TURBULENCE-LIKELY", "gravitational_acceleration"),
                 ("at rest above onset", "W-REST-ABOVE-ONSET", "flow"),
                 ("temperature outside its data", "W-TEMPERATURE-OUTSIDE-DATA", "mesh.element_size"),
                 ("rounding limits the resolution", "W-ROUNDING-RESOLUTION", "prescribed_temperature"))


def low_mach_slots():
    """The physics slots of the entry: those of ``thermal.buoyant2d`` with the state of the gas instead of the Boussinesq
    reference state, and no open boundary."""
    p = "physics.*{" + TYPE + "}"
    out = []
    for slot in steady.buoyant_slots(TYPE, REFUSED, LIMITS):
        if slot["pattern"] == f"{p}.reference_temperature":
            slot = {**slot, "required": False, "default": None,
                    "default_reason": "absent: a sealed enclosure needs none (it shifts nothing but the hydrodynamic pressure)"}
        elif slot["pattern"] == f"{p}.flow.traction":
            slot = {"pattern": slot["pattern"], "kind": "refused", "code": "E-CONTRACT", "message": TRACTION_REFUSED}
        elif slot["pattern"].startswith(f"{p}.flow.traction."):
            continue
        elif slot["pattern"] == "materials.*" and slot.get("kind") == "override":
            slot = {**slot, "reads": {TYPE: ["thermal_conductivity", "dynamic_viscosity", "specific_heat_capacity",
                                             "specific_gas_constant", "prandtl_number", *GAS_FIXED]}}
        out.append(slot)
    for key, quantity, why in (("fill_absolute_pressure", "fill_absolute_pressure", "a vented enclosure gives thermodynamic_pressure"),
                               ("fill_temperature", "fill_temperature", "a vented enclosure gives thermodynamic_pressure"),
                               ("thermodynamic_pressure", "thermodynamic_pressure", "a sealed enclosure gives its fill state")):
        out.append({"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"], "default": None,
                    "default_reason": f"absent: {why}"})
    return tuple(out)


# ----------------------------------------------------------------------------- reading

def viscosity_law(record, where):
    """The engine's form of a gas's ``dynamic_viscosity``: a number, a Sutherland law or a table's law."""
    if isinstance(record, (int, float)):
        return float(record)
    from galerkin.property_laws import SutherlandLaw, TemperatureLaw
    if record.get("model") == "sutherland":
        low, high = (float(t) for t in record["temperature_range"])
        if not low < high:
            common.refuse(f"{where}.temperature_range: the lowest temperature first, then the highest", f"{where}.temperature_range",
                          "E-DOMAIN")
        return SutherlandLaw(reference_value=float(record["reference_value"]),
                             reference_temperature=float(record["reference_temperature"]),
                             sutherland_temperature=float(record["sutherland_temperature"]), temperature_range=(low, high))
    return TemperatureLaw.from_table(SimpleNamespace(
        temperature=np.asarray(record["temperature"], dtype=float), values=np.asarray(record["values"], dtype=float),
        range_k=(float(record["temperature"][0]), float(record["temperature"][-1])), interpolation="linear", unit="Pa s",
        key="dynamic_viscosity"))


def _value_at(law, temperature):
    return law if isinstance(law, float) else float(law.values(temperature=np.array([temperature]))[0])


def _constant(doc, material, key):
    if not isinstance(doc.si["materials"][material][key], (int, float)):
        at = f"materials.{material}.{key}"
        common.refuse(f"{at}: {TYPE} takes one constant value here; only dynamic_viscosity follows the temperature (and with "
                      "prandtl_number the gas's conductivity with it)", at, "E-CONTRACT")


def _check_gas(doc, p, used, fluids, type_name):
    """The materials: the gas's constants and laws, a solid's conductivity."""
    path = common.entry(doc)[2]
    table = doc.si["materials"]
    for m in used:
        rec, where = table.get(m) or {}, f"materials.{m}"
        if m not in fluids:
            for key in ("specific_gas_constant", "prandtl_number"):
                if key in rec:                                     # a gas whose viscosity was left out would be a solid
                    common.refuse(f"{where}.dynamic_viscosity: {m!r} gives {key} but no dynamic_viscosity; without it {m!r} is a solid "
                                  "here (conduction only, no flow)", f"{where}.dynamic_viscosity", "E-PROPERTY-MISSING")
            if "thermal_conductivity" not in rec:
                from .materials import library_property_note
                note = f" ({library_property_note(m[len('physmat:'):], 'thermal_conductivity')})" if m.startswith("physmat:") else ""
                common.refuse(f"{where}.thermal_conductivity: {type_name} needs one constant value for a solid{note}",
                              f"{where}.thermal_conductivity", "E-PROPERTY-MISSING")
            _constant(doc, m, "thermal_conductivity")
            continue
        for key, why in GAS_FIXED.items():
            if key in rec:
                common.refuse(f"{where}.{key}: {why}", f"{where}.{key}", "E-CONTRACT")
        for key in ("specific_gas_constant", "specific_heat_capacity"):
            if key not in rec:
                common.refuse(f"{where}.{key}: the gas {m!r} (it gives dynamic_viscosity) needs {key} for {type_name}"
                              + (", such as 287 J/(kg K) for air (the molar gas constant over the molar mass)"
                                 if key == "specific_gas_constant" else ""), f"{where}.{key}", "E-PROPERTY-MISSING")
            _constant(doc, m, key)
        given = [k for k in ("prandtl_number", "thermal_conductivity") if k in rec]
        if len(given) != 1:
            at = f"{where}.{'prandtl_number' if not given else 'thermal_conductivity'}"
            common.refuse(f"{at}: the gas {m!r} takes prandtl_number (k = mu c_p / Pr, which follows the viscosity with "
                          f"temperature) or a constant thermal_conductivity, {'one of them' if not given else 'not both'}", at,
                          "E-PROPERTY-MISSING" if not given else "E-CONTRACT")
        _constant(doc, m, given[0])
        cp, gas = float(rec["specific_heat_capacity"]), float(rec["specific_gas_constant"])
        ratio = cp / (cp - gas) if cp > gas else float("inf")
        if ratio > MONATOMIC_RATIO * (1.0 + RATIO_TOLERANCE):
            at = f"{where}.specific_heat_capacity"
            common.refuse(f"{at}: c_p {cp:g} and specific_gas_constant {gas:g} J/(kg K) give a ratio of heat capacities c_p / (c_p - R) "
                          f"of {ratio:.3g}, above 5/3, which no ideal gas has: check that both belong to the same gas and that the "
                          "gas constant is per kilogram, not per mole", at, "E-DOMAIN")
        law = viscosity_law(rec["dynamic_viscosity"], f"{where}.dynamic_viscosity")
        if not isinstance(law, float):
            low, high = law.temperature_range
            for tag, value in (p.get("prescribed_temperature") or {}).items():
                if not low <= float(value) <= high:
                    at = f"{path}.prescribed_temperature.{tag}"
                    common.refuse(f"{at}: {float(value):g} K is outside the {low:g} to {high:g} K of the viscosity of {m!r}, never "
                                  "extrapolated", at, "E-OUTSIDE-VALID")


def _check_state(p, path):
    """Exactly one of the two states of the gas: sealed, or vented."""
    fill, vented = [k for k in FILL_KEYS if p.get(k) is not None], [k for k in VENTED_KEYS if p.get(k) is not None]
    if "thermodynamic_pressure" in vented and fill:
        common.refuse(f"{path}.thermodynamic_pressure: a vented enclosure has this pressure, a sealed one keeps the mass of its "
                      f"{' and '.join(FILL_KEYS)}; give one of the two", f"{path}.thermodynamic_pressure", "E-OVERDETERMINED")
    wanted = VENTED_KEYS if "thermodynamic_pressure" in vented else FILL_KEYS
    for key in wanted:
        if p.get(key) is None:
            common.refuse(f"{path}.{key}: required ({'a vented' if wanted is VENTED_KEYS else 'a sealed'} enclosure gives "
                          f"{' and '.join(wanted)}); no value is assumed", f"{path}.{key}", "E-KEY-MISSING")


def validate(doc) -> None:
    steady.validate_entry(doc, TYPE, _check_gas, required=(), inlets=False)
    _name, p, path = common.entry(doc)
    _check_state(p, path)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}} (it is steady)", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- preparing and solving

def _refuse_open_borders(fluid_mesh, flow, path):
    """Every border of the gas is a wall or a lid that moves along itself."""
    at = f"{path}.flow.prescribed_velocity"
    names = list(flow.get("prescribed_velocity") or {})
    interface = [heat2d.INTERFACE] if heat2d.INTERFACE in fluid_mesh.boundary_edges else []
    loose = heat2d.unnamed_fluid_edges(fluid_mesh, fluid_mesh.region_names, [*names, *interface])
    if len(loose):
        keys = heat2d.edge_keys(loose)
        tags = sorted(t for t, e in fluid_mesh.boundary_edges.items() if heat2d.edge_keys(e) & keys)
        common.refuse(f"{at}: the border of the gas on {', '.join(map(repr, tags)) or '(unnamed edges)'} has no velocity; give a wall "
                      "[0, 0] m/s. Every part of the gas is enclosed here, and a border is never open by default", at, "E-KEY-MISSING")
    for tag in names:
        edges = np.asarray(fluid_mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        velocity = np.asarray(flow["prescribed_velocity"][tag], dtype=float)
        if np.any(np.abs(flow2d._outward_normals(fluid_mesh, edges) @ velocity) > 1e-9 * np.linalg.norm(velocity)):
            common.refuse(f"{at}.{tag}: this velocity crosses the border: an inlet or an outlet, which the kind does not take. A wall is "
                          "[0, 0] m/s, and a lid moves along itself", f"{at}.{tag}", "E-CONTRACT")


@dataclass
class Prepared:
    """What the solve of one document reads: the split region mesh and the engine's keyword arguments."""
    mesh: object
    region_materials: dict
    fluid_regions: list
    fluid_mesh: object
    kwargs: dict
    #: per region, a conductivity in numbers (the gas's at its fill or reference temperature), for the post-processing
    conductivity: dict
    corner_points_taken_from: dict
    split: int
    mesh_seconds: float
    material_values: dict
    #: no border of the gas is an inlet, so every prescribed temperature holds all of its points
    requested_flow = {}

    @property
    def held_temperatures(self):
        return self.kwargs["prescribed_temperature"]

    @property
    def heat_kwargs(self):
        k = self.kwargs
        return {"thermal_conductivity": self.conductivity, "volumetric_heat_capacity": {r: 0.0 for r in self.mesh.region_names},
                "prescribed_temperature": k["prescribed_temperature"], "heat_source_density": k["heat_source_density"],
                "inward_heat_flux": k["inward_heat_flux"], "convection": k["convection"], "element_order": 2,
                "stabilization": k["stabilization"]}


def prepare(doc, meshed=None) -> Prepared:
    """The split mesh and the engine's arguments; ``meshed`` = ``low_mach_buoyant2d_mesh(doc)`` reuses a region mesh."""
    _name, p, _path = common.entry(doc)
    f = steady.flow_regions(doc, meshed, refuse_unnamed=_refuse_open_borders)
    table, gas = doc.si["materials"], {r: doc.si["materials"][f.region_materials[r]] for r in f.fluid_regions}
    laws = {r: viscosity_law(rec["dynamic_viscosity"], f"materials.{f.region_materials[r]}.dynamic_viscosity") for r, rec in gas.items()}
    solids = [r for r in f.mesh.region_names if r not in f.fluid_regions]
    conductivity = {r: float(table[f.region_materials[r]]["thermal_conductivity"]) for r in solids}
    prandtl = {r: float(rec["prandtl_number"]) for r, rec in gas.items() if "prandtl_number" in rec}
    if prandtl and len(prandtl) < len(gas):
        # the engine takes one form for all of the gas: a constant k is written as such, a Prandtl number as its law
        from galerkin.property_laws import TemperatureLaw
        for r, rec in gas.items():
            if r not in prandtl:
                conductivity[r] = float(rec["thermal_conductivity"])
            elif isinstance(laws[r], float):
                conductivity[r] = laws[r] * float(rec["specific_heat_capacity"]) / prandtl[r]
            else:
                factor, law = float(rec["specific_heat_capacity"]) / prandtl[r], laws[r]
                conductivity[r] = TemperatureLaw(lambda T, c=factor, v=law: c * v.values(temperature=T), law.temperature_range,
                                                 lambda T, c=factor, v=law: c * v.slopes(temperature=T))
        prandtl = {}
    elif not prandtl:
        conductivity.update({r: float(rec["thermal_conductivity"]) for r, rec in gas.items()})
    sealed = p.get("thermodynamic_pressure") is None
    level = float(p["fill_temperature"] if sealed else p["reference_temperature"])
    if p.get("reference_temperature") is not None:
        level = float(p["reference_temperature"])
    kwargs = {"fluid_regions": tuple(f.fluid_regions), "dynamic_viscosity": laws,
              "specific_heat_capacity": {r: float(rec["specific_heat_capacity"]) for r, rec in gas.items()},
              "specific_gas_constant": {r: float(rec["specific_gas_constant"]) for r, rec in gas.items()},
              "reference_temperature": level,
              "gravitational_acceleration": tuple(float(c) for c in p["gravitational_acceleration"]),
              "thermal_conductivity": conductivity or None, "prandtl_number": prandtl or None,
              **({"fill_absolute_pressure": float(p["fill_absolute_pressure"]), "fill_temperature": float(p["fill_temperature"])}
                 if sealed else {"thermodynamic_pressure": float(p["thermodynamic_pressure"])}),
              "prescribed_velocity": f.prescribed_velocity, "body_force_density": f.body_force_density, **f.heat,
              "stabilization": p.get("stabilization", "supg"),
              "continuation_steps": int(p.get("load_step_count", steady.LOAD_STEPS)),
              "newton_iterations": int(p.get("iteration_limit", steady.ITERATIONS))}
    numbers = {}
    for r in f.mesh.region_names:
        if r in f.fluid_regions:
            law, rec = laws[r], gas[r]
            at = level if isinstance(law, float) else min(max(level, law.temperature_range[0]), law.temperature_range[1])
            numbers[r] = (_value_at(law, at) * float(rec["specific_heat_capacity"]) / float(rec["prandtl_number"])
                          if "prandtl_number" in rec else float(rec["thermal_conductivity"]))
        else:
            numbers[r] = conductivity[r]
    return Prepared(f.mesh, f.region_materials, f.fluid_regions, f.fluid_mesh, kwargs, numbers, f.corner_points_taken_from,
                    f.split, f.mesh_seconds, {})


def low_mach_buoyant2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``thermal.low_mach_buoyant2d`` document: the region mesh ``run`` meshes, before its
    corner split, and the region materials."""
    doc = doc if isinstance(doc, Document) else Document.from_dict(doc)
    doc.validate()
    return common.mesh(doc)[:2]


def solve_low_mach_buoyant2d(doc, meshed, verbose=False):
    """Solve a ``thermal.low_mach_buoyant2d`` document on ``meshed`` = ``low_mach_buoyant2d_mesh(doc)``, as ``run`` does."""
    doc = doc if isinstance(doc, Document) else Document.from_dict(doc)
    doc.validate()
    return _finish(doc, prepare(doc, meshed), verbose)


def run(doc, verbose=True):
    doc.validate()
    return _finish(doc, prepare(doc), verbose)


def _finish(doc, prep, verbose):
    _name, _p, path = common.entry(doc)
    from galerkin.buoyant_flow import BuoyantFlowConvergenceError
    from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
    start = time.perf_counter()
    try:
        flow = solve_low_mach_buoyant_flow(prep.mesh, **prep.kwargs)
    except BuoyantFlowConvergenceError as exc:
        steady.continuation_refusal(exc, path)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = LowMachBuoyantRunResult(doc, prep, steady._FlowView(flow), flow.heat,
                                     {"mesh": prep.mesh_seconds, "solve": time.perf_counter() - start}, [], engine=flow)
    result.add_warnings()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

def warning_code(text):
    """``(code, place)`` of one engine warning; one whose first words have no code is W-BUOYANT-ENGINE (never dropped)."""
    for prefix, code, place in WARNING_CODES:
        if text.startswith(prefix):
            return code, place
    return steady.ENGINE_WARNING, ""


@dataclass
class LowMachBuoyantRunResult(steady.BuoyantRunResult):
    """A thermal.low_mach_buoyant2d result in SI, per metre of depth: ``engine`` is galerkin's LowMachBuoyantFlowResult."""

    physics_type = TYPE
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def add_warnings(self):
        from physmat.units import Diagnostic
        self.flag_convection_corner()
        _name, p, path = common.entry(self.doc)
        notes = steady.continuation_notes(self.engine, path)
        state = f"{path}.{'thermodynamic_pressure' if p.get('thermodynamic_pressure') is not None else 'fill_absolute_pressure'}"
        for text in self.engine.warnings:
            code, place = warning_code(text)
            if code == "W-REST-ABOVE-ONSET":
                text = steady.document_rest_recipe(text).replace("buoyant_flow.solve_buoyant_flow",
                                                                 "low_mach_buoyant_flow.solve_low_mach_buoyant_flow")
            where = (state if place is None else path if not place else place if place.startswith("mesh.") else f"{path}.{place}")
            notes.append(Diagnostic(code, where, text))
        for part, left_out in enumerate(self.radiation_left_out()):
            if left_out["hot"] > left_out["cold"]:
                notes.append(Diagnostic(
                    "I-RADIATION-LEFT-OUT", f"{path}.prescribed_temperature",
                    f"radiation between the walls of gas part {part} is not in this result. Black walls at its "
                    f"{left_out['hot']:.4g} and {left_out['cold']:.4g} K exchange {left_out['black_flux']:.3g} W/m^2; over its walls "
                    f"that is at most {left_out['bound']:.3g} W/m, and the gas takes {left_out['taken']:.3g} W/m from them in this "
                    "solution. The walls' emissivities make it smaller, a gas that absorbs changes it"))
        notes += self.library_notes() + self.unused_notes()
        self.warnings = notes
        steady.forget(self.doc, "W-TEMPERATURE-OUTSIDE-DATA")
        self.doc.diagnostics.extend(notes)

    def library_notes(self) -> list:
        """I-LIBRARY-TEMPERATURE of a library solid that is somewhere more than LIBRARY_TEMPERATURE_NOTE from the temperature its
        constant conductivity holds at. Judged by the solved temperatures: the state of the gas says nothing of how hot a solid is."""
        from galerkin.kernels import p2_space
        from physmat.units import Diagnostic
        solids = {}
        for i, r in enumerate(self.mesh.region_names):
            if r not in self.prepared.fluid_regions and self.prepared.region_materials[r].startswith("physmat:"):
                solids.setdefault(self.prepared.region_materials[r], []).append(i)
        notes = []
        for m, entry in steady.material_values(self.doc, list(solids), set(), None, TYPE).items():
            at = entry["thermal_conductivity"]["temperature"]
            own = np.isin(np.asarray(self.mesh.regions), solids[m])
            T = np.asarray(self.engine.temperature, dtype=float)[p2_space(self.mesh).cells[own]]
            if at is not None and max(at - T.min(), T.max() - at) > steady.LIBRARY_TEMPERATURE_NOTE:
                notes.append(Diagnostic("I-LIBRARY-TEMPERATURE", f"materials.{m}",
                                        f"thermal_conductivity of {m} is physmat's constant at {at:g} K; this solid is at {T.min():.4g} to "
                                        f"{T.max():.4g} K in this solution"))
        return notes

    def unused_notes(self) -> list:
        """I-UNUSED-PROPERTY of a solid that gives a density or a heat capacity."""
        from physmat.units import Diagnostic
        notes = []
        for m in dict.fromkeys(self.prepared.region_materials[r] for r in self.mesh.region_names
                               if r not in self.prepared.fluid_regions):
            given = sorted(k for k in steady.SOLID_NOTE_KEYS if k in (self.doc.si["materials"].get(m) or {}))
            if given and not m.startswith("physmat:"):
                notes.append(Diagnostic("I-UNUSED-PROPERTY", f"materials.{m}",
                                        f"{m!r} gives {', '.join(given)} but no dynamic_viscosity: it is a solid here (conduction only, "
                                        "steady), so these are not read; give dynamic_viscosity to make it a gas"))
        return notes

    def radiation_left_out(self) -> list:
        """Per part of the gas: the hottest and coldest point of its walls (K), sigma (hot^4 - cold^4) (W/m^2), the integral of
        sigma (T^4 - cold^4) over the walls (W/m, what no exchange through a clear gas exceeds) and the heat the gas takes from
        the walls where it is heated (W/m)."""
        from galerkin.kernels import p2_space
        e = self.engine
        fm, parent = e.fluid_mesh, np.asarray(e.fluid_nodes, dtype=int)
        nodes, triangles = np.asarray(fm.nodes, dtype=float), np.asarray(fm.triangles, dtype=int)
        edge_dof, T = p2_space(self.mesh).edge_dof, np.asarray(e.temperature, dtype=float)
        s, weight = heat2d._EDGE_POINTS, heat2d._EDGE_WEIGHTS
        out = []
        for part in e.fluid_parts:
            inside = np.zeros(len(nodes), dtype=bool)
            inside[np.asarray(part["nodes"], dtype=int)] = True
            levels, walls = [], []
            for a, b, k in heat2d._exterior_edges(triangles).values():
                if not (inside[a] and inside[b]):
                    continue
                c = next(int(v) for v in triangles[k] if v not in (a, b))
                corner = nodes[[a, b, c]]
                dofs = [parent[a], parent[b], parent[c]]
                dofs += [edge_dof[(min(x, y), max(x, y))] for x, y in ((dofs[0], dofs[1]), (dofs[1], dofs[2]), (dofs[2], dofs[0]))]
                values = T[dofs]
                l1, l2, l3 = 1 - s, s, np.zeros_like(s)
                shape = np.stack([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3, 4 * l1 * l2, 4 * l2 * l3, 4 * l3 * l1], axis=1)
                slope = np.linalg.inv(np.column_stack([np.ones(3), corner]))[1:]                       # grad L_i, (2, 3)
                grads = [slope[:, [0]] * (4 * l1 - 1), slope[:, [1]] * (4 * l2 - 1), slope[:, [2]] * (4 * l3 - 1),
                         4 * (slope[:, [0]] * l2 + slope[:, [1]] * l1), 4 * (slope[:, [1]] * l3 + slope[:, [2]] * l2),
                         4 * (slope[:, [2]] * l1 + slope[:, [0]] * l3)]
                gradient = sum(g * v for g, v in zip(grads, values))                                 # (2, Q)
                tangent = corner[1] - corner[0]
                outward = np.array([tangent[1], -tangent[0]])                                         # its length is the edge's
                if outward @ (corner[2] - corner[0]) > 0:
                    outward = -outward
                levels += values[[0, 1, 3]].tolist()
                region = fm.region_names[int(np.asarray(fm.regions)[k])]
                at = shape @ values
                walls.append((np.linalg.norm(tangent) * weight, at, (outward @ gradient) * weight * self.gas_conductivity(region, at)))
            hot, cold = max(levels), min(levels)
            out.append({"hot": hot, "cold": cold, "black_flux": STEFAN_BOLTZMANN * (hot**4 - cold**4),
                        "bound": float(sum(np.sum(w * STEFAN_BOLTZMANN * np.maximum(at**4 - cold**4, 0)) for w, at, _q in walls)),
                        "taken": float(sum(max(np.sum(q), 0.0) for _w, _at, q in walls))})
        return out

    def gas_conductivity(self, region, temperature):
        """k (W/(m K)) of a gas region at temperatures (K)."""
        k = self.prepared.kwargs
        prandtl = (k["prandtl_number"] or {}).get(region)
        law = (k["thermal_conductivity"] or {}).get(region) if prandtl is None else k["dynamic_viscosity"][region]
        value = law if isinstance(law, float) else law.values(temperature=np.asarray(temperature))
        return value if prandtl is None else value * k["specific_heat_capacity"][region] / prandtl

    def result_lines(self) -> list:
        lines = super().result_lines()
        e = self.engine
        return [*lines, *(f"gas part {k} ({', '.join(part['regions'])}): thermodynamic pressure {e.thermodynamic_pressure[k]:.6g} Pa "
                          f"absolute, density {low:.4g} to {high:.4g} kg/m^3, largest Mach number {e.mach_number[k]:.2g}"
                          for k, (part, (low, high)) in enumerate(zip(e.fluid_parts, self.density_ranges())))]

    def density_ranges(self) -> list:
        e = self.engine
        n = len(e.fluid_mesh.nodes)
        out = []
        for part in e.fluid_parts:
            inside = np.zeros(n, dtype=bool)
            inside[np.asarray(part["nodes"], dtype=int)] = True
            edges = np.asarray(e.velocity_edges, dtype=int)
            rows = np.concatenate([np.flatnonzero(inside), n + np.flatnonzero(inside[edges].all(axis=1))])
            density = np.asarray(e.density, dtype=float)[rows]
            out.append((float(density.min()), float(density.max())))
        return out

    def arrays(self) -> dict:
        return {**super().arrays(), "mass_density": np.asarray(self.engine.density, dtype=float)}

    def field_specs(self) -> dict:
        return {**super().field_specs(), "mass_density": {"quantity": "mass_density", "location": "flow_p2_nodes_then_edge_midpoints",
                                                      "shape": [len(self.engine.density)]}}

    def gas_parts(self) -> list:
        """The summary's ``gas_parts``."""
        vo = results_common.value_object
        e, p = self.engine, common.entry(self.doc)[1]
        fill = p.get("fill_absolute_pressure") if p.get("thermodynamic_pressure") is None else None
        out = []
        for k, (part, (low, high), left) in enumerate(zip(e.fluid_parts, self.density_ranges(), self.radiation_left_out())):
            pressure = float(e.thermodynamic_pressure[k])
            out.append({"regions": list(part["regions"]), "flow_nodes": int(len(part["nodes"])), "sealed": fill is not None,
                        "thermodynamic_pressure": vo(pressure, "thermodynamic_pressure"),
                        "pressure_change_from_fill": None if fill is None else vo(pressure - float(fill), "pressure"),
                        "mass_per_depth": vo(float(e.mass[k]), "mass_per_depth"),
                        "fill_mass_per_depth": None if e.fill_mass[k] is None else vo(float(e.fill_mass[k]), "mass_per_depth"),
                        "minimum_mass_density": vo(low, "mass_density"), "maximum_mass_density": vo(high, "mass_density"),
                        "maximum_mach_number": float(e.mach_number[k]), "hydrostatic_pressure_ratio": float(e.hydrostatic_ratio[k]),
                        "radiation_left_out": {"black_wall_heat_flux": vo(left["black_flux"], "heat_flux"),
                                               "largest_heat_rate_per_depth": vo(left["bound"], "heat_rate_per_depth"),
                                               "heat_rate_taken_from_walls_per_depth": vo(left["taken"], "heat_rate_per_depth")}})
        return out

    def summary(self) -> dict:
        vo = results_common.value_object
        doc, prep, e = self.doc, self.prepared, self.engine
        name, p, _path = common.entry(doc)
        regions, pe = np.asarray(self.mesh.regions), np.asarray(self.heat.peclet_number)
        balance = self.energy_balance({})
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": prep.region_materials[r], "role": "fluid" if r in prep.fluid_regions else "solid",
                               "triangles": int(np.sum(regions == i))} for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "flow_nodes": int(len(e.fluid_mesh.nodes)), "boundary_tags": sorted(self.mesh.boundary_edges)},
               "element_order": 2, "stabilization": self.heat.stabilization, "split_corner_triangles": prep.split,
               "corner_points_taken_from": prep.corner_points_taken_from,
               "gas_parts": self.gas_parts(),
               "dynamic_viscosity_range": {r: [vo(v, "dynamic_viscosity") for v in e.dynamic_viscosity[r]] for r in prep.fluid_regions},
               "thermal_conductivity_range": {r: [vo(v, "thermal_conductivity") for v in e.thermal_conductivity[r]]
                                              for r in prep.fluid_regions},
               "pressure_note": ("thermodynamic_pressure is absolute and uniform over a part; the field pressure is the hydrodynamic one, "
                                 "with zero mean over each part, and leaves out the hydrostatic rho g . x"),
               "rayleigh_number": {r: float(v) for r, v in e.rayleigh_number.items()},
               "continuation": [{"fraction_of_gravity": float(f), "iterations": int(n), "residual": float(r), "converged": bool(ok)}
                                for f, n, r, ok in e.continuation],
               "load_step_count": int(e.continuation_requested), "temperature_agreement": float(e.temperature_agreement),
               "relative_energy_balance": float(e.relative_energy_balance),
               "maximum_speed": vo(float(np.max(np.linalg.norm(np.asarray(e.velocity), axis=1))), "velocity"),
               "temperature_by_region": {r: {k: vo(v, "temperature") for k, v in t.items()}
                                         for r, t in self.region_temperatures().items()},
               "inward_heat_rate_per_depth": {t: vo(v, "heat_rate_per_depth") for t, v in self.heat_by_tag().items()},
               "energy_balance": {"source_per_depth": vo(balance["source"], "heat_rate_per_depth"),
                                  "conductive_in_per_depth": vo(balance["conductive_in"], "heat_rate_per_depth")},
               "maximum_cell_peclet_number": float(pe.max()) if len(pe) else 0.0,
               "warnings": [d.code for d in self.warnings], "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        return steady.save_result(self, outdir, TYPE, RESULT_FORMAT, FIELD_LAYOUT)


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    shown = common.shown
    keys = VENTED_KEYS if p.get("thermodynamic_pressure") is not None else FILL_KEYS
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, steady laminar natural convection of an ideal gas (low Mach number), flow, heat and "
            "pressure solved together\n"
            f"  {', '.join(f'{k} {shown(doc, f'{path}.{k}')}' for k in keys)}, gravitational_acceleration "
            f"{shown(doc, f'{path}.gravitational_acceleration')}\n"
            f"  temperature P2, stabilization {p.get('stabilization', 'supg')}; element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: temperature (K), velocity (m/s), pressure (Pa), density (kg/m^3), the thermodynamic pressure and the mass of "
            "each part of the gas, heat rates per boundary")


KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=118,
    validate=validate, run=run, summary=summary_text, result_types=(LowMachBuoyantRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a low-Mach buoyant flow stage; use run(document)", slots=low_mach_slots(),
    forms_03=frozenset({"v1"}), refuse_03=lambda tree: steady._refuse_03(tree, TYPE)))
