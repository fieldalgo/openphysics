# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient_conjugate2d``: heat in solids and a fluid in time, the flow solved once, steady, by the same
document.

The document is that of ``thermal.conjugate2d`` (a format 0.3 document with one version 1 ``2d`` component, fluid
regions and any solid regions, the ``flow`` block and the heat keys), with a transient study, ``{"type": "transient", "time":
[...]}``, and ``initial_temperature`` (a temperature, the affine object of ``thermal.transient2d`` or one value per
region). The flow is solved first, steady, on the fluid regions exactly as ``thermal.conjugate2d`` prepares it (the
fluid–solid wall ``interface``, unnamed fluid borders at rest); the heat, ``rho_c (dT/dt + u . grad T) - div(k grad
T) = Q``, is then solved on every region at the study times by
``galerkin.transient_conjugate_heat.solve_transient_conjugate_heat`` with that flow.

Every material stores heat here: it gives ``thermal_conductivity`` and ``volumetric_heat_capacity``. No key order
of the document decides anything: a point two velocity names share takes the value at rest (a wall) first, then the
others in name order, and the heat maps are read in name order. The boundary data are constant in time. A flow given
as a transient result, buoyancy, radiation, turbulence, temperature tables and tables in time are refused by name.
See docs/packages/simcase/transient_conjugate_heat.md.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import conjugate_heat2d as steady
from . import em_axisymmetric as common
from . import flow2d, results_common
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.transient_conjugate2d"
RESULT_FORMAT = "thermal.transient_conjugate2d-result-v1"
FIELD_LAYOUT = "transient-conjugate2d-p1-or-p2-temperature-taylor-hood-flow-v1"
INTERFACE = steady.INTERFACE
FLOW_MODELS = steady.FLOW_MODELS
TRANSIENT_KEYS = ("initial_temperature", "time_stepping", "relative_tolerance", "temperature_tolerance")
#: a step ends on an output time within this share of the run (the engine lands its steps on them)
STEP_MATCH = 1e-9
#: I-INITIAL-JUMP above this share of the temperatures' size
INITIAL_JUMP_SHARE = 1e-9

LIMITS = ("constant properties, laminar flow solved once and steady, no buoyancy, boundary data constant in time, "
          "planar 2d (thermal.transient_conjugate2d solves the steady flow first and then the heat in time, one way)")
REFUSED = {**{k: v for k, v in steady.REFUSED.items() if k != "initial_temperature"},
           "transient_flow": "a flow given as a transient result is outside this kind: the flow is solved once, "
                             "steady, in the flow block",
           "flow_result": "a flow given as a result is outside this kind: the flow is solved once, steady, in the "
                          "flow block",
           "breakpoint_times": "the boundary data of a document are constant in time: there is no switching time to "
                               "declare",
           "time_step_limit": "the steps are the engine's error-controlled ones (at most 1/8 of each output interval) "
                              "or, with time_stepping \"fixed\", the study's intervals",
           "restart": "a restart from an earlier run is not taken (the run starts from initial_temperature)",
           "initial": "a restart from an earlier run is not taken (the run starts from initial_temperature)"}


# ----------------------------------------------------------------------------- slots

def transient_slots():
    """The physics slots of the entry (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [e for e in steady.conjugate_heat_slots(TYPE, refused=REFUSED, limits=LIMITS) if e["pattern"] != "study"]

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}
    out += [q("initial_temperature", "initial_temperature", ("QS", "AV", "OBJECT"), required=True),
            {"pattern": f"{p}.initial_temperature.type", "kind": "enum", "values": ["affine"]},
            q("initial_temperature.reference_temperature", "reference_temperature"),
            q("initial_temperature.temperature_gradient", "temperature_gradient", ("SL", "TA")),
            q("initial_temperature.*", "initial_temperature"),
            {"pattern": f"{p}.time_stepping", "kind": "enum", "values": ["adaptive", "fixed"], "default": "adaptive",
             "default_reason": "the engine's default: error-controlled TR-BDF2 steps that land on every study time"},
            q("relative_tolerance", "relative_tolerance", ("BD", "AV"), default=None,
              default_reason="the engine's default relative tolerance of an error-controlled step"),
            q("temperature_tolerance", "temperature_tolerance", default=None,
              default_reason="the engine's default absolute tolerance of an error-controlled step")]
    return tuple(out)


def _refuse_03(tree):
    """A thermal.transient_conjugate2d document has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return "geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d"
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension",
                f"{TYPE} takes a 2d component: the engine is planar (an axisymmetric component is refused)")
    return None


# ----------------------------------------------------------------------------- reading

def study_times(doc) -> np.ndarray:
    from .transient_thermal_contract import study_times_03
    if doc.si.get("study", {}).get("type") != "transient":
        common.refuse(f'study: {TYPE} takes {{"type": "transient", "time": ...}} (thermal.conjugate2d is the steady '
                      "kind)", "study.type")
    return np.asarray(study_times_03(doc), dtype=float)


def validate(doc) -> None:
    if doc.si is None:
        common.refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    used = steady.validate_entry(doc, TYPE, ("thermal_conductivity",), LIMITS)
    for m in used:
        if "volumetric_heat_capacity" not in doc.si["materials"][m]:
            at = f"materials.{m}.volumetric_heat_capacity"
            common.refuse(f"{at}: {TYPE} stores heat in every region, so the material {m!r} needs its "
                          "volumetric_heat_capacity (thermal.conjugate2d, steady, runs without it)", at,
                          "E-PROPERTY-MISSING")
        steady._constant(doc, m, "volumetric_heat_capacity", TYPE, LIMITS)
    name, p, path = common.entry(doc)
    study_times(doc)
    for key in ("prescribed_temperature", "inward_heat_flux"):
        for tag, value in (p.get(key) or {}).items():
            if isinstance(value, (list, tuple)):
                at = f"{path}.{key}.{tag}"
                common.refuse(f"{at}: a table in time is not in this kind ({LIMITS}); give one value", at)
    if isinstance(p.get("heat_source_density"), (list, tuple)):
        at = f"{path}.heat_source_density"
        common.refuse(f"{at}: a table in time is not in this kind ({LIMITS}); give one value or one per region", at)
    if "initial_temperature" not in p:
        at = f"{path}.initial_temperature"
        common.refuse(f"{at}: a transient run starts from an initial temperature: give one value, the affine object or "
                      "one value per region", at, "E-KEY-MISSING")
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        where = f"{path}.initial_temperature"
        if "type" in initial or "reference_temperature" in initial or "temperature_gradient" in initial:
            for key in ("type", "reference_temperature", "temperature_gradient"):
                if key not in initial:
                    common.refuse(f"{where}.{key}: the affine initial temperature takes type \"affine\", "
                                  "reference_temperature and temperature_gradient (K/m, [x, y])", f"{where}.{key}",
                                  "E-KEY-MISSING")
            extra = sorted(set(initial) - {"type", "reference_temperature", "temperature_gradient"})
            if extra:
                common.refuse(f"{where}.{extra[0]}: the affine initial temperature takes type, reference_temperature "
                              "and temperature_gradient only; a temperature per region is the other form",
                              f"{where}.{extra[0]}", "E-CONTRACT")
            if len(initial["temperature_gradient"]) != 2:
                common.refuse(f"{where}.temperature_gradient: two components (x, y), in K/m",
                              f"{where}.temperature_gradient", "E-VALUE-FORM")
        elif not initial:
            common.refuse(f"{where}: give a temperature, the affine object or one temperature per region", where,
                          "E-VALUE-FORM")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- preparing and solving

def initial_temperature(doc, mesh, order) -> np.ndarray:
    """K at the engine's temperature dofs (P1: the nodes; P2: the nodes, then the midpoints of p2_space's edges), by
    the rule of thermal.transient_buoyant2d: one value, the affine field from the mesh's lower-left corner, or one
    value per region (a dof shared by regions takes the mean of their values)."""
    from .transient_buoyant2d import initial_temperature as at_p2_dofs
    values = at_p2_dofs(doc, mesh)
    return values if order == 2 else values[:len(mesh.nodes)]


@dataclass
class TransientPrepared:
    """The steady kind's preparation (canonical order) with the transient heat arguments."""
    steady: steady.Prepared
    heat_kwargs: dict

    def __getattr__(self, name):                 # mesh, fluid_mesh, region_materials, fluid_regions, ...
        if name == "steady":
            raise AttributeError(name)
        return getattr(self.steady, name)


def _shared_point_refusals(boundary, values, path, what, settled=lambda value: False):
    """Two names of ``values`` whose nodes (``boundary[name]``) meet must give the same value, unless one of them is
    ``settled`` (a wall at rest, which the canonical order puts first): no name order may decide between two values.
    Refused at the later name in name order, naming both."""
    names = sorted(n for n in values if n in boundary)
    nodes = {n: set(np.asarray(boundary[n], dtype=int).ravel().tolist()) for n in names}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if values[a] == values[b] or settled(values[a]) or settled(values[b]) or not nodes[a] & nodes[b]:
                continue
            at = f"{path}.{b}"
            common.refuse(f"{at}: {b!r} ({values[b]}) and {a!r} ({values[a]}) meet at a point and give it different "
                          f"{what}; the kind lets no name order decide between them: give one name or the same value, or "
                          "end one of them a cell before the other meets it", at)


def prepare(doc, meshed=None) -> TransientPrepared:
    """The split meshes, the flow arguments and the transient heat arguments; ``meshed`` = ``conjugate_heat2d_mesh(doc)``
    reuses a region mesh."""
    _name, p, path = common.entry(doc)
    prep = steady.prepare(doc, meshed, canonical=True)
    velocities = {tag: tuple(float(c) for c in v) for tag, v in p["flow"]["prescribed_velocity"].items()}
    _shared_point_refusals(prep.fluid_mesh.boundary, velocities, f"{path}.flow.prescribed_velocity", "velocities",
                           settled=lambda v: not any(v))
    _shared_point_refusals(prep.mesh.boundary, {t: float(v) for t, v in (p.get("prescribed_temperature") or {}).items()},
                           f"{path}.prescribed_temperature", "temperatures")
    materials = doc.si["materials"]
    order = int(p.get("element_order", 2))
    kwargs = dict(prep.heat_kwargs)
    kwargs["volumetric_heat_capacity"] = {r: float(materials[m]["volumetric_heat_capacity"])
                                          for r, m in sorted(prep.region_materials.items())}
    kwargs.update(time=study_times(doc), initial_temperature=initial_temperature(doc, prep.mesh, order),
                  time_stepping=p.get("time_stepping", "adaptive"))
    for key in ("relative_tolerance", "temperature_tolerance"):
        if p.get(key) is not None:
            kwargs[key] = float(p[key])
    return TransientPrepared(prep, kwargs)


def transient_conjugate_heat2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``thermal.transient_conjugate2d`` document: the region mesh ``run`` meshes,
    before its corner split, and the region materials."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    region_mesh, region_materials, _seconds = common.mesh(doc)
    return region_mesh, region_materials


def solve_transient_conjugate_heat2d(doc, meshed, verbose=False):
    """Solve a ``thermal.transient_conjugate2d`` document on ``meshed`` = ``transient_conjugate_heat2d_mesh(doc)``: as
    ``run`` does on the same mesh (equal arrays)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    return _finish(doc, prepare(doc, meshed), verbose)


def run(doc, verbose=True):
    doc.validate()
    return _finish(doc, prepare(doc), verbose)


def _finish(doc, prep, verbose):
    _name, _p, path = common.entry(doc)
    from galerkin.navier_stokes import NavierStokesConvergenceError
    from galerkin.transient_conjugate_heat import solve_transient_conjugate_heat
    start = time.perf_counter()
    try:
        flow = flow2d.solve_noting_pressure(doc, path, steady.solve_flow, prep.flow_model, prep.fluid_mesh,
                                            prep.flow_kwargs)
    except NavierStokesConvergenceError as exc:
        flow2d.convergence_refusal(exc, path)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    flow_seconds = time.perf_counter() - start
    try:
        # the inlets' points on a solid are free, as in the steady kind (conjugate_common.entering_temperatures)
        heat = solve_transient_conjugate_heat(prep.mesh, prescribed_velocity=flow,
                                              **{**prep.heat_kwargs, "prescribed_temperature": prep.held_temperatures})
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = TransientConjugateRunResult(doc, prep, flow, heat,
                                         {"mesh": prep.mesh_seconds, "flow": flow_seconds,
                                          "solve": time.perf_counter() - start}, [])
    result.add_warnings()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

class _Instant:
    """One output time of a run, as the steady kind's inlet rules read a result: the temperature and the reactions at
    output ``k`` (the reactions of the step that ends there), with the run's one scale as the largest heat rate."""
    dimension = 2
    heat_by_tag = steady.ConjugateRunResult.heat_by_tag
    entering_deviation = steady.ConjugateRunResult.entering_deviation
    freed_inlets = steady.ConjugateRunResult.freed_inlets
    floor = staticmethod(steady.ConjugateRunResult.floor)

    inlet_conduction = steady.ConjugateRunResult.inlet_conduction

    def __init__(self, run, k, scale):
        from types import SimpleNamespace
        h = run.heat
        self.prepared, self.mesh, self.scale = run.prepared.steady, run.mesh, scale
        self.heat = SimpleNamespace(temperature=np.asarray(h.temperature[k], dtype=float), element_order=h.element_order,
                                    reaction_heat_rate_per_depth=np.asarray(h.reaction_heat_rate_at_output[k]))
        self.run, self.k = run, k

    def largest_heat_rate(self) -> float:
        return self.scale

    def _rate(self, name):
        return getattr(self.heat, name)

    def inlet_heat(self, tags) -> dict:
        """``{tag: {"solid": heat, "fluid": heat}}`` at this output time, as the steady kind's ``inlet_heat``: what the
        prescribed temperature of each tag puts into the solid that it also holds, and the rest, into the fluid. The
        steady kind's solid part is the residual of the solids' own elements, which leaves out the heat a solid stores in
        a step: here a dof on solids only takes the reaction of the step that ends at this output (storage included),
        and a dof shared with the fluid the solids' residual (``conjugate_common.heat_into_solids``) plus the solid
        elements' storage over the step that ends at this output (``_solid_storage``)."""
        from .conjugate_common import _dof_cells, fixed_dofs, heat_into_solids, sides_held
        prep, mesh, order = self.prepared, self.mesh, self.heat.element_order
        by_name, names = self.heat_by_tag(), {t: b for b, t in getattr(prep, "tag_of", {}).items()}
        holding = [t for t in tags if all(sides_held(mesh, t, prep.fluid_regions, self.dimension))]
        solid = {t: 0.0 for t in tags}
        if holding:
            reaction = np.asarray(self.heat.reaction_heat_rate_per_depth, dtype=float)
            cells = _dof_cells(mesh, order, self.dimension)
            fluid_ids = {i for i, n in enumerate(mesh.region_names) if n in set(prep.fluid_regions)}
            in_fluid = np.isin(np.asarray(mesh.regions), list(fluid_ids))
            on_solid, on_fluid = np.zeros(len(reaction), bool), np.zeros(len(reaction), bool)
            on_solid[cells[~in_fluid].ravel()] = True
            on_fluid[cells[in_fluid].ravel()] = True
            shared = on_solid & on_fluid
            into = heat_into_solids(mesh, self.heat.temperature, order, prep.heat_kwargs, prep.fluid_regions,
                                    self.dimension) + self._solid_storage(cells, in_fluid, shared)
            for tag in holding:
                dofs = np.array(sorted(fixed_dofs(mesh, order, self.dimension, [tag])), dtype=int)
                dofs = dofs[on_solid[dofs]]
                solid[tag] = float(reaction[dofs[~shared[dofs]]].sum() + into[dofs[shared[dofs]]].sum())
        return {t: {"solid": solid[t], "fluid": by_name[names.get(t, t)] - solid[t]} for t in tags}

    def _solid_storage(self, cells, in_fluid, shared) -> np.ndarray:
        """(n_dof,) the heat rate the solid elements store at the ``shared`` dofs over the step that ends at this output:
        their consistent mass (rho_c times the exact P1 or P2 triangle mass; a solid has no SUPG mass) times
        (T_end - T_start) / h of that step, the storage in the step's reactions; zero elsewhere."""
        run, k = self.run, self.k
        out = np.zeros(len(shared))
        rows = np.flatnonzero(~in_fluid & np.any(shared[cells], axis=1))
        h = float(run.heat.step_size_at_output[k]) if k else 0.0
        if not len(rows) or h <= 0:
            return out
        rate = (np.asarray(run.heat.temperature[k], dtype=float)
                - np.asarray(run.heat.step_start_temperature_at_output[k], dtype=float)) / h
        nodes, triangles = np.asarray(self.mesh.nodes, dtype=float), np.asarray(self.mesh.triangles, dtype=int)[rows]
        a, b, c = (nodes[triangles[:, i]] for i in range(3))
        area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
        names = list(self.mesh.region_names)
        rho_c = np.array([float(run.rho_c[names[r]]) for r in np.asarray(self.mesh.regions)[rows]])
        local = np.einsum("t,ij->tij", rho_c * area, _unit_mass(self.heat.element_order))
        np.add.at(out, cells[rows], np.einsum("tij,tj->ti", local, rate[cells[rows]]))
        return np.where(shared, out, 0.0)


def _unit_mass(order) -> np.ndarray:
    """The consistent mass of a triangle of unit area, for P1 ((3, 3), area / 12) or P2 ((6, 6), area / 180, the
    vertices and then the edge midpoints in galerkin's local edge order)."""
    if order == 1:
        return (np.ones((3, 3)) + np.eye(3)) / 12.0
    from galerkin.kernels import p2_local_edges
    m = np.zeros((6, 6))
    m[:3, :3] = -1.0
    m[np.arange(3), np.arange(3)] = 6.0
    m[3:, 3:] = 16.0
    m[np.arange(3, 6), np.arange(3, 6)] = 32.0
    for e, (i, j) in enumerate(p2_local_edges):
        opposite = 3 - i - j
        m[opposite, 3 + e] = m[3 + e, opposite] = -4.0
    return m / 180.0


_TOTALS = ("stored_heat", "generated_heat", "reaction_heat", "outward_prescribed_heat", "outward_convective_heat",
           "advective_heat")
_RATES = {"stored_heat": "heat_storage_rate_per_depth", "generated_heat": "generated_heat_rate_per_depth",
          "reaction_heat": "reaction_heat_rate_per_depth",
          "outward_prescribed_heat": "outward_prescribed_heat_rate_per_depth",
          "outward_convective_heat": "outward_convective_heat_rate_per_depth",
          "advective_heat": "advective_heat_rate_per_depth",
          "exterior_enthalpy_outflow_heat": "exterior_enthalpy_outflow_rate_per_depth"}
#: the engine's balance of the solve closes on these (advective_heat is int rho_c u . grad T, the operator's term)
_CLOSING = _TOTALS
#: a step whose largest balance term is at most this share of the run's largest rate is not judged
BALANCE_FLOOR = 1e-6
#: the inlet rules also judge an output against the scale of the step that ends there when that step's storage is at
#: most this share of its scale: while the run heats up or cools down, or relaxes to the inlet's temperature, the
#: step's heat is mostly storage and an inlet's share of it says nothing of the error at the end
SETTLED_SHARE = 0.05
#: nor one whose largest term is at most this share of its gross scale (balance_gross_scale_per_depth): the net terms
#: are differences of absolute enthalpies and stored heats, rounded at about 1e-15 of them (amendment 2)
GROSS_FLOOR = 1e-10


@dataclass
class TransientConjugateRunResult:
    """A thermal.transient_conjugate2d result in SI, per metre of depth: ``flow`` is galerkin's steady flow result on
    the fluid sub-mesh, ``heat`` its TransientConjugateHeatResult on the (split) region mesh."""
    doc: Document
    prepared: TransientPrepared
    flow: object
    heat: object
    timings: dict
    log: list
    warnings: list = field(default_factory=list)

    physics_type = TYPE
    flow_rate_unit = "m^2/s"
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def mesh(self):
        return self.prepared.mesh

    @property
    def time(self) -> np.ndarray:
        return np.asarray(self.heat.time, dtype=float)

    @property
    def temperature(self) -> np.ndarray:
        """(Nt, N) the temperature at the region mesh's vertices at every study time (K)."""
        return np.asarray(self.heat.temperature, dtype=np.float64)[:, :len(self.mesh.nodes)]

    @property
    def rho_c(self) -> dict:
        return self.prepared.heat_kwargs["volumetric_heat_capacity"]

    def boundary_flows(self) -> dict:
        return steady.flow_boundary_values(self.flow, self.rho_c)

    def prescribed_flow(self, flows=None) -> dict:
        return steady.ConjugateRunResult.prescribed_flow(self, flows)

    def flow_tags(self) -> set:
        return steady.ConjugateRunResult.flow_tags(self)

    def named_flows(self, flows) -> dict:
        return steady.ConjugateRunResult.named_flows(self, flows)

    def backflow(self, flows) -> dict:
        return steady.ConjugateRunResult.backflow(self, flows)

    floor = staticmethod(steady.ConjugateRunResult.floor)

    def pressure_drop(self, flows) -> float:
        return steady.ConjugateRunResult.pressure_drop(self, flows)

    # the flow is the steady kind's, solved once: its corner pressures and W-PRESSURE-DROP-MESH are the steady kind's
    corner_pressures = steady.ConjugateRunResult.corner_pressures
    flow_corners = steady.ConjugateRunResult.flow_corners
    pressure_drop_mesh_share = steady.ConjugateRunResult.pressure_drop_mesh_share
    pressure_corner_values = steady.ConjugateRunResult.pressure_corner_values

    def flow_node_map(self) -> np.ndarray:
        return steady.ConjugateRunResult.flow_node_map(self)

    def flows_at(self, k) -> dict:
        """``boundary_flows`` with the enthalpy flows of the temperature at output ``k`` and, for the inlets whose points
        on a solid are free, their entering deviation."""
        from galerkin.kernels import p2_space
        order = self.heat.element_order
        edge_dof = p2_space(self.mesh).edge_dof if order == 2 else None
        written = self.prepared.heat_kwargs["prescribed_temperature"]
        freed = {t: v for t, v in written.items() if t not in self.prepared.held_temperatures}
        return steady.flow_boundary_values(self.flow, self.rho_c, np.asarray(self.heat.temperature[k], dtype=float),
                                           self.mesh, order, edge_dof, freed)

    def duct_flow(self):
        """``{"shape", "hydraulic_diameter", "mean_speed", "reynolds_number"}`` in SI when the fluid sub-mesh is a
        straight duct of one fluid with a mass density (flow2d.duct_of, its walls the interface and the borders at
        rest), else None. The mean speed is that of the solved flow through the inflow end (Simpson's rule, exact for
        the P2 velocity) over the area; Re = rho v D_h / mu."""
        prep = self.prepared
        materials = self.doc.si["materials"]
        fluids = {prep.region_materials[r] for r in prep.fluid_regions}
        if len(fluids) != 1 or "mass_density" not in materials[next(iter(fluids))]:
            return None
        fluid = materials[next(iter(fluids))]
        mesh = prep.fluid_mesh
        duct = flow2d.duct_of(mesh, steady.fluid_velocities(self.doc, mesh), False)
        if duct is None:
            return None
        shape, diameter, area, inflow = duct
        nodes = np.asarray(self.flow.mesh.nodes, dtype=float)
        velocity = np.asarray(self.flow.velocity, dtype=float)
        a, b = nodes[inflow[:, 0]], nodes[inflow[:, 1]]
        along = int(np.argmax(np.abs(a - b).max(axis=0)))
        middle = {tuple(sorted(e)): len(nodes) + i for i, e in enumerate(np.asarray(self.flow.edges).tolist())}
        points = np.stack([inflow[:, 0], [middle[tuple(sorted(e))] for e in inflow.tolist()], inflow[:, 1]])
        u = velocity[points, 1 - along]
        flow = float(np.sum(np.abs(a - b)[:, along] * (u[0] + 4.0 * u[1] + u[2]) / 6.0))
        speed = abs(flow) / area
        return {"shape": shape, "hydraulic_diameter": diameter, "mean_speed": speed,
                "reynolds_number": float(fluid["mass_density"]) * speed * diameter / float(fluid["dynamic_viscosity"])}

    def time_error(self):
        """A fixed TR-BDF2 run's summed embedded error estimate over its temperature range at the outputs, or None
        (adaptive steps are the error control; backward Euler has no estimate; a range of 0)."""
        h = self.heat
        if self.prepared.heat_kwargs["time_stepping"] != "fixed" or h.step_error_estimate is None:
            return None
        span = float(np.ptp(np.asarray(h.temperature)))
        return float(np.sum(h.step_error_estimate)) / span if span > 0 else None

    def run_scale(self) -> float:
        """The run's one scale of the inlet warnings: the largest of the steps' source, storage and enthalpy outflow,
        and of the walls' heat by boundary name at the output times (as the steady kind's largest_heat_rate: the
        engine's wall rates are sums over the mesh, in which a heated and a cooled wall cancel)."""
        h = self.heat
        names = ("generated_heat_rate_per_depth", "heat_storage_rate_per_depth", "exterior_enthalpy_outflow_rate_per_depth")
        steps = [float(np.max(np.abs(getattr(h, n)))) for n in names if len(getattr(h, n))]
        walls = [abs(v) for k in range(1, len(self.time)) for v in _Instant(self, k, 0.0).heat_by_tag().values()]
        return max(steps + walls + [np.finfo(float).tiny])

    def step_scales(self) -> list:
        """``[None, (scale, settled), ...]`` per output time: the largest of the source, storage and enthalpy outflow of
        the step that ends there and of the walls' heat by boundary name at that time, and whether that step has settled
        (its storage at most ``SETTLED_SHARE`` of that scale)."""
        h, steps = self.heat, self.interval_of_steps()
        out = [None]
        for k in range(1, len(self.time)):
            mine = np.flatnonzero(steps == k - 1)
            j = int(mine[-1])
            rates = [abs(float(getattr(h, n)[j])) for n in ("generated_heat_rate_per_depth",
                                                            "heat_storage_rate_per_depth",
                                                            "exterior_enthalpy_outflow_rate_per_depth")]
            walls = [abs(v) for v in _Instant(self, k, 0.0).heat_by_tag().values()]
            scale = max(rates + walls + [np.finfo(float).tiny])
            out.append((scale, abs(float(h.heat_storage_rate_per_depth[j])) <= SETTLED_SHARE * scale))
        return out

    def unsettled_end(self, flows):
        """``(tags, time, storage share)`` when fluid enters through a prescribed temperature and the step that ends at
        the last output has not settled (``step_scales``), so that no output after the run settles was judged against
        its own step; else None. ``tags`` are those inlets. None too for a run at rest, whose last step's scale
        is at most BALANCE_FLOOR of the run's (its heat rates are round-off; ``inlet_findings`` does not judge it)."""
        scale, settled = self.step_scales()[-1]
        if scale <= BALANCE_FLOOR * self.run_scale():
            return None
        k = len(self.time) - 1
        floor = _Instant(self, k, scale).floor(flows)
        inlets = [t for t in self.prepared.heat_kwargs["prescribed_temperature"]
                  if t in flows and flows[t]["flow"] < -floor]
        if settled or not inlets:
            return None
        j = int(np.flatnonzero(self.interval_of_steps() == k - 1)[-1])
        return inlets, float(self.time[k]), abs(float(self.heat.heat_storage_rate_per_depth[j])) / scale

    def inlet_findings(self) -> dict:
        """The steady kind's inlet rules at every output time after the first, against the run's one scale and, where
        the step that ends at an output has settled, against that step's own scale (``step_scales``): a start away
        from the inlet's temperature fills the run's scale with its heating or cooling, and would hide an inlet that
        is off once the run has settled. A step whose scale is at most BALANCE_FLOOR of the run's is not judged
        against it: a run that relaxes to the inlet without a source ends at round-off rates. ``{"temperature": {tag: (share, time, scale)}, "conduction": {tag: {"solid"
        or "fluid": (rate, share, time, scale)}}}``, each the largest over the output times and both scales, ``scale``
        "run" or "step" (the conduction's two parts each against its own limit, as in the steady kind)."""
        run = self.run_scale()
        temperature, conduction = {}, {}
        for k, local in enumerate(self.step_scales()):
            if local is None:
                continue
            flows, t = self.flows_at(k), float(self.time[k])
            for label, scale in (("run", run), ("step", local[0] if local[1] and local[0] > BALANCE_FLOOR * run else None)):
                if scale is None:
                    continue
                at = _Instant(self, k, scale)
                for tag, share in at.entering_deviation(flows).items():
                    if share > temperature.get(tag, (-1.0,))[0]:
                        temperature[tag] = (share, t, label)
                for tag, parts in at.inlet_conduction(flows).items():
                    for part, (rate, share) in parts.items():
                        if share > conduction.setdefault(tag, {}).get(part, (0.0, -1.0))[1]:
                            conduction[tag][part] = (rate, share, t, label)
        return {"temperature": temperature, "conduction": {t: p for t, p in conduction.items() if p}}

    def region_temperatures(self, k) -> dict:
        """Per region at study time ``k``: minimum and maximum over its temperature dofs, and the area-weighted
        mean."""
        from galerkin.kernels import p2_space
        order = self.heat.element_order
        T = np.asarray(self.heat.temperature[k], dtype=float)
        t = np.asarray(self.mesh.triangles, dtype=int)
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        e1, e2 = nodes[t[:, 1]] - nodes[t[:, 0]], nodes[t[:, 2]] - nodes[t[:, 0]]
        area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
        cells = t if order == 1 else p2_space(self.mesh).cells
        cell_mean = T[cells].mean(axis=1) if order == 1 else T[cells[:, 3:]].mean(axis=1)
        out = {}
        regions = np.asarray(self.mesh.regions)
        for i, r in enumerate(self.mesh.region_names):
            mask = regions == i
            dofs = np.unique(cells[mask])
            out[r] = {"minimum": float(T[dofs].min()), "maximum": float(T[dofs].max()),
                      "mean": float(np.sum(area[mask] * cell_mean[mask]) / area[mask].sum())}
        return out

    def interval_of_steps(self) -> np.ndarray:
        """(S,) the output interval (0 to Nt - 2) each accepted step lies in, by its end time."""
        times = self.time
        ends = times[0] + np.cumsum(np.asarray(self.heat.step_size, dtype=float))
        tol = STEP_MATCH * (times[-1] - times[0])
        return np.clip(np.searchsorted(times[1:], ends - tol), 0, len(times) - 2)

    def energy_balance(self) -> dict:
        """The steady kind's relative energy balance |source + conductive in - enthalpy out - stored| / the largest of
        those, with the enthalpy that leaves through the exterior. Of every step whose largest term is above
        BALANCE_FLOOR of the run's largest rate and GROSS_FLOOR of the step's gross scale: the largest (with its step's
        end time) and the last step's. Of the whole run: against the largest sum of a term's absolute step amounts.
        Each None when no step is judged."""
        h = self.heat
        sizes = np.asarray(h.step_size, dtype=float)
        source = np.asarray(h.generated_heat_rate_per_depth, dtype=float)
        conductive = (np.asarray(h.reaction_heat_rate_per_depth) - np.asarray(h.outward_prescribed_heat_rate_per_depth)
                      - np.asarray(h.outward_convective_heat_rate_per_depth))
        enthalpy = np.asarray(h.exterior_enthalpy_outflow_rate_per_depth, dtype=float)
        stored = np.asarray(h.heat_storage_rate_per_depth, dtype=float)
        terms = np.abs(np.stack([source, conductive, enthalpy, stored]))       # (4, S)
        gap = source + conductive - enthalpy - stored
        largest = float(terms.max()) if terms.size else 0.0
        gross = np.asarray(h.balance_gross_scale_per_depth, dtype=float)
        judged = ((terms.max(axis=0) > BALANCE_FLOOR * largest) & (terms.max(axis=0) > GROSS_FLOOR * gross)
                  if largest > 0 else np.zeros(len(sizes), dtype=bool))
        step, at = None, None
        if judged.any():
            ratio = np.where(judged, np.abs(gap) / np.where(judged, terms.max(axis=0), 1.0), -1.0)
            worst = int(np.argmax(ratio))
            step, at = float(ratio[worst]), float(self.time[0] + np.sum(sizes[:worst + 1]))
        amounts = float((terms * sizes).sum(axis=1).max()) if terms.size else 0.0
        run = abs(float(np.dot(gap, sizes))) / amounts if amounts > 0 and judged.any() else None
        last = float(abs(gap[-1]) / terms[:, -1].max()) if len(sizes) and judged[-1] else None
        return {"run": run, "largest_step": step, "largest_step_end_time": at, "last_step": last,
                "judged_steps": int(judged.sum()), "steps": int(len(sizes))}

    def energy(self) -> dict:
        """The run totals (J/m) of the engine, their closure, and the same totals per output interval."""
        h = self.heat
        totals = {name: float(getattr(h, f"{name}_per_depth")) for name in _TOTALS}
        totals["exterior_enthalpy_outflow_heat"] = float(h.exterior_enthalpy_outflow_heat_per_depth)
        closure = float(h.balance_closure_heat_per_depth)
        sizes = np.asarray(h.step_size, dtype=float)
        which = self.interval_of_steps()
        per = []
        for k in range(len(self.time) - 1):
            rows = which == k
            per.append({name: float(np.dot(np.asarray(getattr(h, rate))[rows], sizes[rows]))
                        for name, rate in _RATES.items()})
        scale = max([abs(totals[n]) for n in _CLOSING] + [np.finfo(float).tiny])
        gap = totals["stored_heat"] - (totals["generated_heat"] + totals["reaction_heat"]
                                       - totals["outward_prescribed_heat"] - totals["outward_convective_heat"]
                                       - totals["advective_heat"])
        return {"totals": totals, "balance_closure": closure, "relative_closure": abs(gap) / scale,
                "largest_total": scale, "intervals": per}

    def flag_convection_corner(self):
        """``W-CONVECTION-CORNER`` of the heat solve, at the last output time (``convection_corner.flag`` reads the last
        row of a transient's temperature), as the steady kind's."""
        from . import convection_corner
        T = np.asarray(self.heat.temperature, dtype=float)[-1]
        midpoint = (convection_corner.midpoints(self.heat.edges, len(self.mesh.nodes), T)
                    if self.heat.element_order == 2 else None)
        convection_corner.flag(self.doc, self.mesh, self.prepared.heat_kwargs, T, midpoint=midpoint)

    def add_warnings(self):
        from physmat.units import Diagnostic
        self.flag_convection_corner()
        name, p, path = common.entry(self.doc)
        h = self.heat
        pe = np.asarray(h.peclet_number)
        regions = np.asarray(self.mesh.regions)
        top = int(np.argmax(pe)) if len(pe) else 0
        largest = float(pe[top]) if len(pe) else 0.0
        where = self.mesh.region_names[int(regions[top])] if len(pe) else None
        notes = []
        if largest > steady.PECLET_LIMIT and h.stabilization == "none":
            notes.append(Diagnostic("W-CELL-PECLET-UNSTABILIZED", f"{path}.stabilization",
                                    f"the largest cell Peclet number is {largest:.3g} (region {where!r}) without "
                                    "stabilization; the engine's temperature oscillates once it exceeds about 1 near a "
                                    "layer: use stabilization \"supg\" or a smaller element_size"))
        if largest > steady.PECLET_LIMIT and h.element_order == 1 and h.stabilization == "supg":
            notes.append(Diagnostic("W-CELL-PECLET-P1-SUPG", f"{path}.element_order",
                                    f"the largest cell Peclet number is {largest:.3g} (region {where!r}); P1 with SUPG "
                                    "loses accuracy where the temperature has curvature at cell Peclet numbers above "
                                    "1: use element_order 2 or a smaller element_size"))
        flows = self.boundary_flows()
        inlets = self.inlet_findings()
        def against(label):
            return ("the run's largest heat rate" if label == "run" else
                    "the largest heat rate of the settled step that ends there")
        for tag, (share, t, label) in inlets["temperature"].items():
            if share > steady.ENERGY_BALANCE_LIMIT:
                notes.append(Diagnostic("W-INLET-TEMPERATURE", f"{path}.prescribed_temperature.{tag}",
                                        f"the fluid enters through {tag!r} partly at the temperature of the solid beside it: "
                                        f"at {t:.6g} s the heat it brings is off that of its prescribed_temperature by "
                                        f"{100 * share:.2g} % of {against(label)}. The share falls with the "
                                        "elements there; use a smaller element_size at the inlet and compare the "
                                        "temperatures, or start the duct before the solid"))
        duct = self.duct_flow()
        if duct is not None and duct["reynolds_number"] > flow2d.LAMINAR_LIMIT:
            notes.append(Diagnostic("W-LAMINAR-LIMIT", path,
                                    f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g} (mean "
                                    f"speed {duct['mean_speed']:.4g} m/s, hydraulic diameter "
                                    f"{duct['hydraulic_diameter']:.4g} m), above {flow2d.LAMINAR_LIMIT:g}, where the real "
                                    "flow is usually turbulent: the laminar flow solved here and the heat it carries may "
                                    "not be the real ones (a turbulent flow mixes faster and cools the walls more)"))
        from .time_step_error import ERROR_LIMIT
        share = self.time_error()
        if share is not None and share > ERROR_LIMIT:
            notes.append(Diagnostic("W-TIME-STEP", f"{path}.time_stepping",
                                    f"the fixed steps' error estimates add up to {100 * share:.3g} % of the temperature "
                                    "range: some outputs, most likely the first ones after a change, may be off by up "
                                    "to about that much (the sum is an estimate and can overstate the error). Use "
                                    "time_stepping \"adaptive\" (the "
                                    "default), which controls the error and lands on every output time"))
        balance = self.energy_balance()
        over = [v for v in (balance["run"], balance["largest_step"]) if v is not None and v > steady.ENERGY_BALANCE_LIMIT]
        if over:
            shown = lambda v: "none judged" if v is None else f"{v:.3g}"
            notes.append(Diagnostic("W-ENERGY-BALANCE", "mesh.element_size",
                                    f"the relative energy balance is {shown(balance['run'])} over the run and "
                                    f"{shown(balance['largest_step'])} at its worst step"
                                    + ("" if balance["largest_step_end_time"] is None else
                                       f" (ending at {balance['largest_step_end_time']:.6g} s)")
                                    + f", above {steady.ENERGY_BALANCE_LIMIT:g}: "
                                    "the heat entering, stored and leaving with the flow disagree by that share, so the "
                                    "mesh is too coarse for this flow; solve again on a finer mesh (a smaller "
                                    "element_size) and compare the temperatures"))
        notes += flow2d.flow_rate_notes(self.prescribed_flow(flows), f"{path}.flow", self.flow_rate_unit)
        corners = self.flow_corners(flows)
        share = self.pressure_drop_mesh_share(flows, corners)
        if not share <= steady.PRESSURE_DROP_MESH_SHARE:                # also a share that is not a number
            fast = max(c["cell_reynolds_number"] for c in corners.values())
            notes.append(Diagnostic("W-PRESSURE-DROP-MESH", f"{path}.flow.prescribed_velocity",
                                    f"the mean pressure on {', '.join(map(repr, corners))}, and so the pressure drop, has no "
                                    "limit as the mesh is refined: the prescribed velocity jumps where it meets a wall. A mesh "
                                    f"of half the element size changes the pressure drop by about {100 * share:.2g} %, and each "
                                    "further one again" + (f" (inertia included: U h/nu is {fast:.2g} there, and the slow-flow "
                                    "value of the summary is a lower estimate)" if fast > 1 else "")
                                    + ". Take the pressure gradient from the pressure in the duct, away from the inlet"))
        def told(rate, share, t, label):
            return ("takes", "out of") if rate < 0 else ("gives", "into"), (
                f"{abs(rate):.3g} W/m at {t:.6g} s, {100 * share:.2g} % of {against(label)}")
        for tag, parts in inlets["conduction"].items():
            text = ""
            if "solid" in parts:
                (verb, way), heat = told(*parts["solid"])
                text = (f"fluid enters through {tag!r}, whose prescribed_temperature also holds the solid that ends there: it "
                        f"{verb} {heat}, {way} the solid. If only the entering fluid has this temperature, name the fluid's part "
                        "of the boundary")
            if "fluid" in parts:
                (verb, _way), heat = told(*parts["fluid"])
                text += (f". It also {verb} " if text else f"the prescribed_temperature of the inlet {tag!r} {verb} ") + (
                    f"{heat}, by conduction through the entering fluid: the heated part is too close to the inlet. Start the duct "
                    "before the solid, so that the fluid enters where nothing is heated")
            notes.append(Diagnostic("W-INLET-CONDUCTION", f"{path}.prescribed_temperature.{tag}", text))
        for tag, v in self.backflow(flows).items():
            notes.append(Diagnostic("W-BACKFLOW-TEMPERATURE", f"{path}.flow",
                                    f"fluid enters through {tag!r} ({v['share']:.3g} of its flow) and {tag!r} has no "
                                    "prescribed_temperature: the temperature of the entering fluid there is what the "
                                    "outflow condition (zero conductive flux) gives, not a value you chose"))
        self.warnings = notes
        self.doc.diagnostics.extend(notes)
        jump = float(h.initial_prescribed_mismatch)
        span = float(np.ptp(np.asarray(h.temperature)))
        if jump > INITIAL_JUMP_SHARE * max(span, float(np.max(np.abs(h.temperature)))):
            self.doc.diagnostics.append(Diagnostic(
                "I-INITIAL-JUMP", f"{path}.initial_temperature",
                f"the initial temperature differs from a prescribed temperature at the first study time by up to "
                f"{jump:.6g} K: the prescribed value holds from the start and the free nodes keep the initial field, so "
                "the first steps carry the run's largest error (the adaptive steps start small to follow it)"))
        unsettled = self.unsettled_end(flows)
        warned = {d.path for d in notes if d.code.startswith("W-INLET")}
        for tag in (unsettled[0] if unsettled is not None else ()):
            if f"{path}.prescribed_temperature.{tag}" in warned:
                continue
            _tags, t, share = unsettled
            self.doc.diagnostics.append(Diagnostic(
                "I-INLET-UNSETTLED", f"{path}.prescribed_temperature.{tag}",
                f"the step that ends at the last output time ({t:.6g} s) is still {100 * share:.2g} % storage (above "
                f"{100 * SETTLED_SHARE:g} %): outputs before the run settles do not judge the inlet's conduction and "
                "temperature against their own step, only against the run's largest heat rate, which the heating or "
                "cooling from the initial temperature can fill, so an inlet that is off may be silent here. Run to a "
                "later end time, where the run has settled, or put an unheated duct before the inlet and compare the "
                "temperatures, to judge the inlet"))

    def _shown_balance(self) -> str:
        b = self.energy_balance()
        return " and ".join(f"{'none judged' if v is None else f'{v:.3g}'} {w}"
                            for v, w in ((b["run"], "over the run"), (b["largest_step"], "at the worst step")))

    def result_lines(self) -> list:
        h = self.heat
        energy = self.energy()
        last = self.region_temperatures(len(self.time) - 1)
        t = energy["totals"]
        return [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles "
                f"({self.prepared.split} corner triangle(s) split); steady flow on "
                f"{', '.join(self.prepared.fluid_regions)} ({self.prepared.flow_model}); temperature "
                f"P{h.element_order}, {h.stabilization}, {h.time_integration}",
                f"steps: {h.accepted_steps} accepted, {h.rejected_steps} rejected, {h.factorization_count} factorization(s)",
                f"temperature at {self.time[-1]:.6g} s: " + "; ".join(
                    f"{r} {v['minimum']:.6g} to {v['maximum']:.6g} K (mean {v['mean']:.6g})" for r, v in last.items()),
                f"energy over the run: stored {t['stored_heat']:.6g} J/m, source {t['generated_heat']:.6g} J/m, "
                f"left with the flow {t['exterior_enthalpy_outflow_heat']:.6g} J/m (relative closure of the solve "
                f"{energy['relative_closure']:.3g}; energy balance {self._shown_balance()})",
                f"largest cell Peclet number {float(np.max(h.peclet_number)):.4g}"]

    def arrays(self) -> dict:
        h = self.heat
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": self.time,
               "temperature": np.asarray(h.temperature, dtype=float),
               "cell_peclet_number": np.asarray(h.peclet_number, dtype=float),
               "flow_triangles": np.asarray(self.flow.mesh.triangles, dtype=np.int64),
               "flow_node_to_node": np.asarray(self.flow_node_map(), dtype=np.int64),
               "flow_edges": np.asarray(self.flow.edges, dtype=np.int64),
               "velocity": np.asarray(self.flow.velocity, dtype=float),
               "pressure": np.asarray(self.flow.pressure, dtype=float)}
        if h.element_order == 2:
            out["edges"] = np.asarray(h.edges, dtype=np.int64)
        return out

    def field_specs(self) -> dict:
        h = self.heat
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        nt, nd = np.asarray(h.temperature).shape
        fn, fm, fe = len(self.flow.mesh.nodes), len(self.flow.mesh.triangles), len(self.flow.edges)
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                      "components": ["x", "y"]},
                 "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                 "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                 "time": {"quantity": "time", "location": "study_times", "shape": [nt]},
                 "temperature": {"quantity": "temperature",
                                 "location": "study_times_by_nodes" if h.element_order == 1
                                 else "study_times_by_p2_nodes_then_edge_midpoints", "shape": [nt, nd]},
                 "cell_peclet_number": {"quantity": "cell_peclet_number", "location": "triangle_centroids",
                                        "shape": [m]},
                 "flow_triangles": {"quantity": None, "location": "flow_triangle_connectivity", "shape": [fm, 3]},
                 "flow_node_to_node": {"quantity": None, "location": "flow_nodes", "shape": [fn]},
                 "flow_edges": {"quantity": None, "location": "flow_edge_connectivity", "shape": [fe, 2]},
                 "velocity": {"quantity": "velocity", "location": "flow_p2_nodes_then_edge_midpoints",
                              "shape": [fn + fe, 2], "components": ["x", "y"]},
                 "pressure": {"quantity": "pressure", "location": "flow_nodes", "shape": [fn]}}
        if h.element_order == 2:
            specs["edges"] = {"quantity": None, "location": "edge_connectivity", "shape": [len(h.edges), 2]}
        return specs

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        prep = self.prepared
        h = self.heat
        flows = self.boundary_flows()
        energy = self.energy()
        pe = np.asarray(h.peclet_number)
        regions = np.asarray(self.mesh.regions)
        heat_unit = "stored_heat_per_depth"                 # J per metre of depth
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": prep.region_materials[r],
                               "role": "fluid" if r in prep.fluid_regions else "solid",
                               "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "flow_nodes": int(len(self.flow.mesh.nodes)), "boundary_tags": sorted(self.mesh.boundary_edges)},
               "flow_model": prep.flow_model, "element_order": int(h.element_order), "stabilization": h.stabilization,
               "split_corner_triangles": prep.split, "corner_points_taken_from": prep.corner_points_taken_from,
               "study": {"type": "transient", "time": [vo(float(t), "time") for t in self.time],
                         "time_stepping": prep.heat_kwargs["time_stepping"], "time_integration": h.time_integration,
                         "accepted_steps": int(h.accepted_steps), "rejected_steps": int(h.rejected_steps),
                         "probe_cut_steps": int(h.probe_cut_steps)},
               "temperature_by_region": [{r: {k: vo(v, "temperature") for k, v in t.items()}
                                          for r, t in self.region_temperatures(k).items()}
                                         for k in range(len(self.time))],
               "energy": {"totals_per_depth": {k: vo(v, heat_unit) for k, v in energy["totals"].items()},
                          "balance_closure_per_depth": vo(energy["balance_closure"], heat_unit),
                          "relative_closure": energy["relative_closure"],
                          "relative_energy_balance": {
                              **(b := self.energy_balance()),
                              "largest_step_end_time": None if b["largest_step_end_time"] is None
                              else vo(b["largest_step_end_time"], "time")},
                          "largest_total_per_depth": vo(energy["largest_total"], heat_unit),
                          "intervals_per_depth": [{k: vo(v, heat_unit) for k, v in row.items()}
                                                  for row in energy["intervals"]]},
               "temperature_extremes_by_region": {
                   r: {"maximum": vo(e[0], "temperature"), "maximum_time": vo(e[1], "time"),
                       "minimum": vo(e[2], "temperature"), "minimum_time": vo(e[3], "time")}
                   for r, e in h.temperature_extremes_by_region.items()},
               "temperature_excursion": vo(float(h.temperature_excursion), "temperature"),
               "fixed_step_error_share": self.time_error(),
               "initial_prescribed_mismatch": vo(float(h.initial_prescribed_mismatch), "temperature"),
               "volumetric_flow_rate_per_depth": {t: vo(v["flow"], "volumetric_flow_rate_per_depth")
                                                  for t, v in flows.items() if t != INTERFACE},
               "prescribed_flow": flow2d.flow_rate_values(self.prescribed_flow(flows)),
               "mean_pressure": {t: vo(v["mean_pressure"], "pressure") for t, v in flows.items() if t != INTERFACE},
               "pressure_drop": vo(self.pressure_drop(flows), "pressure"),
               "mesh_dependent_mean_pressure": self.pressure_corner_values(flows),
               "backflow": {t: {"inflow_per_depth": vo(v["inflow"], "volumetric_flow_rate_per_depth"),
                                "share": v["share"]} for t, v in self.backflow(flows).items()},
               "maximum_cell_peclet_number": float(pe.max()) if len(pe) else 0.0,
               "duct_flow": None if (duct := self.duct_flow()) is None else {
                   "shape": duct["shape"], "hydraulic_diameter": vo(duct["hydraulic_diameter"], "hydraulic_diameter"),
                   "mean_speed": vo(duct["mean_speed"], "velocity"),
                   "reynolds_number": vo(duct["reynolds_number"], "reynolds_number"),
                   "laminar_limit": vo(flow2d.LAMINAR_LIMIT, "reynolds_number")}}
        # every warning the run recorded on its document (the kind's, the engine's), once each in the order recorded;
        # an acknowledged one apart, with its reason in the envelope's diagnostics
        warned = [d for d in doc.diagnostics if d.severity == "warning"]
        out["warnings"] = list(dict.fromkeys(d.code for d in warned if d.acknowledged is None))
        out["acknowledged_warnings"] = list(dict.fromkeys(d.code for d in warned if d.acknowledged is not None))
        out["save_fields"] = doc.si["results"]["save_fields"]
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
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT), metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    flow = p["flow"]
    shown = common.shown
    times = doc.si["study"]["time"]
    flows = "; ".join(f"{t} {shown(doc, f'{path}.flow.prescribed_velocity.{t}')}"
                      for t in sorted(flow["prescribed_velocity"]))
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, transient conjugate heat; steady flow first "
            f"({flow.get('model', FLOW_MODELS[0])} on the fluid regions, interface no-slip), then the temperature on "
            "every region in time (one way)\n"
            f"  prescribed velocity {flows}\n"
            f"  initial_temperature {shown(doc, f'{path}.initial_temperature')}; {len(times)} study times from "
            f"{float(times[0]):.6g} s to {float(times[-1]):.6g} s ({p.get('time_stepping', 'adaptive')} TR-BDF2 steps)\n"
            f"  temperature P{p.get('element_order', 2)}, stabilization {p.get('stabilization', 'supg')}; "
            f"element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: temperature (K) at every study time, velocity (m/s), pressure (Pa), the heat stored, brought "
            "and carried away per interval, cell Peclet number")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=120,
    validate=validate, run=run, summary=summary_text, result_types=(TransientConjugateRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a transient conjugate heat stage; use run(document)", slots=transient_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
