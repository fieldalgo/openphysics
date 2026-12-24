# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.mhd3d``: a liquid metal in a box-shaped duct, in a uniform field or through the end of a magnet, in 3D.

The document names the box, the flow rate, the walls and the field. The kind makes its own grid from the Hartmann
number (``simcase.mhd3d_grid``), gives both ends the fully developed flow of the local field (``galerkin.mhd_duct``),
solves with ``galerkin.mhd3d`` and splits the pressure drop into its developed and its three-dimensional part.

Another shape is refused: ``galerkin.mhd3d.solve_mhd_flow_3d`` takes a mesh. See docs/packages/simcase/mhd3d.md.
"""
from __future__ import annotations

import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import mhd2d, results_common
from . import mhd3d_grid as grids
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "flow.mhd3d"
RESULT_FORMAT = f"{TYPE}-result-v1"
FIELD_LAYOUT = f"{TYPE}-taylor-hood-p2p1-v1"
AXES = ("x", "y", "z")
SIDE_NAMES = tuple(sum(grids.SIDES, ()))
END_FIELD, FACTORIZATION, MEMORY = "W-MHD-END-FIELD", "W-MHD-FACTORIZATION", "W-MHD-MEMORY"
#: of |upstream - downstream|, the distance of the field at an end from its limit that raises W-MHD-END-FIELD
END_FIELD_LIMIT = 0.01
SHORT = "W-MHD-SHORT-DUCT"
#: W-MHD-SHORT-DUCT: the 3D part of the pressure drop beyond the planes is above both of these shares, of the part
#: between them and of the total; the length to add brings each end to AIM of the part between them
SHORT_SHARE, SHORT_FLOOR, SHORT_AIM = 0.05, 0.005, 0.02
#: a document's solve may take this much memory
MEMORY_LIMIT = 12.0
ELECTRIC = ("wall_sheet_conductance", "prescribed_electric_potential")
ELSEWHERE = "another shape takes a mesh of yours and galerkin.mhd3d.solve_mhd_flow_3d in Python"
COARSE = ("velocities near the walls are not grid-converged on the default grid or a coarser one: raise "
          "grid_refinement and compare before using them")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{"+TYPE+"}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def table(key):
        return [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"]}, q(f"{key}.*", key)]
    end = f"{p}.magnet_end"
    return (
        {"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
        {"pattern": f"{p}.flow_axis", "kind": "enum", "values": list(AXES), "required": True},
        q("volumetric_flow_rate", "volumetric_flow_rate", required=True),
        q("magnetic_flux_density", "magnetic_flux_density", ("SL", "TA")),
        {"pattern": end, "kind": "structural", "forms": ["OBJECT"]},
        {"pattern": f"{end}.direction", "kind": "enum", "values": list(AXES), "required": True},
        q("magnet_end.upstream", "magnetic_flux_density", required=True),
        q("magnet_end.downstream", "magnetic_flux_density", required=True),
        q("magnet_end.transition_length", "length", required=True),
        q("magnet_end.center", "length", required=True),
        {"pattern": f"{p}.inertia", "kind": "bool", "required": True},
        *table("wall_sheet_conductance"), *table("prescribed_electric_potential"),
        {"pattern": f"{p}.floating_electrodes", "kind": "structural", "forms": ["LIST"]},
        {"pattern": f"{p}.floating_electrodes[]", "kind": "structural", "forms": ["LIST"]},
        {"pattern": f"{p}.floating_electrodes[][]", "kind": "string"},
        {"pattern": f"{p}.velocity_symmetry", "kind": "structural", "forms": ["LIST"]},
        {"pattern": f"{p}.velocity_symmetry[]", "kind": "string"},
        q("grid_refinement", "grid_refinement", ("BD", "AV"), default=1.0,
          default_reason="the grid that resolves the layers for the pressure drop"),
        {"pattern": "materials.*", "kind": "override", "library": "none",
         "reads": {TYPE: ["dynamic_viscosity", "electrical_conductivity", "mass_density"]}},
        *common.common_slots("flow", True))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{TYPE} takes a 3d component; flow.mhd_duct2d takes the section of a long duct, flow.mhd2d plane flow")
    if comp.get("features"):
        return (f"geometry.components.{cname}.features",
                f"{TYPE} takes one box of liquid: a domain with a background material and no features; {ELSEWHERE}")
    for pname, p in (tree.get("physics") or {}).items() if isinstance(tree.get("physics"), dict) else ():
        for key in ELECTRIC if isinstance(p, dict) and p.get("type") == TYPE else ():
            for side, value in (p.get(key) or {}).items() if isinstance(p.get(key), dict) else ():
                if isinstance(value, dict) and "value" not in value:
                    return (f"physics.{pname}.{key}.{side}", ("a condition on a part of a side is not taken yet: a "
                            "side is taken whole, with one value"))
    return None


# ----------------------------------------------------------------------------- validation

def _note(doc, code, where, message):
    mhd2d._note(doc, code, where, message)


def _positive(value, at, code="E-DOMAIN"):
    if not float(value) > 0:
        _refuse(f"{at}: must be > 0", at, code)
    return float(value)


def _material(doc, p):
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    name = (comp.background or {}).get("material")
    if name is None:
        _refuse(f"{where}.background.material: {TYPE} needs the liquid as background material",
                f"{where}.background.material", "E-KEY-MISSING")
    material, at = (doc.si.get("materials") or {}).get(name), f"materials.{name}"
    if material is None:
        _refuse(f"{at}: the background names material {name!r}, which materials does not give", at,
                "E-MATERIAL-UNKNOWN")
    for key in ("dynamic_viscosity", "electrical_conductivity"):
        if key not in material:
            _refuse(f"{at}.{key}: required by {TYPE}", f"{at}.{key}", "E-PROPERTY-MISSING")
        if isinstance(material[key], dict):
            _refuse(f"{at}.{key}: {TYPE} takes a constant", f"{at}.{key}")
        _positive(material[key], f"{at}.{key}")
    if p["inertia"]:
        if "mass_density" not in material:
            _refuse(f"{at}.mass_density: required with \"inertia\": true", f"{at}.mass_density", "E-PROPERTY-MISSING")
        _positive(material["mass_density"], f"{at}.mass_density")
    elif "mass_density" in material:
        _refuse(f"{at}.mass_density: \"inertia\": false leaves the density out of the flow; remove one of the two",
                f"{at}.mass_density")
    return material


def _side(name, at, flow):
    if name not in SIDE_NAMES:
        _refuse(f"{at}: {name!r} is not a side of the box ({', '.join(SIDE_NAMES)})", at, "E-SELECTION-UNKNOWN")
    if name in grids.SIDES[flow]:
        _refuse(f"{at}: {name!r} is an end of the duct, where the flow is fully developed; conditions belong to the "
                "four sides along the flow", at)
    return next(a for a in range(3) if name in grids.SIDES[a])


def _field(p, path, flow):
    """The constant (3,) field or the MagnetEnd of a validated entry."""
    given = [key for key in ("magnetic_flux_density", "magnet_end") if p.get(key) is not None]
    if not given:
        _refuse(f"{path}.magnetic_flux_density: give a uniform magnetic_flux_density or a magnet_end",
                f"{path}.magnetic_flux_density", "E-KEY-MISSING")
    if len(given) == 2:
        _refuse(f"{path}.magnet_end: give magnetic_flux_density or magnet_end, not both", f"{path}.magnet_end")
    at = f"{path}.{given[0]}"
    if given[0] == "magnetic_flux_density":
        value = mhd2d._vector(p, "magnetic_flux_density", path, 3)
        if value[flow] != 0:
            _refuse(f"{at}: a part along the flow axis {AXES[flow]} is not taken: it does not brake a developed flow, "
                    f"and the ends would not be developed in it; {ELSEWHERE}", at)
        if not any(value):
            _refuse(f"{at}: without a field this is flow.stokes3d or flow.navier_stokes3d", at, "E-DOMAIN")
        return tuple(value)
    end = p["magnet_end"]
    axis = AXES.index(end["direction"])
    if axis == flow:
        _refuse(f"{at}.direction: the field of a magnet lies across the flow axis {AXES[flow]}", f"{at}.direction")
    if float(end["upstream"]) == float(end["downstream"]):
        _refuse(f"{at}.downstream: equal to upstream; give the uniform magnetic_flux_density", f"{at}.downstream")
    _positive(end["transition_length"], f"{at}.transition_length")
    return grids.MagnetEnd(axis, *(float(end[k]) for k in ("upstream", "downstream", "transition_length", "center")))


def _conditions(p, path, flow):
    """Check the names and that no side has two electric conditions; {side: the path of its condition}."""
    owner = {}

    def claim(name, at):
        _side(name, at, flow)
        if name in owner:
            _refuse(f"{at}: {name!r} is also in {owner[name]}; give each side one electric condition", at)
        owner[name] = at
    for key in ELECTRIC:
        for name in p.get(key) or {}:
            claim(name, f"{path}.{key}.{name}")
    for name, value in (p.get("wall_sheet_conductance") or {}).items():
        if not float(value) >= 0:
            at = f"{path}.wall_sheet_conductance.{name}"
            _refuse(f"{at}: must not be negative (0 S insulates)", at, "E-DOMAIN")
    for i, group in enumerate(p.get("floating_electrodes") or []):
        at = f"{path}.floating_electrodes[{i}]"
        if not group:
            _refuse(f"{at}: an empty group; list the sides of one floating conductor", at)
        for j, name in enumerate(group):
            claim(name, f"{at}[{j}]")
    return owner


def _check_symmetry(p, path, duct, owner):
    """The electric condition of each symmetry side against the field, before anything is meshed."""
    sides = list(duct.symmetry)
    for i, name in enumerate(sides):
        at = f"{path}.velocity_symmetry[{i}]"
        axis = _side(name, at, duct.flow)
        if name in sides[:i]:
            _refuse(f"{at}: {name!r} is listed twice", at)
        if any(other in sides[:i] for other in grids.SIDES[axis]):
            _refuse(f"{at}: both sides across {AXES[axis]} are symmetry sides; a duct has a wall on one of them", at)
        if name in (p.get("wall_sheet_conductance") or {}):
            _refuse(f"{at}: {name!r} is also in wall_sheet_conductance; a symmetry side is not a wall", at)
        other = next(a for a in duct.across if a != axis)
        if isinstance(duct.field, grids.MagnetEnd):
            crossed = duct.field.axis == axis
        elif duct.field[axis] != 0 and duct.field[other] != 0:
            _refuse(f"{at}: the field is oblique to {name!r}; on a symmetry side it must be normal to it or lie "
                    "along it", at)
        else:
            crossed = duct.field[axis] != 0
        if crossed and name in owner:
            _refuse(f"{owner[name]}: the field crosses the symmetry side {name!r}, so no current does; leave out its "
                    "electric condition", owner[name])
        if not crossed and name not in owner and p.get("prescribed_electric_potential"):
            _refuse(f"{at}: the symmetry side {name!r} lies along the field and has one potential, which symmetry does "
                    "not give when another side has a prescribed one: add it to prescribed_electric_potential or "
                    "floating_electrodes", at, "E-KEY-MISSING")


def _duct(doc, p, path):
    comp = doc.component
    metre = 1e-12
    low, high = (np.array([float(comp.domain[f"{a}{end}"])*metre for a in AXES]) for end in ("min", "max"))
    flow = AXES.index(p["flow_axis"])
    return grids.Duct(flow, low, high, tuple(p.get("velocity_symmetry") or ()), _field(p, path, flow))


def _check_lengths(doc, duct, path):
    f, h = duct.flow, duct.half(duct.along_field())
    first, last = grids.inner_planes(duct)
    if last-first < 2*h*(1-1e-9):
        at = f"geometry.components.{doc.component.name}.domain"
        _refuse(f"{at}: the duct is {duct.high[f]-duct.low[f]:.4g} m long along {AXES[f]}, less than four times half "
                f"its extent along the field ({h:.4g} m)", at)
    end = duct.field
    if not isinstance(end, grids.MagnetEnd):
        return
    at = f"{path}.magnet_end"
    if h > end.transition*(1+1e-9):
        _refuse(f"{at}.transition_length: {end.transition:.4g} m is shorter than half the duct's extent along the "
                f"field, {h:.4g} m: the field that is free of curl and divergence is not smooth in the duct then",
                f"{at}.transition_length")
    if not first < end.center < last:
        _refuse(f"{at}.center: {end.center:.4g} m is not between the planes {first:.4g} and {last:.4g} m, half the "
                "duct's extent along the field inside each end", f"{at}.center")
    change = abs(end.downstream-end.upstream)
    for place, limit in ((duct.low[f], end.upstream), (duct.high[f], end.downstream)):
        off = abs(end.profile(place-end.center)-limit)/change
        if off > END_FIELD_LIMIT:
            _note(doc, END_FIELD, f"{at}.center", f"at the end {AXES[f]} = {place:.4g} m the field is still "
                  f"{100*off:.3g} % of its change away from its limit, but the flow there is taken as fully developed: "
                  "lengthen the duct")


def estimate(unknowns):
    """(GB, s) of one factorization by the sizes measured with galerkin.mhd3d, the memory on the safe side."""
    return 0.3+12.4*(unknowns/2.86e5)**1.15, 45*(unknowns/1e5)**2


def _check_size(duct, unknowns, path):
    from galerkin.mhd3d import MAX_UNKNOWNS
    gb, _seconds = estimate(unknowns)
    if unknowns <= MAX_UNKNOWNS and gb <= MEMORY_LIMIT:
        return
    out = []
    if len(duct.symmetry) < 2:
        out.append("model a half or a quarter of the duct with velocity_symmetry")
    if not isinstance(duct.field, grids.MagnetEnd):
        out.append("take flow.mhd_duct2d, which solves the developed flow of a uniform field on the section alone")
    elif len(duct.symmetry) < 2:
        out.append("where the field is uniform take flow.mhd_duct2d for the fully developed flow")
    _refuse(f"{path}: the grid of this duct has about {unknowns:,} unknowns and needs about {gb:.3g} GB; the limits "
            f"are {MAX_UNKNOWNS:,} and {MEMORY_LIMIT:g} GB. "+("; or ".join(out) if out else "lower grid_refinement"),
            path, "E-MESH-COUNT")


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    comp = doc.component
    if comp.features:
        at = f"geometry.components.{comp.name}.features"
        _refuse(f"{at}: {TYPE} takes one box of liquid without features; {ELSEWHERE}", at)
    for key in doc.data.get("mesh") or {}:
        _refuse(f"mesh.{key}: {TYPE} makes its own grid from the Hartmann number, with flat cells at the walls that "
                "the meshers cannot make; grid_refinement of the physics entry changes it", f"mesh.{key}")
    material = _material(doc, p)
    duct = _duct(doc, p, path)
    owner = _conditions(p, path, duct.flow)
    _check_symmetry(p, path, duct, owner)
    if float(p["volumetric_flow_rate"]) == 0:
        _refuse(f"{path}.volumetric_flow_rate: must not be 0", f"{path}.volumetric_flow_rate", "E-DOMAIN")
    refinement = float(p.get("grid_refinement") or 1.0)
    if not 0.5 <= refinement <= 3:
        _refuse(f"{path}.grid_refinement: must be from 0.5 to 3", f"{path}.grid_refinement", "E-DOMAIN")
    _check_lengths(doc, duct, path)
    grid = grids.lines(duct, float(material["dynamic_viscosity"]), float(material["electrical_conductivity"]),
                       refinement)
    _check_size(duct, grids.unknown_count(grid), path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- the solve

@dataclass
class Case:
    """Everything between a document and the engine, in SI."""

    duct: grids.Duct
    mesh: object
    section: grids.Section
    arguments: dict
    developed: dict                   # {place along the flow: the duct solver's result} at the ends with a profile
    split: int


def case(doc) -> Case:
    """The mesh and the keyword arguments of ``galerkin.mhd3d.solve_mhd_flow_3d`` for a document."""
    from galerkin import QuadraticMesh3D

    from .flow3d import split_corner_tetrahedra
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    material, duct = _material(doc, p), _duct(doc, p, path)
    mu, sigma = float(material["dynamic_viscosity"]), float(material["electrical_conductivity"])
    grid = grids.lines(duct, mu, sigma, float(p.get("grid_refinement") or 1.0))
    ends, rate = grids.SIDES[duct.flow], float(p["volumetric_flow_rate"])
    walls = [s for a in duct.across for s in grids.SIDES[a] if s not in duct.symmetry]
    closed = [*ends] if not p["inertia"] else [ends[0] if rate > 0 else ends[1]]
    mesh, split = split_corner_tetrahedra(grids.box(grid, doc.component.background["material"]), [*closed, *walls])
    electric = {key: {s: float(v) for s, v in p[key].items()} for key in ELECTRIC if p.get(key)}
    if p.get("floating_electrodes"):
        electric["floating_electrodes"] = tuple(tuple(group) for group in p["floating_electrodes"])
    section = grids.Section(duct, grid, mu, sigma, electric, rate)
    quadratic, velocity, developed = QuadraticMesh3D(mesh), {}, {}
    for side in closed:
        place = float((duct.low if side == ends[0] else duct.high)[duct.flow])
        developed[place] = section.solve(place)
        flow = grids.face_flow(quadratic, side, section.velocity(developed[place]), duct.flow)
        velocity[side] = section.velocity(developed[place], rate/flow)
    velocity.update(dict.fromkeys(walls, (0.0, 0.0, 0.0)))
    arguments = dict(mass_density=float(material["mass_density"]) if p["inertia"] else 0.0, dynamic_viscosity=mu,
                     electrical_conductivity=sigma, prescribed_velocity=velocity,
                     magnetic_flux_density=duct.field_at if isinstance(duct.field, grids.MagnetEnd) else duct.field,
                     **electric)
    if duct.symmetry:
        arguments["velocity_symmetry"] = duct.symmetry
    return Case(duct, mesh, section, arguments, developed, split)


def _diagnose(doc, path, caught, engine, refinement):
    for w in caught:
        m = w.message
        if isinstance(m, engine.MhdLayerWarning):
            text = str(m).split(": the flow")[0]
            need = float(text.split("fewer than ")[1].split()[0])/float(text.split(" has ")[1].split()[0])
            more = 1.0 if refinement < 1 else np.ceil(10*refinement*need)/10
            _note(doc, mhd2d.LAYER_CODES[m.layer], path, f"{text}; set grid_refinement to {more:g} or more")
        elif isinstance(m, engine.MhdFactorizationWarning):
            _note(doc, FACTORIZATION, path, str(m))
        elif isinstance(m, engine.MhdSizeWarning):
            _note(doc, MEMORY, path, str(m))
        elif isinstance(m, engine.MhdWallWarning):
            _note(doc, mhd2d.WALL, f"{path}.wall_sheet_conductance.{m.tag}", str(m))
        elif isinstance(m, (DeprecationWarning, PendingDeprecationWarning, FutureWarning, ResourceWarning)):
            warnings.warn_explicit(m, w.category, w.filename, w.lineno)
        else:
            _note(doc, mhd2d.ENGINE, path, str(m))


def run(doc, verbose=True):
    from galerkin import mhd3d as engine
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    doc = doc.copy()
    _name, p, path = common.entry(doc)
    start = time.perf_counter()
    made = case(doc)
    unknowns = grids.unknown_count([np.unique(made.mesh.nodes[_grid_nodes(made)][:, a]) for a in range(3)])
    if verbose:
        gb, seconds = estimate(unknowns)
        print(f"{TYPE}: about {unknowns:,} unknowns, {gb:.2g} GB and {seconds:.2g} s"
              f"{' per step' if p['inertia'] else ''}", flush=True)
    meshed = time.perf_counter()
    solved = refused = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = engine.solve_mhd_flow_3d(made.mesh, **made.arguments)
        except (engine.MhdConvergenceError, ValueError) as exc:
            refused = exc
    _diagnose(doc, path, caught, engine, float(p.get("grid_refinement") or 1.0))
    if isinstance(refused, engine.MhdConvergenceError):
        _refuse(f"{path}: {refused} ({len(refused.history)} steps)", path, "E-DOMAIN")
    if refused is not None:
        common.solver_refusal(refused, path)
    first, last = grids.inner_planes(made.duct)
    drop = (grids.mean_pressure(made.mesh, solved.pressure, made.duct.flow, first)
            - grids.mean_pressure(made.mesh, solved.pressure, made.duct.flow, last))
    result = Mhd3DRunResult(doc, made, solved, unknowns, drop, made.section.gradient_between(first, last),
                            {"mesh": meshed-start, "solve": time.perf_counter()-meshed}, [])
    result.beyond = result.beyond_the_planes()
    result.caution()
    result.flag_short_duct()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _grid_nodes(made):
    """The vertices of the grid without the centres of split tetrahedra, which come last."""
    return slice(0, made.mesh.num_nodes-made.split)


# ----------------------------------------------------------------------------- results

@dataclass
class Mhd3DRunResult:
    """A ``flow.mhd3d`` result in SI: ``solved`` is the engine's. ``pressure_drop`` is between the planes half the
    duct's extent along the field inside each end, ``developed_pressure_drop`` the part of the developed flow."""

    doc: Document
    case: Case
    solved: object
    unknowns: int
    pressure_drop: float
    developed_pressure_drop: float
    timings: dict
    log: list
    beyond: tuple = ()                # (Pa, decay length in m) at the lower and the upper end

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    physics_type = TYPE

    @property
    def mesh(self):
        return self.case.mesh

    @property
    def solver_arguments(self) -> dict:
        return self.case.arguments

    def full_factor(self, side=None) -> int:
        """How many times the modelled part the full duct is; for a wall ``side``, the same of that wall."""
        axes = [a for a in range(3) for s in grids.SIDES[a] if s in self.case.duct.symmetry]
        return 2**sum(side is None or side not in grids.SIDES[a] for a in axes)

    def numbers(self) -> dict:
        """Of the full duct: Hartmann number on H, half its extent along the field, in the largest field; mean velocity;
        Reynolds number on the hydraulic diameter and interaction number on H (None without inertia)."""
        duct, k = self.case.duct, self.solver_arguments
        h, (a, b) = duct.half(duct.along_field()), (duct.half(c) for c in duct.across)
        field = duct.largest_field()
        mu, sigma, rho = (k[q] for q in ("dynamic_viscosity", "electrical_conductivity", "mass_density"))
        mean = self.flow_rate*self.full_factor()/(4*a*b)
        diameter = 4*a*b/(a+b)
        return {"hartmann_number": float(field*h*np.sqrt(sigma/mu)), "mean_axial_velocity": float(mean),
                "hydraulic_diameter": float(diameter),
                "reynolds_number": float(rho*abs(mean)*diameter/mu) if rho else None,
                "interaction_number": float(sigma*field**2*h/(rho*abs(mean))) if rho else None}

    @property
    def flow_rate(self) -> float:
        return float(common.entry(self.doc)[1]["volumetric_flow_rate"])

    @property
    def three_dimensional_pressure_drop(self) -> float:
        """The part of ``pressure_drop`` above that of the developed flow, between the same two planes."""
        return self.pressure_drop-self.developed_pressure_drop

    def beyond_the_planes(self) -> tuple:
        """((Pa, m), (Pa, m)) at the lower and the upper end: about how much of the 3D part of the pressure drop lies
        beyond the inner plane, and the length over which it decays."""
        duct, k = self.case.duct, self.solver_arguments
        lengths = grids.decay_lengths(duct, k["dynamic_viscosity"], k["electrical_conductivity"], k["mass_density"],
                                      self.flow_rate, self.numbers()["mean_axial_velocity"])
        excess = grids.excess_gradients(duct, self.mesh, self.solved.pressure, self.case.section)
        return tuple((abs(g)*length, length) for g, length in zip(excess, lengths, strict=True))

    @property
    def pressure_drop_beyond(self) -> float:
        return float(sum(pressure for pressure, _length in self.beyond))

    def flag_short_duct(self):
        """``W-MHD-SHORT-DUCT``, with the length to add at each end: where the pressure gradient at an inner plane shows
        a tail of the 3D part, or where an end lies nearer to the magnet's end than its transition length and the larger
        half width, which the gradient behind the magnet does not show. Not in a uniform field: there the flow is the
        developed one all along, and what is left of a 3D part is the error of a coarse grid."""
        if not isinstance(self.case.duct.field, grids.MagnetEnd):
            return
        part, total = abs(self.three_dimensional_pressure_drop), abs(self.pressure_drop)
        missing, duct = self.pressure_drop_beyond, self.case.duct
        end, width = duct.field, max(duct.half(a) for a in duct.across)
        room = end.center-duct.low[duct.flow], duct.high[duct.flow]-end.center
        near = [bool(r < (end.transition+width)*(1-1e-9)) for r in room]
        tail = missing > SHORT_SHARE*part and missing > SHORT_FLOOR*total
        if not tail and not any(near):
            return
        aim = SHORT_AIM*part or SHORT_AIM*SHORT_FLOOR/SHORT_SHARE*total
        more = []
        for side, r, (pressure, length) in zip(grids.SIDES[duct.flow], room, self.beyond, strict=True):
            add = max(length*np.log(pressure/aim) if pressure > aim else 0.0, end.transition+2*width-r)
            if add > 0:
                more.append(f"{add:.2g} m at {side}")
        size = (f": the reported one may be up to about {1+missing/part:.2g} times too small" if missing > 0.5*part > 0
                else f", {100*missing/part:.0f} % of what is reported" if part else "")
        why = [f"at its ends the flow is not yet the developed one, and up to about {missing:.3g} Pa of the 3D part of "
               f"the pressure drop lies beyond the planes{size}"]*tail
        why += ["its end cuts off the currents that return "+" and ".join(
            where for where, close in zip(("before", "behind"), near, strict=True) if close)
            + " the change of the field, which makes the 3D part of the pressure drop too small"]*any(near)
        _note(self.doc, SHORT, f"geometry.components.{self.doc.component.name}.domain",
              f"the duct is too short: {'; and '.join(why)}. Lengthen the duct by about {' and '.join(more)}")

    def caution(self):
        """``W-MHD-TURBULENT``, as ``flow.mhd_duct2d`` gives it."""
        n = self.numbers()
        if n["reynolds_number"] is None:
            return
        duct = self.case.duct
        hartmann = n["hartmann_number"]*n["hydraulic_diameter"]/duct.half(duct.along_field())
        if n["reynolds_number"] > max(mhd2d.REYNOLDS_LIMIT, mhd2d.REYNOLDS_PER_HARTMANN_LIMIT*hartmann):
            _note(self.doc, mhd2d.TURBULENT, common.entry(self.doc)[2], "laminar flow is not certain above a Reynolds "
                  f"number of about {mhd2d.REYNOLDS_LIMIT:g} or Re/Ha of about {mhd2d.REYNOLDS_PER_HARTMANN_LIMIT:g}; "
                  f"this duct has {n['reynolds_number']:.4g} and {n['reynolds_number']/hartmann:.4g}, both on its "
                  "hydraulic diameter")

    def arrays(self) -> dict:
        s, linear = self.solved, self.mesh
        out = {"node_coordinates": np.asarray(linear.nodes, dtype=float),
               "tetrahedra": np.asarray(linear.tets, dtype=np.int64),
               "edges": np.asarray(s.edges, dtype=np.int64), "velocity": np.asarray(s.velocity),
               "pressure": np.asarray(s.pressure), "current_density": np.asarray(s.current_density),
               "electric_potential": np.asarray(s.electric_potential)}
        sheets = s.wall_sheet_current_density
        if sheets:
            out["wall_faces"] = np.concatenate([np.asarray(linear.tagged_faces[t], dtype=np.int64) for t in sheets])
            out["wall_sheet_current_density"] = np.concatenate([np.asarray(v) for v in sheets.values()])
        return out

    def field_specs(self) -> dict:
        p2, xyz, a = "p2_nodes_then_edge_midpoints", ["x", "y", "z"], self.arrays()
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "components": xyz},
                 "tetrahedra": {"quantity": None, "location": "tetrahedron_connectivity"},
                 "edges": {"quantity": None, "location": "edge_connectivity"},
                 "velocity": {"quantity": "velocity", "location": p2, "components": xyz},
                 "pressure": {"quantity": "pressure", "location": "nodes"},
                 "current_density": {"quantity": "current_density", "location": "tetrahedra", "components": xyz},
                 "electric_potential": {"quantity": "electric_potential", "location": "tetrahedra"},
                 "wall_faces": {"quantity": None, "location": "face_connectivity"},
                 "wall_sheet_current_density": {"quantity": "wall_sheet_current_density", "location": "wall_faces",
                                                "components": xyz}}
        return {name: {**specs[name], "shape": list(a[name].shape)} for name in a}

    def result_lines(self) -> list:
        s, n, full = self.solved, self.numbers(), self.full_factor()
        first, last = grids.inner_planes(self.case.duct)
        axis = AXES[self.case.duct.flow]
        developed = self.developed_pressure_drop
        lines = [(f"grid: {len(self.mesh.tets)} tetrahedra, {self.unknowns} unknowns; Hartmann number "
                  f"{n['hartmann_number']:.6g}, mean velocity {n['mean_axial_velocity']:.6g} m/s")]
        if n["reynolds_number"] is not None:
            lines.append(f"Reynolds number {n['reynolds_number']:.6g}, "
                         f"interaction number {n['interaction_number']:.6g}")
        lines += [(f"pressure drop from {axis} = {first:.6g} to {last:.6g} m: {self.pressure_drop:.8g} Pa, of it fully "
                   f"developed {developed:.8g} Pa and the 3D part between these planes "
                   f"{self.three_dimensional_pressure_drop:.6g} Pa; of the 3D part about "
                   f"{self.pressure_drop_beyond:.2g} Pa more lies beyond them"),
                  (f"modelled part: viscous {s.viscous_dissipation:.6g} W, Joule {s.joule_power:.6g} W, walls "
                   f"{s.wall_joule_power:.6g} W, from the electrodes {s.inward_electric_power:.6g} W; the full duct is "
                   f"{full} times this; relative imbalance {s.power_imbalance:.2g}"),
                  f"solved by {s.factorization} in {s.iteration_count} step(s)"]
        if self.refinement <= 1:
            lines.append(COARSE)
        return lines+[f"{d.code} {d.path}: {d.message}" for d in self.doc.diagnostics if d.code.startswith("W-MHD")]

    @property
    def refinement(self) -> float:
        return float(common.entry(self.doc)[1].get("grid_refinement") or 1.0)

    def summary(self) -> dict:
        vo = results_common.value_object
        doc, s, n = self.doc, self.solved, self.numbers()
        name, p, _path = common.entry(doc)
        first, last = grids.inner_planes(self.case.duct)
        gb, seconds = estimate(self.unknowns)

        def extensive(factor):
            currents = {}
            for label, value in s.reaction_current.items():
                sides = [label] if isinstance(label, str) else list(label)
                if factor == 1 or not any(side in self.case.duct.symmetry for side in sides):
                    times = 1 if factor == 1 else self.full_factor(sides[0])
                    currents["+".join(sides)] = vo(times*float(value), "reaction_current")
            return {"volumetric_flow_rate": vo(factor*self.flow_rate, "volumetric_flow_rate"),
                    **{key: vo(factor*float(getattr(s, key)), key) for key in (
                        "viscous_dissipation", "joule_power", "wall_joule_power", "inward_electric_power")},
                    "reaction_current": currents}
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()), "coordinate_system": "cartesian",
               "flow_axis": p["flow_axis"], "inertia": bool(p["inertia"]),
               "mesh": {"nodes": len(self.mesh.nodes), "tetrahedra": len(self.mesh.tets), "edges": len(s.edges),
                        "unknowns": self.unknowns, "grid_refinement": self.refinement,
                        "split_corner_tetrahedra": self.case.split, "boundary_tags": sorted(self.mesh.tagged_faces)},
               "estimate": {"memory_gigabytes": gb, "seconds_per_step": seconds},
               "hartmann_number": vo(n["hartmann_number"], "hartmann_number"),
               "mean_axial_velocity": vo(n["mean_axial_velocity"], "mean_axial_velocity"),
               "hydraulic_diameter": vo(n["hydraulic_diameter"], "hydraulic_diameter"),
               "reynolds_number": None if n["reynolds_number"] is None else vo(n["reynolds_number"], "reynolds_number"),
               "interaction_number": n["interaction_number"],
               "pressure_drop": {"from": vo(first, "length"), "to": vo(last, "length"),
                                 "total": vo(self.pressure_drop, "pressure"),
                                 "developed": vo(self.developed_pressure_drop, "pressure"),
                                 "three_dimensional": vo(self.three_dimensional_pressure_drop, "pressure"),
                                 "three_dimensional_beyond": vo(self.pressure_drop_beyond, "pressure")},
               "modelled_part": extensive(1), "full_duct": {"times_modelled": self.full_factor(),
                                                            **extensive(self.full_factor())},
               "hartmann_layer_cells": {k: float(v) for k, v in s.hartmann_layer_cells.items()},
               "side_layer_cells": {k: float(v) for k, v in s.side_layer_cells.items()},
               "relative_charge_imbalance": float(s.charge_imbalance),
               "relative_power_imbalance": float(s.power_imbalance),
               "factorization": s.factorization, "iteration_count": int(s.iteration_count),
               "newton_residuals": [float(r) for r in s.newton_residuals],
               "notes": ([COARSE] if self.refinement <= 1 else [])+(
                   [("an electrode covers a whole side: the developed part takes every section by itself, without the "
                     "current that the electrode carries along the duct")] if self._electrodes() else []),
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def _electrodes(self):
        p = common.entry(self.doc)[1]
        named = [*(p.get("prescribed_electric_potential") or {}),
                 *(side for group in p.get("floating_electrodes") or [] for side in group)]
        return any(side not in self.case.duct.symmetry for side in named)

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        return mhd2d.MhdRunResult.save(self, outdir)


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             (f"  physics {name}: {TYPE}, liquid metal in a box-shaped duct along {p['flow_axis']}, steady, laminar, "
              f"{'with' if p['inertia'] else 'without'} inertia"),
             f"  volumetric_flow_rate {shown(doc, f'{path}.volumetric_flow_rate')} (of the modelled part)"]
    if p.get("magnet_end"):
        at = f"{path}.magnet_end"
        lines.append(f"  magnet's end: B{p['magnet_end']['direction']} from {shown(doc, at+'.upstream')} to "
                     f"{shown(doc, at+'.downstream')} at {shown(doc, at+'.center')}, transition length "
                     f"{shown(doc, at+'.transition_length')}")
    else:
        lines.append(f"  magnetic_flux_density {shown(doc, f'{path}.magnetic_flux_density')} (uniform)")
    for key in ELECTRIC:
        if p.get(key):
            lines.append(f"  {key}: "+", ".join(f"{t} {shown(doc, f'{path}.{key}.{t}')}" for t in p[key]))
    if p.get("floating_electrodes"):
        lines.append("  floating conductors: "+"; ".join("+".join(g) for g in p["floating_electrodes"]))
    if p.get("velocity_symmetry"):
        lines.append("  symmetry sides: "+", ".join(p["velocity_symmetry"]))
    material, duct = _material(doc, p), _duct(doc, p, path)
    grid = grids.lines(duct, float(material["dynamic_viscosity"]), float(material["electrical_conductivity"]),
                       float(p.get("grid_refinement") or 1.0))
    unknowns = grids.unknown_count(grid)
    gb, seconds = estimate(unknowns)
    lines.append(f"  own grid of {' x '.join(str(len(line)-1) for line in grid)} boxes, about {unknowns:,} unknowns, "
                 f"{gb:.2g} GB, {seconds:.2g} s{' per step' if p['inertia'] else ''}; other sides are insulating walls")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="mhd3d", types=frozenset({TYPE}), precedence=94, validate=validate, run=run, summary=summary_text,
    result_types=(Mhd3DRunResult,), fresh_output=True, slots=_slots(),
    stage_refusal=f"{{stage}} is an EM 2D stage; use run(document) for {TYPE}", forms_03=frozenset({"v1"}),
    refuse_03=_refuse_03, geometry_3d=True))
