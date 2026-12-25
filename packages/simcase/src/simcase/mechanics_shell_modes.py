# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Natural frequencies and linear buckling of plates and shells on a rectangle document (format 0.3).

- ``mechanics.plate_modes2d`` and ``mechanics.shell_modes3d``: the lowest frequencies of the unloaded structure
  (``galerkin.plate_shell_modes``).
- ``mechanics.plate_buckling2d``: the load factors of a uniform in-plane force ``membrane_force_per_width``, and
  ``mechanics.shell_buckling3d``: those of the static loads (``galerkin.plate_shell_buckling``).

The rectangle, the section, the supports and the loads are read and checked by ``simcase.mechanics_shell``, exactly
as for ``mechanics.plate2d`` and ``mechanics.shell3d``. The plates' grid alternates its cell diagonals, so that the
two signs of a shear give one load. See ``docs/packages/simcase/mechanics_shell_modes.md``.
"""

from __future__ import annotations

import time
from types import SimpleNamespace

import numpy as np

from . import _layer_shear_check, _shell_mesh_check, mechanics_shell as shell, prestress_notes
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PLATE_MODES = "mechanics.plate_modes2d"
PLATE_BUCKLING = "mechanics.plate_buckling2d"
SHELL_MODES = "mechanics.shell_modes3d"
SHELL_BUCKLING = "mechanics.shell_buckling3d"
TYPES = (PLATE_MODES, PLATE_BUCKLING, SHELL_MODES, SHELL_BUCKLING)
PLATES = (PLATE_MODES, PLATE_BUCKLING)
MODES = (PLATE_MODES, SHELL_MODES)
KIND_NAME = "mechanics_shell_modes"
RESULT_FORMATS = {kind: f"{kind}-result-v1" for kind in TYPES}
FIELD_LAYOUTS = {PLATE_MODES: "plate-modes2d-p2-tri-v1", PLATE_BUCKLING: "plate-buckling2d-p2-tri-v1",
                 SHELL_MODES: "shell-modes3d-p2-facet-v1", SHELL_BUCKLING: "shell-buckling3d-p2-facet-v1"}
MAX_MODES = 100
#: the most triangles one document solves (the factored eigenproblem of a shell takes far more memory than a plate's)
MAX_TRIANGLES = {PLATE_MODES: 65_000, PLATE_BUCKLING: 65_000, SHELL_MODES: 20_000, SHELL_BUCKLING: 20_000}
SECTION = ("youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor", "layers")
PLATE_KEYS = ("type", *SECTION, "supports", "membrane_supports", "mode_count")
SHELL_KEYS = ("type", *SECTION, "surface", "material_axis", "held", "mode_count")
SHELL_LOADS = ("gauge_pressure", "traction", "point_forces", "line_force_density")
ENTRY_KEYS = {PLATE_MODES: frozenset({*PLATE_KEYS, "mass_density"}),
              PLATE_BUCKLING: frozenset({*PLATE_KEYS, "membrane_force_per_width"}),
              SHELL_MODES: frozenset({*SHELL_KEYS, "mass_density"}),
              SHELL_BUCKLING: frozenset({*SHELL_KEYS, *SHELL_LOADS, "pressure_load", "prestress_held"})}
#: result array -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    **{key: shell.FIELDS[key] for key in ("node_coordinates", "triangles", "edges", "membrane_force_per_width",
                                          "frame_transform")},
    "frequency": ("frequency", "modes", None),
    "mode_displacement": ("mode_displacement", "modes_p2_nodes", None),
    "mode_rotation": ("mode_rotation", "modes_p2_nodes", None),
    "modal_mass": ("modal_mass", "modes", None),
    "load_factor": ("load_factor", "modes", None),
    "buckling_displacement": ("buckling_displacement", "modes_p2_nodes", None),
    "buckling_rotation": ("buckling_rotation", "modes_p2_nodes", None),
    "relative_residual": ("relative_residual", "modes", None),
}
LOAD_FACTOR_SCOPE = "each load factor multiplies every load of the document together"
BUCKLING_SCOPE = ("linear buckling of the perfect shape: nothing after the first buckling is solved, a higher load "
                  "factor is another solution of the same linear problem and not a later event, and imperfections can "
                  "make the real structure buckle at a much lower load")
BUCKLING_SHORT = "linear buckling of the perfect shape; nothing after the first buckling is solved"
LOAD_ON_SUPPORT = "W-LOAD-ON-SUPPORT"
PRESSURE_NOTE = ("the pressure keeps its direction as the shell buckles; a pressure that follows the surface can "
                 "buckle it earlier (a long cylinder at 3/4 of the factor found here)")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}", p["type"]


# ----------------------------------------------------------------------------- reading

def _slots(kind):
    """The static type's slots of the keys this type shares with it, and the type's own."""
    p = "physics.*{" + kind + "}"
    static = "physics.*{" + (shell.PLATE if kind in PLATES else shell.SHELL) + "}."
    own = ENTRY_KEYS[kind]

    def slot(key, **row):
        return {"pattern": f"{p}.{key}", **row}

    def quantity(key, name, *forms, **extra):
        return slot(key, kind="quantity", quantity=name, forms=list(forms), **extra)

    def refused(message, *keys):
        return [slot(key, kind="refused", code="E-CONTRACT", message=message) for key in keys]

    out = [slot("type", kind="enum", values=[kind], required=True)]
    for row in shell.all_slots():
        key = row["pattern"].removeprefix(static)
        if key != row["pattern"] and key != "type" and row["kind"] != "refused" \
                and key.split(".")[0].split("[")[0] in own:
            if key.startswith("held.*."):            # an eigenvalue has no displacement to give a side a value of
                row = {"kind": "refused", "code": "E-CONTRACT", "message":
                       f"{kind} holds components at zero, as a list of their names; the values of an edge belong to "
                       f"{shell.SHELL}"}
            out.append({**row, "pattern": f"{p}.{key}"})
    out.append(quantity("mode_count", "mode_count", "BC", required=True))
    temperatures = ("temperature_change", "temperature_gradient")
    if kind in MODES:
        out.append(slot("mass_density", kind="material_property", quantity="mass_density", forms=["QS", "AV"]))
        out += refused(f"{kind} solves the frequencies of the unloaded structure; a load's effect on them is not "
                       "solved",
                       *SHELL_LOADS, *temperatures, "membrane_force_per_width", "pressure_load", "prestress_held")
    else:
        out += refused(f"{kind} solves static buckling, which has no inertia; mass_density belongs to "
                       f"{PLATE_MODES if kind in PLATES else SHELL_MODES}", "mass_density")
        out += refused(f"{kind} has no thermal loads in this release", *temperatures)
    if kind == PLATE_BUCKLING:
        out.append(quantity("membrane_force_per_width", "membrane_force_per_width", "SL", required=True))
        out += refused(f"a plate buckles under its in-plane force: give membrane_force_per_width [N_xx, N_yy, N_xy]; "
                       f"a structure loaded by pressure or point forces is a {SHELL_BUCKLING}",
                       *SHELL_LOADS, "pressure_load", "prestress_held")
    if kind == SHELL_BUCKLING:
        out += [slot("line_force_density", kind="structural", forms=["OBJECT"]),
                quantity("line_force_density.*", "line_force_density", "SL"),
                slot("pressure_load", kind="enum", values=["fixed_direction"]),
                slot("prestress_held", kind="structural", forms=["OBJECT"]),
                slot("prestress_held.*", kind="structural", forms=["LIST"]),
                slot("prestress_held.*[]", kind="enum", values=[*shell.SHELL_COMPONENTS, "clamped"])]
        out += refused(f"{kind} solves the membrane force from the loads; {PLATE_BUCKLING} takes it",
                       "membrane_force_per_width")
    if kind in PLATES:
        out += refused(f"{kind} takes a plate in its rectangle with supports (and membrane_supports); this key belongs "
                       f"to {SHELL_MODES if kind in MODES else SHELL_BUCKLING}", "surface", "held", "material_axis")
    else:
        out += refused(f"{kind} holds global components per side (held)", "supports", "membrane_supports")
    out += refused(f"{kind} uses galerkin's plate and shell elements; element_order is not taken", "element_order")
    out += refused(f"{kind} holds components at zero; a prescribed displacement is not supported",
                   "prescribed_displacement")
    out += refused(f"{kind} takes no body force", "body_force_density")
    out += refused(f"{kind} takes no driving frequency", "frequency")
    return out


def all_slots():
    """The physics slots of the four types and the document entries they share (``simcase.slots``), data only."""
    out = [row for kind in TYPES for row in _slots(kind)]
    elastic = ["youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none",
                "reads": {t: elastic + (["mass_density"] if t in MODES else []) for t in TYPES}})
    out += [row for row in shell.all_slots() if row["kind"] == "override" and row["pattern"] != "materials.*"]
    return tuple(out)


def validate_shell_modes(doc) -> None:
    if doc.si is None:
        _refuse("the plate and shell modes and buckling types read format 0.3 documents only "
                "(\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    kind = shell.check_entry(doc, ENTRY_KEYS, *PLATES)
    shell.check_results(doc, kind)
    name, p, path, _ = _entry(doc)
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    if 2 * nx * ny > MAX_TRIANGLES[kind]:
        _refuse(f"mesh.subdivision_count: {2 * nx * ny} triangles; {kind} factors the whole structure and solves at "
                f"most {MAX_TRIANGLES[kind]}", "mesh.subdivision_count", "E-DOMAIN")
    if not 1 <= int(p["mode_count"]) <= MAX_MODES:
        _refuse(f"give a whole number from 1 to {MAX_MODES}", f"{path}.mode_count", "E-DOMAIN")
    if kind in MODES:
        _check_density(doc, p, path, kind)
    elif kind == PLATE_BUCKLING:
        if len(p["membrane_force_per_width"]) != 3:
            _refuse("give [N_xx, N_yy, N_xy], tension positive", f"{path}.membrane_force_per_width")
    else:
        _check_shell_loads(doc, p, path)
    shell.check_study(doc, kind)
    if kind == SHELL_BUCKLING:
        _warn_holds(doc, p)


def _check_density(doc, p, path, kind):
    if not p.get("layers"):
        if "mass_density" not in p:
            _refuse(f"an isotropic {kind} needs mass_density (or give layers)", f"{path}.mass_density",
                    "E-KEY-MISSING")
        if not p["mass_density"] > 0:
            _refuse("must be positive", f"{path}.mass_density", "E-DOMAIN")
        return
    if "mass_density" in p:
        _refuse("a laminate takes each ply's mass_density from materials.<m>; remove it here", f"{path}.mass_density")
    for layer in p["layers"]:
        where = f"materials.{layer['material']}.mass_density"
        density = doc.si["materials"][layer["material"]].get("mass_density")
        if density is None:
            _refuse("natural frequencies need the mass_density of every ply", where, "E-PROPERTY-MISSING")
        if not density > 0:
            _refuse("must be positive", where, "E-DOMAIN")


def _check_shell_loads(doc, p, path):
    if not any(key in p for key in SHELL_LOADS):
        _refuse(f"a buckling document needs a load: give {', '.join(SHELL_LOADS[:-1])} or {SHELL_LOADS[-1]}; each load "
                "factor multiplies them all", path, "E-KEY-MISSING")
    if "gauge_pressure" in p and "pressure_load" not in p:
        _refuse('write "pressure_load": "fixed_direction" with a gauge_pressure: ' + PRESSURE_NOTE,
                f"{path}.pressure_load", "E-KEY-MISSING")
    if "pressure_load" in p and "gauge_pressure" not in p:
        _refuse("pressure_load needs a gauge_pressure", f"{path}.pressure_load")
    for side, force in (p.get("line_force_density") or {}).items():
        if side not in shell.SIDES:
            _refuse(f"a rectangle has the sides {list(shell.SIDES)}", f"{path}.line_force_density.{side}",
                    "E-SELECTION-UNKNOWN")
        if len(force) != 3:
            _refuse("give [x, y, z], a force per length of the side", f"{path}.line_force_density.{side}")
    shell.check_held(doc, p, path, "prestress_held")


def _held_components(holds, closed):
    """{side: set of components} of a document's ``held`` or ``prestress_held``; bottom and top of a closed surface are
    one line, the seam, and hold what either names."""
    out = {side: set(shell.SHELL_COMPONENTS if list(comps) == ["clamped"] else comps) for side, comps in holds.items()}
    if closed:
        seam = out.get("bottom", set()) | out.get("top", set())
        out.update(bottom=seam, top=seam)
    return out


def _warn_holds(doc, p):
    """Warn of holds of the static solution that buckling releases, and of edge forces on held components."""
    closed = shell.surface_ranges(doc)[2]
    held = _held_components(p["held"], closed)
    static = _held_components(p["prestress_held"], closed) if "prestress_held" in p else held

    def words(chosen):
        return {side: [c for c in shell.SHELL_COMPONENTS if c in comps] for side, comps in chosen.items() if comps}

    name = _entry(doc)[0]
    prestress_notes.warn_released(doc, name, "prestress_held", "held", words(
        {side: comps - held.get(side, set()) for side, comps in static.items()
         if not closed or side in p.get("prestress_held", {})}))
    loads = p.get("line_force_density") or {}
    unused = "; ".join(f"{side}: {', '.join(comps)}" for side, comps in words(
        {side: {c for c, f in zip(("ux", "uy", "uz"), force) if f != 0} & static.get(side, set())
         for side, force in loads.items()}).items())
    if unused:
        prestress_notes.warn(doc, name, "line_force_density", LOAD_ON_SUPPORT, (
            f"line_force_density pushes on components that the static solution holds ({unused}): that part goes "
            "straight into the support and loads nothing. To load a side that buckles held, give prestress_held "
            "without that component"))


# ----------------------------------------------------------------------------- the solves

def build_mesh(doc):
    """The ``ShellMesh`` of a shell, or a plate's ``galerkin.Mesh`` with alternating cell diagonals."""
    kind = _entry(doc)[3]
    return shell.alternating_rectangle(doc) if kind in PLATES else shell.shell_mesh(doc)


def solver_inputs(doc, mesh):
    """``(engine function name, keyword arguments)`` of the galerkin call for a validated document."""
    name, p, path, kind = _entry(doc)
    layers = p.get("layers")
    kw = {**shell.section_inputs(doc), "mode_count": int(p["mode_count"])}
    if kind in PLATES:
        kw.update(shell.plate_support_inputs(p))
    else:
        kw.update(shell.material_axis(p), held=shell.held_inputs(p["held"])["held"])
    if kind in MODES:
        kw["mass_density"] = ([float(doc.si["materials"][layer["material"]]["mass_density"]) for layer in layers]
                              if layers else float(p["mass_density"]))
    elif kind == PLATE_BUCKLING:
        kw["membrane_force_per_width"] = tuple(float(v) for v in p["membrane_force_per_width"])
    else:
        kw.update(shell.load_inputs(doc, mesh))
        if "pressure_load" in p:
            kw["pressure_load"] = p["pressure_load"]
        if p.get("line_force_density"):
            kw["line_force_density"] = {side: tuple(float(v) for v in force)
                                        for side, force in p["line_force_density"].items()}
        if "prestress_held" in p:
            kw["prestress_held"] = shell.held_inputs(p["prestress_held"])["held"]
    laminated = "laminated_" if layers else ""
    return (f"solve_{laminated}{'plate' if kind in PLATES else 'shell'}_{'modes' if kind in MODES else 'buckling'}", kw)


def _engine_refusal(exc, path, kind):
    text = str(exc)
    if "mode_count" in text:
        return DocumentError(f"{path}.mode_count: {text}", path=f"{path}.mode_count", code="E-DOMAIN")
    if "no positive load factor" in text or "the prestress is zero" in text:
        where = f"{path}.membrane_force_per_width" if kind == PLATE_BUCKLING else path
        if kind == SHELL_BUCKLING and "is zero" in text:
            text += ("; a load on a component that is held goes straight into the support: give prestress_held, the "
                     "supports of the static solution, without that component")
        return DocumentError(f"{where}: {text}", path=where, code="E-DOMAIN")
    return DocumentError(f"{path}: the {kind} solve refused the document: {text}", path=path, code="E-CONTRACT")


def run_shell_modes(doc, verbose=True):
    import galerkin.plate_shell_buckling as buckling
    import galerkin.plate_shell_modes as modes
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, path, kind = _entry(doc)
    t0 = time.perf_counter()
    mesh = build_mesh(doc)
    function, kw = solver_inputs(doc, mesh)
    t_mesh = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solved = getattr(modes if kind in MODES else buckling, function)(mesh, **kw)
    except ValueError as exc:
        raise _engine_refusal(exc, path, kind) from exc
    _layer_shear_check.after_solve(doc, solved, mesh, kw, getattr(modes if kind in MODES else buckling, function), path)
    result = ShellModesRunResult(doc, mesh, solved, function, kw, {"mesh": t_mesh, "solve": time.perf_counter() - t0})
    if kind not in PLATES:
        if kind not in MODES:
            shell.note_thick_shell(doc, p, path, mesh, kw)

        def again(other):
            grid = build_mesh(other)
            same, inputs = solver_inputs(other, grid)
            if kind not in MODES:                        # in a fraction of the time, where the loads crowd together
                from galerkin.kernels import estimated_load_factor
                lowest = estimated_load_factor(grid, inputs)
                if lowest is not None:
                    return grid, SimpleNamespace(load_factor=[lowest])
            return grid, getattr(modes if kind in MODES else buckling, same)(grid, **inputs)

        result.mesh_note = _shell_mesh_check.after_solve(doc, mesh, solved, kw, p, again, MAX_TRIANGLES[kind])
    printed = [doc.summary(), *result.headline()]
    if result.mesh_note is not None:
        printed.append("mesh check: " + result.mesh_note["note"])
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

def reversed_load_note(solved) -> str:
    """What ``reversed_load_factor`` says: the engine gives it only when the reversed loads buckle the structure no
    later than the given ones, and nan (null in the summary) otherwise."""
    factor = float(solved.reversed_load_factor)
    if np.isfinite(factor):
        return (f"the same loads reversed buckle the structure at {-factor:.6g} times their size, no later than the "
                "loads as given; if they can act in either direction, use the smaller magnitude")
    return (f"the same loads reversed do not buckle the structure before load factor "
            f"{float(solved.load_factor[0]):.6g}; their own factor was not computed")


class ShellModesRunResult(shell.ShellRunResult):
    """The result of a plate or shell modes or buckling document: the mesh (metres), galerkin's result (``solved``:
    ``PlateModesResult``, ``ShellModesResult``, ``PlateBucklingResult`` or ``ShellBucklingResult``), the engine
    function and its keyword arguments."""

    result_formats, field_layouts, fields = RESULT_FORMATS, FIELD_LAYOUTS, FIELDS

    def peak(self) -> float:
        """The largest displacement component of the modes: 1 by their scale, which has no physical size."""
        s = self.solved
        return float(np.max(np.abs(s.mode_displacement if self.physics_type in MODES else s.buckling_displacement)))

    def arrays(self) -> dict:
        s = self.solved
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "edges": np.asarray(s.edges, dtype=np.int64)}
        names = (("frequency", "mode_displacement", "mode_rotation", "modal_mass") if self.physics_type in MODES else
                 ("load_factor", "buckling_displacement", "buckling_rotation", "membrane_force_per_width"))
        for key in (*names, "relative_residual"):
            out[key] = np.asarray(getattr(s, key), dtype=float)
        if self.physics_type == SHELL_BUCKLING:
            out["frame_transform"] = np.asarray(s.frame, dtype=float)
        return out

    def engine(self) -> str:
        return f"galerkin.plate_shell_{'modes' if self.physics_type in MODES else 'buckling'}.{self.function}"

    def headline(self) -> list[str]:
        s, size = self.solved, f"{self.function}: {len(self.mesh.triangles)} triangles"
        if self.physics_type in MODES:
            return [f"{size}; frequencies " + ", ".join(f"{v:.6g}" for v in s.frequency) + " Hz"]
        first = float(s.load_factor[0])
        out = [f"{size}; critical load factor {first:.6g} (all loads together)"
               + ("; below 1: the loads as given already exceed the linear buckling load" if first < 1 else "")]
        if len(s.load_factor) > 1:
            out.append("  load factors " + ", ".join(f"{v:.6g}" for v in s.load_factor))
        out += ["  " + reversed_load_note(s), "  " + BUCKLING_SCOPE]
        if getattr(s, "pressure_load", None):
            out.append("  " + PRESSURE_NOTE)
        return out

    def values(self) -> dict:
        from .results_common import tagged_array as ta
        from .results_common import value_object as vo
        s = self.solved
        residual = {"maximum_relative_residual": float(np.max(s.relative_residual)),
                    "rounding_error_estimate": float(np.max(s.rounding_error_estimate))}
        if self.physics_type in MODES:
            return {"frequency": ta(s.frequency, "frequency"), "modal_mass": ta(s.modal_mass, "modal_mass"), **residual}
        out = {"critical_load_factor": vo(float(s.load_factor[0]), "load_factor"),
               "load_factor": ta(s.load_factor, "load_factor"), "load_factor_scope": LOAD_FACTOR_SCOPE,
               "reversed_load_factor": vo(float(s.reversed_load_factor), "reversed_load_factor"),
               "reversed_load_note": reversed_load_note(s), "buckling_scope": BUCKLING_SCOPE, **residual}
        if getattr(s, "pressure_load", None):
            out.update(pressure_load=s.pressure_load, pressure_load_note=PRESSURE_NOTE)
        return out


def summary_shell_modes(doc) -> str:
    doc.validate()
    name, p, path, kind = _entry(doc)
    nx, ny = (int(v) for v in doc.si["mesh"]["subdivision_count"])
    section = f"{len(p['layers'])} ply laminate" if p.get("layers") else "isotropic"
    what = "a plate in its rectangle" if kind in PLATES else f"a {p['surface']['type']} shell over its rectangle"
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {kind}, {what}; {section}; {nx} x {ny} cells ({2 * nx * ny} triangles)"]
    held = p["supports"] if kind in PLATES else p["held"]
    out.append("  " + ("supports " if kind in PLATES else "held ") + ", ".join(
        f"{side} {v if isinstance(v, str) else '/'.join(v)}" for side, v in held.items()))
    count = int(p["mode_count"])
    if kind in MODES:
        out.append(f"  the {count} lowest natural frequencies of the unloaded structure")
    else:
        loads = [k for k in ("membrane_force_per_width", *SHELL_LOADS) if k in p]
        out += [f"  loads {', '.join(loads)}; the {count} lowest positive load factors", f"  {BUCKLING_SHORT}"]
    out.append(f"  result: {RESULT_FORMATS[kind]}; layout: {FIELD_LAYOUTS[kind]}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=115,
    validate=validate_shell_modes, run=run_shell_modes, summary=summary_shell_modes,
    result_types=(ShellModesRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for the plate and shell modes and buckling types",
    slots=all_slots(), forms_03=frozenset({"rect"})))
KINDS = (KIND,)
