# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Laminates of the plate and shell documents: a named laminate, ply strengths, failure output and the ply-discount
study. ``mechanics_shell`` reads and runs the documents and calls this module for the keys below.

- ``materials.<m>.laminate``: ``plies`` from the bottom up and a ``symmetry`` shorthand; ``physics.<p>.laminate``
  names it. ``physics.<p>.layers`` is the same stack written in place.
- ``materials.<m>.strength``: a ply material's strengths (``galerkin.laminate_failure.PlyStrength``).
- ``physics.<p>.failure``: the criterion. The result gains the governing reserve factor, ply, height and mode of
  every triangle.
- ``study.type`` ``"ply_discount"`` (``mechanics.shell3d``): ``galerkin.laminate_failure.solve_progressive_shell``.

See ``docs/packages/simcase/mechanics_laminate.md``.
"""
from __future__ import annotations

import re
import warnings

import numpy as np

from .diagnostics import DocumentError

SHELL = "mechanics.shell3d"
SYMMETRIES = ("none", "symmetric", "symmetric_middle_ply")
CRITERIA = ("maximum_stress", "tsai_hill", "tsai_wu", "hashin", "puck")
STUDY = "ply_discount"
DISCOUNTS = ("mode", "ply")
BASIC = ("longitudinal_tensile_strength", "longitudinal_compressive_strength", "transverse_tensile_strength",
         "transverse_compressive_strength", "in_plane_shear_strength")
#: strength keys only some criteria need
EXTRA = {"hashin": ("transverse_shear_strength",),
         "puck": ("shear_inclination_tension", "shear_inclination_compression")}
#: the numbers of the ``failure_mode`` field
MODES = ("fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear", "matrix_a", "matrix_b",
         "matrix_c")
HEIGHTS = ("bottom", "middle", "top")
STUDY_KEYS = ("matrix_stiffness_retention", "fiber_stiffness_retention", "discount", "load_factor_window",
              "step_limit")
#: result array -> (registry quantity or None, location, components)
FIELDS = {"mechanical_reserve_factor": ("mechanical_reserve_factor", "triangles", None),
          "failure_index": ("failure_index", "triangles", None),
          "governing_ply": (None, "triangles", None), "governing_height": (None, "triangles", None),
          "failure_mode": (None, "triangles", None),
          "matrix_failed": (None, "triangles", None), "fiber_failed": (None, "triangles", None)}
MESH_WARNING = ("the ultimate load of a ply-discount path depends on the mesh: discounting has no length scale, and the "
                "load usually falls as the mesh is refined. This run used {count} triangles; repeat it on a finer mesh, "
                "and do not use the value as a strength until it settles")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def note(doc, code, path, message):
    """Add a diagnostic to ``doc``, whose list acknowledges it when the physics entry's ``accept`` names it."""
    from physmat.units import Diagnostic
    doc.diagnostics.append(Diagnostic(code, path, message))


# ----------------------------------------------------------------------------- slots

def material_slots(m, types, laminate_types):
    """The ``strength`` and ``laminate`` records of a material, for ``simcase.slots``: strengths are read by ``types``."""
    def leaf(key, kind, **extra):
        return {"pattern": f"{m}.{key}", "kind": kind, **extra}

    def q(key, quantity, form, **extra):
        return leaf(key, "quantity", quantity=quantity, forms=[form], **extra)

    def record(key, what, types=types):
        return leaf(key, "structural", forms=["OBJECT"], read_types=list(types),
                    unread_message=f"{key} ({what}) is read by {' and '.join(types)} only; give the properties the "
                                   "physics reads")

    return [record("strength", "the strengths of a ply"),
            *(q(f"strength.{name}", name, "QS") for name in (*BASIC, "transverse_shear_strength")),
            *(q(f"strength.{name}", name, "BD") for name in ("tsai_wu_interaction", *EXTRA["puck"])),
            record("fracture_energy", "the fracture energies of a ply", ["mechanics.laminate_damage2d"]),
            *(q(f"fracture_energy.{mode}_fracture_energy", f"{mode}_fracture_energy", "QS") for mode in (
                "fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")),
            record("laminate", "a stack of plies", laminate_types),
            leaf("laminate.symmetry", "enum", values=list(SYMMETRIES), default="none",
                 default_reason="the plies are the whole stack"),
            leaf("laminate.plies", "structural", forms=["LIST"], required=True),
            leaf("laminate.plies[]", "structural", forms=["OBJECT"]),
            leaf("laminate.plies[].material", "ref", required=True),
            q("laminate.plies[].thickness", "thickness", "QS", required=True),
            q("laminate.plies[].rotation", "rotation", "QS", default="0 rad",
              default_reason="a ply along the reference axis")]


def physics_slots(p, kind):
    return [{"pattern": f"{p}.laminate", "kind": "ref"},
            {"pattern": f"{p}.failure", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.failure.criterion", "kind": "enum", "values": list(CRITERIA), "required": True}]


def study_slots():
    def q(key, quantity, form):
        return {"pattern": f"study.{key}", "kind": "quantity", "quantity": quantity, "forms": [form]}

    return [{"pattern": "study.type", "kind": "override", "values": ["single", STUDY]},
            q("matrix_stiffness_retention", "matrix_stiffness_retention", "BD"),
            q("fiber_stiffness_retention", "fiber_stiffness_retention", "BD"),
            q("load_factor_window", "load_factor_window", "BD"), q("step_limit", "load_step_count", "BC"),
            {"pattern": "study.discount", "kind": "enum", "values": list(DISCOUNTS)}]


# ----------------------------------------------------------------------------- the stack

def stack(doc, p, path):
    """``[(path of the ply as written, ply)]`` from the bottom up, the symmetry written out; empty without a laminate."""
    if "laminate" not in p:
        return [(f"{path}.layers[{i}]", layer) for i, layer in enumerate(p.get("layers") or [])]
    if "layers" in p:
        _refuse(f"give the laminate by name (laminate) or in place (layers), not both", f"{path}.layers")
    name, materials = p["laminate"], doc.si["materials"]
    if name not in materials:
        _refuse(f"laminate {name!r} is not in materials", f"{path}.laminate", "E-MATERIAL-UNKNOWN")
    record = materials[name].get("laminate")
    if record is None:
        _refuse(f"material {name!r} is a ply material, not a laminate (it has no laminate record); to use one ply, "
                "make a laminate of it", f"{path}.laminate")
    where = f"materials.{name}.laminate.plies"
    written = [(f"{where}[{i}]", ply) for i, ply in enumerate(record["plies"])]
    if not written:
        _refuse("give at least one ply", where, "E-DOMAIN")
    symmetry = record.get("symmetry", "none")
    if symmetry == "none":
        return written
    return written + written[::-1][1 if symmetry == "symmetric_middle_ply" else 0:]


def check_materials(doc, plies):
    """The records of ``materials`` against the plies in use."""
    materials = doc.si.get("materials") or {}
    used = {ply["material"] for _, ply in plies}
    for name, m in materials.items():
        if "laminate" in m:
            for key in m:
                if key not in ("laminate", "source"):
                    _refuse(f"material {name!r} is a laminate; its properties come from its plies: remove {key}",
                            f"materials.{name}.{key}")
        elif "strength" in m and name not in used:
            _refuse(f"no ply is made of {name!r}, so its strength would not be read", f"materials.{name}.strength")
    for where, ply in plies:
        if "laminate" in materials.get(ply["material"], {}):
            _refuse(f"{ply['material']!r} is a laminate; a ply needs a ply material", f"{where}.material")


def strengths(doc, plies, criterion):
    """galerkin's ``PlyStrength`` of every ply; refuses a missing key by name."""
    from galerkin.laminate_failure import PlyStrength
    made = {}
    for where, ply in plies:
        name = ply["material"]
        if name in made:
            continue
        path = f"materials.{name}.strength"
        given = doc.si["materials"][name].get("strength")
        if given is None:
            _refuse(f"failure needs the strengths of {name!r}, the material of a ply", path, "E-PROPERTY-MISSING")
        for key in (*BASIC, *EXTRA.get(criterion, ())):
            if key not in given:
                _refuse(f"{criterion} needs {key} of {name!r}", f"{path}.{key}", "E-PROPERTY-MISSING")
        pair = [key for key in EXTRA["puck"] if key in given]
        if len(pair) == 1:
            other = next(key for key in EXTRA["puck"] if key not in given)
            _refuse(f"give both inclinations or neither: {other} is missing", f"{path}.{other}", "E-PROPERTY-MISSING")
        try:
            made[name] = PlyStrength(**{key: float(v) for key, v in given.items()})
        except (TypeError, ValueError) as exc:
            key = next((k for k in given if k in str(exc)), None)
            _refuse(f"galerkin cannot use these strengths: {exc}", f"{path}.{key}" if key else path, "E-DOMAIN")
    return [made[ply["material"]] for _, ply in plies]


def validate(doc, p, path, kind, plies):
    """The failure entry and the study of a document whose stack is ``plies``."""
    study = doc.si["study"]
    if "failure" in p:
        if not plies:
            _refuse("failure needs a laminate (laminate or layers)", f"{path}.failure")
        strengths(doc, plies, p["failure"]["criterion"])
    if "type" not in study:
        kinds = '"single"' + (f' or "{STUDY}"' if kind == SHELL else "")
        _refuse(f"study needs its type: {kinds}", "study.type", "E-KEY-MISSING")
    if study["type"] != STUDY:
        for key in STUDY_KEYS:
            if key in study:
                _refuse(f"study.{key} belongs to the study type {STUDY!r}", f"study.{key}")
        if set(study) != {"type"}:
            extra = sorted(set(study) - {"type"})[0]
            _refuse(f"study: {kind} does not take {extra}", f"study.{extra}")
        return
    if kind != SHELL:
        _refuse(f"{STUDY} runs on {SHELL}; write this plate as a {SHELL} with the surface type \"plane\"", "study.type")
    if "failure" not in p:
        _refuse(f"the study {STUDY!r} needs the criterion: give failure", f"{path}.failure", "E-KEY-MISSING")
    extra = sorted(set(study) - {"type", *STUDY_KEYS})
    if extra:
        _refuse(f"the study {STUDY!r} does not take {extra[0]}", f"study.{extra[0]}")
    whole = study.get("discount", "mode") == "ply"
    needed = ("fiber_stiffness_retention",) if whole else ("matrix_stiffness_retention", "fiber_stiffness_retention")
    for key in needed:
        if key not in study:
            _refuse(f"give {key}: the fraction of its stiffness that a failed ply keeps. No value fits every material; "
                    "close to 0 discounts it fully, and 0.3 (matrix) with 1.0 or 0.9 (fibre) is a common milder choice",
                    f"study.{key}", "E-KEY-MISSING")
        if not 0 < study[key] <= 1:
            _refuse("must lie in (0, 1]", f"study.{key}", "E-DOMAIN")
    if whole and "matrix_stiffness_retention" in study:
        _refuse('matrix_stiffness_retention has no effect with discount "ply"; remove it',
                "study.matrix_stiffness_retention")
    if not 0 <= study.get("load_factor_window", 0) < 1:
        _refuse("must lie in [0, 1)", "study.load_factor_window", "E-DOMAIN")
    if "step_limit" in study and study["step_limit"] < 1:
        _refuse("must be at least 1", "study.step_limit", "E-DOMAIN")
    if not any(np.any(np.asarray(p.get(key, 0.0), dtype=float)) for key in ("gauge_pressure", "traction")) and not any(
            np.any(np.asarray(f["force"], dtype=float)) for f in p.get("point_forces") or []):
        _refuse(f"the study {STUDY!r} scales the loads: give a gauge_pressure, traction or point force that is not zero",
                path)


# ----------------------------------------------------------------------------- failure

class Failure:
    """The failure output of a run: galerkin's ``PlyFailure`` at the document's loads (``points``) and, for the study,
    its ``ProgressiveShellFailure`` (``path``). ``stresses`` and ``strengths``: what ``points`` was made of."""

    def __init__(self, plies, criterion, points, path, loaded, moved=False, stresses=None, strengths=None):
        self.stresses, self.strengths = stresses, strengths
        self.plies, self.criterion, self.points, self.path, self.loaded = plies, criterion, points, path, loaded
        self.moved = moved                                # edges with values other than zero
        factor = points.mechanical_reserve_factor.reshape(len(points.mode), -1)
        index = points.failure_index.reshape(factor.shape)
        # the lowest reserve factor; among equal ones, as where all are 0 or infinite, the highest index
        at = np.where(factor == factor.min(axis=1, keepdims=True), index, -np.inf).argmax(axis=1)
        row = np.arange(len(factor))
        self.factor, self.index = factor[row, at], index[row, at]
        self.worst = int(np.where(self.factor == self.factor.min(), self.index, -np.inf).argmax())
        self.ply, self.height = np.divmod(at, 3)
        names = points.mode.reshape(factor.shape)[row, at]
        self.mode = np.array([MODES.index(name) for name in names])

    def arrays(self):
        out = {"mechanical_reserve_factor": self.factor, "failure_index": self.index,
               "governing_ply": self.ply.astype(np.int64), "governing_height": self.height.astype(np.int64),
               "failure_mode": self.mode.astype(np.int64)}
        if self.path is not None:
            out["matrix_failed"] = self.path.matrix_failed.astype(np.int64)
            out["fiber_failed"] = self.path.fiber_failed.astype(np.int64)
        return out

    def summary(self, mesh):
        from . import results_common
        vo = results_common.value_object
        t = self.worst
        _, ply = self.plies[self.ply[t]]
        low = float(self.factor[t])
        out = {"criterion": self.criterion,
               "scaled_load": "the " + " and ".join(["pressure, traction and point forces"] * self.loaded
                                                        + ["values of the held edges"] * self.moved)
               + "; the temperatures and the reactions to them are held"
               if self.loaded or self.moved else "none: there is no load to scale, only temperatures",
               "failure_mode_numbers": {str(i): name for i, name in enumerate(MODES)},
               "governing_height_numbers": {str(i): name for i, name in enumerate(HEIGHTS)},
               "notes": list(self.points.notes),
               "lowest": {"mechanical_reserve_factor": vo(low, "mechanical_reserve_factor") if np.isfinite(low) else None,
                          "failure_index": vo(float(self.index[t]), "failure_index"),
                          "triangle": t,
                          "position": results_common.tagged_array(
                              np.asarray(mesh.nodes)[np.asarray(mesh.triangles)[t]].mean(0), "position"),
                          "ply": int(self.ply[t]), "material": ply["material"],
                          "rotation": vo(float(ply.get("rotation", 0.0)), "rotation"),
                          "height": HEIGHTS[self.height[t]], "mode": MODES[self.mode[t]]}}
        if self.path is not None:
            out["ply_discount"] = self._path_summary(len(mesh.triangles))
        return out

    @property
    def reached(self):
        """Whether the path went on to the load the laminate can no longer carry."""
        return self.path.end in ("collapse", "all_plies")

    def _path_summary(self, count):
        def finite(v):
            return float(v) if np.isfinite(v) else None

        steps = []
        for s in self.path.steps:
            names, counts = np.unique(s.mode, return_counts=True)
            steps.append({"load_factor": float(s.load_factor), "step_reserve_factor": float(s.mechanical_reserve_factor),
                          "failures": {str(n): int(c) for n, c in zip(names, counts)},
                          "maximum_displacement": float(s.maximum_displacement)})
        key = "ultimate_load_factor" if self.reached else "last_load_factor"
        return {"end": self.path.end, "first_ply_load_factor": finite(self.path.first_ply_load_factor),
                key: finite(self.path.ultimate_load_factor), "depends_on_mesh": True, "triangles": int(count),
                "steps": steps}

    def lines(self):
        t = self.worst
        _, ply = self.plies[self.ply[t]]
        low, index = self.factor[t], f"highest index {self.index[t]:.6g}"
        if np.isfinite(low):
            said = f"lowest reserve factor {low:.6g} on the mechanical loads" + (
                "" if low else f" (the temperatures alone fail a ply), {index}")
        else:
            said = ("no load reaches the criterion" if self.loaded or self.moved else "no load to scale") + f", {index}"
        out = [f"failure ({self.criterion}): {said}, triangle {t}, ply "
               f"{self.ply[t]} ({ply['material']}, {np.rad2deg(float(ply.get('rotation', 0.0))):.6g} deg), "
               f"{HEIGHTS[self.height[t]]}, {MODES[self.mode[t]]}"]
        out += [f"  note: {note}" for note in self.points.notes]
        if self.path is not None:
            what = "ultimate load factor" if self.reached else "last load factor (the ultimate load was not reached)"
            out.append(f"{STUDY}: first ply at load factor {self.path.first_ply_load_factor:.6g}; {what} "
                       f"{self.path.ultimate_load_factor:.6g}; {len(self.path.steps)} steps; end: {self.path.end}")
        return out


def _ply_stresses(solve, mesh, solved, inputs):
    """galerkin's ``PlyStresses`` with the loads' part to scale and the temperatures' part to hold.

    Supports that restrain expansion put reactions to the temperature into a solve's forces, and a reserve factor
    taken from one solve would scale those too. So the loads and the temperatures are solved apart."""
    from galerkin.laminate_failure import PlyStresses, recover_ply_stresses
    layers, axis = inputs["layers"], {k: inputs[k] for k in ("material_axis",) if k in inputs}
    heat = {k: inputs[k] for k in ("temperature_change", "temperature_gradient") if inputs.get(k)}
    if not heat:
        return recover_ply_stresses(solved, layers, **axis)
    rest = {k: v for k, v in inputs.items() if k not in ("temperature_change", "temperature_gradient")}
    loads = ("gauge_pressure", "traction", "force", "prescribed")
    still = {k: v for k, v in rest.items() if k not in loads}
    if "prescribed" in rest:                              # the edges' values are loads; the temperatures act with them at zero
        still["prescribed"] = {side: dict.fromkeys(values, 0.0) for side, values in rest["prescribed"].items()}
    hot = recover_ply_stresses(solve(mesh, **still, **heat), layers, **axis, **heat)
    if not any(k in rest for k in loads):
        cold = 0.0 * hot.stress
    else:
        cold = recover_ply_stresses(solve(mesh, **rest), layers, **axis).stress
    return PlyStresses(cold + hot.stress, cold, hot.stress, hot.position, tuple(layers))


def evaluate(doc, p, path, kind, mesh, solve, solved, inputs, plies):
    """The ``Failure`` of a solved document; every engine warning becomes a diagnostic of ``doc``."""
    from galerkin.laminate_failure import ply_failure, solve_progressive_shell
    criterion = p["failure"]["criterion"]
    ks = strengths(doc, plies, criterion)
    study, result = doc.si["study"], None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        stresses = _ply_stresses(solve, mesh, solved, inputs)
        points = ply_failure(stresses, ks, criterion=criterion)
        if study["type"] == STUDY:
            try:
                result = solve_progressive_shell(
                    mesh, **{k: v for k, v in inputs.items() if k != "layers"}, layers=inputs["layers"], strengths=ks,
                    criterion=criterion, **{k: (int(v) if k == "step_limit" else v if k == "discount" else float(v))
                                            for k, v in study.items() if k != "type"})
            except ValueError as exc:
                raise DocumentError(f"{path}: the {STUDY} study refused the document: {exc}", path=path,
                                    code="E-CONTRACT") from exc
    seen = set()
    for w in caught:
        text = str(w.message)
        if text in seen:
            continue
        seen.add(text)
        found = re.match(r"(\w+) = \S+ Pa of ply (\d+) is (below|above)", text)
        if found:
            note(doc, "W-STRENGTH-LOW" if found[3] == "below" else "W-LAMINATE-ENGINE",
                  f"materials.{plies[int(found[2])][1]['material']}.strength.{found[1]}", text)
        else:
            note(doc, "W-LAMINATE-ENGINE", path, f"{w.category.__name__}: {text}")
    loaded = any(np.any(np.asarray(v, dtype=float)) for key in ("gauge_pressure", "traction", "force") if key in inputs
                 for v in (inputs[key].values() if key == "force" else (inputs[key],)))
    driven = any(v for values in inputs.get("prescribed", {}).values() for v in values.values())
    out = Failure(plies, criterion, points, result, loaded, driven, stresses, ks)
    if result is not None and result.steps:
        note(doc, "W-ULTIMATE-LOAD-MESH", "mesh.subdivision_count", MESH_WARNING.format(count=len(mesh.triangles)))
        thickness = sum(float(ply["thickness"]) for _, ply in plies)
        moved = float(result.steps[-1].maximum_displacement)
        if moved > thickness:
            from ._small_strain import shell_path
            note(doc, "W-DEFLECTION-LARGE", path,
                  f"at the last load factor the largest displacement ({moved:.3g} m) is {moved / thickness:.2g} times the "
                  "laminate's thickness. The shell is solved with small displacements, so it leaves out the stiffening of "
                  "a bent shell that starts to stretch, and the load factors beyond that point are not reliable. To see how the "
                  f"laminate itself deflects, {shell_path(p)}")
    return out
