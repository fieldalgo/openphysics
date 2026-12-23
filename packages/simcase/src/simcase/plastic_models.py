# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The ``model`` and ``load_cases`` keys of ``mechanics.plasticity3d`` (internal to ``mechanics_nonlinear3d``).

``model`` names the plasticity of the whole body: ``j2`` (the default), ``chaboche`` (galerkin's
``solve_chaboche_plasticity_3d``) or ``drucker_prager`` (``solve_drucker_prager_3d``). ``load_cases`` gives every
load its own path: each case holds loads and their ``load_factors``, and a step applies the sum over the cases of
factor times load.
"""
from __future__ import annotations

import copy

import numpy as np

from . import mechanics3d as m3, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError

#: the material keys each model reads besides the elastic constants: (required, taken as 0 when absent)
MODELS = {"j2": (("yield_stress",), ("isotropic_hardening_modulus", "kinematic_hardening_modulus")),
          "chaboche": (("yield_stress", "back_stresses"),
                       ("isotropic_saturation_stress", "isotropic_saturation_rate")),
          "drucker_prager": (("friction_angle", "dilation_angle", "cohesion"), ("cohesion_hardening_modulus",))}
#: the Mohr-Coulomb states the Drucker-Prager cone matches; the first is the default
CONES = ("compression", "tension", "plane_strain")
COMPONENTS = ("x", "y", "z")
#: the most back stresses of a Chaboche material (the result keeps each one's tensor per tetrahedron)
MAXIMUM_BACK_STRESSES = 8
#: the most load cases of one document
MAXIMUM_LOAD_CASES = 16
#: the loads a case may hold, in the order the boundary rules check them
CASE_LOADS = ("prescribed_displacement", "traction", "gauge_pressure", "body_force_density")
#: the material keys only these models read, with the quantity of each (``back_stresses`` is a list of objects)
MATERIAL_KEYS = ("isotropic_saturation_stress", "isotropic_saturation_rate", "friction_angle", "dilation_angle",
                 "cohesion", "cohesion_hardening_modulus")
WORDS = {"back_stresses": "back stresses", "friction_angle": "friction angle", "dilation_angle": "dilation angle",
         "cohesion": "cohesion"}
NAMES = {"j2": "J2", "chaboche": "Chaboche", "drucker_prager": "Drucker-Prager"}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def model(p) -> str:
    """The model of a physics entry: ``j2`` when it names none."""
    return "j2" if p.get("model") is None else p["model"]["type"]


def cone(p) -> str:
    return p["model"].get("cone") or CONES[0]


def material_keys(p) -> tuple:
    """The material keys the entry's model reads: ``(required, taken as 0 when absent)``."""
    return MODELS[model(p)]


def slots(p, q, obj) -> list:
    """The physics rows of both keys under the pattern ``p``; ``q`` and ``obj`` are the kind's row helpers."""
    c = "load_cases.*"
    return [obj("model"),
            {"pattern": f"{p}.model.type", "kind": "enum", "values": list(MODELS), "required": True},
            {"pattern": f"{p}.model.cone", "kind": "enum", "values": list(CONES)},
            obj("load_cases"), obj(c), obj(f"{c}.prescribed_displacement"),
            q(f"{c}.prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS)),
            obj(f"{c}.traction"), q(f"{c}.traction.*", "traction", ("SL", "TA")),
            obj(f"{c}.gauge_pressure"), q(f"{c}.gauge_pressure.*", "gauge_pressure"),
            q(f"{c}.body_force_density", "body_force_density", ("SL", "TA")),
            q(f"{c}.load_factors", "load_path_factor", ("SL", "TA"), required=True)]


# ----------------------------------------------------------------------------- validation

def check_material_keys(doc, plan, p) -> None:
    """Refuse a key that another model reads in a material the mesh uses."""
    mine = set().union(*material_keys(p))
    owners = {}
    for name, groups in MODELS.items():
        for key in (*groups[0], *groups[1]):
            owners.setdefault(key, []).append(name)
    materials = doc.si["materials"]
    for mname in dict.fromkeys(plan.regions.values()):
        for key in materials.get(mname, {}):
            if key in owners and key not in mine:
                where = f"materials.{mname}.{key}"
                _refuse(f"{where}: {key} belongs to the {' and '.join(owners[key])} model"
                        f"{'s' if len(owners[key]) > 1 else ''} of mechanics.plasticity3d; the {model(p)} model does not "
                        "read it", where)


def check_model(doc, plan, p, path) -> None:
    """The rules of the Chaboche and Drucker-Prager constants, before meshing (galerkin makes the same)."""
    kind = model(p)
    if kind != "drucker_prager" and "cone" in (p.get("model") or {}):
        _refuse(f"{path}.model.cone: cone belongs to the drucker_prager model; the {kind} model does not take it",
                f"{path}.model.cone")
    materials = doc.si["materials"]
    counts = {}
    for mname in dict.fromkeys(plan.regions.values()):
        spec, at = materials[mname], f"materials.{mname}"

        def refuse(key, message, code="E-DOMAIN"):
            _refuse(f"{at}.{key}: {message}", f"{at}.{key}", code)
        if kind == "chaboche":
            _check_chaboche(spec, refuse)
            counts[mname] = len(spec["back_stresses"])
        elif kind == "drucker_prager":
            _check_drucker_prager(spec, refuse)
    if len(set(counts.values())) > 1:
        first, *others = counts
        other = next(m for m in others if counts[m] != counts[first])
        _refuse(f"materials.{other}.back_stresses: {other} gives {counts[other]} and {first} gives {counts[first]}; every "
                "material of the body needs the same number of back stresses (a modulus of 0 adds one without effect)",
                f"materials.{other}.back_stresses")


def _check_chaboche(spec, refuse) -> None:
    if not float(spec["yield_stress"]) > 0:
        refuse("yield_stress", "must be positive")
    if len(spec["back_stresses"]) > MAXIMUM_BACK_STRESSES:
        refuse("back_stresses", f"at most {MAXIMUM_BACK_STRESSES} back stresses")
    keys = ("isotropic_saturation_stress", "isotropic_saturation_rate")
    given = [key for key in keys if key in spec]
    if len(given) == 1:
        missing = next(key for key in keys if key not in spec)
        refuse(missing, f"{given[0]} has no effect without {missing}; give both or neither", "E-KEY-MISSING")
    if given:
        change, rate = (float(spec[key]) for key in keys)
        if not float(spec["yield_stress"]) + change > 0:
            refuse(keys[0], "yield_stress + isotropic_saturation_stress must stay positive")
        shear = float(spec["youngs_modulus"]) / (2 * (1 + float(spec["poisson_ratio"])))
        if change < 0 and not -change * rate < 3 * shear:
            refuse(keys[1], "the softening is too fast: |isotropic_saturation_stress| x isotropic_saturation_rate must stay "
                            "below three times the shear modulus")


def _check_drucker_prager(spec, refuse) -> None:
    friction, dilation = float(spec["friction_angle"]), float(spec["dilation_angle"])
    if not 0 < friction < np.pi / 2:
        refuse("friction_angle", "must lie between 0 and 90 degrees")
    if not 0 <= dilation <= friction:
        refuse("dilation_angle", "must lie between 0 and the friction_angle")
    if not float(spec["cohesion"]) > 0:
        refuse("cohesion", "must be positive")
    if dilation == 0 and float(spec.get("cohesion_hardening_modulus", 0.0)) > 0:
        refuse("cohesion_hardening_modulus", "hardening of the cohesion needs a dilation_angle above 0")


def case_factors(p) -> dict:
    """{case: its load factors} in document order."""
    return {name: [float(v) for v in case["load_factors"]] if isinstance(case["load_factors"], list)
            else [float(case["load_factors"])] for name, case in p["load_cases"].items()}


def case_entry(p, name) -> dict:
    """The physics entry of one case alone: the supports and the loads of the case."""
    loads = {key: value for key, value in p["load_cases"][name].items() if key in CASE_LOADS}
    return {"type": p["type"], "supports": p.get("supports") or {}, **loads}


def common_entry(p) -> dict:
    """The entry with the boundaries of every case named once, for the checks that only read names."""
    out = {key: value for key, value in p.items() if key != "load_cases"}
    for key in CASE_LOADS[:3]:
        merged = {}
        for case in p["load_cases"].values():
            merged.update(case.get(key) or {})
        if merged:
            out[key] = merged
    return out


def check_cases(p, path, maximum) -> None:
    """The rules of ``load_cases`` that need no mesh."""
    where = f"{path}.load_cases"
    for key in (*CASE_LOADS, "load_factors"):
        if p.get(key) is not None:
            _refuse(f"{path}.{key}: with load_cases every load and its load_factors belong inside a case; only supports "
                    "stay outside", f"{path}.{key}")
    cases = p["load_cases"]
    if not cases:
        _refuse(f"{where}: give at least one load case", where, "E-KEY-MISSING")
    if len(cases) > MAXIMUM_LOAD_CASES:
        _refuse(f"{where}: at most {MAXIMUM_LOAD_CASES} load cases", where, "E-DOMAIN")
    for name, case in cases.items():
        if not name.isidentifier():
            _refuse(f"{where}.{name}: the name of a load case must be an identifier", f"{where}.{name}")
        if not any(case.get(key) for key in CASE_LOADS):
            _refuse(f"{where}.{name}: the case has no load; give at least one of {', '.join(CASE_LOADS)}", f"{where}.{name}",
                    "E-KEY-MISSING")
    factors = case_factors(p)
    first = next(iter(factors))
    for name, values in factors.items():
        at = f"{where}.{name}.load_factors"
        if not 1 <= len(values) <= maximum:
            _refuse(f"{at}: give 1 to {maximum} load factors", at, "E-DOMAIN")
        if not all(np.isfinite(values)):
            _refuse(f"{at}: every load factor must be finite", at, "E-DOMAIN")
        if len(values) != len(factors[first]):
            _refuse(f"{at}: {name} has {len(values)} load factors and {first} has {len(factors[first])}; every case needs "
                    "one factor for every step", at)


# ----------------------------------------------------------------------------- solver inputs

def in_case(path, name, call):
    """``call()``, with the path of a refusal moved from the entry to its load case ``name``."""
    try:
        return call()
    except DocumentError as exc:
        at = getattr(exc, "path", None) or ""
        key = at[len(path) + 1:].split(".")[0] if at.startswith(path + ".") else ""
        if key not in CASE_LOADS:
            raise
        new = f"{path}.load_cases.{name}{at[len(path):]}"
        raise DocumentError(str(exc).replace(at, new), path=new, code=exc.code) from exc


def _view(doc, entry):
    """The document with ``entry`` as its physics entry: what the mesh-side checks of one load read."""
    out = copy.copy(doc)
    out.si = {**doc.si, "physics": {next(iter(doc.si["physics"])): entry}}
    return out


def displacement_inputs(single, doc, mesh, built, quadratic=None):
    """``(supports {(node, component): 0.0}, {case: {(node, component): m}}, by_key, axes)`` of a document with load
    cases: what ``single(doc, mesh, built, quadratic)`` gives of one load, for every case with the supports. ``by_key`` and
    ``axes`` hold every name of every case."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    supports, by_key, axes = {}, {}, {}
    if p.get("supports"):
        supports, by_key, axes = single(_view(doc, {"supports": p["supports"]}), mesh, built, quadratic)
    moved, owner = {}, {}
    for case in p["load_cases"]:
        view = _view(doc, case_entry(p, case))
        held, names, parts = in_case(path, case, lambda: single(view, mesh, built, quadratic))
        moved[case] = {}
        for key in p["load_cases"][case].get("prescribed_displacement") or {}:
            moved[case].update({pair: held[pair] for pair in names[key]})
            for pair in names[key]:
                if owner.setdefault(pair, key) != key:
                    at = f"{path}.load_cases.{case}.prescribed_displacement.{key}"
                    _refuse(f"{at}: sets the {COMPONENTS[pair[1]]} displacement of a node that {owner[pair]!r} sets in another "
                            "load case; the cases add, so names that meet must move different components", at)
            by_key[key] = list(dict.fromkeys([*by_key.get(key, ()), *names[key]]))
            axes[key] = tuple(sorted({*axes.get(key, ()), *parts[key]}))
        moved[case] = dict(sorted(moved[case].items()))
    return supports, moved, by_key, axes


def load_inputs(doc, mesh, built, axes):
    """``({case: traction by tag}, the mesh the tags are on)``: ``mechanics3d._load_inputs`` of every case, on one
    mesh. Two names that share faces are refused in different cases as they are in one."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    tractions, extra, seen = {}, {}, {}
    for case in p["load_cases"]:
        view = _view(doc, case_entry(p, case))
        tractions[case], tagged = in_case(path, case, lambda: m3._load_inputs(view, mesh, built, axes))
        extra.update({tag: faces for tag, faces in tagged.tagged_faces.items() if tag not in mesh.tagged_faces})
        for kind in ("traction", "gauge_pressure"):
            for key in p["load_cases"][case].get(kind) or {}:
                faces = seen.setdefault(key, thermal3d_natural.face_keys(
                    thermal3d_natural.selection_faces(doc, mesh, built, key)))
                other = next((k for k, f in seen.items() if k != key and f & faces), None)
                if other is not None:
                    at = f"{path}.load_cases.{case}.{kind}.{key}"
                    _refuse(f"{at}: {key!r} and {other!r} share mesh faces and both carry a traction or gauge pressure; "
                            "load cases that load the same faces need the same boundary name", at)
    if extra:
        load_mesh = copy.copy(mesh)
        load_mesh.tagged_faces = m3._retagged(mesh.tagged_faces, extra)
        load_mesh.boundary = {tag: np.unique(faces) for tag, faces in load_mesh.tagged_faces.items()}
        mesh = load_mesh
    return tractions, mesh


def material_arguments(doc, mesh, p) -> dict:
    """The material arguments of the engine's solve by region name, and the cone."""
    materials, table = doc.si["materials"], t3._region_materials(doc, mesh)
    required, optional = material_keys(p)

    def by_region(read):
        return {region: read(materials[m]) for region, m in table.items()}
    out = {key: by_region(lambda spec: float(spec.get(key, 0.0)) if key in optional else float(spec[key]))
           for key in ("youngs_modulus", "poisson_ratio", *required, *optional) if key != "back_stresses"}
    if model(p) == "chaboche":
        count = len(next(iter(by_region(lambda spec: spec["back_stresses"]).values())))
        for argument, key in (("back_stress_modulus", "modulus"), ("back_stress_recovery", "recovery")):
            out[argument] = [by_region(lambda spec: float(spec["back_stresses"][k][key])) for k in range(count)]
    elif model(p) == "drucker_prager":
        out["cone"] = cone(p)
    return out


def solver(p):
    """galerkin's solve of the entry's model."""
    if model(p) == "chaboche":
        from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
        return solve_chaboche_plasticity_3d
    if model(p) == "drucker_prager":
        from galerkin.drucker_prager3d import solve_drucker_prager_3d
        return solve_drucker_prager_3d
    from galerkin.plasticity3d import solve_j2_plasticity_3d
    return solve_j2_plasticity_3d


def words(p) -> str:
    """The model in words, for the summary line."""
    if model(p) == "drucker_prager":
        return f"Drucker-Prager plasticity (cone matched in {cone(p).replace('_', ' ')})"
    return f"{NAMES[model(p)]} plasticity"
