# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The parts of a study run and their meshes (cad_document_v15.md sections 5 and 8).

A run solves up to three parts, in the order electric, heat, structure. Each part's mesh settings are its
study's field where given (``mesh``, a ``joule`` study's ``electric_mesh``, a ``thermo_structural`` study's
``heat_mesh`` without ``heat``), else the run's ``h_mm`` and ``curve_tolerance_mm``: its **resolved settings**.
Parts with equal resolved settings share one mesh; a run whose parts all resolve alike has one mesh and is
version 14's run.
"""
from . import cad_mesh

#: the parts of a run, in the order of section 8
ORDER = ("electric", "heat", "structure")


def _refused(code, message, **params):
    out = dict(ok=False, code=code, refused=message)
    out.update(params)
    return out


def parts_of(doc, study):
    """``[(part, study_index, key)]`` in the order electric, heat, structure: the document field each of
    ``study``'s parts resolves from (section 5). A ``thermo_structural`` study's heat part is its ``heat``
    study's (that study's ``mesh``, and a ``joule`` heat study's ``electric_mesh`` for its electric part), or,
    without ``heat``, its own ``heat_mesh``."""
    studies = doc.get("studies", [])
    index = {s["id"]: i for i, s in enumerate(studies)}
    i, kind = index[study["id"]], study["kind"]
    if kind == "electric":
        return [("electric", i, "mesh")]
    if kind in ("transient_heat", "steady_heat"):
        return [("heat", i, "mesh")]
    if kind == "joule":
        return [("electric", i, "electric_mesh"), ("heat", i, "mesh")]
    if kind in ("structural", "modes", "buckling"):
        return [("structure", i, "mesh")]
    if kind == "thermo_structural":
        named = study.get("heat")
        heat = parts_of(doc, studies[index[named]]) if named else [("heat", i, "heat_mesh")]
        return heat + [("structure", i, "mesh")]
    raise ValueError(f"no parts for a {kind} study")


def own_part(study):
    """The part whose mesh is the record's top-level one (section 10): the structure of a structural study,
    the heat of a heat or ``joule`` study, the electric part of an ``electric`` study."""
    kind = study["kind"]
    return "structure" if kind in ("structural", "thermo_structural", "modes", "buckling") else "electric" if kind == "electric" else "heat"


def resolved(doc, study, h_mm, curve_tolerance_mm=None):
    """``(parts, None)`` or ``(None, refusal)``: ``parts`` ``[{"part", "settings", "path"}]`` in the order of
    ``parts_of``, ``settings`` the part's resolved ``{"h_mm", "curve_tolerance_mm"?}``, ``path`` its field's
    path. First the run's own settings (CAD_MESH_SIZE, as before); then, part by part, a resolved tolerance
    above the resolved size (section 5, "At run time"): CAD_RANGE at the study field that makes the pair
    wrong: its ``curve_tolerance_mm`` when the size is the run's, its ``h_mm`` when the tolerance is the
    run's (a pair given wholly by the study is the reader's refusal, at its ``curve_tolerance_mm``)."""
    run, refusal = cad_mesh.run_settings(h_mm, curve_tolerance_mm)
    if refusal:
        return None, refusal
    studies = doc.get("studies", [])
    out = []
    for part, i, key in parts_of(doc, study):
        given = studies[i].get(key) or {}
        h = float(given["h_mm"]) if "h_mm" in given else run["h_mm"]
        tol = given.get("curve_tolerance_mm", run.get("curve_tolerance_mm"))
        path = f"/studies/{i}/{key}"
        if tol is not None and float(tol) > h:
            field = "h_mm" if "h_mm" in given and "curve_tolerance_mm" not in given else "curve_tolerance_mm"
            return None, _refused("CAD_RANGE", "Provide a curve tolerance in mm that is positive and at most the target "
                                  "size.", path=f"{path}/{field}")
        settings = dict(h_mm=h, **({} if tol is None else dict(curve_tolerance_mm=float(tol))))
        out.append(dict(part=part, settings=settings, path=path))
    return out, None


def meshes_of(parts):
    """``[{"parts", "settings"}]``: one entry per distinct resolved settings, in the order of the parts
    (section 8)."""
    out = []
    for p in parts:
        for m in out:
            if m["settings"] == p["settings"]:
                m["parts"].append(p["part"])
                break
        else:
            out.append(dict(parts=[p["part"]], settings=dict(p["settings"])))
    return out


def kinds_of(parts, kinds):
    """The memory model's kinds (``cad_limits.solve_kinds``) of the run ``kinds`` that the ``parts`` solve."""
    return [k for k in kinds if part_of_kind(k) in parts]


def part_of_kind(kind):
    return "electric" if kind == "electric" else "structure" if kind.startswith(("structural", "modes", "buckling")) else "heat"
