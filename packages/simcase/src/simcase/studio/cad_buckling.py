# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A ``buckling`` study (cad_document_v17.md section 17): the lowest positive load factors of the solved bodies.

Before meshing, ``order_refusal``, ``displacement_refusal`` and ``no_load_refusal`` answer section 17.8's refusals of
the kind; ``cad_structure.check`` runs them in that order around the structural refusals. ``solve`` runs in the study
child, on the mesh ``cad_study.Mesh`` keeps (the listed bodies' with ``bodies``), at element order 2 only: the
prestress is the order 2 structural solve of the same study (``cad_structure_p2.run``, its values, field, surface and
notes as a structural record has them), then galerkin's linear buckling of that displacement through
``simcase.solve_structural_buckling3d``, the factorization's memory counted first. The record's values, warnings,
checks and shapes follow sections 17.6 and 17.7.
"""
import math

import numpy as np

from . import cad_replay, cad_structure_p2

RESULT = "cad-buckling-v1"
#: section 17.2: the most factors a study finds
MAX_COUNT = 40
#: section 17.7: the engine's limit on each pair's residual, checked again before a record is written
RESIDUAL_LIMIT = 1e-6
#: section 17.8: the loads a buckling study multiplies
LOADS = ("pressure", "force")


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, **({"params": params} if params else {}))


def structure_refusal(reason, message, **params):
    """CAD_STRUCTURE with ``reason`` (section 17.8)."""
    return _refused("CAD_STRUCTURE", message, reason=reason, **params)


# ---- before meshing (section 17.8) --------------------------------------------------------------------------------

def order_refusal(study):
    """``buckling_order``: element order 1 or absent (section 17.4), first of the kind's refusals."""
    order = int(study.get("element_order", 1))
    if order == 2:
        return None
    # section 17.4's words, exactly
    return structure_refusal("buckling_order", "Buckling is solved with second-order elements only: first-order elements "
                             "are far too stiff in bending, so their buckling loads are too high, by 4 % to more than four "
                             "times on slender and thin parts. Set the element order to 2.", element_order=order)


def displacement_refusal(model, study):
    """``buckling_displacement``: a ``displacement`` support of a solved body with a value other than 0 (``model`` holds
    the conditions that take part in the study, section 18.4), their ids in the document's order."""
    from .cad_structure import _structural
    held = [c["id"] for c in _structural(model) if c.get("kind") == "displacement"
            and any(c.get(k) is not None and float(c[k]) != 0.0 for k in ("dx", "dy", "dz"))]
    if not held:
        return None
    return structure_refusal("buckling_displacement", "A buckling study multiplies every load by its factor, and a "
                             "displacement held at a value other than 0 would be multiplied too. Hold it at 0, or use a "
                             "force or a pressure.", conditions=held)


def _loads(c):
    """Whether condition ``c`` is a load with a value other than 0 (a pressure's ``pa``, a force's components)."""
    if c.get("kind") == "pressure":
        return float(c.get("pa", 0.0)) != 0.0
    if c.get("kind") == "force":
        return any(float(c.get(k) or 0.0) != 0.0 for k in ("fx", "fy", "fz"))
    return False


def no_load_refusal(model, study):
    """``buckling_no_load`` before meshing: no pressure or force of a value other than 0 among the conditions that take
    part, and no acceleration (a zero vector is none)."""
    from .cad_structure import _structural, acceleration
    if acceleration(study) is not None or any(_loads(c) for c in _structural(model)):
        return None
    return structure_refusal("buckling_no_load", "A buckling study needs a load to multiply: add a pressure, a force or "
                             "an acceleration on the solved bodies.")


# ---- the record's parts (sections 17.6 and 17.7) -----------------------------------------------------------------

def signed(shapes):
    """Each shape's sign fixed so that its largest component is positive, the first in node order among equal ones, and
    scaled so that its largest displacement magnitude is 1 (section 17.7, as section 4 for modes)."""
    from .cad_modes import signed as modes_signed
    return modes_signed(shapes)


def factor_entries(factors, residuals, bodies):
    """``values.factors``: per factor ``load_factor``, ``relative_residual`` and ``stress_at_factor_pa``, the largest of
    the solved bodies' largest prestress von Mises stress times the factor (section 17.6)."""
    largest = max(b["max_von_mises_pa"] for b in bodies.values())
    return [dict(load_factor=float(f), relative_residual=float(r), stress_at_factor_pa=float(largest) * float(f))
            for f, r in zip(factors, residuals)]


def body_entries(prestress_bodies, inputs, first):
    """``values.bodies``: per solved body its volume, material, largest prestress von Mises stress, that times the first
    factor and its material's yield strength (or None)."""
    s = inputs["structure"]
    out = {}
    for b, e in prestress_bodies.items():
        yield_pa = s["bodies"][b].get("yield")
        out[b] = dict(volume_mm3=e["volume_mm3"], material=s["materials"][b], max_von_mises_pa=e["max_von_mises_pa"],
                      stress_at_factor_1_pa=float(e["max_von_mises_pa"]) * float(first),
                      yield_strength_pa=None if yield_pa is None else float(yield_pa))
    return out


def _below_1(factor):
    """``factor`` (below 1) with 4 significant digits, or as many more as it takes to print it below 1."""
    for digits in range(4, 18):
        text = f"{factor:.{digits}g}"
        if float(text) < 1.0:
            return text
    return repr(float(factor))


def _above(stress, limit):
    """``(stress, limit)`` in MPa, one decimal, or as many more as it takes to print ``stress`` (above ``limit``) above it."""
    for digits in range(1, 17):
        shown, bound = f"{stress / 1e6:,.{digits}f}", f"{limit / 1e6:,.{digits}f}"
        if float(shown.replace(",", "")) > float(bound.replace(",", "")):
            return shown, bound
    return repr(stress / 1e6), repr(limit / 1e6)


def warnings_of(first, bodies, prestress_bodies, held_edge):
    """``W-BUCKLING-BELOW-LOAD`` and ``W-BUCKLING-ABOVE-YIELD`` (section 17.6), in that order, only those that apply.
    ``held_edge`` the prestress's ``held_edge_maxima`` or None."""
    out = []
    if first < 1.0:
        out.append(dict(code="W-BUCKLING-BELOW-LOAD", message=(
            f"The first buckling factor is {_below_1(first)}: the part buckles at {_below_1(first)} times the loads given, "
            "below the loads themselves."), params=dict(factor=float(first))))
    above = []
    held = (held_edge or {}).get("bodies", {})
    for b, e in bodies.items():
        y = e["yield_strength_pa"]
        if y is None or not e["stress_at_factor_1_pa"] > y:
            continue
        entry = dict(body=b, material=e["material"], stress_pa=e["stress_at_factor_1_pa"], yield_strength_pa=y,
                     at_mm=list(prestress_bodies[b]["max_von_mises_nodal_at_mm"]))
        if b in held:
            entry["held_by"] = list(held[b]["conditions"])
        above.append(entry)
    if above:
        words = []
        for e in above:
            x, y_, z = (f"{v:.4g}" for v in e["at_mm"])
            stress, limit = _above(e["stress_pa"], e["yield_strength_pa"])
            line = (f"At the first buckling load, body {e['body']} is stressed above its material's yield strength: its "
                    f"largest stress, which may sit at a sharp corner or a clamped edge, is {stress} MPa "
                    f"against {limit} MPa, near ({x}, {y_}, {z}) mm. It {'may yield' if 'held_by' in e else 'yields'} "
                    "before it buckles, and the buckling factor is not its strength.")
            if "held_by" in e:
                line += (f" That place is at the edge of the face that {', '.join(e['held_by'])} hold, where the stress "
                         "may have no final value; look at the stress a little away from it.")
            words.append(line)
        out.append(dict(code="W-BUCKLING-ABOVE-YIELD", message=" ".join(words), params=dict(bodies=above)))
    return out


def record_refusal(factors, residuals):
    """CAD_STRUCTURE ``buckling`` (section 17.7, checks before a record is written), or None."""
    f, r = np.asarray(factors, dtype=float), np.asarray(residuals, dtype=float)
    if not np.all(r <= RESIDUAL_LIMIT):
        return structure_refusal("buckling", f"A buckling factor's residual, {float(np.max(r)):.1e}, is above "
                                 f"{RESIDUAL_LIMIT:g}; check the supports and the mesh.")
    if not (np.all(np.isfinite(f)) and np.all(f > 0) and np.all(np.diff(f) >= 0)):
        return structure_refusal("buckling", "The buckling factors are not all finite, positive and in rising order.")
    return None


def _engine_refusal(exc, count, free):
    """Section 17.8's refusal of galerkin's ``ValueError``, by what it says: no factor below the limit
    (``buckling_none``), fewer positive factors than ``count`` (``buckling_count``), a zero prestress (loads that cancel,
    ``buckling_no_load``); any other, with its words (``buckling``)."""
    import re
    text = str(exc)
    none = re.match(r"no positive load factor up to ([0-9.e+-]+)", text)
    if none or text.startswith("no positive load factor"):
        limit = float(none.group(1)) if none else None
        return structure_refusal("buckling_none", "The loads only pull the part, or press it too little to buckle it "
                                 "before its stress reaches Young's modulus: there is no buckling load. If the loads are "
                                 "meant to press the part, reverse them.", limit=limit)
    fewer = re.match(r"only (\d+) positive load factor", text)
    if fewer:
        return structure_refusal("buckling_count", f"Only {fewer.group(1)} positive buckling factors were found, fewer "
                                 f"than the {count} asked for; find fewer.", count=int(count), found=int(fewer.group(1)))
    if text.startswith("the prestress is zero"):
        return structure_refusal("buckling_no_load", "The loads cancel: the part carries no stress, so there is no "
                                 "buckling load.")
    return structure_refusal("buckling", f"The buckling factors were not found: {text}")


def memory_refusal(unknowns, check):
    """CAD_STRUCTURE ``buckling_memory`` (sections 17.8 and 17.10): ``params`` ``{reason, unknowns, factor_mb,
    limit_mb}``, ``factor_mb`` the counted memory rounded up."""
    from . import cad_limits
    need, limit = math.ceil(check["factor_mb"]), cad_limits.limit_mb()
    if check["method"] == "count":
        why = f"would need about {need:,} MB, over the {limit:,} MB memory limit"
    elif check["method"] == "count_capped":
        why = f"would need more memory than the {limit:,} MB limit allows: counting it alone passed its share of the limit"
    else:
        why = f"could not be counted within the {limit:,} MB memory limit ({check.get('reason', 'unknown')})"
    return structure_refusal("buckling_memory", f"Finding the buckling factors of {unknowns:,} unknowns {why}; nothing "
                             "was factored. Use a larger mesh size.", unknowns=int(unknowns), factor_mb=need,
                             limit_mb=limit)


# ---- the solve (study child) -------------------------------------------------------------------------------------

def solve(mesh, inputs, report, kept):
    """``{result, solver_version, values, field, surface, mesh[, flat_maxima][, held_edge_maxima]}`` of a buckling study,
    or a refusal."""
    from . import cad_fill
    from .cad_structure import _Elastic, _elastic_refusal, listed_record
    from simcase import solve_structural_buckling3d
    s, study = inputs["structure"], inputs["study"]
    count = int(study["count"])
    # the prestress: the structural study's own order 2 solve, its record's parts as they are (section 17.7). The
    # conditions that take no part go to the buckling values, not to the prestress's.
    structural = dict(inputs, kind="structural", study=dict(study, kind="structural"))
    structural.pop("unused_conditions", None)
    lifted = cad_structure_p2.Lifted(mesh)
    # section 17.10: the buckling solve's memory is counted before the prestress is solved, so that a part that cannot
    # fit is refused at once, from what the run holds then and buckling's own bytes per counted entry
    held, _ = cad_structure_p2.supports(lifted, s)
    free = 3 * len(lifted.nodes) - len(held)
    if count > free:
        return structure_refusal("buckling_count", f"{count} buckling factors are asked for, more than the {free:,} free "
                                 "displacement components of the mesh.", count=count, found=free)
    check = cad_fill.modes_check(lifted.nodes, lifted.tets, held, 2, cad_fill.BUCKLING_LOW_BYTES, headroom=True)
    if not check["fits"]:
        return memory_refusal(free, check)
    el = _Elastic(mesh, s)
    pre = cad_structure_p2.run(mesh, structural, el, report, kept, lifted)
    if "values" not in pre:
        return pre                                   # the structural refusals (section 17.8)
    u, prescribed = lifted.solved_displacement, lifted.solved_prescribed
    E = {b: float(s["bodies"][b]["E"]) for b in mesh.bodies}
    nu = {b: float(s["bodies"][b]["nu"]) for b in mesh.bodies}
    try:
        solution, version, engine_warnings = solve_structural_buckling3d(lifted.q, list(prescribed), E, nu, u, count)
    except MemoryError:
        from . import cad_limits
        return _refused("CAD_RESULT_LIMIT", "The buckling solve needed more memory than the limit; use a larger mesh "
                        "size.", reason="memory", limit=cad_limits.limit_mb())
    except ValueError as exc:
        if hasattr(exc, "free"):
            return _elastic_refusal(exc)             # CAD_STRUCTURE_ANCHOR rigid, as a structural study
        return _engine_refusal(exc, count, free)
    factors = [float(x) for x in solution.load_factor]
    residuals = [float(x) for x in solution.relative_residual]
    refusal = record_refusal(factors, residuals)
    if refusal:
        return refusal
    prestress = pre["values"]
    bodies = body_entries(prestress["bodies"], inputs, factors[0])
    values = dict(factors=factor_entries(factors, residuals, bodies), bodies=bodies, prestress=prestress)
    if inputs.get("unused_conditions") and mesh.whole is not None:
        values["unused_conditions"] = list(inputs["unused_conditions"])
    warnings = warnings_of(factors[0], bodies, prestress["bodies"], pre.get("held_edge_maxima")) + engine_warnings
    if warnings:
        values["warnings"] = warnings
    shown = signed(np.asarray(solution.buckling_displacement, dtype=float))
    pack = cad_replay._packed
    from . import cad_study as study_runs
    used, _, _ = study_runs.surface_vertices(mesh, True)     # the structural surface's vertices, one per body at a rim
    field = {}
    for k, v in pre["field"].items():
        if k == "quadratic_edges":
            field["buckling_shapes"] = [pack(phi, "<f8") for phi in shown]
        field[k] = v
    surface = dict(pre["surface"], buckling_shapes=[pack(phi[used], "<f4") for phi in shown])
    result = dict(result=RESULT, solver_version=version, values=values, field=field, surface=surface, mesh=pre["mesh"])
    for note in ("flat_maxima", "held_edge_maxima"):
        if note in pre:
            result[note] = pre[note]
    if "solved_tetrahedra" in pre:
        result["solved_tetrahedra"] = pre["solved_tetrahedra"]
    return result
